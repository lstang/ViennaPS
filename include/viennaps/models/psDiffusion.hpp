#pragma once

/// psDiffusion — ViennaPS process model wrapping the standalone MFEM
/// `DiffusionEngine` so a level-set `Domain` can be annealed by
/// `Process<...>::apply()`.
///
/// The model manages its own physics (`managesOwnPhysics() == true`), so the
/// oxidation strategy runs the entire evolution inside `applyModel`: it
/// converts the level-set domain to an MFEM mesh via
/// `LevelSetToMeshConverter`, projects the configured initial conditions,
/// and integrates every registered species to the process duration.
///
/// Usage:
///   auto model = SmartPointer<Diffusion<T, D>>::New();
///   model->addSpecies("Boron");
///   model->addConstantDiffusion("Boron", /*D0*/ 1e-12, /*Ea_eV*/ 3.4);
///   model->setTemperature(1273.15);              // kelvin
///   model->setGaussianInitialCondition(
///       "Boron", /*amplitude*/ 1e19, {0., 0.}, /*sigma*/ 0.05);
///   Process<T, D>(domain, model, /*duration*/ 10.).apply();
///   double dose = model->getDose("Boron");
///
/// Boundary conditions follow the engine semantics: the boundary name is
/// either "all" (every boundary attribute of the converted mesh) or a
/// boundary-attribute index encoded as a string ("1", "2", ...).
/// Name-based lookup ("top", "interface", ...) is NOT supported.
///
/// Results are exposed from the model itself (`getDose`, `getSolution`);
/// they are NOT written into `PhysicsField`, which is the separate profile
/// stack used by psBasicDiffusion with its own mesh — a raw DOF copy between
/// the two meshes would be silently wrong.
///
/// Mesh extent: the solve runs on the mesh produced by
/// `LevelSetToMeshConverter`. By default the mesh spans the level-set data
/// (along a ViennaLS growth axis that is one cell each side of the surface,
/// so the default mesh is a slab). Call `setMeshBounds` to declare an
/// explicit physical box — for example substrate depth below the surface —
/// which the converter then meshes directly; cells outside the stored
/// level-set band are attributed by clamping the lookup to the nearest
/// stored cell, so depth-resolved annealing works without modifying the
/// level-set grid.
///
/// Without MFEM (`VIENNAPS_HAS_MFEM` undefined) the configuration API still
/// compiles (setters are recorded / forwarded to `physics_`), but
/// `applyModel` is a no-op that logs a warning; use psBasicDiffusion as the
/// non-MFEM fallback. Species registration rejects duplicates with
/// `std::runtime_error` (fail loudly rather than silently ignore).
///
/// \section implant-seeding Implant seeding
///
/// `seedFromBca` / `seedDepthProfile` turn a BCA implant result into the
/// FEM initial conditions for an anneal. The `D-1` coordinate (y in 2D, z
/// in 3D) is the depth axis: the surface sits at coordinate 0 and the
/// substrate extends into NEGATIVE coordinates, so a sample's physical
/// depth is `-(x(D-1))`. Profile index `i` of a seed covers the physical
/// bin `[i*dz, (i+1)*dz)` with `dz = depthMax / profile.size()`, centred at
/// `(i + 0.5) * dz`; samples are linearly interpolated between bin centres
/// and the profile is zero outside `[0, depthMax)`. The projected field is
/// rescaled so `engine_->getIntegral(species)` equals `sum(profile)`
/// exactly (dose conservation). Because a truncated seed would break that
/// invariant, `applyModel` refuses to run when `setMeshBounds` was not
/// called, or when the declared depth extent along the depth axis is
/// smaller than a seed's `depthMax`. A species may carry exactly one
/// source of initial data: combining a depth seed with
/// `setInitialCondition` / `setUniformInitialCondition` /
/// `setGaussianInitialCondition` throws. `seedFromBca` seeds the species
/// names "Dopant", "Interstitial" and "Vacancy" (the same convention as
/// `ImplantDamageCoupler::seedFromBca`).

#include "../fields/DiffusionPhysics.hpp"
#include "../process/psProcessModel.hpp"
#include "psMCBcaImplant.hpp"

#include <vcLogger.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef VIENNAPS_HAS_MFEM
#include "../fields/DiffusionEngine.hpp"
#include "../fields/LevelSetToMesh.hpp"
#include "../fields/models/ChargedReactDiffusion.hpp"
#include "../fields/models/ConstantDiffusion.hpp"
#include "../fields/models/FermiDiffusion.hpp"
#include "../fields/models/PairDiffusion.hpp"
#include <map>
#include <memory>
#endif

namespace viennaps {

using namespace viennacore;

template <class NumericType, int D>
class Diffusion : public ProcessModelBase<NumericType, D> {
public:
  /// Register a species for the diffusion solve. Duplicate names are
  /// rejected with `std::runtime_error`.
  void addSpecies(const std::string &name) {
    if (std::find(species_.begin(), species_.end(), name) != species_.end())
      throw std::runtime_error("Diffusion: duplicate species '" + name + "'");
    species_.push_back(name);
    physics_.addSpecies(name);
  }

  /// Declare the physical box the converted mesh should span:
  /// {xMin, xMax, yMin, yMax(, zMin, zMax)}. By default (never called) the
  /// mesh spans the level-set data. Cells outside the stored level-set band
  /// are attributed by clamping the query to the nearest stored cell.
  void setMeshBounds(const std::array<NumericType, 2 * D> &bounds) {
    meshBounds_ = bounds;
    meshBoundsSet_ = true;
  }

  /// Seed `species` from a 1D depth profile. Profile index `i` covers the
  /// physical bin `[i*dz, (i+1)*dz)` with `dz = depthMax /
  /// profile.size()`, measured from the surface along the depth axis
  /// (`-(x(D-1))`; substrate at negative coordinates). `applyModel`
  /// projects this profile onto the mesh (linear interpolation between bin
  /// centres, zero outside `[0, depthMax)`) and rescales it so the
  /// integrated dose equals `sum(profile)`. Validates the inputs and
  /// registers the species if not yet known.
  void seedDepthProfile(const std::string &species,
                        const std::vector<NumericType> &profile,
                        NumericType depthMax) {
    if (profile.empty())
      throw std::runtime_error("Diffusion::seedDepthProfile: profile for '" +
                               species + "' is empty");
    if (!(depthMax > NumericType(0)))
      throw std::runtime_error("Diffusion::seedDepthProfile: depthMax for '" +
                               species + "' must be positive");
    for (const auto &v : profile) {
      if (!std::isfinite(v) || v < NumericType(0))
        throw std::runtime_error("Diffusion::seedDepthProfile: profile for '" +
                                 species +
                                 "' contains a negative or non-finite sample");
    }
    if (std::find(species_.begin(), species_.end(), species) ==
        species_.end()) {
      species_.push_back(species);
      physics_.addSpecies(species);
    }
    for (const auto &seed : depthSeeds_) {
      if (seed.species == species)
        throw std::runtime_error("Diffusion::seedDepthProfile: species '" +
                                 species + "' already has a depth seed");
    }
    depthSeeds_.push_back({species, profile, depthMax});
  }

  /// Seed the "Dopant", "Interstitial" and "Vacancy" species from a BCA
  /// implant result (empty profiles are skipped). Same species convention
  /// as `ImplantDamageCoupler::seedFromBca`.
  void seedFromBca(const MCBcaResult<NumericType> &result) {
    if (!result.dopant.empty())
      seedDepthProfile("Dopant", result.dopant, result.depthMax);
    if (!result.interstitial.empty())
      seedDepthProfile("Interstitial", result.interstitial, result.depthMax);
    if (!result.vacancy.empty())
      seedDepthProfile("Vacancy", result.vacancy, result.depthMax);
  }

  /// Generic entry point: register any diffusion kernel from
  /// `fields/models/` through the process step. Registers the model with
  /// the physics and adds each of its species (that is not already
  /// registered) to the species list. No-op without MFEM.
  void addModel(std::shared_ptr<DiffusionModel<NumericType>> model) {
#ifdef VIENNAPS_HAS_MFEM
    if (!model)
      throw std::runtime_error("Diffusion::addModel: null model");
    physics_.addModel(model);
    for (const auto &name : model->speciesNames()) {
      if (std::find(species_.begin(), species_.end(), name) == species_.end()) {
        species_.push_back(name);
        physics_.addSpecies(name);
      }
    }
#else
    (void)model;
#endif
  }

  /// Set the anneal temperature in kelvin (not Celsius).
  void setTemperature(NumericType kelvin) { physics_.setTemperature(kelvin); }

  /// Maximum time step for the engine's time integrator (seconds).
  void setTimeStep(NumericType dtMax) { dtMax_ = dtMax; }

  /// Override the process duration (seconds) passed in by the strategy.
  void setProcessTime(NumericType seconds) {
    processTime_ = seconds;
    processTimeSet_ = true;
  }

  /// Constant Arrhenius diffusion: D = D0 * exp(-Ea / (kB * T)), T kelvin,
  /// Ea in eV.
  void addConstantDiffusion(const std::string &species, NumericType D0,
                            NumericType Ea_eV) {
#ifdef VIENNAPS_HAS_MFEM
    auto model = std::make_shared<ConstantDiffusion<NumericType>>(species);
    model->setDiffusivity(D0, Ea_eV);
    physics_.addModel(std::move(model));
#endif
  }

  /// Fermi-enhanced intrinsic diffusion with enhancement factor alpha.
  void addFermiDiffusion(const std::string &species, NumericType Di,
                         NumericType alpha = NumericType(1)) {
#ifdef VIENNAPS_HAS_MFEM
    auto model = std::make_shared<FermiDiffusion<NumericType>>(species);
    model->setDiffusivity(Di, alpha);
    physics_.addModel(std::move(model));
#endif
  }

  /// Dopant-interstitial pair diffusion. `CIeq` is the equilibrium
  /// interstitial concentration used by the pair model.
  void addPairDiffusion(const std::string &dopant,
                        const std::string &interstitial, NumericType Dpair,
                        NumericType CIeq = NumericType(0)) {
#ifdef VIENNAPS_HAS_MFEM
    auto model =
        std::make_shared<PairDiffusion<NumericType>>(dopant, interstitial);
    model->setPairDiffusivity(Dpair);
    model->setCIEq(CIeq);
    physics_.addModel(std::move(model));
#endif
  }

  /// Charged-mediated reaction-diffusion between interstitials and
  /// vacancies with charge-state enhancement factor gamma at intrinsic
  /// carrier concentration ni.
  void addChargedReactDiffusion(const std::string &interstitial,
                                const std::string &vacancy, NumericType k0,
                                NumericType gamma = NumericType(1),
                                NumericType ni = NumericType(0)) {
#ifdef VIENNAPS_HAS_MFEM
    auto model = std::make_shared<ChargedReactDiffusion<NumericType>>(
        interstitial, vacancy);
    model->setRecombinationRate(k0);
    model->setChargeEnhancement(gamma, ni);
    physics_.addModel(std::move(model));
#endif
  }

  /// Uniform initial concentration for `species` (applied on the converted
  /// mesh before the solve).
  void setUniformInitialCondition(const std::string &species,
                                  NumericType value) {
    setInitialCondition(
        species, [value](const std::array<NumericType, D> &) { return value; });
  }

  /// General initial condition evaluated at physical mesh coordinates.
  void setInitialCondition(
      const std::string &species,
      std::function<NumericType(const std::array<NumericType, D> &)> f) {
#ifdef VIENNAPS_HAS_MFEM
    initialConditions_[species] = std::move(f);
#else
    (void)species;
    (void)f;
#endif
  }

  /// Isotropic D-dimensional Gaussian initial condition.
  void setGaussianInitialCondition(const std::string &species,
                                   NumericType amplitude,
                                   std::array<NumericType, D> center,
                                   NumericType sigma) {
    setInitialCondition(species, [amplitude, center,
                                  sigma](const std::array<NumericType, D> &x) {
      NumericType r2 = NumericType(0);
      for (int i = 0; i < D; ++i) {
        const NumericType d = x[i] - center[i];
        r2 += d * d;
      }
      return amplitude * std::exp(-r2 / (NumericType(2) * sigma * sigma));
    });
  }

  /// Essential (Dirichlet) concentration `value` on boundary `boundary`
  /// ("all" or an attribute index as string).
  void addDirichletBC(const std::string &species, const std::string &boundary,
                      NumericType value) {
    physics_.addDirichletBC(species, boundary, value);
  }

  /// Flux boundary condition (natural if flux == 0).
  void addNeumannBC(const std::string &species, const std::string &boundary,
                    NumericType flux) {
    physics_.addNeumannBC(species, boundary, flux);
  }

  /// Robin dose-loss condition -D dC/dn = h C.
  void addRobinBC(const std::string &species, const std::string &boundary,
                  NumericType h) {
    physics_.addRobinBC(species, boundary, h);
  }

  // -- ProcessModelBase lifecycle -----------------------------------------

  bool managesOwnPhysics() const override { return true; }

  /// Called by the strategy before the solve; records the process duration
  /// supplied by `Process`. An explicit `setProcessTime` takes precedence.
  void initialize(SmartPointer<Domain<NumericType, D>> domain,
                  const NumericType processDuration) override {
    (void)domain;
    if (!processTimeSet_)
      processTime_ = processDuration;
  }

  /// Runs the whole diffusion evolution: convert the domain to an MFEM
  /// mesh, project initial conditions, integrate to the process duration,
  /// and record per-species doses into `processMetaData`.
  void applyModel(SmartPointer<Domain<NumericType, D>> domain) override {
#ifdef VIENNAPS_HAS_MFEM
    if (species_.empty())
      throw std::runtime_error("Diffusion::applyModel: no species registered");
    if (processTime_ <= NumericType(0))
      throw std::runtime_error(
          "Diffusion::applyModel: process duration must be positive "
          "(pass a duration to Process or call setProcessTime)");

    LevelSetToMeshConverter<NumericType, D> converter;
    auto result = meshBoundsSet_ ? converter.convert(*domain, meshBounds_)
                                 : converter.convert(*domain);
    // `meshAttributes_` must be declared BEFORE `engine_` (it is): the
    // engine stores a reference to it, so it must outlive the engine.
    meshAttributes_ = std::move(result.attributes);
    engine_ = std::make_unique<DiffusionEngine<NumericType, D>>();
    engine_->setPhysics(physics_);
    engine_->setMesh(std::move(result.mesh), meshAttributes_);

    // Fail fast on depth seeds: seeding requires an explicitly declared
    // box, and a mesh shallower than a seed's depthMax would silently
    // truncate the profile and break the dose invariant.
    if (!depthSeeds_.empty() && !meshBoundsSet_)
      throw std::runtime_error(
          "Diffusion::applyModel: depth seeds require setMeshBounds "
          "(the depth axis must be declared explicitly)");
    for (const auto &seed : depthSeeds_) {
      if (initialConditions_.count(seed.species))
        throw std::runtime_error(
            "Diffusion::applyModel: species '" + seed.species +
            "' has both a depth seed and a function/uniform/gaussian "
            "initial condition; use exactly one source of initial data");
      const NumericType declaredDepth =
          std::abs(meshBounds_[2 * (D - 1) + 1] - meshBounds_[2 * (D - 1)]);
      if (seed.depthMax > declaredDepth)
        throw std::runtime_error(
            "Diffusion::applyModel: depth seed for species '" + seed.species +
            "' requires depth " +
            std::to_string(static_cast<double>(seed.depthMax)) +
            " but the declared mesh depth is only " +
            std::to_string(static_cast<double>(declaredDepth)) +
            "; enlarge setMeshBounds along the depth axis");
    }

    for (const auto &sp : species_) {
      const DepthSeed *seed = nullptr;
      for (const auto &s : depthSeeds_)
        if (s.species == sp) {
          seed = &s;
          break;
        }
      if (seed != nullptr) {
        const auto &prof = seed->profile;
        const NumericType dz =
            seed->depthMax / static_cast<NumericType>(prof.size());
        const NumericType depthMax = seed->depthMax;
        engine_->initializeSpecies(sp, [&prof, dz,
                                        depthMax](const mfem::Vector &x) {
          const NumericType depth = -static_cast<NumericType>(x(D - 1));
          if (depth < NumericType(0) || depth >= depthMax)
            return NumericType(0);
          NumericType t = depth / dz - NumericType(0.5);
          t = std::max(NumericType(0),
                       std::min(static_cast<NumericType>(prof.size() - 1), t));
          const std::size_t i0 = static_cast<std::size_t>(t);
          const std::size_t i1 =
              std::min(i0 + 1, static_cast<std::size_t>(prof.size() - 1));
          const NumericType w =
              t - static_cast<NumericType>(static_cast<std::size_t>(t));
          return prof[i0] * (NumericType(1) - w) + prof[i1] * w;
        });
      } else if (auto it = initialConditions_.find(sp);
                 it != initialConditions_.end()) {
        auto &f = it->second;
        engine_->initializeSpecies(sp, [&f](const mfem::Vector &x) {
          std::array<NumericType, D> p;
          for (int i = 0; i < D; ++i)
            p[i] = static_cast<NumericType>(x(i));
          return f(p);
        });
      } else {
        engine_->initializeSpecies(sp, NumericType(0));
      }
    }

    // Dose conservation: restore the integral of each projected depth
    // profile to its analytic sum(profile).
    for (const auto &seed : depthSeeds_) {
      NumericType targetDose = NumericType(0);
      for (const auto &v : seed.profile)
        targetDose += v;
      const NumericType integral = engine_->getIntegral(seed.species);
      if (!(integral > NumericType(0)))
        throw std::runtime_error(
            "Diffusion::applyModel: projected depth seed for species '" +
            seed.species + "' has a non-positive integral (" +
            std::to_string(static_cast<double>(integral)) +
            "); cannot restore the seeded dose of " +
            std::to_string(static_cast<double>(targetDose)));
      engine_->scaleSpecies(seed.species, targetDose / integral);
    }

    engine_->solve(NumericType(0), processTime_, dtMax_);
    appliedDuration_ = processTime_;

    for (const auto &sp : species_)
      this->processMetaData["DiffusionDose_" + sp] = {
          static_cast<double>(engine_->getIntegral(sp))};
#else
    (void)domain;
    // Single warning instead of per-setter noise: configuration setters
    // remain callable without MFEM but cannot run a solve.
    if (!species_.empty()) {
      VIENNACORE_LOG_WARNING(
          "Diffusion::applyModel requires MFEM "
          "(VIENNAPS_HAS_MFEM undefined); no evolution was performed.")
          .print();
    }
#endif
  }

  // -- Results -------------------------------------------------------------

  /// Integrated concentration (dose) of `species` after the solve.
  /// Zero when no MFEM solve has run.
  NumericType getDose(const std::string &species) const {
#ifdef VIENNAPS_HAS_MFEM
    return engine_ ? engine_->getIntegral(species) : NumericType(0);
#else
    (void)species;
    return NumericType(0);
#endif
  }

  /// True when the engine used the implicit-Euler fallback path (false when
  /// CVODE/SUNDIALS was available) and a solve has run.
  bool usedImplicitEulerPath() const {
#ifdef VIENNAPS_HAS_MFEM
    return engine_ ? engine_->usedImplicitEulerPath() : false;
#else
    return false;
#endif
  }

  /// The duration actually solved (seconds).
  NumericType appliedDuration() const { return appliedDuration_; }

  const std::vector<std::string> &species() const { return species_; }

#ifdef VIENNAPS_HAS_MFEM
  const mfem::ParGridFunction &getSolution(const std::string &species) const {
    if (!engine_)
      throw std::runtime_error("Diffusion::getSolution: no solve has run");
    return engine_->getSolution(species);
  }

  DiffusionEngine<NumericType, D> *engine() { return engine_.get(); }
#endif

private:
  DiffusionPhysics<NumericType> physics_;
  std::vector<std::string> species_;
  NumericType dtMax_ = NumericType(0.1);
  NumericType processTime_ = NumericType(0);
  bool processTimeSet_ = false;
  NumericType appliedDuration_ = NumericType(0);
  std::array<NumericType, 2 * D> meshBounds_{};
  bool meshBoundsSet_ = false;

  /// 1D depth profile seed: bin i covers [i*dz, (i+1)*dz) along the depth
  /// axis, dz = depthMax / profile.size(), measured from the surface.
  struct DepthSeed {
    std::string species;
    std::vector<NumericType> profile;
    NumericType depthMax;
  };
  std::vector<DepthSeed> depthSeeds_;

#ifdef VIENNAPS_HAS_MFEM
  // Declaration order matters: the engine keeps a pointer to
  // `meshAttributes_`, so the attributes must be destroyed after the
  // engine (members destroy in reverse declaration order).
  MeshAttributes meshAttributes_;
  std::map<std::string,
           std::function<NumericType(const std::array<NumericType, D> &)>>
      initialConditions_;
  std::unique_ptr<DiffusionEngine<NumericType, D>> engine_;
#endif
};

} // namespace viennaps
