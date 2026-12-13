#pragma once

/// ImplantDamageCoupler — bridge MCBca implant damage into DiffusionEngine
/// initial conditions (dopant, interstitial, vacancy) with dose-conserving
/// physical 1D depth-profile seeding. TED physics factories are added in
/// Task 4.
///
/// Seeding is physical, not dof-ordered: the depth axis is coordinate
/// `D-1` (y in 2D), the surface sits at 0 and the substrate extends into
/// negative coordinates. The coupler derives the physical box from the
/// engine mesh vertices and projects every profile with
/// `projectDepthProfile` — the same implementation `psDiffusion` uses — so
/// the seed is spatially meaningful on 2D/3D meshes. Each species field is
/// rescaled to its profile's total dose (dose conservation).
///
/// The implant range must fit inside the mesh depth: seeding throws when
/// the profile's `depthMax` exceeds the mesh extent along the depth axis.
/// The caller must then build a deeper mesh, e.g. via
/// `LevelSetToMeshConverter::convert(domain, bounds)` or
/// `psDiffusion::setMeshBounds`. Seeding also throws when the engine mesh
/// does not end at the surface (depth-axis top = 0): a domain extending
/// above the surface would dilute the seed and the dose rescale would
/// inflate the covered part (see `projectDepthProfile`).
///
/// Stateless: adds no solver or assembly code. GAP_ANALYSIS §4.3:
/// commercial tools feed implant damage into the anneal step
/// automatically; this is that bridge.

#include "DepthProfileSeed.hpp"
#include "DiffusionEngine.hpp"
#include "models/ConstantDiffusion.hpp"
#include "models/PairDiffusion.hpp"
#include "models/psMCBcaImplant.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace viennaps {

template <class NumericType> class ImplantDamageCoupler {
public:
  /// Seed dopant + defect species from a BCA result onto the engine's
  /// species fields. Each 1D depth profile is projected as a function of
  /// physical depth (surface at 0, substrate negative) with the engine
  /// mesh's own box, and the field integral is rescaled to the profile's
  /// total dose (dose conservation per species). Throws when the implant
  /// range exceeds the mesh depth or the mesh does not end at the surface
  /// (see `projectDepthProfile`).
  static void seedFromBca(DiffusionEngine<NumericType, 2> &engine,
                          const MCBcaResult<NumericType> &result) {
    const auto bounds = meshBounds(engine);
    if (!result.dopant.empty())
      projectDepthProfile(engine, "Dopant", result.dopant, result.depthMax,
                          bounds);
    if (!result.interstitial.empty())
      projectDepthProfile(engine, "Interstitial", result.interstitial,
                          result.depthMax, bounds);
    if (!result.vacancy.empty())
      projectDepthProfile(engine, "Vacancy", result.vacancy, result.depthMax,
                          bounds);
  }

  /// Project one 1D depth profile physically and conserve its dose. The
  /// profile is treated as spanning the full mesh depth along `D-1`
  /// (y in 2D): bin `i` covers `[i*dz, (i+1)*dz)` with
  /// `dz = depthMax / profile.size()`, where `depthMax` is the mesh extent
  /// along the depth axis. Throws when the engine has no mesh or the mesh
  /// does not end at the surface (top = 0): the profile spans the full mesh
  /// depth, so the surface must be the domain top.
  static void seedSpecies(DiffusionEngine<NumericType, 2> &engine,
                          const std::string &name,
                          const std::vector<NumericType> &profile) {
    if (profile.empty())
      return;
    const auto bounds = meshBounds(engine);
    const NumericType depthMax = std::abs(bounds[3] - bounds[2]); // y extent
    projectDepthProfile(engine, name, profile, depthMax, bounds);
  }

  /// TED pair-diffusion factory: D_eff = D_pair * C_I / C_I_eq.
  static std::shared_ptr<PairDiffusion<NumericType>>
  makeTedPair(const std::string &dopant, const std::string &interstitial,
              NumericType D_pair, NumericType C_Ieq) {
    auto m = std::make_shared<PairDiffusion<NumericType>>(dopant, interstitial);
    m->setPairDiffusivity(D_pair);
    m->setCIEq(C_Ieq);
    return m;
  }

  /// Defect transport factory (Arrhenius constant diffusivity).
  static std::shared_ptr<ConstantDiffusion<NumericType>>
  makeDefectTransport(const std::string &species, NumericType D0,
                      NumericType Ea_eV) {
    auto m = std::make_shared<ConstantDiffusion<NumericType>>(species);
    m->setDiffusivity(D0, Ea_eV);
    return m;
  }

private:
  /// Physical box {xMin, xMax, yMin, yMax} spanned by the engine mesh
  /// vertices. Throws when no mesh has been set.
  static std::array<NumericType, 4>
  meshBounds(DiffusionEngine<NumericType, 2> &engine) {
    const mfem::ParMesh *mesh = engine.mesh();
    if (mesh == nullptr || mesh->GetNV() <= 0)
      throw std::runtime_error(
          "ImplantDamageCoupler: engine has no mesh; call setMesh first");
    const mfem::real_t *first = mesh->GetVertex(0);
    std::array<NumericType, 4> bounds{
        static_cast<NumericType>(first[0]), static_cast<NumericType>(first[0]),
        static_cast<NumericType>(first[1]), static_cast<NumericType>(first[1])};
    for (int i = 1; i < mesh->GetNV(); ++i) {
      const mfem::real_t *v = mesh->GetVertex(i);
      for (int d = 0; d < 2; ++d) {
        const NumericType c = static_cast<NumericType>(v[d]);
        bounds[2 * d] = std::min(bounds[2 * d], c);
        bounds[2 * d + 1] = std::max(bounds[2 * d + 1], c);
      }
    }
    return bounds;
  }
};

} // namespace viennaps
