// testDiffusionProcessModel.cpp — numerical regression test for the
// `viennaps::Diffusion` process model (psDiffusion.hpp) that drives the
// MFEM DiffusionEngine from a level-set Domain via Process::apply().
//
// Checks, on a real 2D Si level-set domain:
//   1. dose conservation: model dose vs. the analytic Gaussian dose
//      (zero-flux default BCs must conserve mass),
//   2. analytic broadening: second moment growth dm2 = 2*D*t*dose with
//      D = D0*exp(-Ea/(kB*T)) (exact even per implicit-Euler step, since
//      integration by parts with zero flux gives
//      d/dt ∫ u x^2 = 2*D*∫ u for the semi-discrete AND the fully
//      discrete backward-Euler scheme),
//   3. the process duration is honoured (appliedDuration == requested;
//      doubling it doubles dm2),
//   4. the depth-seed fail-fast paths (no setMeshBounds, seed deeper than
//      the declared box, seed combined with another initial condition) and
//      their happy path (projected dose restored to sum(profile)).
#include <fields/LevelSetToMesh.hpp>
#include <models/psDiffusion.hpp>
#include <psDomain.hpp>
#include <vcTestAsserts.hpp>

#include <geometries/psMakePlane.hpp>
#include <process/psProcess.hpp>

#include <array>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace viennacore {

using namespace viennaps;

// Configuration of the anneal (kept as constants so the analytic values
// are derived from the same numbers the model is configured with).
constexpr double gridDelta = 0.05;
constexpr double xExtent = 4.0;
constexpr double yExtent = 2.0;
constexpr double D0 = 0.02;   // diffusivity prefactor, Ea = 0 so D == D0
constexpr double Ea_eV = 0.0; // activation energy (eV)
constexpr double temperature = 1100.0; // kelvin
constexpr double sigma = 0.2;
constexpr double amplitude = 1.0;
constexpr double dtMax = 0.05;
constexpr double duration = 1.0;
constexpr double pi = 3.14159265358979323846;

// Physical diffusivity of ConstantDiffusion at the test temperature.
static double analyticDiffusivity() {
  const double kB = 8.617333262145e-5;
  return D0 * std::exp(-Ea_eV / (kB * temperature));
}

static std::array<double, 2> domainCenter(const Domain<double, 2> &domain) {
  LevelSetToMeshConverter<double, 2> converter;
  auto res = converter.convert(domain);
  double bb[4] = {1e30, -1e30, 1e30, -1e30};
  for (int i = 0; i < res.mesh->GetNV(); ++i) {
    const mfem::real_t *v = res.mesh->GetVertex(i);
    bb[0] = std::min(bb[0], static_cast<double>(v[0]));
    bb[1] = std::max(bb[1], static_cast<double>(v[0]));
    bb[2] = std::min(bb[2], static_cast<double>(v[1]));
    bb[3] = std::max(bb[3], static_cast<double>(v[1]));
  }
  std::cout << "[dpm] geometry: vertex0=(" << res.mesh->GetVertex(0)[0] << ", "
            << res.mesh->GetVertex(0)[1] << ") x=[" << bb[0] << ", " << bb[1]
            << "] y=[" << bb[2] << ", " << bb[3] << "] NE=" << res.mesh->GetNE()
            << " gridDelta=" << gridDelta << std::endl;
  return {0.5 * (bb[0] + bb[1]), 0.5 * (bb[2] + bb[3])};
}

// ∫ u(x,y) f(x,y) dA over the engine's mesh, via an assembled ParLinearForm
// dotted with the solution dofs.
static double momentX2(mfem::ParFiniteElementSpace *fes,
                       const mfem::ParGridFunction &u) {
  mfem::ParLinearForm lf(fes);
  mfem::FunctionCoefficient x2(
      [](const mfem::Vector &x) { return x(0) * x(0); });
  lf.AddDomainIntegrator(new mfem::DomainLFIntegrator(x2));
  lf.Assemble();
  return u * lf;
}

// Configure the model for the Gaussian boron anneal.
static SmartPointer<Diffusion<double, 2>>
makeModel(const std::array<double, 2> &center) {
  auto model = SmartPointer<Diffusion<double, 2>>::New();
  model->addSpecies("Boron");
  model->addConstantDiffusion("Boron", D0, Ea_eV);
  model->setTemperature(temperature);
  model->setTimeStep(dtMax);
  model->setGaussianInitialCondition("Boron", amplitude, center, sigma);
  model->addNeumannBC("Boron", "all", 0.0); // explicit zero flux
  return model;
}

// Run the full Process path for duration `t` and return
// {dose after solve, second moment of x after solve}.
static std::pair<double, double>
runAnneal(SmartPointer<Domain<double, 2>> domain,
          const std::array<double, 2> &center, double t) {
  auto model = makeModel(center);
  Process<double, 2> process(domain, model, t);
  process.apply();

  VC_TEST_ASSERT(std::abs(model->appliedDuration() - t) < 1e-12);
  const double dose = model->getDose("Boron");
  const double m2 =
      momentX2(model->engine()->fes(), model->getSolution("Boron"));
  std::cout << "[dpm] duration=" << t << " dose=" << dose << " m2=" << m2
            << " implicitEuler=" << model->usedImplicitEulerPath() << std::endl;
  return {dose, m2};
}

// Fresh 2D Si substrate (same geometry as the analytic scenarios).
static SmartPointer<Domain<double, 2>> makePlaneDomain() {
  auto domain = Domain<double, 2>::New();
  MakePlane<double, 2>(domain, gridDelta, xExtent, yExtent,
                       /*baseHeight=*/0.0,
                       /*periodic=*/false, /*material=*/Material::Si)
      .apply();
  return domain;
}

// Fresh model with a single depth-seeded "Boron" species. `bounds` ==
// nullptr leaves the mesh box undeclared (the missing-setMeshBounds case).
static SmartPointer<Diffusion<double, 2>>
makeSeedModel(const std::vector<double> &profile, double depthMax,
              const std::array<double, 4> *bounds) {
  auto model = SmartPointer<Diffusion<double, 2>>::New();
  model->addConstantDiffusion("Boron", D0, Ea_eV);
  model->setTemperature(temperature);
  model->setTimeStep(dtMax);
  model->addNeumannBC("Boron", "all", 0.0); // explicit zero flux
  if (bounds != nullptr)
    model->setMeshBounds(*bounds);
  model->seedDepthProfile("Boron", profile, depthMax);
  return model;
}

// Run the throwing lambda `f` (which must apply a model); require a
// std::runtime_error whose message contains `needle` (and `needle2` when
// given) and return the caught message.
template <class F>
static std::string expectRuntimeError(F &&f, const std::string &needle,
                                      const std::string &needle2 = "") {
  std::string message;
  bool threw = false;
  try {
    f();
  } catch (const std::runtime_error &e) {
    threw = true;
    message = e.what();
  }
  VC_TEST_ASSERT(threw);
  VC_TEST_ASSERT(message.find(needle) != std::string::npos);
  if (!needle2.empty())
    VC_TEST_ASSERT(message.find(needle2) != std::string::npos);
  return message;
}

void TestDiffusionProcessModel() {
  // Si substrate on the default 2D domain setup. The converter derives its
  // mesh from the level-set grid, and the growth axis (y) of a ViennaLS
  // domain has INFINITE_BOUNDARY with stored data only +-gridDelta wide, so
  // the converted mesh is a slab: fully resolved in x, one cell each side of
  // the surface in y. (Declaring a finite growth axis through DomainSetup is
  // rejected by ViennaLS's MakeGeometry, which hangs; depth-resolved
  // annealing needs level-set data that spans the depth — tracked as a gap.)
  auto domain = Domain<double, 2>::New();
  MakePlane<double, 2>(domain, gridDelta, xExtent, yExtent,
                       /*baseHeight=*/0.0,
                       /*periodic=*/false, /*material=*/Material::Si)
      .apply();
  VC_TEST_ASSERT(domain->getLevelSets().size() == 1);
  VC_TEST_ASSERT(domain->getMaterialMap());

  auto center = domainCenter(*domain);
  std::cout << "[dpm] Gaussian center = (" << center[0] << ", " << center[1]
            << ")" << std::endl;

  // The analytic dose is the Gaussian integrated over that slab: full
  // 2*pi*sigma^2 in x, erf-truncated in y over [yMin, yMax].
  double bb[4] = {1e30, -1e30, 1e30, -1e30};
  {
    LevelSetToMeshConverter<double, 2> conv;
    auto res = conv.convert(*domain);
    for (int i = 0; i < res.mesh->GetNV(); ++i) {
      const mfem::real_t *v = res.mesh->GetVertex(i);
      bb[0] = std::min(bb[0], static_cast<double>(v[0]));
      bb[1] = std::max(bb[1], static_cast<double>(v[0]));
      bb[2] = std::min(bb[2], static_cast<double>(v[1]));
      bb[3] = std::max(bb[3], static_cast<double>(v[1]));
    }
  }
  const double doseAnalytic =
      amplitude * 2.0 * pi * sigma * sigma *
      std::erf((bb[3] - bb[2]) / 2.0 / (sigma * std::sqrt(2.0)));

  // Second moment and dose of the discretized initial state: project the
  // same Gaussian with a standalone engine on the same mesh.
  MeshAttributes attrs;
  attrs.setAttributeName(1, "Si");
  LevelSetToMeshConverter<double, 2> converter;
  auto res = converter.convert(*domain);
  DiffusionPhysics<double> physics;
  physics.addSpecies("Boron");
  DiffusionEngine<double, 2> engine;
  engine.setPhysics(physics);
  engine.setMesh(std::move(res.mesh), attrs);
  const auto gauss = [&](double x, double y) {
    const double dx = x - center[0];
    const double dy = y - center[1];
    return amplitude * std::exp(-(dx * dx + dy * dy) / (2.0 * sigma * sigma));
  };
  engine.initializeSpecies(
      "Boron", [&](const mfem::Vector &x) { return gauss(x(0), x(1)); });
  const double doseInit = engine.getIntegral("Boron");
  const double m2Init = momentX2(engine.fes(), engine.getSolution("Boron"));
  std::cout << "[dpm] analytic dose = " << doseAnalytic
            << "  projected initial dose = " << doseInit
            << "  m2_initial = " << m2Init << std::endl;

  // The projected dose itself must match the analytic Gaussian dose.
  const double projRelErr = std::abs(doseInit - doseAnalytic) / doseAnalytic;
  std::cout << "[dpm] projection error vs analytic: " << projRelErr
            << std::endl;
  VC_TEST_ASSERT(projRelErr < 0.02);

  // --- run the process at t and 2t --------------------------------------
  const auto runT = runAnneal(domain, center, duration);
  const auto run2T = runAnneal(domain, center, 2.0 * duration);

  // (1) dose conservation: zero-flux BCs conserve mass exactly in exact
  // arithmetic; the solve must not leak beyond linear-solver/timestepper
  // tolerance. (Projection error is asserted separately above.)
  const double doseRelErr =
      std::abs(runT.first - doseInit) / std::abs(doseInit);
  std::cout << "[dpm] solve conservation: initial=" << doseInit
            << " solved=" << runT.first << " relErr=" << doseRelErr
            << std::endl;
  VC_TEST_ASSERT(doseRelErr < 1e-6);

  // (2) analytic broadening: dm2 = 2*D*t*dose
  const double D = analyticDiffusivity();
  const double dm2T = runT.second - m2Init;
  const double dm2Analytic = 2.0 * D * duration * doseInit;
  std::cout << "[dpm] broadening: dm2_measured=" << dm2T
            << " dm2_analytic=2Dt*dose=" << dm2Analytic << " D=" << D
            << " relErr=" << std::abs(dm2T - dm2Analytic) / dm2Analytic
            << std::endl;
  VC_TEST_ASSERT(std::abs(dm2T - dm2Analytic) / dm2Analytic < 0.02);

  // (3) duration honored: doubling t doubles the broadening
  const double dm22T = run2T.second - m2Init;
  const double ratio = dm22T / dm2T;
  std::cout << "[dpm] duration scaling: dm2(2t)/dm2(t)=" << ratio
            << " (expected 2)" << std::endl;
  VC_TEST_ASSERT(std::abs(ratio - 2.0) < 0.05);

  // --- scenario 2: explicit mesh bounds (depth-resolved substrate) --------
  // Declare a physical box {x=[-2,2], y=[-1,0]} — substrate depth below the
  // surface plane — through setMeshBounds / the converter's bounds overload.
  // The whole box lies in the Si half-space, so every element must get
  // attribute 1 (this also proves the attribute lookup uses absolute grid
  // coordinates: a mesh-relative index mapping would clamp every query to
  // the level-set band around y=0 and mis-tag elements near y=-1).
  std::cout << "[dpm] scenario 2: explicit mesh bounds" << std::endl;
  const std::array<double, 4> box = {-2.0, 2.0, -1.0, 0.0};

  // Mesh box / element count / attribute check on the converter directly.
  {
    LevelSetToMeshConverter<double, 2> conv;
    auto boxRes = conv.convert(*domain, box);
    double bx[4] = {1e30, -1e30, 1e30, -1e30};
    for (int i = 0; i < boxRes.mesh->GetNV(); ++i) {
      const mfem::real_t *v = boxRes.mesh->GetVertex(i);
      bx[0] = std::min(bx[0], static_cast<double>(v[0]));
      bx[1] = std::max(bx[1], static_cast<double>(v[0]));
      bx[2] = std::min(bx[2], static_cast<double>(v[1]));
      bx[3] = std::max(bx[3], static_cast<double>(v[1]));
    }
    std::cout << "[dpm] declared box mesh: x=[" << bx[0] << ", " << bx[1]
              << "] y=[" << bx[2] << ", " << bx[3]
              << "] NE=" << boxRes.mesh->GetNE() << " (expected 3200)"
              << std::endl;
    VC_TEST_ASSERT(std::abs(bx[0] - (-2.0)) < 1e-12);
    VC_TEST_ASSERT(std::abs(bx[1] - 2.0) < 1e-12);
    VC_TEST_ASSERT(std::abs(bx[2] - (-1.0)) < 1e-12);
    VC_TEST_ASSERT(std::abs(bx[3] - 0.0) < 1e-12);
    VC_TEST_ASSERT(boxRes.mesh->GetNE() == 3200);
    int nonSi = 0;
    for (int e = 0; e < boxRes.mesh->GetNE(); ++e)
      if (boxRes.mesh->GetAttribute(e) != 1)
        ++nonSi;
    std::cout << "[dpm] declared box mesh: elements with attribute != 1: "
              << nonSi << std::endl;
    VC_TEST_ASSERT(nonSi == 0);
  }

  // Full process path through the generic addModel entry point.
  auto subDomain = Domain<double, 2>::New();
  MakePlane<double, 2>(subDomain, gridDelta, xExtent, yExtent,
                       /*baseHeight=*/0.0,
                       /*periodic=*/false, /*material=*/Material::Si)
      .apply();
  auto kernel = std::make_shared<ConstantDiffusion<double>>("Boron");
  kernel->setDiffusivity(D0, Ea_eV);
  auto modelBox = SmartPointer<Diffusion<double, 2>>::New();
  modelBox->setMeshBounds(box);
  modelBox->addModel(kernel);
  VC_TEST_ASSERT(std::find(modelBox->species().begin(),
                           modelBox->species().end(),
                           "Boron") != modelBox->species().end());
  modelBox->setTemperature(temperature);
  modelBox->setTimeStep(dtMax);
  const std::array<double, 2> boxCenter = {0.0, -0.5};
  modelBox->setGaussianInitialCondition("Boron", amplitude, boxCenter, sigma);
  modelBox->addNeumannBC("Boron", "all", 0.0); // explicit zero flux
  Process<double, 2> boxProcess(subDomain, modelBox, duration);
  boxProcess.apply();
  VC_TEST_ASSERT(std::abs(modelBox->appliedDuration() - duration) < 1e-12);

  // Projected initial dose on the same declared box mesh (reference for
  // conservation and for the broadening normalization).
  double doseBoxInit = 0.0;
  double m2BoxInit = 0.0;
  {
    MeshAttributes boxAttrs;
    boxAttrs.setAttributeName(1, "Si");
    LevelSetToMeshConverter<double, 2> conv;
    auto boxRes = conv.convert(*subDomain, box);
    DiffusionPhysics<double> boxPhysics;
    boxPhysics.addSpecies("Boron");
    DiffusionEngine<double, 2> boxEngine;
    boxEngine.setPhysics(boxPhysics);
    boxEngine.setMesh(std::move(boxRes.mesh), boxAttrs);
    const auto gaussBox = [&](double x, double y) {
      const double dx = x - boxCenter[0];
      const double dy = y - boxCenter[1];
      return amplitude * std::exp(-(dx * dx + dy * dy) / (2.0 * sigma * sigma));
    };
    boxEngine.initializeSpecies(
        "Boron", [&](const mfem::Vector &x) { return gaussBox(x(0), x(1)); });
    doseBoxInit = boxEngine.getIntegral("Boron");
    m2BoxInit = momentX2(boxEngine.fes(), boxEngine.getSolution("Boron"));
  }

  const double doseBox = modelBox->getDose("Boron");
  const double m2Box =
      momentX2(modelBox->engine()->fes(), modelBox->getSolution("Boron"));
  const double boxConsRelErr =
      std::abs(doseBox - doseBoxInit) / std::abs(doseBoxInit);
  const double dm2Box = m2Box - m2BoxInit;
  const double dm2BoxAnalytic = 2.0 * D * duration * doseBox;
  const double boxBroadRelErr =
      std::abs(dm2Box - dm2BoxAnalytic) / dm2BoxAnalytic;
  std::cout << "[dpm] box: doseInit=" << doseBoxInit << " dose=" << doseBox
            << " consRelErr=" << boxConsRelErr << " m2Init=" << m2BoxInit
            << " m2=" << m2Box << " dm2=" << dm2Box
            << " dm2_analytic=2Dt*dose=" << dm2BoxAnalytic
            << " broadRelErr=" << boxBroadRelErr << std::endl;
  VC_TEST_ASSERT(boxConsRelErr < 1e-6);
  VC_TEST_ASSERT(boxBroadRelErr < 0.02);

  // --- scenario 3: depth-seed fail-fast paths ---------------------------
  // Every case builds a fresh domain and model: applyModel converts a mesh
  // and initializes an engine before it throws, so a model reused after a
  // throw would be in an unspecified state.
  std::cout << "[dpm] scenario 3: depth-seed fail-fast paths" << std::endl;
  const std::vector<double> seedProfile = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0};
  double seedSum = 0.0;
  for (const double v : seedProfile)
    seedSum += v;
  const double seedDepth = 0.3;
  const std::array<double, 4> seedBox = {-1.0, 1.0, -seedDepth, 0.0};

  // (1) a depth seed without setMeshBounds must fail fast.
  const auto msgNoBounds = expectRuntimeError(
      [&] {
        auto model = makeSeedModel(seedProfile, seedDepth, nullptr);
        Process<double, 2> process(makePlaneDomain(), model, duration);
        process.apply();
      },
      "depth seeds require", "setMeshBounds");
  std::cout << "[dpm] fail-fast 1 (no setMeshBounds): " << msgNoBounds
            << std::endl;

  // (2) a seed deeper than the declared box must fail fast, naming the
  // offending species.
  const auto msgTooDeep = expectRuntimeError(
      [&] {
        auto model = makeSeedModel(seedProfile, 0.5, &seedBox);
        Process<double, 2> process(makePlaneDomain(), model, duration);
        process.apply();
      },
      "Boron", "requires depth");
  std::cout << "[dpm] fail-fast 2 (depthMax > declared depth): " << msgTooDeep
            << std::endl;

  // (3) a species may carry exactly one source of initial data: a depth
  // seed combined with a Gaussian initial condition must fail fast.
  const auto msgConflict = expectRuntimeError(
      [&] {
        auto model = makeSeedModel(seedProfile, seedDepth, &seedBox);
        model->setGaussianInitialCondition("Boron", amplitude, {0.0, -0.1},
                                           sigma);
        Process<double, 2> process(makePlaneDomain(), model, duration);
        process.apply();
      },
      "Boron", "both a depth seed");
  std::cout << "[dpm] fail-fast 3 (seed + Gaussian IC): " << msgConflict
            << std::endl;

  // (4) happy path: with a covering box the seed projects and the dose is
  // restored to sum(profile). Two integrator legs pin where any dose drift
  // comes from: projection+rescale makes the INITIAL integral exact, the
  // forced implicit-Euler solve (mass-conservative by construction) must
  // keep it to round-off, and the CVODE adaptive-BDF path conserves only to
  // its integration tolerance (reltol 1e-6 / abstol 1e5).
  {
    auto model = makeSeedModel(seedProfile, seedDepth, &seedBox);
    Process<double, 2> process(makePlaneDomain(), model, duration);
    process.apply();
    VC_TEST_ASSERT(std::abs(model->appliedDuration() - duration) < 1e-12);
    const bool cvodePath = !model->usedImplicitEulerPath();
    const double dose = model->getDose("Boron");
    const double absErr = std::abs(dose - seedSum);
    std::cout << "[dpm] fail-fast 4 (model apply): usedImplicitEulerPath="
              << model->usedImplicitEulerPath() << " dose=" << dose
              << " sum(profile)=" << seedSum << " absErr=" << absErr
              << " relErr=" << absErr / seedSum << std::endl;
    // CVODE BDF drifts at ~5e-7 relative here (its reltol is 1e-6); the
    // implicit-Euler fallback path conserves to round-off.
    VC_TEST_ASSERT(absErr / seedSum < (cvodePath ? 1e-6 : 1e-9));
  }

  // Integrator pin without the Process wrapper, same profile and box: the
  // projected+rescaled dose must equal sum(profile) to round-off, and the
  // forced implicit-Euler solve must conserve it. If Euler drifts at the
  // 1e-7 level, that is a conservation defect in the seeding or the solve,
  // not an integrator tolerance.
  {
    MeshAttributes seedAttrs;
    seedAttrs.setAttributeName(1, "Si");
    LevelSetToMeshConverter<double, 2> conv;
    auto seedRes = conv.convert(*makePlaneDomain(), seedBox);
    DiffusionPhysics<double> seedPhysics;
    seedPhysics.addSpecies("Boron");
    seedPhysics.setTemperature(temperature);
    auto seedKernel = std::make_shared<ConstantDiffusion<double>>("Boron");
    seedKernel->setDiffusivity(D0, Ea_eV);
    seedPhysics.addModel(std::move(seedKernel));
    seedPhysics.addNeumannBC("Boron", "all", 0.0); // explicit zero flux
    DiffusionEngine<double, 2> seedEngine;
    seedEngine.setPhysics(seedPhysics);
    seedEngine.setMesh(std::move(seedRes.mesh), seedAttrs);
    projectDepthProfile(seedEngine, "Boron", seedProfile, seedDepth, seedBox);
    const double projDose = seedEngine.getIntegral("Boron");
    const double projErr = std::abs(projDose - seedSum);
    std::cout << "[dpm] fail-fast 4 (projection): dose=" << projDose
              << " sum(profile)=" << seedSum << " absErr=" << projErr
              << " relErr=" << projErr / seedSum << std::endl;
    VC_TEST_ASSERT(projErr / seedSum < 1e-9);

    seedEngine.setForceImplicitEuler(true);
    seedEngine.solve(0.0, duration, dtMax);
    const double eulerDose = seedEngine.getIntegral("Boron");
    const double eulerErr = std::abs(eulerDose - seedSum);
    std::cout << "[dpm] fail-fast 4 (implicit Euler): dose=" << eulerDose
              << " sum(profile)=" << seedSum << " absErr=" << eulerErr
              << " relErr=" << eulerErr / seedSum << std::endl;
    VC_TEST_ASSERT(eulerErr / seedSum < 1e-9);
  }
}

} // namespace viennacore

int main() {
  std::setvbuf(stdout, NULL, _IONBF, 0);
#ifdef VIENNAPS_HAS_MFEM
  viennacore::TestDiffusionProcessModel();
  std::cout << "All diffusion process model tests passed." << std::endl;
#else
  // Non-MFEM branch: the configuration API must still compile and run.
  auto model = viennaps::SmartPointer<viennaps::Diffusion<double, 2>>::New();
  model->addSpecies("Boron");
  model->setTemperature(1273.15);
  model->setTimeStep(0.1);
  model->setProcessTime(5.0);
  model->addConstantDiffusion("Boron", 1e-12, 3.4);
  model->addFermiDiffusion("Boron", 1e-10);
  model->addPairDiffusion("Boron", "Interstitial", 1e-12, 1e14);
  model->addChargedReactDiffusion("Interstitial", "Vacancy", 1e-10, 2.0, 1e14);
  model->setUniformInitialCondition("Boron", 1e18);
  model->setGaussianInitialCondition("Boron", 1e19, {0.0, 0.0}, 0.05);
  model->addDirichletBC("Boron", "all", 0.0);
  model->addNeumannBC("Boron", "1", 0.0);
  model->addRobinBC("Boron", "all", 1e-4);
  VC_TEST_ASSERT(model->species().size() == 1);
  VC_TEST_ASSERT(model->appliedDuration() == 0.0);
  VC_TEST_ASSERT(model->getDose("Boron") == 0.0);
  VC_TEST_ASSERT(!model->usedImplicitEulerPath());
  std::cout << "MFEM not available: psDiffusion configuration API compiles "
               "and runs."
            << std::endl;
#endif
  return 0;
}
