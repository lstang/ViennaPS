// testImplantDamageCoupling.cpp — MCBca implant damage → DiffusionEngine
// initial-condition coupling (GAP_ANALYSIS §4.3).
#include <fields/DiffusionEngine.hpp>
#include <fields/DiffusionPhysics.hpp>
#include <fields/ImplantDamageCoupler.hpp>
#include <models/psDiffusion.hpp>
#include <models/psMCBcaImplant.hpp>
#include <psDomain.hpp>
#include <vcTestAsserts.hpp>

#include <geometries/psMakePlane.hpp>
#include <process/psProcess.hpp>

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <memory>
#include <numeric>

namespace viennacore {

using namespace viennaps;

#ifdef VIENNAPS_HAS_MFEM

// Test 1: seeding from a deterministic BCA run conserves dose and places the
// profile at physical depth. The coupler projects each 1D depth profile as a
// function of the depth axis (y in 2D; surface at 0, substrate negative) and
// rescales the field integral to the profile's total dose.
void TestImplantDamageSeeding() {
  MeshAttributes attrs;
  attrs.setAttributeName(1, "Si");
  // Physical box x in [-2,2], y in [-1,0]: surface at y = 0 with the
  // substrate below. The box must be at least depthMax deep, so the implant
  // energy is 10 keV (depthMax ~0.61 um); 50 keV would need ~2.81 um of
  // depth. Shrink the implant, not the physics box.
  auto mesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
      32, 32, mfem::Element::TRIANGLE, /*generate_edges=*/false,
      /*sx=*/4.0, /*sy=*/1.0));
  mesh->Transform([](const mfem::Vector &in, mfem::Vector &out) {
    out.SetSize(2);
    out(0) = in(0) - 2.0;
    out(1) = in(1) - 1.0;
  });

  MCBcaEngine<double> bca;
  bca.params().energyKeV = 10;
  bca.params().dose = 1e13;
  bca.params().nIons = 64;
  bca.params().nDepth = 64;
  bca.params().seed = 42;
  const MCBcaResult<double> result = bca.run();

  const double dopantDose =
      std::accumulate(result.dopant.begin(), result.dopant.end(), 0.0);

  DiffusionEngine<double, 2> engine;
  engine.setMesh(std::move(mesh), attrs);
  DiffusionPhysics<double> physics;
  physics.addSpecies("Dopant");
  physics.addSpecies("Interstitial");
  physics.addSpecies("Vacancy");
  engine.setPhysics(physics);

  ImplantDamageCoupler<double>::seedFromBca(engine, result);

  const double seeded = engine.getIntegral("Dopant");
  const double iDose = engine.getIntegral("Interstitial");
  const double vDose = engine.getIntegral("Vacancy");
  // Physical placement: the seeded dopant must sit in the substrate, so
  // its depth centroid along y is negative and inside the implant range.
  const auto &dopantField = engine.getSolution("Dopant");
  const mfem::Mesh *seededMesh = dopantField.ParFESpace()->GetMesh();
  double seededMass = 0.0, centroidY = 0.0;
  for (int i = 0; i < dopantField.Size(); ++i) {
    const double w = static_cast<double>(dopantField(i));
    seededMass += w;
    centroidY += w * seededMesh->GetVertex(i)[1];
  }
  centroidY /= seededMass;
  std::cout << "[implant-coupling] target=" << dopantDose
            << " seeded=" << seeded << " I=" << iDose << " V=" << vDose
            << " depthMax=" << result.depthMax << " centroid(y)=" << centroidY
            << "\n";
  VC_TEST_ASSERT(std::abs(seeded - dopantDose) / std::max(dopantDose, 1.0) <
                 1e-3);
  VC_TEST_ASSERT(iDose > 0.0);
  VC_TEST_ASSERT(vDose > 0.0);
  VC_TEST_ASSERT(centroidY < 0.0);
  VC_TEST_ASSERT(centroidY > -result.depthMax);
  VC_TEST_ASSERT(result.dopant.size() ==
                 static_cast<std::size_t>(bca.params().nDepth));

  // --- Test 2: TED — an interstitial supersaturation (implant damage)
  // broadens the dopant profile beyond the no-damage baseline. Width is
  // the RMS distance of the concentration from its centroid, computed
  // from vertex dofs (order-1 H1 nodal basis).
  {
    auto width = [&](const mfem::ParGridFunction &gf) {
      const mfem::Mesh *m = gf.ParFESpace()->GetMesh();
      const int n = gf.Size();
      double sum = 0.0, sx = 0.0, sy = 0.0;
      for (int i = 0; i < n; ++i) {
        const double w = static_cast<double>(gf(i));
        const double *v = m->GetVertex(i);
        sum += w;
        sx += w * v[0];
        sy += w * v[1];
      }
      double vx = 0.0, vy = 0.0;
      for (int i = 0; i < n; ++i) {
        const double w = static_cast<double>(gf(i));
        const double *v = m->GetVertex(i);
        vx += w * (v[0] - sx / sum) * (v[0] - sx / sum);
        vy += w * (v[1] - sy / sum) * (v[1] - sy / sum);
      }
      return std::sqrt((vx + vy) / sum);
    };

    auto runTed = [&](double cI) {
      MeshAttributes attrs;
      attrs.setAttributeName(1, "Si");
      auto mesh = std::make_unique<mfem::Mesh>(
          mfem::Mesh::MakeCartesian2D(32, 32, mfem::Element::TRIANGLE));
      auto engine = std::make_unique<DiffusionEngine<double, 2>>();
      engine->setMesh(std::move(mesh), attrs);
      DiffusionPhysics<double> physics;
      physics.addSpecies("Boron");
      physics.addSpecies("Interstitial");
      physics.addModel(ImplantDamageCoupler<double>::makeTedPair(
          "Boron", "Interstitial", /*D_pair=*/1e-10, /*C_Ieq=*/1e10));
      physics.addModel(ImplantDamageCoupler<double>::makeDefectTransport(
          "Interstitial", /*D0=*/1e-8, /*Ea_eV=*/0.0));
      physics.setTemperature(1273.0);
      engine->setPhysics(physics);
      // Peaked dopant IC (Gaussian over the dof axis, integral ~4e18).
      std::vector<double> peak(33, 0.0);
      for (std::size_t i = 0; i < peak.size(); ++i) {
        const double z = (static_cast<double>(i) - 16.0) / 4.0;
        peak[i] = 1e18 * std::exp(-z * z);
      }
      engine->projectIntegralPreserving("Boron", peak, 4e18);
      engine->initializeSpecies("Interstitial", cI);
      engine->solve(0.0, 1e4, 1e3);
      // NOTE: no `*` — getSolution returns a const ref; MFEM defines no
      // unary operator* for ParGridFunction (T3 red-step finding).
      return width(engine->getSolution("Boron"));
    };

    const double wNoDamage = runTed(1e-30);
    const double wDamage = runTed(1e15);
    std::cout << "[implant-coupling] width no-damage=" << wNoDamage
              << " with-damage=" << wDamage << "\n";
    // D_eff = D_pair * C_I/C_Ieq = 1e-10 * 1e15/1e10 = 1e-5 for the
    // damage case; RMS spread ~ sqrt(4*D*t) ~ 0.63 over t=1e4, several
    // cells at dx=1/32 (no-damage: D_eff ~ 0, IC width ~0.311 measured).
    // Plan amended to cI=1e14 before T4; T4 measured only ~1.10x at 1e14
    // and raised the supersaturation to 1e15 (fallback, never lower).
    VC_TEST_ASSERT(wDamage > wNoDamage * 1.2);
    VC_TEST_ASSERT(wNoDamage > 0.0);
  }
}

// Test 3: the full `implant -> anneal` process path. A deterministic BCA
// run is seeded into a `viennaps::Diffusion` process step via
// `seedFromBca`, placed physically along the depth axis (surface at y = 0,
// substrate at negative y), dose-conserving, and annealed through
// `Process::apply()` with the TED pair model active.
void TestProcessStepImplantSeeding() {
  auto domain = viennaps::Domain<double, 2>::New();
  MakePlane<double, 2>(domain, /*gridDelta=*/0.05, /*xExtent=*/4.0,
                       /*yExtent=*/0.0, /*baseHeight=*/0.0,
                       /*periodic=*/false, Material::Si)
      .apply();

  MCBcaEngine<double> bca;
  bca.params().energyKeV = 10;
  bca.params().dose = 1e13;
  bca.params().nIons = 64;
  bca.params().nDepth = 64;
  bca.params().seed = 42;
  const MCBcaResult<double> result = bca.run();
  std::cout << "[process-seeding] depthMax=" << result.depthMax << "\n";

  const auto sum = [](const std::vector<double> &v) {
    return std::accumulate(v.begin(), v.end(), 0.0);
  };
  const double dopantDose = sum(result.dopant);
  const double iDoseSeed = sum(result.interstitial);
  const double vDoseSeed = sum(result.vacancy);
  VC_TEST_ASSERT(dopantDose > 0.0);
  VC_TEST_ASSERT(result.depthMax > 0.0 && result.depthMax < 1.0);

  // widthY = RMS spread of the concentration along the DEPTH axis (y in
  // 2D), sqrt(sum w (y-ybar)^2 / sum w) over vertex dofs (order-1 H1
  // nodal basis). The seed is extruded laterally, so only the depth axis
  // carries implant physics.
  auto widthY = [&](const mfem::ParGridFunction &gf) {
    const mfem::Mesh *m = gf.ParFESpace()->GetMesh();
    const int n = gf.Size();
    double total = 0.0, sy = 0.0;
    for (int i = 0; i < n; ++i) {
      const double w = static_cast<double>(gf(i));
      total += w;
      sy += w * m->GetVertex(i)[1];
    }
    double vy = 0.0;
    for (int i = 0; i < n; ++i) {
      const double w = static_cast<double>(gf(i));
      const double y = m->GetVertex(i)[1];
      vy += w * (y - sy / total) * (y - sy / total);
    }
    return std::sqrt(vy / total);
  };
  auto depthCentroid = [&](const mfem::ParGridFunction &gf) {
    const mfem::Mesh *m = gf.ParFESpace()->GetMesh();
    const int n = gf.Size();
    double total = 0.0, sy = 0.0;
    for (int i = 0; i < n; ++i) {
      const double w = static_cast<double>(gf(i));
      total += w;
      sy += w * m->GetVertex(i)[1];
    }
    return sy / total; // substrate centroid is at negative y (depth axis)
  };

  // withTed: full implant-damage coupling (TED pair + defect transport).
  // Baseline (withTed=false): dopant only, plain constant diffusivity
  // D_pair with NO interstitial supersaturation — the clean no-damage
  // comparison for the same seed and duration.
  auto runAnneal = [&](double t, bool withTed) {
    auto model = SmartPointer<Diffusion<double, 2>>::New();
    model->setMeshBounds({-2.0, 2.0, -1.0, 0.0});
    if (withTed) {
      model->seedFromBca(result);
      model->addModel(ImplantDamageCoupler<double>::makeTedPair(
          "Dopant", "Interstitial", /*D_pair=*/1e-10, /*C_Ieq=*/1e10));
      model->addModel(ImplantDamageCoupler<double>::makeDefectTransport(
          "Interstitial", /*D0=*/1e-8, /*Ea_eV=*/0.0));
      model->addModel(ImplantDamageCoupler<double>::makeDefectTransport(
          "Vacancy", /*D0=*/1e-8, /*Ea_eV=*/0.0));
    } else {
      model->seedDepthProfile("Dopant", result.dopant, result.depthMax);
      model->addConstantDiffusion("Dopant", /*D0=*/1e-10, /*Ea_eV=*/0.0);
    }
    model->setTemperature(1273.0);
    model->setTimeStep(1e3);
    Process<double, 2> process(domain, model, t);
    process.apply();
    return model;
  };

  const double t = 1e4;
  auto model = runAnneal(t, true);
  const double doseAfter = model->getDose("Dopant");
  const double iDose = model->getDose("Interstitial");
  const double vDose = model->getDose("Vacancy");
  const double centroid = depthCentroid(model->getSolution("Dopant"));
  const double wT = widthY(model->getSolution("Dopant"));

  auto model2 = runAnneal(2.0 * t, true);
  const double w2T = widthY(model2->getSolution("Dopant"));

  auto modelNoDamage = runAnneal(t, false);
  const double wNoDamage = widthY(modelNoDamage->getSolution("Dopant"));

  const double Rp = 10.0 * 0.0085 + 0.01; // model's projected range at 10 keV
  const double relGrowth = (w2T - wT) / wT;
  std::cout << "[process-seeding] dopantDose seeded=" << dopantDose
            << " after=" << doseAfter
            << " relErr=" << std::abs(doseAfter - dopantDose) / dopantDose
            << "\n";
  std::cout << "[process-seeding] depthCentroid(y)=" << centroid
            << " (Rp=" << Rp << ", -depthMax=" << -result.depthMax << ")\n";
  std::cout << "[process-seeding] widthY t=" << wT << " 2t=" << w2T
            << " relGrowth=" << relGrowth << "\n";
  std::cout << "[process-seeding] widthY with-damage=" << wT
            << " no-damage=" << wNoDamage << " ratio=" << wT / wNoDamage
            << "\n";
  std::cout << "[process-seeding] I dose seeded=" << iDoseSeed
            << " after=" << iDose << "  V dose seeded=" << vDoseSeed
            << " after=" << vDose << "\n";

  // (a) dose conservation is exact after the integral-restoring rescale.
  VC_TEST_ASSERT(std::abs(doseAfter - dopantDose) / dopantDose < 1e-9);
  // (b) the profile sits in the substrate, within the physical range.
  VC_TEST_ASSERT(centroid > -result.depthMax);
  VC_TEST_ASSERT(centroid < 0.0);
  // (c) TED (interstitial supersaturation from the seeded damage) broadens
  // the dopant profile along the depth axis: measurable growth at 2t.
  VC_TEST_ASSERT(w2T > wT * 1.001);
  // (c2) the discriminating check: implant damage accelerates the anneal —
  // width with the TED pair active exceeds the no-damage baseline.
  VC_TEST_ASSERT(wT > wNoDamage * 1.001);
  // (d) defect doses survive the solve (zero-flux boundaries).
  VC_TEST_ASSERT(iDose > 0.0);
  VC_TEST_ASSERT(vDose > 0.0);
  VC_TEST_ASSERT(std::abs(iDose - iDoseSeed) / iDoseSeed < 1e-6);
  VC_TEST_ASSERT(std::abs(vDose - vDoseSeed) / vDoseSeed < 1e-6);
}

#endif // VIENNAPS_HAS_MFEM

} // namespace viennacore

int main() {
#ifdef VIENNAPS_HAS_MFEM
  try {
    viennacore::TestImplantDamageSeeding();
    viennacore::TestProcessStepImplantSeeding();
    std::cout << "All implant damage coupling tests passed.\n";
    return 0;
  } catch (const std::exception &ex) {
    std::cerr << "TEST EXCEPTION: " << ex.what() << "\n";
    return 1;
  }
#else
  std::cout << "MFEM not available, skipping implant damage coupling tests.\n";
  return 0;
#endif
}
