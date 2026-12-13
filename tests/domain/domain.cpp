#include <vcTestAsserts.hpp>

// Multiphysics Track 1 / Phase 1 smoke without full ViennaLS geometry includes.
#include "ProcessOrchestrator.hpp"
#include "fields/AmgclSolver.hpp"
#include "fields/BandLimitedSolver.hpp"
#include "fields/ChargedReactKernel.hpp"
#include "fields/DefectClusterKernel.hpp"
#include "fields/DepthProfileSeed.hpp"
#include "fields/DiffusionEngine.hpp"
#include "fields/DiffusionKernel.hpp"
#include "fields/DiffusionPhysics.hpp"
#include "fields/FermiDiffusionKernel.hpp"
#include "fields/GeometryFieldCoupler.hpp"
#include "fields/LocosDopingValidator.hpp"
#include "fields/MaterialPropertySystem.hpp"
#include "fields/MeshAttributes.hpp"
#include "fields/MfemElasticityKernel.hpp"
#include "fields/MovingMeshHandler.hpp"
#include "fields/PairDiffusionKernel.hpp"
#include "fields/ParameterDatabase.hpp"
#include "fields/PhysicsField.hpp"
#include "fields/SPERKernel.hpp"
#include "fields/StressKernel.hpp"
#include "fields/SundialsTimeIntegrator.hpp"
#include "models/psLithography.hpp"
#include "models/psMCBcaImplant.hpp"
#include "models/psSilicidation.hpp"
#include "process/psPhysicsFieldAdapter.hpp"
#include "psVersion.hpp"

#include "fields/PhysicsKernel.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace viennacore {

template <class NumericType, int D>
void RunTest() {
  using Field = viennaps::PhysicsField<NumericType>;
  using MatSys = viennaps::MaterialPropertySystem<NumericType>;

  auto field = std::make_shared<Field>();
  field->setProfileSize(32); // keep CVODE dense state modest
  auto mats = std::make_shared<MatSys>();
  mats->setArrhenius("Si", "Dopant_D", 0.1, 2.5);
  mats->setArrhenius("Si", "Interstitial_D", 10.0, 1.8);
  mats->setProperty("Si", "YoungModulus", 130.0);
  mats->setProperty("Si", "PoissonRatio", 0.28);
  mats->setProperty("Si", "GrowthStress", 300.0e6);

  // Dose integrity: size-1 inject must NOT inflate by profileSize
  {
    auto fDose = std::make_shared<Field>();
    fDose->setProfileSize(16);
    fDose->addDose("Probe", NumericType(3e6));
    auto d = fDose->getTotalDose("Probe");
    VC_TEST_ASSERT(std::abs(d - NumericType(3e6)) < NumericType(1e-3) * NumericType(3e6) + NumericType(1));
    // Not inflated to 16 * 3e6
    VC_TEST_ASSERT(d < NumericType(3e6) * NumericType(2));
    fDose->addDose("Probe", NumericType(1e6));
    VC_TEST_ASSERT(std::abs(fDose->getTotalDose("Probe") - NumericType(4e6)) <
                   NumericType(1e-3) * NumericType(4e6) + NumericType(1));
    fDose->setSpeciesDose("Probe", NumericType(5e5));
    VC_TEST_ASSERT(std::abs(fDose->getTotalDose("Probe") - NumericType(5e5)) < NumericType(1));
    std::cout << "[dose-check] size-1 addDose/setSpeciesDose conserved: Probe="
              << fDose->getTotalDose("Probe") << " (profileSize=16)\n";
  }

  // Implant-like seed
  std::vector<NumericType> profile(32, static_cast<NumericType>(1e12 / 32));
  field->injectImplantProfile("Dopant", profile);
  field->injectImplantProfile("Interstitial", profile);
  field->injectImplantProfile("Vacancy",
                              std::vector<NumericType>(32, static_cast<NumericType>(5e11 / 32)));
  VC_TEST_ASSERT(field->getTotalDose("Dopant") > 0);
  // Multi-bin inject conserves integral (~1e12)
  VC_TEST_ASSERT(std::abs(field->getTotalDose("Dopant") - NumericType(1e12)) <
                 NumericType(1e12) * NumericType(1e-6) + NumericType(1));
  VC_TEST_ASSERT(field->getStateSize() == field->getSpeciesOrder().size() * 32);

  // Pack / unpack round-trip
  {
    auto packed = field->packState();
    VC_TEST_ASSERT(packed.size() == field->getStateSize());
    auto dose0 = field->getTotalDose("Dopant");
    field->unpackState(packed);
    VC_TEST_ASSERT(std::abs(field->getTotalDose("Dopant") - dose0) < dose0 * NumericType(1e-6) + NumericType(1));
    std::cout << "[state-check] pack/unpack OK size=" << packed.size() << "\n";
  }

  // Geometry coupling (depth stack material map)
  {
    viennaps::GeometryFieldCoupler<NumericType> geo(field);
    geo.markFromDepthInterfaces(NumericType(0.15), NumericType(0.05));
    int matSurf = field->getMaterialAtNormalizedDepth(NumericType(0.02));
    int matBulk = field->getMaterialAtNormalizedDepth(NumericType(0.8));
    VC_TEST_ASSERT(matSurf == 3 || matSurf == 2); // mask or oxide near surface
    VC_TEST_ASSERT(matBulk == 1);                 // Si bulk
    std::cout << "[geo-check] surfaceMat=" << matSurf << " bulkMat=" << matBulk << "\n";
  }

  // MovingMeshHandler on a straight-sided mesh (no Nodes grid function).
  // MFEM attaches Nodes only to curved meshes and no production path calls
  // SetCurvature, so every handler must operate on the raw vertex
  // coordinates — they used to silently no-op here.
#ifdef VIENNAPS_HAS_MFEM
  {
    int mpiInitFlag = 0;
    MPI_Initialized(&mpiInitFlag);
    if (!mpiInitFlag)
      mfem::Mpi::Init();

    // displaceNodes: a uniform (0.1, 0) displacement must move all 9
    // vertices of a 2x2 unit-square quad mesh by exactly 0.1 in x.
    {
      auto serial = std::make_unique<mfem::Mesh>(
          mfem::Mesh::MakeCartesian2D(2, 2, mfem::Element::QUADRILATERAL,
                                      /*generate_edges=*/false, 1.0, 1.0));
      mfem::ParMesh pm(MPI_COMM_SELF, *serial);
      VC_TEST_ASSERT(pm.GetNodes() == nullptr); // straight-sided premise
      auto res = viennaps::MovingMeshHandler::displaceNodes(
          pm, [](const double *, double *u) {
            u[0] = 0.1;
            u[1] = 0.0;
          });
      VC_TEST_ASSERT(res.nodesDisplaced == 9);
      VC_TEST_ASSERT(std::abs(res.maxDisplacement - 0.1) < 1e-12);
      VC_TEST_ASSERT(std::abs(pm.GetVertex(0)[0] - 0.1) < 1e-12);
      VC_TEST_ASSERT(std::abs(pm.GetVertex(8)[0] - 1.1) < 1e-12);
      VC_TEST_ASSERT(std::abs(pm.GetVertex(8)[1] - 1.0) < 1e-12);
      std::cout << "[mesh-move-check] displaceNodes moved="
                << res.nodesDisplaced << " maxDisp=" << res.maxDisplacement
                << "\n";
    }

    // liftFreeSurface: top-row vertices (y = 1 >= 0.9) must lift by exactly
    // 0.2; the other rows must not move.
    {
      auto serial = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
          2, 2, mfem::Element::QUADRILATERAL, false, 1.0, 1.0));
      mfem::ParMesh pm(MPI_COMM_SELF, *serial);
      auto res = viennaps::MovingMeshHandler::liftFreeSurface(pm, 0.9, 0.2);
      VC_TEST_ASSERT(res.nodesDisplaced == 3);
      VC_TEST_ASSERT(std::abs(res.maxDisplacement - 0.2) < 1e-12);
      VC_TEST_ASSERT(std::abs(pm.GetVertex(6)[1] - 1.2) < 1e-12); // top row
      VC_TEST_ASSERT(std::abs(pm.GetVertex(3)[1] - 0.5) < 1e-12); // middle row
      VC_TEST_ASSERT(std::abs(pm.GetVertex(0)[1]) < 1e-12);       // bottom row
      std::cout << "[mesh-move-check] liftFreeSurface moved="
                << res.nodesDisplaced << "\n";
    }

    // laplacianSmooth: vertex 0 dragged to (0.2, 0) on a single-quad mesh
    // must relax toward the neighbour average ((1+0+1)/3, (0+1+1)/3) =
    // (2/3, 2/3); one Jacobi pass with weight 0.5 lands at
    // 0.5*(0.2, 0) + 0.5*(2/3, 2/3) = (13/30, 1/3).
    {
      auto serial = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
          1, 1, mfem::Element::QUADRILATERAL, false, 1.0, 1.0));
      mfem::ParMesh pm(MPI_COMM_SELF, *serial);
      viennaps::MovingMeshHandler::displaceNodes(
          pm, [](const double *x, double *u) {
            u[0] = (x[0] < 0.25 && x[1] < 0.25) ? 0.2 : 0.0;
            u[1] = 0.0;
          });
      const int it = viennaps::MovingMeshHandler::laplacianSmooth(pm, 1, 0.5);
      VC_TEST_ASSERT(it == 1);
      VC_TEST_ASSERT(std::abs(pm.GetVertex(0)[0] - 13.0 / 30.0) < 1e-12);
      VC_TEST_ASSERT(std::abs(pm.GetVertex(0)[1] - 1.0 / 3.0) < 1e-12);
      // Vertex 1 (1,0) relaxes toward ((0.2+0+1)/3, (0+1+1)/3): x = 0.7.
      VC_TEST_ASSERT(std::abs(pm.GetVertex(1)[0] - 0.7) < 1e-12);
      std::cout << "[mesh-move-check] laplacianSmooth v0=("
                << pm.GetVertex(0)[0] << "," << pm.GetVertex(0)[1] << ")\n";
    }

    // maxAspectRatio: square quads have edges 0.5 and diagonals
    // sqrt(0.5), so the proxy must be sqrt(2) — the old NULL-Nodes path
    // returned 1.0 here.
    {
      auto serial = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
          2, 2, mfem::Element::QUADRILATERAL, false, 1.0, 1.0));
      mfem::ParMesh pm(MPI_COMM_SELF, *serial);
      const double ar = viennaps::MovingMeshHandler::maxAspectRatio(pm);
      VC_TEST_ASSERT(std::isfinite(ar) && ar > 0);
      VC_TEST_ASSERT(std::abs(ar - std::sqrt(2.0)) < 1e-12);
      VC_TEST_ASSERT(!viennaps::MovingMeshHandler::needsRemesh(pm, 5.0));
      std::cout << "[mesh-move-check] maxAspectRatio=" << ar << "\n";
    }
  }
#endif

  // Depth-profile seeding validates the surface position: the seed is
  // placed at depth = -y and rescaled to the requested dose, so a domain
  // extending above the surface (top > 0) dilutes the seed and inflates the
  // covered half — previously accepted silently. Contract: surface at
  // depth-axis coordinate 0, substrate negative.
#ifdef VIENNAPS_HAS_MFEM
  {
    viennaps::MeshAttributes attrs;
    attrs.setAttributeName(1, "Si");
    const std::vector<NumericType> seedProfile = {2, 1, 0, 0};
    const NumericType seedDepth = 1;

    // Bad: y in [-1,1] — the domain reaches one unit above the surface.
    {
      auto mesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
          4, 4, mfem::Element::TRIANGLE, false, 2.0, 2.0));
      mesh->Transform([](const mfem::Vector &in, mfem::Vector &out) {
        out.SetSize(2);
        out(0) = in(0) - 1.0;
        out(1) = in(1) - 1.0;
      });
      viennaps::DiffusionPhysics<NumericType> physics;
      physics.addSpecies("Boron");
      viennaps::DiffusionEngine<NumericType, 2> engine;
      engine.setMesh(std::move(mesh), attrs);
      engine.setPhysics(physics);
      const std::array<NumericType, 4> badBounds = {-1, 1, -1, 1};
      bool threw = false;
      try {
        viennaps::projectDepthProfile(engine, "Boron", seedProfile, seedDepth,
                                      badBounds);
      } catch (const std::exception &e) {
        threw = true;
        VC_TEST_ASSERT(std::string(e.what()).find("surface") !=
                       std::string::npos);
        std::cout << "[seed-surface-check] rejected: " << e.what() << "\n";
      }
      VC_TEST_ASSERT(threw);
    }

    // Good: y in [-2,0], surface exactly at 0, deep enough for depth 1.
    // Bin centres sit at depths 0.125 and 0.375 (dz = 0.25), where the
    // piecewise-linear seed takes the exact profile values 2 and 1; the
    // dose-preserving rescale keeps that 2:1 ratio and pins the field
    // integral to sum(profile) = 3.
    {
      auto mesh = std::make_unique<mfem::Mesh>(mfem::Mesh::MakeCartesian2D(
          2, 16, mfem::Element::TRIANGLE, false, 1.0, 2.0));
      mesh->Transform([](const mfem::Vector &in, mfem::Vector &out) {
        out.SetSize(2);
        out(0) = in(0);
        out(1) = in(1) - 2.0;
      });
      viennaps::DiffusionPhysics<NumericType> physics;
      physics.addSpecies("Boron");
      viennaps::DiffusionEngine<NumericType, 2> engine;
      engine.setMesh(std::move(mesh), attrs);
      engine.setPhysics(physics);
      const std::array<NumericType, 4> bounds = {0, 1, -2, 0};
      const auto factor = viennaps::projectDepthProfile(
          engine, "Boron", seedProfile, seedDepth, bounds);
      VC_TEST_ASSERT(factor > 0);
      const auto &gf = engine.getSolution("Boron");
      const mfem::Mesh *m = gf.ParFESpace()->GetMesh();
      NumericType cShallow = 0, cMid = 0;
      for (int i = 0; i < gf.Size(); ++i) {
        const double y = m->GetVertex(i)[1];
        if (std::abs(y + 0.125) < 1e-9)
          cShallow = static_cast<NumericType>(gf(i));
        if (std::abs(y + 0.375) < 1e-9)
          cMid = static_cast<NumericType>(gf(i));
      }
      VC_TEST_ASSERT(cShallow > 0 && cMid > 0);
      VC_TEST_ASSERT(std::abs(cShallow - NumericType(2) * cMid) <=
                     cShallow * NumericType(1e-5));
      const auto dose = engine.getIntegral("Boron");
      VC_TEST_ASSERT(std::abs(dose - NumericType(3)) <=
                     NumericType(3) * NumericType(1e-5));
      std::cout << "[seed-surface-check] compliant: c(0.125)=" << cShallow
                << " c(0.375)=" << cMid << " dose=" << dose
                << " factor=" << factor << "\n";
    }
  }
#endif

  // Diffusion + Fermi + Pair + ChargedReact + stress
  {
    viennaps::DiffusionKernel<NumericType> k("Dopant", 1273.15);
    k.setPhysicsField(field);
    k.setMaterialProperties(mats);
    k.setup();
    k.evolve(30.0);
  }
  {
    viennaps::FermiDiffusionKernel<NumericType> k("Dopant", 1273.15, 1e18);
    k.setPhysicsField(field);
    k.setMaterialProperties(mats);
    k.setup();
    k.evolve(30.0);
  }
  {
    viennaps::PairDiffusionKernel<NumericType> k("Dopant", 1273.15);
    k.setPhysicsField(field);
    k.setMaterialProperties(mats);
    k.setup();
    k.evolve(10.0);
    VC_TEST_ASSERT(field->getTotalDose("PairBI") > 0);
    std::cout << "[pair-check] PairBI=" << field->getTotalDose("PairBI") << "\n";
  }
  {
    auto I0 = field->getTotalDose("Interstitial");
    auto V0 = field->getTotalDose("Vacancy");
    viennaps::ChargedReactKernel<NumericType> k(1273.15);
    k.setPhysicsField(field);
    k.setMaterialProperties(mats);
    k.setup();
    k.evolve(10.0);
    VC_TEST_ASSERT(field->getTotalDose("Interstitial") <= I0 + NumericType(1));
    VC_TEST_ASSERT(field->getTotalDose("Vacancy") <= V0 + NumericType(1));
    VC_TEST_ASSERT(field->getTotalDose("Vacancy") >= 0);
    std::cout << "[charged-check] I0=" << I0 << " V0=" << V0
              << " I=" << field->getTotalDose("Interstitial")
              << " V=" << field->getTotalDose("Vacancy") << "\n";
  }
  {
    // Fresh field for stress so totals are absolute, not N-inflated
    auto fS = std::make_shared<Field>();
    fS->setProfileSize(16);
    viennaps::ViscoelasticStressKernel<NumericType> k(1273.15);
    k.setPhysicsField(fS);
    k.setMaterialProperties(mats);
    k.setup();
    k.evolve(30.0);
    // GrowthStress = 0 + 300e6 * 0.01 * 30 = 9e7
    auto gs = fS->getTotalDose("GrowthStress");
    VC_TEST_ASSERT(std::abs(gs - NumericType(9e7)) < NumericType(9e7) * NumericType(0.01) + NumericType(1));
    // Must not be ~16x (1.44e9)
    VC_TEST_ASSERT(gs < NumericType(2e8));
    std::cout << "[stress-check] GrowthStress=" << gs << " (expect ~9e7, profileSize=16)\n";
    // Copy hydrostatic into main field for adapter later
    field->setSpeciesDose("HydrostaticStress", fS->getTotalDose("HydrostaticStress"));
    field->setSpeciesDose("GrowthStress", gs);
  }
  {
    viennaps::ElasticStressKernel<NumericType> k(1273.15);
    k.setPhysicsField(field);
    k.setMaterialProperties(mats);
    k.setMismatchStrain(NumericType(0.002));
    k.setup();
    k.evolve(30.0);
    VC_TEST_ASSERT(field->getTotalDose("ElasticStress") > 0);
    // Elastic absolute set: updated = 0 + target*min(1,3) with target ~ K*eps*1e9
    // Should be O(1e8..1e9), not *32
    VC_TEST_ASSERT(field->getTotalDose("ElasticStress") < NumericType(1e11));
    std::cout << "[elastic-check] ElasticStress=" << field->getTotalDose("ElasticStress")
              << "\n";
  }

  // --- Clustering models (recomb / 311 / bic / loop) ---
  {
    // Fresh non-negative I/V for recomb
    field->injectImplantProfile("Interstitial", profile);
    field->injectImplantProfile("Vacancy",
                                std::vector<NumericType>(32, static_cast<NumericType>(5e11 / 32)));

    auto I0 = field->getTotalDose("Interstitial");
    auto V0 = field->getTotalDose("Vacancy");
    VC_TEST_ASSERT(I0 > 0 && V0 > 0);

    auto recombBefore = field->getTotalDose("RecombinedIV");
    // Expected recomb amount from kernel formula: min(I,V)*0.15*min(dt,1) capped
    NumericType expectedRecomb =
        std::min(I0, V0) * NumericType(0.15) * std::min(NumericType(10), NumericType(1));
    expectedRecomb = std::min(expectedRecomb, std::min(I0, V0) * NumericType(0.9));

    viennaps::DefectClusterKernel<NumericType> recomb(1273.15, "recomb");
    recomb.setPhysicsField(field);
    recomb.setMaterialProperties(mats);
    recomb.setup();
    recomb.evolve(10.0);
    auto recombDose = field->getTotalDose("RecombinedIV") - recombBefore;
    VC_TEST_ASSERT(recombDose > 0);
    // Must not be inflated by profileSize (~32x)
    VC_TEST_ASSERT(recombDose < expectedRecomb * NumericType(3) + NumericType(1));
    VC_TEST_ASSERT(std::abs(recombDose - expectedRecomb) <
                   expectedRecomb * NumericType(0.05) + NumericType(1));
    VC_TEST_ASSERT(field->getTotalDose("Vacancy") >= 0);
    VC_TEST_ASSERT(field->getTotalDose("Interstitial") >= 0);
    std::cout << "[cluster-check] recomb: I0=" << I0 << " V0=" << V0
              << " RecombinedIV_delta=" << recombDose
              << " expected=" << expectedRecomb << "\n";

    field->injectImplantProfile("Interstitial", profile);
    viennaps::DefectClusterKernel<NumericType> c311(1273.15, "311");
    c311.setPhysicsField(field);
    c311.setMaterialProperties(mats);
    c311.setup();
    c311.evolve(10.0);
    VC_TEST_ASSERT(field->getTotalDose("Cluster311") > 0);
    std::cout << "[cluster-check] 311: Cluster311=" << field->getTotalDose("Cluster311")
              << "\n";

    field->injectImplantProfile("Dopant", profile);
    field->injectImplantProfile("Interstitial", profile);
    viennaps::DefectClusterKernel<NumericType> bic(1273.15, "bic");
    bic.setPhysicsField(field);
    bic.setMaterialProperties(mats);
    bic.setup();
    bic.evolve(10.0);
    VC_TEST_ASSERT(field->getTotalDose("BIC") > 0);
    std::cout << "[cluster-check] bic: BIC=" << field->getTotalDose("BIC") << "\n";

    field->injectImplantProfile("Interstitial", profile);
    viennaps::DefectClusterKernel<NumericType> loop(1273.15, "loop");
    loop.setPhysicsField(field);
    loop.setMaterialProperties(mats);
    loop.setup();
    loop.evolve(10.0);
    VC_TEST_ASSERT(field->getTotalDose("DislocationLoop") > 0);
    std::cout << "[cluster-check] loop: DislocationLoop="
              << field->getTotalDose("DislocationLoop") << "\n";
  }

  // Sundials with multi-kernel on packed field dofs
  {
    // Use a compact field for CVODE
    auto f2 = std::make_shared<Field>();
    f2->setProfileSize(16);
    f2->injectImplantProfile("Dopant", std::vector<NumericType>(16, NumericType(1e12 / 16)));
    f2->injectImplantProfile("Interstitial",
                             std::vector<NumericType>(16, NumericType(1e12 / 16)));
    f2->injectImplantProfile("Vacancy", std::vector<NumericType>(16, NumericType(5e11 / 16)));

    viennaps::SundialsTimeIntegrator<NumericType> integ;
    integ.setPhysicsField(f2);
    integ.setUseFieldState(true);
    auto kd = std::make_shared<viennaps::DiffusionKernel<NumericType>>("Dopant", 1273.15);
    auto kf = std::make_shared<viennaps::FermiDiffusionKernel<NumericType>>("Interstitial", 1273.15);
    auto kc = std::make_shared<viennaps::ChargedReactKernel<NumericType>>(1273.15);
    auto ks = std::make_shared<viennaps::ViscoelasticStressKernel<NumericType>>(1273.15);
    for (auto k : std::vector<std::shared_ptr<viennaps::PhysicsKernel<NumericType>>>{kd, kf, kc, ks}) {
      k->setPhysicsField(f2);
      k->setMaterialProperties(mats);
      integ.addKernel(k);
    }
    auto doseBefore = f2->getTotalDose("Dopant");
    integ.evolve(0.0, 60.0, 20.0);
    auto doseAfter = f2->getTotalDose("Dopant");
    VC_TEST_ASSERT(doseAfter > 0);
    VC_TEST_ASSERT(integ.lastNeq() == 48);
    VC_TEST_ASSERT(integ.lastCVODESucceeded());
    std::cout << "[cvode-field-check] Dopant dose " << doseBefore << " -> " << doseAfter
              << " stateSize=" << f2->getStateSize() << "\n";
  }

  // CVODE dense-state band 65..256: the subsampling cap is 256 and the
  // default PhysicsField profile is 128, so this band must integrate to tf.
  // A missing linear solver used to make every CVode call fail silently and
  // leave the field with a single 0.1*dt explicit pass.
  {
    auto f3 = std::make_shared<Field>();
    f3->setProfileSize(128);
    std::vector<NumericType> half(128, NumericType(0));
    for (int i = 0; i < 64; ++i)
      half[i] = NumericType(1e12 / 64.0);
    f3->injectImplantProfile("Dopant", half);

    viennaps::SundialsTimeIntegrator<NumericType> integ3;
    integ3.setPhysicsField(f3);
    integ3.setUseFieldState(true);
    auto k3 = std::make_shared<viennaps::DiffusionKernel<NumericType>>("Dopant",
                                                                       1273.15);
    k3->setPhysicsField(f3);
    integ3.addKernel(k3);
    const auto doseBefore3 = f3->getTotalDose("Dopant");
    integ3.evolve(0.0, 600.0, 20.0);
    const auto doseAfter3 = f3->getTotalDose("Dopant");
    VC_TEST_ASSERT(integ3.lastNeq() == 128);
    VC_TEST_ASSERT(integ3.lastCVODESucceeded());
    VC_TEST_ASSERT(std::abs(doseAfter3 - doseBefore3) <
                   doseBefore3 * NumericType(1e-4));

    // Reference: the same discrete operator (Dscale=1e-2) stepped explicitly
    // over the same 600 s in 30 x 20 s. Both paths must move the same dose
    // fraction across the interface; a silent short integration (0.1*dt)
    // would land near zero and fail the relative bound below.
    auto fRef = std::make_shared<Field>();
    fRef->setProfileSize(128);
    fRef->injectImplantProfile("Dopant", half);
    auto kRef = std::make_shared<viennaps::DiffusionKernel<NumericType>>(
        "Dopant", 1273.15);
    kRef->setPhysicsField(fRef);
    kRef->setup();
    for (int i = 0; i < 30; ++i)
      kRef->evolve(NumericType(20.0));

    auto upperFraction = [](const Field &f) {
      const auto &p = f.getProfile("Dopant");
      NumericType upper = 0, total = 0;
      for (std::size_t i = 0; i < p.size(); ++i) {
        total += p[i];
        if (i >= p.size() / 2)
          upper += p[i];
      }
      return total > 0 ? upper / total : NumericType(0);
    };
    const auto fracCvode = upperFraction(*f3);
    const auto fracRef = upperFraction(*fRef);
    VC_TEST_ASSERT(fracRef > NumericType(1e-3));
    VC_TEST_ASSERT(std::abs(fracCvode - fracRef) < fracRef * NumericType(0.25));
    std::cout << "[cvode-band-check] neq=" << integ3.lastNeq()
              << " cvodeOk=" << integ3.lastCVODESucceeded() << " dose "
              << doseBefore3 << " -> " << doseAfter3
              << " upperFrac cvode=" << fracCvode << " ref=" << fracRef << "\n";
  }

  // --- Oxidation adapter (field-only path for OED / dopant / stress hooks) ---
  {
    viennaps::PhysicsFieldAdapter<NumericType, 2> adapter(field, mats);
    adapter.setOEDDosePerStep(static_cast<NumericType>(1e11));
    adapter.applyToOxidationFieldOnly();
    auto factor = adapter.getDopantEnhancedOxidationFactor();
    auto stress = adapter.getHydrostaticStressForOxidation();
    VC_TEST_ASSERT(factor >= 1);
    std::cout << "[adapter-check] pre: dopantFactor=" << factor << " stress=" << stress
              << "\n";

    auto I_before = field->getTotalDose("Interstitial");
    adapter.updateFromOxidationFieldOnly(static_cast<NumericType>(1.5));
    auto I_after = field->getTotalDose("Interstitial");
    auto oed = field->getTotalDose("OxidationDefects");
    auto lastOED = adapter.getLastOEDDose();
    VC_TEST_ASSERT(I_after > I_before);
    VC_TEST_ASSERT(oed > 0);
    VC_TEST_ASSERT(lastOED > 0);
    // OED dose conserved: OxidationDefects ≈ lastOED (single inject)
    VC_TEST_ASSERT(std::abs(oed - lastOED) < lastOED * NumericType(0.05) + NumericType(1));
    // I increase ≈ lastOED (not *32)
    VC_TEST_ASSERT(std::abs((I_after - I_before) - lastOED) < lastOED * NumericType(0.05) + NumericType(1));
    std::cout << "[adapter-check] OED: I_before=" << I_before << " I_after=" << I_after
              << " OxidationDefects=" << oed
              << " lastOEDDose=" << lastOED << "\n";

    adapter.syncStressToOxidation();
    adapter.syncStressFromOxidation(static_cast<NumericType>(1e6));
  }

  // Orchestrator multi-step
  {
    auto f3 = std::make_shared<Field>();
    f3->setProfileSize(16);
    viennaps::ProcessOrchestrator<NumericType, 2> orch;
    orch.runMultiStepExample(f3, mats, NumericType(100));
    VC_TEST_ASSERT(f3->getTotalDose("Dopant") > 0);
    std::cout << "[orchestrator-check] multi-step OK Dopant=" << f3->getTotalDose("Dopant")
              << " OED-ish I=" << f3->getTotalDose("Interstitial") << "\n";
  }

  // ========== Deferred Phase 1–2 items ==========
  // MC BCA implant: channeling + cascade
  {
    auto fB = std::make_shared<Field>();
    fB->setProfileSize(64);
    viennaps::MCBcaImplant<NumericType, 2> bca;
    bca.setEnergy(40);
    bca.setDose(static_cast<NumericType>(1e13));
    bca.setTilt(0);
    bca.setCrystalMode("crystal");
    bca.setChannelAxis("110");
    bca.setNumIons(64);
    bca.setSeed(7);
    auto res = bca.applyFieldOnly(*fB);
    VC_TEST_ASSERT(fB->getTotalDose("Dopant") > 0);
    VC_TEST_ASSERT(fB->getTotalDose("NuclearDeposition") > 0);
    VC_TEST_ASSERT(fB->getTotalDose("CascadeIons") > 0);
    VC_TEST_ASSERT(res.channeledFraction > 0);
    VC_TEST_ASSERT(res.totalCascadePairs > 0);
    std::cout << "[bca-check] dopant=" << fB->getTotalDose("Dopant")
              << " cascade=" << res.totalCascadePairs
              << " channelFrac=" << res.channeledFraction
              << " amorph=" << fB->getTotalDose("AmorphousFraction") << "\n";
  }

  // MFEM vector elasticity + stress tensor species
  {
    auto fE = std::make_shared<Field>();
    fE->setProfileSize(16);
    fE->initMeshFromBounds(0, 1, 0, 1, 12, 12);
    viennaps::MfemElasticityKernel<NumericType> ek(1273.15);
    ek.setPhysicsField(fE);
    ek.setMaterialProperties(mats);
    ek.setMismatchStrain(NumericType(0.002));
    ek.setTractionMagnitude(NumericType(5));
    ek.setup();
    ek.evolve(1.0);
    VC_TEST_ASSERT(fE->getTotalDose("VonMisesStress") > 0);
    VC_TEST_ASSERT(fE->getTotalDose("StressXX") != 0 || fE->getTotalDose("HydrostaticStress") > 0);
    std::cout << "[mfem-elastic-check] vonMises="
              << fE->getTotalDose("VonMisesStress")
              << " usedMFEM=" << (ek.usedMFEMSolve() ? 1 : 0)
              << " StressXX=" << fE->getTotalDose("StressXX") << "\n";
  }

  // Traction attribute: setTractionAttribute(1) must restrict the traction
  // load to boundary attribute 1 — the marker was previously never passed
  // to AddBoundaryIntegrator, so the attribute was a dead knob and traction
  // always loaded ALL boundaries (including the pinned essential one).
#ifdef VIENNAPS_HAS_MFEM
  {
    auto makeField = [&]() {
      auto f = std::make_shared<Field>();
      f->setProfileSize(16);
      f->initMeshFromBounds(0, 1, 0, 1, 12, 12);
      return f;
    };
    auto fAll = makeField();
    viennaps::MfemElasticityKernel<NumericType> all(1273.15);
    all.setPhysicsField(fAll);
    all.setMaterialProperties(mats);
    all.setMismatchStrain(NumericType(0.002));
    all.setTractionMagnitude(NumericType(5));
    all.setup();
    all.evolve(1.0);

    auto fAttr = makeField();
    viennaps::MfemElasticityKernel<NumericType> attr1(1273.15);
    attr1.setPhysicsField(fAttr);
    attr1.setMaterialProperties(mats);
    attr1.setMismatchStrain(NumericType(0.002));
    attr1.setTractionMagnitude(NumericType(5));
    attr1.setTractionAttribute(1);
    attr1.setup();
    attr1.evolve(1.0);

    VC_TEST_ASSERT(all.usedMFEMSolve());
    VC_TEST_ASSERT(attr1.usedMFEMSolve());
    VC_TEST_ASSERT(fAttr->getTotalDose("VonMisesStress") > 0);
    VC_TEST_ASSERT(fAttr->getTotalDose("StressXX") != 0);
    // Restricting the load to the bottom edge changes the load vector and
    // hence the recovered stress vs traction on every boundary.
    VC_TEST_ASSERT(fAttr->getTotalDose("VonMisesStress") !=
                   fAll->getTotalDose("VonMisesStress"));
    std::cout << "[mfem-traction-check] allBoundaries="
              << fAll->getTotalDose("VonMisesStress")
              << " attr1=" << fAttr->getTotalDose("VonMisesStress")
              << " usedMFEM=" << (attr1.usedMFEMSolve() ? 1 : 0) << "\n";
  }
#endif

  // amgcl / Jacobi-CG profile diffusion solve (zero-flux ends conserve dose)
  {
    std::vector<NumericType> prof(32, 0);
    prof[8] = NumericType(1e12);
    const NumericType doseBefore = NumericType(1e12);
    auto ar = viennaps::solveProfileDiffusion(prof, NumericType(0.25));
    VC_TEST_ASSERT(ar.ok);
    NumericType sum = 0;
    for (auto v : prof)
      sum += v;
    VC_TEST_ASSERT(std::abs(sum - doseBefore) < doseBefore * NumericType(1e-4));
    // A uniform profile must stay uniform: absorbing end rows (1+2a at the
    // boundary) would decay both end bins and lose ~2% of the dose here.
    std::vector<NumericType> uniform(32, NumericType(1.0));
    auto arU = viennaps::solveProfileDiffusion(uniform, NumericType(0.25));
    VC_TEST_ASSERT(arU.ok);
    NumericType sumU = 0;
    for (auto v : uniform)
      sumU += v;
    VC_TEST_ASSERT(std::abs(sumU - NumericType(32)) < NumericType(1e-2));
    std::cout << "[amgcl-check] ok=" << ar.ok << " usedAmgcl=" << ar.usedAmgcl
              << " iters=" << ar.iters << " residual=" << ar.residual
              << " sum=" << sum << " uniformSum=" << sumU << "\n";
  }

  // Domain material-map live coupling (layer stack sampler)
  {
    auto fM = std::make_shared<Field>();
    fM->setProfileSize(32);
    viennaps::GeometryFieldCoupler<NumericType> geo(fM);
    std::vector<std::pair<int, NumericType>> layers = {
        {3, NumericType(0.05)}, // mask
        {2, NumericType(0.15)}, // oxide
        {1, NumericType(0.80)}, // Si
    };
    int counted = geo.markFromLayerStack(layers);
    VC_TEST_ASSERT(counted > 0);
    VC_TEST_ASSERT(fM->getMaterialAtNormalizedDepth(NumericType(0.02)) == 3);
    VC_TEST_ASSERT(fM->getMaterialAtNormalizedDepth(NumericType(0.10)) == 2);
    VC_TEST_ASSERT(fM->getMaterialAtNormalizedDepth(NumericType(0.50)) == 1);
    std::cout << "[material-map-check] bins=" << counted
              << " surface=" << fM->getMaterialAtNormalizedDepth(NumericType(0.02))
              << " bulk=" << fM->getMaterialAtNormalizedDepth(NumericType(0.5)) << "\n";
  }

  // LOCOS doping qualitative regression
  {
    viennaps::LocosDopingValidator<NumericType> locos;
    auto rep = locos.run();
    VC_TEST_ASSERT(rep.ok);
    VC_TEST_ASSERT(rep.oxideOpen > rep.oxideUnderMask);
    VC_TEST_ASSERT(rep.oedDeltaI > 0);
    std::cout << "[locos-check] ok=" << rep.ok << " beak=" << rep.beakLength
              << " " << rep.message << "\n";
  }

  // 3D mesh + band-limited solve
  {
    auto f3d = std::make_shared<Field>();
    f3d->setProfileSize(32);
    f3d->injectImplantProfile("Dopant",
                              std::vector<NumericType>(32, NumericType(1e12 / 32)));
    viennaps::BandLimitedSolver<NumericType> band;
    band.setDimension(3);
    band.setBand(NumericType(0.25), NumericType(0.75));
    band.initMesh(*f3d, 8);
#ifdef VIENNAPS_HAS_MFEM
    VC_TEST_ASSERT(f3d->getMeshDimension() == 3);
#endif
    auto br = band.diffuseSpeciesBand(*f3d, "Dopant", NumericType(0.2));
    VC_TEST_ASSERT(br.ok);
    VC_TEST_ASSERT(band.getLastActive() < band.getLastTotal());
    VC_TEST_ASSERT(band.getLastActive() > 0);
    std::cout << "[band3d-check] dimMesh=" << f3d->getMeshDimension()
              << " active=" << band.getLastActive() << "/" << band.getLastTotal()
              << " amgcl=" << br.usedAmgcl << "\n";
  }

  // Phase 2: Parameter DB inheritance + blend
  {
    viennaps::ParameterDatabase<NumericType> db;
    VC_TEST_ASSERT(db.parentCount() > 0);
    auto dSi = db.get("Si", "YoungModulus");
    auto dPoly = db.get("PolySi", "YoungModulus");
    VC_TEST_ASSERT(dPoly > 0);
    auto blend = db.blend("Si", "SiO2", "YoungModulus", NumericType(0.5));
    VC_TEST_ASSERT(blend > 0);
    std::cout << "[paramdb-check] Si.E=" << dSi << " PolySi.E=" << dPoly
              << " blendSiSiO2=" << blend << " parents=" << db.parentCount() << "\n";
  }

  // Phase 2: SPER
  {
    auto fS = std::make_shared<Field>();
    fS->setProfileSize(16);
    fS->addDose("AmorphousFraction", NumericType(1e12));
    fS->addDose("Dopant", NumericType(1e12));
    viennaps::SPERKernel<NumericType> sper(873.15);
    sper.setPhysicsField(fS);
    sper.setMaterialProperties(mats);
    sper.setup();
    sper.evolve(10.0);
    VC_TEST_ASSERT(sper.getLastRegrown() > 0);
    VC_TEST_ASSERT(fS->getTotalDose("EOR_Defects") > 0);
    VC_TEST_ASSERT(fS->getTotalDose("CrystallineFraction") > 0);
    std::cout << "[sper-check] regrown=" << sper.getLastRegrown()
              << " EOR=" << fS->getTotalDose("EOR_Defects") << "\n";
  }

  // Phase 2: Silicidation
  {
    auto fSi = std::make_shared<Field>();
    fSi->setProfileSize(16);
    fSi->addDose("Dopant", NumericType(1e13));
    auto db = std::make_shared<viennaps::ParameterDatabase<NumericType>>();
    viennaps::SilicidationModel<NumericType> sil("NiSi", 773.15);
    sil.setParameterDatabase(db);
    sil.setMetalDose(NumericType(1e15));
    sil.setTime(60);
    auto th = sil.evolve(*fSi);
    VC_TEST_ASSERT(th > 0);
    VC_TEST_ASSERT(fSi->getTotalDose("SilicideThickness") > 0);
    std::cout << "[silicide-check] thickness=" << th
              << " stress=" << fSi->getTotalDose("SilicideStress") << "\n";
  }

  // Phase 2: Lithography aerial/mask
  {
    auto fL = std::make_shared<Field>();
    fL->setProfileSize(64);
    viennaps::LithographyModel<NumericType> litho;
    litho.setWavelength(193);
    litho.setNA(0.93);
    litho.setThreshold(0.3);
    litho.setLineWidth(0.08);
    litho.setPitch(0.16);
    litho.setNumLines(3);
    litho.apply(*fL, 64);
    VC_TEST_ASSERT(fL->getTotalDose("AerialImage") > 0);
    VC_TEST_ASSERT(fL->getTotalDose("LithoMask") > 0);
    VC_TEST_ASSERT(litho.getOpenFraction() > 0 && litho.getOpenFraction() < 1);
    std::cout << "[litho-check] openFraction=" << litho.getOpenFraction()
              << " maskDose=" << fL->getTotalDose("LithoMask") << "\n";
  }

  // Debug/CRT note compile-time marker
  {
#ifdef VIENNAPS_MFEM_CRT_NOTE
    std::cout << "[crt-check] VIENNAPS_MFEM_CRT_NOTE defined (Release↔Release mfem)\n";
#else
    std::cout << "[crt-check] MFEM CRT note not defined (MFEM missing or non-MSVC)\n";
#endif
  }

  std::cout << "[domain test] Track 1 physics smoke passed (field-dofs CVODE + pair/charged + "
               "elastic + geo + clustering + adapter + orchestrator).\n";
  std::cout << "[domain test] Deferred Phase1-2 markers: bca-check mfem-elastic-check "
               "amgcl-check material-map-check locos-check band3d-check paramdb-check "
               "sper-check silicide-check litho-check crt-check OK\n";
  std::cout << "[domain test] Multiphysics validation markers: dose-check state-check geo-check "
               "pair-check charged-check stress-check elastic-check cluster-check "
               "cvode-field-check adapter-check orchestrator-check OK\n";
}

} // namespace viennacore

int main() {
  std::cout << "Running ViennaPS version: " << viennaps::version << std::endl;
  std::cout << "Major: " << viennaps::versionMajor
            << ", Minor: " << viennaps::versionMinor
            << ", Patch: " << viennaps::versionPatch << std::endl;
  VC_RUN_ALL_TESTS
}
