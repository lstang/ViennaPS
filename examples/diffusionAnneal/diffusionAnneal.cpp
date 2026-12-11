/// diffusionAnneal — Gaussian boron anneal driven by the
/// `viennaps::Diffusion` process model (MFEM diffusion engine) and saved as
/// a volume mesh.
///
/// Requires a ViennaPS build with MFEM enabled (VIENNAPS_HAS_MFEM).

#include <models/psDiffusion.hpp>
#include <psDomain.hpp>

#include <geometries/psMakePlane.hpp>
#include <process/psProcess.hpp>

#include <array>
#include <iostream>

int main() {
#ifdef VIENNAPS_HAS_MFEM
  using namespace viennaps;

  // The converted mesh is a slab: the level-set growth axis (y) is one cell
  // each side of the surface, so the Gaussian is placed on the surface plane.
  auto domain = Domain<double, 2>::New();
  MakePlane<double, 2>(domain, /*gridDelta=*/0.05, /*xExtent=*/4.0,
                       /*yExtent=*/2.0, /*baseHeight=*/0.0,
                       /*periodic=*/false, /*material=*/Material::Si)
      .apply();

  auto model = SmartPointer<Diffusion<double, 2>>::New();
  model->addSpecies("Boron");
  model->addConstantDiffusion("Boron", /*D0=*/0.02, /*Ea_eV=*/0.0);
  model->setTemperature(1100.0); // kelvin
  model->setTimeStep(0.05);
  model->setGaussianInitialCondition("Boron", /*amplitude=*/1.0,
                                     /*center=*/std::array<double, 2>{0.0, 0.0},
                                     /*sigma=*/0.2);

  Process<double, 2> process(domain, model, /*duration=*/1.0);
  process.apply();

  std::cout << "Boron dose after anneal: " << model->getDose("Boron")
            << std::endl;
  domain->saveVolumeMesh("diffusionAnneal");
#else
  std::cout << "This example requires an MFEM-enabled ViennaPS build "
               "(VIENNAPS_HAS_MFEM undefined)."
            << std::endl;
#endif
  return 0;
}
