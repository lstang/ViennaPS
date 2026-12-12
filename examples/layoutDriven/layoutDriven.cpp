#include <gds/psGDSReader.hpp>
#include <models/psIsotropicProcess.hpp>
#include <process/psProcess.hpp>
#include <psDomain.hpp>

#include <filesystem>
#include <iostream>
#include <string>

namespace ps = viennaps;
namespace ls = viennals;

int main(int argc, char **argv) {
  using NumericType = double;
  constexpr int D = 3;

  ps::Logger::setLogLevel(ps::LogLevel::INFO);

  // GDS input file; optional first command-line argument. The default
  // expects "mask.gds" in the working directory: `configure_file` in this
  // example's CMakeLists places it in the example's build directory, so run
  // the binary from there (build/examples/layoutDriven).
  const std::string gdsFile = (argc > 1) ? argv[1] : "mask.gds";
  if (!std::filesystem::exists(gdsFile)) {
    std::cerr << "layoutDriven: GDS input '" << gdsFile
              << "' not found. Run the example from its build directory "
                 "(build/examples/layoutDriven) or pass the file as the first "
                 "argument."
              << std::endl;
    return 1;
  }

  // All lengths are in micrometers: the GDS reader converts GDSII database
  // units to micrometers (db unit of mask.gds is 1 nm), so the derived domain
  // is in micrometers as well. mask.gds is a nano-scale layout (~0.75 x 0.5 um
  // with ~0.05 um wide bars), so gridDelta must resolve the smallest feature.
  // The process parameters are illustrative, not calibrated.
  constexpr NumericType gridDelta = 0.01; // level-set grid spacing
  constexpr NumericType maskHeight = 0.15;
  constexpr NumericType maskPadding = 0.1;
  constexpr NumericType etchRate = 0.05; // substrate etch rate (um/s)
  constexpr NumericType etchTime = 2.;   // -> 0.1 um etch depth
  constexpr int maskLayer = 0;           // GDS layer defining the mask openings

  ls::BoundaryConditionEnum boundaryConds[D] = {
      ls::BoundaryConditionEnum::REFLECTIVE_BOUNDARY,
      ls::BoundaryConditionEnum::REFLECTIVE_BOUNDARY,
      ls::BoundaryConditionEnum::INFINITE_BOUNDARY};

  // ---------------------------------------------------------------------------
  // 1. Read the GDS layout.
  // ---------------------------------------------------------------------------
  auto mask = ps::SmartPointer<ps::GDSGeometry<NumericType, D>>::New(
      gridDelta, boundaryConds);
  mask->setBoundaryPadding(maskPadding, maskPadding);
  ps::GDSReader<NumericType, D>(mask, gdsFile).apply();

  std::cout << "Read layout '" << gdsFile
            << "': " << mask->getNumberOfStructures()
            << " structure(s), layers";
  for (auto layer : mask->getAllLayers()) {
    std::cout << " " << layer;
  }
  std::cout << std::endl;
  mask->printBounds();

  // ---------------------------------------------------------------------------
  // 2. Build the level-set domain from the layout: Si substrate plus a hard
  //    mask (Si3N4) patterned by GDS layer `maskLayer`.
  //
  //    GAPS (by design of the current layout support):
  //    - GDSII stores the 2D mask outline only. `layerToLevelSet` extrudes
  //      that outline into a prismatic slab; the vertical dimensions
  //      (substrate depth, maskHeight) are NOT layout information and are
  //      chosen here.
  //    - GDSII carries no material or stack semantics. The mapping "layer 0
  //      defines the openings of the Si3N4 etch mask" is a convention of
  //      this example, not data from the file.
  // ---------------------------------------------------------------------------
  auto geometry = ps::SmartPointer<ps::Domain<NumericType, D>>::New();

  // Substrate plane at z = 0 (material below the plane), sized by the layout
  // bounds.
  auto bounds = mask->getBounds();
  NumericType origin[D] = {0., 0., 0.};
  NumericType normal[D] = {0., 0., 1.};
  auto substrate = ps::SmartPointer<ls::Domain<NumericType, D>>::New(
      bounds, boundaryConds, gridDelta);
  ls::MakeGeometry<NumericType, D>(
      substrate,
      ps::SmartPointer<ls::Plane<NumericType, D>>::New(origin, normal))
      .apply();
  geometry->insertNextLevelSetAsMaterial(substrate, ps::Material::Si);

  // Patterned hard mask: mask=true inverts the extruded layer, so the drawn
  // polygons on `maskLayer` become the openings of the Si3N4 mask, through
  // which the substrate is etched below.
  auto hardMask = mask->layerToLevelSet(maskLayer, 0., maskHeight,
                                        /*mask=*/true, /*blurLayer=*/false);
  geometry->insertNextLevelSetAsMaterial(hardMask, ps::Material::Si3N4);

  geometry->saveVolumeMesh("layoutDriven_initial");

  // ---------------------------------------------------------------------------
  // 3. Layout-driven process step: mask-protected isotropic etch. Si etches
  //    isotropically at `etchRate`; the layout-derived Si3N4 mask has rate 0,
  //    so the lateral pattern of the etch comes from the GDS layout.
  // ---------------------------------------------------------------------------
  std::cout << "Etching for " << etchTime << " s at " << etchRate
            << " um/s (mask material: Si3N4, rate 0)" << std::endl;
  auto process = ps::Process<NumericType, D>{};
  process.setDomain(geometry);
  process.setProcessModel(
      ps::SmartPointer<ps::IsotropicProcess<NumericType, D>>::New(
          etchRate, ps::Material::Si3N4));
  process.setProcessDuration(etchTime);
  process.apply();

  // ---------------------------------------------------------------------------
  // 4. Save the result.
  // ---------------------------------------------------------------------------
  geometry->saveVolumeMesh("layoutDriven_etched");

  std::cout << "Saved volume meshes 'layoutDriven_initial' and "
               "'layoutDriven_etched'."
            << std::endl;

  return 0;
}
