#include <fstream>
#include <gds/psGDSReader.hpp>
#include <iostream>
#include <stdexcept>
#include <vcTestAsserts.hpp>

namespace viennacore {

using namespace viennaps;

// The test binary may be run by ctest (from its binary directory, where the
// build copies mask.gds next to it) or directly from the repository root.
static std::string findMaskFile() {
  for (const char *candidate : {"mask.gds", "examples/GDSReader/mask.gds",
                                "../../examples/GDSReader/mask.gds"}) {
    std::ifstream file(candidate, std::ios::binary);
    if (file.good())
      return candidate;
  }
  return "";
}

template <class NumericType, int D> void RunTest() {
  viennals::BoundaryConditionEnum boundaryConditions[D] = {
      viennals::BoundaryConditionEnum::REFLECTIVE_BOUNDARY,
      viennals::BoundaryConditionEnum::REFLECTIVE_BOUNDARY,
      viennals::BoundaryConditionEnum::INFINITE_BOUNDARY};

  const std::string maskFile = findMaskFile();
  VC_TEST_ASSERT(!maskFile.empty());
  std::cout << "mask file: " << maskFile << std::endl;

  // Read the layout at the sibling examples' resolution
  const NumericType gridDelta = 0.01;
  auto mask = SmartPointer<GDSGeometry<NumericType, D>>::New(gridDelta);
  mask->setBoundaryConditions(boundaryConditions);
  GDSReader<NumericType, D> reader(mask, maskFile);
  reader.apply();

  VC_TEST_ASSERT(mask->getNumberOfStructures() > 0);
  std::string layers;
  for (auto layer : mask->getAllLayers())
    layers += " " + std::to_string(layer);
  std::cout << "read mask.gds: structures = " << mask->getNumberOfStructures()
            << ", layers =" << layers << std::endl;
  const auto bb = mask->getBoundingBox();
  std::cout << "  bounds: (" << bb[0][0] << ", " << bb[0][1] << ") - ("
            << bb[1][0] << ", " << bb[1][1] << ")" << std::endl;
  VC_TEST_ASSERT(!mask->getAllLayers().empty());

  auto levelSet = mask->layerToLevelSet(0, 0., 0.15, true, false);
  VC_TEST_ASSERT(levelSet != nullptr);
  const auto numPoints = levelSet->getNumberOfPoints();
  std::cout << "layer 0 at gridDelta " << gridDelta
            << ": level set points = " << numPoints << std::endl;
  VC_TEST_ASSERT(numPoints > 0);

  // Regression: sub-grid boxes used to cause an access violation inside
  // addBox; they must now raise a clear error instead. mask.gds contains
  // boundary polygons only, so the sub-grid box is inserted explicitly.
  const NumericType coarseGridDelta = 0.1;
  auto coarseMask =
      SmartPointer<GDSGeometry<NumericType, D>>::New(coarseGridDelta);
  coarseMask->setBoundaryConditions(boundaryConditions);

  GDS::Structure<NumericType> structure;
  structure.name = "subgrid_box";
  structure.containsLayers.insert(0);
  // A valid 1 um x 1 um domain keeps the level set grid well formed; the
  // inserted box is only 0.05 um wide, i.e. below the grid delta.
  structure.elementBoundingBox = {{
      {NumericType(0.), NumericType(0.)},
      {NumericType(1.), NumericType(1.)},
  }};
  GDS::Element<NumericType> boxElement;
  boxElement.elementType = GDS::ElementType::elBox;
  boxElement.layer = 0;
  boxElement.pointCloud = {
      {NumericType(0.), NumericType(0.), NumericType(0.)},
      {NumericType(0.05), NumericType(0.), NumericType(0.)},
      {NumericType(0.05), NumericType(0.3), NumericType(0.)},
      {NumericType(0.), NumericType(0.3), NumericType(0.)}};
  structure.elements.push_back(boxElement);
  structure.boxElements = 1;
  coarseMask->insertNextStructure(structure);
  coarseMask->finalize();

  bool threw = false;
  try {
    coarseMask->layerToLevelSet(0, 0., 0.15, true, false);
  } catch (const std::runtime_error &e) {
    threw = true;
    std::cout << "sub-grid box at gridDelta " << coarseGridDelta
              << " (box 0.05 um x 0.3 um): threw std::runtime_error as expected"
              << std::endl;
    std::cout << "  message: " << e.what() << std::endl;
    VC_TEST_ASSERT(std::string(e.what()).find("0.1") != std::string::npos);
    VC_TEST_ASSERT(std::string(e.what()).find("0.05") != std::string::npos);
  }
  VC_TEST_ASSERT(threw);
  std::cout << "sub-grid box guard: PASSED" << std::endl;

  // Same file, same coarse grid delta: mask.gds contains boundary polygons
  // only, so this exercises the polygon-side guard (the path that actually
  // crashed before the fix).
  auto polygonMask =
      SmartPointer<GDSGeometry<NumericType, D>>::New(coarseGridDelta);
  polygonMask->setBoundaryConditions(boundaryConditions);
  GDSReader<NumericType, D>(polygonMask, maskFile).apply();
  bool polygonThrew = false;
  try {
    polygonMask->layerToLevelSet(0, 0., 0.15, true, false);
  } catch (const std::runtime_error &e) {
    polygonThrew = true;
    std::cout << "mask.gds layer 0 at gridDelta " << coarseGridDelta
              << " (smallest feature 0.05 um): threw std::runtime_error as "
                 "expected"
              << std::endl;
    std::cout << "  message: " << e.what() << std::endl;
    VC_TEST_ASSERT(std::string(e.what()).find("Polygon") != std::string::npos);
    VC_TEST_ASSERT(std::string(e.what()).find("0.1") != std::string::npos);
  }
  VC_TEST_ASSERT(polygonThrew);
  std::cout << "sub-grid polygon guard: PASSED" << std::endl;
}

} // namespace viennacore

int main() { VC_RUN_3D_TESTS }
