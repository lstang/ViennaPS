// cmp.cpp — CMP Preston planarization model tests (GAP_ANALYSIS §4.4).
#include <geometries/psMakeTrench.hpp>
#include <lsTestAsserts.hpp>
#include <models/psCMP.hpp>
#include <process/psProcess.hpp>
#include <psDomain.hpp>
#include <vcTestAsserts.hpp>

#include <iostream>

namespace viennacore {

using namespace viennaps;

template <typename NumericType, int D>
Vec3D<NumericType> makeCoord(NumericType x, NumericType h) {
  Vec3D<NumericType> c{NumericType(0), NumericType(0), NumericType(0)};
  c[D - 1] = h;
  c[0] = x;
  return c;
}

template <class NumericType, int D> void RunTest() {
  using impl::CmpVelocityField;
  constexpr NumericType eps = NumericType(1e-9);

  // --- Test 1: Preston rate law + pattern-density modulation + hard stops.
  {
    // base rate = K_p * P * v_rel = 0.1 um/s; α = 0.5; L_p = 1.0 um;
    // reference height = 5.0 um.
    const std::vector<std::pair<Material, NumericType>> polish = {
        {Material::SiO2, NumericType(1.0)}, {Material::Mask, NumericType(2.0)}};
    const std::vector<Material> hardStop = {Material::Si};
    CmpVelocityField<NumericType, D> vf(
        /*prestonRate=*/NumericType(0.1),
        /*alpha=*/NumericType(0.5),
        /*planarizationLength=*/NumericType(1.0),
        /*refHeight=*/NumericType(5.0), polish, hardStop);

    // Protrusion (h=6) polishes faster than depression (h=4):
    // V(6) = 0.1*(1+0.5*1) = 0.15 ; V(4) = 0.1*(1-0.5*1) = 0.05.
    const auto vProtrusion = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(6)),
        static_cast<int>(Material::SiO2),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    const auto vDepression = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(4)),
        static_cast<int>(Material::SiO2),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    VC_TEST_ASSERT(std::abs(vProtrusion - NumericType(0.15)) < eps);
    VC_TEST_ASSERT(std::abs(vDepression - NumericType(0.05)) < eps);
    VC_TEST_ASSERT(vProtrusion > vDepression);

    // Selectivity: Mask (sel 2.0) at the reference height → 0.2.
    const auto vMask = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(5)),
        static_cast<int>(Material::Mask),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    VC_TEST_ASSERT(std::abs(vMask - NumericType(0.2)) < eps);

    // Hard stop: Si never polishes.
    const auto vSi = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(6)),
        static_cast<int>(Material::Si),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    VC_TEST_ASSERT(std::abs(vSi) < eps);

    // Non-polish material (e.g. Undefined / metal not in list) → 0.
    const auto vOther = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(6)),
        static_cast<int>(Material::W),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    VC_TEST_ASSERT(std::abs(vOther) < eps);

    // Clamp: h=20 → f = 1+0.5*15 = 8.5 → clamped to 2.0 → V = 0.2.
    const auto vHigh = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(20)),
        static_cast<int>(Material::SiO2),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    VC_TEST_ASSERT(std::abs(vHigh - NumericType(0.2)) < eps);

    // Clamp: h=-10 → f = 1-0.5*15 = -6.5 → clamped to 0.1 → V = 0.01.
    const auto vLow = vf.getScalarVelocity(
        makeCoord<NumericType, D>(NumericType(0), NumericType(-10)),
        static_cast<int>(Material::SiO2),
        {NumericType(0), NumericType(1), NumericType(0)}, 0);
    VC_TEST_ASSERT(std::abs(vLow - NumericType(0.01)) < eps);
  }

  // --- Test 2: integration — CMP polishes a Mask-on-SiO2 bump stack.
  {
    auto domain = Domain<NumericType, D>::New();
    domain->setup(NumericType(0.5), NumericType(20.0), NumericType(30.0));
    std::vector<typename MakeTrench<NumericType, D>::MaterialLayer> layers = {
        {10., 3., 5., Material::Si, false},
        {15., 4., 0., Material::SiO2, false},
        {5., 2., 10., Material::Mask, true}};
    MakeTrench<NumericType, D>(domain, layers, false).apply();
    VC_TEST_ASSERT(domain->getLevelSets().size() == 3);

    auto model = SmartPointer<CMP<NumericType, D>>::New();
    model->setPrestonCoefficient(NumericType(1e-3));
    model->setPressure(NumericType(5.));
    model->setRelativeVelocity(NumericType(1.));
    model->setPatternDensity(NumericType(0.5), NumericType(1.));
    model->setReferenceHeight(NumericType(12.));
    model->addPolishingMaterial(Material::SiO2, NumericType(1.));
    model->addPolishingMaterial(Material::Mask, NumericType(1.5));
    model->setHardStopMaterials({Material::Si});

    Process<NumericType, D>(domain, model, /*duration=*/NumericType(40.))
        .apply();

    VC_TEST_ASSERT(domain->getLevelSets().size() == 3);
    VC_TEST_ASSERT(domain->getMaterialMap());
    VC_TEST_ASSERT(domain->getMaterialMap()->size() == 3);
    LSTEST_ASSERT_VALID_LS(domain->getLevelSets().back(), NumericType, D);
  }

  // --- Test 3: process metadata is refreshed by late mutator calls.
  {
    auto model = SmartPointer<CMP<NumericType, D>>::New();
    model->setPressure(NumericType(7.));
    model->setRelativeVelocity(NumericType(2.));
    model->setPrestonCoefficient(NumericType(1e-3));
    model->setReferenceHeight(NumericType(4.));

    auto before = model->getProcessMetaData();
    std::cout << "[cmp] metadata entries before addPolishingMaterial: "
              << before.size() << std::endl;
    VC_TEST_ASSERT(before.size() == 4);
    VC_TEST_ASSERT(std::abs(before.at("Pressure")[0] - NumericType(7.)) < eps);
    VC_TEST_ASSERT(
        std::abs(before.at("RelativeVelocity")[0] - NumericType(2.)) < eps);
    VC_TEST_ASSERT(
        std::abs(before.at("PrestonCoefficient")[0] - NumericType(1e-3)) < eps);
    VC_TEST_ASSERT(std::abs(before.at("ReferenceHeight")[0] - NumericType(4.)) <
                   eps);

    // Late configuration: metadata must grow and match, not stay stale.
    model->addPolishingMaterial(Material::SiO2, NumericType(1.25));
    model->addPolishingMaterial(Material::Si3N4, NumericType(0.8));

    auto after = model->getProcessMetaData();
    std::cout << "[cmp] metadata entries after addPolishingMaterial:  "
              << after.size() << std::endl;
    VC_TEST_ASSERT(after.size() == before.size() + 2);
    VC_TEST_ASSERT(after.count("SiO2 Selectivity") == 1);
    VC_TEST_ASSERT(after.count("Si3N4 Selectivity") == 1);
    VC_TEST_ASSERT(
        std::abs(after.at("SiO2 Selectivity")[0] - NumericType(1.25)) < eps);
    VC_TEST_ASSERT(
        std::abs(after.at("Si3N4 Selectivity")[0] - NumericType(0.8)) < eps);
    // Non-selectivity entries survive the rebuild unchanged.
    VC_TEST_ASSERT(std::abs(after.at("Pressure")[0] - NumericType(7.)) < eps);
  }
}

} // namespace viennacore

int main() { VC_RUN_ALL_TESTS }
