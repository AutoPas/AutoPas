/**
 * @file DEMFunctorTestNoGlobals.cpp
 * @author Joon Kim
 * @date 15.11.2024
 */

#include "DEMFunctorTestNoGlobals.h"

TYPED_TEST_SUITE_P(DEMFunctorTestNoGlobals);

TYPED_TEST_P(DEMFunctorTestNoGlobals, testAoSNoGlobals) {
  using namespace autopas::utils::ArrayMath::literals;
  using FuncType = typename TypeParam::FuncType;
  constexpr bool mixing = FuncType::getMixing();
  constexpr bool newton3 = TypeParam::newton3;

  // Given
  demLib::DEMParticlePropertiesLibrary<double, size_t> particlePropertiesLibrary(this->cutoff);
  std::unique_ptr<FuncType> functor;

  particlePropertiesLibrary.addSiteType(0, this->mass);
  particlePropertiesLibrary.addDEMParametersToSite(0, this->radius1, this->specificHeat);
  demLib::DEMParameters demParameters{
      this->elasticStiffness,     this->normalViscosity,     this->frictionViscosity,    this->rollingViscosity,
      this->torsionViscosity,     this->staticFrictionCoeff, this->dynamicFrictionCoeff, this->rollingFrictionCoeff,
      this->torsionFrictionCoeff, this->heatConductivity,    this->heatGenerationFactor};

  if constexpr (mixing) {
    functor = std::make_unique<FuncType>(this->cutoff, demParameters, particlePropertiesLibrary);
    particlePropertiesLibrary.addSiteType(1, this->mass);
    particlePropertiesLibrary.addDEMParametersToSite(1, this->radius2, this->specificHeat);
  } else {
    functor = std::make_unique<FuncType>(this->cutoff, demParameters);
    functor->setParticleProperties(this->radius1);
  }
  particlePropertiesLibrary.calculateMixingCoefficients();

  Granular p1(this->startingPosOverlap[0], this->startingVel[0], this->startingAngVel[0], 0, 0);
  Granular p2(this->startingPosOverlap[1], this->startingVel[1], this->startingAngVel[1], 1, (mixing) ? 1 : 0);

  // When
  if (auto msg = this->shouldSkipIfNotImplemented([&]() { functor->AoSFunctor(p1, p2, newton3); }); msg != "") {
    GTEST_SKIP() << msg;
  }

  const auto f1one = p1.getF();
  const auto f2one = p2.getF();
  const auto q1one = p1.getTorque();
  const auto q2one = p2.getTorque();
  const auto hf1one = p1.getHeatFlux();
  const auto hf2one = p2.getHeatFlux();

  // Then
  if (mixing) {
    EXPECT_NEAR(f1one[0], this->expectedForceMixing[0], this->absDelta);
    EXPECT_NEAR(f1one[1], this->expectedForceMixing[1], this->absDelta);
    EXPECT_NEAR(f1one[2], this->expectedForceMixing[2], this->absDelta);

    EXPECT_NEAR(q1one[0], this->expectedTorqueMixing[0], this->absDelta);
    EXPECT_NEAR(q1one[1], this->expectedTorqueMixing[1], this->absDelta);
    EXPECT_NEAR(q1one[2], this->expectedTorqueMixing[2], this->absDelta);

    EXPECT_NEAR(hf1one, this->expectedHeatFluxMixing, this->absDelta);
  } else {
    EXPECT_NEAR(f1one[0], this->expectedForce[0], this->absDelta);
    EXPECT_NEAR(f1one[1], this->expectedForce[1], this->absDelta);
    EXPECT_NEAR(f1one[2], this->expectedForce[2], this->absDelta);

    EXPECT_NEAR(q1one[0], this->expectedTorque[0], this->absDelta);
    EXPECT_NEAR(q1one[1], this->expectedTorque[1], this->absDelta);
    EXPECT_NEAR(q1one[2], this->expectedTorque[2], this->absDelta);

    EXPECT_NEAR(hf1one, this->expectedHeatFlux, this->absDelta);
  }
  if (newton3) {
    if (mixing) {
      EXPECT_NEAR(f2one[0], -this->expectedForceMixing[0], this->absDelta);
      EXPECT_NEAR(f2one[1], -this->expectedForceMixing[1], this->absDelta);
      EXPECT_NEAR(f2one[2], -this->expectedForceMixing[2], this->absDelta);

      EXPECT_NEAR(q2one[0], this->expectedTorqueMixingNewton3[0], this->absDelta);
      EXPECT_NEAR(q2one[1], this->expectedTorqueMixingNewton3[1], this->absDelta);
      EXPECT_NEAR(q2one[2], this->expectedTorqueMixingNewton3[2], this->absDelta);

      EXPECT_NEAR(hf2one, this->expectedHeatFluxMixing, this->absDelta);
    } else {
      EXPECT_NEAR(f2one[0], -this->expectedForce[0], this->absDelta);
      EXPECT_NEAR(f2one[1], -this->expectedForce[1], this->absDelta);
      EXPECT_NEAR(f2one[2], -this->expectedForce[2], this->absDelta);

      EXPECT_NEAR(q2one[0], this->expectedTorqueNewton3[0], this->absDelta);
      EXPECT_NEAR(q2one[1], this->expectedTorqueNewton3[1], this->absDelta);
      EXPECT_NEAR(q2one[2], this->expectedTorqueNewton3[2], this->absDelta);

      EXPECT_NEAR(hf2one, this->expectedHeatFlux, this->absDelta);
    }
  } else {
    EXPECT_DOUBLE_EQ(f2one[0], 0);
    EXPECT_DOUBLE_EQ(f2one[1], 0);
    EXPECT_DOUBLE_EQ(f2one[2], 0);

    EXPECT_DOUBLE_EQ(q2one[0], 0);
    EXPECT_DOUBLE_EQ(q2one[1], 0);
    EXPECT_DOUBLE_EQ(q2one[2], 0);

    EXPECT_DOUBLE_EQ(hf2one, 0);
  }
}

TYPED_TEST_P(DEMFunctorTestNoGlobals, testSoANoGlobals) {
  using FuncType = typename TypeParam::FuncType;
  using TestType = DEMFunctorTestNoGlobals<FuncType>;
  using DEMCell = autopas::FullParticleCell<Granular>;
  constexpr bool mixing = FuncType::getMixing();
  constexpr bool newton3 = TypeParam::newton3;

  for (typename TestType::InteractionType interactionType :
       {TestType::InteractionType::pair, TestType::InteractionType::verlet, TestType::InteractionType::own}) {
    demLib::DEMParticlePropertiesLibrary<double, size_t> particlePropertiesLibrary(this->cutoff);
    std::unique_ptr<FuncType> functor;

    particlePropertiesLibrary.addSiteType(0, this->mass);
    particlePropertiesLibrary.addDEMParametersToSite(0, this->radius1, this->specificHeat);
    demLib::DEMParameters demParameters{
        this->elasticStiffness,     this->normalViscosity,     this->frictionViscosity,    this->rollingViscosity,
        this->torsionViscosity,     this->staticFrictionCoeff, this->dynamicFrictionCoeff, this->rollingFrictionCoeff,
        this->torsionFrictionCoeff, this->heatConductivity,    this->heatGenerationFactor};

    if constexpr (mixing) {
      particlePropertiesLibrary.addSiteType(1, this->mass);
      particlePropertiesLibrary.addDEMParametersToSite(1, this->radius2, this->specificHeat);
      particlePropertiesLibrary.calculateMixingCoefficients();
      functor = std::make_unique<FuncType>(this->cutoff, demParameters, particlePropertiesLibrary);
    } else {
      particlePropertiesLibrary.calculateMixingCoefficients();
      functor = std::make_unique<FuncType>(this->cutoff, demParameters);
      functor->setParticleProperties(this->radius1);
    }

    DEMCell cell1, cell2;
    {
      Granular p1(this->startingPosOverlap[0], this->startingVel[0], this->startingAngVel[0], 0, 0);
      cell1.addParticle(p1);

      Granular p2(this->startingPosOverlap[1], this->startingVel[1], this->startingAngVel[1], 1, (mixing) ? 1 : 0);
      switch (interactionType) {
        case TestType::InteractionType::verlet:
        case TestType::InteractionType::own:
          cell1.addParticle(p2);
          break;
        case TestType::InteractionType::pair:
          cell2.addParticle(p2);
          break;
        default:
          FAIL();
      }
    }

    functor->SoALoader(cell1, cell1._particleSoABuffer, 0, /*skipSoAResize*/ false);
    functor->SoALoader(cell2, cell2._particleSoABuffer, 0, /*skipSoAResize*/ false);

    if (auto msg = this->shouldSkipIfNotImplemented([&]() {
          switch (interactionType) {
            case TestType::InteractionType::own:
              functor->SoAFunctorSingle(cell1._particleSoABuffer, newton3);
              break;
            case TestType::InteractionType::pair:
              functor->SoAFunctorPair(cell1._particleSoABuffer, cell2._particleSoABuffer, newton3);
              break;
            case TestType::InteractionType::verlet: {
              std::vector<std::vector<size_t, autopas::AlignedAllocator<size_t>>> neighborList(2);
              neighborList[0].push_back(1);
              if (not newton3) {
                neighborList[1].push_back(0);
              }
              functor->SoAFunctorVerlet(cell1._particleSoABuffer, 0, neighborList[0], newton3);
              functor->SoAFunctorVerlet(cell1._particleSoABuffer, 1, neighborList[1], newton3);
              break;
            }
          }
        });
        msg != "") {
      GTEST_SKIP() << msg;
    }

    functor->SoAExtractor(cell1, cell1._particleSoABuffer, 0);
    functor->SoAExtractor(cell2, cell2._particleSoABuffer, 0);

    const auto f1 = cell1.begin()->getF();
    const auto q1 = cell1.begin()->getTorque();
    const auto hf1 = cell1.begin()->getHeatFlux();

    const auto &expectedF = mixing ? this->expectedForceMixing : this->expectedForce;
    const auto &expectedQ1 = mixing ? this->expectedTorqueMixing : this->expectedTorque;
    const auto &expectedQ2 = mixing ? this->expectedTorqueMixingNewton3 : this->expectedTorqueNewton3;
    const auto expectedHF = mixing ? this->expectedHeatFluxMixing : this->expectedHeatFlux;

    EXPECT_NEAR(f1[0], expectedF[0], this->absDelta);
    EXPECT_NEAR(f1[1], expectedF[1], this->absDelta);
    EXPECT_NEAR(f1[2], expectedF[2], this->absDelta);
    EXPECT_NEAR(q1[0], expectedQ1[0], this->absDelta);
    EXPECT_NEAR(q1[1], expectedQ1[1], this->absDelta);
    EXPECT_NEAR(q1[2], expectedQ1[2], this->absDelta);
    EXPECT_NEAR(hf1, expectedHF, this->absDelta);

    const auto &p2Out = (interactionType == TestType::InteractionType::pair) ? *cell2.begin() : *(++cell1.begin());
    const auto f2 = p2Out.getF();
    const auto q2 = p2Out.getTorque();
    const auto hf2 = p2Out.getHeatFlux();

    if (newton3 or interactionType != TestType::InteractionType::pair) {
      EXPECT_NEAR(f2[0], -expectedF[0], this->absDelta);
      EXPECT_NEAR(f2[1], -expectedF[1], this->absDelta);
      EXPECT_NEAR(f2[2], -expectedF[2], this->absDelta);
      EXPECT_NEAR(q2[0], expectedQ2[0], this->absDelta);
      EXPECT_NEAR(q2[1], expectedQ2[1], this->absDelta);
      EXPECT_NEAR(q2[2], expectedQ2[2], this->absDelta);
      EXPECT_NEAR(hf2, expectedHF, this->absDelta);
    } else {
      EXPECT_DOUBLE_EQ(f2[0], 0.);
      EXPECT_DOUBLE_EQ(f2[1], 0.);
      EXPECT_DOUBLE_EQ(f2[2], 0.);
      EXPECT_DOUBLE_EQ(q2[0], 0.);
      EXPECT_DOUBLE_EQ(q2[1], 0.);
      EXPECT_DOUBLE_EQ(q2[2], 0.);
      EXPECT_DOUBLE_EQ(hf2, 0.);
    }
  }
}

/**
 * Verifies that AoSFunctor, SoAFunctorSingle, SoAFunctorPair, and SoAFunctorVerlet produce identical forces, torques,
 * and heat fluxes in a regime that exercises both conductive heat transfer (unequal temperatures) and Coulomb sliding
 * friction clamping (low friction coefficients).
 */
TYPED_TEST_P(DEMFunctorTestNoGlobals, testAoSvsSoAConsistencyWithHeatAndFrictionClamping) {
  using FuncType = typename TypeParam::FuncType;
  using TestType = DEMFunctorTestNoGlobals<FuncType>;
  using DEMCell = autopas::FullParticleCell<Granular>;
  constexpr bool mixing = FuncType::getMixing();
  constexpr bool newton3 = TypeParam::newton3;

  demLib::DEMParticlePropertiesLibrary<double, size_t> ppl(this->cutoff);
  ppl.addSiteType(0, this->mass);
  ppl.addDEMParametersToSite(0, this->radius1, this->specificHeat);
  if constexpr (mixing) {
    ppl.addSiteType(1, this->mass);
    ppl.addDEMParametersToSite(1, this->radius2, this->specificHeat);
  }
  ppl.calculateMixingCoefficients();

  // Small static friction coeff forces the tangential, rolling, and torsion Coulomb clamping branches to trigger.
  demLib::DEMParameters params{
      /*elasticStiffness*/ 10.0,     /*normalViscosity*/ 0.01,      /*frictionViscosity*/ 5.0,
      /*rollingViscosity*/ 5.0,      /*torsionViscosity*/ 5.0,      /*staticFrictionCoeff*/ 0.05,
      /*dynamicFrictionCoeff*/ 0.04, /*rollingFrictionCoeff*/ 0.03, /*torsionFrictionCoeff*/ 0.02,
      /*heatConductivity*/ 1.5,      /*heatGenerationFactor*/ 0.2};

  auto makeFunctor = [&]() {
    if constexpr (mixing) {
      return std::make_unique<FuncType>(this->cutoff, params, ppl);
    } else {
      auto f = std::make_unique<FuncType>(this->cutoff, params);
      f->setParticleProperties(this->radius1);
      return f;
    }
  };

  // Reference AoS calculation with unequal temperatures to exercise conductive heat transfer.
  Granular refP1(this->startingPosOverlap[0], this->startingVel[0], this->startingAngVel[0], 0, 0, 350.0);
  Granular refP2(this->startingPosOverlap[1], this->startingVel[1], this->startingAngVel[1], 1, mixing ? 1 : 0, 290.0);
  {
    auto aosFunctor = makeFunctor();
    aosFunctor->AoSFunctor(refP1, refP2, newton3);
    if (not newton3) {
      aosFunctor->AoSFunctor(refP2, refP1, false);
    }
  }
  // Ensure conductive heat transfer actually produced distinct heat fluxes on p1 vs p2.
  EXPECT_NE(refP1.getHeatFlux(), refP2.getHeatFlux());

  for (typename TestType::InteractionType interactionType :
       {TestType::InteractionType::own, TestType::InteractionType::pair, TestType::InteractionType::verlet}) {
    auto soaFunctor = makeFunctor();
    DEMCell cell1, cell2;
    Granular p1(this->startingPosOverlap[0], this->startingVel[0], this->startingAngVel[0], 0, 0, 350.0);
    Granular p2(this->startingPosOverlap[1], this->startingVel[1], this->startingAngVel[1], 1, mixing ? 1 : 0, 290.0);
    cell1.addParticle(p1);
    if (interactionType == TestType::InteractionType::pair) {
      cell2.addParticle(p2);
    } else {
      cell1.addParticle(p2);
    }

    soaFunctor->SoALoader(cell1, cell1._particleSoABuffer, 0, false);
    soaFunctor->SoALoader(cell2, cell2._particleSoABuffer, 0, false);

    switch (interactionType) {
      case TestType::InteractionType::own:
        soaFunctor->SoAFunctorSingle(cell1._particleSoABuffer, newton3);
        break;
      case TestType::InteractionType::pair:
        soaFunctor->SoAFunctorPair(cell1._particleSoABuffer, cell2._particleSoABuffer, newton3);
        if (not newton3) {
          soaFunctor->SoAFunctorPair(cell2._particleSoABuffer, cell1._particleSoABuffer, false);
        }
        break;
      case TestType::InteractionType::verlet: {
        std::vector<std::vector<size_t, autopas::AlignedAllocator<size_t>>> neighborList(2);
        neighborList[0].push_back(1);
        if (not newton3) {
          neighborList[1].push_back(0);
        }
        soaFunctor->SoAFunctorVerlet(cell1._particleSoABuffer, 0, neighborList[0], newton3);
        soaFunctor->SoAFunctorVerlet(cell1._particleSoABuffer, 1, neighborList[1], newton3);
        break;
      }
    }

    soaFunctor->SoAExtractor(cell1, cell1._particleSoABuffer, 0);
    soaFunctor->SoAExtractor(cell2, cell2._particleSoABuffer, 0);

    const auto &outP1 = *cell1.begin();
    const auto &outP2 = (interactionType == TestType::InteractionType::pair) ? *cell2.begin() : *(++cell1.begin());

    for (size_t d = 0; d < 3; ++d) {
      EXPECT_NEAR(outP1.getF()[d], refP1.getF()[d], 1e-12);
      EXPECT_NEAR(outP2.getF()[d], refP2.getF()[d], 1e-12);
      EXPECT_NEAR(outP1.getTorque()[d], refP1.getTorque()[d], 1e-12);
      EXPECT_NEAR(outP2.getTorque()[d], refP2.getTorque()[d], 1e-12);
    }
    EXPECT_NEAR(outP1.getHeatFlux(), refP1.getHeatFlux(), 1e-12);
    EXPECT_NEAR(outP2.getHeatFlux(), refP2.getHeatFlux(), 1e-12);
  }
}

REGISTER_TYPED_TEST_SUITE_P(DEMFunctorTestNoGlobals, testAoSNoGlobals, testSoANoGlobals,
                            testAoSvsSoAConsistencyWithHeatAndFrictionClamping);

template <class Func, bool n3>
struct TypeWrapper {
  using FuncType = Func;
  constexpr static bool newton3 = n3;
};

// struct aliasing for readable names
template <class FuncType>
struct Newton3True : public TypeWrapper<FuncType, true> {};
template <class FuncType>
struct Newton3False : public TypeWrapper<FuncType, false> {};

using MyTypes = ::testing::Types<Newton3True<DEMFunMixGlob>, Newton3False<DEMFunMixGlob>, Newton3True<DEMFunNoMixGlob>,
                                 Newton3False<DEMFunNoMixGlob>>;

INSTANTIATE_TYPED_TEST_SUITE_P(GeneratedTyped, DEMFunctorTestNoGlobals, MyTypes);