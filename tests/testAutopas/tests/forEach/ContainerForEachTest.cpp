/**
 * @file ContainerForEachTest.cpp
 * @author lgaertner
 * @date 25.08.2021
 */
#include "ContainerForEachTest.h"

#include "ForEachTestHelper.h"
#include "autopas/AutoPasDecl.h"
#include "testingHelpers/EmptyPairwiseFunctor.h"

extern template class autopas::AutoPas<Molecule>;
extern template bool autopas::AutoPas<Molecule>::computeInteractions(EmptyPairwiseFunctor<Molecule> *);

template <typename AutoPas_T>
auto ContainerForEachTest::defaultInit(AutoPas_T &autoPas, const ContainerConfiguration &containerConfig) {
  using namespace autopas::utils::ArrayMath::literals;

  autoPas.setBoxMin({0., 0., 0.});
  autoPas.setBoxMax({10., 10., 10.});
  autoPas.setCutoff(1);
  autoPas.setVerletSkin(0.2);
  autoPas.setVerletRebuildFrequency(2);
  autoPas.setNumSamples(2);
  autoPas.setAllowedContainers(std::set<autopas::ContainerOption>{containerConfig.container});
  // Arbitrarily allow all valid traversals, so AutoPas can be initialized.
  autoPas.setAllowedTraversals(autopas::compatibleTraversals::allCompatibleTraversals(
      containerConfig.container, autopas::InteractionTypeOption::pairwise));
  autoPas.setCellSizeFactor(containerConfig.cellSizeFactor);

  autoPas.init();

  auto haloBoxMin = autoPas.getBoxMin() - (autoPas.getVerletSkin() + autoPas.getCutoff());
  auto haloBoxMax = autoPas.getBoxMax() + (autoPas.getVerletSkin() + autoPas.getCutoff());

  return std::make_tuple(haloBoxMin, haloBoxMax);
}

/**
 * Returns the expected particle IDs for a given iterator behavior.
 *
 * @param behavior Iterator behavior that determines which IDs are selected. For `owned`, only the owned IDs are
 * returned. For `halo`, only the halo IDs are returned. For `ownedOrHalo`, the owned IDs are returned first, followed
 * by the halo IDs. Any other behavior yields an empty result.
 * @param owned IDs of particles owned by the current rank / container.
 * @param halo IDs of halo particles.
 * @return IDs expected to be visited for the given behavior.
 */
std::vector<size_t> getExpectedIds(autopas::IteratorBehavior behavior, const std::vector<size_t> &owned,
                                   const std::vector<size_t> &halo) {
  std::vector<size_t> expectedIDs;
  switch (behavior) {
    case autopas::IteratorBehavior::owned: {
      expectedIDs = owned;
      break;
    }
    case autopas::IteratorBehavior::halo: {
      expectedIDs = halo;
      break;
    }
    case autopas::IteratorBehavior::ownedOrHalo: {
      expectedIDs = owned;
      expectedIDs.insert(expectedIDs.end(), halo.begin(), halo.end());
      break;
    }
    default: {
      break;
    }
  }
  return expectedIDs;
}

/**
 * Tests forEach, forEachParallel, forEachInRegion, and forEachInRegionParallel across all IteratorBehaviors both
 * before and after computeInteractions() by comparing found particle IDs against expected IDs.
 */
TEST_P(ContainerForEachTest, testForEach) {
  using namespace autopas::utils::ArrayMath::literals;

  const auto containerConfig = GetParam();

  // init autopas and fill it with some particles
  autopas::AutoPas<Molecule> autoPas;
  defaultInit(autoPas, containerConfig);

  const auto domainLength = autoPas.getBoxMax() - autoPas.getBoxMin();
  // draw a box around the lower corner of the domain
  const auto searchBoxLengthHalf = domainLength * 0.3;
  const std::array<double, 3> searchBoxMin = autoPas.getBoxMin() - searchBoxLengthHalf;
  const std::array<double, 3> searchBoxMax = autoPas.getBoxMin() + searchBoxLengthHalf;

  const auto [particleIDsOwned, particleIDsHalo, particleIDsInBoxOwned, particleIDsInBoxHalo] =
      ForEachTestHelper::fillContainerAroundBoundary(autoPas, searchBoxMin, searchBoxMax);

  auto checkAll = [&](bool afterForceCalc) {
    for (const auto behavior : autopas::IteratorBehavior::getMostOptions()) {
      SCOPED_TRACE(::testing::Message() << (afterForceCalc ? "priorForceCalc" : "noPriorForceCalc") << ", "
                                        << behavior.to_string());
      if (behavior & autopas::IteratorBehavior::dummy) {
        GTEST_FAIL() << "IteratorBehavior::" << behavior
                     << "  should not be tested through this test!\n"
                        "Container behavior with dummy particles is not uniform.\n"
                        "Using forceSequential is not supported.";
      }

      const std::vector<size_t> expectedIDsAll = getExpectedIds(behavior, particleIDsOwned, particleIDsHalo);
      const std::vector<size_t> expectedIDsRegion =
          getExpectedIds(behavior, particleIDsInBoxOwned, particleIDsInBoxHalo);
      ASSERT_THAT(expectedIDsAll, ::testing::Not(::testing::IsEmpty()));
      ASSERT_THAT(expectedIDsRegion, ::testing::Not(::testing::IsEmpty()));

      {
        SCOPED_TRACE("forEach");
        ForEachTestHelper::forEachParticleTest([&](auto lambda) { autoPas.forEach(lambda, behavior); }, expectedIDsAll);
      }
      {
        SCOPED_TRACE("forEachParallel");
        ForEachTestHelper::forEachParticleTest([&](auto lambda) { autoPas.forEachParallel(lambda, behavior); },
                                               expectedIDsAll);
      }
      {
        SCOPED_TRACE("forEachInRegion");
        ForEachTestHelper::forEachParticleTest(
            [&](auto lambda) { autoPas.forEachInRegion(lambda, searchBoxMin, searchBoxMax, behavior); },
            expectedIDsRegion);
      }
      {
        SCOPED_TRACE("forEachInRegionParallel");
        ForEachTestHelper::forEachParticleTest(
            [&](auto lambda) { autoPas.forEachInRegionParallel(lambda, searchBoxMin, searchBoxMax, behavior); },
            expectedIDsRegion);
      }
    }
  };

  checkAll(/*afterForceCalc*/ false);

  // The prior force calculation is wanted as this sometimes changes the state of the internal containers.
  EmptyPairwiseFunctor<Molecule> eFunctor;
  autoPas.computeInteractions(&eFunctor);

  checkAll(/*afterForceCalc*/ true);
}

INSTANTIATE_TEST_SUITE_P(Generated, ContainerForEachTest,
                         ::testing::ValuesIn(generateAllValidContainerConfigurations()),
                         ContainerForEachTest::PrintToStringParamName());
