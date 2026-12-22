/**
 * @file ContainerReduceTest.cpp
 * @author lgaertner
 * @date 25.08.2021
 */
#include "ContainerReduceTest.h"

#include "ForEachTestHelper.h"
#include "autopas/AutoPasDecl.h"
#include "autopas/containers/CompatibleCellSizeFactors.h"
#include "testingHelpers/EmptyPairwiseFunctor.h"

extern template class autopas::AutoPas<Molecule>;
extern template bool autopas::AutoPas<Molecule>::computeInteractions(EmptyPairwiseFunctor<Molecule> *);

template <typename AutoPasT>
auto ContainerReduceTest::defaultInit(AutoPasT &autoPas, const ContainerConfiguration &containerConfig) {
  using namespace autopas::utils::ArrayMath::literals;

  autoPas.setBoxMin({0., 0., 0.});
  autoPas.setBoxMax({10., 10., 10.});
  autoPas.setCutoff(1);
  autoPas.setVerletSkin(0.4);
  autoPas.setVerletRebuildFrequency(2);
  autoPas.setNumSamples(2);
  autoPas.setAllowedContainers(std::set<autopas::ContainerOption>{containerConfig.container});
  autoPas.setAllowedTraversals(autopas::compatibleTraversals::allCompatibleTraversals(
      containerConfig.container, autopas::InteractionTypeOption::pairwise));
  autoPas.setAllowedCellSizeFactors(
      autopas::NumberSetFinite<double>(std::set<double>({containerConfig.cellSizeFactor})));

  autoPas.init();

  auto haloBoxMin = autoPas.getBoxMin() - (autoPas.getVerletSkin() + autoPas.getCutoff());
  auto haloBoxMax = autoPas.getBoxMax() + (autoPas.getVerletSkin() + autoPas.getCutoff());

  return std::make_tuple(haloBoxMin, haloBoxMax);
}

template <typename Ids>
std::vector<size_t> getExpectedIds(autopas::IteratorBehavior behavior, Ids owned, Ids halo) {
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
 * Tests reduce, reduceParallel, reduceInRegion, and reduceInRegionParallel across all IteratorBehaviors both before and
 * after computeInteractions() by comparing visited particle IDs and their accumulated sum against expected values.
 */
TEST_P(ContainerReduceTest, testReduce) {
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

  auto verifyReduce = [](const auto &invokeReduce, const std::vector<size_t> &expectedIDs) {
    std::vector<size_t> particleIDsFound;
    size_t reductionValue = 0ul;
    invokeReduce(
        [&](auto &p, size_t &rv) {
          const auto id = p.getID();
          rv += id;
          particleIDsFound.push_back(id);
        },
        reductionValue);
    EXPECT_THAT(particleIDsFound, ::testing::UnorderedElementsAreArray(expectedIDs));
    const size_t expectedReductionValue = std::accumulate(expectedIDs.begin(), expectedIDs.end(), 0ul);
    EXPECT_EQ(reductionValue, expectedReductionValue);
  };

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
        SCOPED_TRACE("reduce");
        verifyReduce([&](auto lambda, size_t &rv) { autoPas.reduce(lambda, rv, behavior); }, expectedIDsAll);
      }
      {
        SCOPED_TRACE("reduceParallel");
        verifyReduce([&](auto lambda, size_t &rv) { autoPas.reduceParallel(lambda, rv, behavior); }, expectedIDsAll);
      }
      {
        SCOPED_TRACE("reduceInRegion");
        verifyReduce(
            [&](auto lambda, size_t &rv) { autoPas.reduceInRegion(lambda, rv, searchBoxMin, searchBoxMax, behavior); },
            expectedIDsRegion);
      }
      {
        SCOPED_TRACE("reduceInRegionParallel");
        verifyReduce(
            [&](auto lambda, size_t &rv) {
              autoPas.reduceInRegionParallel(lambda, rv, searchBoxMin, searchBoxMax, behavior);
            },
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

INSTANTIATE_TEST_SUITE_P(Generated, ContainerReduceTest, ::testing::ValuesIn(generateAllValidContainerConfigurations()),
                         ContainerReduceTest::PrintToStringParamName());
