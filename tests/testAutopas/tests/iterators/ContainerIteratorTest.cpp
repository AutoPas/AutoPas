/**
 * @file ContainerIteratorTest.cpp
 * @author F.Gratl
 * @date 13.01.23
 */

#include "ContainerIteratorTest.h"

#include "IteratorTestHelper.h"
#include "autopas/AutoPasDecl.h"
#include "autopas/containers/CompatibleTraversals.h"
#include "autopas/options/IteratorBehavior.h"
#include "autopas/utils/WrapOpenMP.h"
#include "autopas/utils/generators/UniformGenerator.h"
#include "testingHelpers/EmptyPairwiseFunctor.h"
#include "testingHelpers/commonTypedefs.h"

extern template class autopas::AutoPas<Molecule>;
extern template bool autopas::AutoPas<Molecule>::computeInteractions(EmptyPairwiseFunctor<Molecule> *);

using ::testing::_;

template <typename AutoPasT>
auto ContainerIteratorTest::defaultInit(AutoPasT &autoPas, ContainerConfiguration containerConfig) {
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

template <bool constIter, class AutoPasT, class F>
auto ContainerIteratorTest::deleteParticles(AutoPasT &autopas, F predicate, bool useRegionIterator,
                                            const autopas::IteratorBehavior &behavior) {
  if constexpr (not constIter) {
    IteratorTestHelper::provideIterator<false>(autopas, behavior, useRegionIterator, [&](auto &autopas, auto getIter) {
      AUTOPAS_OPENMP(parallel) {
        for (auto iter = getIter(); iter.isValid(); ++iter) {
          const auto leID = iter->getID();
          if (predicate(leID)) {
            autopas.deleteParticle(iter);
          }
        }
      }
    });
  } else {
    GTEST_FAIL() << "Calling deleteParticles with a const iterator! This indicates that the test is ill defined!";
  }
}

/**
 * This Test applies an iterator on the whole domain and expects to find that it is empty.
 * Checks all combinations of (region/regular, const/non-const, behavior) both before and after computeInteractions().
 */
TEST_P(ContainerIteratorTest, emptyContainer) {
  const auto containerConfig = GetParam();

  autopas::AutoPas<Molecule> autoPas;
  defaultInit(autoPas, containerConfig);

  auto checkAll = [&](bool afterForceCalc) {
    for (const bool useRegionIterator : {false, true}) {
      for (const bool useConstIterator : {false, true}) {
        for (const auto behavior : autopas::IteratorBehavior::getMostOptions()) {
          SCOPED_TRACE(::testing::Message()
                       << (useRegionIterator ? "RegionIterator" : "Iterator") << ", "
                       << (useConstIterator ? "const" : "nonConst") << ", "
                       << (afterForceCalc ? "priorForceCalc" : "noPriorForceCalc") << ", " << behavior.to_string());
          IteratorTestHelper::provideIterator(
              useConstIterator, autoPas, behavior, useRegionIterator,
              [&](const auto &autopas, auto &iter) { IteratorTestHelper::findParticles(autoPas, iter, {}); });
        }
      }
    }
  };

  checkAll(/*afterForceCalc*/ false);

  // The prior force calculation is wanted as this sometimes changes the state of the internal containers.
  EmptyPairwiseFunctor<Molecule> eFunctor;
  autoPas.computeInteractions(&eFunctor);

  checkAll(/*afterForceCalc*/ true);
}

/**
 * This Test applies an iterator on the whole domain and expects to find all particles placed on a grid inside the
 * domain. Checks all combinations of (region/regular, const/non-const, behavior) both before and after
 * computeInteractions().
 */
TEST_P(ContainerIteratorTest, findAllParticlesInsideDomain) {
  const auto containerConfig = GetParam();

  autopas::AutoPas<Molecule> autoPas;
  defaultInit(autoPas, containerConfig);
  const auto gridIDs = IteratorTestHelper::fillContainerWithGrid(autoPas, 3);

  auto checkAll = [&](bool afterForceCalc) {
    for (const bool useRegionIterator : {false, true}) {
      for (const bool useConstIterator : {false, true}) {
        for (const auto behavior : autopas::IteratorBehavior::getMostOptions()) {
          SCOPED_TRACE(::testing::Message()
                       << (useRegionIterator ? "RegionIterator" : "Iterator") << ", "
                       << (useConstIterator ? "const" : "nonConst") << ", "
                       << (afterForceCalc ? "priorForceCalc" : "noPriorForceCalc") << ", " << behavior.to_string());
          std::vector<size_t> expectedIDs;
          switch (behavior) {
            case autopas::IteratorBehavior::ownedOrHalo:
              [[fallthrough]];
            case autopas::IteratorBehavior::owned: {
              expectedIDs = gridIDs;
              break;
            }
            case autopas::IteratorBehavior::halo: {
              // no particles in the halo -> expect nothing
              break;
            }
            default: {
              GTEST_FAIL() << "IteratorBehavior::" << behavior
                           << "  should not be tested through this test!\n"
                              "Container behavior with dummy particles is not uniform.\n"
                              "forceSequential alone makes no sense.";
            }
          }
          IteratorTestHelper::provideIterator(
              useConstIterator, autoPas, behavior, useRegionIterator,
              [&](const auto &autopas, auto &iter) { IteratorTestHelper::findParticles(autoPas, iter, expectedIDs); });
        }
      }
    }
  };

  checkAll(/*afterForceCalc*/ false);

  EmptyPairwiseFunctor<Molecule> eFunctor;
  autoPas.computeInteractions(&eFunctor);

  checkAll(/*afterForceCalc*/ true);
}

/**
 * This Test applies an iterator on the whole domain and expects to find all particles strategically placed around the
 * boundaries. Checks all combinations of (region/regular, const/non-const, behavior) both before and after
 * computeInteractions().
 */
TEST_P(ContainerIteratorTest, findAllParticlesAroundBoundaries) {
  const auto containerConfig = GetParam();

  autopas::AutoPas<Molecule> autoPas;
  defaultInit(autoPas, containerConfig);
  const auto [particleIDsOwned, particleIDsHalo, _, __] = IteratorTestHelper::fillContainerAroundBoundary(autoPas);

  auto checkAll = [&](bool afterForceCalc) {
    for (const bool useRegionIterator : {false, true}) {
      for (const bool useConstIterator : {false, true}) {
        for (const auto behavior : autopas::IteratorBehavior::getMostOptions()) {
          SCOPED_TRACE(::testing::Message()
                       << (useRegionIterator ? "RegionIterator" : "Iterator") << ", "
                       << (useConstIterator ? "const" : "nonConst") << ", "
                       << (afterForceCalc ? "priorForceCalc" : "noPriorForceCalc") << ", " << behavior.to_string());
          std::vector<size_t> expectedIDs;
          switch (behavior) {
            case autopas::IteratorBehavior::owned: {
              expectedIDs = particleIDsOwned;
              break;
            }
            case autopas::IteratorBehavior::halo: {
              expectedIDs = particleIDsHalo;
              break;
            }
            case autopas::IteratorBehavior::ownedOrHalo: {
              expectedIDs = particleIDsOwned;
              expectedIDs.insert(expectedIDs.end(), particleIDsHalo.begin(), particleIDsHalo.end());
              break;
            }
            default: {
              GTEST_FAIL() << "IteratorBehavior::" << behavior
                           << "  should not be tested through this test!\n"
                              "Container behavior with dummy particles is not uniform.\n"
                              "Using forceSequential is not supported.";
            }
          }
          IteratorTestHelper::provideIterator(
              useConstIterator, autoPas, behavior, useRegionIterator,
              [&](const auto &autopas, auto &iter) { IteratorTestHelper::findParticles(autoPas, iter, expectedIDs); });
        }
      }
    }
  };

  checkAll(/*afterForceCalc*/ false);

  EmptyPairwiseFunctor<Molecule> eFunctor;
  autoPas.computeInteractions(&eFunctor);

  checkAll(/*afterForceCalc*/ true);
}

/**
 * This test uses a non-const iterator to delete every particle with an odd ID across all combinations of
 * (region/regular, priorForceCalc, behavior).
 */
TEST_P(ContainerIteratorTest, deleteParticles) {
  const auto containerConfig = GetParam();
  auto isOdd = [](auto id) -> bool { return id % 2 != 0; };

  for (const bool useRegionIterator : {false, true}) {
    for (const bool priorForceCalc : {false, true}) {
      for (const auto behavior : autopas::IteratorBehavior::getMostOptions()) {
        SCOPED_TRACE(::testing::Message()
                     << (useRegionIterator ? "RegionIterator" : "Iterator") << ", "
                     << (priorForceCalc ? "priorForceCalc" : "noPriorForceCalc") << ", " << behavior.to_string());
        autopas::AutoPas<Molecule> autoPas;
        defaultInit(autoPas, containerConfig);
        auto expectedIDs = IteratorTestHelper::fillContainerWithGrid(autoPas, 3);

        if (priorForceCalc) {
          EmptyPairwiseFunctor<Molecule> eFunctor;
          autoPas.computeInteractions(&eFunctor);
        }

        switch (behavior) {
          case autopas::IteratorBehavior::ownedOrHalo:
            [[fallthrough]];
          case autopas::IteratorBehavior::owned: {
            // remove all odd numbers from expectations
            expectedIDs.erase(
                std::remove_if(expectedIDs.begin(), expectedIDs.end(), [&](auto id) { return isOdd(id); }),
                expectedIDs.end());
            break;
          }
          case autopas::IteratorBehavior::halo: {
            // nothing should be deleted so expect everything.
            break;
          }
          default: {
            GTEST_FAIL() << "IteratorBehavior::" << behavior
                         << "  should not be tested through this test!\n"
                            "Container behavior with dummy particles is not uniform.\n"
                            "Using forceSequential is not supported.";
          }
        }

        deleteParticles<false>(autoPas, isOdd, useRegionIterator, behavior);

        // now use again an iterator to confirm only the expected ones are still there
        IteratorTestHelper::provideIterator(
            /*useConstIterator*/ false, autoPas, autopas::IteratorBehavior::ownedOrHalo, useRegionIterator,
            [&](const auto &autopas, auto &iter) { IteratorTestHelper::findParticles(autoPas, iter, expectedIDs); });
      }
    }
  }
}

/**
 * Tests adding new particles while iterating over owned particles across all combinations of
 * (region/regular, priorForceCalc).
 */
TEST_P(ContainerIteratorTest, addParticlesWhileIterating) {
  const auto containerConfig = GetParam();

  for (const bool useRegionIterator : {false, true}) {
    for (const bool priorForceCalc : {false, true}) {
      SCOPED_TRACE(::testing::Message() << (useRegionIterator ? "RegionIterator" : "Iterator") << ", "
                                        << (priorForceCalc ? "priorForceCalc" : "noPriorForceCalc"));
      autopas::AutoPas<Molecule> autoPas;
      defaultInit(autoPas, containerConfig);
      const auto expectedInitialIDs = IteratorTestHelper::fillContainerWithGrid(autoPas, 3);
      const auto highestInitialId = *std::max_element(expectedInitialIDs.begin(), expectedInitialIDs.end());
      // offset between initial and new IDs
      const auto idOffset = static_cast<size_t>(std::pow(10, std::ceil(std::log10(highestInitialId)) + 1));

      if (priorForceCalc) {
        EmptyPairwiseFunctor<Molecule> eFunctor;
        autoPas.computeInteractions(&eFunctor);
      }

      const auto cellSize = (autoPas.getCutoff() + autoPas.getVerletSkin()) * containerConfig.cellSizeFactor;
      const auto boxLength = autoPas.getBoxMax();

      std::vector<size_t> foundInitialParticles{};
      std::vector<size_t> foundNewParticles{};
      foundInitialParticles.reserve(expectedInitialIDs.size());
      foundNewParticles.reserve(expectedInitialIDs.size());
      IteratorTestHelper::provideIterator</* const iter */ false>(
          autoPas, autopas::IteratorBehavior::owned, useRegionIterator, [&](auto &autopas, auto &getIter) {
            for (auto iterator = getIter(); iterator.isValid(); ++iterator) {
              if (iterator->getID() > highestInitialId) {
                foundNewParticles.push_back(iterator->getID());
                continue;
              }
              foundInitialParticles.push_back(iterator->getID());
              auto newPosition = iterator->getR();
              newPosition[0] += cellSize;
              if (newPosition[0] > boxLength[0]) {
                newPosition[0] -= boxLength[0];
              }
              const Molecule newParticle{newPosition, {}, iterator->getID() + idOffset};
              autopas.addParticle(newParticle);
            }
          });
      // The octree might visit some particles multiple times
      const std::set<size_t> foundInitialParticlesUnique{foundInitialParticles.begin(), foundInitialParticles.end()};
      EXPECT_THAT(foundInitialParticlesUnique, ::testing::UnorderedElementsAreArray(expectedInitialIDs));
    }
  }
}

INSTANTIATE_TEST_SUITE_P(Generated, ContainerIteratorTest,
                         ::testing::ValuesIn(generateAllValidContainerConfigurations()),
                         ContainerIteratorTest::PrintToStringParamName());
