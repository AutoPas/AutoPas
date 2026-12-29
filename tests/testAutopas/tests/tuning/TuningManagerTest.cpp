/**
 * @file TuningManagerTest.cpp
 * @author muehlhaeusser
 * @date 18.04.2026
 */

#include "TuningManagerTest.h"

#include <ranges>

#include "autopas/LogicHandler.h"
#include "autopas/containers/directSum/DirectSum.h"
#include "autopas/containers/directSum/traversals/DSSequentialTraversal.h"
#include "autopas/tuning/AutoTuner.h"
#include "autopas/tuning/TuningManager.h"
#include "autopas/tuning/tuningStrategy/RandomSearch.h"
#include "autopas/tuning/tuningStrategy/TuningStrategyFactory.h"
#include "autopas/tuning/tuningStrategy/fuzzyTuning/FuzzyTuning.h"
#include "autopas/tuning/utils/AutoTunerInfo.h"
#include "autopas/tuning/utils/SearchSpaceGenerators.h"
#include "molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h"
#include "molecularDynamicsLibrary/LJFunctor.h"
#include "testingHelpers/ArbitraryConfigurations.h"
#include "testingHelpers/GenerateValidConfigurations.h"
#include "testingHelpers/commonTypedefs.h"

using ::testing::_;

/**
 * Test that the TuningManager strictly adheres to the fixed tuning interval.
 */
TEST_F(TuningManagerTest, testTuningIntervalIsFixed) {
  constexpr unsigned int verletRebuildFrequency = 20;
  constexpr unsigned int tuningInterval = 1000;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = tuningInterval,
      .maxSamples = 3,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const autopas::AutoTuner::SearchSpaceType searchSpace{
      arbitraryConfigurations::_arbitrary_config_2B_1,
      arbitraryConfigurations::_arbitrary_config_2B_0,
      arbitraryConfigurations::_arbitrary_config_2B_3,
  };

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, verletRebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, verletRebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  constexpr size_t numIterations = 5 * tuningInterval;
  bool lastWasTuningInteration = false;
  size_t iterations = 0;

  while (iterations < numIterations) {
    [[maybe_unused]] auto emigrants = logicHandler.updateContainer();
    const auto stillTuning =
        logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise);

    if (not lastWasTuningInteration and stillTuning) {
      EXPECT_TRUE(iterations % tuningInterval == 0)
          << "Tuning phase did not start at fixed iteration number. Iteration: " << iterations;
    }
    ++iterations;
    lastWasTuningInteration = stillTuning;
  }
}

/**
 * Test tuning with two autotuners in combination by checking the return value of `bool stillTuning =
 * LogicHandler::computeInteractionsPipeline()`. The tuners have differently sized search spaces and therefore finish
 * tuning at a different time step. Yet, they should start the second tuning phase in the same time step.
 */
TEST_F(TuningManagerTest, testMultipleTuners) {
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};
  constexpr size_t rebuildFrequency = 3;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 10,
      .maxSamples = 2,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };

  const auto pairwiseSearchSpace = {arbitraryConfigurations::_arbitrary_config_2B_0,
                                    arbitraryConfigurations::_arbitrary_config_2B_5,
                                    arbitraryConfigurations::_arbitrary_config_2B_2};
  const auto triwiseSearchSpace = {arbitraryConfigurations::_arbitrary_config_3B_1,
                                   arbitraryConfigurations::_arbitrary_config_3B_0};

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(std::make_unique<autopas::AutoTuner>(tuningStrategies, pairwiseSearchSpace, autoTunerInfo,
                                                                   rebuildFrequency, "2B"),
                              autopas::InteractionTypeOption::pairwise);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, triwiseSearchSpace, autoTunerInfo, rebuildFrequency, "3B"),
      autopas::InteractionTypeOption::triwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> pairFunctor;
  testing::NiceMock<MockTriwiseFunctor<Molecule>> triFunctor;

  EXPECT_CALL(pairFunctor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(triFunctor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(pairFunctor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(triFunctor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(pairFunctor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(triFunctor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(pairFunctor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(triFunctor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  // Add three particles into one (linked cells) cell
  logicHandler.getContainer().addParticle((Molecule{{0.1, 0.1, 0.1}, {0., 0., 0.}, 0, 0}));
  logicHandler.getContainer().addParticle((Molecule{{0.2, 0.1, 0.1}, {0., 0., 0.}, 1, 0}));
  logicHandler.getContainer().addParticle((Molecule{{0.1, 0.2, 0.1}, {0., 0., 0.}, 2, 0}));

  // Beginning of the first tuning phase. Both tuners are still tuning.
  EXPECT_CALL(pairFunctor, AoSFunctor).Times(4 * 3);  // 3 AoS functor calls per timestep (All configs with N3)
  EXPECT_CALL(triFunctor, AoSFunctor).Times(4 * 3);   // 3 AoS functor calls per timestep (All configs without N3)
  for (int i = 0; i < 4; i++) {
    logicHandler.updateContainer();
    EXPECT_TRUE(logicHandler.computeInteractionsPipeline(&pairFunctor, autopas::InteractionTypeOption::pairwise));
    EXPECT_TRUE(logicHandler.computeInteractionsPipeline(&triFunctor, autopas::InteractionTypeOption::triwise));
  }

  // End of first tuning phase. The triwise tuner has finished tuning and is waiting for the pairwise tuner.
  EXPECT_CALL(pairFunctor, AoSFunctor).Times(2 * 3);
  EXPECT_CALL(triFunctor, AoSFunctor).Times(2 * 3);
  for (int i = 0; i < 2; i++) {
    logicHandler.updateContainer();
    EXPECT_TRUE(logicHandler.computeInteractionsPipeline(&pairFunctor, autopas::InteractionTypeOption::pairwise));
    EXPECT_TRUE(logicHandler.computeInteractionsPipeline(&triFunctor, autopas::InteractionTypeOption::triwise));
  }

  // Outside the tuning phase. Both tuners run with their best configuration. 4 more iterations until next tuning phase.
  EXPECT_CALL(pairFunctor, AoSFunctor).Times(4 * 3);
  EXPECT_CALL(triFunctor, AoSFunctor).Times(4 * 3);
  for (int i = 0; i < 4; i++) {
    logicHandler.updateContainer();
    EXPECT_FALSE(logicHandler.computeInteractionsPipeline(&pairFunctor, autopas::InteractionTypeOption::pairwise));
    EXPECT_FALSE(logicHandler.computeInteractionsPipeline(&triFunctor, autopas::InteractionTypeOption::triwise));
  }

  // Beginning of the second tuning phase. Both tuners start tuning again at the same time.
  EXPECT_CALL(pairFunctor, AoSFunctor).Times(4 * 3);
  EXPECT_CALL(triFunctor, AoSFunctor).Times(4 * 3);
  for (int i = 0; i < 4; i++) {
    logicHandler.updateContainer();
    EXPECT_TRUE(logicHandler.computeInteractionsPipeline(&pairFunctor, autopas::InteractionTypeOption::pairwise));
    EXPECT_TRUE(logicHandler.computeInteractionsPipeline(&triFunctor, autopas::InteractionTypeOption::triwise));
  }
}

/**
 * Test that neighbor lists and containers are rebuilt correctly when multiple interaction types are used.
 * - When the pairwise and triwise interactions use the SAME container type (e.g., Verlet Lists),
 * the rebuild step needs to happen only once, and no automatic rebuild is triggered on functor change.
 */
TEST_F(TuningManagerTest, testMultipleTunersSameContainersRebuildLogic) {
  using namespace autopas::utils::ArrayMath::literals;
  constexpr unsigned int rebuildFrequency = 10;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .maxSamples = 1,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies1{};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies2{};

  // Both Search Spaces use VerletLists.
  const autopas::AutoTuner::SearchSpaceType pairwiseSpace{_confVl_list_iteration};
  const autopas::AutoTuner::SearchSpaceType triwiseSpace{_confVl_list_iteration_3b, _confVl_pair_list_iteration_3b};

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies1, pairwiseSpace, autoTunerInfo, rebuildFrequency, "2B"),
      autopas::InteractionTypeOption::pairwise);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies2, triwiseSpace, autoTunerInfo, rebuildFrequency, "3B"),
      autopas::InteractionTypeOption::triwise);

  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> pairwiseFunctor{};
  testing::NiceMock<MockTriwiseFunctor<Molecule>> triwiseFunctor{};

  // Helper lambda to re-apply mock expectations after they are cleared
  auto setupFunctorMocks = [&]() {
    EXPECT_CALL(pairwiseFunctor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(triwiseFunctor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(pairwiseFunctor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(triwiseFunctor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(pairwiseFunctor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(triwiseFunctor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));
  };
  setupFunctorMocks();

  // Give the container some particles so traversals are generated internally without crashing
  logicHandler.getContainer().addParticle((Molecule{{0.1, 0.1, 0.1}, {0., 0., 0.}, 0, 0}));
  logicHandler.getContainer().addParticle((Molecule{{0.2, 0.1, 0.1}, {0., 0., 0.}, 1, 0}));
  logicHandler.getContainer().addParticle((Molecule{{0.1, 0.2, 0.1}, {0., 0., 0.}, 2, 0}));

  // --- Step 1: Initial computations (Particles close to each other) ---
  logicHandler.updateContainer();
  EXPECT_CALL(pairwiseFunctor, AoSFunctor).Times(6);
  logicHandler.computeInteractionsPipeline(&pairwiseFunctor, autopas::InteractionTypeOption::pairwise);
  ::testing::Mock::VerifyAndClearExpectations(&pairwiseFunctor);

  // --- Step 2: Move particles and compute Triwise ---
  // Move particles far apart. If a rebuild happens they would no longer be in each other's neighbor lists.
  for (auto &p : logicHandler.getContainer()) {
    p.setR(p.getR() * 40.);
  }

  // Pairwise and Triwise both use VerletLists.
  // Because the container type is identical, no internal rebuild is triggered when switching functors.
  // It uses the old neighbor lists, resulting in the expected 3 interactions despite the new distance.
  EXPECT_CALL(triwiseFunctor, AoSFunctor).Times(3);
  logicHandler.computeInteractionsPipeline(&triwiseFunctor, autopas::InteractionTypeOption::triwise);
  ::testing::Mock::VerifyAndClearExpectations(&triwiseFunctor);

  setupFunctorMocks();

  for (auto &p : logicHandler.getContainer()) {
    p.setR(p.getR() / 40.);
  }

  logicHandler.updateContainer();
  EXPECT_CALL(pairwiseFunctor, AoSFunctor).Times(6);
  logicHandler.computeInteractionsPipeline(&pairwiseFunctor, autopas::InteractionTypeOption::pairwise);
  ::testing::Mock::VerifyAndClearExpectations(&pairwiseFunctor);

  // Triwise traversal is Pair Verlet Lists. This is a special case, where new lists need to be built even though we use
  // the same container still.
  EXPECT_CALL(triwiseFunctor, AoSFunctor).Times(3);
  logicHandler.computeInteractionsPipeline(&triwiseFunctor, autopas::InteractionTypeOption::triwise);
  ::testing::Mock::VerifyAndClearExpectations(&triwiseFunctor);
}

/**
 * Test that neighbor lists and containers are rebuilt correctly when multiple interaction types are used.
 * - When the pairwise and triwise interactions use DIFFERENT container types,
 * we need to rebuild every time the functor call switches the active container.
 */
TEST_F(TuningManagerTest, testMultipleTunersDifferentContainersRebuildLogic) {
  using namespace autopas::utils::ArrayMath::literals;
  constexpr unsigned int rebuildFrequency = 10;
  constexpr autopas::AutoTunerInfo autoTunerInfo{};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies1{};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies2{};

  // Pairwise Search Space: Uses LinkedCells.
  const autopas::AutoTuner::SearchSpaceType pairwiseSpace{_confLc_c01_noN3};
  // Triwise Search Space: Uses VerletLists.
  const autopas::AutoTuner::SearchSpaceType triwiseSpace{_confVl_list_iteration_3b};

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies1, pairwiseSpace, autoTunerInfo, rebuildFrequency, "2B"),
      autopas::InteractionTypeOption::pairwise);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies2, triwiseSpace, autoTunerInfo, rebuildFrequency, "3B"),
      autopas::InteractionTypeOption::triwise);

  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> pairwiseFunctor{};
  testing::NiceMock<MockTriwiseFunctor<Molecule>> triwiseFunctor{};

  auto setupFunctorMocks = [&]() {
    EXPECT_CALL(pairwiseFunctor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(triwiseFunctor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(pairwiseFunctor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(triwiseFunctor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(pairwiseFunctor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));
    EXPECT_CALL(triwiseFunctor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));
  };
  setupFunctorMocks();

  // Give the container some particles so traversals are generated internally without crashing
  logicHandler.getContainer().addParticle((Molecule{{0.1, 0.1, 0.1}, {0., 0., 0.}, 0, 0}));
  logicHandler.getContainer().addParticle((Molecule{{0.2, 0.1, 0.1}, {0., 0., 0.}, 1, 0}));
  logicHandler.getContainer().addParticle((Molecule{{0.1, 0.2, 0.1}, {0., 0., 0.}, 2, 0}));

  // --- Iteration 0 ---
  // Check the expected interactions.
  logicHandler.updateContainer();
  EXPECT_CALL(pairwiseFunctor, AoSFunctor).Times(6);
  logicHandler.computeInteractionsPipeline(&pairwiseFunctor, autopas::InteractionTypeOption::pairwise);
  ::testing::Mock::VerifyAndClearExpectations(&pairwiseFunctor);

  EXPECT_CALL(triwiseFunctor, AoSFunctor).Times(3);
  logicHandler.computeInteractionsPipeline(&triwiseFunctor, autopas::InteractionTypeOption::triwise);
  ::testing::Mock::VerifyAndClearExpectations(&triwiseFunctor);

  setupFunctorMocks();

  // --- Iteration 1 ---
  logicHandler.updateContainer();
  EXPECT_CALL(pairwiseFunctor, AoSFunctor).Times(6);
  logicHandler.computeInteractionsPipeline(&pairwiseFunctor, autopas::InteractionTypeOption::pairwise);
  ::testing::Mock::VerifyAndClearExpectations(&pairwiseFunctor);

  // Move particles far apart. If a rebuild happens they would no longer be in each others neighbor lists.
  for (auto &p : logicHandler.getContainer()) {
    p.setR(p.getR() * 40.);
  }

  // Triwise requires a different container type. The switch forces the logicHandler to rebuild the container.
  // Because it rebuilds, it processes the new far-apart coordinates and registers 0 interactions.
  EXPECT_CALL(triwiseFunctor, AoSFunctor).Times(0);
  logicHandler.computeInteractionsPipeline(&triwiseFunctor, autopas::InteractionTypeOption::triwise);
  ::testing::Mock::VerifyAndClearExpectations(&triwiseFunctor);
}

/**
 * Test the behavior when the tuning phase takes more iterations than the specified tuning interval.
 */
TEST_F(TuningManagerTest, testTuningPhaseLongerThanTuningInterval) {
  constexpr unsigned int verletRebuildFrequency = 15;
  constexpr unsigned int tuningInterval = 10;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = tuningInterval,
      .maxSamples = 6,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const autopas::AutoTuner::SearchSpaceType searchSpace{
      arbitraryConfigurations::_arbitrary_config_2B_4,
      arbitraryConfigurations::_arbitrary_config_2B_2,
  };

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, verletRebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, verletRebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  constexpr size_t iterationsToDo = 35;
  size_t iterationsDone = 0;

  while (iterationsDone < iterationsToDo) {
    [[maybe_unused]] auto emigrants = logicHandler.updateContainer();
    const bool stillTuning =
        logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise);

    if (iterationsDone < searchSpace.size() * autoTunerInfo.maxSamples) {
      EXPECT_TRUE(stillTuning) << "AutoTuner should tune.";
    }
    if (iterationsDone >= searchSpace.size() * autoTunerInfo.maxSamples and iterationsDone < 2 * tuningInterval) {
      EXPECT_FALSE(stillTuning) << "AutoTuner should not tune.";
    }
    if (iterationsDone >= 2 * tuningInterval and
        iterationsDone < 2 * tuningInterval + searchSpace.size() * autoTunerInfo.maxSamples) {
      EXPECT_TRUE(stillTuning) << "AutoTuner should tune.";
    }
    if (iterationsDone >= 2 * tuningInterval + searchSpace.size() * autoTunerInfo.maxSamples) {
      EXPECT_FALSE(stillTuning) << "AutoTuner should not tune.";
    }
    ++iterationsDone;
  }
}

/**
 * Initialize a tuner, do a tuning phase, then instead of waiting for the full tuning interval restart the tuning
 * earlier via forceRetune.
 */
TEST_F(TuningManagerTest, testForceRetuneBetweenPhases) {
  constexpr unsigned int verletRebuildFrequency = 20;
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{2, 4, 2},
  };
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 3,
  };

  autopas::AutoTuner::SearchSpaceType searchSpace{arbitraryConfigurations::_arbitrary_config_2B_6,
                                                  arbitraryConfigurations::_arbitrary_config_2B_4,
                                                  arbitraryConfigurations::_arbitrary_config_2B_3};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, verletRebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, verletRebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  const size_t numExpectedTuningIterations = searchSpace.size() * autoTunerInfo.maxSamples;
  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  size_t iteration = 0;
  // 1. Expect a full tuning phase
  for (size_t i = 0; i < numExpectedTuningIterations; ++i, ++iteration) {
    logicHandler.updateContainer();
    EXPECT_TRUE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
        << "Tuner should still be tuning in iteration " << iteration;
  }

  // 2. First iteration after tuning phase
  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuilding after tuning finished.";
  EXPECT_FALSE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
      << "Tuner should be done tuning in the first iteration after the tuning phase.";
  ++iteration;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "No rebuilding expected here.";

  // Advance an extra iteration so we are clearly out of the tuning start boundary
  logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise);
  ++iteration;

  // 3. Instead of waiting the full tuning interval, restart tuning immediately
  tuningManager->forceRetune();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration))
      << "TuningManager does not recognize forceRetune() required rebuild";

  // 4. Expect a second full tuning phase
  for (size_t i = 0; i < numExpectedTuningIterations; ++i, ++iteration) {
    logicHandler.updateContainer();
    EXPECT_TRUE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
        << "Tuner should still be tuning after a forced retune in iteration " << iteration;
  }

  // 5. First iteration after the forced tuning phase
  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration))
      << "Expect rebuilding after the forced tuning phase finished.";
  EXPECT_FALSE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
      << "Tuner should be done tuning after the forced phase.";
}

/**
 * Test the correct AutoTuner behavior if a retuning is forced during a tuning phase.
 */
TEST_F(TuningManagerTest, testForceRetuneInPhase) {
  constexpr unsigned int verletRebuildFrequency = 20;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 3,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{2, 4, 2},
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const auto searchSpace = {arbitraryConfigurations::_arbitrary_config_2B_6,
                            arbitraryConfigurations::_arbitrary_config_2B_4,
                            arbitraryConfigurations::_arbitrary_config_2B_3};

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, verletRebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, verletRebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  const size_t numExpectedTuningIterations = searchSpace.size() * autoTunerInfo.maxSamples;
  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  // Do part of the tuning phase. After the loop we should be in the middle of sampling the second configuration.
  ASSERT_GT(autoTunerInfo.maxSamples, 1);
  ASSERT_GT(searchSpace.size(), 1);
  size_t iteration = 0;
  for (; iteration < autoTunerInfo.maxSamples + 1; ++iteration) {
    logicHandler.updateContainer();
    EXPECT_TRUE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
        << "Tuner should still be tuning.\nPhase 1, Iteration " << iteration;
  }

  // restart the full tuning phase
  tuningManager->forceRetune();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "TuningManager does not recognize forceRetune()";

  // expect a full tuning phase
  for (size_t i = 0; i < numExpectedTuningIterations; ++i, ++iteration) {
    logicHandler.updateContainer();
    EXPECT_TRUE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
        << "Tuner should still be tuning.\nPhase 2, Iteration " << iteration;
  }

  // first iteration after tuning phase
  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration))
      << "Expect rebuilding after the forced tuning phase finished.";
  EXPECT_FALSE((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)))
      << "Tuner should be done be tuning.\nIteration " << iteration;
}

/**
 * Test the AutoTuner with all valid pairwise configurations in the search space.
 */
TEST_F(TuningManagerTest, testAllConfigurations) {
  const autopas::NumberSetFinite<double> cellSizeFactors({1});
  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{8., 8., 8.},
      .cutoff = 1.8,
      .verletSkin = .2,
  };
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = std::numeric_limits<unsigned int>::max(),
      .maxSamples = 2,
  };

  // the NiceMock wrapper suppresses warnings from uninteresting function calls
  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));
  // Need to resize cells during loading, otherwise we get exceptions in SoAFunctors
  EXPECT_CALL(functor, SoALoader(::testing::Matcher<autopas::ReferenceParticleCell<Molecule> &>(_), _, _, _))
      .Times(testing::AtLeast(1))
      .WillRepeatedly(
          testing::WithArgs<0, 1>(testing::Invoke([](auto &cell, auto &buf) { buf.resizeArrays(cell.size()); })));
  EXPECT_CALL(functor, SoALoader(::testing::Matcher<FMCell &>(_), _, _, _))
      .Times(testing::AtLeast(1))
      .WillRepeatedly(
          testing::WithArgs<0, 1>(testing::Invoke([](auto &cell, auto &buf) { buf.resizeArrays(cell.size()); })));

  const auto searchSpace = generateAllValidConfigurations(autopas::InteractionTypeOption::pairwise);
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};
  auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);
  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);
  autopas::Logger::get()->set_level(autopas::Logger::LogLevel::off);

  std::map<autopas::ContainerOption, size_t> configsPerContainer;

  // Number of configs manually counted:
  // Configurations considered valid by cartesian product but are typically invalid due to
  // Traversal::isApplicableToDomain are still included in this count.
  //
  // Direct Sum:            ds_sequential               (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //   Subtotal:                                                                                              =   4
  // Direct Sum only supports CSF 1 => Multiply by 1

  configsPerContainer[autopas::ContainerOption::directSum] = 4;
  // LinkedCells:           lc_c08                      (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        lc_sliced                   (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        lc_sliced_balanced          (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3,
  //                                                     2 LB heuristics)                                     =  20
  //                        lc_sliced_c02               (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        lc_c18                      (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        lc_c01                      (AoS <=> SoA x 4 vecPat, noNewton3)                   =   5
  //                        lc_c01_combined_SoA         (SoA x 4 vecPat, noNewton3)                           =   4
  //                        lc_c04                      (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3) *     =  10
  //                        lc_c04_combined_SoA         (SoA x 4 vecPat, newton3 <=> noNewton3)         *     =   8
  //                        lc_c04_HCP                  (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3) *     =  10
  //   Subtotal:                                                                                              =  97
  // Linked Cells supports all CSFs (i.e. 0.5, 1.0, 1.5) => Multiply by 3
  // * C04 traversals will almost always not support CSF 0.5, but these will be excluded later.
  configsPerContainer[autopas::ContainerOption::linkedCells] = 291;

  // Linked Cells References:
  // same as linked Cells but without the squaredParticlesPerCell load estimator for sliced_balanced (-10 * 3  = -30)
  configsPerContainer[autopas::ContainerOption::linkedCellsReferences] =
      configsPerContainer[autopas::ContainerOption::linkedCells] - 30;

  // VerletLists:           vl_list_iteration           (AoS <=> SoA x 1 vecPat, noNewton3)                   =   2
  // VerletLists:           vl_list_iteration_27        (AoS <=> SoA, newton3 <=> noNewton3)                  =   4
  //   Subtotal:                                                                                              =   6
  // Verlet Lists only supports CSF >= 1 (i.e. 1.0, 1.5) => Multiply by 2
  configsPerContainer[autopas::ContainerOption::verletLists] = 12;

  // VerletListsCells:      vlc_sliced                  (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlc_sliced_balanced         (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3,
  //                                                     3 LB heuristics)                                     =  12
  //                        vlc_sliced_colored          (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlc_c18                     (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlc_c01                     (AoS <=> SoA x 1 vecPat, noNewton3)                   =   2
  //                        vlc_c08                     (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //   Subtotal:                                                                                              =  30
  // Verlet Lists Cells only supports CSF >= 1 (i.e. 1.0, 1.5) => Multiply by 2
  configsPerContainer[autopas::ContainerOption::verletListsCells] = 60;

  // VerletClusterLists:    vcl_cluster_iteration       (AoS <=> SoA x 4 vecPat, noNewton3)                   =   5
  //                        vcl_c06                     (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        vcl_c01_balanced            (AoS <=> SoA x 4 vecPat, noNewton3)                   =   5
  //                        vcl_sliced                  (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        vcl_sliced_c02              (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3)       =  10
  //                        vcl_sliced_balanced         (AoS <=> SoA x 4 vecPat, newton3 <=> noNewton3,
  //                                                     2 LB heuristics)                                     =  20
  //   Subtotal:                                                                                              =  60
  // Verlet Cluster Lists only support CSF 1 => Multiply by 1
  configsPerContainer[autopas::ContainerOption::verletClusterLists] = 60;

  // VarVerletListsAsBuild: vvl_as_built                (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //   Subtotal:                                                                                              =   4
  // Var Verlet Lists only supports CSF >= 1 (i.e. 1.0, 1.5) => Multiply by 2
  configsPerContainer[autopas::ContainerOption::varVerletListsAsBuild] = 8;

  // PairwiseVerletLists:   vlp_sliced                  (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlp_sliced_balanced         (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlp_sliced_colored          (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlp_c18                     (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //                        vlp_c01                     (AoS <=> SoA x 1 vecPat, noNewton3)                   =   2
  //                        vlp_c08                     (AoS <=> SoA x 1 vecPat, newton3 <=> noNewton3)       =   4
  //   Subtotal:                                                                                              =  22
  // Pairwise Verlet Lists only supports CSF >= 1 (i.e. 1.0, 1.5) => Multiply by 2
  configsPerContainer[autopas::ContainerOption::pairwiseVerletLists] = 44;

  // Octree:                ot_c01                      (AoS <=> SoA x 4 vecPat, noNewton3)                   =   5
  //                        ot_c18                      (AoS <=> SoA x 4 vecPat, newton3)                     =   5
  //   Subtotal:                                                                                              =  10
  // Octree only supports CSF 1 => Multiply by 1
  configsPerContainer[autopas::ContainerOption::octree] = 10;

  // --------------- Check that the manually determined values above match that automatically generated ---------------

  // check that there is an entry for every container.
  ASSERT_EQ(configsPerContainer.size(), autopas::ContainerOption::getAllOptions().size());

  // Check that there are the correct number of configurations per container, and print detailed breakdowns if not.
  for (const auto &container : autopas::ContainerOption::getAllOptions()) {
    const auto expectedNumConfigs = configsPerContainer.at(container);

    const auto actualNumConfigs =
        std::ranges::count_if(searchSpace, [container](const auto &config) { return config.container == container; });

    auto detailedConfigsPerTraversal = [&]() {
      // Filter configs for this container and group by traversal
      auto containerConfigs =
          searchSpace | std::views::filter([container](const auto &config) { return config.container == container; });

      // Count configurations per traversal
      std::map<autopas::TraversalOption, size_t> traversalCounts;
      std::ranges::for_each(containerConfigs,
                            [&traversalCounts](const auto &config) { ++traversalCounts[config.traversal]; });

      // Build error message
      std::ostringstream oss;
      oss << "\n Number of configurations per traversal for this container:";
      std::ranges::for_each(traversalCounts,
                            [&](const auto &pair) { oss << "\n  " << pair.first.to_string() << ": " << pair.second; });
      return oss.str();
    };

    EXPECT_EQ(actualNumConfigs, expectedNumConfigs)
        << "Unexpected number of configurations for container " << container.to_string()
        << ".\n Check that the manually determined values in AutoTunerTest::testAllConfigurations are correct!"
        << detailedConfigsPerTraversal();
  }

  // Check that the total number of configurations is correct and stop if not
  const size_t numberOfConfigs = std::accumulate(configsPerContainer.begin(), configsPerContainer.end(), 0ul,
                                                 [](auto acc, auto &pair) { return acc + pair.second; });
  ASSERT_EQ(numberOfConfigs, searchSpace.size())
      << "The calculated number of configurations is not equal to the cross product search space!";
  // total number of possible configurations * number of samples + last iteration after tuning

  // Manually determine how many configurations will not be applicable to the domain.
  // As the domain is rather ordinary, this probably will only result from configurations with traversals not supporting
  // CSF < 1.0, but where the container in general could support this.

  // All LC C04 traversals with CSF 0.5 are expected to not be applicable
  // => lc_c04 (10), lc_c04_combined_SoA (8), lc_c04_HCP (10) => 28 configurations
  // Similarly for Linked Cells References => 28 more

  constexpr size_t numConfigsExpectedNotApplicable{56};

  const size_t expectedNumberOfIterations =
      (numberOfConfigs - numConfigsExpectedNotApplicable) * autoTunerInfo.maxSamples + 1;

  ASSERT_GT(autoTunerInfo.tuningInterval, expectedNumberOfIterations)
      << "The tuning interval must be greater than the expected number of iterations! Fix this test.";

  size_t collectedSamples = 0;
  size_t iterations = 0;
  bool stillTuning = true;
  auto prevConfig = autopas::Configuration();

  // We should have the loop end at iterations == expectedNumberOfIterations, but for ease of debugging we extend this
  // to double. We don't use a while(stillTuning) to avoid infinite looping.
  for (; iterations < 2 * expectedNumberOfIterations; ++iterations) {
    if (collectedSamples == autoTunerInfo.maxSamples) {
      collectedSamples = 0;
      logicHandler.getContainer().deleteAllParticles();
    }

    // Should not have any leaving particles in this test
    auto leavingParticlesVec = logicHandler.updateContainer();
    EXPECT_EQ(leavingParticlesVec.size(), 0)
        << "A non-zero number of particles have left the container when none should!";
    stillTuning = logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise);
    ++collectedSamples;

    const auto currentConfig = tuningManager->getCurrentConfig(autopas::InteractionTypeOption::pairwise);
    if (stillTuning) {
      if (collectedSamples == 1) {
        EXPECT_NE(currentConfig, prevConfig)
            << "Iteration: " << iterations << " collectedSamples: " << collectedSamples;
      } else {
        EXPECT_EQ(currentConfig, prevConfig)
            << "Iteration: " << iterations << " collectedSamples: " << collectedSamples;
      }
    } else {
      // Increment iteration counter to "complete" this iteration
      ++iterations;
      break;
    }
    prevConfig = currentConfig;
  }

  EXPECT_EQ(expectedNumberOfIterations, iterations);
}

/**
 * This tests the rebuild logic of the AutoTuner for two configurations. (Direct Sum and Linked Cells)
 */
TEST_F(TuningManagerTest, testWillRebuildDL) {
  // also check if rebuild is detected if next config is invalid
  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 2,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};
  const autopas::AutoTuner::SearchSpaceType searchSpace{
      arbitraryConfigurations::_arbitrary_config_2B_1,
      arbitraryConfigurations::_arbitrary_config_2B_3,
  };

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  size_t iteration = 0;
  // Intended false positive
  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild in first iteration.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because we change config.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // LC NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // LC NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because reached end of tuning phase.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // optimum
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because not tuning.";
}

/**
 * Tests if AutoPas will correctly rebuild for new configurations (DS NoN3, DS N3, LC NoN3)
 */
TEST_F(TuningManagerTest, testWillRebuildDDL) {
  // also check if rebuild is detected if next config is invalid
  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 2,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const autopas::AutoTuner::SearchSpaceType searchSpace{
      arbitraryConfigurations::_arbitrary_config_2B_1,
      arbitraryConfigurations::_arbitrary_config_2B_0,
      arbitraryConfigurations::_arbitrary_config_2B_3,
  };

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  // updateContainer increments the logic handler's iteration counters for this time step and checks the rebuild
  // conditions afterwards.

  size_t iteration = 0;
  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild for first iteration.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because we change config.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS N3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS N3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because we change config.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // LC NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // LC NoN3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because reached end of tuning phase.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // optimum
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because not tuning.";
}

/**
 * This test simulates that the next config (which is checked by willRebuildNeighborLists) is invalid.
 */
TEST_F(TuningManagerTest, testWillRebuildDDLOneConfigKicked) {
  // also check if rebuild is detected if next config is invalid

  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 2,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const autopas::AutoTuner::SearchSpaceType searchSpace{
      arbitraryConfigurations::_arbitrary_config_2B_1,
      arbitraryConfigurations::_arbitrary_config_2B_0,
      arbitraryConfigurations::_arbitrary_config_2B_2,
  };

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(false));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  size_t iteration = 0;
  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild for first iteration.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS N3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // DS N3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because we change config.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // LC N3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because more samples needed.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // LC N3
  iteration++;

  logicHandler.updateContainer();
  EXPECT_TRUE(tuningManager->requiresRebuilding(iteration)) << "Expect rebuild because reached end of tuning phase.";
  logicHandler.computeInteractionsPipeline(&functor,
                                           autopas::InteractionTypeOption::pairwise);  // optimum
  iteration++;

  logicHandler.updateContainer();
  EXPECT_FALSE(tuningManager->requiresRebuilding(iteration)) << "Expect no rebuild because not tuning.";
}

/**
 * Generates exactly one valid configuration.
 */
TEST_F(TuningManagerTest, testOneConfig) {
  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 3,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};
  const auto searchSpace = {arbitraryConfigurations::_arbitrary_config_2B_3};
  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  EXPECT_EQ(arbitraryConfigurations::_arbitrary_config_2B_3,
            tuningManager->getCurrentConfig(autopas::InteractionTypeOption::pairwise));

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  size_t numSamples = 0;
  for (int i = 0; i < 5; ++i) {
    if (numSamples == autoTunerInfo.maxSamples) {
      numSamples = 0;
    }
    logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise);
    ++numSamples;
    EXPECT_EQ(arbitraryConfigurations::_arbitrary_config_2B_3,
              tuningManager->getCurrentConfig(autopas::InteractionTypeOption::pairwise));
  }
}

/**
 * Generates exactly one valid and one invalid configuration.
 *
 * The invalid configuration is rejected indefinitely in the first iteration, which leaves only one configuration. As
 * the search space was not trivial initially, there are still proper tuning phases, in which this configuration is
 * sampled.
 */
TEST_F(TuningManagerTest, testConfigSecondInvalid) {
  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 10,
      .maxSamples = 3,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};
  const auto searchSpace = {arbitraryConfigurations::_arbitrary_config_2B_3,
                            arbitraryConfigurations::_arbitrary_config_2B_2};
  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;

  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(false));
  EXPECT_CALL(functor, isVecPatternAllowed(::testing::_)).WillRepeatedly(::testing::Return(true));

  // In each tuning phase, the remaining configuration is sampled maxSamples times.
  constexpr size_t numTuningPhases = 2;
  for (size_t iteration = 0; iteration < numTuningPhases * autoTunerInfo.tuningInterval; ++iteration) {
    logicHandler.updateContainer();
    const bool expectTuning = iteration % autoTunerInfo.tuningInterval < autoTunerInfo.maxSamples;
    EXPECT_EQ(logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise),
              expectTuning)
        << "Iteration " << iteration;
    EXPECT_EQ(arbitraryConfigurations::_arbitrary_config_2B_2,
              tuningManager->getCurrentConfig(autopas::InteractionTypeOption::pairwise))
        << "Iteration " << iteration;
  }
}

void TuningManagerTest::testEndingTuningPhaseWithRejectedConfig(bool rejectIndefinitely) const {
  constexpr autopas::AutoTunerInfo autoTunerInfo{.tuningInterval = 100, .maxSamples = 1};
  constexpr unsigned int rebuildFrequency = 1;
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const autopas::AutoTuner::SearchSpaceType searchSpace{
      arbitraryConfigurations::_arbitrary_config_2B_0,
      arbitraryConfigurations::_arbitrary_config_2B_1,
      arbitraryConfigurations::_arbitrary_config_2B_2,
      arbitraryConfigurations::_arbitrary_config_2B_5,
  };

  autopas::TuningManager tuningManager{autoTunerInfo};
  tuningManager.addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);
  const auto &autoTuner = *tuningManager.getAutoTuners().at(autopas::InteractionTypeOption::pairwise);

  const autopas::LiveInfo info{};
  size_t iteration = 0;

  // 1) Sample the first config.
  EXPECT_TRUE(tuningManager.tune(iteration, info));
  const auto config1 = tuningManager.getCurrentConfig(autopas::InteractionTypeOption::pairwise);
  tuningManager.addMeasurement(180, 20, /*neighborListRebuilt*/ true, iteration,
                               autopas::InteractionTypeOption::pairwise);
  iteration++;

  // 2) The second config is rejected, which should immediately give the third one.
  EXPECT_TRUE(tuningManager.tune(iteration, info));
  const auto config2 = tuningManager.getCurrentConfig(autopas::InteractionTypeOption::pairwise);
  const auto [config3, stillTuningAfterReject2] =
      tuningManager.rejectConfiguration(config2, rejectIndefinitely, autopas::InteractionTypeOption::pairwise);
  EXPECT_TRUE(stillTuningAfterReject2);
  EXPECT_NE(config3, config1);
  EXPECT_NE(config3, config2);
  EXPECT_FALSE(tuningManager.tuningPhaseJustFinished());

  // 3) Sample the third config. Make it faster than the first one, so it becomes the optimum.
  tuningManager.addMeasurement(90, 10, /*neighborListRebuilt*/ true, iteration,
                               autopas::InteractionTypeOption::pairwise);
  iteration++;

  // 4) The final config is rejected, which ends the tuning phase.
  EXPECT_TRUE(tuningManager.tune(iteration, info));
  ASSERT_EQ(autoTuner.getConfigQueue().size(), 1) << "The rejected config has to be the last one of the tuning phase.";
  const auto config4 = tuningManager.getCurrentConfig(autopas::InteractionTypeOption::pairwise);
  const auto [configAfterReject4, stillTuningAfterReject4] =
      tuningManager.rejectConfiguration(config4, rejectIndefinitely, autopas::InteractionTypeOption::pairwise);
  EXPECT_FALSE(stillTuningAfterReject4);
  EXPECT_EQ(configAfterReject4, config3);
  EXPECT_TRUE(tuningManager.tuningPhaseJustFinished());
  iteration++;

  // The best config is used until the next tuning phase.
  EXPECT_FALSE(tuningManager.tune(iteration, info));
  EXPECT_FALSE(tuningManager.tuningPhaseJustFinished());
  EXPECT_EQ(tuningManager.getCurrentConfig(autopas::InteractionTypeOption::pairwise), config3);
}

/**
 * Tests that ending a tuning phase with a rejected configuration is handled the same way as ending it with a measured
 * one.
 *
 * Mimics a TuningManager with one AutoTuner trialling four configurations. The second and the final configurations will
 * be rejected. After the rejection of the final configuration, the tuning phase should be over and the best
 * configuration should be selected.
 */
TEST_F(TuningManagerTest, testEndingTuningPhaseWithRejectedConfig) {
  testEndingTuningPhaseWithRejectedConfig(true);
  testEndingTuningPhaseWithRejectedConfig(false);
}

/**
 * All generated configurations are thrown out at runtime.
 */
TEST_F(TuningManagerTest, testLastConfigThrownOut) {
  constexpr unsigned int rebuildFrequency = 20;
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{0., 0., 0.},
      .boxMax{10., 10., 10.},
  };
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 1000,
      .maxSamples = 3,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

  const auto searchSpace = {arbitraryConfigurations::_arbitrary_config_2B_3,
                            arbitraryConfigurations::_arbitrary_config_2B_4};
  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, rebuildFrequency, ""),
      autopas::InteractionTypeOption::pairwise);

  autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                               autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

  testing::NiceMock<MockPairwiseFunctor<Molecule>> functor;
  EXPECT_CALL(functor, isRelevantForTuning()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNewton3()).WillRepeatedly(::testing::Return(true));
  EXPECT_CALL(functor, allowsNonNewton3()).WillRepeatedly(::testing::Return(false));

  EXPECT_THROW((logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise)),
               autopas::utils::ExceptionHandler::AutoPasException);
}

/**
 * Test that the TuningManager correctly calculates the cross-tuner optimum
 * and forces the common container at the end of a tuning phase.
 */
TEST_F(TuningManagerTest, testSetOptimalConfigurationsCommonContainer) {
  constexpr unsigned int rebuildFrequency = 10;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 100,
      .maxSamples = 1,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies1{};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies2{};

  // Pairwise Search Space
  const autopas::AutoTuner::SearchSpaceType pairwiseSpace{arbitraryConfigurations::_arbitrary_config_2B_3,
                                                          arbitraryConfigurations::_arbitrary_config_2B_1};
  // Triwise Search Space
  const autopas::AutoTuner::SearchSpaceType triwiseSpace{arbitraryConfigurations::_arbitrary_config_3B_0,
                                                         arbitraryConfigurations::_arbitrary_config_3B_1};

  auto tunerManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tunerManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies1, pairwiseSpace, autoTunerInfo, rebuildFrequency, "2B"),
      autopas::InteractionTypeOption::pairwise);
  tunerManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies2, triwiseSpace, autoTunerInfo, rebuildFrequency, "3B"),
      autopas::InteractionTypeOption::triwise);

  const autopas::LiveInfo info{};
  size_t iteration = 0;

  // --- Phase: Sample the first configurations twice(DS) ---
  // Give DS a good rebuild time, but bad traversal time for triwise
  tunerManager->tune(iteration, info);
  tunerManager->addMeasurement(100, 10, true, iteration, autopas::InteractionTypeOption::pairwise);
  tunerManager->addMeasurement(100, 1000, true, iteration, autopas::InteractionTypeOption::triwise);
  iteration++;

  // --- Phase: Sample the second configurations (LC) ---
  // Give LC a worse rebuild, but equally good traversal time
  tunerManager->tune(iteration, info);
  tunerManager->addMeasurement(1000, 100, true, iteration, autopas::InteractionTypeOption::pairwise);
  tunerManager->addMeasurement(1000, 100, true, iteration, autopas::InteractionTypeOption::triwise);
  iteration++;

  // --- Trigger End of Tuning Phase ---
  // The TuningManager evaluates the evidence and finds that the best combination is to stay with Linked Cells
  // Pairwise would prefer DS, but we stay with LC to avoid excessive rebuilding
  tunerManager->tune(iteration, info);

  // Assert both tuners were forcefully locked into the LC container
  EXPECT_EQ(tunerManager->getCurrentConfig(autopas::InteractionTypeOption::pairwise),
            arbitraryConfigurations::_arbitrary_config_2B_3);
  EXPECT_EQ(tunerManager->getCurrentConfig(autopas::InteractionTypeOption::triwise),
            arbitraryConfigurations::_arbitrary_config_3B_0);

  // Assert both tuners correctly exited the tuning phase
  EXPECT_FALSE(tunerManager->getAutoTuners().at(autopas::InteractionTypeOption::pairwise)->inTuningPhase());
  EXPECT_FALSE(tunerManager->getAutoTuners().at(autopas::InteractionTypeOption::triwise)->inTuningPhase());
}

/**
 * Test that the TuningManager correctly calculates the cross-tuner optimum
 * and forces the common container at the end of a tuning phase.
 */
TEST_F(TuningManagerTest, testSetOptimalConfigurationsDifferentContainers) {
  constexpr unsigned int rebuildFrequency = 10;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 100,
      .maxSamples = 1,
  };
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies1{};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies2{};

  // Pairwise Search Space
  const autopas::AutoTuner::SearchSpaceType pairwiseSpace{arbitraryConfigurations::_arbitrary_config_2B_3,
                                                          arbitraryConfigurations::_arbitrary_config_2B_1};
  // Triwise Search Space
  const autopas::AutoTuner::SearchSpaceType triwiseSpace{arbitraryConfigurations::_arbitrary_config_3B_0,
                                                         arbitraryConfigurations::_arbitrary_config_3B_1};

  const auto tunerManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tunerManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies1, pairwiseSpace, autoTunerInfo, rebuildFrequency, "2B"),
      autopas::InteractionTypeOption::pairwise);
  tunerManager->addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies2, triwiseSpace, autoTunerInfo, rebuildFrequency, "3B"),
      autopas::InteractionTypeOption::triwise);

  const autopas::LiveInfo info{};
  size_t iteration = 0;

  // --- Phase: Sample the first configurations (DS) ---
  tunerManager->tune(iteration, info);  // Tuners transition to DS
  // Let Direct Sum perform good for pairwise, but bad for triwise
  tunerManager->addMeasurement(10, 10, true, iteration, autopas::InteractionTypeOption::pairwise);
  tunerManager->addMeasurement(10, 1000, true, iteration, autopas::InteractionTypeOption::triwise);
  iteration++;

  // --- Phase: Sample the second configurations (LC) ---
  tunerManager->tune(iteration, info);  // Tuners transition to LC
  // Let Linked Cells perform good for triwise, but bad for pairwise
  tunerManager->addMeasurement(10, 1000, true, iteration, autopas::InteractionTypeOption::pairwise);
  tunerManager->addMeasurement(10, 10, true, iteration, autopas::InteractionTypeOption::triwise);
  iteration++;

  // --- Trigger End of Tuning Phase ---
  // The TuningManager should evaluate the evidence and realize that switching containers between every pairwise and
  // triwise functor call is still better, even if we have to rebuild every time.
  tunerManager->tune(iteration, info);

  EXPECT_EQ(tunerManager->getCurrentConfig(autopas::InteractionTypeOption::pairwise),
            arbitraryConfigurations::_arbitrary_config_2B_1);
  EXPECT_EQ(tunerManager->getCurrentConfig(autopas::InteractionTypeOption::triwise),
            arbitraryConfigurations::_arbitrary_config_3B_0);

  // Assert both tuners correctly exited the tuning phase
  EXPECT_FALSE(tunerManager->getAutoTuners().at(autopas::InteractionTypeOption::pairwise)->inTuningPhase());
  EXPECT_FALSE(tunerManager->getAutoTuners().at(autopas::InteractionTypeOption::triwise)->inTuningPhase());
}

/**
 * Test that TuningManager only reports needing LiveInfo exactly when a tuning phase
 * is about to begin or has just started, and blocks it otherwise.
 */
TEST_F(TuningManagerTest, testLiveInfoRouting) {
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 100,
      .maxSamples = 1,
  };

  // We need a tuner that actually requests LiveInfo to test the gatekeeper
  const autopas::AutoTuner::SearchSpaceType searchSpace{arbitraryConfigurations::_arbitrary_config_2B_3};

  // Dummy strategy 1: Only needs standard LiveInfo (at the start of a phase)
  class DummyStrategyLiveInfo : public autopas::TuningStrategyInterface {
   public:
    bool needsLiveInfo() const override { return true; }
    bool needsDomainSimilarityStatistics() const override { return false; }
    autopas::TuningStrategyOption getOptionType() const override { return autopas::TuningStrategyOption::fullSearch; }
    bool optimizeSuggestions(std::vector<autopas::Configuration> &configQueue,
                             const autopas::EvidenceCollection &evidenceCollection) override {
      return true;
    }
    bool reset(size_t iteration, size_t tuningPhase, std::vector<autopas::Configuration> &configQueue,
               const autopas::EvidenceCollection &evidenceCollection) override {
      return true;
    }
  };

  // Dummy strategy 2: Only needs Domain Similarity Statistics (before a phase begins)
  class DummyStrategyDomainStats : public autopas::TuningStrategyInterface {
   public:
    bool needsLiveInfo() const override { return false; }
    bool needsDomainSimilarityStatistics() const override { return true; }
    autopas::TuningStrategyOption getOptionType() const override { return autopas::TuningStrategyOption::fullSearch; }
    bool optimizeSuggestions(std::vector<autopas::Configuration> &configQueue,
                             const autopas::EvidenceCollection &evidenceCollection) override {
      return true;
    }
    bool reset(size_t iteration, size_t tuningPhase, std::vector<autopas::Configuration> &configQueue,
               const autopas::EvidenceCollection &evidenceCollection) override {
      return true;
    }
  };

  // Loop over all 4 permutations:
  // [None, Only LiveInfoStrat, Only DomainStatsStrat, Both]
  for (const bool includeLiveInfoStrat : {false, true}) {
    for (const bool includeDomainStatsStrat : {false, true}) {
      autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};

      if (includeLiveInfoStrat) {
        tuningStrategies.emplace_back(std::make_unique<DummyStrategyLiveInfo>());
      }
      if (includeDomainStatsStrat) {
        tuningStrategies.emplace_back(std::make_unique<DummyStrategyDomainStats>());
      }

      auto autoTuner = std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, 20, "");

      const auto tunerManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
      tunerManager->addAutoTuner(std::move(autoTuner), autopas::InteractionTypeOption::pairwise);

      // Iteration 0: Start of Phase -> Should need info ONLY if a strategy requests LiveInfo
      EXPECT_EQ(tunerManager->needsLiveInfo(0), includeLiveInfoStrat)
          << "Failed at Iteration 0 with includeLiveInfoStrat=" << includeLiveInfoStrat
          << " and includeDomainStatsStrat=" << includeDomainStatsStrat;

      // Iteration 50: Middle of Phase -> Should ALWAYS be false, regardless of strategies
      EXPECT_FALSE(tunerManager->needsLiveInfo(50))
          << "Failed at Iteration 50 with includeLiveInfoStrat=" << includeLiveInfoStrat
          << " and includeDomainStatsStrat=" << includeDomainStatsStrat;

      // Iteration 95: Phase about to begin -> Should need info ONLY if a strategy requests DomainStats
      EXPECT_EQ(tunerManager->needsLiveInfo(95), includeDomainStatsStrat)
          << "Failed at Iteration 95 with includeLiveInfoStrat=" << includeLiveInfoStrat
          << " and includeDomainStatsStrat=" << includeDomainStatsStrat;

      // Iteration 100: Start of new Phase -> Should need info ONLY if a strategy requests LiveInfo
      EXPECT_EQ(tunerManager->needsLiveInfo(100), includeLiveInfoStrat)
          << "Failed at Iteration 100 with includeLiveInfoStrat=" << includeLiveInfoStrat
          << " and includeDomainStatsStrat=" << includeDomainStatsStrat;
    }
  }
}

/**
 * Verifies that when pairwise and triwise tuners share a VerletLists container and the triwise traversal lazily
 * prepares or rebuilds lists inside prepareForTraversal(), that rebuild time is recorded in the triwise AutoTuner's
 * rebuild evidence rather than dropped, while reusing lists without preparation records zero rebuild time.
 */
TEST_F(TuningManagerTest, testPrepareForTraversalRecordedInAutoTunerRebuildEvidence) {
  constexpr unsigned int rebuildFrequency = 10;
  constexpr double cutoff = 1.0;
  constexpr double skin = 0.2;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 100,
      .maxSamples = 2,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin{1., 1., 1.},
      .boxMax{4., 4., 4.},
      .cutoff = cutoff,
      .verletSkin = skin,
  };

  const autopas::Configuration triwiseIntersection{autopas::ContainerOption::verletLists,
                                                   1.0,
                                                   autopas::TraversalOption::vl_list_intersection,
                                                   autopas::LoadEstimatorOption::none,
                                                   autopas::DataLayoutOption::aos,
                                                   autopas::Newton3Option::disabled,
                                                   autopas::InteractionTypeOption::triwise,
                                                   autopas::VectorizationPatternOption::NA};
  const autopas::Configuration triwiseC27N3{autopas::ContainerOption::verletLists,
                                            1.0,
                                            autopas::TraversalOption::vl_list_iteration_c27,
                                            autopas::LoadEstimatorOption::none,
                                            autopas::DataLayoutOption::aos,
                                            autopas::Newton3Option::enabled,
                                            autopas::InteractionTypeOption::triwise,
                                            autopas::VectorizationPatternOption::NA};

  const std::vector<std::pair<autopas::Configuration, bool>> triwiseCases{
      {_confVl_list_iteration_3b, false},
      {_confVl_pair_list_iteration_3b, true},
      {triwiseIntersection, true},
      {triwiseC27N3, true},
  };

  const autopas::Configuration triwiseDummySecondConfig{autopas::ContainerOption::verletLists,
                                                        1.0,
                                                        autopas::TraversalOption::vl_list_iteration_c27,
                                                        autopas::LoadEstimatorOption::none,
                                                        autopas::DataLayoutOption::aos,
                                                        autopas::Newton3Option::disabled,
                                                        autopas::InteractionTypeOption::triwise,
                                                        autopas::VectorizationPatternOption::NA};

  for (const auto &[triwiseConfig, expectPreparedRebuild] : triwiseCases) {
    autopas::AutoTuner::TuningStrategiesListType strategies2B{};
    autopas::AutoTuner::TuningStrategiesListType strategies3B{};
    const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
    // Single-config pairwise space is trivial (does not tune), so 3B tunes immediately while sharing VerletLists.
    tuningManager->addAutoTuner(
        std::make_unique<autopas::AutoTuner>(strategies2B, autopas::AutoTuner::SearchSpaceType{_confVl_list_iteration},
                                             autoTunerInfo, rebuildFrequency, "2B"),
        autopas::InteractionTypeOption::pairwise);
    // Include a second VerletLists config so the 3B search space is non-trivial and collects Evidence.
    const autopas::AutoTuner::SearchSpaceType triwiseSpace{triwiseConfig, triwiseDummySecondConfig};
    tuningManager->addAutoTuner(
        std::make_unique<autopas::AutoTuner>(strategies3B, triwiseSpace, autoTunerInfo, rebuildFrequency, "3B"),
        autopas::InteractionTypeOption::triwise);

    autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                                 autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);

    // Populate a 3x3x3 owned grid plus nearby halo particles so list preparation does measurable work.
    size_t id = 0;
    for (int ix = 0; ix < 3; ++ix) {
      for (int iy = 0; iy < 3; ++iy) {
        for (int iz = 0; iz < 3; ++iz) {
          logicHandler.addParticle(Molecule{{1.2 + 0.8 * ix, 1.2 + 0.8 * iy, 1.2 + 0.8 * iz}, {0., 0., 0.}, id++, 0});
        }
      }
    }
    const std::vector<Molecule> halos{
        Molecule{{0.75, 1.2, 1.2}, {0., 0., 0.}, id++, 0},
        Molecule{{0.75, 1.6, 1.2}, {0., 0., 0.}, id++, 0},
    };

    mdLib::LJFunctor<Molecule, true, false, autopas::FunctorN3Modes::Both, false> ljFunctor(cutoff);
    ljFunctor.setParticleProperties(24.0, 1.0);
    mdLib::AxilrodTellerMutoFunctor<Molecule, false, autopas::FunctorN3Modes::Both, false> atmFunctor(cutoff);
    atmFunctor.setParticleProperties(1.0);

    for (unsigned int step = 0; step < 2 * autoTunerInfo.maxSamples; ++step) {
      logicHandler.updateContainer();
      for (const auto &h : halos) {
        logicHandler.addHaloParticle(h);
      }
      logicHandler.computeInteractionsPipeline(&ljFunctor, autopas::InteractionTypeOption::pairwise);
      logicHandler.computeInteractionsPipeline(&atmFunctor, autopas::InteractionTypeOption::triwise);
    }

    const auto *evidenceVec = tuningManager->getAutoTuners()
                                  .at(autopas::InteractionTypeOption::triwise)
                                  ->getEvidenceCollection()
                                  .getEvidence(triwiseConfig);
    ASSERT_NE(evidenceVec, nullptr) << "Expected evidence to be collected for " << triwiseConfig;
    ASSERT_FALSE(evidenceVec->empty());
    if (expectPreparedRebuild) {
      EXPECT_GT(evidenceVec->front().rebuildValue, 0)
          << "Expected prepareForTraversal() rebuild time to be recorded for " << triwiseConfig;
    } else {
      EXPECT_EQ(evidenceVec->front().rebuildValue, 0)
          << "Expected no rebuild sample when reusing pairwise VerletLists for " << triwiseConfig;
    }
  }
}

/**
 * Verifies that combining pairwise and triwise functors over multiple timesteps (rebuild, non-rebuild, and subsequent
 * rebuild steps) produces exact forces and potential energies matching DirectSum across all VerletLists traversal
 * combinations (as well as mixed LinkedCells/VerletLists combinations) and both 2B->3B and 3B->2B call orders.
 */
TEST_F(TuningManagerTest, testCombinedPairwiseAndTriwiseRebuildAllConfigurations) {
  constexpr unsigned int rebuildFrequency = 2;
  constexpr double cutoff = 1.0;
  constexpr double skin = 0.2;
  constexpr std::array<double, 3> boxMin{1., 1., 1.};
  constexpr std::array<double, 3> boxMax{4., 4., 4.};
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 100,
      .maxSamples = 1,
  };
  constexpr autopas::LogicHandlerInfo logicHandlerInfo{
      .boxMin = boxMin,
      .boxMax = boxMax,
      .cutoff = cutoff,
      .verletSkin = skin,
  };

  // Build deterministic well-spaced owned and halo particles including an (owned, halo1, halo2) boundary triplet.
  std::vector<Molecule> ownedParticles;
  size_t id = 0;
  for (int ix = 0; ix < 3; ++ix) {
    for (int iy = 0; iy < 3; ++iy) {
      for (int iz = 0; iz < 3; ++iz) {
        ownedParticles.emplace_back(std::array<double, 3>{1.18 + 0.82 * ix, 1.18 + 0.82 * iy, 1.18 + 0.82 * iz},
                                    std::array<double, 3>{0., 0., 0.}, id++, 0);
      }
    }
  }
  std::vector<Molecule> haloParticles;
  for (const auto &pos : {std::array<double, 3>{0.72, 1.18, 1.18}, std::array<double, 3>{0.72, 1.62, 1.18},
                          std::array<double, 3>{0.72, 2.00, 2.00}, std::array<double, 3>{4.35, 2.82, 2.82},
                          std::array<double, 3>{2.00, 0.72, 2.00}}) {
    Molecule h(pos, {0., 0., 0.}, id++, 0);
    h.setOwnershipState(autopas::OwnershipState::halo);
    haloParticles.push_back(h);
  }

  using LJFunctorGlobals = mdLib::LJFunctor<Molecule, true, false, autopas::FunctorN3Modes::Both, true>;
  using ATMFunctorGlobals = mdLib::AxilrodTellerMutoFunctor<Molecule, false, autopas::FunctorN3Modes::Both, true>;

  // Compute reference forces and global potential energies with DirectSum.
  std::map<size_t, std::array<double, 3>> refForcesById;
  double refPairEnergy = 0.0;
  double refTriEnergy = 0.0;
  {
    autopas::DirectSum<Molecule> directSum(boxMin, boxMax, cutoff, skin, 0, 0);
    for (const auto &p : ownedParticles) {
      directSum.addParticle(p);
    }
    for (const auto &h : haloParticles) {
      directSum.addHaloParticle(h);
    }

    LJFunctorGlobals ljRef(cutoff);
    ljRef.setParticleProperties(24.0, 1.0);
    autopas::DSSequentialTraversal<FMCell, LJFunctorGlobals> dsPair(ljRef, directSum.getInteractionLength(),
                                                                    autopas::DataLayoutOption::aos, false);
    ljRef.initTraversal();
    directSum.computeInteractions(&dsPair);
    ljRef.endTraversal(false);
    refPairEnergy = ljRef.getPotentialEnergy();

    ATMFunctorGlobals atmRef(cutoff);
    atmRef.setParticleProperties(1.0);
    autopas::DSSequentialTraversal<FMCell, ATMFunctorGlobals> dsTri(atmRef, directSum.getInteractionLength(),
                                                                    autopas::DataLayoutOption::aos, false);
    atmRef.initTraversal();
    directSum.computeInteractions(&dsTri);
    atmRef.endTraversal(false);
    refTriEnergy = atmRef.getPotentialEnergy();

    for (auto iter = directSum.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
      refForcesById[iter->getID()] = iter->getF();
    }
  }
  ASSERT_NE(refPairEnergy, 0.0);
  ASSERT_NE(refTriEnergy, 0.0);

  const std::vector<autopas::Configuration> pairwiseConfigs{
      _confVl_list_iteration,
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_iteration,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::soa, autopas::Newton3Option::disabled,
       autopas::InteractionTypeOption::pairwise, autopas::VectorizationPatternOption::p1xVec},
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_iteration_c27,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::aos, autopas::Newton3Option::disabled,
       autopas::InteractionTypeOption::pairwise, autopas::VectorizationPatternOption::NA},
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_iteration_c27,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::aos, autopas::Newton3Option::enabled,
       autopas::InteractionTypeOption::pairwise, autopas::VectorizationPatternOption::NA},
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_iteration_c27,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::soa, autopas::Newton3Option::enabled,
       autopas::InteractionTypeOption::pairwise, autopas::VectorizationPatternOption::p1xVec},
      {autopas::ContainerOption::linkedCells, 1.0, autopas::TraversalOption::lc_c08, autopas::LoadEstimatorOption::none,
       autopas::DataLayoutOption::aos, autopas::Newton3Option::enabled, autopas::InteractionTypeOption::pairwise,
       autopas::VectorizationPatternOption::NA},
  };

  const std::vector<autopas::Configuration> triwiseConfigs{
      _confVl_list_iteration_3b,
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_iteration_c27,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::aos, autopas::Newton3Option::disabled,
       autopas::InteractionTypeOption::triwise, autopas::VectorizationPatternOption::NA},
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_iteration_c27,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::aos, autopas::Newton3Option::enabled,
       autopas::InteractionTypeOption::triwise, autopas::VectorizationPatternOption::NA},
      {autopas::ContainerOption::verletLists, 1.0, autopas::TraversalOption::vl_list_intersection,
       autopas::LoadEstimatorOption::none, autopas::DataLayoutOption::aos, autopas::Newton3Option::disabled,
       autopas::InteractionTypeOption::triwise, autopas::VectorizationPatternOption::NA},
      _confVl_pair_list_iteration_3b,
      {autopas::ContainerOption::linkedCells, 1.0, autopas::TraversalOption::lc_c08, autopas::LoadEstimatorOption::none,
       autopas::DataLayoutOption::aos, autopas::Newton3Option::enabled, autopas::InteractionTypeOption::triwise,
       autopas::VectorizationPatternOption::NA},
  };

  auto verifyPair = [&](const autopas::Configuration &config2B, const autopas::Configuration &config3B,
                        const bool triwiseFirst) {
    autopas::AutoTuner::TuningStrategiesListType strategies2B{};
    autopas::AutoTuner::TuningStrategiesListType strategies3B{};
    const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
    tuningManager->addAutoTuner(
        std::make_unique<autopas::AutoTuner>(strategies2B, autopas::AutoTuner::SearchSpaceType{config2B}, autoTunerInfo,
                                             rebuildFrequency, "2B"),
        autopas::InteractionTypeOption::pairwise);
    tuningManager->addAutoTuner(
        std::make_unique<autopas::AutoTuner>(strategies3B, autopas::AutoTuner::SearchSpaceType{config3B}, autoTunerInfo,
                                             rebuildFrequency, "3B"),
        autopas::InteractionTypeOption::triwise);

    autopas::LogicHandler<Molecule> logicHandler(tuningManager, logicHandlerInfo, rebuildFrequency, "",
                                                 autoTunerInfo.aosSortingThreshold, autoTunerInfo.soaSortingThreshold);
    for (const auto &p : ownedParticles) {
      logicHandler.addParticle(p);
    }

    LJFunctorGlobals ljFunctor(cutoff);
    ljFunctor.setParticleProperties(24.0, 1.0);
    ATMFunctorGlobals atmFunctor(cutoff);
    atmFunctor.setParticleProperties(1.0);

    // Run 3 timesteps: step 0 = rebuild, step 1 = non-rebuild (reusing/preparing lists), step 2 = rebuild again.
    for (unsigned int step = 0; step < 3; ++step) {
      const auto leaving = logicHandler.updateContainer();
      ASSERT_TRUE(leaving.empty());
      for (const auto &h : haloParticles) {
        logicHandler.addHaloParticle(h);
      }
      for (auto iter = logicHandler.begin(autopas::IteratorBehavior::ownedOrHalo); iter.isValid(); ++iter) {
        iter->setF({0., 0., 0.});
      }

      if (triwiseFirst) {
        logicHandler.computeInteractionsPipeline(&atmFunctor, autopas::InteractionTypeOption::triwise);
        logicHandler.computeInteractionsPipeline(&ljFunctor, autopas::InteractionTypeOption::pairwise);
      } else {
        logicHandler.computeInteractionsPipeline(&ljFunctor, autopas::InteractionTypeOption::pairwise);
        logicHandler.computeInteractionsPipeline(&atmFunctor, autopas::InteractionTypeOption::triwise);
      }

      const std::string ctx = "step=" + std::to_string(step) + " triwiseFirst=" + std::to_string(triwiseFirst) +
                              "\n  2B: " + config2B.toString() + "\n  3B: " + config3B.toString();
      EXPECT_NEAR(ljFunctor.getPotentialEnergy(), refPairEnergy, 1e-8 * std::max(1.0, std::abs(refPairEnergy))) << ctx;
      EXPECT_NEAR(atmFunctor.getPotentialEnergy(), refTriEnergy, 1e-8 * std::max(1.0, std::abs(refTriEnergy))) << ctx;

      size_t ownedCount = 0;
      for (auto iter = logicHandler.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
        ++ownedCount;
        const auto &refF = refForcesById.at(iter->getID());
        const auto &gotF = iter->getF();
        for (size_t d = 0; d < 3; ++d) {
          EXPECT_NEAR(gotF[d], refF[d], 1e-8 * std::max(1.0, std::abs(refF[d])))
              << "Particle ID " << iter->getID() << " dim " << d << " " << ctx;
        }
      }
      EXPECT_EQ(ownedCount, ownedParticles.size()) << ctx;
    }
  };

  for (const auto &config2B : pairwiseConfigs) {
    for (const auto &config3B : triwiseConfigs) {
      verifyPair(config2B, config3B, /*triwiseFirst*/ false);
    }
  }

  // Also verify reversed (3B -> 2B) call order for shared VerletLists combinations with differing list layouts/N3.
  for (const auto &config3B : {triwiseConfigs[2], triwiseConfigs[3], triwiseConfigs[4]}) {
    verifyPair(pairwiseConfigs[0], config3B, /*triwiseFirst*/ true);
    verifyPair(pairwiseConfigs[2], config3B, /*triwiseFirst*/ true);
    verifyPair(pairwiseConfigs[3], config3B, /*triwiseFirst*/ true);
  }
}