/**
 * @file SimulatedAnnealingTest.cpp
 * @author Niklas Ladurner
 * @date 27.11.2026
 */

#include "SimulatedAnnealingTest.h"

/**
 * @brief Tests the constructor of the SimulatedAnnealing tuning strategy on whether it correctly throws an exception
 * for invalid arguments.
 */
TEST_P(SimulatedAnnealingConstructorTest, constructorRejectsInvalidArguments) {
  const auto &params = GetParam();
  EXPECT_THROW(autopas::SimulatedAnnealing(params.maxEvidence, _seed, params.initialTemperature, params.endTemperature,
                                           params.exclusionFactor, params.exclusionLookbackWindowSize),
               autopas::utils::ExceptionHandler::AutoPasException);
}

INSTANTIATE_TEST_SUITE_P(ConstructorInstantiation, SimulatedAnnealingConstructorTest,
                         ::testing::Values(SAConstructorParams{"InitTempSmallerEndTemp", 10, 1.0, 2.0, 3.0, 2},
                                           SAConstructorParams{"InitTempEqEndTemp", 10, 2.0, 2.0, 3.0, 2},
                                           SAConstructorParams{"EndTempNegative", 10, 0.2, -0.2, 3.0, 2},
                                           SAConstructorParams{"EndTempZero", 10, 0.2, 0.0, 3.0, 2},
                                           SAConstructorParams{"ExclusionLookbackWindowSizeZero", 10, 0.2, 0.01, 3.0,
                                                               0},
                                           SAConstructorParams{"ExclusionFactorNegative", 10, 0.2, 0.01, -3.0, 2},
                                           SAConstructorParams{"ExclusionFactorZero", 10, 0.2, 0.01, 0.0, 2},
                                           SAConstructorParams{"MaxEvidenceZero", 0, 0.2, 0.01, 3.0, 2}),
                         [](const ::testing::TestParamInfo<SAConstructorParams> &info) { return info.param.testName; });

/**
 * @brief The exclusion of slow configurations can be disabled by setting exclusionFactor = infinity, so that value
 * should be accepted by the constructor.
 */
TEST_F(SimulatedAnnealingTest, constructorAcceptsExclusionFactorInf) {
  EXPECT_NO_THROW(autopas::SimulatedAnnealing(10, _seed, 0.2, 0.01, _factorNoExclusion, _exclusionLookbackWindowSize));
}

/**
 * @brief Calling reset() should reset the currentTemperature to initialTemperature.
 */
TEST_F(SimulatedAnnealingTest, resetSetsCurrentTemperatureToInitialTemperature) {
  constexpr double initialTemperature = 0.02;
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, initialTemperature, 0.01, 3.0,
                                                 _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;

  auto configQueue = smallQueue();
  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
  EXPECT_EQ(simulatedAnnealing.getCurrentTemperature(), initialTemperature);
}

/**
 * @brief Calling reset() without any evidence should leave the passed configuration queue unchanged.
 */
TEST_F(SimulatedAnnealingTest, resetNoEvidenceQueueUnchanged) {
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, 3.0, _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;

  auto configQueue = smallQueue();
  const auto before = configQueue;
  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
  EXPECT_EQ(configQueue, before);
}

/**
 * @brief Calling reset() should swap the latest optimum to the back of the configuration queue (warm start).
 */
TEST_F(SimulatedAnnealingTest, resetSwapsBackLatestOptimum) {
  using namespace arbitraryConfigurations;
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, 3.0, _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;

  evidenceCollection.addEvidence(_arbitrary_config_2B_0, {0, 0, 10});  // best config
  evidenceCollection.addEvidence(_arbitrary_config_2B_1, {1, 0, 20});

  auto configQueue = smallQueue();
  const auto before = configQueue;
  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
  EXPECT_EQ(configQueue.back(), _arbitrary_config_2B_0);

  // Verify that the result queue is just a permutation of the input queue
  EXPECT_THAT(configQueue, ::testing::UnorderedElementsAreArray(before));
}

/**
 * @brief Calling reset() with an empty queue should not throw any exceptions.
 */
TEST_F(SimulatedAnnealingTest, resetAcceptsEmptyQueue) {
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, 3.0, _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  std::vector<autopas::Configuration> configQueue;

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
}

/**
 * @brief Once maxEvidence samples have been received through addEvidence() calls, the tuning strategy should wipe the
 * configuration queue and return true on optimizeSuggestions().
 */
TEST_F(SimulatedAnnealingTest, optimizeSuggestionsClearsQueueOnMaxEvidence) {
  autopas::SimulatedAnnealing simulatedAnnealing(1, _seed, 0.02, 0.01, 3.0, _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  auto configQueue = smallQueue();

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
  const autopas::Evidence evidence{1, 1, 10};
  measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, evidence);

  EXPECT_TRUE(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection));
  EXPECT_TRUE(configQueue.empty());
}

/**
 * @brief Calling optimizeSuggestions() on an empty configuration queue should not throw any exceptions.
 */
TEST_F(SimulatedAnnealingTest, optimizeSuggestionsAcceptsEmptyQueue) {
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, 3.0, _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  std::vector<autopas::Configuration> configQueue;

  EXPECT_FALSE(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection));
  EXPECT_TRUE(configQueue.empty());
}

/**
 * @brief Calling optimizeSuggestions() should swap a new proposal to the back of the configuration queue.
 */
TEST_F(SimulatedAnnealingTest, optimizeSuggestionsProposesNewConfig) {
  using namespace arbitraryConfigurations;
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, 3.0, _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;

  evidenceCollection.addEvidence(_arbitrary_config_2B_0, {0, 0, 10});
  evidenceCollection.addEvidence(_arbitrary_config_2B_1, {1, 0, 20});

  auto configQueue = smallQueue();

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));

  const autopas::Evidence evidence{1, 1, 30};
  measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, evidence);

  const auto before = configQueue;
  EXPECT_FALSE(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection));
  const auto currentConfigOptional = simulatedAnnealing.getCurrentConfiguration();
  EXPECT_NE(currentConfigOptional, configQueue.back());
  // Check that the result queue is just a permutation of the input queue
  EXPECT_THAT(configQueue, ::testing::UnorderedElementsAreArray(before));
}

/**
 * @brief A configuration that was measured to be better than the current configuration in the annealing process should
 * be accepted.
 */
TEST_F(SimulatedAnnealingTest, annealingMetropolisAcceptsImprovement) {
  using namespace arbitraryConfigurations;

  // Exclusion disabled, as that is not tested here and would interfere.
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, _factorNoExclusion,
                                                 _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  evidenceCollection.addEvidence(_arbitrary_config_2B_0, {0, 0, 10});
  evidenceCollection.addEvidence(_arbitrary_config_2B_1, {1, 0, 20});
  auto configQueue = smallQueue();

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
  // First measurement of a tuning phase becomes the current state without any comparison
  measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, {10, 1, 100});
  EXPECT_EQ(simulatedAnnealing.getCurrentConfiguration(), _arbitrary_config_2B_0);

  EXPECT_FALSE(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection));
  const auto proposal = measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, {11, 1, 50});
  EXPECT_EQ(simulatedAnnealing.getCurrentConfiguration(), proposal);
}

/**
 * @brief A configuration that was measured to be worse than the current configuration is accepted with probability
 * exp(-Δ / T_current). This testcase deliberately sets a very low temperature, so the acceptance probability is
 * practically 0.
 */
TEST_F(SimulatedAnnealingTest, annealingMetropolisRejectsWorseAtLowTemperature) {
  using namespace arbitraryConfigurations;

  // Exclusion disabled, as that is not tested here and would interfere.
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 1e-9, 1e-10, _factorNoExclusion,
                                                 _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;

  evidenceCollection.addEvidence(_arbitrary_config_2B_0, {0, 0, 10});
  evidenceCollection.addEvidence(_arbitrary_config_2B_1, {1, 0, 20});

  auto configQueue = smallQueue();

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));

  const autopas::Evidence evidence{10, 1, 100};
  measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, evidence);

  const auto firstSelectedConfig = simulatedAnnealing.getCurrentConfiguration();
  EXPECT_EQ(firstSelectedConfig, _arbitrary_config_2B_0);

  EXPECT_FALSE(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection));
  const autopas::Evidence secondEvidence{11, 1, 200};
  measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, secondEvidence);

  // The difference to the annealingMetropolisAcceptsImprovement testcase is that the evidence added here is
  // worse by a factor 2 than the current config. Consequently, there should be no change in the current configuration
  // (acceptance probability < exp(-10^9), in practice 0)
  const auto secondSelectedConfig = simulatedAnnealing.getCurrentConfiguration();
  EXPECT_EQ(secondSelectedConfig, _arbitrary_config_2B_0);
}

/**
 * @brief The temperature should cool down during the tuning phase.
 */
TEST_F(SimulatedAnnealingTest, annealingTemperatureCoolsOverTuningPhase) {
  constexpr size_t maxEvidence = 5;
  constexpr double initialTemperature = 0.2;
  constexpr double endTemperature = 0.01;

  autopas::SimulatedAnnealing simulatedAnnealing(maxEvidence, _seed, initialTemperature, endTemperature, 3.0,
                                                 _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  auto configQueue = mediumQueue();

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));

  bool wiped = false;
  double tempOfLastComparison = 0.0;
  // The cooling factor is applied after each comparison and N measurements give N-1 comparisons.
  for (size_t i = 0; i < maxEvidence; i++) {
    tempOfLastComparison = simulatedAnnealing.getCurrentTemperature();
    const autopas::Evidence evidence{i, 1, 200};
    measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, evidence);
    wiped = simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection);
  }

  EXPECT_TRUE(wiped);
  EXPECT_TRUE(configQueue.empty());
  EXPECT_NEAR(tempOfLastComparison, endTemperature, 1e-12);
}

/**
 * @brief The SimulatedAnnealing tuning strategy offers an exclusionFactor parameter that excludes slow configurations
 * based on evidence from previous tuning phases. If no configurations are left to propose, optimizeSuggestions()
 * returns true and wipes the configuration queue. Setting exclusionFactor to infinity disables the exclusion.
 */
TEST_P(SimulatedAnnealingExclusionTest, exclusionOnPreviousPhaseEvidence) {
  using namespace arbitraryConfigurations;

  const auto &params = GetParam();

  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.02, 0.01, params.exclusionFactor,
                                                 _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  auto configQueue = mediumQueue();

  // In tuning phase 0, _arbitrary_config_2B_0 is the optimum and all other configs are slower by factor 2x
  evidenceCollection.addEvidence(_arbitrary_config_2B_0, {0, 0, 100});
  for (size_t i = 1; i < configQueue.size(); ++i) {
    evidenceCollection.addEvidence(configQueue.at(i), {i, 0, 200});
  }

  EXPECT_FALSE(simulatedAnnealing.reset(10, 1, configQueue, evidenceCollection));
  EXPECT_EQ(configQueue.back(), _arbitrary_config_2B_0);

  const autopas::Evidence evidence{1, 1, 200};
  evidenceCollection.addEvidence(configQueue.back(), evidence);
  simulatedAnnealing.addEvidence(configQueue.back(), evidence);
  configQueue.pop_back();

  // All configurations that could be proposed have had evidence values 2x the current configs measurement in
  // the same previous phase, thus Δ = 1. If Δ > exclusionFactor*currentTemperature, the strategy should wipe the queue
  EXPECT_EQ(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection), params.expectWipe);
  EXPECT_EQ(configQueue.empty(), params.expectWipe);
}

INSTANTIATE_TEST_SUITE_P(ExclusionFactorInstantiation, SimulatedAnnealingExclusionTest,
                         ::testing::Values(SAExclusionParams{"FactorExcludesSlowConfigs", 3.0, true},
                                           SAExclusionParams{"FactorInfExcludesNoConfigs",
                                                             std::numeric_limits<double>::infinity(), false}),
                         [](const ::testing::TestParamInfo<SAExclusionParams> &info) { return info.param.testName; });

/**
 * @brief The SimulatedAnnealing tuning strategy depends on random numbers. This test verifies that for the same seed,
 * the tuning strategy behaves deterministically.
 */
TEST_F(SimulatedAnnealingTest, annealingDeterministicBehaviourForSameSeed) {
  constexpr size_t maxEvidence = 5;

  auto runTuningPhaseWithSeed = [&](unsigned long seed) {
    autopas::SimulatedAnnealing simulatedAnnealing(maxEvidence, seed, 0.2, 0.01, _factorNoExclusion,
                                                   _exclusionLookbackWindowSize);
    autopas::EvidenceCollection evidenceCollection;
    auto configQueue = mediumQueue();
    std::vector<autopas::Configuration> measuredConfigs;
    simulatedAnnealing.reset(0, 0, configQueue, evidenceCollection);

    for (size_t i = 0; not configQueue.empty(); ++i) {
      const autopas::Evidence evidence{i, 0, static_cast<long>(100 + 10 * i)};
      const auto config = measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, evidence);
      measuredConfigs.push_back(config);
      simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection);
    }
    return measuredConfigs;
  };

  auto firstRun = runTuningPhaseWithSeed(_seed);
  EXPECT_EQ(firstRun.size(), maxEvidence);
  EXPECT_EQ(firstRun, runTuningPhaseWithSeed(_seed));
}

/**
 * @brief Evidence from measurement of a configuration that isn't the current proposal should be ignored. Unrelated
 * evidence should not trigger a comparison or temperature change. That a configuration that wasn't proposed by
 * SimulatedAnnealing is tested could happen if a tuning strategy reorders the configuration queue after
 * SimulatedAnnealing.
 */
TEST_F(SimulatedAnnealingTest, annealingIgnoresUnrelatedEvidence) {
  autopas::SimulatedAnnealing simulatedAnnealing(10, _seed, 0.2, 0.01, _factorNoExclusion,
                                                 _exclusionLookbackWindowSize);
  autopas::EvidenceCollection evidenceCollection;
  auto configQueue = smallQueue();

  EXPECT_FALSE(simulatedAnnealing.reset(0, 0, configQueue, evidenceCollection));

  const autopas::Evidence evidence = {0, 0, 100};
  const auto firstConfig = measureQueueBackStep(simulatedAnnealing, evidenceCollection, configQueue, evidence);

  EXPECT_FALSE(simulatedAnnealing.optimizeSuggestions(configQueue, evidenceCollection));
  const auto proposal = configQueue.back();
  const auto unrelatedConfig = configQueue.front();
  ASSERT_NE(unrelatedConfig, proposal);
  const double temperatureBefore = simulatedAnnealing.getCurrentTemperature();
  evidenceCollection.addEvidence(unrelatedConfig, {1, 0, 10});
  simulatedAnnealing.addEvidence(unrelatedConfig, {1, 0, 10});

  EXPECT_EQ(simulatedAnnealing.getCurrentConfiguration(), firstConfig);
  EXPECT_EQ(simulatedAnnealing.getCurrentTemperature(), temperatureBefore);
}