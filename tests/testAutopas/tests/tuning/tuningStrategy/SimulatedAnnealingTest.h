/**
 * @file SimulatedAnnealingTest.h
 * @author Niklas Ladurner
 * @date 27.11.2026
 */

#pragma once

#include <gmock/gmock-matchers.h>
#include <gtest/gtest.h>

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

#include "AutoPasTestBase.h"
#include "autopas/tuning/Configuration.h"
#include "autopas/tuning/searchSpace/Evidence.h"
#include "autopas/tuning/tuningStrategy/SimulatedAnnealing.h"
#include "testingHelpers/ArbitraryConfigurations.h"

class SimulatedAnnealingTest : public AutoPasTestBase {
 protected:
  static constexpr unsigned long _seed = 1234;
  static constexpr size_t _exclusionLookbackWindowSize = 2;
  static constexpr double _factorNoExclusion = std::numeric_limits<double>::infinity();

  /**
   * @brief Performs one AutoTuner step by adding evidence for the last configuration in the queue, then pops it from
   * the queue.
   * @param simulatedAnnealing TuningStrategy object to use.
   * @param evidenceCollection Evidence collection to use.
   * @param configQueue Queue of configurations to use.
   * @param evidence Evidence to use.
   * @return The measured configuration.
   */
  static autopas::Configuration measureQueueBackStep(autopas::SimulatedAnnealing &simulatedAnnealing,
                                                     autopas::EvidenceCollection &evidenceCollection,
                                                     std::vector<autopas::Configuration> &configQueue,
                                                     const autopas::Evidence &evidence) {
    const auto backConfig = configQueue.back();
    evidenceCollection.addEvidence(backConfig, evidence);
    simulatedAnnealing.addEvidence(backConfig, evidence);
    configQueue.pop_back();
    return backConfig;
  }

  /**
   * @brief Small queue of three distinct configurations for testing.
   * @return The configuration queue.
   */
  static std::vector<autopas::Configuration> smallQueue() {
    using namespace arbitraryConfigurations;
    return {_arbitrary_config_2B_0, _arbitrary_config_2B_1, _arbitrary_config_2B_2};
  }

  /**
   * @brief Medium sized queue of seven distinct configurations for testing.
   * @return The configuration queue.
   */
  static std::vector<autopas::Configuration> mediumQueue() {
    using namespace arbitraryConfigurations;
    return {_arbitrary_config_2B_0, _arbitrary_config_2B_1, _arbitrary_config_2B_2, _arbitrary_config_2B_3,
            _arbitrary_config_2B_4, _arbitrary_config_2B_5, _arbitrary_config_2B_6};
  }
};

/**
 * @brief Struct representing arguments for parametrized constructor tests.
 */
struct SAConstructorParams {
  // Name of the testcase
  std::string testName;
  // Maximum Number of Evidence to collect
  size_t maxEvidence;
  // Initial Temperature
  double initialTemperature;
  // End Temperature
  double endTemperature;
  // Exclusion Factor
  double exclusionFactor;
  // Exclusion Lookback Window Size
  size_t exclusionLookbackWindowSize;
};

class SimulatedAnnealingConstructorTest : public SimulatedAnnealingTest,
                                          public ::testing::WithParamInterface<SAConstructorParams> {};

/**
 * @brief Struct representing arguments for parametrized exclusionFactor tests.
 */
struct SAExclusionParams {
  // Name of the testcase
  std::string testName;
  // Exclusion Factor
  double exclusionFactor;
  /**
   * Whether queue wipe is expected
   */
  bool expectWipe;
};

class SimulatedAnnealingExclusionTest : public SimulatedAnnealingTest,
                                        public ::testing::WithParamInterface<SAExclusionParams> {};
