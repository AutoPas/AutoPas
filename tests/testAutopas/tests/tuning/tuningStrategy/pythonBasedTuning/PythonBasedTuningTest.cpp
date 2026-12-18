/**
 * @file PythonBasedTuningTest.cpp
 * @author
 * Abdulkadir Pazar
 * @date 20.09.2024
 */

#include "PythonBasedTuningTest.h"

#include <gtest/gtest.h>
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
#include <pybind11/embed.h>
#include <pybind11/stl.h>
#endif

#include <algorithm>
#include <filesystem>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

#include "autopas/options/InteractionTypeOption.h"
#include "autopas/tuning/Configuration.h"
#include "autopas/tuning/tuningStrategy/pythonBasedTuning/PythonBasedTuning.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/StringUtils.h"
#include "testingHelpers/ArbitraryConfigurations.h"
#include "testingHelpers/GenerateValidConfigurations.h"

namespace autopas {

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
namespace py = pybind11;

/**
 * Imports generate_test_models.py, which writes the dummy models for these tests. Needs a running Python interpreter.
 * @return The imported module.
 */
py::module importTestModelGenerator() {
  py::module::import("sys").attr("path").attr("append")(
      std::string(AUTOPAS_SOURCE_DIR) + "/tests/testAutopas/tests/tuning/tuningStrategy/pythonBasedTuning");
  return py::module::import("generate_test_models");
}

/**
 * Get NUM_PREDICTIONS from predict.py, the maximum number of configurations that the model predicts. Needs a running
 * Python interpreter.
 * @return The maximum number of predicted configurations.
 */
size_t getNumPredictions() {
  py::module::import("sys").attr("path").attr("append")(
      std::string(AUTOPAS_SOURCE_DIR) + "/src/autopas/tuning/tuningStrategy/pythonBasedTuning/randomForest");
  return py::module::import("predict").attr("NUM_PREDICTIONS").cast<size_t>();
}

/**
 * Get the directory for the dummy models of the current test, and create it if needed. Each test gets its own, so that
 * tests running in parallel do not overwrite each other's models.
 * @return Path of the directory.
 */
std::string getTestModelDir() {
  const auto dir =
      std::filesystem::temp_directory_path() /
      (std::string("AutoPasPythonBasedTuningTest_") + ::testing::UnitTest::GetInstance()->current_test_info()->name());
  std::filesystem::create_directories(dir);
  return dir.string();
}
#endif

/**
 * @test TestScriptLoading
 *
 * Ensures that when a non-existent Python model file is provided, a runtime error is thrown.
 */
TEST(PythonBasedTuningTest, TestNonExistantModelLoading) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  EXPECT_THROW(
      {
        autopas::PythonBasedTuning tuningStrategy("/nonexistant_model.pkl", InteractionTypeOption::pairwise);
        std::vector<autopas::Configuration> configQueue;
        autopas::EvidenceCollection evidenceCollection;
        tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
      },
      utils::ExceptionHandler::AutoPasException);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestValidPythonResponse
 *
 * Tests that a valid Python model response updates the configuration queue correctly.
 */
TEST(PythonBasedTuningTest, TestValidPythonResponse) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  const auto predictedConfig = arbitraryConfigurations::_arbitrary_config_2B_2;
  importTestModelGenerator().attr("create_valid_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","),
      utils::StringUtils::tokenize(predictedConfig.getCSVLine(), ","));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model.pkl", InteractionTypeOption::pairwise);
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);
  std::vector<autopas::Configuration> configQueue{arbitraryConfigurations::_arbitrary_config_2B_0, predictedConfig};

  autopas::EvidenceCollection evidenceCollection;

  tuningStrategy.reset(0, 0, configQueue, evidenceCollection);

  ASSERT_EQ(configQueue.size(), 1);
  EXPECT_EQ(configQueue.front(), predictedConfig);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestTopPredictionsInOrder
 *
 * Tests that the configuration queue holds the NUM_PREDICTIONS most probable configurations, with the most probable one
 * at the back so that it is tested first, and none with probability zero.
 */
TEST(PythonBasedTuningTest, TestTopPredictionsInOrder) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  const auto numPredictions = getNumPredictions();

  // More configurations than are predicted, from most to least probable.
  std::vector<Configuration> rankedConfigs;
  for (size_t i = 0; i < numPredictions + 2; ++i) {
    auto config = arbitraryConfigurations::_arbitrary_config_2B_0;
    config.cellSizeFactor = 1. + 0.5 * static_cast<double>(numPredictions + 1 - i);
    rankedConfigs.push_back(config);
  }
  const auto zeroProbabilityConfig = arbitraryConfigurations::_arbitrary_config_2B_1;

  const auto toValues = [](const Configuration &config) {
    return utils::StringUtils::tokenize(config.getCSVLine(), ",");
  };
  std::vector<std::vector<std::string>> rankedConfigValues;
  std::ranges::transform(rankedConfigs, std::back_inserter(rankedConfigValues), toValues);
  importTestModelGenerator().attr("create_ranked_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","), rankedConfigValues,
      toValues(zeroProbabilityConfig));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model_ranked.pkl", InteractionTypeOption::pairwise);
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);
  // All configurations the model knows are in the search space.
  std::vector<autopas::Configuration> configQueue = rankedConfigs;
  configQueue.push_back(zeroProbabilityConfig);

  autopas::EvidenceCollection evidenceCollection;

  tuningStrategy.reset(0, 0, configQueue, evidenceCollection);

  // The queue is tested from the back, so it holds the most probable configurations in reverse order.
  std::vector<Configuration> expectedQueue(rankedConfigs.begin(), rankedConfigs.begin() + numPredictions);
  std::ranges::reverse(expectedQueue);
  EXPECT_EQ(configQueue, expectedQueue);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestPredictionsOutsideQueueAreDropped
 *
 * Tests that predicted configurations that are not in the configuration queue, e.g. because they are not in the search
 * space, are not tested, and that the queue is left unchanged if none of the predicted configurations are in it.
 */
TEST(PythonBasedTuningTest, TestPredictionsOutsideQueueAreDropped) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();

  // Three configurations, from most to least probable.
  std::vector<Configuration> rankedConfigs;
  for (const auto traversal : {TraversalOption::lc_c01, TraversalOption::lc_c04, TraversalOption::lc_c08}) {
    rankedConfigs.push_back(
        getArbitraryConfiguration(InteractionTypeOption::pairwise, std::nullopt, traversal).value());
  }
  const auto zeroProbabilityConfig =
      getArbitraryConfiguration(InteractionTypeOption::pairwise, std::nullopt, TraversalOption::lc_c18).value();
  const auto unpredictedConfig =
      getArbitraryConfiguration(InteractionTypeOption::pairwise, std::nullopt, TraversalOption::lc_sliced).value();
  const auto toValues = [](const Configuration &config) {
    return utils::StringUtils::tokenize(config.getCSVLine(), ",");
  };
  std::vector<std::vector<std::string>> rankedConfigValues;
  std::ranges::transform(rankedConfigs, std::back_inserter(rankedConfigValues), toValues);
  importTestModelGenerator().attr("create_ranked_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","), rankedConfigValues,
      toValues(zeroProbabilityConfig));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model_ranked.pkl", InteractionTypeOption::pairwise);
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);
  autopas::EvidenceCollection evidenceCollection;

  {
    SCOPED_TRACE("Most probable configuration not in the queue");
    std::vector<autopas::Configuration> configQueue{rankedConfigs[1], unpredictedConfig};
    tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
    const std::vector<autopas::Configuration> expectedQueue{rankedConfigs[1]};
    EXPECT_EQ(configQueue, expectedQueue);
  }
  {
    SCOPED_TRACE("No predicted configuration in the queue");
    std::vector<autopas::Configuration> configQueue{unpredictedConfig};
    tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
    const std::vector<autopas::Configuration> expectedQueue{unpredictedConfig};
    EXPECT_EQ(configQueue, expectedQueue);
  }
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestNearestCellSizeFactorIsTested
 *
 * Tests that a predicted configuration whose cell size factor is not in the queue is replaced by the queued
 * configuration that differs only in its cell size factor, with the nearest one on a logarithmic scale.
 */
TEST(PythonBasedTuningTest, TestNearestCellSizeFactorIsTested) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  const auto predictedConfig = getArbitraryConfiguration(InteractionTypeOption::pairwise, std::nullopt, std::nullopt,
                                                         std::nullopt, std::nullopt, Newton3Option::enabled, 1.)
                                   .value();
  importTestModelGenerator().attr("create_valid_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","),
      utils::StringUtils::tokenize(predictedConfig.getCSVLine(), ","));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model.pkl", InteractionTypeOption::pairwise);
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);

  // On a logarithmic scale, 1.5 is nearer to 1 than 0.6 is. On a linear scale, it is the other way round.
  auto smallerCsfConfig = predictedConfig;
  smallerCsfConfig.cellSizeFactor = 0.6;
  auto largerCsfConfig = predictedConfig;
  largerCsfConfig.cellSizeFactor = 1.5;
  // Has the predicted cell size factor but a different Newton 3 option, so it must not replace the predicted
  // configuration.
  const auto otherConfig = getArbitraryConfiguration(InteractionTypeOption::pairwise, std::nullopt, std::nullopt,
                                                     std::nullopt, std::nullopt, Newton3Option::disabled, 1.)
                               .value();
  std::vector<autopas::Configuration> configQueue{smallerCsfConfig, largerCsfConfig, otherConfig};
  autopas::EvidenceCollection evidenceCollection;

  tuningStrategy.reset(0, 0, configQueue, evidenceCollection);

  const std::vector<autopas::Configuration> expectedQueue{largerCsfConfig};
  EXPECT_EQ(configQueue, expectedQueue);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestFallbackIfAllPredictionsAreRejected
 *
 * Tests that the queue falls back to the configurations from before the prediction if all predicted configurations are
 * rejected, e.g. as not applicable, before any was tested, but not if one was tested.
 */
TEST(PythonBasedTuningTest, TestFallbackIfAllPredictionsAreRejected) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  const auto predictedConfig = arbitraryConfigurations::_arbitrary_config_2B_2;
  importTestModelGenerator().attr("create_valid_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","),
      utils::StringUtils::tokenize(predictedConfig.getCSVLine(), ","));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model.pkl", InteractionTypeOption::pairwise);
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);
  const auto unpredictedConfig = arbitraryConfigurations::_arbitrary_config_2B_3;

  {
    SCOPED_TRACE("Predicted configuration rejected before it was tested");
    std::vector<autopas::Configuration> configQueue{unpredictedConfig, predictedConfig};
    autopas::EvidenceCollection evidenceCollection;
    tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
    // Reject the predicted configuration like the AutoTuner does.
    std::erase(configQueue, predictedConfig);
    tuningStrategy.rejectConfiguration(predictedConfig, false);
    tuningStrategy.optimizeSuggestions(configQueue, evidenceCollection);
    const std::vector<autopas::Configuration> expectedQueue{unpredictedConfig};
    EXPECT_EQ(configQueue, expectedQueue);
  }
  {
    SCOPED_TRACE("Predicted configuration tested");
    std::vector<autopas::Configuration> configQueue{unpredictedConfig, predictedConfig};
    autopas::EvidenceCollection evidenceCollection;
    tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
    // Test the predicted configuration like the AutoTuner does.
    evidenceCollection.addEvidence(predictedConfig, {0, 0, 1, 1, 1});
    configQueue.pop_back();
    tuningStrategy.optimizeSuggestions(configQueue, evidenceCollection);
    EXPECT_TRUE(configQueue.empty());
  }
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestUnparsablePredictionsAreDropped
 *
 * Tests that a predicted configuration that cannot be parsed, e.g. because its traversal was renamed since training, is
 * dropped without dropping the other predicted configurations.
 */
TEST(PythonBasedTuningTest, TestUnparsablePredictionsAreDropped) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  const auto configComponents = utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ",");
  const auto toValues = [](const Configuration &config) {
    return utils::StringUtils::tokenize(config.getCSVLine(), ",");
  };

  // The most probable configuration has a traversal that does not exist.
  auto unparsableConfigValues = toValues(arbitraryConfigurations::_arbitrary_config_2B_2);
  const auto traversalComponent = std::ranges::find(configComponents, "Traversal");
  ASSERT_NE(traversalComponent, configComponents.end()) << "The configuration has no component called Traversal.";
  unparsableConfigValues[traversalComponent - configComponents.begin()] = "renamed_traversal";
  const auto parsableConfig = arbitraryConfigurations::_arbitrary_config_2B_3;
  const std::vector<std::vector<std::string>> rankedConfigValues{unparsableConfigValues, toValues(parsableConfig)};
  importTestModelGenerator().attr("create_ranked_model")(modelDir, configComponents, rankedConfigValues,
                                                         toValues(arbitraryConfigurations::_arbitrary_config_2B_1));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model_ranked.pkl", InteractionTypeOption::pairwise);
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);
  std::vector<autopas::Configuration> configQueue{arbitraryConfigurations::_arbitrary_config_2B_2, parsableConfig};
  autopas::EvidenceCollection evidenceCollection;

  tuningStrategy.reset(0, 0, configQueue, evidenceCollection);

  const std::vector<autopas::Configuration> expectedQueue{parsableConfig};
  EXPECT_EQ(configQueue, expectedQueue);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test TestInvalidModel
 *
 * Tests that a malformed model throws an exception during `reset()`.
 */
TEST(PythonBasedTuningTest, TestInvalidModel) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  importTestModelGenerator().attr("create_invalid_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model_invalid.pkl", InteractionTypeOption::pairwise);

  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {
      {"avgParticlesPerCell", 6.82}, {"maxParticlesPerCell", 33.0},    {"homogeneity", 0.42},
      {"maxDensity", 1.17},          {"particlesPerCellStdDev", 0.03}, {"threadCount", 1.0}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);

  EXPECT_THROW(
      {
        std::vector<autopas::Configuration> configQueue{arbitraryConfigurations::_arbitrary_config_2B_0};
        autopas::EvidenceCollection evidenceCollection;
        tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
      },
      utils::ExceptionHandler::AutoPasException);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test ThrowsWithMissingLiveInfoFeature
 *
 * Tests that predicting throws if the live info lacks a feature that the model was trained on.
 * E.g. because the model was trained before that live info feature was removed or renamed.
 */
TEST(PythonBasedTuningTest, ThrowsWithMissingLiveInfoFeature) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  importTestModelGenerator().attr("create_valid_model")(
      modelDir, utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ","),
      utils::StringUtils::tokenize(arbitraryConfigurations::_arbitrary_config_2B_2.getCSVLine(), ","));

  autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model.pkl", InteractionTypeOption::pairwise);

  // The features the model was trained on, except threadCount
  LiveInfo liveInfo;
  std::map<std::string, LiveInfo::InfoType> liveInfoMap = {{"avgParticlesPerCell", 6.82},
                                                           {"maxParticlesPerCell", 33.0},
                                                           {"homogeneity", 0.42},
                                                           {"maxDensity", 1.17},
                                                           {"particlesPerCellStdDev", 0.03}};

  liveInfo.set(liveInfoMap);

  tuningStrategy.receiveLiveInfo(liveInfo);

  EXPECT_THROW(
      {
        std::vector<autopas::Configuration> configQueue{arbitraryConfigurations::_arbitrary_config_2B_0};
        autopas::EvidenceCollection evidenceCollection;
        tuningStrategy.reset(0, 0, configQueue, evidenceCollection);
      },
      utils::ExceptionHandler::AutoPasException);
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

/**
 * @test ThrowsWithIncompleteModel
 *
 * Tests that a model which does not predict exactly the configuration components throws.
 * E.g. because it was trained before a component was added/removed to (or otherwise modified) the Configuration class.
 */
TEST(PythonBasedTuningTest, ThrowsWithIncompleteModel) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  const auto modelDir = getTestModelDir();
  const auto configComponents = utils::StringUtils::tokenize(autopas::Configuration().getCSVHeader(), ",");
  const auto configValues =
      utils::StringUtils::tokenize(arbitraryConfigurations::_arbitrary_config_2B_2.getCSVLine(), ",");

  // Writes a model that predicts the given components and values, and tries to construct a PythonBasedTuning with it,
  // expecting that to throw.
  const auto expectThrowWithModel = [&](const std::vector<std::string> &modelComponents,
                                        const std::vector<std::string> &modelValues) {
    importTestModelGenerator().attr("create_valid_model")(modelDir, modelComponents, modelValues);
    EXPECT_THROW(
        { autopas::PythonBasedTuning tuningStrategy(modelDir + "/test_model.pkl", InteractionTypeOption::pairwise); },
        utils::ExceptionHandler::AutoPasException);
  };

  {
    SCOPED_TRACE("Removed component");
    // Remove a component, e.g. like the model was trained before that component existed
    auto modelComponents = configComponents;
    auto modelValues = configValues;
    modelComponents.pop_back();
    modelValues.pop_back();
    expectThrowWithModel(modelComponents, modelValues);
  }
  {
    SCOPED_TRACE("Added component");
    // Add a fake component, e.g. like the model was trained before a component was removed
    auto modelComponents = configComponents;
    auto modelValues = configValues;
    modelComponents.push_back("FakeComponent");
    modelValues.push_back("FakeValue");
    expectThrowWithModel(modelComponents, modelValues);
  }
  {
    SCOPED_TRACE("Renamed component");
    // Replace a component with a fake one, e.g. like the model was trained before that component was renamed
    auto modelComponents = configComponents;
    modelComponents.back() = "FakeComponent";
    expectThrowWithModel(modelComponents, configValues);
  }
#else
  GTEST_SKIP() << "Skipping test as AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF";
#endif
}

}  // namespace autopas