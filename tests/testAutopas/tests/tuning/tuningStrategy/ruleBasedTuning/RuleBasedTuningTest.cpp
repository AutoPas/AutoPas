/**
 * @file RuleBasedTuningTest.cpp
 * @author humig
 * @date 30.06.2021
 */

#include "RuleBasedTuningTest.h"

#include <filesystem>
#include <fstream>
#include <sstream>
#include <vector>

#include "autopas/tuning/searchSpace/EvidenceCollection.h"
#include "autopas/tuning/tuningStrategy/LiveInfo.h"
#include "testingHelpers/GenerateValidConfigurations.h"

namespace {

#ifdef AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING
std::string writeTempRuleFile(const std::string &fileName, const std::string &content) {
  const std::string path = (std::filesystem::temp_directory_path() / fileName).string();
  std::ofstream file(path);
  file << content;
  file.close();
  return path;
}

autopas::LiveInfo makeLiveInfo(size_t numOwnedParticles) {
  return autopas::LiveInfo(numOwnedParticles, 0, 1.0, 0.2, 10.0, 10.0, 10.0, 64, 1, 10, 100, 10, 1, 5, 2, 1, 3, 2.0,
                           1.0, 0.5, 100, 1.0, 0.1, 10, 1, 5, 2, 8, 5.0, 1.0, 0.2);
}
#endif
}  // namespace

/**
 * Tests that the compiled program based on parsed rules and live info signature can apply rules to the search space
 * while preserving the order of remaining configs when reset() is called. When reset() is called again, configQueue is
 * restored and rules are applied again based on current live info. It also checks that optimizeSuggestions() call does
 * nothing.
 */
TEST_F(RuleBasedTuningTest, testResetFiltersOnceAndPreservesOrderAcrossPhases) {
#ifdef AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING
  const std::string ruleFile = writeTempRuleFile("autopas_rbt_test_filter.rule", R"(
if numOwnedParticles > 100:
  [container="LinkedCells"] >= [container="DirectSum"];
endif
if numOwnedParticles < 50:
  [container="DirectSum"] >= [container="LinkedCells"];
endif
)");

  const autopas::Configuration lcConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::linkedCells)
          .value();
  const autopas::Configuration dsConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::directSum).value();
  const autopas::Configuration vlConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::verletLists)
          .value();

  const std::set<autopas::Configuration> searchSpace{lcConfig, dsConfig, vlConfig};
  autopas::RuleBasedTuning strategy{searchSpace, /*verifyModeEnabled=*/false, ruleFile};
  const autopas::EvidenceCollection evidenceCollection{};

  // Phase 0: numOwnedParticles = 200 -> DirectSum removed; custom order of remaining configs preserved.
  strategy.receiveLiveInfo(makeLiveInfo(200));
  std::vector<autopas::Configuration> queuePhase0{vlConfig, dsConfig, lcConfig};
  EXPECT_FALSE(strategy.reset(0, 0, queuePhase0, evidenceCollection));
  const std::vector<autopas::Configuration> expectedPhase0{vlConfig, lcConfig};
  EXPECT_EQ(queuePhase0, expectedPhase0);

  // optimizeSuggestions() must be a no-op and must not overwrite or alter queuePhase0.
  EXPECT_FALSE(strategy.optimizeSuggestions(queuePhase0, evidenceCollection));
  EXPECT_EQ(queuePhase0, expectedPhase0);

  // Phase 1: Same LiveInfo signature, new value (numOwnedParticles = 10) -> LinkedCells removed using cached program.
  strategy.receiveLiveInfo(makeLiveInfo(10));
  std::vector<autopas::Configuration> queuePhase1{vlConfig, dsConfig, lcConfig};
  EXPECT_FALSE(strategy.reset(100, 1, queuePhase1, evidenceCollection));
  const std::vector<autopas::Configuration> expectedPhase1{vlConfig, dsConfig};
  EXPECT_EQ(queuePhase1, expectedPhase1);
  EXPECT_FALSE(strategy.optimizeSuggestions(queuePhase1, evidenceCollection));
  EXPECT_EQ(queuePhase1, expectedPhase1);

  std::filesystem::remove(ruleFile);
#else
  GTEST_SKIP_("AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING is set to OFF.");
#endif
}

/**
 * Checks that if the rules are too harsh and can remove all the configurations from the queue, no rules are applied and
 * the queue is left untouched.
 */
TEST_F(RuleBasedTuningTest, testHarshRulesLeaveQueueUntouched) {
#ifdef AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING
  const std::string ruleFile = writeTempRuleFile("autopas_rbt_test_harsh.rule", R"(
[container="LinkedCells"] >= [container="DirectSum"];
[container="DirectSum"] >= [container="LinkedCells"];
)");

  const autopas::Configuration lcConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::linkedCells)
          .value();
  const autopas::Configuration dsConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::directSum).value();

  const std::set<autopas::Configuration> searchSpace{lcConfig, dsConfig};
  autopas::RuleBasedTuning strategy{searchSpace, /*verifyModeEnabled=*/false, ruleFile};
  const autopas::EvidenceCollection evidenceCollection{};

  strategy.receiveLiveInfo(makeLiveInfo(200));
  std::vector<autopas::Configuration> queue{lcConfig, dsConfig};
  const auto originalQueue = queue;
  EXPECT_FALSE(strategy.reset(0, 0, queue, evidenceCollection));
  EXPECT_EQ(queue, originalQueue);

  std::filesystem::remove(ruleFile);
#else
  GTEST_SKIP_("AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING is set to OFF.");
#endif
}

/**
 * Tests that verify mode enabled checks all the config in the queue and logs error when rules are violated.
 * Additionally, it keeps track of total tuning time and tuning time that would have been skipped if not in verify mode.
 */
TEST_F(RuleBasedTuningTest, testVerifyModeDetectsViolationAcrossPhase) {
#ifdef AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING
  const std::string ruleFile = writeTempRuleFile("autopas_rbt_test_verify.rule", R"(
if numOwnedParticles > 100:
  [container="LinkedCells"] >= [container="DirectSum"];
endif
)");

  const autopas::Configuration lcConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::linkedCells)
          .value();
  const autopas::Configuration dsConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::directSum).value();

  size_t errorCount = 0;
  autopas::RuleBasedTuning::PrintTuningErrorFunType errorPrinter =
      [&](const autopas::RuleSyntax::ConfigurationOrder &, const autopas::Configuration &actualBetterConfig,
          unsigned long betterRuntime, const autopas::Configuration &shouldBeBetterConfig,
          unsigned long shouldBeBetterRuntime, const autopas::LiveInfo &) {
        ++errorCount;
        EXPECT_EQ(actualBetterConfig, dsConfig);
        EXPECT_EQ(betterRuntime, 50);
        EXPECT_EQ(shouldBeBetterConfig, lcConfig);
        EXPECT_EQ(shouldBeBetterRuntime, 200);
      };

  const std::set<autopas::Configuration> searchSpace{lcConfig, dsConfig};
  autopas::RuleBasedTuning strategy{searchSpace, /*verifyModeEnabled=*/true, ruleFile, errorPrinter};
  const autopas::EvidenceCollection evidenceCollection{};

  strategy.receiveLiveInfo(makeLiveInfo(200));
  std::vector<autopas::Configuration> queue{lcConfig, dsConfig};
  EXPECT_FALSE(strategy.reset(0, 0, queue, evidenceCollection));
  // Verify mode keeps all configurations in the queue.
  EXPECT_EQ(queue.size(), 2);

  strategy.addEvidence(lcConfig, autopas::Evidence{0, 0, 200});
  strategy.addEvidence(dsConfig, autopas::Evidence{1, 0, 50});

  EXPECT_EQ(errorCount, 1);
  EXPECT_EQ(strategy.getLifetimeTuningTime(), 250);
  EXPECT_EQ(strategy.getLifetimeWouldHaveSkippedTuningTime(), 50);

  std::filesystem::remove(ruleFile);
#else
  GTEST_SKIP_("AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING is set to OFF.");
#endif
}

TEST_F(RuleBasedTuningTest, testRecompilesWhenLiveInfoSignatureChanges) {
#ifdef AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING
  const std::string ruleFile = writeTempRuleFile("autopas_rbt_test_sig_change.rule", R"(
if numOwnedParticles > 100:
  [container="LinkedCells"] >= [container="DirectSum"];
endif
)");

  const autopas::Configuration lcConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::linkedCells)
          .value();
  const autopas::Configuration dsConfig =
      getArbitraryConfiguration(autopas::InteractionTypeOption::pairwise, autopas::ContainerOption::directSum).value();

  const std::set<autopas::Configuration> searchSpace{lcConfig, dsConfig};
  autopas::RuleBasedTuning strategy{searchSpace, /*verifyModeEnabled=*/false, ruleFile};
  const autopas::EvidenceCollection evidenceCollection{};

  // First compile with a minimal LiveInfo containing only numOwnedParticles.
  autopas::LiveInfo minimalInfo{};
  std::istringstream iss("1 numOwnedParticles 2 50 ");
  iss >> minimalInfo;
  strategy.receiveLiveInfo(minimalInfo);
  std::vector<autopas::Configuration> queue0{lcConfig, dsConfig};
  strategy.reset(0, 0, queue0, evidenceCollection);
  EXPECT_EQ(queue0.size(), 2);

  // Now switch to full LiveInfo (different signature) with numOwnedParticles = 200.
  strategy.receiveLiveInfo(makeLiveInfo(200));
  std::vector<autopas::Configuration> queue1{lcConfig, dsConfig};
  strategy.reset(100, 1, queue1, evidenceCollection);
  EXPECT_EQ(queue1, std::vector<autopas::Configuration>{lcConfig});

  std::filesystem::remove(ruleFile);
#else
  GTEST_SKIP_("AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING is set to OFF.");
#endif
}
