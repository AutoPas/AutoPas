/**
 * @file TuningManagerAlignmentTest.cpp
 * @author S. Newcome
 * @date 07.12.2026
 */

#include "TuningManagerAlignmentTest.h"

#include <set>
#include <utility>
#include <vector>

#include "autopas/AutoPas.h"
#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/tuning/AutoTuner.h"
#include "autopas/tuning/TuningManager.h"
#include "autopas/tuning/utils/AutoTunerInfo.h"
#include "autopas/utils/WrapMPI.h"
#include "testingHelpers/ArbitraryConfigurations.h"
#include "testingHelpers/EmptyPairwiseFunctor.h"

namespace {

constexpr unsigned int tuningInterval = 20;
constexpr size_t numTuningPhases = 3;
constexpr auto pairwise = autopas::InteractionTypeOption::pairwise;

/**
 * Whether tuning was going on in each iteration of runTuningManager().
 */
struct TuningHistory {
  /**
   * Return value of TuningManager::tune(), which computeInteractions() passes on: true while the tuning phase runs.
   */
  std::vector<bool> stillTuning;
  /**
   * True while the AutoTuner of this rank is tuning. With aligned tuning phases, this can end before stillTuning does,
   * because other ranks may still be tuning.
   */
  std::vector<bool> localTunerTuning;
};

/**
 * @return All arbitrary pairwise configurations, in the order in which the AutoTuner tests them.
 */
std::vector<autopas::Configuration> allConfigurationsInTestOrder() {
  // The AutoTuner tests the search space in ascending order.
  const std::set<autopas::Configuration> configurations{
      arbitraryConfigurations::_arbitrary_config_2B_0, arbitraryConfigurations::_arbitrary_config_2B_1,
      arbitraryConfigurations::_arbitrary_config_2B_2, arbitraryConfigurations::_arbitrary_config_2B_3,
      arbitraryConfigurations::_arbitrary_config_2B_4, arbitraryConfigurations::_arbitrary_config_2B_5,
      arbitraryConfigurations::_arbitrary_config_2B_6,
  };
  return {configurations.begin(), configurations.end()};
}

/**
 * Drives a TuningManager with one pairwise AutoTuner for numTuningPhases tuning intervals, like the LogicHandler does
 * in every iteration: tune(), log the tuning result, then add a measurement.
 * @param searchSpace
 * @param alignTuningPhases
 * @param tuningIntervalFromPhaseEnd
 * @return Whether tuning was going on, per iteration.
 */
TuningHistory runTuningManager(const std::set<autopas::Configuration> &searchSpace, bool alignTuningPhases,
                               bool tuningIntervalFromPhaseEnd = false) {
  const autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = tuningInterval,
      .tuningIntervalFromPhaseEnd = tuningIntervalFromPhaseEnd,
      .maxSamples = 2,
      .mpiAlignTuningPhases = alignTuningPhases,
  };
  autopas::TuningManager tuningManager{autoTunerInfo, AUTOPAS_MPI_COMM_WORLD};
  autopas::AutoTuner::TuningStrategiesListType tuningStrategies{};
  tuningManager.addAutoTuner(
      std::make_unique<autopas::AutoTuner>(tuningStrategies, searchSpace, autoTunerInfo, /*rebuildFrequency*/ 10, ""),
      pairwise);
  const auto &autoTuner = *tuningManager.getAutoTuners().at(pairwise);

  const autopas::LiveInfo info{};
  TuningHistory history;
  for (size_t iteration = 0; iteration < numTuningPhases * tuningInterval; ++iteration) {
    history.stillTuning.push_back(tuningManager.tune(iteration, info));
    tuningManager.logTuningResult(/*tuningTime*/ 0, iteration, pairwise);
    tuningManager.addMeasurement(100, 10, /*neighborListRebuilt*/ true, iteration, pairwise);
    history.localTunerTuning.push_back(autoTuner.inTuningPhase());
  }
  return history;
}

/**
 * Find the number of iterations spent tuning in which each tuning phase.
 * @param tuning Per iteration, whether tuning was going on.
 * @return The number of iterations in which tuning switched from true to false.
 */
std::vector<unsigned long> tuningPhaseEnds(const std::vector<bool> &tuning) {
  std::vector<unsigned long> numIterationsTuning;
  for (size_t iteration = 1; iteration < tuning.size(); ++iteration) {
    if (tuning[iteration - 1] and not tuning[iteration]) {
      numIterationsTuning.push_back(iteration);
    }
  }
  EXPECT_EQ(numIterationsTuning.size(), numTuningPhases);
  numIterationsTuning.resize(numTuningPhases);
  return numIterationsTuning;
}

/**
 * Check whether all ranks report tuning in exactly the same iterations.
 *
 * Every rank turns its stillTuning values into zeros and ones. The element-wise minimum and maximum over all ranks are
 * equal exactly iff all ranks have the same value in every iteration.
 * @param stillTuning Per iteration, whether this rank reported tuning.
 * @return True, if all ranks reported tuning in the same iterations.
 */
bool stillTuningIdenticalOnAllRanks(const std::vector<bool> &stillTuning) {
  const std::vector<unsigned long> local(stillTuning.begin(), stillTuning.end());
  std::vector<unsigned long> minOverRanks(local.size());
  std::vector<unsigned long> maxOverRanks(local.size());
  autopas::AutoPas_MPI_Allreduce(local.data(), minOverRanks.data(), static_cast<int>(local.size()),
                                 AUTOPAS_MPI_UNSIGNED_LONG, AUTOPAS_MPI_MIN, AUTOPAS_MPI_COMM_WORLD);
  autopas::AutoPas_MPI_Allreduce(local.data(), maxOverRanks.data(), static_cast<int>(local.size()),
                                 AUTOPAS_MPI_UNSIGNED_LONG, AUTOPAS_MPI_MAX, AUTOPAS_MPI_COMM_WORLD);
  return minOverRanks == maxOverRanks;
}

}  // namespace

/**
 * Tests tuning phase alignment works with ranks that trial different numbers of configurations.
 *
 * Ranks tune search spaces of different sizes. With aligned tuning phases, all ranks report tuning in exactly the same
 * iterations, and each phase ends as soon as the AutoTuner of the last rank finished. Without, the phases differ.
 */
TEST_F(TuningManagerAlignmentTest, testTuningPhasesEndTogether) {
  int rank{};
  int numRanks{};
  autopas::AutoPas_MPI_Comm_rank(AUTOPAS_MPI_COMM_WORLD, &rank);
  autopas::AutoPas_MPI_Comm_size(AUTOPAS_MPI_COMM_WORLD, &numRanks);
  if (numRanks < 2) {
    GTEST_SKIP() << "Aligning tuning phases needs at least two MPI ranks.";
  }

  // Two, three or four configurations per rank.
  const auto configurations = allConfigurationsInTestOrder();
  const std::set<autopas::Configuration> searchSpace(configurations.begin(), configurations.begin() + 2 + rank % 3);

  const auto unaligned = runTuningManager(searchSpace, false);
  EXPECT_FALSE(stillTuningIdenticalOnAllRanks(unaligned.stillTuning));

  const auto aligned = runTuningManager(searchSpace, true);
  EXPECT_TRUE(stillTuningIdenticalOnAllRanks(aligned.stillTuning));

  // Each tuning phase ends exactly when the AutoTuner of the last rank finished it.
  const auto localEnds = tuningPhaseEnds(aligned.localTunerTuning);
  std::vector<unsigned long> lastLocalEnds(localEnds.size());
  autopas::AutoPas_MPI_Allreduce(localEnds.data(), lastLocalEnds.data(), static_cast<int>(localEnds.size()),
                                 AUTOPAS_MPI_UNSIGNED_LONG, AUTOPAS_MPI_MAX, AUTOPAS_MPI_COMM_WORLD);
  EXPECT_EQ(tuningPhaseEnds(aligned.stillTuning), lastLocalEnds);

  // When the tuning interval is counted from the end of the previous tuning phase, each rank counts from its own end,
  // unless the ends are aligned.
  EXPECT_FALSE(stillTuningIdenticalOnAllRanks(runTuningManager(searchSpace, false, true).stillTuning));
  EXPECT_TRUE(stillTuningIdenticalOnAllRanks(runTuningManager(searchSpace, true, true).stillTuning));
}

/**
 * Regression test: With aligned tuning phases, a rank with a single configuration has nothing to tune, but still has to
 * take part in every tuning phase of the other ranks, without tuning evidence of its own.
 */
TEST_F(TuningManagerAlignmentTest, testRankWithTrivialSearchSpace) {
  int rank{};
  int numRanks{};
  autopas::AutoPas_MPI_Comm_rank(AUTOPAS_MPI_COMM_WORLD, &rank);
  autopas::AutoPas_MPI_Comm_size(AUTOPAS_MPI_COMM_WORLD, &numRanks);
  if (numRanks < 2) {
    GTEST_SKIP() << "Aligning tuning phases needs at least two MPI ranks.";
  }

  // One configuration on rank 0, two on the others.
  const auto configurations = allConfigurationsInTestOrder();
  const std::set<autopas::Configuration> searchSpace(configurations.begin(),
                                                     configurations.begin() + (rank == 0 ? 1 : 2));

  EXPECT_TRUE(stillTuningIdenticalOnAllRanks(runTuningManager(searchSpace, true).stillTuning));
  // Rank 0 also has to count the tuning interval from the end of the tuning phases it did not tune in.
  EXPECT_TRUE(stillTuningIdenticalOnAllRanks(runTuningManager(searchSpace, true, true).stillTuning));
}

/**
 * Regression test: After a move assignment, finalize() on the moved-from AutoPas object must not free the communicator
 * that the moved tuning manager uses to align tuning phases.
 */
TEST_F(TuningManagerAlignmentTest, testMoveAssignmentKeepsCommunicator) {
  int numRanks{};
  autopas::AutoPas_MPI_Comm_size(AUTOPAS_MPI_COMM_WORLD, &numRanks);
  if (numRanks < 2) {
    GTEST_SKIP() << "Aligning tuning phases needs at least two MPI ranks.";
  }

  autopas::AutoPas<autopas::ParticleBaseFP64> destination;
  {
    autopas::AutoPas<autopas::ParticleBaseFP64> source;
    source.setBoxMax({10., 10., 10.});
    source.setAllowedContainers({autopas::ContainerOption::linkedCells});
    source.setAllowedTraversals({autopas::TraversalOption::lc_c08});
    source.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
    source.setMPIAlignTuningPhases(true);
    source.init();
    const auto sourceCommunicator = source.getMPICommunicator();

    destination = std::move(source);
    EXPECT_EQ(destination.getMPICommunicator(), sourceCommunicator);
    source.finalize();
  }

  // Every iteration of the tuning phase reduces over the communicator of the tuning manager.
  EmptyPairwiseFunctor<autopas::ParticleBaseFP64> functor;
  for (int iteration = 0; iteration < 10; ++iteration) {
    EXPECT_TRUE(destination.updateContainer().empty());
    destination.computeInteractions(&functor);
  }
  destination.finalize();
}
