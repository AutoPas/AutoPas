/**
 * @file TuningPhaseGateTest.cpp
 * @author Hannes Neubauer
 * @date 26.12.2026
 */

#include "TuningPhaseGateTest.h"

#include <memory>
#include <optional>
#include <vector>

#include "autopas/LogicHandler.h"
#include "autopas/tuning/AutoTuner.h"
#include "autopas/tuning/TuningManager.h"
#include "autopas/tuning/TuningPhaseGateInterface.h"
#include "autopas/tuning/utils/AutoTunerInfo.h"
#include "testingHelpers/ArbitraryConfigurations.h"
#include "testingHelpers/commonTypedefs.h"

namespace {
/**
 * Fake gate without Python: returns the given answers one after another and records in which iterations it was asked.
 */
class FakeTuningPhaseGate : public autopas::TuningPhaseGateInterface {
 public:
  /**
   * Constructor.
   * @param answers Answers of shouldTune(), in this order.
   * @param askedAt Iterations in which the gate was asked. Owned by the test, because the TuningManager owns the gate.
   */
  FakeTuningPhaseGate(std::vector<bool> answers, std::vector<size_t> &askedAt)
      : _answers(std::move(answers)), _askedAt(askedAt) {}

  bool shouldTune(size_t iteration, const autopas::LiveInfo &liveInfo, bool forced) override {
    EXPECT_FALSE(liveInfo.getDensityGrid().empty()) << "No density grid in iteration " << iteration;
    // The tuning interval is 50, so in all other iterations the gate is only asked because of a forced retune.
    EXPECT_EQ(forced, iteration % 50 != 0) << "Wrong value of forced in iteration " << iteration;
    _askedAt.push_back(iteration);
    return _answers.at(_askedAt.size() - 1);
  }

 private:
  std::vector<bool> _answers;
  std::vector<size_t> &_askedAt;
};

/**
 * Runs 200 iterations with tuning interval 50 and returns the first iteration of every tuning phase.
 * @param gate The gate, or nullptr for none.
 * @param forceRetuneAt If given, forceRetune() is called before this iteration.
 * @return First iteration of every tuning phase.
 */
std::vector<size_t> getTuningPhaseStarts(std::unique_ptr<autopas::TuningPhaseGateInterface> gate,
                                         std::optional<size_t> forceRetuneAt = std::nullopt) {
  constexpr unsigned int verletRebuildFrequency = 20;
  constexpr size_t numIterations = 200;
  constexpr autopas::AutoTunerInfo autoTunerInfo{
      .tuningInterval = 50,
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
  };

  const auto tuningManager = std::make_shared<autopas::TuningManager>(autoTunerInfo);
  tuningManager->setTuningPhaseGate(std::move(gate));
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

  std::vector<size_t> starts{};
  bool lastWasTuningIteration = false;
  for (size_t iteration = 0; iteration < numIterations; ++iteration) {
    if (iteration == forceRetuneAt) {
      tuningManager->forceRetune();
    }
    [[maybe_unused]] auto emigrants = logicHandler.updateContainer();
    const bool stillTuning =
        logicHandler.computeInteractionsPipeline(&functor, autopas::InteractionTypeOption::pairwise);
    if (stillTuning and not lastWasTuningIteration) {
      starts.push_back(iteration);
    }
    lastWasTuningIteration = stillTuning;
  }
  return starts;
}
}  // namespace

/**
 * Without a gate, a tuning phase starts at every multiple of the tuning interval.
 */
TEST_F(TuningPhaseGateTest, testNoGate) {
  EXPECT_EQ(getTuningPhaseStarts(nullptr), (std::vector<size_t>{0, 50, 100, 150}));
}

/**
 * With a gate, a scheduled tuning phase only starts if the gate says so. The gate is asked exactly once per scheduled
 * tuning phase and gets the density grid.
 */
TEST_F(TuningPhaseGateTest, testGateDecides) {
  std::vector<size_t> askedAt{};
  auto gate = std::make_unique<FakeTuningPhaseGate>(std::vector<bool>{true, false, true, false}, askedAt);
  EXPECT_EQ(getTuningPhaseStarts(std::move(gate)), (std::vector<size_t>{0, 100}));
  EXPECT_EQ(askedAt, (std::vector<size_t>{0, 50, 100, 150}));
}

/**
 * A forced retune starts a tuning phase even if the gate says no. The gate is still asked, so that it sees the state.
 */
TEST_F(TuningPhaseGateTest, testForcedRetune) {
  std::vector<size_t> askedAt{};
  auto gate = std::make_unique<FakeTuningPhaseGate>(std::vector<bool>{true, false, false, false, false}, askedAt);
  EXPECT_EQ(getTuningPhaseStarts(std::move(gate), 70), (std::vector<size_t>{0, 70}));
  EXPECT_EQ(askedAt, (std::vector<size_t>{0, 50, 70, 100, 150}));
}
