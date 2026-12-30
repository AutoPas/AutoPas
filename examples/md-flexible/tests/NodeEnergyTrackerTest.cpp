/**
 * @file NodeEnergyTrackerTest.cpp
 * @date 21.12.2026
 * @author Manish Mishra
 */

#include <gtest/gtest.h>

#include <chrono>
#include <memory>
#include <stdexcept>
#include <vector>

#include "autopas/options/EnergySensorOption.h"
#include "src/NodeEnergyTracker.h"

#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
#include "pmt.h"
#endif

namespace {

/**
 * A fake energy sensor that always returns the same energy value for testing purposes.
 */
class FakeEnergySensor final : public NodeEnergyTracker::SensorInterface {
 public:
  explicit FakeEnergySensor(bool initSucceeds, double joules = 42.0) : _initSucceeds(initSucceeds), _joules(joules) {}

  bool init(bool /*required*/) override {
    ++initCalls;
    _initialized = _initSucceeds;
    return _initialized;
  }

  bool startMeasurement() override {
    ++startCalls;
    return _initialized;
  }

  bool poll() override {
    ++pollCalls;
    return _initialized;
  }

  bool endMeasurement() override {
    ++endCalls;
    return _initialized;
  }

  [[nodiscard]] double getJoules() const override { return _initialized ? _joules : -1.0; }

  int initCalls{0};
  int startCalls{0};
  int pollCalls{0};
  int endCalls{0};

 private:
  bool _initSucceeds{true};
  bool _initialized{false};
  double _joules{42.0};
};

#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
/**
 * A dummy energy sensor that wraps PMT's dummy sensor for testing purposes.
 * This is only used for testing and is never exposed to the user in EnergySensorOption or accepted by exact option
 * parsing.
 */
class PmtDummyEnergySensor final : public NodeEnergyTracker::SensorInterface {
 public:
  bool init(bool /*required*/) override {
    _sensor = pmt::Dummy::Create();
    return _sensor != nullptr;
  }

  bool startMeasurement() override {
    if (not _sensor) {
      return false;
    }
    _start = _sensor->Read();
    return true;
  }

  bool poll() override {
    if (not _sensor) {
      return false;
    }
    std::ignore = _sensor->Read();
    return true;
  }

  bool endMeasurement() override {
    if (not _sensor) {
      return false;
    }
    _end = _sensor->Read();
    return true;
  }

  [[nodiscard]] double getJoules() const override {
    if (not _sensor) {
      return -1.0;
    }
    return _sensor->joules(_start, _end);
  }

 private:
  std::unique_ptr<pmt::PMT> _sensor;
  pmt::State _start{};
  pmt::State _end{};
};
#endif

}  // namespace

/**
 * Verifies formatting of EnergySummary across full coverage, partial leader coverage, and unavailable sensor states.
 */
TEST(NodeEnergyTrackerTest, formatSummaryStates) {
  EXPECT_EQ((NodeEnergyTracker::EnergySummary{123.5, 2, 2}).format(), "123.5");
  EXPECT_EQ((NodeEnergyTracker::EnergySummary{42.0, 1, 2}).format(), "42 (partial: 1/2 leaders)");
  EXPECT_EQ((NodeEnergyTracker::EnergySummary{0.0, 0, 2}).format(), "N/A (energy sensor unavailable)");
  EXPECT_EQ((NodeEnergyTracker::EnergySummary{0.0, 0, 0}).format(), "N/A (energy sensor unavailable)");
}

/**
 * Verifies that PMT's dummy sensor is never exposed in EnergySensorOption or accepted by exact option parsing.
 */
TEST(NodeEnergyTrackerTest, dummySensorIsNeverUserSelectable) {
  for (const auto &[option, name] : autopas::EnergySensorOption::getOptionNames()) {
    EXPECT_NE(name, "dummy") << "PMT dummy sensor must never be selectable for actual simulations.";
  }
  EXPECT_THROW(autopas::EnergySensorOption::parseOptionExact<true>("dummy"),
               autopas::utils::ExceptionHandler::AutoPasException);
}

/**
 * Verifies that non-leader ranks never construct, initialize, poll, or read an energy sensor.
 */
TEST(NodeEnergyTrackerTest, nonLeaderNeverCreatesOrTouchesSensor) {
  int factoryCalls = 0;
  NodeEnergyTracker tracker(AUTOPAS_MPI_COMM_WORLD, /*rank=*/1, /*isNodeLeader=*/false, [&factoryCalls]() {
    ++factoryCalls;
    return std::make_unique<FakeEnergySensor>(true, 99.0);
  });

  EXPECT_FALSE(tracker.isNodeLeader());
  EXPECT_FALSE(tracker.isMeasurementActive());
  EXPECT_EQ(factoryCalls, 0);

  const auto t0 = std::chrono::steady_clock::now();
  tracker.startMeasurement(t0);
  EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(60)));
  tracker.endMeasurement();
  EXPECT_EQ(factoryCalls, 0);
}

/**
 * Verifies that a leader whose sensor initialization fails stays inactive and skips all subsequent reads.
 */
TEST(NodeEnergyTrackerTest, leaderWithUnavailableSensorStaysInactive) {
  FakeEnergySensor *rawSensor = nullptr;
  NodeEnergyTracker tracker(AUTOPAS_MPI_COMM_WORLD, /*rank=*/0, /*isNodeLeader=*/true, [&rawSensor]() {
    auto sensor = std::make_unique<FakeEnergySensor>(false, 42.0);
    rawSensor = sensor.get();
    return sensor;
  });

  ASSERT_NE(rawSensor, nullptr);
  EXPECT_TRUE(tracker.isNodeLeader());
  EXPECT_FALSE(tracker.isMeasurementActive());
  EXPECT_EQ(rawSensor->initCalls, 1);

  const auto t0 = std::chrono::steady_clock::now();
  tracker.startMeasurement(t0);
  EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(60)));
  tracker.endMeasurement();
  EXPECT_EQ(rawSensor->startCalls, 0);
  EXPECT_EQ(rawSensor->pollCalls, 0);
  EXPECT_EQ(rawSensor->endCalls, 0);
}

/**
 * Verifies the start, periodic poll interval gating, and end measurement lifecycle on an active leader rank.
 */
TEST(NodeEnergyTrackerTest, leaderLifecycleAndPollInterval) {
  FakeEnergySensor *rawSensor = nullptr;
  NodeEnergyTracker tracker(
      AUTOPAS_MPI_COMM_WORLD, /*rank=*/0, /*isNodeLeader=*/true,
      [&rawSensor]() {
        auto sensor = std::make_unique<FakeEnergySensor>(true, 42.0);
        rawSensor = sensor.get();
        return sensor;
      },
      std::chrono::seconds(30));

  ASSERT_NE(rawSensor, nullptr);
  EXPECT_TRUE(tracker.isNodeLeader());
  EXPECT_TRUE(tracker.isMeasurementActive());
  EXPECT_EQ(rawSensor->initCalls, 1);

  const auto t0 = std::chrono::steady_clock::now();
  tracker.startMeasurement(t0);
  EXPECT_EQ(rawSensor->startCalls, 1);

  EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(29)));
  EXPECT_EQ(rawSensor->pollCalls, 0);

  EXPECT_TRUE(tracker.pollIfDue(t0 + std::chrono::seconds(30)));
  EXPECT_EQ(rawSensor->pollCalls, 1);

  EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(59)));
  EXPECT_EQ(rawSensor->pollCalls, 1);

  EXPECT_TRUE(tracker.pollIfDue(t0 + std::chrono::seconds(60)));
  EXPECT_EQ(rawSensor->pollCalls, 2);

  tracker.endMeasurement();
  EXPECT_EQ(rawSensor->endCalls, 1);
}

/**
 * Verifies NodeEnergyTracker end-to-end with PMT's Dummy backend across MPI ranks without requiring hardware counters.
 */
TEST(NodeEnergyTrackerTest, worksWithPmtDummySensorWithoutHardwareCounters) {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  int rank = 0;
  autopas::AutoPas_MPI_Comm_rank(AUTOPAS_MPI_COMM_WORLD, &rank);
  const bool isLeader = NodeEnergyTracker::electNodeLeader(AUTOPAS_MPI_COMM_WORLD, rank);

  NodeEnergyTracker tracker(AUTOPAS_MPI_COMM_WORLD, rank, isLeader,
                            []() { return std::make_unique<PmtDummyEnergySensor>(); });

  const auto t0 = std::chrono::steady_clock::now();
  tracker.startMeasurement(t0);
  if (isLeader) {
    EXPECT_TRUE(tracker.isMeasurementActive());
    EXPECT_TRUE(tracker.pollIfDue(t0 + std::chrono::seconds(30)));
  } else {
    EXPECT_FALSE(tracker.isMeasurementActive());
    EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(30)));
  }
  tracker.endMeasurement();

  const auto summary = tracker.reduceSummary(0);
  if (rank == 0) {
    EXPECT_GE(summary.numActiveNodes, 1);
    EXPECT_EQ(summary.numActiveNodes, summary.numNodeLeaders);
    EXPECT_DOUBLE_EQ(summary.totalJoules, 0.0);
  }
#else
  GTEST_SKIP_("AUTOPAS_ENABLE_ENERGY_MEASUREMENTS is OFF");
#endif
}

/**
 * Verifies that when all ranks on a node share access to every socket (unpinned), only nodeRank 0 is elected.
 */
TEST(NodeEnergyTrackerTest, electLeaderFromSocketMasksUnboundRanks) {
  // All 4 ranks have access to both sockets (0b11): only rank 0 should be elected.
  const std::vector<unsigned long> masks{0b11UL, 0b11UL, 0b11UL, 0b11UL};
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 0));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 1));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 2));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 3));
}

/**
 * Verifies that when two ranks are pinned to disjoint sockets, both ranks are elected so all sockets are covered.
 */
TEST(NodeEnergyTrackerTest, electLeaderFromSocketMasksSocketPinnedRanks) {
  // 2 ranks pinned to separate sockets (0b01, 0b10): both must be elected.
  const std::vector<unsigned long> masks{0b01UL, 0b10UL};
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 0));
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 1));
}

/**
 * Verifies that when multiple ranks are pinned to cores on each socket, exactly one leader per socket is elected.
 */
TEST(NodeEnergyTrackerTest, electLeaderFromSocketMasksCorePinnedRanks) {
  // 4 ranks on 2 sockets (2 ranks per socket): exactly 1 leader per socket.
  const std::vector<unsigned long> masks{0b01UL, 0b01UL, 0b10UL, 0b10UL};
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 0));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 1));
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 2));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 3));
}

/**
 * Verifies that a rank covering a superset of sockets is preferred over single-socket ranks to avoid double counting.
 */
TEST(NodeEnergyTrackerTest, electLeaderFromSocketMasksMixedSupersetPrefersBroadestRank) {
  // Rank 1 covers both sockets, ranks 0 and 2 cover one socket each: only rank 1 should be elected.
  const std::vector<unsigned long> masks{0b01UL, 0b11UL, 0b10UL};
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 0));
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 1));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 2));
}

/**
 * Verifies that ranks whose socket affinity partially overlaps an already-elected leader are skipped to prevent double
 * counting.
 */
TEST(NodeEnergyTrackerTest, electLeaderFromSocketMasksPartialOverlapAvoidsDoubleCounting) {
  // Rank 0 covers sockets {0,1} and rank 1 covers {1,2}: skip overlapping rank 1 to avoid double counting socket 1.
  const std::vector<unsigned long> masks{0b011UL, 0b110UL};
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 0));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 1));
}

/**
 * Verifies fallback to nodeRank 0 when socket topology masks are unavailable (all zero).
 */
TEST(NodeEnergyTrackerTest, electLeaderFromSocketMasksFallbackWhenTopologyUnavailable) {
  // All masks 0 (e.g., non-Linux or unreadable sysfs): fall back to rank 0.
  const std::vector<unsigned long> masks{0UL, 0UL, 0UL};
  EXPECT_TRUE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 0));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 1));
  EXPECT_FALSE(NodeEnergyTracker::electLeaderFromSocketMasks(masks, 2));
}

/**
 * Verifies that runtime exceptions thrown during start, poll, or end reads disable telemetry gracefully instead of
 * aborting the simulation.
 */
TEST(NodeEnergyTrackerTest, sensorReadExceptionsDegradeGracefully) {
  class ThrowingSensor final : public NodeEnergyTracker::SensorInterface {
   public:
    enum class FailOn { Start, Poll, End };
    explicit ThrowingSensor(FailOn failOn) : _failOn(failOn) {}

    bool init(bool /*required*/) override { return true; }
    bool startMeasurement() override {
      if (_failOn == FailOn::Start) {
        throw std::runtime_error("simulated start read failure");
      }
      return true;
    }
    bool poll() override {
      if (_failOn == FailOn::Poll) {
        throw std::runtime_error("simulated poll read failure");
      }
      return true;
    }
    bool endMeasurement() override {
      if (_failOn == FailOn::End) {
        throw std::runtime_error("simulated end read failure");
      }
      return true;
    }
    [[nodiscard]] double getJoules() const override { return 42.0; }

   private:
    FailOn _failOn;
  };

  const auto t0 = std::chrono::steady_clock::now();

  // Failure during startMeasurement()
  {
    NodeEnergyTracker tracker(AUTOPAS_MPI_COMM_WORLD, /*rank=*/0, /*isNodeLeader=*/true,
                              []() { return std::make_unique<ThrowingSensor>(ThrowingSensor::FailOn::Start); });
    ASSERT_TRUE(tracker.isMeasurementActive());
    EXPECT_NO_THROW(tracker.startMeasurement(t0));
    EXPECT_FALSE(tracker.isMeasurementActive());
    EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(60)));
    EXPECT_NO_THROW(tracker.endMeasurement());
  }

  // Failure during pollIfDue()
  {
    NodeEnergyTracker tracker(
        AUTOPAS_MPI_COMM_WORLD, /*rank=*/0, /*isNodeLeader=*/true,
        []() { return std::make_unique<ThrowingSensor>(ThrowingSensor::FailOn::Poll); }, std::chrono::seconds(30));
    ASSERT_TRUE(tracker.isMeasurementActive());
    EXPECT_NO_THROW(tracker.startMeasurement(t0));
    EXPECT_TRUE(tracker.isMeasurementActive());
    EXPECT_FALSE(tracker.pollIfDue(t0 + std::chrono::seconds(30)));
    EXPECT_FALSE(tracker.isMeasurementActive());
    EXPECT_NO_THROW(tracker.endMeasurement());
  }

  // Failure during endMeasurement()
  {
    NodeEnergyTracker tracker(AUTOPAS_MPI_COMM_WORLD, /*rank=*/0, /*isNodeLeader=*/true,
                              []() { return std::make_unique<ThrowingSensor>(ThrowingSensor::FailOn::End); });
    ASSERT_TRUE(tracker.isMeasurementActive());
    EXPECT_NO_THROW(tracker.startMeasurement(t0));
    EXPECT_NO_THROW(tracker.endMeasurement());
    EXPECT_FALSE(tracker.isMeasurementActive());
  }
}

/**
 * Verifies that LIKWID leader election over the active MPI communicator elects at least one leader and no more than the
 * communicator size.
 */
TEST(NodeEnergyTrackerTest, electNodeLeaderLikwidCoversCommunicator) {
  int rank = 0;
  int size = 1;
  autopas::AutoPas_MPI_Comm_rank(AUTOPAS_MPI_COMM_WORLD, &rank);
  autopas::AutoPas_MPI_Comm_size(AUTOPAS_MPI_COMM_WORLD, &size);

  const bool isLeader =
      NodeEnergyTracker::electNodeLeader(AUTOPAS_MPI_COMM_WORLD, rank, autopas::EnergySensorOption::likwid);
  int leaderCount = isLeader ? 1 : 0;
  if (rank == 0) {
    autopas::AutoPas_MPI_Reduce(AUTOPAS_MPI_IN_PLACE, &leaderCount, 1, AUTOPAS_MPI_INT, AUTOPAS_MPI_SUM, 0,
                                AUTOPAS_MPI_COMM_WORLD);
    EXPECT_GE(leaderCount, 1);
    EXPECT_LE(leaderCount, size);
  } else {
    autopas::AutoPas_MPI_Reduce(&leaderCount, nullptr, 1, AUTOPAS_MPI_INT, AUTOPAS_MPI_SUM, 0, AUTOPAS_MPI_COMM_WORLD);
  }
}
