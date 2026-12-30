/**
 * @file NodeEnergyTracker.h
 * @date 21.12.2026
 * @author Manish Mishra
 */
#pragma once

#include <chrono>
#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "autopas/options/EnergySensorOption.h"
#include "autopas/utils/WrapMPI.h"

/**
 * Coordinates node-level energy measurement across MPI ranks so that each hardware
 * energy domain on a shared-memory node is measured by at most one rank
 * (preventing N-times counting and counter contention).
 *
 * - For RAPL, one leader per shared-memory node measures all node-wide packages.
 * - For LIKWID (whose backend only reads sockets in the calling rank's CPU affinity mask),
 *   ranks on the same node exchange their socket bitmasks and deterministically elect a
 *   non-overlapping set of leaders covering the node's active sockets.
 */
class NodeEnergyTracker {
 public:
  /**
   * Aggregated energy measurement summary across the MPI communicator.
   */
  struct EnergySummary {
    /**
     * Sum of energy consumed across all active leaders, in Joules.
     */
    double totalJoules{0.0};
    /**
     * Number of elected leaders with an active, valid energy measurement.
     */
    int numActiveNodes{0};
    /**
     * Total number of elected energy leaders across the communicator.
     */
    int numNodeLeaders{0};

    /**
     * Format the energy summary line value for Simulation::logMeasurements().
     * @return Formatted string (numeric value, partial note, or N/A message).
     */
    [[nodiscard]] std::string format() const;
  };

  /**
   * Thin sensor interface used by NodeEnergyTracker.
   * Production code always wraps autopas::utils::EnergySensor; tests may inject
   * a fake sensor or PMT's dummy sensor.
   */
  class SensorInterface {
   public:
    /**
     * Virtual destructor.
     */
    virtual ~SensorInterface() = default;

    /**
     * Initialize the underlying energy sensor.
     * @param required Whether initialization failure should be treated as fatal.
     * @return true if the sensor was initialized successfully, false otherwise.
     */
    virtual bool init(bool required) = 0;

    /**
     * Start an energy measurement interval.
     * @return true if the measurement was started successfully, false otherwise.
     */
    virtual bool startMeasurement() = 0;

    /**
     * Poll the underlying hardware counters to handle counter wrap-around.
     * @return true if the poll succeeded, false otherwise.
     */
    virtual bool poll() = 0;

    /**
     * End the current energy measurement interval.
     * @return true if the measurement ended successfully, false otherwise.
     */
    virtual bool endMeasurement() = 0;

    /**
     * Return the energy consumed between startMeasurement() and endMeasurement().
     * @return Energy consumed in Joules, or -1.0 if unavailable.
     */
    [[nodiscard]] virtual double getJoules() const = 0;
  };

  /**
   * Factory callable used to create a SensorInterface instance on elected leaders.
   */
  using SensorFactory = std::function<std::unique_ptr<SensorInterface>()>;

  /**
   * Production constructor.
   * Elects one leader per shared-memory node via AUTOPAS_MPI_COMM_TYPE_SHARED and
   * initializes a real autopas::utils::EnergySensor (never a dummy sensor) on leaders only.
   * @param comm Communicator spanning all participating ranks.
   * @param rank Calling rank within comm.
   * @param sensorOption Hardware energy sensor option (rapl or likwid).
   * @param pollInterval Minimum interval between periodic counter wrap-around polls.
   */
  NodeEnergyTracker(autopas::AutoPas_MPI_Comm comm, int rank, autopas::EnergySensorOption sensorOption,
                    std::chrono::seconds pollInterval = std::chrono::seconds(30));

  /**
   * Testable constructor allowing explicit node-leader flag and sensor factory injection.
   * @param comm Communicator spanning all participating ranks.
   * @param rank Calling rank within comm.
   * @param isNodeLeader Whether this rank acts as its node's energy measurement leader.
   * @param sensorFactory Factory invoked only on node leaders to create the sensor.
   * @param pollInterval Minimum interval between periodic counter wrap-around polls.
   */
  NodeEnergyTracker(autopas::AutoPas_MPI_Comm comm, int rank, bool isNodeLeader, SensorFactory sensorFactory,
                    std::chrono::seconds pollInterval = std::chrono::seconds(30));

  /**
   * Elects energy measurement leader rank(s) on each shared-memory node using MPI_Comm_split_type.
   *
   * - For RAPL: elects exactly one rank per shared-memory node (nodeRank == 0), since RAPL always
   *   reads all node-wide packages regardless of CPU affinity.
   * - For LIKWID: exchanges local socket bitmasks across the node communicator and deterministically
   *   elects a non-overlapping set of leaders covering the node's active sockets (1 leader when ranks
   *   are unpinned across all sockets; 1 leader per socket when ranks are pinned to separate sockets).
   *
   * @param comm Communicator to split.
   * @param rank Calling rank within comm (used as fallback if split yields COMM_NULL).
   * @param sensorOption Hardware energy sensor option determining node vs. socket-mask election.
   * @return true if this rank is elected as an energy measurement leader.
   */
  static bool electNodeLeader(autopas::AutoPas_MPI_Comm comm, int rank,
                              autopas::EnergySensorOption sensorOption = autopas::EnergySensorOption::rapl);

  /**
   * Returns a bitmask of physical CPU sockets (package IDs) present in the calling process's
   * Linux CPU affinity mask (bit s is set iff socket s has at least one CPU in sched_getaffinity).
   * Returns 0 on non-Linux platforms or if topology information cannot be read.
   * @return Bitmask of socket IDs accessible to this process.
   */
  [[nodiscard]] static unsigned long getLocalSocketMask();

  /**
   * Pure deterministic leader election given the socket bitmasks of all ranks on a shared-memory node.
   * Greedily selects ranks covering the largest number of sockets first (tie-breaking by lower nodeRank),
   * electing a rank iff it adds new sockets and does not overlap any already-elected rank's sockets.
   * Falls back to nodeRank == 0 if all masks are 0.
   * @param socketMasks Socket bitmask per rank in nodeComm (indexed by nodeRank).
   * @param nodeRank Calling rank's index within nodeComm.
   * @return true if nodeRank is elected as a leader.
   */
  [[nodiscard]] static bool electLeaderFromSocketMasks(const std::vector<unsigned long> &socketMasks, int nodeRank);

  /**
   * Starts energy measurement on active node leaders and records the initial poll timestamp.
   * @param now Timestamp used as baseline for pollIfDue().
   */
  void startMeasurement(std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now());

  /**
   * Polls the energy sensor if at least pollInterval has elapsed since the last poll/start.
   * @param now Current steady_clock timestamp.
   * @return true if a poll was executed on this rank, false otherwise.
   */
  bool pollIfDue(std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now());

  /**
   * Ends energy measurement on active node leaders.
   */
  void endMeasurement();

  /**
   * Reduces total joules, active node count, and node leader count onto rootRank.
   * @param rootRank Rank receiving the reduced totals.
   * @return EnergySummary (valid on rootRank; partial local values on other ranks).
   */
  [[nodiscard]] EnergySummary reduceSummary(int rootRank = 0) const;

  /**
   * @return Whether this rank was elected as its node's energy leader.
   */
  [[nodiscard]] bool isNodeLeader() const { return _isNodeLeader; }

  /**
   * @return Whether energy measurement was successfully initialized on this rank.
   */
  [[nodiscard]] bool isMeasurementActive() const { return _energyMeasurementActive; }

 private:
  /**
   * MPI communicator spanning all participating ranks.
   */
  autopas::AutoPas_MPI_Comm _comm;
  /**
   * Calling rank within _comm.
   */
  int _rank{0};
  /**
   * Whether this rank was elected as an energy measurement leader.
   */
  bool _isNodeLeader{false};
  /**
   * Whether energy measurement is currently active on this rank.
   */
  bool _energyMeasurementActive{false};
  /**
   * Minimum interval between periodic counter wrap-around polls.
   */
  std::chrono::seconds _pollInterval{30};
  /**
   * Timestamp of the last startMeasurement() or poll() call.
   */
  std::chrono::steady_clock::time_point _lastPollTime{};
  /**
   * Owned energy sensor instance (non-null only on active leaders).
   */
  std::unique_ptr<SensorInterface> _sensor;
};
