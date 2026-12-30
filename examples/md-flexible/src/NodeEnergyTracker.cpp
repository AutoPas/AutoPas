/**
 * @file NodeEnergyTracker.cpp
 * @date 21.12.2026
 * @author Manish Mishra
 */

#include "NodeEnergyTracker.h"

#include <algorithm>
#include <array>
#include <bit>
#include <exception>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <utility>
#include <vector>

#ifdef __linux__
#include <sched.h>
#include <unistd.h>
#endif

#include "autopas/utils/EnergySensor.h"
#include "autopas/utils/logging/Logger.h"

namespace {

/**
 * Production SensorInterface adapter forwarding calls to autopas::utils::EnergySensor.
 */
class RealEnergySensor final : public NodeEnergyTracker::SensorInterface {
 public:
  /**
   * Construct a RealEnergySensor wrapping an autopas::utils::EnergySensor.
   * @param option Hardware energy sensor backend to use (e.g., RAPL or LIKWID).
   */
  explicit RealEnergySensor(autopas::EnergySensorOption option) : _sensor(option) {}

  /**
   * @copydoc NodeEnergyTracker::SensorInterface::init()
   */
  bool init(bool required) override { return _sensor.init(required); }

  /**
   * @copydoc NodeEnergyTracker::SensorInterface::startMeasurement()
   */
  bool startMeasurement() override { return _sensor.startMeasurement(); }

  /**
   * @copydoc NodeEnergyTracker::SensorInterface::poll()
   */
  bool poll() override { return _sensor.poll(); }

  /**
   * @copydoc NodeEnergyTracker::SensorInterface::endMeasurement()
   */
  bool endMeasurement() override { return _sensor.endMeasurement(); }

  /**
   * @copydoc NodeEnergyTracker::SensorInterface::getJoules()
   */
  [[nodiscard]] double getJoules() const override { return _sensor.getJoules(); }

 private:
  /**
   * Underlying AutoPas EnergySensor instance.
   */
  autopas::utils::EnergySensor _sensor;
};

}  // namespace

std::string NodeEnergyTracker::EnergySummary::format() const {
  if (numActiveNodes <= 0) {
    return "N/A (energy sensor unavailable)";
  }
  std::ostringstream oss;
  oss << totalJoules;
  if (numActiveNodes < numNodeLeaders) {
    oss << " (partial: " << numActiveNodes << "/" << numNodeLeaders << " leaders)";
  }
  return oss.str();
}

unsigned long NodeEnergyTracker::getLocalSocketMask() {
#ifdef __linux__
  const long configuredCpus = sysconf(_SC_NPROCESSORS_CONF);
  const size_t numCpus =
      static_cast<size_t>(std::max<long>(configuredCpus > 0 ? configuredCpus : CPU_SETSIZE, CPU_SETSIZE));
  cpu_set_t *cpuSet = CPU_ALLOC(numCpus);
  if (cpuSet == nullptr) {
    return 0UL;
  }
  const size_t cpuSetSize = CPU_ALLOC_SIZE(numCpus);
  CPU_ZERO_S(cpuSetSize, cpuSet);

  unsigned long socketMask = 0UL;
  if (sched_getaffinity(0, cpuSetSize, cpuSet) == 0) {
    constexpr unsigned int maxBits = std::numeric_limits<unsigned long>::digits;
    for (size_t cpu = 0; cpu < numCpus; ++cpu) {
      if (not CPU_ISSET_S(cpu, cpuSetSize, cpuSet)) {
        continue;
      }
      std::ifstream pkgFile("/sys/devices/system/cpu/cpu" + std::to_string(cpu) + "/topology/physical_package_id");
      int packageId = -1;
      if (pkgFile >> packageId and packageId >= 0) {
        if (static_cast<unsigned int>(packageId) < maxBits) {
          socketMask |= (1UL << static_cast<unsigned int>(packageId));
        } else {
          AutoPasLog(WARN,
                     "NodeEnergyTracker::getLocalSocketMask(): physical_package_id {} exceeds {}-bit socket mask.",
                     packageId, maxBits);
        }
      }
    }
  }

  CPU_FREE(cpuSet);
  return socketMask;
#else
  return 0UL;
#endif
}

bool NodeEnergyTracker::electLeaderFromSocketMasks(const std::vector<unsigned long> &socketMasks, int nodeRank) {
  if (socketMasks.empty() or nodeRank < 0 or static_cast<size_t>(nodeRank) >= socketMasks.size()) {
    return nodeRank == 0;
  }

  // If topology discovery failed on all ranks (all masks 0), fall back to single node leader.
  if (std::all_of(socketMasks.begin(), socketMasks.end(), [](unsigned long mask) { return mask == 0UL; })) {
    return nodeRank == 0;
  }

  std::vector<int> order(socketMasks.size());
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(),
                   [&](int a, int b) { return std::popcount(socketMasks[a]) > std::popcount(socketMasks[b]); });

  unsigned long covered = 0UL;
  for (const int r : order) {
    const unsigned long mask = socketMasks[r];
    if (mask == 0UL) {
      continue;
    }
    const bool addsNewSockets = (mask & ~covered) != 0UL;
    const bool overlapsCovered = (mask & covered) != 0UL;
    if (addsNewSockets and not overlapsCovered) {
      covered |= mask;
      if (r == nodeRank) {
        return true;
      }
    } else if (addsNewSockets and overlapsCovered and r == nodeRank) {
      AutoPasLog(WARN,
                 "NodeEnergyTracker::electLeaderFromSocketMasks(): Skipping nodeRank {} whose socket affinity mask "
                 "(0x{:x}) partially overlaps already-elected sockets (0x{:x}) to avoid double counting.",
                 nodeRank, mask, covered);
    }
  }
  return false;
}

bool NodeEnergyTracker::electNodeLeader(autopas::AutoPas_MPI_Comm comm, int rank,
                                        autopas::EnergySensorOption sensorOption) {
  autopas::AutoPas_MPI_Comm nodeComm = AUTOPAS_MPI_COMM_NULL;
  autopas::AutoPas_MPI_Comm_split_type(comm, AUTOPAS_MPI_COMM_TYPE_SHARED, 0, AUTOPAS_MPI_INFO_NULL, &nodeComm);
  if (nodeComm != AUTOPAS_MPI_COMM_NULL) {
    int nodeRank = 0;
    autopas::AutoPas_MPI_Comm_rank(nodeComm, &nodeRank);

    bool isLeader = (nodeRank == 0);
    if (sensorOption == autopas::EnergySensorOption::likwid) {
      int nodeSize = 1;
      autopas::AutoPas_MPI_Comm_size(nodeComm, &nodeSize);
      if (nodeSize > 1) {
        unsigned long localMask = getLocalSocketMask();
        std::vector<unsigned long> allMasks(static_cast<size_t>(nodeSize), 0UL);
        autopas::AutoPas_MPI_Allgather(&localMask, 1, AUTOPAS_MPI_UNSIGNED_LONG, allMasks.data(), 1,
                                       AUTOPAS_MPI_UNSIGNED_LONG, nodeComm);
        isLeader = electLeaderFromSocketMasks(allMasks, nodeRank);
      }
    }

    if (nodeComm != comm) {
      autopas::AutoPas_MPI_Comm_free(&nodeComm);
    }
    return isLeader;
  }
  return rank == 0;
}

NodeEnergyTracker::NodeEnergyTracker(autopas::AutoPas_MPI_Comm comm, int rank, autopas::EnergySensorOption sensorOption,
                                     std::chrono::seconds pollInterval)
    : NodeEnergyTracker(
          comm, rank, electNodeLeader(comm, rank, sensorOption),
          [sensorOption]() -> std::unique_ptr<SensorInterface> {
            return std::make_unique<RealEnergySensor>(sensorOption);
          },
          pollInterval) {}

NodeEnergyTracker::NodeEnergyTracker(autopas::AutoPas_MPI_Comm comm, int rank, bool isNodeLeader,
                                     SensorFactory sensorFactory, std::chrono::seconds pollInterval)
    : _comm(comm), _rank(rank), _isNodeLeader(isNodeLeader), _pollInterval(pollInterval) {
  if (_isNodeLeader and sensorFactory) {
    try {
      _sensor = sensorFactory();
      if (_sensor) {
        _energyMeasurementActive = _sensor->init(false);
      }
    } catch (const std::exception &e) {
      AutoPasLog(WARN, "NodeEnergyTracker: Disabling energy measurement due to init error: {}", e.what());
      _energyMeasurementActive = false;
      _sensor.reset();
    }
  }
}

void NodeEnergyTracker::startMeasurement(std::chrono::steady_clock::time_point now) {
  if (_energyMeasurementActive and _sensor) {
    try {
      _sensor->startMeasurement();
      _lastPollTime = now;
    } catch (const std::exception &e) {
      AutoPasLog(WARN, "NodeEnergyTracker::startMeasurement(): Disabling energy measurement due to sensor error: {}",
                 e.what());
      _energyMeasurementActive = false;
      _sensor.reset();
    }
  }
}

bool NodeEnergyTracker::pollIfDue(std::chrono::steady_clock::time_point now) {
  if (_energyMeasurementActive and _sensor and (now - _lastPollTime >= _pollInterval)) {
    try {
      _sensor->poll();
      _lastPollTime = now;
      return true;
    } catch (const std::exception &e) {
      AutoPasLog(WARN, "NodeEnergyTracker::pollIfDue(): Disabling energy measurement due to sensor error: {}",
                 e.what());
      _energyMeasurementActive = false;
      _sensor.reset();
      return false;
    }
  }
  return false;
}

void NodeEnergyTracker::endMeasurement() {
  if (_energyMeasurementActive and _sensor) {
    try {
      _sensor->endMeasurement();
    } catch (const std::exception &e) {
      AutoPasLog(WARN, "NodeEnergyTracker::endMeasurement(): Disabling energy measurement due to sensor error: {}",
                 e.what());
      _energyMeasurementActive = false;
      _sensor.reset();
    }
  }
}

NodeEnergyTracker::EnergySummary NodeEnergyTracker::reduceSummary(int rootRank) const {
  double totalEnergy = 0.0;
  bool active = _energyMeasurementActive and _sensor != nullptr;
  if (active) {
    try {
      totalEnergy = _sensor->getJoules();
    } catch (const std::exception &e) {
      AutoPasLog(WARN, "NodeEnergyTracker::reduceSummary(): Ignoring energy reading due to sensor error: {}", e.what());
      totalEnergy = 0.0;
      active = false;
    }
  }
  std::array<int, 2> energyCounts{active ? 1 : 0, _isNodeLeader ? 1 : 0};

  if (_rank == rootRank) {
    autopas::AutoPas_MPI_Reduce(AUTOPAS_MPI_IN_PLACE, &totalEnergy, 1, AUTOPAS_MPI_DOUBLE, AUTOPAS_MPI_SUM, rootRank,
                                _comm);
    autopas::AutoPas_MPI_Reduce(AUTOPAS_MPI_IN_PLACE, energyCounts.data(), 2, AUTOPAS_MPI_INT, AUTOPAS_MPI_SUM,
                                rootRank, _comm);
  } else {
    autopas::AutoPas_MPI_Reduce(&totalEnergy, nullptr, 1, AUTOPAS_MPI_DOUBLE, AUTOPAS_MPI_SUM, rootRank, _comm);
    autopas::AutoPas_MPI_Reduce(energyCounts.data(), nullptr, 2, AUTOPAS_MPI_INT, AUTOPAS_MPI_SUM, rootRank, _comm);
  }

  return EnergySummary{
      .totalJoules = totalEnergy,
      .numActiveNodes = energyCounts[0],
      .numNodeLeaders = energyCounts[1],
  };
}
