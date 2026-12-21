/**
 * @file NodeEnergyTracker.cpp
 * @date 21.12.2026
 */

#include "NodeEnergyTracker.h"

#include <array>
#include <sstream>
#include <utility>

#include "autopas/utils/EnergySensor.h"

namespace {

class RealEnergySensor final : public NodeEnergyTracker::SensorInterface {
 public:
  explicit RealEnergySensor(autopas::EnergySensorOption option) : _sensor(option) {}

  bool init(bool required) override { return _sensor.init(required); }
  bool startMeasurement() override { return _sensor.startMeasurement(); }
  bool poll() override { return _sensor.poll(); }
  bool endMeasurement() override { return _sensor.endMeasurement(); }
  [[nodiscard]] double getJoules() const override { return _sensor.getJoules(); }

 private:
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
    oss << " (partial: " << numActiveNodes << "/" << numNodeLeaders << " nodes)";
  }
  return oss.str();
}

bool NodeEnergyTracker::electNodeLeader(autopas::AutoPas_MPI_Comm comm, int rank) {
  autopas::AutoPas_MPI_Comm nodeComm = AUTOPAS_MPI_COMM_NULL;
  autopas::AutoPas_MPI_Comm_split_type(comm, AUTOPAS_MPI_COMM_TYPE_SHARED, 0, AUTOPAS_MPI_INFO_NULL, &nodeComm);
  if (nodeComm != AUTOPAS_MPI_COMM_NULL) {
    int nodeRank = 0;
    autopas::AutoPas_MPI_Comm_rank(nodeComm, &nodeRank);
    if (nodeComm != comm) {
      autopas::AutoPas_MPI_Comm_free(&nodeComm);
    }
    return nodeRank == 0;
  }
  return rank == 0;
}

NodeEnergyTracker::NodeEnergyTracker(autopas::AutoPas_MPI_Comm comm, int rank, autopas::EnergySensorOption sensorOption,
                                     std::chrono::seconds pollInterval)
    : NodeEnergyTracker(
          comm, rank, electNodeLeader(comm, rank),
          [sensorOption]() -> std::unique_ptr<SensorInterface> {
            return std::make_unique<RealEnergySensor>(sensorOption);
          },
          pollInterval) {}

NodeEnergyTracker::NodeEnergyTracker(autopas::AutoPas_MPI_Comm comm, int rank, bool isNodeLeader,
                                     SensorFactory sensorFactory, std::chrono::seconds pollInterval)
    : _comm(comm), _rank(rank), _isNodeLeader(isNodeLeader), _pollInterval(pollInterval) {
  if (_isNodeLeader and sensorFactory) {
    _sensor = sensorFactory();
    if (_sensor) {
      _energyMeasurementActive = _sensor->init(false);
    }
  }
}

void NodeEnergyTracker::startMeasurement(std::chrono::steady_clock::time_point now) {
  if (_energyMeasurementActive and _sensor) {
    _sensor->startMeasurement();
    _lastPollTime = now;
  }
}

bool NodeEnergyTracker::pollIfDue(std::chrono::steady_clock::time_point now) {
  if (_energyMeasurementActive and _sensor and (now - _lastPollTime >= _pollInterval)) {
    _sensor->poll();
    _lastPollTime = now;
    return true;
  }
  return false;
}

void NodeEnergyTracker::endMeasurement() {
  if (_energyMeasurementActive and _sensor) {
    _sensor->endMeasurement();
  }
}

NodeEnergyTracker::EnergySummary NodeEnergyTracker::reduceSummary(int rootRank) const {
  double totalEnergy = (_energyMeasurementActive and _sensor) ? _sensor->getJoules() : 0.0;
  std::array<int, 2> energyCounts{_energyMeasurementActive ? 1 : 0, _isNodeLeader ? 1 : 0};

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
