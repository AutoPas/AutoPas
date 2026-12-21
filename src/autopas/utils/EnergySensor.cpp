/**
 * @file EnergySensor.cpp
 * @author Maximilian Praus
 * @date 29.06.2024
 */

#include "autopas/utils/EnergySensor.h"

#include <exception>

#include "autopas/options/EnergySensorOption.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/logging/Logger.h"

namespace autopas::utils {

EnergySensor::EnergySensor(EnergySensorOption sensor) : _option(sensor) {}

EnergySensor::~EnergySensor() = default;

EnergySensor::EnergySensor(EnergySensor &&other) = default;

EnergySensor &EnergySensor::operator=(EnergySensor &&other) = default;

bool EnergySensor::init(bool required) {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (_sensor) {
    return true;
  }
  try {
    _sensor = pmt::Create(_option.to_string());
    return true;
  } catch (const std::exception &e) {
    _sensor.reset();
    if (required) {
      autopas::utils::ExceptionHandler::exception("EnergySensor::init(): Failed to initialize '{}' sensor: {}",
                                                  _option.to_string(), e.what());
    } else {
      AutoPasLog(WARN, "EnergySensor::init(): Energy measurement unavailable ({}): {}", _option.to_string(), e.what());
    }
    return false;
  }
#else
  if (required) {
    autopas::utils::ExceptionHandler::exception(
        "Energy tuning cannot be performed because AutoPas has been compiled with "
        "AUTOPAS_ENABLE_ENERGY_MEASUREMENTS=OFF.");
  }
  return false;
#endif
}

bool EnergySensor::isInitialized() const {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  return _sensor != nullptr;
#else
  return false;
#endif
}

bool EnergySensor::poll() {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return false;
  }
  std::ignore = _sensor->Read();
  return true;
#else
  return false;
#endif
}

bool EnergySensor::startMeasurement() {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return false;
  }
  _start = _sensor->Read();
  return true;
#else
  return false;
#endif
}

const EnergySensorOption EnergySensor::getOption() const { return _option; }

bool EnergySensor::endMeasurement() {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return false;
  }
  _end = _sensor->Read();
  return true;
#else
  return false;
#endif
}

double EnergySensor::getJoules() const {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return -1;
  }
  return _sensor->joules(_start, _end);
#else
  return -1;
#endif
}

double EnergySensor::getWatts() const {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return -1;
  }
  return _sensor->watts(_start, _end);
#else
  return -1;
#endif
}

double EnergySensor::getEnergyDeltaT() const {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return -1;
  }
  return _sensor->seconds(_start, _end);
#else
  return -1;
#endif
}

long EnergySensor::getNanoJoules() const {
#ifdef AUTOPAS_ENABLE_ENERGY_MEASUREMENTS
  if (not _sensor) {
    return -1;
  }
  return static_cast<long>(_sensor->joules(_start, _end) * 1e9);
#else
  return -1;
#endif
}
}  // namespace autopas::utils