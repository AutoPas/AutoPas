/**
 * @file ScenarioChangeTrigger.cpp
 * @author Hannes Neubauer
 * @date 25.12.2026
 */

#include "ScenarioChangeTrigger.h"

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
#include <pybind11/embed.h>
#include <pybind11/stl.h>

#include <nlohmann/json.hpp>
#endif

#include <map>
#include <type_traits>
#include <variant>

#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/Timer.h"
#include "autopas/utils/logging/Logger.h"

namespace autopas {

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
namespace py = pybind11;
#endif

// Constructor: as in PythonBasedTuning.cpp, with the module scenario_change and the class ScenarioChangeTrigger.
ScenarioChangeTrigger::ScenarioChangeTrigger(const std::string &distance, const std::string &thresholds,
                                             const std::string &modelFileName) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  _pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  try {
    // Add the script directory to Python's path
    py::module::import("sys").attr("path").attr("append")(
        std::string(AUTOPAS_SOURCE_DIR) + "/src/autopas/tuning/tuningStrategy/pythonBasedTuning/siameseNetwork");

    // Import the Python module.
    py::module scenarioChangeModule = py::module::import("scenario_change");

    // Initialize the python object. It loads the distance and the thresholds once.
    _scenarioChangeTriggerPyObj =
        scenarioChangeModule.attr("ScenarioChangeTrigger")(distance, thresholds, modelFileName);
  } catch (const py::error_already_set &e) {
    utils::ExceptionHandler::exception(
        "Failed to initialize the Python environment needed for the scenario change trigger: {}", e.what());
  }
#else
  utils::ExceptionHandler::exception(
      "ScenarioChangeTrigger constructed but AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF! "
      "Set this CMake variable to ON to use the scenario change trigger.");
#endif
}

bool ScenarioChangeTrigger::shouldTune(size_t iteration, const LiveInfo &liveInfo, bool forced) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  const auto &densityGrid = liveInfo.getDensityGrid();
  if (densityGrid.empty()) {
    utils::ExceptionHandler::exception(
        "The LiveInfo of iteration {} has no density grid. The scenario change trigger needs LiveInfo at every "
        "scheduled tuning phase.",
        iteration);
  }

  // Only the numeric LiveInfo entries, as in PythonBasedTuning::receiveLiveInfo.
  std::map<std::string, double> liveInfoValues;
  for (const auto &infoEntry : liveInfo.get()) {
    const auto &name = infoEntry.first;
    const auto &entry = infoEntry.second;
    std::visit(
        [&](auto value) {
          if constexpr (std::is_arithmetic_v<decltype(value)>) {
            liveInfoValues[name] = value;
          }
        },
        entry);
  }

  try {
#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_TRACE
    utils::Timer pythonTimer;
    pythonTimer.start();
#endif
    // Convert live info to JSON string
    const nlohmann::json liveInfoJson = liveInfoValues;
    // pybind11/stl.h converts the grid (std::vector<size_t>) to a Python list.
    const py::object result =
        _scenarioChangeTriggerPyObj.attr("should_tune")(iteration, liveInfoJson.dump(), densityGrid, forced);
#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_TRACE
    pythonTimer.stop();
    AutoPasLog(TRACE, "Python scenario change decision took {} ms.", pythonTimer.getTotalTime() / 1e6);
#endif

    // Answer of should_tune: {"iteration", "tune", "distance" (null at the first call or if forced), "bins"}
    const auto answer = nlohmann::json::parse(result.cast<std::string>());
    const bool tune = answer.at("tune").get<bool>();
    AutoPasLog(DEBUG, "Scenario change trigger at iteration {}: distance {}, bin size {}, tune {}", iteration,
               answer.at("distance").dump(), answer.at("bins").get<int>(), tune);
    return tune;

  } catch (const py::error_already_set &e) {
    utils::ExceptionHandler::exception("Error during the Python call of the scenario change trigger: {}", e.what());
  } catch (const nlohmann::json::exception &e) {
    utils::ExceptionHandler::exception("Cannot read the answer of the scenario change trigger: {}", e.what());
  }
#endif
  // Without Python (the constructor already failed) or after an error: tune, as without the trigger
  return true;
}

}  // namespace autopas
