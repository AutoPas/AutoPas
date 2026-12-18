/**
 * @file PythonBasedTuning.cpp
 * @author Abdulkadir Pazar
 * @date 20.06.24
 */

#include "PythonBasedTuning.h"

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
#include <pybind11/embed.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <nlohmann/json.hpp>
#include <optional>
#include <set>
#include <sstream>
#endif

#include "autopas/utils/ArrayUtils.h"
#include "autopas/utils/ExceptionHandler.h"

namespace autopas {

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
namespace py = pybind11;
#endif

PythonBasedTuning::PythonBasedTuning(const std::string &modelFileName, InteractionTypeOption interactionType)
    : _modelFileName(modelFileName), _interactionType(interactionType) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  _pythonInterpreter = utils::PythonInterpreter::getSharedInterpreter();
  // Only a thread holding Python's global interpreter lock (GIL) may use Python. A parent project may run its
  // interpreter with the GIL released, so take it for all Python calls. See
  // https://pybind11.readthedocs.io/en/stable/advanced/misc.html#global-interpreter-lock-gil
  py::gil_scoped_acquire gil;
  try {
    // Put the script directory first on Python's path, so that its predict.py is found before any other module of that
    // name. Several PythonBasedTuning objects share the interpreter, so add it only if it is not already first.
    const py::str scriptDirectory(std::string(AUTOPAS_SOURCE_DIR) +
                                  "/src/autopas/tuning/tuningStrategy/pythonBasedTuning/randomForest");
    py::list sysPath = py::module::import("sys").attr("path");
    if (sysPath.empty() or not scriptDirectory.equal(py::object(sysPath[0]))) {
      sysPath.insert(0, scriptDirectory);
    }

    // Import the Python module and retrieve the 'load_model_and_encoder' and 'predict' functions
    py::module predictModule = py::module::import("predict");

    // Initialize the python object.
    _pythonBasedTuningPyObj = predictModule.attr("PythonBasedTuning")(_modelFileName, _interactionType.to_string());

    // The model must predict exactly the components that configurations consist of. Otherwise, it was trained before a
    // component was added, removed, or renamed.
    const auto modelComponentsList = _pythonBasedTuningPyObj.attr("config_columns").cast<std::vector<std::string>>();
    const std::set<std::string> modelComponents(modelComponentsList.begin(), modelComponentsList.end());
    std::set<std::string> configComponents;
    std::istringstream configHeader(Configuration().getCSVHeader());
    for (std::string component; std::getline(configHeader, component, ',');) {
      configComponents.insert(component);
    }
    if (modelComponents != configComponents) {
      utils::ExceptionHandler::exception(
          "The model {} predicts the configuration components {}, but AutoPas configurations consist of {}. Retrain "
          "the model with the current train.py.",
          _modelFileName, utils::ArrayUtils::to_string(modelComponents),
          utils::ArrayUtils::to_string(configComponents));
    }

  } catch (const py::error_already_set &e) {
    utils::ExceptionHandler::exception("Failed to initialize Python environment: {}", e.what());
  }
#else
  utils::ExceptionHandler::exception(
      "PythonBasedTuning constructed but AUTOPAS_ENABLE_PYTHON_BASED_TUNING=OFF! "
      "Set this CMake variable to ON to use this tuning strategy.");
#endif
}

PythonBasedTuning::~PythonBasedTuning() {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  // Releasing the Python object is a Python call, so it needs the GIL too.
  py::gil_scoped_acquire gil;
  _pythonBasedTuningPyObj = py::object();
#endif
}

bool PythonBasedTuning::needsLiveInfo() const { return true; }

void PythonBasedTuning::receiveLiveInfo(const LiveInfo &info) {
  _currentLiveInfo.clear();
  for (const auto &infoEntry : info.get()) {
    const auto &name = infoEntry.first;
    const auto &entry = infoEntry.second;
    std::visit(
        [&](auto value) {
          if constexpr (std::is_arithmetic_v<decltype(value)>) {
            _currentLiveInfo[name] = value;
          }
        },
        entry);
  }
}

bool PythonBasedTuning::reset(size_t iteration, size_t tuningPhase, std::vector<Configuration> &configQueue,
                              const EvidenceCollection &evidenceCollection) {
  _tuningPhase = tuningPhase;
  _fallbackQueue = configQueue;
  std::string configPrediction = getPredictionFromPython();
  updateConfigQueue(configQueue, configPrediction);
  return true;
}

bool PythonBasedTuning::optimizeSuggestions(std::vector<Configuration> &configQueue,
                                            const EvidenceCollection &evidenceCollection) {
  // If all the predicted configurations were rejected before any was trialled, e.g. because none are applicable, we
  // cannot determine an optimum and would throw an exception. So test the configurations that the queue held before the
  // prediction instead.
  if (configQueue.empty() and evidenceCollection.empty(_tuningPhase)) {
    AutoPasLog(WARN, "All predicted configurations were rejected, testing the configuration queue without prediction.");
    configQueue = _fallbackQueue;
  }
  return true;
}

void PythonBasedTuning::rejectConfiguration(const Configuration &configuration, bool /*indefinitely*/) {
  std::erase(_fallbackQueue, configuration);
}

TuningStrategyOption PythonBasedTuning::getOptionType() const { return TuningStrategyOption::pythonBasedTuning; }

std::string PythonBasedTuning::getPredictionFromPython() {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  py::gil_scoped_acquire gil;
  try {
#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_TRACE
    utils::Timer pythonPredictionTimer;
    pythonPredictionTimer.start();
#endif
    // Convert live info to JSON string
    const nlohmann::json liveInfoJson = _currentLiveInfo;
    // Call the Python function and get the result
    const py::object result = _pythonBasedTuningPyObj.attr("predict")(liveInfoJson.dump());
#if SPDLOG_ACTIVE_LEVEL <= SPDLOG_LEVEL_TRACE
    pythonPredictionTimer.stop();
    AutoPasLog(TRACE, "Python prediction took {} ms.", pythonPredictionTimer.getTotalTime());
#endif
    return result.cast<std::string>();

  } catch (const py::error_already_set &e) {
    utils::ExceptionHandler::exception("Error during Python function call: {}", e.what());
    return {};
  }
#else
  return {};
#endif
}

void PythonBasedTuning::updateConfigQueue(std::vector<Configuration> &configQueue, const std::string &prediction) {
#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  nlohmann::json predictionJson;
  try {
    predictionJson = nlohmann::json::parse(prediction);
  } catch (const nlohmann::json::exception &e) {
    AutoPasLog(ERROR, "Error parsing prediction: {}", e.what());
    return;
  }
  if (not predictionJson.is_array()) {
    utils::ExceptionHandler::exception(
        "The prediction must be a JSON list of configurations, most promising first, but is: {}", prediction);
  }
  if (predictionJson.empty()) {
    AutoPasLog(WARN, "The model predicted no configuration, leaving the configuration queue unchanged.");
    return;
  }

  std::vector<Configuration> predictedConfigs;
  for (const auto &configJson : predictionJson) {
    Configuration config;
    try {
      std::stringstream configStream;
      std::istringstream configHeader(Configuration().getCSVHeader());
      for (std::string component; std::getline(configHeader, component, ',');) {
        configStream << component << ": " << configJson.at(component).get<std::string>() << " , ";
      }
      configStream >> config;
    } catch (const std::exception &e) {
      AutoPasLog(WARN, "Dropping the predicted configuration {}, which cannot be parsed: {}", configJson.dump(),
                 e.what());
      continue;
    }
    // Only test configurations that the queue allows, e.g. ones in the search space that were not rejected.
    // The model predicts the cell size factors of its training data, which could differ. We treat these very leniently,
    // and simply map it to the config in the queue that otherwise matches with the closest CSF. For "closest", we use
    // a log scale.
    std::optional<Configuration> nearestQueuedConfig;
    double nearestCsfDistance = std::numeric_limits<double>::max();
    for (const auto &queuedConfig : configQueue) {
      // Skip queued configs that differ in any component other than the CSF.
      auto configWithQueuedCsf = config;
      configWithQueuedCsf.cellSizeFactor = queuedConfig.cellSizeFactor;
      if (configWithQueuedCsf != queuedConfig) {
        continue;
      }
      const double csfDistance = std::abs(std::log(queuedConfig.cellSizeFactor / config.cellSizeFactor));
      if (csfDistance < nearestCsfDistance) {
        nearestQueuedConfig = queuedConfig;
        nearestCsfDistance = csfDistance;
      }
    }
    // Several predictions can have the same nearest configuration, which only needs to be tested once.
    if (nearestQueuedConfig and std::ranges::find(predictedConfigs, *nearestQueuedConfig) == predictedConfigs.end()) {
      predictedConfigs.push_back(*nearestQueuedConfig);
    }
  }
  if (predictedConfigs.empty()) {
    AutoPasLog(WARN, "None of the predicted configurations are in the configuration queue, leaving it unchanged.");
    return;
  }

  // The queue is tested from the back, so the most promising configuration goes last.
  configQueue.assign(predictedConfigs.rbegin(), predictedConfigs.rend());
#endif
}

}  // namespace autopas
