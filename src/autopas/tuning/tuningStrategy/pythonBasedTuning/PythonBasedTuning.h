/**
 * @file PythonBasedTuning.h
 * @author Abdulkadir Pazar
 * @date 20.06.24
 */

#pragma once

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
#include <pybind11/embed.h>
#endif

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "autopas/tuning/Configuration.h"
#include "autopas/tuning/tuningStrategy/TuningStrategyInterface.h"
#include "autopas/utils/PythonInterpreter.h"

namespace autopas {

/**
 * @class PythonBasedTuning
 *
 * This class uses a model written in Python to predict the best configurations based on the current live information.
 * The Python script randomForest/predict.py is used to load the model and make predictions. It provides a random forest
 * model, trained with randomForest/train.py using the Python scikit-learn library. For how to use a different model,
 * see docs/userdoc/PythonBasedMachineLearningTuning.md.
 *
 * The predicted configurations that are in the configuration queue are all tested in the tuning phase, most promising
 * first. predict.py returns up to NUM_PREDICTIONS of them. If the model predicts none that are in the queue, the
 * configuration queue is left unchanged.
 *
 * @note This tuning strategy requires the CMake variable AUTOPAS_ENABLE_PYTHON_BASED_TUNING set to ON
 */
// pybind11 declares its types with hidden visibility. A class with a pybind11 member must be hidden too, otherwise GCC
// warns (-Wattributes). As AutoPas is a static-only library, and no parent project needs this class, there are no
// downsides of this.
class __attribute__((visibility("hidden"))) PythonBasedTuning : public TuningStrategyInterface {
 public:
  /**
   * Constructor of PythonBasedTuning.
   * @param modelFileName Name of the file containing the models.
   * @param interactionType The interaction type (used to select the appropriate pairwise/triwise model).
   */
  PythonBasedTuning(const std::string &modelFileName, InteractionTypeOption interactionType);

  ~PythonBasedTuning() override;

  /**
   * Copy constructor, deleted. Tuning strategies are owned through std::unique_ptr, so they are never copied.
   */
  PythonBasedTuning(const PythonBasedTuning &other) = delete;

  /**
   * Copy assignment operator, deleted. Tuning strategies are owned through std::unique_ptr, so they are never copied.
   * @return Reference to this.
   */
  PythonBasedTuning &operator=(const PythonBasedTuning &other) = delete;

  /**
   * Move constructor, deleted. Tuning strategies are owned through std::unique_ptr, so they never move.
   */
  PythonBasedTuning(PythonBasedTuning &&other) = delete;

  /**
   * Move assignment operator, deleted. Tuning strategies are owned through std::unique_ptr, so they never move.
   * @return Reference to this.
   */
  PythonBasedTuning &operator=(PythonBasedTuning &&other) = delete;

  [[nodiscard]] bool needsLiveInfo() const override;
  void receiveLiveInfo(const LiveInfo &value) override;
  bool reset(size_t iteration, size_t tuningPhase, std::vector<Configuration> &configQueue,
             const EvidenceCollection &evidenceCollection) override;
  [[nodiscard]] TuningStrategyOption getOptionType() const override;

  bool optimizeSuggestions(std::vector<Configuration> &configQueue,
                           const EvidenceCollection &evidenceCollection) override;

  void rejectConfiguration(const Configuration &configuration, bool indefinitely) override;

 private:
  /**
   * Get the prediction from the Python script.
   * @return Prediction from the Python script.
   */
  std::string getPredictionFromPython();
  /**
   * Update the configuration queue based on the prediction. Predicted configurations that are not in the queue, apart
   * from their cell size factor, or that cannot be parsed are dropped.
   * @param configQueue Configuration queue to be updated.
   * @param prediction Prediction from the Python script: a JSON list of configurations, most promising first.
   */
  void updateConfigQueue(std::vector<Configuration> &configQueue, const std::string &prediction);

  /**
   * Live Information for the current iteration used to make predictions.
   */
  std::map<std::string, double> _currentLiveInfo;
  /**
   * Name of the file containing the model.
   */
  std::string _modelFileName;

  /**
   * The interaction type for which this tuning strategy predicts.
   */
  InteractionTypeOption _interactionType;

  /**
   * The current tuning phase.
   */
  size_t _tuningPhase{0};

  /**
   * The configuration queue before the prediction of the current tuning phase, without the configurations rejected
   * since. The queue falls back to it if all predicted configurations are rejected before any is tested.
   */
  std::vector<Configuration> _fallbackQueue;

  /**
   * Keeps the embedded Python interpreter alive while this object exists. All PythonBasedTuning instances (e.g.
   * separate pairwise/triwise tuners) share it through PythonInterpreter::getSharedInterpreter(), since pybind11
   * permits only one interpreter per process.
   *
   * Keep this declaration before all `pybind11::object`s, so that they are destroyed before the interpreter is
   * released.
   */
  std::shared_ptr<utils::PythonInterpreter> _pythonInterpreter;

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  /**
   * The actual python PythonBasedTuning object which we call .predict() on. Must be created and destroyed whilst
   * there is a live python interpreter.
   */
  pybind11::object _pythonBasedTuningPyObj;
#endif
};

}  // namespace autopas
