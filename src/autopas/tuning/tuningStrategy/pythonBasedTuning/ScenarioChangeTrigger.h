/**
 * @file ScenarioChangeTrigger.h
 * @author Hannes Neubauer
 * @date 25.12.2026
 */

#pragma once

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
#include <pybind11/embed.h>
#endif

#include <memory>
#include <string>

#include "autopas/tuning/TuningPhaseGateInterface.h"
#include "autopas/tuning/tuningStrategy/LiveInfo.h"
#include "autopas/utils/PythonInterpreter.h"

namespace autopas {

/**
 * @class ScenarioChangeTrigger
 *
 * This class decides at every scheduled tuning phase whether AutoPas actually tunes: only if the distance between the
 * state of the last tuning phase (the reference) and the current state exceeds a threshold lambda. The state is
 * LiveInfo's density grid or LiveInfo statistics. The distance and the decision are computed by the Python class
 * ScenarioChangeTrigger in siameseNetwork/scenario_change.py. This class only passes LiveInfo to it and returns the
 * result. It is a condition which must be met in front of a tuning phase to actually start tuning, not a tuning
 * strategy. If the condition is met, the tuning phase runs with the configured tuning strategy.
 *
 * @note This requires the CMake variable AUTOPAS_ENABLE_PYTHON_BASED_TUNING set to ON (the switch for all Python code
 * in AutoPas, shared with PythonBasedTuning).
 */
// Same as in PythonBasedTuning.h:
// pybind11 declares its types with hidden visibility. A class with a pybind11 member must be hidden too, otherwise GCC
// warns (-Wattributes). As AutoPas is a static-only library, and no parent project needs this class.
class __attribute__((visibility("hidden"))) ScenarioChangeTrigger : public TuningPhaseGateInterface {
 public:
  /**
   * Constructor.
   * @param distance Distance measure, one of the names in scenario_change.py (e.g. VOLSIM, MSE, LIVEINFO)
   * @param thresholds A preset name (aggressive, medium, conservative, minimal) or a JSON object bin size -> threshold
   * lambda (e.g. {"8": 0.3, "16": 0.25, "32": 0.22, "64": 0.2}).
   * @param modelFileName Model.pth for trained models, statistics file for LIVEINFO/DT, unused for MSE/CORR. Empty: the
   * default file in siameseNetwork/models/.
   */
  ScenarioChangeTrigger(const std::string &distance, const std::string &thresholds, const std::string &modelFileName);

  /**
   * Asks the Python trigger whether AutoPas should tune at this scheduled tuning phase. The first call always returns
   * true and its state becomes the reference.
   * @param iteration Current iteration, only used for logging.
   * @param liveInfo LiveInfo gathered in this iteration, including the density grid. scenario_change.py uses the grid
   * or the statistics, depending on the distance.
   * @param forced True at a forced retune. No distance is computed then, the current state only becomes the reference.
   * @return True if the scenario changed enough to tune, or if the retune is forced.
   */
  bool shouldTune(size_t iteration, const LiveInfo &liveInfo, bool forced) override;

 private:
  // kept from PythonBasedTuning.h
  /**
   * Keeps the embedded Python interpreter alive while this object exists. Shared with PythonBasedTuning through
   * PythonInterpreter::getSharedInterpreter(), since pybind11 permits only one interpreter per process.
   *
   * Keep this declaration before all `pybind11::object`s, so that they are destroyed before the interpreter is
   * released.
   */
  std::shared_ptr<utils::PythonInterpreter> _pythonInterpreter;

#ifdef AUTOPAS_ENABLE_PYTHON_BASED_TUNING
  /**
   * The Python ScenarioChangeTrigger object which we call .should_tune() on. Must be created and destroyed whilst
   * there is a live python interpreter.
   */
  pybind11::object _scenarioChangeTriggerPyObj;
#endif
};

}  // namespace autopas
