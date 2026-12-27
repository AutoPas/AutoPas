/**
 * @file TuningPhaseGateInterface.h
 * @author Hannes Neubauer
 * @date 25.12.2026
 */

#pragma once

#include <cstddef>

#include "autopas/tuning/tuningStrategy/LiveInfo.h"

namespace autopas {

/**
 * Interface for a gate in front of every scheduled tuning phase (every multiple of the tuning interval). The
 * TuningManager calls the gate once per scheduled tuning phase, and the phase only starts if the gate returns true.
 * The gate is also called at a forced retune, so that it knows the state AutoPas tunes for, but then the phase starts
 * regardless of the answer.
 *
 * Unlike a tuning strategy, a gate does not change which configurations are tested, only whether a tuning phase
 * happens. Implementation: ScenarioChangeTrigger.
 */
class TuningPhaseGateInterface {
 public:
  /**
   * Virtual destructor, so that implementations are destroyed correctly through a pointer to this interface.
   */
  virtual ~TuningPhaseGateInterface() = default;

  /**
   * Decides whether the tuning phase in this iteration starts.
   * @param iteration Current iteration.
   * @param liveInfo LiveInfo gathered in this iteration.
   * @param forced True at a forced retune. AutoPas then tunes in any case. The gate does not have to decide,
   * it only keeps the current state as its new reference.
   * @return True, if AutoPas should tune.
   */
  virtual bool shouldTune(size_t iteration, const LiveInfo &liveInfo, bool forced) = 0;
};

}  // namespace autopas