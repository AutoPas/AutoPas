/**
 * @file ScenarioChangeTriggerInfo.h
 * @author Hannes Neubauer
 * @date 26.12.2026
 */

#pragma once

#include <string>

namespace autopas {

/**
 * Helper struct encapsulating the settings of the scenario change trigger, see ScenarioChangeTrigger.
 */
struct ScenarioChangeTriggerInfo {
  /**
   * Distance measure, e.g. VOLSIM or MSE. Empty: no trigger, AutoPas tunes at every multiple of the tuning interval.
   */
  std::string distance{};
  /**
   * A preset name (aggressive, medium, conservative, minimal) or a JSON object bin size -> lambda.
   */
  std::string thresholds{};
  /**
   * Model.pth for trained models, statistics file for LIVEINFO/DT, unused for MSE/CORR. Empty: the default file in
   * siameseNetwork/models/.
   */
  std::string modelFile{};
};

}  // namespace autopas