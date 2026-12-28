/**
 * @file RebuildTimeEstimator.h
 * @author Manish Mishra
 * @date 25.11.2026
 */

#pragma once

#include <algorithm>
#include <cstddef>
#include <vector>

#include "autopas/utils/ExceptionHandler.h"

namespace autopas::utils::fastParticlesBufferRebuild {

/**
 * @brief Base class for estimating the rebuild time for dynamic rebuilding with fast particles buffer.
 * The class maintains a ring buffer of the last five rebuild time samples and provides methods to add new samples and
 * predict the rebuild time based on the current samples.
 */
class RebuildTimeEstimator {
 public:
  /**
   * Default constructor.
   */
  RebuildTimeEstimator() { _rebuildTimes.assign(_numMaxSamples, 0); };

  /**
   * Adds a new rebuild time sample to the manager.
   * @param rebuildTime The rebuild time sample to add.
   */
  void addNewPoint(long const rebuildTime) {
    _rebuildTimesSum -= _rebuildTimes[_currentIndex];
    _rebuildTimes[_currentIndex] = rebuildTime;

    if (rebuildTime > std::numeric_limits<long>::max() - _rebuildTimesSum) {
      throw autopas::utils::ExceptionHandler::AutoPasException("Overflow detected in rebuild time manager.");
    }
    _rebuildTimesSum += rebuildTime;

    _currentIndex = (_currentIndex + 1) % _numMaxSamples;
    _numSamples++;
  }

  /**
   * Predicts the rebuild time based on the current samples.
   * @return The predicted rebuild time.
   */
  double predict() {
    if (_numSamples == 0) {
      throw autopas::utils::ExceptionHandler::AutoPasException("No rebuild samples available for prediction.");
    }
    auto rebuildEstimate =
        static_cast<double>(_rebuildTimesSum) / static_cast<double>(std::min(_numMaxSamples, _numSamples));
    return rebuildEstimate;
  }

  /**
   * Resets the manager to the empty state.
   */
  void reset() {
    _rebuildTimes.assign(_numMaxSamples, 0);
    _currentIndex = 0;
    _numSamples = 0;
    _rebuildTimesSum = 0;
  }

 private:
  /**
   * Stores up to last five samples of the rebuild times.
   */
  std::vector<long> _rebuildTimes;

  /**
   * Stores the sum of the current samples of the rebuild times.
   */
  long _rebuildTimesSum{0};

  /**
   * Stores the current number of samples in the _rebuildTimes vector.
   */
  size_t _numSamples{0};

  /**
   * Stores the current index in the _rebuildTimes vector where the next sample will be added.
   */
  size_t _currentIndex{0};

  /**
   * Stores the maximum number of samples in the _rebuildTimes vector.
   * The value is set to 5 to ensure that the estimate is reliable and reflects the current state of the simulation and
   * is not overly influenced by older samples. The magic number 5 was chosen by trial and error with different number
   * of samples.
   */
  static constexpr size_t _numMaxSamples{5};
};
}  // namespace autopas::utils::fastParticlesBufferRebuild