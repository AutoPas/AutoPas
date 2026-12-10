/**
 * @file RemainderTimeEstimator.h
 * @author Manish Mishra
 * @date 25.11.2026
 */

#pragma once

#include <limits>
#include <utility>
#include <vector>

#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/Math.h"

namespace autopas::utils::fastParticlesBufferRebuild {

/**
 * @brief Base class for estimating the remainder traversal time for dynamic rebuilding with fast particles buffer.
 * It maintains a sum of all remainder traversal times since the last rebuild. It also stores samples of
 * (numBufferParticles, remainderTraversalTime), provides methods to add new samples and use the samples to predict
 * remainderTraversalTime in current iteration using linear regression.
 */
class RemainderTimeEstimator {
 public:
  /**
   * Default constructor.
   */
  RemainderTimeEstimator() {
    _numParticlesInBuffer.reserve(_maxSamples);
    _remainderTraversalTime.reserve(_maxSamples);
  };

  /**
   * Maintains a ring buffer over distinct _numParticlesInBuffer values.
   * When the buffer is full and a new (larger) numParticleBuffer value is added, the oldest sample is removed.
   * The accumulated _sumRemainderTraversalTime is not treated as a ring buffer.
   * @param numParticleBuffer The number of particles in the buffer for which the remainder traversal time was measured.
   * @param remainderTraversalTime The measured remainder traversal time for the given numParticleBuffer.
   */
  void addNewPoint(const long numParticleBuffer, const long remainderTraversalTime) {
    if (remainderTraversalTime > std::numeric_limits<long>::max() - _sumRemainderTraversalTime) {
      throw autopas::utils::ExceptionHandler::AutoPasException(
          "Overflow detected in remainder traversal time manager.");
    }
    _sumRemainderTraversalTime += remainderTraversalTime;

    // We include the new sample for linear regression if numParticleBuffer (x-value) is more than previous samples.
    // This is not a strict requirement but helps improve the quality of linear fit.
    if (_currentMaxNumParticlesInBuffer < numParticleBuffer) {
      _currentMaxNumParticlesInBuffer = numParticleBuffer;
      if (_numDifferentXConsidered < _maxSamples) {
        _numParticlesInBuffer.push_back(numParticleBuffer);
        _remainderTraversalTime.push_back(remainderTraversalTime);
        _numDifferentXConsidered++;
      } else {
        _numParticlesInBuffer[_currentIndex] = numParticleBuffer;
        _remainderTraversalTime[_currentIndex] = remainderTraversalTime;
        _currentIndex = (_currentIndex + 1) % _maxSamples;
      }
    }
  }

  /**
   * @return _sumRemainderTraversalTime, the sum of all remainder traversal times.
   */
  [[nodiscard]] long getSumRemainderTraversalTime() const { return _sumRemainderTraversalTime; }

  /**
   * Resets the manager to the empty state.
   */
  void reset() {
    _numParticlesInBuffer.clear();
    _remainderTraversalTime.clear();
    _currentIndex = 0;
    _numDifferentXConsidered = 0;
    _sumRemainderTraversalTime = 0;
    _currentMaxNumParticlesInBuffer = std::numeric_limits<long>::min();
  }

  /**
   * Predict the next remainder traversal time based on the current samples of the number of particles in the buffer and
   * their corresponding remainder traversal times.
   * @param numParticlesInBuffer The number of particles in the buffer for which the remainder traversal time should be
   * predicted.
   * @return The predicted remainder traversal time for the given numParticlesInBuffer.
   */
  [[nodiscard]] double predict(const long numParticlesInBuffer) const {
    // If we only have one sample point for (numParticlesInBuffer, remainderTraversalTime), prediction is not yet
    // possible, so we return 0. This ensures that simulation will proceed to next iteration without rebuilding and
    // collect another sample point as the buffer interaction cost is 0.
    if (_numDifferentXConsidered < _minSamples) {
      return 0;
    }
    std::pair<double, double> linRegCoeffs;
    linRegCoeffs = utils::Math::simpleLeastSquares(_numParticlesInBuffer, _remainderTraversalTime);
    auto prediction = linRegCoeffs.first + linRegCoeffs.second * static_cast<double>(numParticlesInBuffer);

    // In case of samples where numParticlesInBuffer (X-values) don't change a lot, and _remainderTraversalTime
    // (Y-values) show a slight decreasing trend due to noisy measurement, a slight negative remainder traversal time
    // prediction for the next step is possible. In this case, we simply return 0.
    return prediction < 0 ? 0 : prediction;
  }

 private:
  /**
   * Vector storing the current samples of the number of particles in the buffer for past iterations.
   * These are used for the linear regression to predict the remainder traversal time in the next iteration.
   */
  std::vector<long> _numParticlesInBuffer;

  /**
   * Vector storing the current samples of the remainder traversal time for past iterations.
   * These are used for the linear regression to predict the remainder traversal time in the next iteration.
   */
  std::vector<long> _remainderTraversalTime;

  /**
   * Stores the current index where the next sample will be added in the _numParticlesInBuffer and
   * _remainderTraversalTime vectors.
   */
  size_t _currentIndex{0};

  /**
   * Minimum number of samples needed to make a prediction.
   * Set to 2 as a linear regression requires at least two points to define a line.
   */
  static constexpr size_t _minSamples{2};

  /**
   * Maximum number of samples considered to make a prediction.
   * Set to 5 based on trials with different numbers of samples to ensure that the estimate is reliable while keeping
   * computation time low.
   */
  static constexpr size_t _maxSamples{5};

  /**
   * Counter to keep track of different number of buffer particles considered for prediction.
   */
  size_t _numDifferentXConsidered{0};

  /**
   * To keep a running sum of the remainder traversal times for all the iterations, including where the particle buffer
   * size is zero.
   */
  long _sumRemainderTraversalTime{0};

  /**
   * Used to track the largest _numParticlesInBuffer seen so far.
   * To ensure that incoming _numParticlesInBuffer values are non-decreasing.
   */
  long _currentMaxNumParticlesInBuffer{std::numeric_limits<long>::min()};
};
}  // namespace autopas::utils::fastParticlesBufferRebuild