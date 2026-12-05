/**
 * @file FPBRebuildDecider.h
 * @author Manish Mishra
 * @date 25.11.2026
 */

#pragma once

#include <cmath>
#include <limits>

#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/fastParticlesBufferRebuild/RebuildTimeEstimator.h"
#include "autopas/utils/fastParticlesBufferRebuild/RemainderTimeEstimator.h"

namespace autopas::utils::fastParticlesBufferRebuild {

/**
 * Includes all methods and variables needed to make a rebuild decision by minimizing
 * the sum of rebuild and remainder traversal times over the simulation time.
 */
class FPBRebuildDecider {
 public:
  /**
   * Default constructor.
   */
  FPBRebuildDecider() : _rebuildTimeEstimator(), _remainderTimeEstimator(){};

  /**
   * Returns the estimated rebuild time based on the current samples.
   * @return _rebuildTimeEstimate
   */
  [[nodiscard]] double getRebuildTimeEstimate() const { return _rebuildTimeEstimate; }

  /**
   * Returns the estimated remainder traversal time based on the current samples.
   * @return _remainderTimeEstimate
   */
  [[nodiscard]] double getRemainderTimeEstimate() const { return _remainderTimeEstimate; }

  /**
   * Returns the estimated number of particles in buffer in the next iteration based on the current samples.
   * @return _numParticlesBufferEstimate
   */
  [[nodiscard]] size_t getBufferSizeEstimate() const { return _numParticlesBufferEstimate; }

  /**
   * Called after a neighbor list rebuild to reset remainder traversal estimator state and
   * register the latest rebuild time.
   *
   * @param rebuildTime Measured remainder traversal time
   */
  void afterRebuild(const long rebuildTime) {
    _rebuildTimeEstimator.addNewPoint(rebuildTime);
    _remainderTimeEstimator.reset();
    _remainderTimeEstimate = 0;
  }

  /**
   * Called whenever autotuner changes the algorithmic configuration to ensure that rebuild estimate is accurate for the
   * currently used algorithmic configuration.
   */
  void afterConfigurationChange() {
    _rebuildTimeEstimator.reset();
    _rebuildTimeEstimate = std::numeric_limits<double>::quiet_NaN();
  }

  /**
   * The function is called after the remainder traversal has been called for all the functors, i.e. at the start of
   * next iteration in updateContainer(). It adds a new data point to the remainder traversal time predictor.
   *
   * Additionally, tracks the increase in the number of particles in the buffer due to other mechanisms (e.g. periodic/
   * MPI boundaries, domain resizing, etc.) to support future buffer size estimation.
   *
   * @param remainderTraversalTime Measured total remainder traversal time (over all computeInteraction calls, e.g.
   * 2B+3B)
   * @param numParticlesBuffer     Current number of particles in the particle buffer
   */
  void afterRemainderTraversal(const long remainderTraversalTime, const size_t numParticlesBuffer) {
    // If buffer size increases, we update the _lastBufferIncrease, else we keep using the previous value for
    // predicting increase in buffer particles between updateContainer() and computeInteraction() calls.
    _lastBufferIncrease = numParticlesBuffer > _bufferSizeAfterFastAdd ? numParticlesBuffer - _bufferSizeAfterFastAdd
                                                                       : _lastBufferIncrease;
    _remainderTimeEstimator.addNewPoint(static_cast<long>(numParticlesBuffer), remainderTraversalTime);
  }

  /**
   * Updates the estimated number of particles in the buffer for the next iteration based on the current number of
   * particles and the increase in number of particles in the buffer from the last iteration.
   * This is called after adding the fast particles to the buffer.
   * @param currentNumParticlesBuffer Current number of particles in the particle buffer
   */
  void updateBufferEstimate(const long currentNumParticlesBuffer) {
    _bufferSizeAfterFastAdd = currentNumParticlesBuffer;
    _numParticlesBufferEstimate = _bufferSizeAfterFastAdd + _lastBufferIncrease;
  }

  /**
   * Determines whether the particle buffer has grown large enough such that
   * performing a rebuild is more advantageous than executing another remainder traversal.
   *
   * @param itersSinceRebuild iteration since the last rebuild.
   * @return True if a dynamic rebuild should be triggered due to particle buffer fullness.
   */
  bool requiresRebuild(const unsigned int itersSinceRebuild) {
    bool doDynamicRebuild{false};
    const auto valueRebuild = _rebuildTimeEstimator.predict();

    const auto valueRemainder = _remainderTimeEstimator.predict(static_cast<long>(_numParticlesBufferEstimate));

    // for logging and testing
    _rebuildTimeEstimate = valueRebuild;
    _remainderTimeEstimate = valueRemainder;

    if (std::isnan(valueRebuild)) {
      throw autopas::utils::ExceptionHandler::AutoPasException("No rebuild sample is available.");
    }

    if (valueRemainder > 0) {
      // The rebuild criteria is derived in the paper "To be updated".
      const double remainderIncline = (valueRemainder * itersSinceRebuild -
                                       static_cast<double>(_remainderTimeEstimator.getSumRemainderTraversalTime()));
      if (remainderIncline >= valueRebuild) {
        doDynamicRebuild = true;
      }
    }
    return doDynamicRebuild;
  }

 private:
  /**
   * Handles storing past rebuild times samples and predicting next rebuild time based on simple arithmetic mean of the
   * collected samples.
   */
  RebuildTimeEstimator _rebuildTimeEstimator;

  /**
   * Stores (numParticlesBuffer, remainderTraversalTime) pairs for each iteration.
   * Sample pairs are only added if numParticlesBuffer is larger than in the previous sample.
   * Used to predict the remainder traversal time, assuming a local linear relationship between the particle buffer size
   * (predictor) and the remainder traversal time (response). We also keep a sum of all the remainderTraversalTime as
   * this is needed while making the rebuild decision.
   */
  RemainderTimeEstimator _remainderTimeEstimator;

  /// Number of particles in the particle buffer after the fast particles have been added.
  size_t _bufferSizeAfterFastAdd{0};

  /**
   * Stores the number of particles added to the buffer during an iteration,
   * due to migrating particles, for estimating the particle buffer filling for the next iteration.
   */
  size_t _lastBufferIncrease{0};

  /**
   * Estimated number of particles for the particle buffer based on the last increases
   * and the number of particles in the buffer after fast particles have been added.
   */
  size_t _numParticlesBufferEstimate{0};

  /**
   * Stores the estimated rebuild time for logging.
   */
  double _rebuildTimeEstimate{std::numeric_limits<double>::quiet_NaN()};

  /**
   * Stores the estimated remainder traversal time for logging.
   */
  double _remainderTimeEstimate{0.};
};
}  // namespace autopas::utils::fastParticlesBufferRebuild
