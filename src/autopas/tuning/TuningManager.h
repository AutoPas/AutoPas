/**
 * @file TuningManager.h
 * @author muehlhaeusser
 * @date 06.02.2026
 */

#pragma once

#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <tuple>
#include <unordered_map>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/InteractionTypeOption.h"
#include "autopas/tuning/AutoTuner.h"
#include "autopas/utils/WrapMPI.h"

namespace autopas {

/**
 * The TuningManager is responsible for coordinating the AutoTuner(s)
 * In the case of multiple AutoTuners it ensures that configurations are selected with the same container for all
 * tuners. Otherwise, neighbor lists would need to be rebuilt every time the interaction type (e.g. pairwise and
 * triwise) is switched.
 */
class TuningManager {
 public:
  /**
   * Constructor of the TuningManager.
   * @param autoTunerInfo to get the tuning interval and whether tuning phases are aligned across MPI ranks.
   * @param comm MPI communicator whose ranks align their tuning phases. Only used if
   * AutoTunerInfo::mpiAlignTuningPhases is set and the communicator has more than one rank.
   */
  explicit TuningManager(const AutoTunerInfo &autoTunerInfo, AutoPas_MPI_Comm comm = AUTOPAS_MPI_COMM_NULL);

  /**
   * Add an AutoTuner to the TuningManager, which will take over ownership.
   * @param interactionType
   * @param tuner A unique_ptr to the new tuner.
   */
  void addAutoTuner(std::unique_ptr<AutoTuner> tuner, InteractionTypeOption::Value interactionType);

  /**
   * This method is the backbone of the TuningManager. It handles tuning phases and orchestrates between all active
   * AutoTuners.
   * @param currentIteration Current LogicHandler iteration number.
   * @param info LiveInfo object to be passed to AutoTuners if relevant.
   * @return true, if at least one AutoTuner is still in tuning state.
   */
  bool tune(size_t currentIteration, const LiveInfo &info);

  /**
   * Add performance metrics for the currently active configuration.
   * @param sampleRebuild Measurement for the rebuild step.
   * @param sampleTraverseParticles Measurement for the traversal step.
   * @param neighborListRebuilt True, if this was a rebuild iteration.
   * @param iteration The current iteration number.
   * @param interactionType
   */
  void addMeasurement(long sampleRebuild, long sampleTraverseParticles, bool neighborListRebuilt, size_t iteration,
                      InteractionTypeOption::Value interactionType) const;

  /**
   * Pass the given rebuild frequency over to all AutoTuners
   * @param rebuildFrequency
   */
  void setRebuildFrequency(double rebuildFrequency);

  /**
   * Reject the current configuration for the interactionType by either skipping over it (indefinitely = false) or
   * removing it entirely (indefinitely = true). Also refreshes the respective AutoTuner's queue and returns the next
   * configuration in line. If this was the last configuration of the tuning phase, the tuning phase is ended the same
   * way as in tune() and the selected configuration is returned.
   * @param rejectedConfig The configuration to skip/remove
   * @param indefinitely True, if the configuration should also be removed from the search space and with that upcoming
   * tuning phases.
   * @param interactionType Pairwise, triwise, ...
   * @return Tuple<The next configuration to use, true if at least one AutoTuner is still in tuning state>.
   */
  [[nodiscard]] std::tuple<Configuration, bool> rejectConfiguration(const Configuration &rejectedConfig,
                                                                    bool indefinitely,
                                                                    InteractionTypeOption::Value interactionType);

  /**
   * Force all AutoTuners to start a new tuning phase immediately.
   */
  void forceRetune();

  /**
   * Log the tuning result for a specific interaction type.
   * @param tuningTime Measured time it took for tuning in nanoseconds.
   * @param currentIteration Current LogicHandler iteration number.
   * @param interactionType
   */
  void logTuningResult(long tuningTime, size_t currentIteration, InteractionTypeOption::Value interactionType) const;

  /**
   * Returns whether a rebuild is required during the given iteration, based on AutoTuner(s) providing a new
   * configuration.
   * @param currentIteration Current LogicHandler iteration number.
   * @return True, if a rebuild is necessary due to a configuration change.
   */
  bool requiresRebuilding(size_t currentIteration);

  /**
   * Returns true if at least one AutoTuner needs LiveInfo.
   * This occurs if any strategy requires this and AutoPas is beginning
   * a tuning phase or if a strategy requires domain similarity statistics (taken from LiveInfo) and AutoPas is within
   * 10 iterations of a tuning phase.
   * @param currentIteration Current LogicHandler iteration number.
   * @return true, if at least one AutoTuner needs live information for tuning.
   */
  bool needsLiveInfo(size_t currentIteration);

  /**
   * @return True, if the search space of all AutoTuners consists of only one valid configuration.
   */
  bool allSearchSpacesAreTrivial() const;

  /**
   * @return True, if the tuning phase just finished for all AutoTuners.
   */
  bool tuningPhaseJustFinished() const;

  /**
   * Calculate whether we are at the start of a new tuning phase based on the current iteration and tuning interval.
   * @param currentIteration Current LogicHandler iteration number.
   * @return True, if this is the first tuning iteration.
   */
  bool isStartOfTuningPhase(size_t currentIteration) const;

  /**
   * Indicates whether the tuner is in the iteration corresponding to the last sample of the first configuration in the
   * current tuning phase.
   * @param currentIteration Current LogicHandler iteration number.
   * @return True, if this is the last sampling iteration for the first tested config.
   */
  bool inFirstConfigurationLastSample(size_t currentIteration) const;

  /**
   * Get the current configuration for a specific interaction type.
   * @param interactionType
   * @return Configuration
   */
  const Configuration &getCurrentConfig(InteractionTypeOption::Value interactionType) const;

  /**
   * Gets the tuning metric of the AutoTuner of interactionType. (Metric as in time, energy, ...)
   * @param interactionType Get info from the pairwise/triwise AutoTuner.
   * @return TuningMetricOption of the respective AutoTuner.
   */
  const TuningMetricOption &getTuningMetric(InteractionTypeOption::Value interactionType) const;

  /**
   * @return A reference to the map of AutoTuners.
   */
  std::unordered_map<InteractionTypeOption::Value, std::unique_ptr<AutoTuner>> &getAutoTuners() { return _autoTuners; }

 private:
  /**
   * Let all AutoTuners tune their configuration for the time step ahead.
   */
  void tuneConfigurations(size_t currentIteration);

  /**
   * If all AutoTuners finished tuning, end the tuning phase: Select the overall optimal configurations and mark the
   * tuning phase as just finished.
   * To be called whenever the AutoTuners might have finished tuning, i.e. after they selected the configuration for the
   * next iteration in tuneConfigurations() and after a configuration was rejected in rejectConfiguration().
   * With aligned tuning phases on, the tuning phase only ends once the AutoTuners of all ranks finished, checked with
   * a blocking MPI reduction.
   */
  void handleEndOfTuningPhase();

  /**
   * To be called at the end of a tuning phase.
   * Compares evidence of all active AutoTuners and sets the best configurations leading to an overall optimal time step
   * performance.
   */
  void setOptimalConfigurations();

  /**
   * Find all container options that are part of all currently managed AutoTuner instances.
   */
  std::set<std::pair<ContainerOption, double>> getCommonContainerAndCellSizeFactors() const;

  /**
   * Calculate whether we are about to start a new tuning phase based on the current iteration and tuning interval.
   * @param currentIteration Current LogicHandler iteration number.
   * @return True, if we are within 10 iterations of the next tuning phase.
   */
  bool tuningPhaseAboutToBegin(size_t currentIteration) const;

  /**
   * All AutoTuners used in this instance of AutoPas.
   * There can be up to one per interaction type.
   */
  std::unordered_map<InteractionTypeOption::Value, std::unique_ptr<AutoTuner>> _autoTuners;

  /**
   * Tuning Phase counter.
   */
  size_t _tuningPhase = 0;

  /**
   * New tuning phase starting at multiples of _tuningInterval, or with _tuningIntervalFromPhaseEnd true _tuningInterval
   * iterations after the previous tuning phase ended.
   */
  size_t _tuningInterval = 0;

  /**
   * If true, the tuning interval is counted from the end of the previous tuning phase.
   */
  bool _tuningIntervalFromPhaseEnd{false};

  /**
   * Iteration in which the last tuning phase ended, i.e. the first iteration after it. Empty before any tuning phase
   * ended.
   */
  std::optional<size_t> _lastTuningPhaseEnd{};

  /**
   * Number of samples taken for each configuration.
   */
  size_t _maxSamples = 0;

  /**
   * Set to true when the tuning phase just finished for all AutoTuners.
   */
  bool _tuningFinished = true;

  /**
   * Iteration of the last call to tune(). Used to act only once per iteration, even if tune() is called for several
   * interaction types.
   */
  size_t _lastTuneCallIteration{std::numeric_limits<size_t>::max()};

  /**
   * Boolean flag that is only true between the last tuning iteration and the next non-tuning iteration.
   * Set in handleEndOfTuningPhase() and reset at the start of tuneConfigurations().
   */
  bool _tuningFinishedLastIteration = false;

  /**
   * Flag to indicate that a retune has been forced and a new tuning phase should start
   * in the next iteration.
   */
  bool _forceRetunePending{false};

  /**
   * True, if tuning phases are aligned across MPI ranks, so that applications can act on tuning phases on all ranks
   * together, e.g. pause the simulation while tuning.
   */
  bool _mpiAlignTuningPhases{false};

  /**
   * Communicator for the reduction that aligns the end of tuning phases.
   */
  AutoPas_MPI_Comm _alignmentComm{AUTOPAS_MPI_COMM_NULL};
};

}  // namespace autopas