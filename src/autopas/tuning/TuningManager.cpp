/**
 * @file TuningManager.cpp
 * @author muehlhaeusser
 * @date 06.02.2026
 */

#include "autopas/tuning/TuningManager.h"

#include <algorithm>
#include <iterator>
#include <ranges>

#include "autopas/utils/ExceptionHandler.h"

namespace autopas {

TuningManager::TuningManager(const AutoTunerInfo &autoTunerInfo, AutoPas_MPI_Comm comm)
    : _tuningInterval(autoTunerInfo.tuningInterval),
      _tuningIntervalFromPhaseEnd(autoTunerInfo.tuningIntervalFromPhaseEnd),
      _maxSamples(autoTunerInfo.maxSamples) {
  if (autoTunerInfo.mpiAlignTuningPhases) {
    if (comm == AUTOPAS_MPI_COMM_NULL) {
      utils::ExceptionHandler::exception(
          "TuningManager: Aligned tuning phases across MPI ranks were requested, but no MPI communicator was given.");
    }
    int numRanks{1};
    AutoPas_MPI_Comm_size(comm, &numRanks);
    _mpiAlignTuningPhases = numRanks > 1;
    _alignmentComm = comm;
  }
}

void TuningManager::addAutoTuner(std::unique_ptr<AutoTuner> tuner, const InteractionTypeOption::Value interactionType) {
  _autoTuners[interactionType] = std::move(tuner);
}

bool TuningManager::tune(const size_t currentIteration, const LiveInfo &info) {
  if (_lastTuneCallIteration != currentIteration) {
    _lastTuneCallIteration = currentIteration;

    const bool isStart = isStartOfTuningPhase(currentIteration);
    const bool aboutToBegin = tuningPhaseAboutToBegin(currentIteration);
    if (isStart) {
      ++_tuningPhase;
      _forceRetunePending = false;
      if (_mpiAlignTuningPhases) {
        _tuningFinished = false;
      }
    }

    for (const auto &tuner : _autoTuners | std::ranges::views::values) {
      if (tuner->needsLiveInfo() and (isStart or aboutToBegin)) {
        tuner->receiveLiveInfo(info, isStart);
      }
    }
    tuneConfigurations(currentIteration);
  }
  return not _tuningFinished;
}

void TuningManager::addMeasurement(long sampleRebuild, long sampleTraverseParticles, bool neighborListRebuilt,
                                   size_t iteration, InteractionTypeOption::Value interactionType) const {
  if (_autoTuners.at(interactionType)->inTuningPhase()) {
    _autoTuners.at(interactionType)
        ->addMeasurement(sampleRebuild, sampleTraverseParticles, neighborListRebuilt, iteration, _tuningPhase);
  }
}

void TuningManager::setRebuildFrequency(const double rebuildFrequency) {
  for (const auto &tuner : _autoTuners | std::views::values) {
    tuner->setRebuildFrequency(rebuildFrequency);
  }
}

std::tuple<Configuration, bool> TuningManager::rejectConfiguration(const Configuration &rejectedConfig,
                                                                   const bool indefinitely,
                                                                   const InteractionTypeOption::Value interactionType) {
  _autoTuners.at(interactionType)->rejectConfig(rejectedConfig, indefinitely, _tuningPhase);
  // Handle the end of the tuning phase, if we just ended it with that rejection.
  //
  // With aligned tuning phases, it is tricky if the last rank tuning ends on a rejected config to properly synchronize
  // this. Instead we skip this resulting in a "lag" with an extra iteration that is considered tuning, before the next
  // tune() call in the following iteration knows that tuning has ended on all ranks. This lag could probably be fixed,
  // but would be ugly, and for current use cases of _mpiAlignTuningPhases (pausing simulation during tuning), there is
  // no real problem with this lag.
  if (not _mpiAlignTuningPhases) {
    handleEndOfTuningPhase();
  }
  return {getCurrentConfig(interactionType), not _tuningFinished};
}

void TuningManager::forceRetune() {
  _forceRetunePending = true;
  for (const auto &autoTuner : _autoTuners | std::views::values) {
    autoTuner->forceRetune();
  }
}

void TuningManager::logTuningResult(const long tuningTime, const size_t currentIteration,
                                    const InteractionTypeOption::Value interactionType) const {
  if (_tuningFinishedLastIteration) {
    _autoTuners.at(interactionType)->logTuningResult(tuningTime, currentIteration);
  }
}

bool TuningManager::requiresRebuilding(const size_t currentIteration) {
  const bool isStart = isStartOfTuningPhase(currentIteration);
  return isStart or std::ranges::any_of(_autoTuners, [&](const auto &tunerEntry) {
           return tunerEntry.second->willRebuildNeighborLists();
         });
}

bool TuningManager::needsLiveInfo(const size_t currentIteration) {
  const bool isStart = isStartOfTuningPhase(currentIteration);
  const bool aboutToBegin = tuningPhaseAboutToBegin(currentIteration);
  const bool needLiveInfo =
      isStart and std::ranges::any_of(_autoTuners, [&](const auto &tuner) { return tuner.second->needsLiveInfo(); });
  const bool needDomainStats = aboutToBegin and std::ranges::any_of(_autoTuners, [&](const auto &tuner) {
                                 return tuner.second->needsDomainSimilarityStatistics();
                               });
  return needLiveInfo or needDomainStats;
}

bool TuningManager::allSearchSpacesAreTrivial() const {
  for (const auto &autoTuner : _autoTuners | std::views::values) {
    if (not autoTuner->searchSpaceIsTrivial()) {
      return false;
    }
  }
  return true;
}

bool TuningManager::tuningPhaseJustFinished() const { return _tuningFinishedLastIteration; }

bool TuningManager::isStartOfTuningPhase(const size_t currentIteration) const {
  if (_tuningIntervalFromPhaseEnd) {
    const auto start = _lastTuningPhaseEnd.has_value() ? _lastTuningPhaseEnd.value() + _tuningInterval : 0;
    return currentIteration == start or _forceRetunePending;
  }
  // If it's a multiple of the interval, or if a retune was forced
  return (currentIteration % _tuningInterval == 0) or _forceRetunePending;
}

bool TuningManager::inFirstConfigurationLastSample(const size_t currentIteration) const {
  if (_tuningIntervalFromPhaseEnd) {
    const auto start = _lastTuningPhaseEnd.has_value() ? _lastTuningPhaseEnd.value() + _tuningInterval : 0;
    return currentIteration == start + _maxSamples - 1;
  }
  return (currentIteration % _tuningInterval == _maxSamples - 1);
}

const Configuration &TuningManager::getCurrentConfig(const InteractionTypeOption::Value interactionType) const {
  return _autoTuners.at(interactionType)->getCurrentConfig();
}

const TuningMetricOption &TuningManager::getTuningMetric(const InteractionTypeOption::Value interactionType) const {
  return _autoTuners.at(interactionType)->getTuningMetric();
}

void TuningManager::tuneConfigurations(const size_t currentIteration) {
  _tuningFinishedLastIteration = false;
  const bool isStart = isStartOfTuningPhase(currentIteration);

  for (const auto &tuner : _autoTuners | std::views::values) {
    tuner->tuneConfiguration(currentIteration, _tuningPhase, isStart);
  }
  handleEndOfTuningPhase();
}

void TuningManager::handleEndOfTuningPhase() {
  // Check if any tuner is still tuning
  bool allTunersFinished =
      std::ranges::none_of(_autoTuners | std::views::values, [](const auto &tuner) { return tuner->inTuningPhase(); });

  if (_mpiAlignTuningPhases and (not _tuningFinished)) {
    AutoPas_MPI_Allreduce(AUTOPAS_MPI_IN_PLACE, &allTunersFinished, 1, AUTOPAS_MPI_CXX_BOOL, AUTOPAS_MPI_LAND,
                          _alignmentComm);
  }

  if (allTunersFinished and (not _tuningFinished)) {
    // With aligned tuning phases, a rank whose AutoTuners had nothing to tune also ends the tuning phase, but has no
    // evidence to select a configuration from or to log, so we have to skip some of the logic.
    const bool anyTunerHasEvidence = std::ranges::any_of(_autoTuners | std::views::values, [&](const auto &tuner) {
      return not tuner->getEvidenceCollection().empty(_tuningPhase);
    });
    if (anyTunerHasEvidence) {
      // Save the best container results before changing container
      setOptimalConfigurations();
      _tuningFinishedLastIteration = true;
    }
    _lastTuningPhaseEnd = _lastTuneCallIteration;
  }
  _tuningFinished = allTunersFinished;
}

void TuningManager::setOptimalConfigurations() {
  // 1. Check the potential time if we switch container with every functor call
  long bestTotalValue = 0;
  for (const auto &tuner : _autoTuners | std::views::values) {
    auto [optConf, evidence] = tuner->getEvidenceCollection().getBestConfigWithRebuild();
    bestTotalValue += evidence.rebuildValue + evidence.traversalValue;
  }

  // 2. Check the potential time if we keep all interaction types fixed to the same container (and save rebuilds)
  long bestCommonContainerValue = std::numeric_limits<long>::max();
  auto commonContainerAndCellSizeFactorOptions = getCommonContainerAndCellSizeFactors();

  std::optional<ContainerOption> bestContainer = std::nullopt;
  std::optional<double> bestCSF = std::nullopt;

  for (const auto &[container, cellSizeFactor] : commonContainerAndCellSizeFactorOptions) {
    long totalValueForContainerAndCSF = 0;
    bool containerWithCSFIsValid = true;

    for (const auto &[interactionType, tuner] : _autoTuners) {
      try {
        auto [optConf, evidence] =
            tuner->getEvidenceCollection().getBestConfigForContainerAndCSF(container, cellSizeFactor);
        totalValueForContainerAndCSF += evidence.effectiveValue;
      } catch (const std::exception &e) {
        containerWithCSFIsValid = false;
        AutoPasLog(DEBUG, "No evidence for the interaction type {} with container {} and cell size factor {}",
                   InteractionTypeOption{interactionType}, container, cellSizeFactor);
        break;
      }
    }
    if (containerWithCSFIsValid and totalValueForContainerAndCSF < bestCommonContainerValue) {
      bestCommonContainerValue = totalValueForContainerAndCSF;
      bestContainer = container;
      bestCSF = cellSizeFactor;
    }
  }

  // 3. Evaluate our options
  if ((not bestContainer.has_value()) or (not bestCSF.has_value()) or bestTotalValue < bestCommonContainerValue) {
    AutoPasLog(DEBUG,
               "TuningManager::setOptimalConfigurations: Each AutoTuner will run their individually best rebuild + "
               "traversal configuration");
    for (const auto &tuner : _autoTuners | std::views::values) {
      auto [optConf, evidence] = tuner->getEvidenceCollection().getBestConfigWithRebuild();
      tuner->setOptimalConfiguration(optConf);
    }
  } else {
    AutoPasLog(DEBUG,
               "TuningManager::setOptimalConfigurations: AutoTuners will run their best configuration with the {} "
               "container option",
               bestContainer.value());
    for (const auto &tuner : _autoTuners | std::views::values) {
      auto [optConf, evidence] =
          tuner->getEvidenceCollection().getBestConfigForContainerAndCSF(bestContainer.value(), bestCSF.value());
      tuner->setOptimalConfiguration(optConf);
    }
  }
}

std::set<std::pair<ContainerOption, double>> TuningManager::getCommonContainerAndCellSizeFactors() const {
  if (_autoTuners.empty()) return {};

  auto tunersView = _autoTuners | std::views::values;
  auto tunerIterator = tunersView.begin();

  std::set<std::pair<ContainerOption, double>> commonContainerAndCSFSet;

  // Initialize with the first tuner's options
  const auto &firstSearchSpace = (*tunerIterator)->getSearchSpace();
  for (const auto &config : firstSearchSpace) {
    commonContainerAndCSFSet.emplace(config.container, config.cellSizeFactor);
  }

  // Intersect with further tuners
  for (const auto &tuner : std::ranges::subrange(++tunerIterator, tunersView.end())) {
    if (commonContainerAndCSFSet.empty()) {
      return {};
    }
    const auto &tunerSearchSpace = tuner->getSearchSpace();

    std::set<std::pair<ContainerOption, double>> tunerContainerAndCSF;
    for (const auto &config : tunerSearchSpace) {
      tunerContainerAndCSF.emplace(config.container, config.cellSizeFactor);
    }

    std::set<std::pair<ContainerOption, double>> intersectionSet;
    std::ranges::set_intersection(commonContainerAndCSFSet, tunerContainerAndCSF,
                                  std::inserter(intersectionSet, intersectionSet.end()));
    commonContainerAndCSFSet = std::move(intersectionSet);
  }

  return commonContainerAndCSFSet;
}

bool TuningManager::tuningPhaseAboutToBegin(const size_t currentIteration) const {
  if (_tuningIntervalFromPhaseEnd) {
    const auto start = _lastTuningPhaseEnd.has_value() ? _lastTuningPhaseEnd.value() + _tuningInterval : 0;
    return _tuningInterval <= 10 or (currentIteration < start and start - currentIteration <= 10);
  }
  return _tuningInterval <= 10 or currentIteration % _tuningInterval >= _tuningInterval - 10;
}
}  // namespace autopas