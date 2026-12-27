/**
 * @file TuningManager.cpp
 * @author muehlhaeusser
 * @date 06.02.2026
 */

#include "autopas/tuning/TuningManager.h"

#include <algorithm>
#include <iterator>
#include <ranges>

#include "autopas/tuning/tuningStrategy/pythonBasedTuning/ScenarioChangeTrigger.h"

namespace autopas {

TuningManager::TuningManager(const AutoTunerInfo &autoTunerInfo, const ScenarioChangeTriggerInfo &triggerInfo)
    : _tuningInterval(autoTunerInfo.tuningInterval) {
  // The scenario change trigger is the gate in front of the scheduled tuning phases, if selected.
  if (not triggerInfo.distance.empty()) {
    _tuningPhaseGate =
        std::make_unique<ScenarioChangeTrigger>(triggerInfo.distance, triggerInfo.thresholds, triggerInfo.modelFile);
  }
}

void TuningManager::setTuningPhaseGate(std::unique_ptr<TuningPhaseGateInterface> gate) {
  _tuningPhaseGate = std::move(gate);
}

void TuningManager::addAutoTuner(std::unique_ptr<AutoTuner> tuner, const InteractionTypeOption::Value interactionType) {
  _autoTuners[interactionType] = std::move(tuner);
}

bool TuningManager::tune(const size_t currentIteration, const LiveInfo &info) {
  if (_lastTuningIteration != currentIteration) {
    _lastTuningIteration = currentIteration;

    // Tuning phase gate: decide once if the phase really starts tuning or not. The gate also gets the state at a forced
    // retune (as its new reference), but a forced retune always starts (regardless of the gate).
    if (_tuningPhaseGate and isStartOfTuningPhase(currentIteration)) {
      _gateDecision = _tuningPhaseGate->shouldTune(currentIteration, info, _forceRetunePending) or _forceRetunePending;
      _gateDecisionIteration = currentIteration;
    }

    const bool isStart = isStartOfTuningPhase(currentIteration);
    const bool aboutToBegin = tuningPhaseAboutToBegin(currentIteration);
    if (isStart) {
      ++_tuningPhase;
      _forceRetunePending = false;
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
  // Handle the end of the tuning phase, if we just ended it with that rejection
  handleEndOfTuningPhase();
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
  // The gate gets LiveInfo (including the density grid) at every possible start of a tuning phase.
  const bool needLiveInfo =
      isStart and (_tuningPhaseGate != nullptr or
                   std::ranges::any_of(_autoTuners, [&](const auto &tuner) { return tuner.second->needsLiveInfo(); }));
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
  // A forced retune always starts a tuning phase.
  if (_forceRetunePending) {
    return true;
  }
  // Only multiples of the interval are scheduled tuning phases.
  if (currentIteration % _tuningInterval != 0) {
    return false;
  }
  // Tuning phase gate: before its decision in tune() (rebuild check, needs LiveInfo),
  // as a start, so that LiveInfo is gathered (at most one unnecessary rebuild).
  return _tuningPhaseGate == nullptr or _gateDecisionIteration != currentIteration or _gateDecision;
}

bool TuningManager::inFirstConfigurationLastSample(const size_t currentIteration) const {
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
  const bool allTunersFinished =
      std::ranges::none_of(_autoTuners | std::views::values, [](const auto &tuner) { return tuner->inTuningPhase(); });
  if (allTunersFinished and (not _tuningFinished)) {
    // Save the best container results before changing container
    setOptimalConfigurations();
    _tuningFinishedLastIteration = true;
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
  return _tuningInterval <= 10 or currentIteration % _tuningInterval >= _tuningInterval - 10;
}
}  // namespace autopas