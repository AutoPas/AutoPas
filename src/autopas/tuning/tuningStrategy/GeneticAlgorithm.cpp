/**
 * @file GeneticAlgorithm.cpp
 * @author Niklas Ladurner
 * @date 17.12.2026
 */

#include "autopas/tuning/tuningStrategy/GeneticAlgorithm.h"

autopas::GeneticAlgorithm::GeneticAlgorithm(size_t maxEvidence, unsigned long seed, size_t numElites,
                                            size_t immigrantsPerPhase, double crossoverProbability)
    : _maxEvidence(maxEvidence),
      _numEvidenceCollected(0),
      _rng(seed),
      _numElites(numElites),
      _immigrantsPerPhase(immigrantsPerPhase),
      _crossoverProbability(crossoverProbability),
      _currentTuningPhase(0) {
  if (maxEvidence <= 0) {
    utils::ExceptionHandler::exception("GeneticAlgorithm::maxEvidence has to be bigger than 0 but is {}.", maxEvidence);
  }

  if (numElites == 0) {
    utils::ExceptionHandler::exception("GeneticAlgorithm::numElites has to be bigger than 0 but is {}.", numElites);
  }

  if (crossoverProbability < 0.0 or crossoverProbability > 1.0) {
    utils::ExceptionHandler::exception("GeneticAlgorithm::crossoverProbability has to be in [0,1] but is {}.",
                                       crossoverProbability);
  }
}

namespace {

/** Enum of GeneBlocks. Each GeneBlock represents a set of coupled parameters that should be mutated together. */
enum class GeneBlock {
  traversalGene,       /// Block representing container, traversal, loadEstimator
  layoutGene,          /// Block representing dataLayout, vecPattern
  newtonGene,          /// Block representing newton3
  cellSizeFactorGene,  /// Block representing cellSizeFactor
};

/** Array of all possible GeneBlocks. */
inline constexpr std::array<GeneBlock, 4> allGeneBlocks{GeneBlock::traversalGene, GeneBlock::layoutGene,
                                                        GeneBlock::newtonGene, GeneBlock::cellSizeFactorGene};

// The following helper methods are templated on the configuration type, such that const and non-const configurations
// are both accepted as parameters.
template <class Configuration_T>
auto getTraversalGeneValue(Configuration_T &config) {
  return std::tie(config.container, config.traversal, config.loadEstimator);
}

template <class Configuration_T>
auto getLayoutGeneValue(Configuration_T &config) {
  return std::tie(config.dataLayout, config.vecPattern);
}

template <class Configuration_T>
auto getNewtonGeneValue(Configuration_T &config) {
  return std::tie(config.newton3);
}

template <class Configuration_T>
auto getCellSizeFactorGeneValue(Configuration_T &config) {
  return std::tie(config.cellSizeFactor);
}

/**
 * @brief Compares two configurations and returns whether both configurations have the same value for the given
 * GeneBlock.
 * @param a Configuration to compare.
 * @param b Configuration to compare.
 * @param block GeneBlock to compare at.
 * @return Returns whether the configurations have the same value or not.
 */
[[nodiscard]] bool sameValueInBlock(const autopas::Configuration &a, const autopas::Configuration &b, GeneBlock block) {
  switch (block) {
    case GeneBlock::traversalGene:
      return getTraversalGeneValue(a) == getTraversalGeneValue(b);
    case GeneBlock::layoutGene:
      return getLayoutGeneValue(a) == getLayoutGeneValue(b);
    case GeneBlock::newtonGene:
      return getNewtonGeneValue(a) == getNewtonGeneValue(b);
    case GeneBlock::cellSizeFactorGene:
      return getCellSizeFactorGeneValue(a) == getCellSizeFactorGeneValue(b);
    default:
      autopas::utils::ExceptionHandler::exception("Tried to compare on unknown GeneBlock {}", static_cast<int>(block));
  }
  return false;
}

/**
 * @brief Copies the value for a specified GeneBlock from a source configuration onto the target configuration.
 * @param source Configuration to take value from.
 * @param target Configuration to apply value to.
 * @param block GeneBlock to copy at.
 */
void copyBlock(const autopas::Configuration &source, autopas::Configuration &target, GeneBlock block) {
  switch (block) {
    case GeneBlock::traversalGene:
      getTraversalGeneValue(target) = getTraversalGeneValue(source);
      break;
    case GeneBlock::layoutGene:
      getLayoutGeneValue(target) = getLayoutGeneValue(source);
      break;
    case GeneBlock::newtonGene:
      getNewtonGeneValue(target) = getNewtonGeneValue(source);
      break;
    case GeneBlock::cellSizeFactorGene:
      getCellSizeFactorGeneValue(target) = getCellSizeFactorGeneValue(source);
      break;
    default:
      autopas::utils::ExceptionHandler::exception("Tried to copy unknown GeneBlock {}", static_cast<int>(block));
  }
}

/**
 * @brief Computes a simple heuristic of the potential cost of switching from one configuration to the other by
 * computing the number of blocks in which both configurations differ.
 * @param a Configuration to compare.
 * @param b Configuration to compare.
 * @return The difference heuristic between the two configurations.
 */
[[nodiscard]] size_t blockDiff(const autopas::Configuration &a, const autopas::Configuration &b) {
  size_t diffCounter = 0;
  for (const auto &block : allGeneBlocks) {
    diffCounter += sameValueInBlock(a, b, block) ? 0 : 1;
  }
  return diffCounter;
}

/**
 * @brief Projects a given configuration onto the default configuration except for the given block.
 * @param configuration Configuration to project.
 * @param block Block to keep the original value for.
 * @return The projected configuration.
 */
[[nodiscard]] autopas::Configuration projectOnBlock(const autopas::Configuration &configuration, GeneBlock block) {
  autopas::Configuration defaultConfiguration;
  copyBlock(configuration, defaultConfiguration, block);
  return defaultConfiguration;
}

/**
 * @brief Computes a random index in the interval [0, size - 1].
 * @param size Exclusive upper bound.
 * @param rng Random number generator to use.
 * @return The selected random index.
 */
[[nodiscard]] size_t randomIndex(size_t size, std::mt19937 &rng) {
  std::uniform_int_distribution<std::mt19937::result_type> distribution(0, size - 1);
  return distribution(rng);
}

/**
 * @brief Finds a given configuration in the vector of configurations and swaps it to the end of the vector. If the
 * configuration is not in the vector, the vector is left unchanged.
 * @param vector The configuration vector.
 * @param configuration The configuration to swap.
 */
void swapBack(std::vector<autopas::Configuration> &vector, const autopas::Configuration &configuration) {
  const auto it = std::find(vector.begin(), vector.end(), configuration);
  if (it == vector.end()) return;
  std::swap(vector.back(), *it);
}

/**
 * @brief Checks whether a given configuration is inside a given vector of configurations.
 * @param vector The configuration vector.
 * @param configuration The configuration to search for.
 * @return Whether the configuration was found or not.
 */
[[nodiscard]] bool isInVector(const std::vector<autopas::Configuration> &vector,
                              const autopas::Configuration &configuration) {
  const auto it = std::find(vector.begin(), vector.end(), configuration);
  return it != vector.end();
}

/**
 * @brief Mutates a given parent configurations value of a specified GeneBlock. The mutation is checked for validity by
 * verifying that the mutated configuration is in the configuration queue. If no valid mutation is found, std::nullopt
 * is returned.
 * @param parent Configuration to base mutation on.
 * @param block GeneBlock to mutate.
 * @param configQueue Configuration queue of the AutoTuner.
 * @param rng Random number generator to use.
 * @return An optional containing the mutated configuration or std::nullopt if no valid mutation was found.
 */
std::optional<autopas::Configuration> mutateOnBlock(const autopas::Configuration &parent, GeneBlock block,
                                                    const std::vector<autopas::Configuration> &configQueue,
                                                    std::mt19937 &rng) {
  // Get all possible values in this block for which at least
  // configuration still exists in the configQueue.
  std::vector<autopas::Configuration> representatives;
  for (const auto &c : configQueue) {
    if (sameValueInBlock(parent, c, block)) continue;
    auto projection = projectOnBlock(c, block);
    if (not isInVector(representatives, projection)) {
      representatives.push_back(std::move(projection));
    }
  }
  if (representatives.empty()) {
    // No valid mutation possible.
    return std::nullopt;
  }

  // Now select uniformly among the representatives about which
  // value should be chosen.
  const autopas::Configuration selectedRepresentative = representatives.at(randomIndex(representatives.size(), rng));

  // Retain only candidates with the selected parameter value
  // that also require a minimal change from the parent
  // configuration in the other parameters.
  std::vector<autopas::Configuration> remainingCandidates;
  size_t minimalDifference = std::numeric_limits<size_t>::max();
  for (const auto &c : configQueue) {
    if (sameValueInBlock(c, selectedRepresentative, block)) {
      const size_t candidateDifference = blockDiff(c, parent);
      if (candidateDifference < minimalDifference) {
        minimalDifference = candidateDifference;
        remainingCandidates.clear();
      }

      if (candidateDifference == minimalDifference) remainingCandidates.push_back(c);
    }
  }

  // Lastly, select uniformly among the remaining candidates
  std::optional<autopas::Configuration> mutatedConfiguration =
      std::make_optional(remainingCandidates.at(randomIndex(remainingCandidates.size(), rng)));
  return mutatedConfiguration;
}
}  // namespace

std::optional<autopas::Configuration> autopas::GeneticAlgorithm::mutate(const Configuration &configuration,
                                                                        const std::vector<Configuration> &configQueue) {
  auto shuffledBlocks = allGeneBlocks;
  std::shuffle(shuffledBlocks.begin(), shuffledBlocks.end(), _rng);

  for (const auto &block : shuffledBlocks) {
    auto mutation = mutateOnBlock(configuration, block, configQueue, _rng);
    if (mutation.has_value()) return mutation;
  }

  return std::nullopt;
}

autopas::Configuration autopas::GeneticAlgorithm::binaryTournament() {
  size_t numMeasuredConfigurations = _measuredConfigurations.size();

  if (numMeasuredConfigurations == 1) return _measuredConfigurations.front().configuration;

  size_t i = randomIndex(numMeasuredConfigurations, _rng);
  size_t j = randomIndex(numMeasuredConfigurations - 1, _rng);
  if (j >= i) ++j;

  // Fitter specimen wins
  return std::min(_measuredConfigurations[i], _measuredConfigurations[j]).configuration;
}

autopas::Configuration autopas::GeneticAlgorithm::crossover(const Configuration &firstParent,
                                                            const Configuration &secondParent) {
  Configuration child = firstParent;

  std::uniform_real_distribution<double> distribution(0.0, 1.0);
  double rand = distribution(_rng);
  if (rand > _crossoverProbability) return child;

  for (const auto &block : allGeneBlocks) {
    rand = distribution(_rng);
    if (rand > 0.5) continue;

    copyBlock(secondParent, child, block);
  }
  return child;
}

std::optional<autopas::Configuration> autopas::GeneticAlgorithm::createOffspring(
    const std::vector<Configuration> &configQueue) {
  if (_measuredConfigurations.empty()) return std::nullopt;

  constexpr size_t maxAttempts = 10;

  for (size_t attempt = 0; attempt < maxAttempts; attempt++) {
    const Configuration firstParent = binaryTournament();
    const Configuration secondParent = binaryTournament();
    auto child = mutate(crossover(firstParent, secondParent), configQueue);
    if (child) return child;
  }

  return std::nullopt;
}

void autopas::GeneticAlgorithm::addEvidence(const Configuration &configuration, const Evidence &evidence) {
  ++_numEvidenceCollected;
  _measuredConfigurations.emplace_back(configuration, evidence.effectiveValue);
}

void autopas::GeneticAlgorithm::selectElites() {
  // Derive new elite from previous tuning phases measurements
  std::sort(_measuredConfigurations.begin(), _measuredConfigurations.end());

  std::set<Configuration> seenTraversals;
  std::set<Measurement> newElites;

  for (const auto &measurement : _measuredConfigurations) {
    // As the number of elites may be small, we try to keep the elite population as diverse as possible. This
    // projection check ensures that each GeneBlock::traversalGene contributes only one specimen, otherwise traversals
    // with e.g. many cellSizeFactors would take up too many slots.
    Configuration projection = projectOnBlock(measurement.configuration, GeneBlock::traversalGene);
    if (seenTraversals.contains(projection)) continue;

    newElites.emplace(measurement);
    seenTraversals.emplace(projection);

    if (newElites.size() == _numElites) break;
  }

  // Fill up with top specimens if there are still slots left.
  for (const auto &measurement : _measuredConfigurations) {
    newElites.emplace(measurement);
    if (newElites.size() == _numElites) break;
  }

  _elites.clear();
  for (const auto &elite : newElites) {
    _elites.push_back(elite.configuration);
  }
}

autopas::Configuration autopas::GeneticAlgorithm::fallbackStartConfiguration(
    const std::vector<Configuration> &configQueue, const EvidenceCollection &evidenceCollection) {
  if (not evidenceCollection.empty()) {
    // Start with latest optimal configuration.
    const auto [latestOptimumConfiguration, latestOptimumEvidence] = evidenceCollection.getLatestOptimalConfiguration();
    if (isInVector(configQueue, latestOptimumConfiguration)) return latestOptimumConfiguration;
  }
  // Fallback to random immigrant
  return configQueue.at(randomIndex(configQueue.size(), _rng));
}

void autopas::GeneticAlgorithm::planProposals(std::vector<Configuration> &configQueue,
                                              const EvidenceCollection &evidenceCollection) {
  // Plan out all proposals for the current tuning phase. First, add the elites and remove all configurations that are
  // not in the configQueue.
  _plannedConfigurations.assign(_elites.begin(), _elites.end());

  std::erase_if(_plannedConfigurations, [&configQueue](const auto &c) { return not isInVector(configQueue, c); });

  // Handling if somehow no elite is in configQueue this tuning phase.
  if (_plannedConfigurations.empty())
    _plannedConfigurations.push_back(fallbackStartConfiguration(configQueue, evidenceCollection));

  // Adapt plan to fit into maxEvidence with at least one immigrant left
  size_t maxSize = std::min(_plannedConfigurations.size(), std::max<size_t>(1, _maxEvidence - 1));
  _plannedConfigurations.resize(maxSize);

  // Sort by container to reduce rebuilds, but keep the best elite (and specimens with same container) in front
  const auto bestContainer = _plannedConfigurations.front().container;
  auto order = [&](const Configuration &c) { return std::make_tuple(c.container != bestContainer, c.container); };

  std::stable_sort(_plannedConfigurations.begin() + 1, _plannedConfigurations.end(),
                   [&](const Configuration &a, const Configuration &b) { return order(a) < order(b); });

  // The first specimen in the plan is the best elite from last phase
  swapBack(configQueue, _plannedConfigurations.front());
}

bool autopas::GeneticAlgorithm::optimizeSuggestions(std::vector<Configuration> &configQueue,
                                                    const EvidenceCollection &evidenceCollection) {
  if (_numEvidenceCollected == _maxEvidence) {
    configQueue.clear();
    return true;
  }

  if (configQueue.empty()) return false;

  // Remove any configurations in the plan that are no longer in the configQueue
  std::erase_if(_plannedConfigurations, [&configQueue](const auto &c) { return not isInVector(configQueue, c); });

  // First propose configurations on the plan
  if (not _plannedConfigurations.empty()) {
    swapBack(configQueue, _plannedConfigurations.front());
    _plannedConfigurations.erase(_plannedConfigurations.begin());
    return false;
  }

  // If all proposals on the plan have been measured, continue with immigrants (random configurations from
  // configQueue)
  if (_immigrantsLeftInPhase > 0) {
    --_immigrantsLeftInPhase;
    std::swap(configQueue.back(), configQueue.at(randomIndex(configQueue.size(), _rng)));
    return false;
  }

  // After plan and immigrates, create offspring
  const auto child = createOffspring(configQueue);
  if (child.has_value()) {
    swapBack(configQueue, child.value());
  } else {
    // Fallback to random immigrant
    std::swap(configQueue.back(), configQueue.at(randomIndex(configQueue.size(), _rng)));
  }
  return false;
}

bool autopas::GeneticAlgorithm::reset(size_t iteration, size_t tuningPhase, std::vector<Configuration> &configQueue,
                                      const autopas::EvidenceCollection &evidenceCollection) {
  if (not _measuredConfigurations.empty()) selectElites();

  _numEvidenceCollected = 0;
  _currentTuningPhase = tuningPhase;
  _immigrantsLeftInPhase = _immigrantsPerPhase;
  _plannedConfigurations.clear();
  _measuredConfigurations.clear();

  if (configQueue.empty()) return false;

  planProposals(configQueue, evidenceCollection);
  return false;
}

autopas::TuningStrategyOption autopas::GeneticAlgorithm::getOptionType() const {
  return TuningStrategyOption::geneticAlgorithm;
}
