/**
 * @file GeneticAlgorithm.h
 * @author Niklas Ladurner
 * @date 17.12.2026
 */

#pragma once

#include <algorithm>
#include <array>
#include <optional>
#include <random>
#include <set>
#include <tuple>
#include <vector>

#include "autopas/tuning/Configuration.h"
#include "autopas/tuning/searchSpace/EvidenceCollection.h"
#include "autopas/tuning/tuningStrategy/TuningStrategyInterface.h"

namespace autopas {

/**
 * @brief Implements a stochastic tuning strategy based on a Genetic Algorithm. In our case, the different genes
 * represent couplings of parameters that are related and thus should be mutated together. In each tuning phase, the
 * best performing configurations of the previous tuning phase are selected as the elite population. The selection
 * process considers structural diversity, such that the elites represent a wide range of containers. After remeasuring
 * the elite population, a set number of random immigrants are measured to diversify the gene pool. Finally, offspring
 * is created by means of mutation and crossover between two parent specimens. The two parent specimens are selected
 * randomly using a binary tournament, in which the fitter candidate wins.
 */
class GeneticAlgorithm final : public TuningStrategyInterface {
 public:
  /**
   * @brief Constructor for the Genetic Algorithm tuning strategy.
   * @param maxEvidence Maximum number of evidence to collect.
   * @param seed Seed for the random number generator.
   * @param numElites Size of the elite population.
   * @param immigrantsPerPhase Immigrants into population in each tuning phase.
   * @param crossoverProbability Probability of crossover happening between genes of parent specimens on offspring
   * creation. Setting the probability to 0 turns the strategy into evolutionary programming.
   */
  GeneticAlgorithm(size_t maxEvidence, unsigned long seed, size_t numElites, size_t immigrantsPerPhase,
                   double crossoverProbability);

  TuningStrategyOption getOptionType() const override;

  void addEvidence(const Configuration &configuration, const Evidence &evidence) override;

  bool optimizeSuggestions(std::vector<Configuration> &configQueue,
                           const EvidenceCollection &evidenceCollection) override;

  bool reset(size_t iteration, size_t tuningPhase, std::vector<Configuration> &configQueue,
             const autopas::EvidenceCollection &evidenceCollection) override;

 private:
  [[nodiscard]] Configuration fallbackStartConfiguration(const std::vector<Configuration> &configQueue,
                                                         const EvidenceCollection &evidenceCollection);
  void selectElites();
  void planProposals(std::vector<Configuration> &configQueue, const EvidenceCollection &evidenceCollection);

  [[nodiscard]] Configuration binaryTournament();

  [[nodiscard]] std::optional<Configuration> mutate(const Configuration &configuration,
                                                    const std::vector<Configuration> &configQueue);

  [[nodiscard]] Configuration crossover(const Configuration &firstParent, const Configuration &secondParent);

  [[nodiscard]] std::optional<Configuration> createOffspring(const std::vector<Configuration> &configQueue);

  /** Single measurement of a configuration with its recorded effectiveValue. */
  struct Measurement {
    Configuration configuration;
    long effectiveValue;

    bool operator<(const Measurement &other) const {
      return std::tie(effectiveValue, configuration) < std::tie(other.effectiveValue, other.configuration);
    }
  };

  /** Maximum number of evidence to collect. */
  size_t _maxEvidence;
  /** Current number of evidence collected. */
  size_t _numEvidenceCollected;
  /** Random number generator. */
  std::mt19937 _rng;

  /** Size of elite population. */
  size_t _numElites;
  /** Vector of elite population. */
  std::vector<Configuration> _elites;
  /** Planned proposals for configuration sampling. */
  std::vector<Configuration> _plannedConfigurations;
  /** Vector of measurements in the current tuning phase. */
  std::vector<Measurement> _measuredConfigurations;

  /** Number of immigrants in each tuning phase. */
  size_t _immigrantsPerPhase;
  /** Number of remaining immigrants in the current tuning phase. */
  size_t _immigrantsLeftInPhase;
  /** Probability of crossover happening between genes of parent specimens on offspring creation. */
  double _crossoverProbability;
  /** Current tuning phase. */
  size_t _currentTuningPhase;
};

}  // namespace autopas
