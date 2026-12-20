/**
 * @file TuningStrategyOption.h
 * @author F. Gratl
 * @date 03.06.2019
 */

#pragma once

#include <set>

#include "autopas/options/Option.h"

namespace autopas {
inline namespace options {
/**
 * Class representing the choices of possible tuning strategies for the auto-tuner.
 */
class TuningStrategyOption : public Option<TuningStrategyOption> {
 public:
  /**
   * Possible choices for the auto tuner.
   */
  enum Value {
    /**
     * Logger for Tuning Strategy activity.
     */
    tuningStrategyLogger,

    /**
     *  Random test configurations and select the best.
     **/
    randomSearch,
    /**
     * Tests all allowed configurations and select the best.
     * Technically this is no tuning strategy anymore, but the option still exists for compatibility reasons.
     */
    fullSearch,
    /**
     * Predicts performance of all configurations based on previous tuning phases, tests those which are in the optimum
     * range, and selects the best.
     */
    predictiveTuning,
    /**
     * Applies predefined rules to dynamically exclude configurations from tuning that are expected to perform worse
     * than others in the next tuning phase.
     */
    ruleBasedTuning,
    /**
     * Uses a fuzzy logic system to predict the best configuration based on a set of fuzzy-rules.
     */
    fuzzyTuning,
    /**
     * Dynamic blacklist that throws out configurations that perform poorly.
     */
    slowConfigFilter,
    /**
     * Spread the current configuration queue over all similar mpi ranks,
     * thus parallelizing the search for the optimum.
     */
    mpiDivideAndConquer,
    /**
     * Sort the queue by Name (=Configuration::operator<()) to minimize container conversion overhead.
     */
    sortByName,
    /**
     * Uses Simulated Annealing to explore the search space and tries to find a global optimum whilst evaluating only a
     * small subset of the parameter space.
     */
    simulatedAnnealing,
    /**
     * @todo docs
     */
    geneticAlgorithm,
  };

  /**
   * Constructor.
   */
  TuningStrategyOption() = default;

  /**
   * Constructor from value.
   * @param option
   */
  constexpr TuningStrategyOption(Value option) : _value(option) {}

  /**
   * Cast to value.
   * @return
   */
  constexpr operator Value() const { return _value; }

  /**
   * Set of options that are very unlikely to be interesting.
   * @return
   */
  static std::set<TuningStrategyOption> getDiscouragedOptions() {
    return {
        // Not an actual tuning strategy, just a logger.
        TuningStrategyOption::tuningStrategyLogger,
        // Only used to test against randomness, not a truly viable strategy.
        TuningStrategyOption::randomSearch,
        // Not a valid option anymore. Only exists to tell users not to use it.
        TuningStrategyOption::fullSearch,
    };
  }

  /**
   * Provides a way to iterate over the possible choices of TuningStrategy.
   * @return map option -> string representation
   */
  static std::map<TuningStrategyOption, std::string> getOptionNames() {
    return {
        {TuningStrategyOption::fullSearch, "full-Search"},
        {TuningStrategyOption::randomSearch, "random-Search"},
        {TuningStrategyOption::predictiveTuning, "predictive-tuning"},
        {TuningStrategyOption::ruleBasedTuning, "rule-based-tuning"},
        {TuningStrategyOption::fuzzyTuning, "fuzzy-tuning"},
        {TuningStrategyOption::slowConfigFilter, "slow-config-filter"},
        {TuningStrategyOption::tuningStrategyLogger, "tuning-strategy-logger"},
        {TuningStrategyOption::sortByName, "sort-by-name"},
        {TuningStrategyOption::mpiDivideAndConquer, "mpi-divide-and-conquer"},
        {TuningStrategyOption::simulatedAnnealing, "simulated-annealing"},
        {TuningStrategyOption::geneticAlgorithm, "genetic-algorithm"},
    };
  }

 private:
  Value _value{Value(-1)};
};
}  // namespace options
}  // namespace autopas
