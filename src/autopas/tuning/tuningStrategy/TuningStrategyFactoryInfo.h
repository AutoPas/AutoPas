/**
 * @file TuningStrategyFactoryInfo.h
 * @author F. Gratl
 * @date 30.06.23
 */

#pragma once

#include <string>

#include "autopas/options/ExtrapolationMethodOption.h"
#include "autopas/options/InteractionTypeOption.h"
#include "autopas/utils/WrapMPI.h"

namespace autopas {

/**
 * Helper struct encapsulating most information needed to build TuningStrategies by the TuningStrategyFactory.
 * This way if only a specific option should be built, not all arguments have to be specified explicitly.
 */
struct TuningStrategyFactoryInfo {
  // Used by multiple Strategies
  /**
   * Strategies that don't converge (or not quickly enough) can be told to limit the number of evidence to this number.
   */
  unsigned int maxEvidence{10};
  /**
   * Seed for tuning strategies using random number generators.
   * If 0, a non-deterministic seed is chosen at runtime.
   */
  unsigned long tuningStrategySeed{0};
  // Predictive Tuning Options
  /**
   * Function option used for extrapolating performance from observed evidence.
   */
  ExtrapolationMethodOption extrapolationMethodOption{ExtrapolationMethodOption::linearRegression};
  /**
   * Factor of the range of the optimal configurations for the optimalSearchSpace.
   */
  double relativeOptimumRange{1.2};
  /**
   * If a config is not tested for this number of tuning phases test it again to make predictions more reliable.
   */
  unsigned int maxTuningPhasesWithoutTest{100};
  /**
   * The number of evidence that have to be collected until the first prediction can be made.
   */
  unsigned int minNumberOfEvidence{3};

  // Simulated Annealing Options
  /**
   * Dimensionless initial temperature for the annealing process.
   */
  double saInitialTemperature{0.2};
  /**
   * Dimensionless end temperature for the annealing process.
   */
  double saEndTemperature{0.01};
  /**
   * If a candidate configuration's predicted relative slowdown Δ is greater than saExclusionFactor * T_current, it is
   * skipped.
   */
  double saExclusionFactor{3.0};
  /**
   * Variance of the level normal distributions in simulated annealing.
   */
  double saLevelChangeVariance{0.75};

  // Genetic Algorithm Options
  // @todo docs
  size_t gaNumElites{5};
  size_t gaImmigrantsPerPhase{1};
  double gaCrossoverProbability{0.5};

  // Slow Config Filter Options
  /**
   * Any configuration that is slower than the fastest times this factor will be blacklisted.
   */
  double relativeBlacklistRange{3};

  // Rule Based Tuning Options
  /**
   * The name and path of the file where the rules are stored.
   */
  std::string ruleFileName{"tuningRules.rule"};

  // Fuzzy Tuning Options
  /**
   * The name and path of the file where the rules are stored.
   */
  std::string fuzzyRuleFileName{"fuzzyRulesSuitability.frule"};

  // MPI Tuning Options
  /**
   * If MPIParallelizedStrategy is in the list of strategies this should be set to true to notify other strategies
   * if necessary.
   */
  bool mpiDivideAndConquer{false};
  /**
   * Maximum absolute difference in similarity metric for two ranks to fall in the same bucket.
   */
  double mpiTuningMaxDifferenceForBucket{0.3};
  /**
   * Weight for maxDensity in the calculation for bucket distribution.
   */
  double mpiTuningWeightForMaxDensity{0.0};
  /**
   * MPI Communicator used within AutoPas.
   */
  AutoPas_MPI_Comm autopasMpiCommunicator{AUTOPAS_MPI_COMM_NULL};
};
}  // namespace autopas
