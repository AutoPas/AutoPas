/**
 * @file GenerateValidConfigurations.h
 * @author The AI ghost of F. Gratl
 * @date 24.03.26
 */

#pragma once

#include <algorithm>
#include <compare>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/DataLayoutOption.h"
#include "autopas/options/InteractionTypeOption.h"
#include "autopas/options/LoadEstimatorOption.h"
#include "autopas/options/Newton3Option.h"
#include "autopas/options/TraversalOption.h"
#include "autopas/options/VectorizationPatternOption.h"
#include "autopas/tuning/Configuration.h"
#include "autopas/tuning/utils/SearchSpaceGenerators.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/NumberSetFinite.h"

namespace testingHelpers::internal {

/**
 * Returns the default set of cell size factors used by test configuration generators.
 * @return {0.5, 1.0, 1.5}
 */
inline const std::set<double> &defaultCellSizeFactors() {
  static const std::set<double> csfs{0.5, 1.0, 1.5};
  return csfs;
}

/**
 * Checks whether all given cell size factors are contained in defaultCellSizeFactors().
 * @param cellSizeFactors Set of cell size factors to check.
 * @return True if every entry is in defaultCellSizeFactors(), false otherwise.
 */
inline bool usesOnlyDefaultCellSizeFactors(const std::set<double> &cellSizeFactors) {
  const auto &defaults = defaultCellSizeFactors();
  return std::ranges::all_of(cellSizeFactors, [&](const double csf) { return defaults.contains(csf); });
}

/**
 * Converts an optional option value into a single-element set, or returns all values of Option if empty.
 * @tparam Option_T Option subclass providing getAllOptions().
 * @param opt Optional option value.
 * @return Single-element set containing *opt, or Option::getAllOptions().
 */
template <typename Option_T>
std::set<Option_T> toSetOrAll(const std::optional<Option_T> &opt) {
  return opt ? std::set<Option_T>{*opt} : Option_T::getAllOptions();
}

/**
 * Computes all valid configurations directly via SearchSpaceGenerators::cartesianProduct().
 * @param interactionType Interaction type (or InteractionTypeOption::all for all non-discouraged interaction types).
 * @param allowedContainerOptions Allowed container options.
 * @param allowedTraversalOptions Allowed traversal options.
 * @param allowedLoadEstimatorOptions Allowed load estimator options.
 * @param allowedDataLayoutOptions Allowed data layout options.
 * @param allowedNewton3Options Allowed Newton 3 options.
 * @param allowedCellSizeFactors Allowed cell size factors.
 * @param allowedVectorPatterns Allowed vectorization pattern options.
 * @return Set of valid configurations matching the constraints.
 */
inline std::set<autopas::Configuration> computeCartesianProduct(
    const autopas::InteractionTypeOption interactionType,
    const std::set<autopas::ContainerOption> &allowedContainerOptions,
    const std::set<autopas::TraversalOption> &allowedTraversalOptions,
    const std::set<autopas::LoadEstimatorOption> &allowedLoadEstimatorOptions,
    const std::set<autopas::DataLayoutOption> &allowedDataLayoutOptions,
    const std::set<autopas::Newton3Option> &allowedNewton3Options, const std::set<double> &allowedCellSizeFactors,
    const std::set<autopas::VectorizationPatternOption> &allowedVectorPatterns) {
  const autopas::NumberSetFinite<double> csfs(allowedCellSizeFactors);
  const auto interactionTypes = (interactionType == autopas::InteractionTypeOption::all)
                                    ? autopas::InteractionTypeOption::getMostOptions()
                                    : std::set<autopas::InteractionTypeOption>{interactionType};

  std::set<autopas::Configuration> configs;
  for (const auto iType : interactionTypes) {
    const auto typeConfigs = autopas::SearchSpaceGenerators::cartesianProduct(
        allowedContainerOptions, allowedTraversalOptions, allowedLoadEstimatorOptions, allowedDataLayoutOptions,
        allowedNewton3Options, &csfs, allowedVectorPatterns, iType, /*throwIfNone*/ false);
    configs.insert(typeConfigs.begin(), typeConfigs.end());
  }
  return configs;
}

/**
 * Computes and caches all valid configurations across all interaction types for all options and default cell size
 * factors, using SearchSpaceGenerators::cartesianProduct() / Configuration::hasCompatibleValues() as the single source
 * of truth. The returned vector is sorted in Configuration::operator< order.
 * @return Sorted vector of all default valid configurations.
 */
inline const std::vector<autopas::Configuration> &allDefaultValidConfigurations() {
  static const std::vector<autopas::Configuration> allConfigs = [] {
    const auto configs = computeCartesianProduct(
        autopas::InteractionTypeOption::all, autopas::ContainerOption::getAllOptions(),
        autopas::TraversalOption::getAllOptions(), autopas::LoadEstimatorOption::getAllOptions(),
        autopas::DataLayoutOption::getAllOptions(), autopas::Newton3Option::getAllOptions(), defaultCellSizeFactors(),
        autopas::VectorizationPatternOption::getAllOptions());
    return std::vector<autopas::Configuration>(configs.begin(), configs.end());
  }();
  return allConfigs;
}

}  // namespace testingHelpers::internal

/**
 * Generates all valid configurations for a given interaction type or all interaction types.
 *
 * Intended to be used with the default arguments. If one is overridden, make sure you have a good reason and write down
 * why.
 *
 * @param interactionType The interaction type. If provided with "all", all valid configurations for all interaction
 * types are returned.
 * @param allowedContainerOptions By default, all options.
 * @param allowedTraversalOptions By default, all options.
 * @param allowedLoadEstimatorOptions By default, all options.
 * @param allowedDataLayoutOptions By default, all options.
 * @param allowedNewton3Options By default, all options.
 * @param allowedCellSizeFactors By default, {0.5, 1.0, 1.5}
 * @param allowedVectorPatterns By default, all options.
 * @param throwIfNone If true (default), throw when no valid configuration exists; if false, return an empty set.
 * @return
 */
inline std::set<autopas::Configuration> generateAllValidConfigurations(
    const autopas::InteractionTypeOption interactionType,
    const std::set<autopas::ContainerOption> &allowedContainerOptions = autopas::ContainerOption::getAllOptions(),
    const std::set<autopas::TraversalOption> &allowedTraversalOptions = autopas::TraversalOption::getAllOptions(),
    const std::set<autopas::LoadEstimatorOption> &allowedLoadEstimatorOptions =
        autopas::LoadEstimatorOption::getAllOptions(),
    const std::set<autopas::DataLayoutOption> &allowedDataLayoutOptions = autopas::DataLayoutOption::getAllOptions(),
    const std::set<autopas::Newton3Option> &allowedNewton3Options = autopas::Newton3Option::getAllOptions(),
    const std::set<double> &allowedCellSizeFactors = testingHelpers::internal::defaultCellSizeFactors(),
    const std::set<autopas::VectorizationPatternOption> &allowedVectorPatterns =
        autopas::VectorizationPatternOption::getAllOptions(),
    const bool throwIfNone = true) {
  std::set<autopas::Configuration> configs;

  if (allowedLoadEstimatorOptions == autopas::LoadEstimatorOption::getAllOptions() and
      testingHelpers::internal::usesOnlyDefaultCellSizeFactors(allowedCellSizeFactors)) {
    for (const auto &config : testingHelpers::internal::allDefaultValidConfigurations()) {
      if ((interactionType == autopas::InteractionTypeOption::all or config.interactionType == interactionType) and
          allowedContainerOptions.contains(config.container) and allowedTraversalOptions.contains(config.traversal) and
          allowedDataLayoutOptions.contains(config.dataLayout) and allowedNewton3Options.contains(config.newton3) and
          allowedCellSizeFactors.contains(config.cellSizeFactor) and
          (config.vecPattern == autopas::VectorizationPatternOption::NA or
           allowedVectorPatterns.contains(config.vecPattern))) {
        configs.emplace_hint(configs.end(), config);
      }
    }
  } else {
    configs = testingHelpers::internal::computeCartesianProduct(
        interactionType, allowedContainerOptions, allowedTraversalOptions, allowedLoadEstimatorOptions,
        allowedDataLayoutOptions, allowedNewton3Options, allowedCellSizeFactors, allowedVectorPatterns);
  }

  if (throwIfNone and configs.empty()) {
    autopas::utils::ExceptionHandler::exception("generateAllValidConfigurations: No valid configuration exists.");
  }
  return configs;
}

/**
 * Generates an arbitrary valid configuration constrained to the provided arguments. Where nullopt is given, no
 * constraints are applied.
 *
 * @param interactionType If provided, restrict to this interaction type, otherwise consider all interaction types.
 * @param containerOption If provided, restrict to this container, otherwise consider all options.
 * @param traversalOption If provided, restrict to this traversal, otherwise consider all options.
 * @param loadEstimatorOption If provided, restrict to this load estimator, otherwise consider all options.
 * @param dataLayoutOption If provided, restrict to this data layout, otherwise consider all options.
 * @param newton3Option If provided, restrict to this Newton 3 option, otherwise consider all options.
 * @param cellSizeFactor If provided, restrict to this cell size factor, otherwise consider {0.5, 1.0, 1.5}.
 * @param vectorPattern If provided, restrict to this vectorization pattern, otherwise consider all options.
 * @param throwIfNone If true (default), throw when no valid configuration exists; if false, return std::nullopt
 * instead.
 * @return An arbitrary valid configuration matching the given constraints, or std::nullopt if none exists.
 */
inline std::optional<autopas::Configuration> getArbitraryConfiguration(
    const std::optional<autopas::InteractionTypeOption> interactionType = std::nullopt,
    const std::optional<autopas::ContainerOption> containerOption = std::nullopt,
    const std::optional<autopas::TraversalOption> traversalOption = std::nullopt,
    const std::optional<autopas::LoadEstimatorOption> loadEstimatorOption = std::nullopt,
    const std::optional<autopas::DataLayoutOption> dataLayoutOption = std::nullopt,
    const std::optional<autopas::Newton3Option> newton3Option = std::nullopt,
    const std::optional<double> cellSizeFactor = std::nullopt,
    const std::optional<autopas::VectorizationPatternOption> vectorPattern = std::nullopt,
    const bool throwIfNone = true) {
  using namespace testingHelpers::internal;
  std::optional<autopas::Configuration> result;

  if (not loadEstimatorOption and (not cellSizeFactor or defaultCellSizeFactors().contains(*cellSizeFactor))) {
    auto matches = [](const auto &opt, const auto &val) { return not opt or *opt == val; };
    const auto &allConfigs = allDefaultValidConfigurations();
    const auto it = std::ranges::find_if(allConfigs, [&](const autopas::Configuration &config) {
      return (not interactionType or *interactionType == autopas::InteractionTypeOption::all or
              config.interactionType == *interactionType) and
             matches(containerOption, config.container) and matches(traversalOption, config.traversal) and
             matches(dataLayoutOption, config.dataLayout) and matches(newton3Option, config.newton3) and
             matches(cellSizeFactor, config.cellSizeFactor) and
             (config.vecPattern == autopas::VectorizationPatternOption::NA or
              matches(vectorPattern, config.vecPattern));
    });
    if (it != allConfigs.end()) {
      result = *it;
    }
  } else {
    const auto configurations = computeCartesianProduct(
        interactionType.value_or(autopas::InteractionTypeOption::all), toSetOrAll(containerOption),
        toSetOrAll(traversalOption), toSetOrAll(loadEstimatorOption), toSetOrAll(dataLayoutOption),
        toSetOrAll(newton3Option), cellSizeFactor ? std::set<double>{*cellSizeFactor} : defaultCellSizeFactors(),
        toSetOrAll(vectorPattern));
    if (not configurations.empty()) {
      result = *configurations.begin();
    }
  }

  if (throwIfNone and not result) {
    autopas::utils::ExceptionHandler::exception(
        "getArbitraryConfiguration: No valid configuration exists for the given constraints.");
  }
  return result;
}

/**
 * Struct to hold a container and a cell size factor.
 */
struct ContainerConfiguration {
  /**
   * The container option.
   */
  autopas::ContainerOption container;
  /**
   * The cell size factor.
   */
  double cellSizeFactor;

  /**
   * Three-way comparison operator (also synthesizes equality and relational operators).
   * @return Ordering between this configuration and rhs.
   */
  auto operator<=>(const ContainerConfiguration &) const = default;

  /**
   * String representation of the configuration.
   * @return Human-readable string representation.
   */
  [[nodiscard]] std::string toString() const {
    return "{Container: " + container.to_string() + " , CellSizeFactor: " + std::to_string(cellSizeFactor) + "}";
  }

  /**
   * Short string representation of the container configuration that is safe for test names.
   *
   * @note All "-" and "." are replaced with "_" so the result is safe to use as (part of) a test name.
   * @return Test-name-safe string representation.
   */
  [[nodiscard]] std::string toShortString() const {
    std::string shortString = container.to_string() + "_csf_" + std::to_string(cellSizeFactor);
    std::ranges::replace(shortString, '-', '_');
    std::ranges::replace(shortString, '.', '_');
    return shortString;
  }

  /**
   * Generates an arbitrary valid full configuration using this container and cell size factor.
   *
   * @param interactionType If provided, restrict to this interaction type, otherwise consider all interaction types.
   * @param throwIfNone If true (default), throw when no valid configuration exists; if false, return std::nullopt.
   * @return An arbitrary valid full configuration using this container and cell size factor, or std::nullopt if none
   * exists.
   */
  [[nodiscard]] std::optional<autopas::Configuration> generateFullConfig(
      const std::optional<autopas::InteractionTypeOption> interactionType = std::nullopt,
      const bool throwIfNone = true) const {
    return getArbitraryConfiguration(interactionType, container, std::nullopt, std::nullopt, std::nullopt, std::nullopt,
                                     cellSizeFactor, std::nullopt, throwIfNone);
  }
};

/**
 * Stream operator for ContainerConfiguration.
 * @param os Output stream.
 * @param configuration Configuration to format.
 * @return Reference to os.
 */
inline std::ostream &operator<<(std::ostream &os, const ContainerConfiguration &configuration) {
  return os << configuration.toString();
}

/**
 * Generates all valid container configurations.
 * Intended to be used with the default arguments. If one is overridden, make sure you have a good reason and write down
 * why.
 * @param allowedContainerOptions By default, all options.
 * @param allowedCellSizeFactors By default, {0.5, 1.0, 1.5}
 * @return
 */
inline std::set<ContainerConfiguration> generateAllValidContainerConfigurations(
    const std::set<autopas::ContainerOption> &allowedContainerOptions = autopas::ContainerOption::getAllOptions(),
    const std::set<double> &allowedCellSizeFactors = testingHelpers::internal::defaultCellSizeFactors()) {
  std::set<ContainerConfiguration> containerConfigs;
  for (const auto &containerOption : allowedContainerOptions) {
    for (const auto csf : allowedCellSizeFactors) {
      const ContainerConfiguration containerConfig{containerOption, csf};
      // Keep this container configuration only if at least one valid full configuration exists for it.
      if (containerConfig.generateFullConfig(std::nullopt, /*throwIfNone*/ false).has_value()) {
        containerConfigs.insert(containerConfig);
      }
    }
  }
  return containerConfigs;
}