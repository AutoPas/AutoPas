/**
 * @file CompatibleLoadEstimators.cpp
 *
 * @date 24 Apr 2020
 * @author fischerv
 */

#include "CompatibleLoadEstimators.h"

#include <algorithm>
#include <iterator>

namespace autopas::loadEstimators {

const std::set<LoadEstimatorOption> &allCompatibleLoadEstimators(const ContainerOption container) {
  switch (container) {
    case ContainerOption::linkedCells: {
      static const std::set<LoadEstimatorOption> s{LoadEstimatorOption::none,
                                                   LoadEstimatorOption::squaredParticlesPerCell};
      return s;
    }
    case ContainerOption::verletListsCells: {
      static const std::set<LoadEstimatorOption> s{LoadEstimatorOption::none,
                                                   LoadEstimatorOption::squaredParticlesPerCell,
                                                   LoadEstimatorOption::neighborListLength};
      return s;
    }
    case ContainerOption::verletClusterLists: {
      static const std::set<LoadEstimatorOption> s{LoadEstimatorOption::none, LoadEstimatorOption::neighborListLength};
      return s;
    }
    default: {
      static const std::set<LoadEstimatorOption> s{};
      return s;
    }
  }
}

bool usesLoadEstimator(const TraversalOption traversal) {
  switch (traversal) {
    case TraversalOption::lc_sliced_balanced:
      [[fallthrough]];
    case TraversalOption::vcl_sliced_balanced:
      [[fallthrough]];
    case TraversalOption::vlc_sliced_balanced: {
      return true;
    }
    default: {
      return false;
    }
  }
}

bool isLoadEstimatorApplicable(const ContainerOption container, const TraversalOption traversal,
                               const LoadEstimatorOption loadEstimator) {
  if (not usesLoadEstimator(traversal)) {
    return loadEstimator == LoadEstimatorOption::none;
  }
  const auto &compatible = allCompatibleLoadEstimators(container);
  return compatible.empty() ? loadEstimator == LoadEstimatorOption::none : compatible.contains(loadEstimator);
}

std::set<LoadEstimatorOption> getApplicableLoadEstimators(const ContainerOption container,
                                                          const TraversalOption traversal,
                                                          const std::set<LoadEstimatorOption> &allowedOptions) {
  std::set<LoadEstimatorOption> applicable;
  std::ranges::copy_if(allowedOptions, std::inserter(applicable, applicable.begin()),
                       [&](const auto opt) { return isLoadEstimatorApplicable(container, traversal, opt); });
  if (not applicable.empty()) {
    return applicable;
  }
  return {LoadEstimatorOption::none};
}

}  // namespace autopas::loadEstimators
