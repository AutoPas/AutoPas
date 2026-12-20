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

std::set<LoadEstimatorOption> getApplicableLoadEstimators(const ContainerOption container,
                                                          const TraversalOption traversal,
                                                          const std::set<LoadEstimatorOption> &allowedOptions) {
  if (usesLoadEstimator(traversal)) {
    const auto &compatible = allCompatibleLoadEstimators(container);
    std::set<LoadEstimatorOption> intersection;
    std::ranges::set_intersection(allowedOptions, compatible, std::inserter(intersection, intersection.begin()));
    if (not intersection.empty()) {
      return intersection;
    }
  }
  return std::set<LoadEstimatorOption>{LoadEstimatorOption::none};
}

}  // namespace autopas::loadEstimators
