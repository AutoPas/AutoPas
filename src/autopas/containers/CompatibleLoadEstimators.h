/**
 * @file CompatibleLoadEstimators.h
 *
 * @date 24 Apr 2020
 * @author fischerv
 */

#pragma once

#include <array>
#include <set>
#include <vector>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/LoadEstimatorOption.h"
#include "autopas/options/TraversalOption.h"

/**
 * Collection of functions for estimating the load required to update a specific region within a containers.
 */
namespace autopas::loadEstimators {

/**
 * Returns set of load estimators compatible with the container.
 *
 * @param container
 * @return compatible load estimators
 */
inline const std::set<autopas::LoadEstimatorOption> &allCompatibleLoadEstimators(autopas::ContainerOption container) {
  switch (container) {
    case ContainerOption::linkedCells: {
      static const std::set<autopas::LoadEstimatorOption> s{LoadEstimatorOption::none,
                                                            LoadEstimatorOption::squaredParticlesPerCell};
      return s;
    }
    case ContainerOption::verletListsCells: {
      static const std::set<autopas::LoadEstimatorOption> s{LoadEstimatorOption::none,
                                                            LoadEstimatorOption::squaredParticlesPerCell,
                                                            LoadEstimatorOption::neighborListLength};
      return s;
    }
    case ContainerOption::verletClusterLists: {
      static const std::set<autopas::LoadEstimatorOption> s{LoadEstimatorOption::none,
                                                            LoadEstimatorOption::neighborListLength};
      return s;
    }
    default: {
      static const std::set<autopas::LoadEstimatorOption> s{};
      return s;
    }
  }
}

/**
 * returns whether or not the given traversal uses load estimation.
 *
 * @param traversal
 * @return
 */
static bool usesLoadEstimator(autopas::TraversalOption traversal) {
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

/**
 * If traversal uses load estimation, returns all load estimators in allowedOptions,
 * that are compatible with the container, but always allows none if the intersection is empty.
 *
 * @param container
 * @param traversal
 * @param allowedOptions
 * @return applicable traversals or {none}
 */
[[maybe_unused]] static std::set<autopas::LoadEstimatorOption> getApplicableLoadEstimators(
    autopas::ContainerOption container, autopas::TraversalOption traversal,
    const std::set<autopas::LoadEstimatorOption> &allowedOptions) {
  if (usesLoadEstimator(traversal)) {
    const auto &compatible = allCompatibleLoadEstimators(container);
    std::set<autopas::LoadEstimatorOption> intersection;
    std::set_intersection(allowedOptions.begin(), allowedOptions.end(), compatible.begin(), compatible.end(),
                          std::inserter(intersection, intersection.begin()));
    if (not intersection.empty()) {
      return intersection;
    }
  }
  return std::set<autopas::LoadEstimatorOption>{LoadEstimatorOption::none};
}

}  // namespace autopas::loadEstimators
