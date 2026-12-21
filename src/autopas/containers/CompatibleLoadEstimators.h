/**
 * @file CompatibleLoadEstimators.h
 *
 * @date 24 Apr 2020
 * @author fischerv
 */

#pragma once

#include <set>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/LoadEstimatorOption.h"
#include "autopas/options/TraversalOption.h"

/**
 * Collection of functions for estimating the load required to update a specific region within a container.
 */
namespace autopas::loadEstimators {

/**
 * Returns set of load estimators compatible with the container.
 *
 * @param container
 * @return compatible load estimators
 */
const std::set<LoadEstimatorOption> &allCompatibleLoadEstimators(ContainerOption container);

/**
 * Returns whether the given traversal uses load estimation.
 *
 * @param traversal
 * @return
 */
bool usesLoadEstimator(TraversalOption traversal);

/**
 * Returns whether the given load estimator is applicable for the given container and traversal.
 *
 * If the traversal does not use load estimation, or the container has no compatible load estimators, only
 * LoadEstimatorOption::none is applicable.
 *
 * @param container
 * @param traversal
 * @param loadEstimator
 * @return true if the load estimator is applicable, false otherwise
 */
bool isLoadEstimatorApplicable(ContainerOption container, TraversalOption traversal, LoadEstimatorOption loadEstimator);

/**
 * If traversal uses load estimation, returns all load estimators in allowedOptions,
 * that are compatible with the container, but always allows none if the intersection is empty.
 *
 * @param container
 * @param traversal
 * @param allowedOptions
 * @return applicable load estimators or {none}
 */
std::set<LoadEstimatorOption> getApplicableLoadEstimators(ContainerOption container, TraversalOption traversal,
                                                          const std::set<LoadEstimatorOption> &allowedOptions);

}  // namespace autopas::loadEstimators
