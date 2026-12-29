/**
 * @file CompatibleTraversals.h
 * @author F. Gratl
 * @date 5/31/19
 */

#pragma once

#include <set>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/InteractionTypeOption.h"
#include "autopas/options/TraversalOption.h"

namespace autopas::compatibleTraversals {

/**
 * Lists all traversal options applicable for the Direct Sum container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allDSCompatibleTraversals();

/**
 * Lists all triwise traversal options applicable for the Direct Sum container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allDSCompatibleTraversals3B();

/**
 * Lists all traversal options applicable for the Linked Cells container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allLCCompatibleTraversals();

/**
 * Lists all triwise traversal options applicable for the Linked Cells container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allLCCompatibleTraversals3B();

/**
 * Lists all traversal options applicable for the Reference Linked Cells container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allRLCCompatibleTraversals();

/**
 * Lists all traversal options applicable for the Verlet Cluster Lists container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allVCLCompatibleTraversals();

/**
 * Lists all traversal options applicable for the Verlet Lists container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allVLCompatibleTraversals();

/**
 * Lists all triwise traversal options applicable for the Verlet Lists container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allVLCompatibleTraversals3B();

/**
 * Lists all traversal options applicable for the Verlet Lists Cells container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allVLCCompatibleTraversals();

/**
 * Lists all traversal options applicable for the Var Verlet Lists As Build container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allVarVLAsBuildCompatibleTraversals();

/**
 * Lists all traversal options applicable for the Pairwise Verlet Lists container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allVLPCompatibleTraversals();

/**
 * Lists all traversal options applicable for the Octree container.
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allOTCompatibleTraversals();

/**
 * Provides a set of all traversals that only support Newton3 mode disabled.
 * @return
 */
const std::set<TraversalOption> &allTraversalsSupportingOnlyNewton3Disabled();
/**
 * Provides a set of all traversals that only support Newton3 mode enabled.
 * @return
 */
const std::set<TraversalOption> &allTraversalsSupportingOnlyNewton3Enabled();

/**
 * Provides a set of all traversals that only support DataLayout AoS for the given interaction type.
 * @param interactionType Interaction type for which AoS-only traversals are queried.
 * @return Set of AoS-only traversals.
 */
const std::set<TraversalOption> &allTraversalsSupportingOnlyAoS(
    InteractionTypeOption interactionType = InteractionTypeOption::pairwise);
/**
 * Provides a set of all traversals that only support DataLayout SoA.
 * @return
 */
const std::set<TraversalOption> &allTraversalsSupportingOnlySoA();

/**
 * Lists all traversal options applicable for the given container.
 * @param containerOption ContainerOption
 * @param interactionTypeOption Interaction type for which compatible traversals are collected
 * @return set of all applicable traversal options.
 */
const std::set<TraversalOption> &allCompatibleTraversals(ContainerOption containerOption,
                                                         InteractionTypeOption interactionTypeOption);

/**
 * Lists all container options which given traversal can be applied to.
 * @param traversalOption TraversalOption
 * @return set of all compatible container options.
 */
std::set<ContainerOption> allCompatibleContainers(TraversalOption traversalOption);

}  // namespace autopas::compatibleTraversals
