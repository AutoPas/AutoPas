/**
 * @file CompatibleCellSizeFactors.h
 * @date 12.02.2026
 * @author S. J. Newcome
 */

#pragma once

#include <set>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/TraversalOption.h"

namespace autopas::compatibleCSFs {
/**
 * Lists all containers that support CSF > 1.0. Note, it is possible that a container supports this but one or more
 * traversals of that container do not. These should be filtered out in TraversalInterface::isApplicableToDomain().
 * @return set of all containers that support CSF > 1.0.
 */
[[maybe_unused]] static const std::set<ContainerOption> &allContainersSupportingSuper1CSF() {
  static const std::set<ContainerOption> s{
      ContainerOption::linkedCells, ContainerOption::linkedCellsReferences, ContainerOption::varVerletListsAsBuild,
      ContainerOption::verletLists, ContainerOption::verletListsCells,      ContainerOption::pairwiseVerletLists};
  return s;
}

/**
 * Lists all containers that support CSF < 1.0. Note, individual traversals that do not support CSF < 1.0 are listed in
 * allTraversalsNotSupportingSub1CSF().
 * @return A list of all containers that support CSF < 1.0.
 */
[[maybe_unused]] static const std::set<ContainerOption> &allContainersSupportingSub1CSF() {
  static const std::set<ContainerOption> s{ContainerOption::linkedCells, ContainerOption::linkedCellsReferences};
  return s;
}

/**
 * Lists all traversals that do not support CSF < 1.0 even when their container does.
 * @return Set of all traversals that do not support CSF < 1.0.
 */
[[maybe_unused]] static const std::set<TraversalOption> &allTraversalsNotSupportingSub1CSF() {
  static const std::set<TraversalOption> s{TraversalOption::lc_c04, TraversalOption::lc_c04_HCP,
                                           TraversalOption::lc_c04_combined_SoA};
  return s;
}

}  // namespace autopas::compatibleCSFs