/**
 * @file CompatibleCellSizeFactors.cpp
 * @date 12.02.2026
 * @author S. J. Newcome
 */

#include "CompatibleCellSizeFactors.h"

namespace autopas::compatibleCSFs {

const std::set<ContainerOption> &allContainersSupportingSuper1CSF() {
  static const std::set<ContainerOption> s{
      ContainerOption::linkedCells, ContainerOption::linkedCellsReferences, ContainerOption::varVerletListsAsBuild,
      ContainerOption::verletLists, ContainerOption::verletListsCells,      ContainerOption::pairwiseVerletLists};
  return s;
}

const std::set<ContainerOption> &allContainersSupportingSub1CSF() {
  static const std::set<ContainerOption> s{ContainerOption::linkedCells, ContainerOption::linkedCellsReferences};
  return s;
}

}  // namespace autopas::compatibleCSFs
