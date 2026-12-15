/**
 * @file CompatibleContainerLayouts.h
 *
 * @date 15.12.26
 * @author Luis Gall
 */

#pragma once

#include <set>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/DataLayoutOption.h"

namespace autopas::compatibleContainerLayouts {

/**
 * Returns the set of container layouts (data layouts for the container itself) compatible with the given container.
 *
 * @note The container layout is only meaningful for Kokkos containers. All other containers ignore it and thus only
 * support the AoS default.
 *
 * @param container
 * @return Set of container layouts supported by the given container.
 */
[[maybe_unused]] static std::set<DataLayoutOption> allCompatibleContainerLayouts(const ContainerOption container) {
#ifdef AUTOPAS_ENABLE_KOKKOS
  switch (container) {
    case ContainerOption::kokkosDirectSum:
      return {DataLayoutOption::aos, DataLayoutOption::soa};
    default:
      return {DataLayoutOption::aos};
  }
#else
  return {DataLayoutOption::aos};
#endif
}

}  // namespace autopas::compatibleContainerLayouts
