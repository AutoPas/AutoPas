/**
 * @file CompatibleVectorizationPattern.h
 *
 * @date 24.12.25
 * @author D. Martin
 */

#pragma once

#include <set>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/DataLayoutOption.h"
#include "autopas/options/VectorizationPatternOption.h"
#include "autopas/utils/ExceptionHandler.h"

namespace autopas::compatibleVectorizationPattern {

/**
 * Returns a set of vectorization patterns compatible with the container.
 *
 * @param container
 * @param dataLayout
 * @return compatible vectorization patterns
 */
[[nodiscard]] inline const std::set<VectorizationPatternOption> &allCompatibleVectorizationPattern(
    const ContainerOption container, const DataLayoutOption dataLayout) {
  switch (dataLayout) {
    case DataLayoutOption::aos: {
      // For AoS, Vectorization Patterns are not applicable.
      static const std::set<VectorizationPatternOption> s{VectorizationPatternOption::NA};
      return s;
    }
    case DataLayoutOption::soa: {
      switch (container) {
        case ContainerOption::verletLists:
        case ContainerOption::verletListsCells:
        case ContainerOption::pairwiseVerletLists:
        case ContainerOption::varVerletListsAsBuild:
        case ContainerOption::directSum: {
          static const std::set<VectorizationPatternOption> s{VectorizationPatternOption::p1xVec};
          return s;
        }
        default: {
          static const std::set<VectorizationPatternOption> s{VectorizationPatternOption::getAllApplicablePatterns()};
          return s;
        }
      }
    }
    default: {
      utils::ExceptionHandler::exception("Unknown data layout {}.", dataLayout.to_string());
      static const std::set<VectorizationPatternOption> s{};
      return s;
    }
  }
}

}  // namespace autopas::compatibleVectorizationPattern
