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

namespace autopas::compatibleVectorizationPattern {

/**
 * Returns a set of vectorization patterns compatible with the container.
 *
 * @param container
 * @param dataLayout
 * @return compatible vectorization patterns
 */
const std::set<VectorizationPatternOption> &allCompatibleVectorizationPattern(ContainerOption container,
                                                                              DataLayoutOption dataLayout);

}  // namespace autopas::compatibleVectorizationPattern
