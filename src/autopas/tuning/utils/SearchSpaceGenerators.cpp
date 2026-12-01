/**
 * @file SearchSpaceGenerators.cpp
 * @author F. Gratl
 * @date 23.06.23
 */

#include "autopas/tuning/utils/SearchSpaceGenerators.h"

#include <memory>
#include <set>

#include "autopas/containers/CompatibleCellSizeFactors.h"
#include "autopas/containers/CompatibleLoadEstimators.h"
#include "autopas/containers/CompatibleTraversals.h"
#include "autopas/containers/CompatibleVectorizationPattern.h"
#include "autopas/utils/NumberSet.h"

namespace autopas {

std::set<Configuration> SearchSpaceGenerators::cartesianProduct(
    const std::set<ContainerOption> &allowedContainerOptions, const std::set<TraversalOption> &allowedTraversalOptions,
    const std::set<LoadEstimatorOption> &allowedLoadEstimatorOptions,
    const std::set<DataLayoutOption> &allowedDataLayoutOptions, const std::set<Newton3Option> &allowedNewton3Options,
    const NumberSet<double> *allowedCellSizeFactors,
    const std::set<VectorizationPatternOption> &allowedVecPatternOptions, const InteractionTypeOption &interactionType,
    bool throwIfNone) {
  if (allowedCellSizeFactors->isInterval()) {
    utils::ExceptionHandler::exception("Cross product does not work with continuous cell size factors!");
  }
  const auto cellSizeFactors = allowedCellSizeFactors->getAll();
  // The not-applicable (N/A) vectorization pattern is always included in the config search space, used in e.g. AoS
  // configurations.
  auto vecPatternOptions = allowedVecPatternOptions;
  vecPatternOptions.insert(VectorizationPatternOption::NA);

  const auto &containersSupportingSuper1CSF = compatibleCSFs::allContainersSupportingSuper1CSF();
  const auto &containersSupportingSub1CSF = compatibleCSFs::allContainersSupportingSub1CSF();
  const auto &newton3DisabledOnlyTraversals = compatibleTraversals::allTraversalsSupportingOnlyNewton3Disabled();
  const auto &newton3EnabledOnlyTraversals = compatibleTraversals::allTraversalsSupportingOnlyNewton3Enabled();
  const auto &soaOnlyTraversals = compatibleTraversals::allTraversalsSupportingOnlySoA();
  const auto &aosOnlyTraversals = compatibleTraversals::allTraversalsSupportingOnlyAoS();

  std::set<Configuration> searchSet;
  // generate all potential configs
  for (const auto &containerOption : allowedContainerOptions) {
    const bool supportsSuper1CSF = containersSupportingSuper1CSF.contains(containerOption);
    const bool supportsSub1CSF = containersSupportingSub1CSF.contains(containerOption);

    // get all traversals of the container and restrict them to the allowed ones
    const std::set<TraversalOption> &allContainerTraversals =
        compatibleTraversals::allCompatibleTraversals(containerOption, interactionType);

    for (const auto &traversalOption : allContainerTraversals) {
      if (not allowedTraversalOptions.contains(traversalOption)) {
        continue;
      }
      // if load estimators are not applicable LoadEstimatorOption::none is returned.
      const std::set<LoadEstimatorOption> allowedAndApplicableLoadEstimators =
          loadEstimators::getApplicableLoadEstimators(containerOption, traversalOption, allowedLoadEstimatorOptions);

      const bool isNewton3DisabledOnly = newton3DisabledOnlyTraversals.contains(traversalOption);
      const bool isNewton3EnabledOnly = newton3EnabledOnlyTraversals.contains(traversalOption);
      const bool isSoAOnly = soaOnlyTraversals.contains(traversalOption);
      const bool isAoSOnly = aosOnlyTraversals.contains(traversalOption);

      for (const auto csf : cellSizeFactors) {
        if ((csf > 1.0 and not supportsSuper1CSF) or (csf < 1.0 and not supportsSub1CSF)) {
          continue;
        }
        for (const auto &loadEstimatorOption : allowedAndApplicableLoadEstimators) {
          for (const auto &dataLayoutOption : allowedDataLayoutOptions) {
            if ((dataLayoutOption == DataLayoutOption::aos and isSoAOnly) or
                (dataLayoutOption == DataLayoutOption::soa and isAoSOnly)) {
              continue;
            }
            const auto &compatibleVecPatterns =
                compatibleVectorizationPattern::allCompatibleVectorizationPattern(containerOption, dataLayoutOption);
            for (const auto &newton3Option : allowedNewton3Options) {
              if ((newton3Option == Newton3Option::enabled and isNewton3DisabledOnly) or
                  (newton3Option == Newton3Option::disabled and isNewton3EnabledOnly)) {
                continue;
              }
              for (const auto &vecPatternOption : vecPatternOptions) {
                if (not compatibleVecPatterns.contains(vecPatternOption)) {
                  continue;
                }
                searchSet.emplace(containerOption, csf, traversalOption, loadEstimatorOption, dataLayoutOption,
                                  newton3Option, interactionType, vecPatternOption);
              }
            }
          }
        }
      }
    }
  }

  if (throwIfNone and searchSet.empty()) {
    utils::ExceptionHandler::exception("No valid configurations could be created.");
  }
  return searchSet;
}

std::set<double> SearchSpaceGenerators::calculateRelevantCsfs(const NumberInterval<double> &numberInterval,
                                                              double interactionLength, double domainLengthX) {
  // helper function for readability
  auto calcCsf = [](double domainLength, double interactionLength, unsigned int numberOfCells) {
    return domainLength / (static_cast<double>(numberOfCells) * interactionLength);
  };

  // ceil to stay within the given interval
  const auto numCellsMin =
      static_cast<unsigned int>(std::ceil(domainLengthX / (interactionLength * numberInterval.getMax())));
  // floor to stay within the given interval
  const auto numCellsMax =
      static_cast<unsigned int>(std::floor(domainLengthX / (interactionLength * numberInterval.getMin())));

  // find the CSFs for all possible amounts of cells in the interval
  std::set<double> relevantCsfs{};
  for (auto numCells = numCellsMin; numCells <= numCellsMax; ++numCells) {
    relevantCsfs.insert(calcCsf(domainLengthX, interactionLength, numCells));
  }

  return relevantCsfs;
}
}  // namespace autopas
