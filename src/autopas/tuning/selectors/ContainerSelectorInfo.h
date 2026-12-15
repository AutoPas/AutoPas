/**
 * @file ContainerSelectorInfo.h
 * @author Jan Nguyen
 * @date 05.06.19
 */

#pragma once
#include <array>
#include <memory>

#include "autopas/options/LoadEstimatorOption.h"
#include "autopas/tuning/tuningStrategy/ruleBasedTuning/RuleBasedProgramTree.h"

namespace autopas {
/**
 * Info to generate a container.
 */
class ContainerSelectorInfo {
 public:
  /**
   * Default Constructor.
   */
  ContainerSelectorInfo()
      : boxMin({0., 0., 0.}),
        boxMax({1., 1., 1.}),
        cutoff(1.),
        cellSizeFactor(1.),
        verletSkin(0.),
        verletClusterSize(64),
        aosSortingThresholdFallback(0),
        soaSortingThresholdFallback(0),
        loadEstimator(LoadEstimatorOption::none),
        dataLayout(DataLayoutOption::aos) {}

  /**
   * Constructor.
   * @param boxMin Lower corner of the container.
   * @param boxMax Upper corner of the container.
   * @param cutoff Cutoff radius to be used in this container.
   * @param cellSizeFactor Cell size factor to be used in this container (only relevant for LinkedCells, VerletLists and
   * VerletListsCells).
   * @param verletSkin Length added to the cutoff for the verlet lists' skin per timestep inbetween
   * rebuilding lists.
   * @param verletClusterSize Size of verlet Clusters
   * @param aosSortingThresholdFallback Number of particles in two cells from which sorting should be performed, used
   * to seed newly generated containers until they are overwritten with a benchmarked threshold.
   * @param soaSortingThresholdFallback Number of particles in two SoA buffers from which SoA sorting should be
   * performed, used to seed newly generated containers until they are overwritten with a benchmarked threshold.
   * @param loadEstimator load estimation algorithm for balanced traversals.
   * @param layout
   */
  explicit ContainerSelectorInfo(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                 double cutoff, double cellSizeFactor, double verletSkin,
                                 unsigned int verletClusterSize, size_t aosSortingThresholdFallback,
                                 size_t soaSortingThresholdFallback, LoadEstimatorOption loadEstimator,
                                 DataLayoutOption layout = DataLayoutOption::aos)
      : boxMin(boxMin),
        boxMax(boxMax),
        cutoff(cutoff),
        cellSizeFactor(cellSizeFactor),
        verletSkin(verletSkin),
        verletClusterSize(verletClusterSize),
        aosSortingThresholdFallback(aosSortingThresholdFallback),
        soaSortingThresholdFallback(soaSortingThresholdFallback),
        loadEstimator(loadEstimator),
        dataLayout(layout) {}

  /**
   * Equality between ContainerSelectorInfo
   * @param other
   * @return True iff all members equal
   */
  bool operator==(const ContainerSelectorInfo &other) const {
    return cellSizeFactor == other.cellSizeFactor and verletSkin == other.verletSkin and
           verletClusterSize == other.verletClusterSize and
           aosSortingThresholdFallback == other.aosSortingThresholdFallback and
           soaSortingThresholdFallback == other.soaSortingThresholdFallback and loadEstimator == other.loadEstimator and
           dataLayout == other.dataLayout;
  }

  /**
   * Inequality between ContainerSelectorInfo
   * @param other
   * @return False iff all members equal
   */
  bool operator!=(const ContainerSelectorInfo &other) const { return !(*this == other); }

  /**
   * Comparison operator for ContainerSelectorInfo objects.
   * Configurations are compared member wise in the order: cellSizeFactor, verletSkin, verletClusterSize,
   * aosSortingThresholdFallback, soaSortingThresholdFallback, loadEstimator
   *
   * @param other
   * @return
   */
  bool operator<(const ContainerSelectorInfo &other) {
    return std::tie(cellSizeFactor, verletSkin, verletClusterSize, aosSortingThresholdFallback,
                    soaSortingThresholdFallback, loadEstimator, dataLayout) <
           std::tie(other.cellSizeFactor, other.verletSkin, other.verletClusterSize, other.aosSortingThresholdFallback,
                    other.soaSortingThresholdFallback, other.loadEstimator, other.dataLayout);
  }

  /**
   * Lower corner of the container.
   */
  std::array<double, 3> boxMin;

  /**
   * Upper corner of the container.
   */
  std::array<double, 3> boxMax;

  /**
   * Cutoff radius to be used in this container.
   */
  double cutoff;

  /**
   * cellSizeFactor Cell size factor to be used in this container (only relevant for LinkedCells)
   */
  double cellSizeFactor;
  /**
   * Length added to the cutoff for the verlet lists' skin inbetween rebuilding lists.
   */
  double verletSkin;
  /**
   * Size of Verlet Clusters
   */
  unsigned int verletClusterSize;
  /**
   * Threshold beyond which, if the sum of the number of particles in two cells is greater, the cells are sorted;
   * used to seed newly generated containers until they are overwritten with a benchmarked threshold.
   */
  size_t aosSortingThresholdFallback;
  /**
   * Threshold beyond which, if the sum of the SoA buffer sizes of two cells is greater, SoA sorting is applied;
   * used to seed newly generated containers until they are overwritten with a benchmarked threshold.
   */
  size_t soaSortingThresholdFallback;
  /**
   * Load estimator for balanced sliced traversals.
   */
  LoadEstimatorOption loadEstimator;
  /**
   * Data Layout for the container
   */
  DataLayoutOption dataLayout;
};

}  // namespace autopas
