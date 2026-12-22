/**
 * @file LogicHandlerInfo.h
 * @author F. Gratl
 * @date 19/06/2023
 */

#pragma once

#include "array"

namespace autopas {
/**
 * Class that wraps all arguments for the logic handler to provide a more stable API.
 */
class LogicHandlerInfo {
 public:
  /**
   * Lower corner of the container without halo.
   */
  std::array<double, 3> boxMin{0., 0., 0.};
  /**
   * Upper corner of the container without halo.
   */
  std::array<double, 3> boxMax{0., 0., 0.};
  /**
   * Cutoff radius to be used in this simulation.
   */
  double cutoff{1.};
  /**
   * Length added to the cutoff for the Verlet lists' skin.
   */
  double verletSkin{0.4};
  /**
   * Number of particles in a cluster to use in VCL.
   */
  unsigned int verletClusterSize{4};
  /**
   * If true, LogicHandler runs SortingThresholdBenchmark on the first iterate() call and uses the results to
   * override the fixed aosSortingThreshold and soaSortingThreshold in CellFunctor (see
   * AutoTunerInfo::aosSortingThreshold/soaSortingThreshold for the fixed defaults).
   */
  bool useSortingThresholdBenchmark{false};
  /**
   * Time step used in the simulation.
   * This is currently used in rebuild frequency estimation for dynamic containers.
   */
  double deltaT{0};
  /**
   * If true, the cutoff of each particle pair is the cutoff times the mean size of the two particles (see
   * ParticleBase::getSize()).
   */
  bool useScalingCutoff{false};
  /**
   * Upper bound for the size of any particle (see ParticleBase::getSize()). Only used if useScalingCutoff is true.
   */
  double maxParticleSize{1.};

  /**
   * Largest cutoff of any particle pair, which the containers have to cover.
   * @return cutoff * maxParticleSize if useScalingCutoff is true, otherwise cutoff.
   */
  [[nodiscard]] double getMaxCutoff() const { return useScalingCutoff ? cutoff * maxParticleSize : cutoff; }
};
}  // namespace autopas
