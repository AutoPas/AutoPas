/**
 * @file TraversalComparison.h
 * @author humig
 * @date 12.07.19
 */

#pragma once

#include <gtest/gtest.h>

#include <cstdlib>

#include "AutoPasTestBase.h"
#include "autopas/tuning/Configuration.h"
#include "autopas/utils/generators/UniformGenerator.h"
#include "molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h"
#include "molecularDynamicsLibrary/LJFunctor.h"
#include "molecularDynamicsLibrary/ParticlePropertiesLibrary.h"

enum DeletionPosition {
  // We have chosen the values explicitly, s.t., this enum can be used using bit manipulation, i.e., beforeAndAfterLists
  // enables both bits for beforeLists and afterLists.
  never = 0,
  beforeLists = 1,
  afterLists = 2,
  beforeAndAfterLists = 3
};

using TestingTuple =
    std::tuple<size_t /*numParticles*/, size_t /*numHaloParticles*/, std::array<double, 3> /*boxMaxVec*/,
               bool /*doSlightShift*/, DeletionPosition /*particleDeletionPosition*/, bool /*globals*/,
               autopas::InteractionTypeOption, bool /*scalingCutoff*/>;

/**
 * The tests in this class compare the calculated forces from all aos and soa traversals with a reference result.
 * Each test covers one simulation setup and loops over all valid configurations, so the reference is only calculated
 * once per test.
 */
class TraversalComparison : public AutoPasTestBase, public ::testing::WithParamInterface<TestingTuple> {
 public:
  using mykey_t = std::tuple<size_t,                                 // numParticles
                             size_t,                                 // numHaloParticles
                             std::array<double, 3>,                  // boxMax
                             bool,                                   // doSlightShift
                             DeletionPosition,                       // particleDeletionPosition
                             bool,                                   // globals
                             autopas::InteractionTypeOption::Value,  // interaction type
                             bool>;                                  // scalingCutoff

  /**
   * Struct to hold global values
   */
  struct Globals {
    double upot{};
    double virial{};
  };

  /**
   * Struct to hold parameters that might differ for different interaction types
   */
  struct TraversalTestParams {
    double deletionPercentage;
    std::vector<unsigned long> numParticles;
    std::vector<unsigned long> numHaloParticles;
    std::vector<std::array<double, 3>> boxMax;
  };

  template <bool globals>
  static void generateReference(mykey_t key);

  static auto getTestParams();

  static std::unordered_map<autopas::InteractionTypeOption::Value, TraversalTestParams> params;

 protected:
  template <class ContainerType>
  static void executeShift(ContainerType &container, double magnitude, size_t numTotalParticles);

  template <typename ContainerT>
  static void markSomeParticlesAsDeleted(ContainerT &container, size_t numTotalParticles, unsigned seed,
                                         autopas::InteractionTypeOption interactionT);

  template <bool globals>
  static std::tuple<std::vector<std::array<double, 3>>, Globals> calculateForces(autopas::Configuration config,
                                                                                 mykey_t key, bool useSorting);

  template <typename Functor, bool globals>
  static std::tuple<std::vector<std::array<double, 3>>, Globals> calculateForcesImpl(Functor functor,
                                                                                     autopas::Configuration config,
                                                                                     mykey_t key, bool useSorting);

  static constexpr std::array<double, 3> _boxMin{0, 0, 0};
  static constexpr double _cutoff{1.};

  static constexpr double _eps{1.};
  static constexpr double _sig{1.};
  static constexpr double _nu{1.};

  /**
   * Sigmas of the particle types in tests with the scaling cutoff. A particle's type is its id modulo the number of
   * types. The largest sigma is above (_cutoff + skin) / _cutoff, so the containers have to cover more than the
   * cutoff plus skin.
   */
  static constexpr std::array<double, 3> _sigmasScalingCutoff{1.2, 0.6, 0.2};

  static inline std::map<mykey_t, std::vector<std::array<double, 3>>> _forcesReference{};
  static inline std::map<mykey_t, Globals> _globalValuesReference{};
};