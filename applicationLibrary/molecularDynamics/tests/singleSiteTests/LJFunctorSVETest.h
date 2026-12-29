/**
 * @file LJFunctorSVETest.h
 * @author T. Eke
 * @date 15.11.2021
 */

#ifdef __ARM_FEATURE_SVE
#pragma once

#include "AutoPasTestBase.h"
#include "autopas/utils/SoA.h"
#include "commonTypedefs.h"
#include "molecularDynamicsLibrary/ParticlePropertiesLibrary.h"

using LJFunctorSVETestingTuple = std::tuple<bool /*mixing*/, bool /*newton3*/, bool /*doDeleteSomeParticles*/>;

class LJFunctorSVETest : public AutoPasTestBase, public ::testing::WithParamInterface<LJFunctorSVETestingTuple> {
 public:
  LJFunctorSVETest() : AutoPasTestBase() {}

  /**
   *  Maximum error allowed for comparisons.
   */
  constexpr static double _maxError = 1e-12;

  /**
   * Checks equality of SoALoader, SoAFunctorPair and SoAExtractor.
   * Expects that particles are loaded and extracted in the same order.
   * In all comparisons first is SVE, second non-SVE
   *
   * Checks SoAFunctorPair(soa1, soa2, newton3)
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   * @param useUnalignedViews
   */
  template <bool mixing>
  void testLJFunctorVSLJFunctorSVETwoCells(bool newton3, bool doDeleteSomeParticles, bool useUnalignedViews);

  /**
   * Checks equality of SoALoader, SoAFunctorSingle and SoAExtractor.
   * Expects that particles are loaded and extracted in the same order.
   * In all comparisons first is SVE, second non-SVE
   *
   * Checks SoAFunctorSingle(soa, newton3)
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   * @param useUnalignedViews
   */
  template <bool mixing>
  void testLJFunctorVSLJFunctorSVEOneCell(bool newton3, bool doDeleteSomeParticles, bool useUnalignedViews);

  /**
   * Creates two cells, generates neighbor lists manually and then compares the SoAFunctorVerlet calls.
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   */
  template <bool mixing>
  void testLJFunctorVSLJFunctorSVEVerlet(bool newton3, bool doDeleteSomeParticles);

  /**
   * Create two cells and compare AoSFunctor
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   */
  template <bool mixing>
  void testLJFunctorVSLJFunctorSVEAoS(bool newton3, bool doDeleteSomeParticles);

  /**
   * Checks that two non empty SoAs' particles are equal
   * @tparam SoAType
   * @param soa1
   * @param soa2
   * @return
   */
  template <class SoAType>
  bool SoAParticlesEqual(autopas::SoA<SoAType> &soa1, autopas::SoA<SoAType> &soa2);

  /**
   * Check that two non empty AoSs' (=Cells) particles are equal.
   * @param cell1
   * @param cell2
   * @return
   */
  bool AoSParticlesEqual(FMCell &cell1, FMCell &cell2);

  /**
   * Check that two particles are equal.
   * @param p1
   * @param p2
   * @return
   */
  bool particleEqual(Molecule &p1, Molecule &p2);

  constexpr static double _cutoff{6.};
  constexpr static double _skin{2.};
  constexpr static double _interactionLengthSquare{(_cutoff + _skin) * (_cutoff + _skin)};
  constexpr static double _epsilon{1.};
  constexpr static double _sigma{1.};
  const std::array<double, 3> _lowCorner{0., 0., 0.};
  const std::array<double, 3> _highCorner{6., 6., 6.};
};
#endif  // __ARM_FEATURE_SVE