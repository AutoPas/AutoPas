/**
 * @file LJFunctorTestHWY.h
 * @author Luis Gall
 * @date 23/04/24
 */

#pragma once

#include "AutoPasTestBase.h"
#include "autopas/options/SortingDirectionOption.h"
#include "autopas/options/VectorizationPatternOption.h"
#include "autopas/utils/SoA.h"
#include "commonTypedefs.h"
#include "molecularDynamicsLibrary/LJFunctorHWY.h"
#include "molecularDynamicsLibrary/ParticlePropertiesLibrary.h"

using VectorizationPattern = autopas::VectorizationPatternOption::Value;

using LJFunctorHWYTestingTuple =
    std::tuple<bool /*mixing*/, bool /*newton3*/, bool /*doDeleteSomeParticles*/, VectorizationPattern>;

/**
 * SoA code paths of LJFunctorHWY that are checked with the scaling cutoff.
 */
enum class ScalingCutoffSoAPath {
  /**
   * SoAFunctorSingle on one cell.
   */
  single,
  /**
   * SoAFunctorPair on two face-adjacent cells.
   */
  pair,
  /**
   * SoAFunctorPairSorted via the CellFunctor on two face-adjacent cells.
   */
  pairSorted,
  /**
   * SoAFunctorVerlet on one cell.
   */
  verlet,
};

class LJFunctorTestHWY : public AutoPasTestBase, public ::testing::WithParamInterface<LJFunctorHWYTestingTuple> {
 public:
  LJFunctorTestHWY() = default;

  constexpr static double _maxError = 2e-8;

  /**
   * Is called before each test case
   */
  void SetUp() override;

  /**
   * Called from SetUp to initialize the particle properties library with common values.
   */
  void setupPPL();

  /**
   * Called from SetUp to initialize the particle properties library for tests with the scaling cutoff. Its sigmas
   * differ by up to a factor of 12. This is largely unseen in MD, but done because particle sizes in DEM can vary this
   * much, and we want to stress test AutoPas's capabilities with scaled cutoffs.
   */
  void setupPPLScalingCutoff();

  /**
   * Checks an SoA path of LJFunctorHWY with the scaling cutoff against its AoS path, which
   * LJFunctorTestHWYScalingCutoff checks against analytic values. With mixing, the sigmas of setupPPLScalingCutoff()
   * give pair cutoffs from _cutoff * 0.1 to _cutoff * 1.2, so whether a pair interacts depends on the types of its
   * particles. Without mixing, all pairs have the cutoff _cutoff * _sigmaScalingCutoff.
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   * @param pattern
   * @param soaPath
   */
  template <bool mixing>
  void testScalingCutoffSoAVsAoS(bool newton3, bool doDeleteSomeParticles, VectorizationPattern pattern,
                                 ScalingCutoffSoAPath soaPath);

  /**
   * Verifies that the HWY functor matches the autovec SoAFunctorPair reference for a cell pair.
   * All cells are full-size cubes [_lowCorner, _highCorner] placed adjacent to one another.
   * Cell positions and sorting direction are determined by @p direction:
   *
   * face   — cell2 to the right       of cell1 along x   (sorting axis {1,0,0})
   * edge   — cell2 to the upper-right of cell1 along x,y (sorting axis {1/√2, 1/√2, 0})
   * corner — cell2 diagonally above   cell1 along x,y,z  (sorting axis {1/√3, 1/√3, 1/√3})
   *
   * If @p reversed is true, cell1 and cell2 swap places so cell1 has higher projections than cell2.
   * This exercises minIndex > 0 (left-side j pruning) in the sorted path. The sorting axis is unaffected.
   *
   * If @tparam sorted is true, the HWY path uses SoASortedView + SoAFunctorPairSorted;
   * otherwise it uses SoAFunctorPair directly.
   *
   * @tparam mixing
   * @tparam sorted whether to exercise the sorted or unsorted HWY code path
   * @param newton3
   * @param doDeleteSomeParticles
   * @param pattern
   * @param direction cell-pair adjacency type, determines cell bounds and sorting direction
   * @param reversed whether to swap cell1 and cell2
   */
  template <bool mixing, bool sorted>
  void testLJFunctorvsLJFunctorHWYTwoCells(bool newton3, bool doDeleteSomeParticles, VectorizationPattern pattern,
                                           autopas::SortingDirectionOption direction, bool reversed);

  /**
   * Verifies that the HWY functor matches the autovec SoAFunctorPair reference for a face-adjacent cell pair
   * when both cells are passed as sub-views starting at a non-zero, non-vector-aligned offset (index 1), instead
   * of the full, zero-based buffer every other TwoCells test uses. Mirrors
   * testLJFunctorVSLJFunctorHWYOneCellUseUnalignedViews for the pair-cell SoAFunctorPair kernel, and matches how
   * LCC04SoACellHandler passes offset SoA sub-views directly into SoAFunctorPair/Single in production.
   * @note: Could be extended to the Sorting Variant, however currently there is no way of passing offset SoAViews into
   * sorting logic in the CellFunctor
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   * @param pattern
   */
  template <bool mixing>
  void testLJFunctorvsLJFunctorHWYTwoCellsUseUnalignedViews(bool newton3, bool doDeleteSomeParticles,
                                                            VectorizationPattern pattern);

  /**
   * Checks equality of SoALoader, SoAFunctorSingle and SoAExtractor.
   * Expects that particles are loaded and extracted in the same order.
   * In all comparisons first is HWY, second Autovec
   *
   * Checks SoAFunctorSingle(soa, newton3)
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   * @param useUnalignedViews
   * @param pattern
   */
  template <bool mixing>
  void testLJFunctorvsLJFunctorHWYOneCell(bool newton3, bool doDeleteSomeParticles, bool useUnalignedViews,
                                          VectorizationPattern pattern);

  /**
   * Creates two cells, generates neighbor lists manually and then compares the SoAFunctorVerlet calls.
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   */
  template <bool mixing>
  void testLJFunctorvsLJFunctorHWYVerlet(bool newton3, bool doDeleteSomeParticles);

  /**
   * Create two cells and compare the HWY AoSFunctor to the Autovec functor.
   *
   * @tparam mixing
   * @param newton3
   * @param doDeleteSomeParticles
   */
  template <bool mixing>
  void testLJFunctorvsLJFunctorHWYAoS(bool newton3, bool doDeleteSomeParticles);

  /**
   * Checks that two non empty SoAs' particles are equal
   *
   * @tparam SoAType
   * @param soa1
   * @param soa2
   * @return true if the two SoAs' particles are equal
   */
  template <class SoAType>
  bool checkSoAParticlesAreEqual(const autopas::SoA<SoAType> &soa1, const autopas::SoA<SoAType> &soa2);

  /**
   * Checks if the two cells cell 1 and cell 2 are equal. They are equal, if the size is the same and all contained
   * particles are equal.
   *
   * @param cell1
   * @param cell2
   * @return if the two cells cell 1 and cell 2 are equal.
   */
  bool checkAoSParticlesAreEqual(const FMCell &cell1, const FMCell &cell2);

  /**
   * Checks if the two particles p1 and p2 are equal.
   *
   * @param p1 particle 1
   * @param p2 particle 2
   * @return if the two particles p1 and p2 are equal.
   */
  bool checkParticlesAreEqual(const Molecule &p1, const Molecule &p2);

  // Values for the test scenario.
  constexpr static double _cutoff{6.};
  constexpr static double _skin{2.};
  constexpr static double _interactionLengthSquare{(_cutoff + _skin) * (_cutoff + _skin)};
  constexpr static double _epsilon{1.};
  constexpr static double _sigma{1.};
  // Sigma of tests with the scaling cutoff but without mixing. It is not 1, so that the scaling changes the cutoff.
  constexpr static double _sigmaScalingCutoff{1.2};
  const std::array<double, 3> _lowCorner{0., 0., 0.};
  const std::array<double, 3> _highCorner{8., 8., 8.};

  // Global PPL for all tests.
  ParticlePropertiesLibrary<double, size_t> _PPL{_cutoff};
  // PPL for tests with the scaling cutoff, see setupPPLScalingCutoff().
  ParticlePropertiesLibrary<double, size_t> _PPLScalingCutoff{_cutoff, /*scaleCutoffBySigma*/ true};
};

/**
 * Tests of LJFunctorHWY with the scaling cutoff against analytic values.
 */
class LJFunctorTestHWYScalingCutoff : public AutoPasTestBase {};
