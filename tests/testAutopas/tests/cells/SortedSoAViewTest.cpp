/**
 * @file SortedSoAViewTest.cpp
 * @date 26.06.2026
 * @author hmeyran
 */

#include "SortedSoAViewTest.h"

#include "autopas/utils/SortedSoAView.h"
#include "autopas/utils/WrapOpenMP.h"
#include "autopas/utils/generators/UniformGenerator.h"
#include "testingHelpers/commonTypedefs.h"

using TestFunctor = LJFunctorType<>;
using TestView = autopas::SortedSoAView<Molecule, TestFunctor>;

/**
 * Fills a cell with n particles at positions (i, 0, 0) for i in [0, n).
 */
static FMCell makeLineCell(size_t n) {
  FMCell cell;
  for (size_t i = 0; i < n; ++i) {
    Molecule p({static_cast<double>(i), 0.0, 0.0}, {0.0, 0.0, 0.0}, i, 0);
    cell.addParticle(p);
  }
  return cell;
}

/**
 * Loads a cell's SoA buffer using a temporary LJFunctor instance.
 */
static void loadSoA(FMCell &cell) {
  constexpr double cutoff = 10.0;
  TestFunctor f(cutoff);
  f.setParticleProperties(24.0, 1.0);
  f.initTraversal();
  f.SoALoader(cell, cell._particleSoABuffer, 0, /*skipSoAResize=*/false);
  f.endTraversal(false);
}

/**
 * Particles placed at x = 3, 1, 2 (unsorted). After constructing a SortedSoAView along {1,0,0}
 * the projIdx vector must be sorted ascending by x-projection.
 */
TEST_F(SortedSoAViewTest, testSortAscending) {
  FMCell cell;
  cell.addParticle(Molecule({3.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0, 0));
  cell.addParticle(Molecule({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 0));
  cell.addParticle(Molecule({2.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 2, 0));
  loadSoA(cell);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;

  TestView view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0}, sortedSoa, projIdx);

  ASSERT_EQ(projIdx.size(), 3);
  for (size_t i = 1; i < projIdx.size(); ++i) {
    EXPECT_LE(projIdx[i - 1].first, projIdx[i].first) << "projIdx not sorted at i=" << i;
  }
  // Projection values must match x-coordinates
  EXPECT_DOUBLE_EQ(projIdx[0].first, 1.0);
  EXPECT_DOUBLE_EQ(projIdx[1].first, 2.0);
  EXPECT_DOUBLE_EQ(projIdx[2].first, 3.0);
}

/**
 * After construction, x-positions in the sorted SoA must appear in ascending sorted order,
 * and force arrays must be zero-initialised (computed attributes start at 0).
 */
TEST_F(SortedSoAViewTest, testPackingAndZeroInit) {
  FMCell cell = makeLineCell(4);  // particles at x = 0, 1, 2, 3
  loadSoA(cell);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;

  TestView view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0}, sortedSoa, projIdx);

  auto sortedView = view.getView();
  ASSERT_EQ(sortedView.size(), 4);

  const auto *xPtr = sortedView.template begin<Molecule::AttributeNames::posX>();
  const auto *fxPtr = sortedView.template begin<Molecule::AttributeNames::forceX>();
  const auto *fyPtr = sortedView.template begin<Molecule::AttributeNames::forceY>();
  const auto *fzPtr = sortedView.template begin<Molecule::AttributeNames::forceZ>();

  for (size_t i = 0; i < sortedView.size(); ++i) {
    // Positions packed in sorted (ascending x) order
    EXPECT_DOUBLE_EQ(xPtr[i], static_cast<double>(i)) << "x-position mismatch at sorted index " << i;
    // Force arrays zero-initialised
    EXPECT_DOUBLE_EQ(fxPtr[i], 0.0) << "forceX not zero at sorted index " << i;
    EXPECT_DOUBLE_EQ(fyPtr[i], 0.0) << "forceY not zero at sorted index " << i;
    EXPECT_DOUBLE_EQ(fzPtr[i], 0.0) << "forceZ not zero at sorted index " << i;
  }
}

/**
 * Forces written to the sorted SoA buffer must be scattered back (+=) to the correct
 * original-index slots in the source SoA buffer after scatterBack().
 */
TEST_F(SortedSoAViewTest, testScatterBack) {
  // Particles at x = 2, 0, 1 — deliberately unsorted so original and sorted indices differ.
  FMCell cell;
  cell.addParticle(Molecule({2.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0, 0));
  cell.addParticle(Molecule({0.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, 0));
  cell.addParticle(Molecule({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 2, 0));
  loadSoA(cell);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;

  TestView view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0}, sortedSoa, projIdx);

  // Write known sentinel forces into the sorted buffer: sorted slot i gets value (i + 1).
  auto sortedView = view.getView();
  auto *fxPtr = sortedView.template begin<Molecule::AttributeNames::forceX>();
  for (size_t i = 0; i < sortedView.size(); ++i) {
    fxPtr[i] = static_cast<double>(i + 1);
  }

  view.scatterBack();

  // After scatter-back, original slot projIdx[i].second must contain (i + 1).
  const auto *origFxPtr = cell._particleSoABuffer.template begin<Molecule::AttributeNames::forceX>();
  for (size_t i = 0; i < projIdx.size(); ++i) {
    EXPECT_DOUBLE_EQ(origFxPtr[projIdx[i].second], static_cast<double>(i + 1))
        << "scatter-back mismatch for sorted index " << i << " -> original index " << projIdx[i].second;
  }
}

/**
 * Constructing a SortedSoAView on an empty SoA and calling scatterBack() must not crash.
 */
TEST_F(SortedSoAViewTest, testEmptySoA) {
  FMCell cell;
  loadSoA(cell);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;

  EXPECT_NO_THROW({
    TestView view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0}, sortedSoa, projIdx);
    view.scatterBack();
  });
  EXPECT_EQ(projIdx.size(), 0);
}

/**
 * In traversals without Newton3, e.g. lc_c01, one thread constructs a SortedSoAView of a neighbor cell while another
 * thread writes the forces of that cell. The view must not read the computed attributes from the source, as this would
 * be a data race. This test can therefore only fail under ThreadSanitizer.
 */
TEST_F(SortedSoAViewTest, testConcurrentForceWritesToSource) {
  FMCell cell = makeLineCell(8);
  loadSoA(cell);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;

  AUTOPAS_OPENMP(parallel sections num_threads(2)) {
    // Thread 1: constructs a view. Should not read attributes that could be written to.
    AUTOPAS_OPENMP(section) {
      TestView view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0}, sortedSoa, projIdx);
    }
    // Thread 2: Write to those attributes which should not be read.
    AUTOPAS_OPENMP(section) {
      auto *fxPtr = cell._particleSoABuffer.template begin<Molecule::AttributeNames::forceX>();
      auto *fyPtr = cell._particleSoABuffer.template begin<Molecule::AttributeNames::forceY>();
      auto *fzPtr = cell._particleSoABuffer.template begin<Molecule::AttributeNames::forceZ>();
      for (size_t i = 0; i < cell._particleSoABuffer.size(); ++i) {
        fxPtr[i] += 1.;
        fyPtr[i] += 1.;
        fzPtr[i] += 1.;
      }
    }
  }
}

/**
 * Verifies that SortedSoAView packs functor-specific extra SoA columns (from loadExtraSoAAttributes) in sorted order.
 */
TEST_F(SortedSoAViewTest, testPackingExtraSoAAttributes) {
  using MixingFunctor = mdLib::LJFunctor<Molecule, /*applyShift=*/false, /*useMixing=*/true>;
  using MixingView = autopas::SortedSoAView<Molecule, MixingFunctor>;

  constexpr double cutoff = 5.0;
  ParticlePropertiesLibrary<double, size_t> ppl(cutoff);
  ppl.addSiteType(0, 1.0);
  ppl.addLJParametersToSite(0, 1.0, 1.0);
  ppl.addSiteType(1, 1.0);
  ppl.addLJParametersToSite(1, 4.0, 2.0);
  ppl.calculateMixingCoefficients();

  FMCell cell;
  cell.addParticle(Molecule({3.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 0, /*typeId=*/0));
  cell.addParticle(Molecule({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 1, /*typeId=*/1));
  cell.addParticle(Molecule({2.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 2, /*typeId=*/0));

  MixingFunctor functor(cutoff, ppl);
  functor.SoALoader(cell, cell._particleSoABuffer, 0, /*skipSoAResize=*/false);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;
  MixingView view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0}, sortedSoa, projIdx);

  auto sortedView = view.getView();
  const auto *sqrtEpsPtr = sortedView.template extraBegin<double, 0>();
  const auto *halfSigPtr = sortedView.template extraBegin<double, 1>();

  // Sorted order by x is: id=1 (x=1, type 1), id=2 (x=2, type 0), id=0 (x=3, type 0).
  EXPECT_DOUBLE_EQ(sqrtEpsPtr[0], ppl.getSqrt24Epsilon(1));
  EXPECT_DOUBLE_EQ(sqrtEpsPtr[1], ppl.getSqrt24Epsilon(0));
  EXPECT_DOUBLE_EQ(sqrtEpsPtr[2], ppl.getSqrt24Epsilon(0));
  EXPECT_DOUBLE_EQ(halfSigPtr[0], ppl.getHalfSigma(1));
  EXPECT_DOUBLE_EQ(halfSigPtr[1], ppl.getHalfSigma(0));
  EXPECT_DOUBLE_EQ(halfSigPtr[2], ppl.getHalfSigma(0));
}

namespace {

struct MixedExtraFunctor : public autopas::PairwiseFunctor<Molecule, MixedExtraFunctor> {
  using SoAArraysType = typename Molecule::SoAArraysType;
  explicit MixedExtraFunctor(double cutoff) : autopas::PairwiseFunctor<Molecule, MixedExtraFunctor>(cutoff) {}

  constexpr static auto getNeededAttr() {
    return std::array<typename Molecule::AttributeNames, 4>{
        Molecule::AttributeNames::posX, Molecule::AttributeNames::posY, Molecule::AttributeNames::posZ,
        Molecule::AttributeNames::forceX};
  }

  constexpr static auto getNeededAttr(std::false_type) {
    return std::array<typename Molecule::AttributeNames, 3>{
        Molecule::AttributeNames::posX, Molecule::AttributeNames::posY, Molecule::AttributeNames::posZ};
  }

  constexpr static auto getComputedAttr() {
    return std::array<typename Molecule::AttributeNames, 1>{Molecule::AttributeNames::forceX};
  }

  static constexpr size_t numExtraSoAAttrs = 2;

  AUTOPAS_ALWAYS_INLINE std::tuple<float, int32_t> loadExtraSoAAttributes(const Molecule &p) const {
    return {static_cast<float>(p.getID()) + 0.25f, static_cast<int32_t>(p.getTypeId()) * -10};
  }

  bool allowsNewton3() override { return true; }
  bool allowsNonNewton3() override { return true; }
  bool isRelevantForTuning() override { return false; }
  std::string getName() override { return "MixedExtraFunctor"; }
};

}  // namespace

/**
 * Verifies end-to-end SoALoader, resizeSoA, and SortedSoAView packing for a functor declaring heterogeneous
 * non-double extra columns (float and int32_t via std::tuple).
 */
TEST_F(SortedSoAViewTest, testPackingMixedTypeExtraSoAAttributes) {
  FMCell cell;
  cell.addParticle(Molecule({3.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 10, /*typeId=*/1));
  cell.addParticle(Molecule({1.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 20, /*typeId=*/2));
  cell.addParticle(Molecule({2.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, 30, /*typeId=*/3));

  MixedExtraFunctor functor(5.0);
  functor.resizeSoA(cell._particleSoABuffer, cell.size());
  functor.SoALoader(cell, cell._particleSoABuffer, 0, /*skipSoAResize=*/true);

  autopas::SoA<Molecule::SoAArraysType> sortedSoa;
  std::vector<std::pair<double, size_t>> projIdx;
  autopas::SortedSoAView<Molecule, MixedExtraFunctor> view(cell._particleSoABuffer.constructView(), {1.0, 0.0, 0.0},
                                                           sortedSoa, projIdx);

  auto sortedView = view.getView();
  const auto *floatPtr = sortedView.template extraBegin<float, 0>();
  const auto *intPtr = sortedView.template extraBegin<int32_t, 1>();

  // Sorted order by x is: id=20 (x=1, type 2), id=30 (x=2, type 3), id=10 (x=3, type 1).
  EXPECT_FLOAT_EQ(floatPtr[0], 20.25f);
  EXPECT_FLOAT_EQ(floatPtr[1], 30.25f);
  EXPECT_FLOAT_EQ(floatPtr[2], 10.25f);
  EXPECT_EQ(intPtr[0], -20);
  EXPECT_EQ(intPtr[1], -30);
  EXPECT_EQ(intPtr[2], -10);
}
