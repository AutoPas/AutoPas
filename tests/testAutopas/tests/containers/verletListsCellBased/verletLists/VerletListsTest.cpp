/**
 * @file VerletListsTest.cpp
 * @author seckler
 * @date 19.04.18
 */

#include "VerletListsTest.h"

#include <algorithm>

#include "autopas/containers/verletListsCellBased/verletLists/VerletLists.h"
#include "autopas/containers/verletListsCellBased/verletLists/traversals/VLListIntersectionTraversal.h"
#include "autopas/containers/verletListsCellBased/verletLists/traversals/VLListIterationC27Traversal.h"
#include "autopas/containers/verletListsCellBased/verletLists/traversals/VLListIterationTraversal.h"
#include "autopas/containers/verletListsCellBased/verletLists/traversals/VLPairListIterationTraversal.h"
#include "autopas/particles/OwnershipState.h"
#include "autopas/tuning/Configuration.h"
#include "mocks/MockPairwiseFunctor.h"
#include "mocks/MockTriwiseFunctor.h"
#include "molecularDynamicsLibrary/LJFunctor.h"

using ::testing::_;
using ::testing::AtLeast;
using ::testing::Each;
using ::testing::Eq;
using ::testing::Invoke;
using ::testing::Values;

TEST_P(VerletListsTest, testVerletListBuildAndIterate) {
  std::array<double, 3> min = {1, 1, 1};
  std::array<double, 3> max = {3, 3, 3};
  double cutoff = 1.;
  double skin = 0.2;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA, cellSizeFactor);

  std::array<double, 3> r = {2, 2, 2};
  ParticleFP64 p(r, {0., 0., 0.}, 0);
  verletLists.addParticle(p);
  std::array<double, 3> r2 = {1.5, 2, 2};
  ParticleFP64 p2(r2, {0., 0., 0.}, 1);
  verletLists.addParticle(p2);

  MockPairwiseFunctor<ParticleFP64> emptyFunctor;
  EXPECT_CALL(emptyFunctor, AoSFunctor(_, _, newton3)).Times(newton3 ? 1 : 2);

  autopas::VLListIterationTraversal<FPCell, MPairwiseFunctor> verletTraversal(emptyFunctor,
                                                                              autopas::DataLayoutOption::aos, newton3);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);

  auto &list = verletLists.getNeighborList();

  EXPECT_EQ(list.size(), 2);
  size_t partners = 0;
  for (size_t i = 0; i < list.size(); ++i) {
    partners += list.count(i);
  }
  if (newton3) {
    EXPECT_EQ(partners, 1);
  } else {
    EXPECT_EQ(partners, 2);
  }
}

TEST_P(VerletListsTest, testVerletListInSkin) {
  std::array<double, 3> min = {1, 1, 1};
  std::array<double, 3> max = {3, 3, 3};
  double cutoff = 1.;
  double skin = 0.2;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA, cellSizeFactor);

  std::array<double, 3> r = {1.4, 2, 2};
  ParticleFP64 p(r, {0., 0., 0.}, 0);
  verletLists.addParticle(p);
  std::array<double, 3> r2 = {2.5, 2, 2};
  ParticleFP64 p2(r2, {0., 0., 0.}, 1);
  verletLists.addParticle(p2);

  MockPairwiseFunctor<ParticleFP64> mockFunctor;
  EXPECT_CALL(mockFunctor, AoSFunctor(_, _, newton3)).Times(newton3 ? 1 : 2);

  autopas::VLListIterationTraversal<FPCell, MPairwiseFunctor> verletTraversal(mockFunctor,
                                                                              autopas::DataLayoutOption::aos, newton3);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);

  auto &list = verletLists.getNeighborList();

  EXPECT_EQ(list.size(), 2);
  size_t partners = 0;
  for (size_t i = 0; i < list.size(); ++i) {
    partners += list.count(i);
  }
  if (newton3) {
    EXPECT_EQ(partners, 1);
  } else {
    EXPECT_EQ(partners, 2);
  }
}

TEST_P(VerletListsTest, testVerletListBuildTwice) {
  std::array<double, 3> min = {1, 1, 1};
  std::array<double, 3> max = {3, 3, 3};
  double cutoff = 1.;
  double skin = 0.2;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA, cellSizeFactor);

  std::array<double, 3> r = {2, 2, 2};
  ParticleFP64 p(r, {0., 0., 0.}, 0);
  verletLists.addParticle(p);
  std::array<double, 3> r2 = {1.5, 2, 2};
  ParticleFP64 p2(r2, {0., 0., 0.}, 1);
  verletLists.addParticle(p2);

  MockPairwiseFunctor<ParticleFP64> emptyFunctor;
  EXPECT_CALL(emptyFunctor, AoSFunctor(_, _, newton3)).Times(AtLeast(newton3 ? 1 : 2));

  autopas::VLListIterationTraversal<FPCell, MPairwiseFunctor> verletTraversal(emptyFunctor,
                                                                              autopas::DataLayoutOption::aos, newton3);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);
  auto &list = verletLists.getNeighborList();

  EXPECT_EQ(list.size(), 2);
  size_t partners = 0;
  for (size_t i = 0; i < list.size(); ++i) {
    partners += list.count(i);
  }
  if (newton3) {
    EXPECT_EQ(partners, 1);
  } else {
    EXPECT_EQ(partners, 2);
  }
}

TEST_P(VerletListsTest, testVerletListBuildFarAway) {
  std::array<double, 3> min = {1, 1, 1};
  std::array<double, 3> max = {5, 5, 5};
  double cutoff = 1.;
  double skin = 0.2;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA, cellSizeFactor);

  std::array<double, 3> r = {2, 2, 2};
  ParticleFP64 p(r, {0., 0., 0.}, 0);
  verletLists.addParticle(p);

  std::array<double, 3> r2 = {1.5, 2, 2};
  ParticleFP64 p2(r2, {0., 0., 0.}, 1);
  verletLists.addParticle(p2);

  std::array<double, 3> r3 = {4.5, 4.5, 4.5};
  ParticleFP64 p3(r3, {0., 0., 0.}, 2);
  verletLists.addParticle(p3);

  MockPairwiseFunctor<ParticleFP64> emptyFunctor;
  EXPECT_CALL(emptyFunctor, AoSFunctor(_, _, newton3)).Times(AtLeast(newton3 ? 1 : 2));

  autopas::VLListIterationTraversal<FPCell, MPairwiseFunctor> verletTraversal(emptyFunctor,
                                                                              autopas::DataLayoutOption::aos, newton3);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);

  auto &list = verletLists.getNeighborList();

  ASSERT_EQ(list.size(), 3);
  size_t partners = 0;
  for (size_t i = 0; i < list.size(); ++i) {
    partners += list.count(i);
  }
  if (newton3) {
    EXPECT_EQ(partners, 1);
  } else {
    EXPECT_EQ(partners, 2);
  }
}

TEST_P(VerletListsTest, testVerletListBuildHalo) {
  std::array<double, 3> min = {1, 1, 1};
  std::array<double, 3> max = {3, 3, 3};
  double cutoff = 1.;
  double skin = 0.2;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA, cellSizeFactor);

  std::array<double, 3> r = {0.9, 0.9, 0.9};
  ParticleFP64 p(r, {0., 0., 0.}, 0, autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p);
  std::array<double, 3> r2 = {1.1, 1.1, 1.1};
  ParticleFP64 p2(r2, {0., 0., 0.}, 1);
  verletLists.addParticle(p2);

  MockPairwiseFunctor<ParticleFP64> emptyFunctor;
  EXPECT_CALL(emptyFunctor, AoSFunctor(_, _, newton3)).Times(AtLeast(newton3 ? 1 : 2));

  autopas::VLListIterationTraversal<FPCell, MPairwiseFunctor> verletTraversal(emptyFunctor,
                                                                              autopas::DataLayoutOption::aos, newton3);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);
  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);

  auto &list = verletLists.getNeighborList();

  ASSERT_EQ(list.size(), 2);
  size_t partners = 0;
  for (size_t i = 0; i < list.size(); ++i) {
    partners += list.count(i);
  }
  if (newton3) {
    EXPECT_EQ(partners, 1);
  } else {
    EXPECT_EQ(partners, 2);
  }
}

template <class Container, class Particle_T>
bool moveUpdateAndExpectEqual(Container &container, Particle_T &particle, const std::array<double, 3> &newPosition) {
  particle.setR(newPosition);
  bool updated = container.updateHaloParticle(particle);
  if (updated) {
    auto iter = container.begin();
    auto r = iter->getR();
    EXPECT_THAT(r, Eq(newPosition));
  }
  return updated;
}

TEST_P(VerletListsTest, testUpdateHaloParticle) {
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists({0., 0., 0.}, {10., 10., 10.}, 2., 0.3,
                                                 autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA,
                                                 cellSizeFactor);

  ParticleFP64 p({-.04, 10.04, -.04}, {0., 0., 0.}, 1, autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p);

  // test same position, change velocity
  p.setV({.1, .1, .1});

  EXPECT_TRUE(verletLists.updateHaloParticle(p));

  {
    auto iter = verletLists.begin();
    auto v = iter->getV();
    EXPECT_THAT(v, Each(0.1));
  }

  // test different position, same cell
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {-.02, 10.04, -.04}));

  // test different position, neighboring cells
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {.04, 10.04, -.04}));
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {-.04, 9.96, -.04}));
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {-.04, 10.04, .04}));
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {-.04, 9.96, .04}));
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {.04, 10.04, .04}));
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {.04, 9.96, -.04}));
  EXPECT_TRUE(moveUpdateAndExpectEqual(verletLists, p, {.04, 9.96, .04}));

  // check for particle with wrong id
  ParticleFP64 p2({-.1, -.1, -.1}, {0., 0., 0.}, 2, autopas::OwnershipState::halo);
  EXPECT_FALSE(verletLists.updateHaloParticle(p2));

  // test move far, expect throw
  EXPECT_FALSE(moveUpdateAndExpectEqual(verletLists, p, {3, 3, 3}));

  // test particles at intermediate positions (not at corners)
  ParticleFP64 p3({-1., 4., 2.}, {0., 0., 0.}, 3, autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p3);
  EXPECT_TRUE(verletLists.updateHaloParticle(p3));
  ParticleFP64 p4({4., 10.2, 2.}, {0., 0., 0.}, 4, autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p4);
  EXPECT_TRUE(verletLists.updateHaloParticle(p4));
  ParticleFP64 p5({5., 4., 10.2}, {0., 0., 0.}, 5, autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p5);
  EXPECT_TRUE(verletLists.updateHaloParticle(p5));
}

TEST_P(VerletListsTest, LoadExtractSoA) {
  const double cutoff = 2.;
  double skin = 0.3;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<ParticleFP64> verletLists({0., 0., 0.}, {10., 10., 10.}, cutoff, skin,
                                                 autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA,
                                                 cellSizeFactor);

  ParticleFP64 p({-.1, 10.1, -.1}, {0., 0., 0.}, 1, autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p);
  const size_t dimWithHalo = 10 / ((cutoff + skin) * cellSizeFactor) + 2ul;

  MockPairwiseFunctor<ParticleFP64> mockFunctor;

  autopas::VLListIterationTraversal<FPCell, MPairwiseFunctor> verletTraversal(mockFunctor,
                                                                              autopas::DataLayoutOption::soa, newton3);
  const size_t numCells = dimWithHalo * dimWithHalo * dimWithHalo;
  EXPECT_CALL(mockFunctor, SoALoader(testing::An<autopas::FullParticleCell<ParticleFP64> &>(), _, _, _))
      .Times(numCells);
  EXPECT_CALL(mockFunctor, SoAExtractor(testing::An<autopas::FullParticleCell<ParticleFP64> &>(), _, _))
      .Times(numCells);
  EXPECT_CALL(mockFunctor, SoAFunctorVerlet(_, _, _, _)).Times(1);

  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);
}

/**
 * This test is only here to assure stuff compiles with the actual functor and does not crash during execution.
 */
TEST_P(VerletListsTest, LoadExtractSoALJ) {
  const double cutoff = 2.;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<Molecule> verletLists({0., 0., 0.}, {10., 10., 10.}, cutoff, 0.3 /*skin*/,
                                             autopas::VerletLists<Molecule>::BuildVerletListType::VerletSoA,
                                             cellSizeFactor);

  Molecule p({-.1, 10.1, -.1}, {0., 0., 0.}, 1, 0);
  p.setOwnershipState(autopas::OwnershipState::halo);
  verletLists.addHaloParticle(p);
  LJFunctorType<> ljFunctor(cutoff);
  ljFunctor.setParticleProperties(1., 1.);
  autopas::VLListIterationTraversal<FMCell, LJFunctorType<>> verletTraversal(ljFunctor, autopas::DataLayoutOption::soa,
                                                                             newton3);

  verletLists.rebuildNeighborLists(&verletTraversal);
  verletLists.computeInteractions(&verletTraversal);
}

TEST_P(VerletListsTest, SoAvsAoSLJ) {
  const double cutoff = 2.;
  auto [cellSizeFactor, newton3] = GetParam();
  autopas::VerletLists<Molecule> verletLists1({0., 0., 0.}, {10., 10., 10.}, cutoff, 0.01,
                                              autopas::VerletLists<Molecule>::BuildVerletListType::VerletSoA,
                                              cellSizeFactor);

  autopas::VerletLists<Molecule> verletLists2({0., 0., 0.}, {10., 10., 10.}, cutoff, 0.01,
                                              autopas::VerletLists<Molecule>::BuildVerletListType::VerletSoA,
                                              cellSizeFactor);

  Molecule defaultParticle({0., 0., 0.}, {0., 0., 0.}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(verletLists1, defaultParticle, verletLists1.getBoxMin(),
                                                           verletLists1.getBoxMax(), 100);
  autopas::generators::UniformGenerator::fillWithParticles(verletLists2, defaultParticle, verletLists2.getBoxMin(),
                                                           verletLists2.getBoxMax(), 100);
  LJFunctorType<> ljFunctor(cutoff);
  ljFunctor.setParticleProperties(1., 1.);
  autopas::VLListIterationTraversal<FMCell, LJFunctorType<>> verletTraversal1(ljFunctor, autopas::DataLayoutOption::aos,
                                                                              newton3);
  autopas::VLListIterationTraversal<FMCell, LJFunctorType<>> soaTraversal(ljFunctor, autopas::DataLayoutOption::soa,
                                                                          newton3);
  verletLists1.rebuildNeighborLists(&verletTraversal1);
  verletLists2.rebuildNeighborLists(&soaTraversal);
  verletLists1.computeInteractions(&verletTraversal1);
  verletLists2.computeInteractions(&soaTraversal);

  auto iter1 = verletLists1.begin();
  auto iter2 = verletLists2.begin();

  for (; iter1.isValid() && iter2.isValid(); ++iter1, ++iter2) {
    for (unsigned int dim = 0; dim < 3; dim++) {
      ASSERT_NEAR(iter1->getR()[dim], iter2->getR()[dim], fabs(iter1->getR()[dim] * 1e-7));
      EXPECT_NEAR(iter1->getF()[dim], iter2->getF()[dim], fabs(iter1->getF()[dim] * 1e-7));
    }
  }
  EXPECT_FALSE(iter1.isValid());
  EXPECT_FALSE(iter2.isValid());
}

/**
 * This test checks that the pair list is built correctly and that the pair traversal iterates over all pairs in the
 * list.
 */
TEST_P(VerletListsTest, testPairVerletListBuildAndIterate) {
  constexpr std::array<double, 3> min = {1, 1, 1};
  constexpr std::array<double, 3> max = {3, 3, 3};
  constexpr double cutoff = 1.;
  constexpr double skin = 0.2;
  auto [cellSizeFactor, newton3] = GetParam();
  // VLPairListIterationTraversal only supports non-Newton3
  if (newton3) {
    return;
  }
  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletSoA, cellSizeFactor);

  // 3 particles mutually within cutoff + skin
  const ParticleFP64 p0({1.5, 1.5, 1.5}, {0., 0., 0.}, 0);
  const ParticleFP64 p1({1.6, 1.5, 1.5}, {0., 0., 0.}, 1);
  const ParticleFP64 p2({1.5, 1.6, 1.5}, {0., 0., 0.}, 2);
  verletLists.addParticle(p0);
  verletLists.addParticle(p1);
  verletLists.addParticle(p2);

  std::vector<std::array<size_t, 3>> observedTriplets;
  MockTriwiseFunctor<ParticleFP64> mockFunctor;
  EXPECT_CALL(mockFunctor, AoSFunctor(_, _, _, false))
      .Times(3)
      .WillRepeatedly(
          [&observedTriplets](const ParticleFP64 &i, const ParticleFP64 &j, const ParticleFP64 &k, bool /*newton3*/) {
            const size_t idI = i.getID();
            const size_t idJ = j.getID();
            const size_t idK = k.getID();
            const auto [minJK, maxJK] = std::minmax(idJ, idK);
            AUTOPAS_OPENMP(critical) { observedTriplets.push_back({idI, minJK, maxJK}); }
          });

  autopas::VLPairListIterationTraversal<FPCell, MockTriwiseFunctor<ParticleFP64>> pairTraversal(
      mockFunctor, autopas::DataLayoutOption::aos, false);
  verletLists.rebuildNeighborLists(&pairTraversal);
  verletLists.prepareForTraversal(&pairTraversal);
  verletLists.computeInteractions(&pairTraversal);

  const std::vector<std::array<size_t, 3>> expectedTriplets = {
      {0, 1, 2},
      {1, 0, 2},
      {2, 0, 1},
  };

  // Validate particle IDs observed by the functor (independent of traversal order)
  std::ranges::sort(observedTriplets);
  EXPECT_EQ(observedTriplets, expectedTriplets);

  // Validate the stored CRS pair list contents directly (independent of insertion order)
  const auto &particleToIndex = verletLists.getParticleIndex();
  ASSERT_EQ(particleToIndex.size(), 3);
  std::vector<size_t> indexToId(particleToIndex.size());
  for (const auto &[ptr, idx] : particleToIndex) {
    ASSERT_LT(idx, indexToId.size());
    indexToId[idx] = ptr->getID();
  }

  const auto &pairList = verletLists.getNeighborPairsList();
  ASSERT_EQ(pairList.size(), 3);
  std::vector<std::array<size_t, 3>> storedTriplets;
  for (size_t i = 0; i < pairList.size(); ++i) {
    for (const auto &[jIdx, kIdx] : pairList.getNeighborPairs(i)) {
      ASSERT_LT(jIdx, pairList.size());
      ASSERT_LT(kIdx, pairList.size());
      const auto [minJK, maxJK] = std::minmax(indexToId[jIdx], indexToId[kIdx]);
      storedTriplets.push_back({indexToId[i], minJK, maxJK});
    }
  }
  std::ranges::sort(storedTriplets);
  EXPECT_EQ(storedTriplets, expectedTriplets);
}

/**
 * Verifies that prepareForTraversal() lazily prepares triwise list structures (halo-halo edges and sorted lists for
 * vl_list_intersection, re-oriented lists for vl_list_iteration_c27, and pair lists for vl_pair_list_iteration),
 * returns true iff list rebuilding or preparation work was performed, preserves correctness across state transitions,
 * and that triwise VerletLists configurations reject SoA while pairwise VL still allows SoA.
 */
TEST_F(VerletListsTest, testPrepareForTriwiseAfterPairwiseRebuildAndSoACompatibility) {
  constexpr std::array<double, 3> min = {1., 1., 1.};
  constexpr std::array<double, 3> max = {3., 3., 3.};
  constexpr double cutoff = 1.;
  constexpr double skin = 0.2;

  autopas::VerletLists<ParticleFP64> verletLists(
      min, max, cutoff, skin, autopas::VerletLists<ParticleFP64>::BuildVerletListType::VerletAoS, 1.0);

  // 1 owned particle near the boundary + 2 halo particles all mutually within cutoff + skin.
  // Finding this triplet with vl_list_intersection requires halo-halo edges + sorted neighbor lists.
  const ParticleFP64 pOwned({1.1, 1.5, 1.5}, {0., 0., 0.}, 0);
  ParticleFP64 pHalo1({0.8, 1.5, 1.5}, {0., 0., 0.}, 1);
  ParticleFP64 pHalo2({0.8, 1.7, 1.5}, {0., 0., 0.}, 2);
  pHalo1.setOwnershipState(autopas::OwnershipState::halo);
  pHalo2.setOwnershipState(autopas::OwnershipState::halo);
  verletLists.addParticle(pOwned);
  verletLists.addHaloParticle(pHalo1);
  verletLists.addHaloParticle(pHalo2);

  // First rebuild for a standard pairwise traversal (no halo-halo edges, no pair list).
  MockPairwiseFunctor<ParticleFP64> mockPairwise;
  autopas::VLListIterationTraversal<FPCell, MockPairwiseFunctor<ParticleFP64>> pairwiseTraversal(
      mockPairwise, autopas::DataLayoutOption::aos, false);
  verletLists.rebuildNeighborLists(&pairwiseTraversal);
  EXPECT_FALSE(verletLists.prepareForTraversal(&pairwiseTraversal));

  // Lazily prepare and run vl_list_intersection: must report work done and find (owned, halo1, halo2) once.
  MockTriwiseFunctor<ParticleFP64> mockTriwise;
  EXPECT_CALL(mockTriwise, AoSFunctor(_, _, _, false)).Times(1);
  autopas::VLListIntersectionTraversal<FPCell, MockTriwiseFunctor<ParticleFP64>> intersectionTraversal(
      mockTriwise, autopas::DataLayoutOption::aos, false);
  EXPECT_TRUE(verletLists.prepareForTraversal(&intersectionTraversal));
  EXPECT_FALSE(verletLists.prepareForTraversal(&intersectionTraversal));
  verletLists.computeInteractions(&intersectionTraversal);

  // Transition to vl_list_iteration_c27 (clears halo lists), then back to vl_list_intersection:
  // must detect that halo lists were cleared, rebuild, and still find the (owned, halo1, halo2) triplet.
  const auto cellsPerDim = verletLists.getCellsPerDimension();
  autopas::VLListIterationC27Traversal<FPCell, MockTriwiseFunctor<ParticleFP64>> c27Traversal(
      mockTriwise, autopas::DataLayoutOption::aos, false, cellsPerDim);
  EXPECT_TRUE(verletLists.prepareForTraversal(&c27Traversal));
  EXPECT_FALSE(verletLists.prepareForTraversal(&c27Traversal));

  EXPECT_CALL(mockTriwise, AoSFunctor(_, _, _, false)).Times(1);
  EXPECT_TRUE(verletLists.prepareForTraversal(&intersectionTraversal));
  verletLists.computeInteractions(&intersectionTraversal);

  // Transitioning from vl_list_intersection back to pairwise vl_list_iteration must strip halo-halo edges.
  EXPECT_CALL(mockPairwise, AoSFunctor(_, _, false)).Times(4);  // (owned, halo1/2) and (halo1/2, owned), NO halo-halo
  EXPECT_TRUE(verletLists.prepareForTraversal(&pairwiseTraversal));
  verletLists.computeInteractions(&pairwiseTraversal);

  // Lazily prepare and run vl_pair_list_iteration: must report work done once and find the triplet once.
  EXPECT_CALL(mockTriwise, AoSFunctor(_, _, _, false)).Times(1);
  autopas::VLPairListIterationTraversal<FPCell, MockTriwiseFunctor<ParticleFP64>> pairTraversal(
      mockTriwise, autopas::DataLayoutOption::aos, false);
  EXPECT_TRUE(verletLists.prepareForTraversal(&pairTraversal));
  EXPECT_FALSE(verletLists.prepareForTraversal(&pairTraversal));
  verletLists.computeInteractions(&pairTraversal);

  // Triwise VerletLists traversals only support AoS for now; pairwise vl_list_iteration(_c27) still supports SoA.
  for (const auto traversal :
       {autopas::TraversalOption::vl_list_iteration, autopas::TraversalOption::vl_list_iteration_c27,
        autopas::TraversalOption::vl_list_intersection, autopas::TraversalOption::vl_pair_list_iteration}) {
    const auto n3 = (traversal == autopas::TraversalOption::vl_list_iteration_c27) ? autopas::Newton3Option::enabled
                                                                                   : autopas::Newton3Option::disabled;
    const autopas::Configuration triwiseAoS{autopas::ContainerOption::verletLists,
                                            1.0,
                                            traversal,
                                            autopas::LoadEstimatorOption::none,
                                            autopas::DataLayoutOption::aos,
                                            n3,
                                            autopas::InteractionTypeOption::triwise,
                                            autopas::VectorizationPatternOption::NA};
    EXPECT_TRUE(triwiseAoS.hasCompatibleValues()) << "Expected triwise AoS to be valid for " << traversal;

    const autopas::Configuration triwiseSoA{autopas::ContainerOption::verletLists,
                                            1.0,
                                            traversal,
                                            autopas::LoadEstimatorOption::none,
                                            autopas::DataLayoutOption::soa,
                                            n3,
                                            autopas::InteractionTypeOption::triwise,
                                            autopas::VectorizationPatternOption::p1xVec};
    EXPECT_FALSE(triwiseSoA.hasCompatibleValues()) << "Expected triwise SoA to be rejected for " << traversal;
  }

  for (const auto traversal :
       {autopas::TraversalOption::vl_list_iteration, autopas::TraversalOption::vl_list_iteration_c27}) {
    const autopas::Configuration pairwiseSoA{autopas::ContainerOption::verletLists,
                                             1.0,
                                             traversal,
                                             autopas::LoadEstimatorOption::none,
                                             autopas::DataLayoutOption::soa,
                                             autopas::Newton3Option::disabled,
                                             autopas::InteractionTypeOption::pairwise,
                                             autopas::VectorizationPatternOption::p1xVec};
    EXPECT_TRUE(pairwiseSoA.hasCompatibleValues()) << "Expected pairwise SoA to remain valid for " << traversal;
  }
}

INSTANTIATE_TEST_SUITE_P(Generated, VerletListsTest, ::testing::Combine(Values(1.0, 2.0), Values(true, false)),
                         VerletListsTest::PrintToStringParamName());