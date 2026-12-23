/**
 * @file KokkosDirectSumTest.cpp
 * @author Luis Gall
 * @date 12.12.2026
 *
 * Skeleton tests for KokkosDirectSum. Their main purpose is to force the instantiation of the
 * container <-> traversal pipeline (prepareTraversal's dynamic_cast, initTraversal's attribute
 * synchronization, the KokkosList sync/modify calls) against real Kokkos types, which nothing else
 * compiles so far. Functional checks of the interaction computation follow once the traversals are
 * implemented.
 */

#ifdef AUTOPAS_ENABLE_KOKKOS

#include "KokkosDirectSumTest.h"

#include <algorithm>
#include <array>
#include <utility>
#include <vector>

#include "autopas/containers/TraversalInterface.h"
#include "autopas/containers/kokkos/directSum/KokkosDirectSum.h"
#include "autopas/containers/kokkos/directSum/traversals/KokkosDsFlatTraversal.h"
#include "autopas/iterators/ContainerIterator.h"
#include "autopas/utils/ExceptionHandler.h"
#include "testAutopas/tests/utils/kokkos/KokkosTestParticle.h"
#include "testAutopas/tests/utils/kokkos/KokkosTestUtils.h"

using kokkosTestUtils::TestParticleFP32;

namespace {

/**
 * Minimal functor for the instantiation tests. It only provides the statically known attribute
 * lists that drive KokkosTraversalInterface's synchronization helpers; no pair functor logic yet.
 * @tparam Particle_T
 */
template <class Particle_T>
class MinimalTestFunctor {
 public:
  /**
   * Attributes the functor needs as inputs, synchronized to the execution space before the traversal.
   * @return needed attributes
   */
  constexpr static std::array<typename Particle_T::AttributeNames, 3> getNeededAttr() {
    return {Particle_T::AttributeNames::posX, Particle_T::AttributeNames::posY, Particle_T::AttributeNames::posZ};
  }

  /**
   * Attributes the functor computes, marked as modified after the traversal.
   * @return computed attributes
   */
  constexpr static std::array<typename Particle_T::AttributeNames, 3> getComputedAttr() {
    return {Particle_T::AttributeNames::forceX, Particle_T::AttributeNames::forceY, Particle_T::AttributeNames::forceZ};
  }
};

/**
 * Functor used by the propagation test. Its device-side computation writes deterministic forces based on the particle
 * ID, making it possible to check that the computed values reach host-side iteration.
 */
class ForceTestFunctor {
 public:
  using AttributeNames = TestParticleFP32::AttributeNames;

  constexpr static std::array<AttributeNames, 2> getNeededAttr() { return {AttributeNames::posX, AttributeNames::id}; }

  constexpr static std::array<AttributeNames, 3> getComputedAttr() {
    return {AttributeNames::forceX, AttributeNames::forceY, AttributeNames::forceZ};
  }

  template <class List_T>
  KOKKOS_INLINE_FUNCTION void apply(const List_T &list, size_t i) const {
    const auto id = list.template operator()<AttributeNames::id, true>(i);
    list.template operator()<AttributeNames::forceX, true>(i) = static_cast<float>(id) + 0.25f;
    list.template operator()<AttributeNames::forceY, true>(i) = static_cast<float>(id) + 0.5f;
    list.template operator()<AttributeNames::forceZ, true>(i) = static_cast<float>(id) + 0.75f;
  }
};

/**
 * Test traversal that performs the functor's computation on the owned particles. The regular flat traversal is still
 * a no-op, so this local traversal supplies the device-side writes needed by the propagation test.
 */
class ForceWritingTraversal
    : public autopas::KokkosDsFlatTraversal<TestParticleFP32, ForceTestFunctor, kokkosTestUtils::DeviceExecSpace> {
 public:
  using Base = autopas::KokkosDsFlatTraversal<TestParticleFP32, ForceTestFunctor, kokkosTestUtils::DeviceExecSpace>;

  ForceWritingTraversal(ForceTestFunctor &functor, autopas::DataLayoutOption dataLayout)
      : Base(functor, dataLayout, /*useNewton3*/ false) {}

 protected:
  void performTraversal(const autopas::utils::kokkos::KokkosList<TestParticleFP32> &listA,
                        const autopas::utils::kokkos::KokkosList<TestParticleFP32> &listB) override {
    // Direct-sum traversals compute owned particles; listB contains the halo input particles.
    writeForces(listA);
    Kokkos::fence();
  }

 private:
  static void writeForces(const autopas::utils::kokkos::KokkosList<TestParticleFP32> &list) {
    auto functor = ForceTestFunctor{};
    Kokkos::parallel_for(
        "ForceWritingTraversal::writeForces", Kokkos::RangePolicy<kokkosTestUtils::DeviceExecSpace>(0, list.size()),
        KOKKOS_LAMBDA(const size_t i) { functor.apply(list, i); });
  }
};

/**
 * Traversal that is intentionally not compatible with KokkosDirectSum, i.e. not a
 * DsKokkosTraversalInterface, to exercise the container's rejection path.
 */
class IncompatibleTraversal : public autopas::TraversalInterface {
 public:
  IncompatibleTraversal() : TraversalInterface(autopas::DataLayoutOption::aos, false) {}

  [[nodiscard]] autopas::TraversalOption getTraversalType() const override {
    return autopas::TraversalOption::ds_sequential;
  }

  [[nodiscard]] bool isApplicableToDomain() const override { return true; }

  void initTraversal() override {}

  void traverseParticles() override {}

  void endTraversal() override {}
};

/**
 * Creates a container with the given data layout and the default test box.
 * @param dataLayout
 * @return container
 */
auto makeContainer(autopas::DataLayoutOption dataLayout) {
  const std::array<double, 3> boxMin{0., 0., 0.};
  const std::array<double, 3> boxMax{10., 10., 10.};
  return autopas::KokkosDirectSum<TestParticleFP32>(dataLayout, boxMin, boxMax, /*cutoff*/ 1., /*skin*/ 0.);
}

/**
 * Creates the ds_kokkos_flat traversal for the MinimalTestFunctor.
 * @param functor
 * @param dataLayout
 * @return traversal
 */
auto makeTraversal(MinimalTestFunctor<TestParticleFP32> &functor, autopas::DataLayoutOption dataLayout) {
  return autopas::KokkosDsFlatTraversal<TestParticleFP32, MinimalTestFunctor<TestParticleFP32>,
                                        kokkosTestUtils::DeviceExecSpace>(functor, dataLayout, /*useNewton3*/ false);
}

}  // namespace

/**
 * Runs the full container -> traversal pipeline with an owned and a halo particle. The traversal's
 * traverseParticles() is still a no-op, so this checks the wiring, not the interaction computation:
 * the container passes its particle lists to the traversal and initTraversal() synchronizes the
 * functor's needed attributes to the device.
 */
TEST_F(KokkosDirectSumTest, testComputeInteractionsWiring) {
  for (auto dataLayout : {autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos}) {
    auto container = makeContainer(dataLayout);

    // checkInBox is disabled because the box helpers require position and box to have the same
    // element type, which Kokkos particles (Kokkos::Array<float, 3> positions) do not fulfill.
    container.addParticle<false>(TestParticleFP32({{1., 1., 1.}}, {{0., 0., 0.}}, 0));
    container.addHaloParticle<false>(
        TestParticleFP32({{-1., 1., 1.}}, {{0., 0., 0.}}, 1, autopas::OwnershipState::halo));

    ASSERT_EQ(container.size(), 2u);

    MinimalTestFunctor<TestParticleFP32> functor;
    auto traversal = makeTraversal(functor, dataLayout);

    container.computeInteractions(&traversal);

    EXPECT_TRUE(traversal.hasOwnedParticles());
    EXPECT_TRUE(traversal.hasHaloParticles());
  }
}

/**
 * Regression test for iteration across the owned and halo lists. The owned-to-halo transition must return the halo
 * particle rather than repeating the last owned particle.
 */
TEST_F(KokkosDirectSumTest, testIteratorAcrossOwnedAndHaloLists) {
  for (auto dataLayout : {autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos}) {
    auto container = makeContainer(dataLayout);
    container.addParticle<false>(TestParticleFP32({{1., 1., 1.}}, {{0., 0., 0.}}, 0));
    container.addHaloParticle<false>(
        TestParticleFP32({{-1., 1., 1.}}, {{0., 0., 0.}}, 1, autopas::OwnershipState::halo));

    std::vector<unsigned int> iteratedIds;
    for (auto iter = container.begin(); iter.isValid(); ++iter) {
      iteratedIds.push_back(iter->getID());
    }
    std::sort(iteratedIds.begin(), iteratedIds.end());

    EXPECT_EQ(iteratedIds, (std::vector<unsigned int>{0, 1}));
  }
}

/**
 * Runs a device-side functor computation before host iteration and checks that its force updates are propagated to the
 * particles returned by the iterator. The halo particle is still visited, but only owned particles are computed.
 */
TEST_F(KokkosDirectSumTest, testComputeInteractionsPropagatesFunctorChangesToIterator) {
  for (auto dataLayout : {autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos}) {
    auto container = makeContainer(dataLayout);
    container.addParticle<false>(TestParticleFP32({{1., 1., 1.}}, {{0., 0., 0.}}, 0));
    container.addHaloParticle<false>(
        TestParticleFP32({{-1., 1., 1.}}, {{0., 0., 0.}}, 1, autopas::OwnershipState::halo));

    ForceTestFunctor functor;
    ForceWritingTraversal traversal(functor, dataLayout);
    container.computeInteractions(&traversal);

    std::vector<std::pair<unsigned int, std::array<float, 3>>> iteratedParticles;
    for (auto iter = container.begin(); iter.isValid(); ++iter) {
      const auto &force = iter->getF();
      iteratedParticles.emplace_back(iter->getID(), std::array<float, 3>{force[0], force[1], force[2]});
    }
    std::sort(iteratedParticles.begin(), iteratedParticles.end(),
              [](const auto &lhs, const auto &rhs) { return lhs.first < rhs.first; });

    ASSERT_EQ(iteratedParticles.size(), 2u);
    EXPECT_EQ(iteratedParticles[0].first, 0u);
    EXPECT_EQ(iteratedParticles[1].first, 1u);

    // ID 0 is the owned particle and must contain the values written by the device functor.
    EXPECT_FLOAT_EQ(iteratedParticles[0].second[0], 0.25f);
    EXPECT_FLOAT_EQ(iteratedParticles[0].second[1], 0.5f);
    EXPECT_FLOAT_EQ(iteratedParticles[0].second[2], 0.75f);

    // The halo particle is an input to the traversal and retains its initial zero force.
    EXPECT_FLOAT_EQ(iteratedParticles[1].second[0], 0.f);
    EXPECT_FLOAT_EQ(iteratedParticles[1].second[1], 0.f);
    EXPECT_FLOAT_EQ(iteratedParticles[1].second[2], 0.f);
  }
}

/**
 * Deleting a particle marks it as a dummy without removing it from its list. Check both the owned and halo lists and
 * both data layouts.
 */
TEST_F(KokkosDirectSumTest, testDeleteParticleMarksOwnedAndHaloParticlesAsDummy) {
  for (auto dataLayout : {autopas::DataLayoutOption::soa, autopas::DataLayoutOption::aos}) {
    auto container = makeContainer(dataLayout);
    for (unsigned int id = 0; id < 3; ++id) {
      container.addParticle<false>(TestParticleFP32({{1., 1., 1.}}, {{0., 0., 0.}}, id));
    }
    for (unsigned int id = 3; id < 5; ++id) {
      container.addHaloParticle<false>(
          TestParticleFP32({{-1., 1., 1.}}, {{0., 0., 0.}}, id, autopas::OwnershipState::halo));
    }

    // Owned particle 1 and halo particle 3 are deleted by their indices in their respective lists.
    container.deleteParticle(0, 1);
    container.deleteParticle(1, 0);

    std::vector<unsigned int> dummyIds;
    for (auto iter = container.begin(autopas::IteratorBehavior::ownedOrHaloOrDummy); iter.isValid(); ++iter) {
      if (iter->isDummy()) {
        dummyIds.push_back(iter->getID());
      }
    }
    std::sort(dummyIds.begin(), dummyIds.end());
    EXPECT_EQ(dummyIds, (std::vector<unsigned int>{1, 3}));

    std::vector<unsigned int> aliveIds;
    for (auto iter = container.begin(autopas::IteratorBehavior::ownedOrHalo); iter.isValid(); ++iter) {
      aliveIds.push_back(iter->getID());
    }
    std::sort(aliveIds.begin(), aliveIds.end());
    EXPECT_EQ(aliveIds, (std::vector<unsigned int>{0, 2, 4}));

    // Deletion only marks particles; it does not remove them from the container.
    EXPECT_EQ(container.size(), 5u);
  }
}

/**
 * A traversal that is not a DsKokkosTraversalInterface must be rejected by the container.
 */
TEST_F(KokkosDirectSumTest, testComputeInteractionsIncompatibleTraversalThrows) {
  autopas::utils::ExceptionHandler::setBehavior(autopas::utils::ExceptionBehavior::throwException);

  auto container = makeContainer(autopas::DataLayoutOption::soa);
  IncompatibleTraversal traversal;

  EXPECT_THROW(container.computeInteractions(&traversal), autopas::utils::ExceptionHandler::AutoPasException);
}

/**
 * Calling initTraversal() without the container having set the particle lists must be rejected.
 */
TEST_F(KokkosDirectSumTest, testInitTraversalWithoutParticleListsThrows) {
  autopas::utils::ExceptionHandler::setBehavior(autopas::utils::ExceptionBehavior::throwException);

  MinimalTestFunctor<TestParticleFP32> functor;
  auto traversal = makeTraversal(functor, autopas::DataLayoutOption::soa);

  ASSERT_FALSE(traversal.hasOwnedParticles());
  ASSERT_FALSE(traversal.hasHaloParticles());

  EXPECT_THROW(traversal.initTraversal(), autopas::utils::ExceptionHandler::AutoPasException);
}

#endif
