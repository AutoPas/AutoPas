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
