/**
 * @file ContainerSelectorTest.cpp
 * @author F. Gratl
 * @date 22.06.18
 */

#include "ContainerSelectorTest.h"

#include "autopas/tuning/selectors/ContainerSelector.h"
#include "testingHelpers/commonTypedefs.h"

TEST_F(ContainerSelectorTest, testSelectAndGetCurrentContainer) {
  autopas::ContainerSelectorInfo containerInfo(bBoxMin, bBoxMax, cutoff, cellSizeFactor, verletSkin, 64, 8, 8,
                                               autopas::LoadEstimatorOption::none);

  // test all individual options
  for (auto containerOp : autopas::ContainerOption::getAllOptions()) {
#ifdef AUTOPAS_ENABLE_KOKKOS
    // TODO: Remove once particles are trivially copyable, i.e. ParticleBase does not have a virtual destructor.
    if (containerOp == autopas::ContainerOption::kokkosDirectSum) {
      continue;
    }
#endif
    const auto container = autopas::ContainerSelector<ParticleFP64>::generateContainer(containerOp, containerInfo);

    EXPECT_EQ(containerOp, container->getContainerType());
  }
}