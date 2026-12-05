/**
 * @file FastParticlesBufferRebuildTest.cpp
 * @author Manish Mishra
 * @date 25.11.2026
 */

#include "FastParticlesBufferRebuildTest.h"

#include <cmath>

#include "../../../../src/autopas/utils/fastParticlesBufferRebuild/FPBRebuildDecider.h"
#include "../../../../src/autopas/utils/fastParticlesBufferRebuild/RebuildTimeEstimator.h"
#include "../../../../src/autopas/utils/fastParticlesBufferRebuild/RemainderTimeEstimator.h"

using namespace autopas::utils::fastParticlesBufferRebuild;

/**
 * Tests the rebuild time estimator, including collecting rebuild samples, predicting the rebuild estimate based on
 * collected samples (min: 1, max: 5), and resetting the manager to its initial empty state.
 */
TEST(FastParticlesBufferRebuildTest, testRebuildTimeEstimator) {
  RebuildTimeEstimator rebuildPredictor{};

  rebuildPredictor.addNewPoint(10);
  EXPECT_EQ(rebuildPredictor.predict(), 10);
  rebuildPredictor.addNewPoint(10);
  EXPECT_EQ(rebuildPredictor.predict(), 10);
  rebuildPredictor.addNewPoint(16);
  EXPECT_EQ(rebuildPredictor.predict(), 12);
  rebuildPredictor.addNewPoint(12);
  EXPECT_EQ(rebuildPredictor.predict(), 12);
  rebuildPredictor.addNewPoint(7);
  EXPECT_EQ(rebuildPredictor.predict(), 11);

  // Adding 6th sample, prediction will be average of last 5 samples only.
  rebuildPredictor.addNewPoint(15);
  EXPECT_EQ(rebuildPredictor.predict(), 12);

  // Testing reset function, e.g. when a new configuration is used.
  rebuildPredictor.reset();
  rebuildPredictor.addNewPoint(40);
  EXPECT_EQ(rebuildPredictor.predict(), 40);
}

/**
 * Tests the Remainder Time Estimator, including collecting samples of (numBufferParticles, remainderTraversalTime) and
 * predicting the remainder traversal time based on simple linear regression over collected samples (min: 2, max: 5).
 * Checks that the manager maintains the sum of all remainder traversal times since the last rebuild and that resetting
 * the manager restores its initial empty state.
 */
TEST(FastParticlesBufferRebuildTest, testRemainderTimeEstimator) {
  RemainderTimeEstimator remTravPredictor{};
  EXPECT_EQ(remTravPredictor.predict(10), 0);

  // First sample
  remTravPredictor.addNewPoint(10, 150);
  EXPECT_EQ(remTravPredictor.predict(15), 0);

  // another sample (x,y) with same x value is ignored and one sample point is not enough for a linear regression, so
  // expected prediction is still zero.
  remTravPredictor.addNewPoint(10, 160);
  EXPECT_EQ(remTravPredictor.predict(15), 0);

  // Second sample
  remTravPredictor.addNewPoint(20, 300);
  EXPECT_EQ(remTravPredictor.predict(30), 450);
  EXPECT_EQ(remTravPredictor.getSumRemainderTraversalTime(), 610);

  // a new sample must have a larger x value than previously seen or it will be ignored.
  remTravPredictor.addNewPoint(18, 300);
  EXPECT_EQ(remTravPredictor.predict(30), 450);

  // Third sample
  remTravPredictor.addNewPoint(30, 450);
  EXPECT_EQ(remTravPredictor.predict(40), 600);

  // Fourth sample
  remTravPredictor.addNewPoint(60, 900);
  EXPECT_EQ(remTravPredictor.predict(80), 1200);

  // Fifth sample
  remTravPredictor.addNewPoint(90, 1350);
  EXPECT_EQ(remTravPredictor.predict(100), 1500);

  // Sample 6-10, to show that only last five samples are used for prediction
  remTravPredictor.addNewPoint(150, 3000);
  remTravPredictor.addNewPoint(300, 6000);
  remTravPredictor.addNewPoint(600, 12000);
  remTravPredictor.addNewPoint(1200, 24000);
  remTravPredictor.addNewPoint(2400, 48000);

  EXPECT_EQ(remTravPredictor.predict(4000), 80000);

  // but sum contains all the samples added so far
  EXPECT_EQ(remTravPredictor.getSumRemainderTraversalTime(), 96610);

  // Testing reset
  remTravPredictor.reset();
  EXPECT_EQ(remTravPredictor.predict(10), 0);
  EXPECT_EQ(remTravPredictor.getSumRemainderTraversalTime(), 0);
}

/**
 * Tests the different functionalities of the FPBRebuildDecider, including adding samples to the rebuild estimate
 * manager and remainder traversal time estimate manager and predicting the rebuild and remainder traversal estimates.
 * Checks that the estimates are only updated when requiresRebuild() is called.
 * Checks the reset behavior of both the rebuild estimate manager and remainder traversal time estimate manager.
 */
TEST(FastParticlesBufferRebuildTest, testFPBRebuildDecider) {
  FPBRebuildDecider rebuildDecider{};

  // Steps since rebuild: 1
  unsigned int rf = 1;
  // First rebuild
  EXPECT_TRUE(std::isnan(rebuildDecider.getRebuildTimeEstimate()));
  rebuildDecider.afterRebuild(100);
  // The estimate is only updated when requiresRebuild() is called.
  EXPECT_TRUE(std::isnan(rebuildDecider.getRebuildTimeEstimate()));

  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 0.);
  rebuildDecider.afterRemainderTraversal(0, 0);
  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 0.);

  rebuildDecider.updateBufferEstimate(3);
  EXPECT_EQ(rebuildDecider.getBufferSizeEstimate(), 3);
  // Not enough remainder traversal times collected
  EXPECT_FALSE(rebuildDecider.requiresRebuild(rf));

  // Rebuild estimate is now updated.
  EXPECT_FALSE(std::isnan(rebuildDecider.getRebuildTimeEstimate()));
  EXPECT_EQ(rebuildDecider.getRebuildTimeEstimate(), 100);

  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 0.);

  // Steps since rebuild: 2
  rf++;
  rebuildDecider.afterRemainderTraversal(20, 4);
  rebuildDecider.updateBufferEstimate(4);
  EXPECT_EQ(rebuildDecider.getBufferSizeEstimate(), 5);
  // Not enough remainder traversal times collected
  EXPECT_FALSE(rebuildDecider.requiresRebuild(rf));

  EXPECT_EQ(rebuildDecider.getRebuildTimeEstimate(), 100);
  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 25);

  // Steps since rebuild: 3
  rf++;
  // second real sample (as we ignore the samples where number of buffer particles is zero)
  rebuildDecider.afterRemainderTraversal(25, 5);

  rebuildDecider.updateBufferEstimate(6);
  EXPECT_EQ(rebuildDecider.getBufferSizeEstimate(), 7);

  // Another remainder traversal with a full buffer is cheaper than a rebuild
  EXPECT_FALSE(rebuildDecider.requiresRebuild(rf));

  // Updated after the last decision
  EXPECT_EQ(rebuildDecider.getRebuildTimeEstimate(), 100);
  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 35);

  // Steps since rebuild: 4
  rf++;
  rebuildDecider.afterRemainderTraversal(35, 7);
  rebuildDecider.updateBufferEstimate(20);
  EXPECT_EQ(rebuildDecider.getBufferSizeEstimate(), 21);
  // Rebuild is cheaper than another remainder traversal with a full buffer
  EXPECT_TRUE(rebuildDecider.requiresRebuild(rf));
  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 105);

  // Rebuild
  rebuildDecider.afterRebuild(120);

  // Steps since rebuild: 1
  // Check reset behavior and updated estimate of rebuild cost
  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 0);

  rebuildDecider.updateBufferEstimate(1);
  EXPECT_EQ(rebuildDecider.getBufferSizeEstimate(), 2);
  // Not enough remainder traversal times collected
  EXPECT_FALSE(rebuildDecider.requiresRebuild(1));
  EXPECT_EQ(rebuildDecider.getRebuildTimeEstimate(), 110);
  EXPECT_EQ(rebuildDecider.getRemainderTimeEstimate(), 0);

  // Reset internal rebuild time estimator when configuration changes.
  rebuildDecider.afterConfigurationChange();
  rebuildDecider.afterRebuild(10);
  EXPECT_FALSE(rebuildDecider.requiresRebuild(1));
  EXPECT_EQ(rebuildDecider.getRebuildTimeEstimate(), 10);
}
