/**
 * @file TuningManagerTest.h
 * @author muehlhaeusser
 * @date 18.04.2026
 */

#pragma once

#include "AutoPasTestBase.h"
#include "autopas/tuning/Configuration.h"
#include "testingHelpers/NumThreadGuard.h"

class TuningManagerTest : public AutoPasTestBase {
 public:
  TuningManagerTest() = default;
  ~TuningManagerTest() override = default;

  /**
   * Tests that ending a tuning phase with a rejected configuration is handled correctly.
   *
   * Mimics a TuningManager with one AutoTuner trialling four configurations. The second and the final configurations
   * will be rejected.
   *
   * @param rejectIndefinitely Run the test, passing this rejectIndefinitely value to rejectConfiguration
   */
  void testEndingTuningPhaseWithRejectedConfig(bool rejectIndefinitely) const;

 private:
  /**
   * TuningManagerTest tests tuning state-machine logic on 0-3 particles; running single-threaded avoids OpenMP barrier
   * overhead across thousands of empty iterations.
   */
  NumThreadGuard _numThreadGuard{1};
};
