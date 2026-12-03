/**
 * @file LogicHandlerTest.h
 * @author Manish
 * @date 13.05.24
 */

#pragma once

#include <memory>

#include "AutoPasTestBase.h"
#include "autopas/LogicHandler.h"
#include "autopas/tuning/TuningManager.h"
#include "testingHelpers/commonTypedefs.h"

/**
 * Human-readable names for different rebuild modes.
 */
enum class rebuildMode {
  staticRebuild,
  standardDynamicRebuild,
  fastParticlesBufferRebuild,
};

class LogicHandlerTest : public AutoPasTestBase {
 public:
  std::unique_ptr<autopas::LogicHandler<Molecule>> _logicHandler;
  std::shared_ptr<autopas::TuningManager> _tuningManager;
  rebuildMode initLogicHandler();
};
