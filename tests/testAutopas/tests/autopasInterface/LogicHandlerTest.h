/**
 * @file LogicHandlerTest.h
 * @author Manish
 * @date 13.05.24
 */

#pragma once

#include "AutoPasTestBase.h"
#include "autopas/LogicHandler.h"
#include "autopas/tuning/TuningManager.h"
#include "testingHelpers/commonTypedefs.h"

class LogicHandlerTest : public AutoPasTestBase {
 public:
  std::unique_ptr<autopas::LogicHandler<Molecule>> _logicHandler;
  std::shared_ptr<autopas::TuningManager> _tuningManager;
  /**
   * Creates _tuningManager and _logicHandler with a single arbitrary pairwise configuration.
   * @param logicHandlerInfo
   */
  void initLogicHandler(const autopas::LogicHandlerInfo &logicHandlerInfo = {
                            .boxMin{0., 0., 0.},
                            .boxMax{10., 10., 10.},
                            .cutoff = 2.5,
                            .verletSkin = 0.5,
                        });
};
