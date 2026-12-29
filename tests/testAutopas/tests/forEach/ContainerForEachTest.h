/**
 * @file ContainerForEachtest.h
 * @author lgaertner
 * @date 25.08.2021
 */

#pragma once

#include <gtest/gtest.h>

#include "AutoPasTestBase.h"
#include "autopas/options/IteratorBehavior.h"
#include "testingHelpers/GenerateValidConfigurations.h"

class ContainerForEachTest : public AutoPasTestBase, public ::testing::WithParamInterface<ContainerConfiguration> {
 public:
  struct PrintToStringParamName {
    template <class ParamType>
    std::string operator()(const testing::TestParamInfo<ParamType> &info) const {
      return static_cast<ParamType>(info.param).toShortString();
    }
  };

  /**
   * Initialize the given AutoPas object with the default values for this test class.
   * @tparam AutoPas_T Type of AutoPas container
   * @param autoPas Actual autopas container.
   * @param containerConfig container, CSF pair
   * @return tuple {haloBoxMin, haloBoxMax}
   */
  template <class AutoPas_T>
  auto defaultInit(AutoPas_T &autoPas, const ContainerConfiguration &containerConfig);
};
