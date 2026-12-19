/**
 * @file ContainerIteratorTest.h
 * @author F.Gratl
 * @date 13.01.23
 */

#pragma once

#include <gtest/gtest.h>

#include <tuple>

#include "autopas/options/ContainerOption.h"
#include "autopas/options/IteratorBehavior.h"
#include "testingHelpers/GenerateValidConfigurations.h"

class ContainerIteratorTest : public testing::Test, public ::testing::WithParamInterface<ContainerConfiguration> {
 public:
  struct PrintToStringParamName {
    template <class ParamType>
    std::string operator()(const testing::TestParamInfo<ParamType> &info) const {
      return static_cast<ParamType>(info.param).toShortString();
    }
  };

  /**
   * Initialize the given AutoPas object with the default values for this test class.
   * @tparam AutoPasT
   * @param autoPas
   * @param containerConfig
   * @return tuple {haloBoxMin, haloBoxMax}
   */
  template <typename AutoPasT>
  auto defaultInit(AutoPasT &autoPas, ContainerConfiguration containerConfig);

  /**
   * Deletes all particles whose ID matches the given Predicate.
   * @tparam constIter
   * @tparam AutoPasT
   * @tparam F
   * @param autopas
   * @param predicate
   * @param useRegionIterator
   * @param behavior
   * @return
   */
  template <bool constIter, class AutoPasT, class F>
  auto deleteParticles(AutoPasT &autopas, F predicate, bool useRegionIterator,
                       const autopas::IteratorBehavior &behavior);
};
