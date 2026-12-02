/**
 * @file LJFunctorTestGlobals.h
 * @author F. Gratl
 * @date 20.03.20
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <functional>

#include <gtest/gtest.h>

#include "LJFunctorTest.h"
#include "LJPotential.h"
#include "autopas/baseFunctors/CellFunctor.h"
#include "autopas/options/VectorizationPatternOption.h"
#include "autopas/utils/generators/UniformGenerator.h"
#include "molecularDynamicsLibrary/ParticlePropertiesLibrary.h"

template <class FuncType>
class LJFunctorTestGlobals : public LJFunctorTest {
 public:
  LJFunctorTestGlobals() : LJFunctorTest() {}

  static void testAoSGlobals(where_type where, bool newton3);
  static void testSoAGlobals(where_type where, bool newton3, InteractionType interactionType,
                             size_t additionalParticlesToVerletNumber, uint64_t numParticleReplicas,
                             bool mixedNewton3FunctorCalls, autopas::VectorizationPatternOption::Value vecPattern);
  static void testAoSGlobalsMixedN3(LJFunctorTestGlobals<FuncType>::where_type where);
  static void testSoAGlobalsVsAoSReference();

  /**
   * Initializes a ParticlePropertiesLibrary with three site types having distinct epsilon and sigma values and
   * constructs FuncType for either mixing or non-mixing configurations.
   * @param ppl ParticlePropertiesLibrary whose lifetime must outlive the returned functor.
   * @param cutoffRadius Cutoff radius to configure.
   * @return Configured functor instance.
   */
  static FuncType makeFunctor(ParticlePropertiesLibrary<double, size_t> &ppl, double cutoffRadius = cutoff);

  /**
   * Relative-plus-absolute tolerance accommodating 1-2 ULP rounding differences at large magnitudes while keeping
   * zero/small checks tight.
   * @param expected Expected reference value.
   * @return Tolerance for EXPECT_NEAR.
   */
  static double tolerance(double expected) { return std::max(absDelta, std::abs(expected) * 1e-12); }

  /**
   * Collects all vectorization patterns that FuncType supports in its SoA functors.
   * @return The supported patterns.
   */
  static std::vector<autopas::VectorizationPatternOption::Value> getSupportedVecPatterns();

  constexpr static double cutoff{1.};
  constexpr static double epsilon{1.};
  constexpr static double sigma{1.};
  constexpr static double epsilon2{2.};
  constexpr static double sigma2{1.4};
  constexpr static double epsilon3{1.5};
  constexpr static double sigma3{0.8};

  constexpr static double absDelta{1e-7};
};
