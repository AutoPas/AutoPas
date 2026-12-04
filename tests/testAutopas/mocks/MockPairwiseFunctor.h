/**
 * @file MockPairwiseFunctor.h
 * @author seckler
 * @date 18.04.18
 */

#pragma once

#include <gmock/gmock.h>

#include "autopas/baseFunctors/PairwiseFunctor.h"
#include "autopas/cells/FullParticleCell.h"
#include "autopas/cells/ReferenceParticleCell.h"
#include "autopas/options/DataLayoutOption.h"
#include "autopas/options/VectorizationPatternOption.h"

template <class Particle_T>
class MockPairwiseFunctor : public autopas::PairwiseFunctor<Particle_T, MockPairwiseFunctor<Particle_T>> {
 public:
  MockPairwiseFunctor() : autopas::PairwiseFunctor<Particle_T, MockPairwiseFunctor<Particle_T>>(0.){};
  // virtual void AoSFunctor(Particle_T &i, Particle_T &j, bool newton3)
  MOCK_METHOD(void, AoSFunctor, (Particle_T & i, Particle_T &j, bool newton3), (override));

  // virtual void SoAFunctorSingle(SoAView &soa, bool newton3)
  MOCK_METHOD(void, SoAFunctorSingle, (autopas::SoAView<typename Particle_T::template SoAArraysType<Particle_T>> soa, bool newton3),
              (override));

  // virtual void SoAFunctorPair(SoAView &soa1, SoAView &soa2, bool newton3)
  MOCK_METHOD(void, SoAFunctorPair,
              (autopas::SoAView<typename Particle_T::template SoAArraysType<Particle_T>> soa,
               autopas::SoAView<typename Particle_T::template SoAArraysType<Particle_T>> soa2, bool newton3),
              (override));

  // virtual void SoAFunctorVerlet(SoAView &soa, size_t indexFirst, std::span<const size_t> neighborList, bool newton3)
  MOCK_METHOD(void, SoAFunctorVerlet,
              (autopas::SoAView<typename Particle_T::template SoAArraysType<Particle_T>> soa, const size_t indexFirst,
               std::span<const size_t> neighborList, bool newton3),
              (override));

  MOCK_METHOD(void, SoALoader,
              (autopas::FullParticleCell<Particle_T> & cell, autopas::SoA<typename Particle_T::template SoAArraysType<Particle_T>> &soa,
               size_t offset, bool skipSoAResize));

  MOCK_METHOD(void, SoALoader,
              (autopas::ReferenceParticleCell<Particle_T> & cell, autopas::SoA<typename Particle_T::template SoAArraysType<Particle_T>> &soa,
               size_t offset, bool skipSoAResize));

  MOCK_METHOD(void, SoAExtractor,
              (autopas::FullParticleCell<Particle_T> & cell, autopas::SoA<typename Particle_T::template SoAArraysType<Particle_T>> &soa,
               size_t offset));

  MOCK_METHOD(void, SoAExtractor,
              (autopas::ReferenceParticleCell<Particle_T> & cell, autopas::SoA<typename Particle_T::template SoAArraysType<Particle_T>> &soa,
               size_t offset));

  // virtual bool allowsNewton3() { return true; }
  MOCK_METHOD(bool, allowsNewton3, (), (override));

  // virtual bool allowsNonNewton3() { return false; }
  MOCK_METHOD(bool, allowsNonNewton3, (), (override));

  // bool isRelevantForTuning() { return true; }
  MOCK_METHOD(bool, isRelevantForTuning, (), (override));

  // std::string getName() { return "functorName"; }
  MOCK_METHOD(std::string, getName, (), (override));

  // bool isVecPatternAllowed(const VectorizationPatternOption::Value vecPattern) { return true; }
  MOCK_METHOD(bool, isVecPatternAllowed, (const autopas::VectorizationPatternOption::Value), (override));
};
