/**
 * @file LJFunctorTestGlobals.cpp
 * @author F. Gratl
 * @date 20.03.20
 */

#include "LJFunctorTestGlobals.h"

TYPED_TEST_SUITE_P(LJFunctorTestGlobals);

template <class FuncType>
FuncType LJFunctorTestGlobals<FuncType>::makeFunctor(ParticlePropertiesLibrary<double, size_t> &ppl,
                                                     double cutoffRadius) {
  if constexpr (FuncType::getMixing()) {
    ppl.addSiteType(0, 1.0);
    ppl.addLJParametersToSite(0, epsilon, sigma);
    ppl.addSiteType(1, 1.5);
    ppl.addLJParametersToSite(1, epsilon2, sigma2);
    ppl.addSiteType(2, 2.0);
    ppl.addLJParametersToSite(2, epsilon3, sigma3);
    ppl.calculateMixingCoefficients();
    return FuncType(cutoffRadius, std::ref(ppl));
  } else {
    FuncType functor(cutoffRadius);
    functor.setParticleProperties(epsilon * 24., sigma * sigma);
    return functor;
  }
}

template <class FuncType>
void LJFunctorTestGlobals<FuncType>::testAoSGlobals(LJFunctorTestGlobals<FuncType>::where_type where, bool newton3) {
  constexpr bool mixing = FuncType::getMixing();
  ParticlePropertiesLibrary<double, size_t> ppl(cutoff);
  auto functor = makeFunctor(ppl);
  double xOffset;
  double whereFactor;
  std::string where_str;
  bool owned1, owned2;
  switch (where) {
    case inside:
      xOffset = 0.;
      whereFactor = 1.;
      where_str = "inside";
      owned1 = owned2 = true;
      break;
    case boundary:
      xOffset = 4.9;
      // if there are no duplicated calculations all calculations count, therefore factor = 1
      // if there are duplicated calculations there shouldn't be only a partial (factor 0.5) contribution to the energy
      // if one particle is inside and one outside
      whereFactor = 0.5;
      where_str = "boundary";
      owned1 = true;
      owned2 = false;
      break;
    case outside:
      xOffset = 5.0;
      // if there are no duplicated calculations all calculations count, therefore factor = 1
      // if there are duplicated calculations there shouldn't be any contribution to the energy if both particles are
      // outside
      whereFactor = 0.;
      where_str = "outside";
      owned1 = owned2 = false;
      break;
    default:
      FAIL() << "not in enum where_type";
  }

  const std::array<double, 3> p1Pos{0. + xOffset, 0., 0.};
  const std::array<double, 3> p2Pos{0.1 + xOffset, 0.2, 0.3};

  Molecule p1(p1Pos, {0., 0., 0.}, 0, 0);
  p1.setOwnershipState(owned1 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);
  Molecule p2(p2Pos, {0., 0., 0.}, 1, mixing ? 1 : 0);
  p2.setOwnershipState(owned2 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);
  functor.initTraversal();

  functor.AoSFunctor(p1, p2, newton3);
  if (not newton3) {
    functor.AoSFunctor(p2, p1, newton3);
  }
  functor.endTraversal(newton3);

  const double potentialEnergy = functor.getPotentialEnergy();
  const double virial = functor.getVirial();

  const double expectedSigma = mixing ? 0.5 * (sigma + sigma2) : sigma;
  const double expectedEpsilon = mixing ? std::sqrt(epsilon * epsilon2) : epsilon;
  const double expectedShift = calculateLJPotential({0., 0., 0.}, {cutoff, 0., 0.}, cutoff, expectedSigma, expectedEpsilon);
  const double expectedEnergy =
      calculateLJPotential(p1Pos, p2Pos, cutoff, expectedSigma, expectedEpsilon) - expectedShift;
  const double expectedVirial = calculateLJVirialTotal(p1Pos, p2Pos, cutoff, expectedSigma, expectedEpsilon);

  EXPECT_NEAR(potentialEnergy, whereFactor * expectedEnergy, tolerance(whereFactor * expectedEnergy))
      << "where: " << where_str << ", newton3: " << newton3;
  EXPECT_NEAR(virial, whereFactor * expectedVirial, tolerance(whereFactor * expectedVirial))
      << "where: " << where_str << ", newton3: " << newton3;
}

template <class FuncType>
void LJFunctorTestGlobals<FuncType>::testAoSGlobalsMixedN3(LJFunctorTestGlobals<FuncType>::where_type where) {
  constexpr bool mixing = FuncType::getMixing();
  double xOffset;
  std::string where_str;
  bool owned1, owned2, owned3;
  switch (where) {
    case inside:
      xOffset = 0.;
      where_str = "inside";
      owned1 = owned2 = owned3 = true;
      break;
    case boundary:
      xOffset = 4.1;
      where_str = "boundary";
      owned1 = true;
      owned2 = false;
      owned3 = true;
      break;
    case outside:
      xOffset = 5.;
      where_str = "outside";
      owned1 = owned2 = owned3 = false;
      break;
    default:
      FAIL() << "not in enum where_type";
  }

  double refVirial = 0;
  double refPotentialEnergy = 0;

  bool firstIterationDone = false;

  for (int i = 0; i < 8; i++) {
    for (bool newton3 : {false, true}) {
      ParticlePropertiesLibrary<double, size_t> ppl(cutoff);
      auto functor = makeFunctor(ppl);

      Molecule p1({0. + xOffset, 0., 0.}, {0., 0., 0.}, 0, 0);
      p1.setOwnershipState(owned1 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);
      Molecule p2({0.9 + xOffset, 0, 0}, {0., 0., 0.}, 1, mixing ? 1 : 0);
      p2.setOwnershipState(owned2 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);
      Molecule p3({0 + xOffset, 0.4, 0}, {0., 0., 0.}, 2, mixing ? 2 : 0);
      p3.setOwnershipState(owned3 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);

      functor.initTraversal();

      const bool p1p2 = (bool)((i >> 0) & 1);
      const bool p1p3 = (bool)((i >> 1) & 1);
      const bool p2p3 = (bool)((i >> 2) & 1);

      functor.AoSFunctor(p1, p2, p1p2);
      if (not p1p2) {
        functor.AoSFunctor(p2, p1, p1p2);
      }
      functor.AoSFunctor(p1, p3, p1p3);
      if (not p1p3) {
        functor.AoSFunctor(p3, p1, p1p3);
      }
      functor.AoSFunctor(p2, p3, p2p3);
      if (not p2p3) {
        functor.AoSFunctor(p3, p2, p2p3);
      }

      functor.endTraversal(newton3);

      const auto finalPotentialEnergy = functor.getPotentialEnergy();
      const auto finalVirial = functor.getVirial();

      // We assume the globals in the first iteration with p1p2 = p1p3 = p2p3 = false and global newton3 = false
      // are calculated correctly, as this should be ensured by the testAoSGlobals tests. We compare the globals
      // calculated with different newton3 configurations per pairwise interaction agaist the first result.
      if (firstIterationDone) {
        EXPECT_NEAR(finalPotentialEnergy, refPotentialEnergy, tolerance(refPotentialEnergy))
            << "newton3-configuration: (p1<->p2: " << p1p2 << ", p1<->p3: " << p1p3 << ", p2<->p3: " << p2p3
            << "), where: " << where_str << ", global newton3: " << newton3;
        EXPECT_NEAR(finalVirial, refVirial, tolerance(refVirial))
            << "newton3-configuration: (p1<->p2: " << p1p2 << ", p1<->p3: " << p1p3 << ", p2<->p3: " << p2p3
            << "), where: " << where_str << ", global newton3: " << newton3;
      } else {
        refPotentialEnergy = finalPotentialEnergy;
        refVirial = finalVirial;
        firstIterationDone = true;
      }
    }
  }
}

template <class FuncType>
void LJFunctorTestGlobals<FuncType>::testSoAGlobals(LJFunctorTestGlobals<FuncType>::where_type where, bool newton3,
                                                    InteractionType interactionType,
                                                    size_t additionalParticlesToVerletNumber,
                                                    uint64_t numParticleReplicas, bool mixedNewton3FunctorCalls,
                                                    autopas::VectorizationPatternOption::Value vecPattern) {
  constexpr bool mixing = FuncType::getMixing();
  // static coords for the particles. Here we need the coordinates as single values, as theyx are used later for the
  // molecules p1 and p2 with different offsets
  constexpr double p1X = 0.;
  constexpr double p1Y = 0.;
  constexpr double p1Z = 0.;
  constexpr double p2X = 0.1;
  constexpr double p2Y = 0.2;
  constexpr double p2Z = 0.3;

  // calculate the reference values for the globals
  constexpr std::array<double, 3> p1Pos{p1X, p1Y, p1Z};
  constexpr std::array<double, 3> p2Pos{p2X, p2Y, p2Z};
  const double expectedSigma = mixing ? 0.5 * (sigma + sigma2) : sigma;
  const double expectedEpsilon = mixing ? std::sqrt(epsilon * epsilon2) : epsilon;
  const double expectedShift = calculateLJPotential({0., 0., 0.}, {cutoff, 0., 0.}, cutoff, expectedSigma, expectedEpsilon);
  const double expectedEnergy =
      calculateLJPotential(p1Pos, p2Pos, cutoff, expectedSigma, expectedEpsilon) - expectedShift;
  const double expectedVirial = calculateLJVirialTotal(p1Pos, p2Pos, cutoff, expectedSigma, expectedEpsilon);

  ParticlePropertiesLibrary<double, size_t> ppl(cutoff);
  auto functor = makeFunctor(ppl);
  functor.setVecPattern(vecPattern);
  double xOffset;
  double whereFactor = 0.;
  std::string where_str;
  bool owned1, owned2;
  switch (where) {
    case inside:
      xOffset = 0.;
      where_str = "inside";
      owned1 = owned2 = true;
      break;
    case boundary:
      xOffset = 4.9;
      where_str = "boundary";
      owned1 = true;
      owned2 = false;
      break;
    case outside:
      xOffset = 5.0;
      where_str = "outside";
      owned1 = owned2 = false;
      break;
    default:
      FAIL() << "not in enum where_type";
  }
  FMCell cell1, cell2, cell3, cell4;
  for (uint64_t replicaID = 0; replicaID < numParticleReplicas; ++replicaID) {
    if (replicaID > 0) {
      if (owned1 && owned2) {
        owned1 = false;
        owned2 = false;
      } else {
        owned1 = true;
        owned2 = true;
      }
    }

    Molecule p1({p1X + xOffset, p1Y + 2. * replicaID, p1Z}, {0., 0., 0.}, 2 * replicaID, 0);
    p1.setOwnershipState(owned1 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);
    Molecule p2({p2X + xOffset, p2Y + 2. * replicaID, p2Z}, {0., 0., 0.}, 2 * replicaID + 1, mixing ? 1 : 0);
    p2.setOwnershipState(owned2 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);

    // calculate whereFactor:
    double currentWhereFactor = 0.;
    currentWhereFactor += p1.isOwned() ? .5 : 0.;
    currentWhereFactor += p2.isOwned() ? .5 : 0.;
    whereFactor += currentWhereFactor;

    switch (interactionType) {
      case InteractionType::verlet:
        // same as own: add to cell1.
      case InteractionType::own:
        cell1.addParticle(p1);
        cell1.addParticle(p2);

        cell2.addParticle(p1);
        cell2.addParticle(p2);

        break;
      case InteractionType::pair:
        cell1.addParticle(p1);
        cell2.addParticle(p2);

        cell3.addParticle(p1);
        cell4.addParticle(p2);

        break;
      default:
        FAIL();
    }
  }

  if (interactionType == InteractionType::verlet) {
    Molecule pAdditional({1.2 + xOffset, 0., 0.}, {0., 0., 0.}, std::numeric_limits<uint64_t>::max(), mixing ? 2 : 0);
    pAdditional.setOwnershipState(owned2 ? autopas::OwnershipState::owned : autopas::OwnershipState::halo);
    // add dummy particles outside of the cutoff. this will only change the number of particles in the verlet lists,
    // but will leave the desired result unchanged. the higher number of particles is useful to test the soa
    // functor version of verlet lists.
    for (size_t i = 0; i < additionalParticlesToVerletNumber; ++i) {
      cell1.addParticle(pAdditional);

      cell2.addParticle(pAdditional);
    }
  }

  functor.initTraversal();

  functor.SoALoader(cell1, cell1._particleSoABuffer, 0, /*skipSoAResize*/ false);
  functor.SoALoader(cell2, cell2._particleSoABuffer, 0, /*skipSoAResize*/ false);
  functor.SoALoader(cell3, cell3._particleSoABuffer, 0, /*skipSoAResize*/ false);
  functor.SoALoader(cell4, cell4._particleSoABuffer, 0, /*skipSoAResize*/ false);

  switch (interactionType) {
    case InteractionType::verlet: {
      // Build verlet list
      std::vector<std::vector<size_t, autopas::AlignedAllocator<size_t>>> neighborListNonN3(2 * numParticleReplicas);
      for (uint64_t replicaID = 0; replicaID < numParticleReplicas; ++replicaID) {
        neighborListNonN3[2 * replicaID].push_back(2 * replicaID + 1);
        for (size_t i = 0; i < additionalParticlesToVerletNumber; ++i) {
          neighborListNonN3[2 * replicaID].push_back(2 * numParticleReplicas + i);
        }
        neighborListNonN3[2 * replicaID + 1].push_back(2 * replicaID);
        for (size_t i = 0; i < additionalParticlesToVerletNumber; ++i) {
          neighborListNonN3[2 * replicaID + 1].push_back(2 * numParticleReplicas + i);
        }
      }
      std::vector<std::vector<size_t, autopas::AlignedAllocator<size_t>>> neighborListN3(2 * numParticleReplicas);
      for (uint64_t replicaID = 0; replicaID < numParticleReplicas; ++replicaID) {
        neighborListN3[2 * replicaID].push_back(2 * replicaID + 1);
        for (size_t i = 0; i < additionalParticlesToVerletNumber; ++i) {
          neighborListN3[2 * replicaID].push_back(2 * numParticleReplicas + i);
        }
      }
      for (uint64_t i = 0; i < 2 * numParticleReplicas; ++i) {
        if (not mixedNewton3FunctorCalls) {
          functor.SoAFunctorVerlet(cell1._particleSoABuffer, i, newton3 ? neighborListN3[i] : neighborListNonN3[i],
                                   newton3);
          functor.SoAFunctorVerlet(cell2._particleSoABuffer, i, newton3 ? neighborListN3[i] : neighborListNonN3[i],
                                   newton3);
        } else {
          functor.SoAFunctorVerlet(cell1._particleSoABuffer, i, newton3 ? neighborListN3[i] : neighborListNonN3[i],
                                   newton3);
          functor.SoAFunctorVerlet(cell2._particleSoABuffer, i,
                                   (not newton3) ? neighborListN3[i] : neighborListNonN3[i], not newton3);
        }
      }
    } break;
    case InteractionType::own:
      if (not mixedNewton3FunctorCalls) {
        functor.SoAFunctorSingle(cell1._particleSoABuffer, newton3);
        functor.SoAFunctorSingle(cell2._particleSoABuffer, newton3);
      } else {
        functor.SoAFunctorSingle(cell1._particleSoABuffer, newton3);
        functor.SoAFunctorSingle(cell2._particleSoABuffer, not newton3);
      }
      break;
    case InteractionType::pair:
      if (not mixedNewton3FunctorCalls) {
        functor.SoAFunctorPair(cell1._particleSoABuffer, cell2._particleSoABuffer, newton3);
        functor.SoAFunctorPair(cell3._particleSoABuffer, cell4._particleSoABuffer, newton3);
        if (not newton3) {
          functor.SoAFunctorPair(cell2._particleSoABuffer, cell1._particleSoABuffer, newton3);
          functor.SoAFunctorPair(cell4._particleSoABuffer, cell3._particleSoABuffer, newton3);
        }
      } else {
        if (newton3) {
          functor.SoAFunctorPair(cell1._particleSoABuffer, cell2._particleSoABuffer, newton3);
          functor.SoAFunctorPair(cell3._particleSoABuffer, cell4._particleSoABuffer, not newton3);
          functor.SoAFunctorPair(cell4._particleSoABuffer, cell3._particleSoABuffer, not newton3);
        } else {
          functor.SoAFunctorPair(cell1._particleSoABuffer, cell2._particleSoABuffer, newton3);
          functor.SoAFunctorPair(cell2._particleSoABuffer, cell1._particleSoABuffer, newton3);
          functor.SoAFunctorPair(cell3._particleSoABuffer, cell4._particleSoABuffer, not newton3);
        }
      }
      break;
  }
  functor.SoAExtractor(cell1, cell1._particleSoABuffer, 0);
  functor.SoAExtractor(cell2, cell2._particleSoABuffer, 0);
  functor.SoAExtractor(cell3, cell3._particleSoABuffer, 0);
  functor.SoAExtractor(cell4, cell4._particleSoABuffer, 0);

  functor.endTraversal(newton3);

  const double potentialEnergy = functor.getPotentialEnergy();
  const double virial = functor.getVirial();

  // we multiply the expected values by two as we have always p1 and p2 both in cell1 and cell2
  EXPECT_NEAR(potentialEnergy, whereFactor * expectedEnergy * 2., tolerance(whereFactor * expectedEnergy * 2.))
      << "where: " << where_str << ", newton3: " << newton3
      << ", interactionType: " << (interactionType == pair ? "pair" : (interactionType == own ? "own" : "verlet"))
      << ", additionalVerletDummyParticles: " << additionalParticlesToVerletNumber
      << ", numParticleReplicas: " << numParticleReplicas
      << ", vecPattern: " << autopas::VectorizationPatternOption(vecPattern).to_string();
  EXPECT_NEAR(virial, whereFactor * expectedVirial * 2., tolerance(whereFactor * expectedVirial * 2.))
      << "where: " << where_str << ", newton3: " << newton3
      << ", interactionType: " << (interactionType == pair ? "pair" : (interactionType == own ? "own" : "verlet"))
      << ", additionalVerletDummyParticles: " << additionalParticlesToVerletNumber
      << ", numParticleReplicas: " << numParticleReplicas
      << ", vecPattern: " << autopas::VectorizationPatternOption(vecPattern).to_string();
}

template <class FuncType>
void LJFunctorTestGlobals<FuncType>::testSoAGlobalsVsAoSReference() {
  constexpr bool mixing = FuncType::getMixing();
  constexpr double refCutoff = 2.0;

  // Deterministic well-conditioned multi-type cells with pairs both inside and outside refCutoff, mixing owned, halo,
  // and dummy particles across 3 site types with distinct epsilon and sigma.
  FMCell baseCell1;
  FMCell baseCell2;
  const std::array<std::array<double, 3>, 10> coords1{{
      {0.10, 0.15, 0.20},
      {0.95, 0.25, 0.30},
      {0.35, 1.05, 0.40},
      {1.20, 1.15, 0.50},
      {0.25, 0.45, 1.25},
      {1.15, 0.35, 1.30},
      {0.55, 1.35, 1.15},
      {1.35, 1.25, 1.40},
      {0.75, 0.70, 0.80},
      {0.60, 0.20, 0.90},
  }};
  const std::array<std::array<double, 3>, 10> coords2{{
      {1.65, 0.20, 0.25},
      {2.50, 0.30, 0.35},
      {1.85, 1.10, 0.45},
      {2.70, 1.20, 0.55},
      {1.75, 0.50, 1.20},
      {2.65, 0.40, 1.35},
      {2.05, 1.30, 1.10},
      {2.85, 1.35, 1.45},
      {2.15, 0.75, 0.85},
      {1.90, 0.15, 0.95},
  }};

  for (size_t i = 0; i < coords1.size(); ++i) {
    Molecule p1(coords1[i], {0., 0., 0.}, i, mixing ? (i % 3) : 0);
    if (i == 4) {
      p1.setOwnershipState(autopas::OwnershipState::dummy);
    } else if (i % 4 == 3) {
      p1.setOwnershipState(autopas::OwnershipState::halo);
    } else {
      p1.setOwnershipState(autopas::OwnershipState::owned);
    }
    baseCell1.addParticle(p1);

    Molecule p2(coords2[i], {0., 0., 0.}, 100 + i, mixing ? ((i + 1) % 3) : 0);
    if (i == 6) {
      p2.setOwnershipState(autopas::OwnershipState::dummy);
    } else if (i % 3 == 2) {
      p2.setOwnershipState(autopas::OwnershipState::halo);
    } else {
      p2.setOwnershipState(autopas::OwnershipState::owned);
    }
    baseCell2.addParticle(p2);
  }

  ParticlePropertiesLibrary<double, size_t> refPpl(refCutoff);
  using AoSRefFunctor = mdLib::LJFunctor<Molecule, /*applyShift=*/true, mixing, autopas::FunctorN3Modes::Both, true>;
  auto makeRefFunctor = [&]() {
    if constexpr (mixing) {
      return AoSRefFunctor(refCutoff, refPpl);
    } else {
      AoSRefFunctor f(refCutoff);
      f.setParticleProperties(epsilon * 24., sigma * sigma);
      return f;
    }
  };
  if constexpr (mixing) {
    refPpl.addSiteType(0, 1.0);
    refPpl.addLJParametersToSite(0, epsilon, sigma);
    refPpl.addSiteType(1, 1.5);
    refPpl.addLJParametersToSite(1, epsilon2, sigma2);
    refPpl.addSiteType(2, 2.0);
    refPpl.addLJParametersToSite(2, epsilon3, sigma3);
    refPpl.calculateMixingCoefficients();
  }

  // Reference 1: single-cell AoS (covers SoAFunctorSingle and SoAFunctorVerlet).
  FMCell singleRefCell(baseCell1);
  auto singleRefFunctor = makeRefFunctor();
  singleRefFunctor.initTraversal();
  for (size_t i = 0; i < singleRefCell.size(); ++i) {
    for (size_t j = i + 1; j < singleRefCell.size(); ++j) {
      singleRefFunctor.AoSFunctor(singleRefCell[i], singleRefCell[j], /*newton3=*/true);
    }
  }
  singleRefFunctor.endTraversal(/*newton3=*/true);

  // Reference 2: two-cell AoS (covers SoAFunctorPair and SoAFunctorPairSorted).
  FMCell pairRefCell1(baseCell1);
  FMCell pairRefCell2(baseCell2);
  auto pairRefFunctor = makeRefFunctor();
  pairRefFunctor.initTraversal();
  for (size_t i = 0; i < pairRefCell1.size(); ++i) {
    for (size_t j = 0; j < pairRefCell2.size(); ++j) {
      pairRefFunctor.AoSFunctor(pairRefCell1[i], pairRefCell2[j], /*newton3=*/true);
    }
  }
  pairRefFunctor.endTraversal(/*newton3=*/true);

  auto checkForces = [](const FMCell &actual, const FMCell &expected, const std::string &context) {
    ASSERT_EQ(actual.size(), expected.size()) << context;
    for (size_t i = 0; i < actual.size(); ++i) {
      for (size_t d = 0; d < 3; ++d) {
        EXPECT_NEAR(actual[i].getF()[d], expected[i].getF()[d], tolerance(expected[i].getF()[d]))
            << context << ", particle=" << i << ", dim=" << d;
      }
    }
  };

  for (const auto vecPattern : getSupportedVecPatterns()) {
    const std::string patternStr = autopas::VectorizationPatternOption(vecPattern).to_string();
    for (const bool newton3 : {false, true}) {
      // 1. SoAFunctorSingle
      {
        ParticlePropertiesLibrary<double, size_t> ppl(refCutoff);
        auto functor = makeFunctor(ppl, refCutoff);
        functor.setVecPattern(vecPattern);
        FMCell cell(baseCell1);
        functor.initTraversal();
        functor.SoALoader(cell, cell._particleSoABuffer, 0, false);
        functor.SoAFunctorSingle(cell._particleSoABuffer, newton3);
        functor.SoAExtractor(cell, cell._particleSoABuffer, 0);
        functor.endTraversal(newton3);

        const std::string ctx = "SoAFunctorSingle, newton3=" + std::to_string(newton3) + ", pattern=" + patternStr;
        checkForces(cell, singleRefCell, ctx);
        EXPECT_NEAR(functor.getPotentialEnergy(), singleRefFunctor.getPotentialEnergy(),
                    tolerance(singleRefFunctor.getPotentialEnergy()))
            << ctx;
        EXPECT_NEAR(functor.getVirial(), singleRefFunctor.getVirial(), tolerance(singleRefFunctor.getVirial())) << ctx;
      }

      // 2. SoAFunctorPair
      {
        ParticlePropertiesLibrary<double, size_t> ppl(refCutoff);
        auto functor = makeFunctor(ppl, refCutoff);
        functor.setVecPattern(vecPattern);
        FMCell cell1(baseCell1);
        FMCell cell2(baseCell2);
        functor.initTraversal();
        functor.SoALoader(cell1, cell1._particleSoABuffer, 0, false);
        functor.SoALoader(cell2, cell2._particleSoABuffer, 0, false);
        functor.SoAFunctorPair(cell1._particleSoABuffer, cell2._particleSoABuffer, newton3);
        if (not newton3) {
          functor.SoAFunctorPair(cell2._particleSoABuffer, cell1._particleSoABuffer, newton3);
        }
        functor.SoAExtractor(cell1, cell1._particleSoABuffer, 0);
        functor.SoAExtractor(cell2, cell2._particleSoABuffer, 0);
        functor.endTraversal(newton3);

        const std::string ctx = "SoAFunctorPair, newton3=" + std::to_string(newton3) + ", pattern=" + patternStr;
        checkForces(cell1, pairRefCell1, ctx + " (cell1)");
        checkForces(cell2, pairRefCell2, ctx + " (cell2)");
        EXPECT_NEAR(functor.getPotentialEnergy(), pairRefFunctor.getPotentialEnergy(),
                    tolerance(pairRefFunctor.getPotentialEnergy()))
            << ctx;
        EXPECT_NEAR(functor.getVirial(), pairRefFunctor.getVirial(), tolerance(pairRefFunctor.getVirial())) << ctx;
      }

      // 3. SoAFunctorVerlet (includes pairs both inside and outside cutoff in neighbor lists)
      {
        ParticlePropertiesLibrary<double, size_t> ppl(refCutoff);
        auto functor = makeFunctor(ppl, refCutoff);
        functor.setVecPattern(vecPattern);
        FMCell cell(baseCell1);
        std::vector<std::vector<size_t, autopas::AlignedAllocator<size_t>>> neighborLists(cell.size());
        for (size_t i = 0; i < cell.size(); ++i) {
          for (size_t j = newton3 ? i + 1 : 0; j < cell.size(); ++j) {
            if (i != j) {
              neighborLists[i].push_back(j);
            }
          }
        }
        functor.initTraversal();
        functor.SoALoader(cell, cell._particleSoABuffer, 0, false);
        for (size_t i = 0; i < cell.size(); ++i) {
          functor.SoAFunctorVerlet(cell._particleSoABuffer, i, neighborLists[i], newton3);
        }
        functor.SoAExtractor(cell, cell._particleSoABuffer, 0);
        functor.endTraversal(newton3);

        const std::string ctx = "SoAFunctorVerlet, newton3=" + std::to_string(newton3) + ", pattern=" + patternStr;
        checkForces(cell, singleRefCell, ctx);
        EXPECT_NEAR(functor.getPotentialEnergy(), singleRefFunctor.getPotentialEnergy(),
                    tolerance(singleRefFunctor.getPotentialEnergy()))
            << ctx;
        EXPECT_NEAR(functor.getVirial(), singleRefFunctor.getVirial(), tolerance(singleRefFunctor.getVirial())) << ctx;
      }

      // 4. SoAFunctorPairSorted (when supported, e.g. LJFunctorHWY)
      if constexpr (FuncType::supportsSoASorting) {
        ParticlePropertiesLibrary<double, size_t> ppl(refCutoff);
        auto functor = makeFunctor(ppl, refCutoff);
        functor.setVecPattern(vecPattern);
        FMCell cell1(baseCell1);
        FMCell cell2(baseCell2);
        functor.initTraversal();
        functor.SoALoader(cell1, cell1._particleSoABuffer, 0, false);
        functor.SoALoader(cell2, cell2._particleSoABuffer, 0, false);

        autopas::internal::CellFunctor<FMCell, FuncType, /*bidirectional=*/false> cf(
            functor, refCutoff, autopas::DataLayoutOption::soa, newton3);
        cf.setSoASortingThresholds(autopas::SortingThresholdInfoSingle{0});
        cf.processCellPair(cell1, cell2, {1.0, 0.0, 0.0});
        if (not newton3) {
          cf.processCellPair(cell2, cell1, {-1.0, 0.0, 0.0});
        }

        functor.SoAExtractor(cell1, cell1._particleSoABuffer, 0);
        functor.SoAExtractor(cell2, cell2._particleSoABuffer, 0);
        functor.endTraversal(newton3);

        const std::string ctx =
            "SoAFunctorPairSorted, newton3=" + std::to_string(newton3) + ", pattern=" + patternStr;
        checkForces(cell1, pairRefCell1, ctx + " (cell1)");
        checkForces(cell2, pairRefCell2, ctx + " (cell2)");
        EXPECT_NEAR(functor.getPotentialEnergy(), pairRefFunctor.getPotentialEnergy(),
                    tolerance(pairRefFunctor.getPotentialEnergy()))
            << ctx;
        EXPECT_NEAR(functor.getVirial(), pairRefFunctor.getVirial(), tolerance(pairRefFunctor.getVirial())) << ctx;
      }
    }
  }
}

template <class FuncType>
std::vector<autopas::VectorizationPatternOption::Value> LJFunctorTestGlobals<FuncType>::getSupportedVecPatterns() {
  ParticlePropertiesLibrary<double, size_t> ppl(cutoff);
  auto functor = makeFunctor(ppl);
  std::vector<autopas::VectorizationPatternOption::Value> supportedVecPatterns;
  for (const auto vecPattern : autopas::VectorizationPatternOption::getAllApplicablePatterns()) {
    if (functor.isVecPatternAllowed(vecPattern)) {
      supportedVecPatterns.push_back(vecPattern);
    }
  }
  return supportedVecPatterns;
}

TYPED_TEST_P(LJFunctorTestGlobals, testAoSFunctorGlobals) {
  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;

  for (typename TestType::where_type where :
       {TestType::where_type::inside, TestType::where_type::boundary, TestType::where_type::outside}) {
    for (bool newton3 : {false, true}) {
      if (auto msg = this->shouldSkipIfNotImplemented([&]() { this->testAoSGlobals(where, newton3); }); msg != "") {
        GTEST_SKIP() << msg;
      }
    }
  }
}

TYPED_TEST_P(LJFunctorTestGlobals, testAoSFunctorGlobalsMixedN3) {
  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;

  for (typename TestType::where_type where :
       {TestType::where_type::inside, TestType::where_type::boundary, TestType::where_type::outside}) {
    if (auto msg = this->shouldSkipIfNotImplemented([&]() { this->testAoSGlobalsMixedN3(where); }); msg != "") {
      GTEST_SKIP() << msg;
    }
  }
}

TYPED_TEST_P(LJFunctorTestGlobals, testSoAFunctorGlobalsOwn) {
  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;

  for (const auto vecPattern : TestType::getSupportedVecPatterns()) {
    for (bool mixedNewton3FunctorCalls : {false, true}) {
      // the own functor can only be called for inner or outside pairs! (if two particles lie in one cell they can be
      // either both inside the process or neither of them is)
      for (typename TestType::where_type where : {TestType::inside, TestType::outside}) {
        for (bool newton3 : {false, true}) {
          for (uint64_t numParticleReplicas : {1, 2}) {
            this->testSoAGlobals(where, newton3, TestType::own, 0, numParticleReplicas, mixedNewton3FunctorCalls,
                                 vecPattern);
          }
        }
      }
    }
  }
}

TYPED_TEST_P(LJFunctorTestGlobals, testSoAFunctorGlobalsVerlet) {
  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;

  for (const auto vecPattern : TestType::getSupportedVecPatterns()) {
    for (bool mixedNewton3FunctorCalls : {false, true}) {
      for (size_t additionalDummyParticles = 0; additionalDummyParticles < 30; additionalDummyParticles += 5) {
        for (typename TestType::where_type where : {TestType::inside, TestType::boundary, TestType::outside}) {
          for (bool newton3 : {false, true}) {
            for (uint64_t numParticleReplicas : {1, 2}) {
              this->testSoAGlobals(where, newton3, TestType::verlet, additionalDummyParticles, numParticleReplicas,
                                   mixedNewton3FunctorCalls, vecPattern);
            }
          }
        }
      }
    }
  }
}

TYPED_TEST_P(LJFunctorTestGlobals, testSoAFunctorGlobalsPair) {
  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;

  for (const auto vecPattern : TestType::getSupportedVecPatterns()) {
    for (bool mixedNewton3FunctorCalls : {false, true}) {
      for (typename TestType::where_type where : {TestType::inside, TestType::boundary, TestType::outside}) {
        for (bool newton3 : {false, true}) {
          for (uint64_t numParticleReplicas : {1, 2}) {
            this->testSoAGlobals(where, newton3, TestType::pair, 0, numParticleReplicas, mixedNewton3FunctorCalls,
                                 vecPattern);
          }
        }
      }
    }
  }
}

TYPED_TEST_P(LJFunctorTestGlobals, testAoSFunctorGlobalsOpenMPParallel) {
  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;

  const bool newton3 = true;
  const double whereFactor = 1.;  // all inside, so factor 1
  const std::string where_str = "inside";

  constexpr bool mixing = FuncType::getMixing();
  constexpr std::array<double, 3> p1Pos{0., 0., 0.};
  constexpr std::array<double, 3> p2Pos{0.1, 0.2, 0.3};
  constexpr std::array<double, 3> p3Pos{0., 2., 0.};
  constexpr std::array<double, 3> p4Pos{0.1, 2.2, 0.3};

  Molecule p1(p1Pos, {0., 0., 0.}, 0, 0);
  Molecule p2(p2Pos, {0., 0., 0.}, 1, mixing ? 1 : 0);

  Molecule p3(p3Pos, {0., 0., 0.}, 0, 0);
  Molecule p4(p4Pos, {0., 0., 0.}, 1, mixing ? 1 : 0);
  ParticlePropertiesLibrary<double, size_t> ppl(this->cutoff);
  auto functor = TestType::makeFunctor(ppl);

  functor.initTraversal();

  std::string msg = "";
  // This is a basic check for the global calculations, by checking the handling of two particle interactions in
  // parallel. If interactions are dangerous, archer will complain.
  // reduction for appending strings: "abc" + "def" -> "abcdef"
  AUTOPAS_OPENMP(declare reduction(stringAppend : std::string : omp_out.append(omp_in)))
  AUTOPAS_OPENMP(parallel reduction(stringAppend : msg)) {
    AUTOPAS_OPENMP(sections) {
      AUTOPAS_OPENMP(section) {
        msg += this->shouldSkipIfNotImplemented([&]() { functor.AoSFunctor(p1, p2, newton3); });
      }  // pragma omp section
      AUTOPAS_OPENMP(section) {
        msg += this->shouldSkipIfNotImplemented([&]() { functor.AoSFunctor(p3, p4, newton3); });
      }  // pragma omp section
    }    // pragma omp sections
  }      // pragma omp parallel

  if (not msg.empty()) {
    GTEST_SKIP() << msg;
  }

  functor.endTraversal(newton3);

  const double potentialEnergy = functor.getPotentialEnergy();
  const double virial = functor.getVirial();

  const double expectedSigma = mixing ? 0.5 * (this->sigma + this->sigma2) : this->sigma;
  const double expectedEpsilon = mixing ? std::sqrt(this->epsilon * this->epsilon2) : this->epsilon;
  const double expectedShift =
      calculateLJPotential({0., 0., 0.}, {this->cutoff, 0., 0.}, this->cutoff, expectedSigma, expectedEpsilon);
  const double expectedEnergyP1P2 =
      calculateLJPotential(p1Pos, p2Pos, this->cutoff, expectedSigma, expectedEpsilon) - expectedShift;
  const double expectedVirialP1P2 = calculateLJVirialTotal(p1Pos, p2Pos, this->cutoff, expectedSigma, expectedEpsilon);
  const double expectedEnergyP3P4 =
      calculateLJPotential(p3Pos, p4Pos, this->cutoff, expectedSigma, expectedEpsilon) - expectedShift;
  const double expectedVirialP3P4 = calculateLJVirialTotal(p3Pos, p4Pos, this->cutoff, expectedSigma, expectedEpsilon);
  const double expectedEnergy = expectedEnergyP1P2 + expectedEnergyP3P4;
  const double expectedVirial = expectedVirialP1P2 + expectedVirialP3P4;

  EXPECT_NEAR(potentialEnergy, whereFactor * expectedEnergy, TestType::tolerance(whereFactor * expectedEnergy))
      << "where: " << where_str << ", newton3: " << newton3;
  EXPECT_NEAR(virial, whereFactor * expectedVirial, TestType::tolerance(whereFactor * expectedVirial))
      << "where: " << where_str << ", newton3: " << newton3;
}

/**
 * Verifies forces, potential energy, and virial for SoAFunctorSingle, SoAFunctorPair, SoAFunctorVerlet, and
 * SoAFunctorPairSorted (when supported) against an independent AoS reference with multiple site types having distinct
 * epsilon and sigma values.
 */
TYPED_TEST_P(LJFunctorTestGlobals, testSoAFunctorGlobalsVsAoSReference) { this->testSoAGlobalsVsAoSReference(); }

TYPED_TEST_P(LJFunctorTestGlobals, testFunctorGlobalsThrowBad) {
  using exception_type = autopas::utils::ExceptionHandler::AutoPasException;

  using FuncType = TypeParam;
  using TestType = LJFunctorTestGlobals<FuncType>;
  ParticlePropertiesLibrary<double, size_t> ppl(this->cutoff);
  auto functor = TestType::makeFunctor(ppl);

  // getPotentialEnergy without postprocessing is not allowed
  EXPECT_THROW(functor.getPotentialEnergy(), exception_type);
  EXPECT_THROW(functor.getVirial(), exception_type);

  EXPECT_NO_THROW(functor.initTraversal());

  EXPECT_NO_THROW(functor.endTraversal(true));
  EXPECT_NO_THROW(functor.initTraversal());
  EXPECT_NO_THROW(functor.endTraversal(true));
  // repeated postprocessing is not allowed
  EXPECT_THROW(functor.endTraversal(true), exception_type);

  EXPECT_NO_THROW(functor.initTraversal());
  EXPECT_NO_THROW(functor.endTraversal(true));
}

REGISTER_TYPED_TEST_SUITE_P(LJFunctorTestGlobals, testAoSFunctorGlobals, testAoSFunctorGlobalsOpenMPParallel,
                            testSoAFunctorGlobalsOwn, testSoAFunctorGlobalsPair, testSoAFunctorGlobalsVerlet,
                            testSoAFunctorGlobalsVsAoSReference, testFunctorGlobalsThrowBad,
                            testAoSFunctorGlobalsMixedN3);

using MyTypes = ::testing::Types<LJFunShiftNoMixGlob, LJFunShiftMixGlob, LJFunHWYShiftNoMixGlob, LJFunHWYShiftMixGlob
#ifdef __AVX__
                                 ,
                                 LJFunAVXShiftNoMixGlob, LJFunAVXShiftMixGlob
#endif
#ifdef __ARM_FEATURE_SVE
                                 ,
                                 LJFunSVEShiftNoMixGlob, LJFunSVEShiftMixGlob
#endif
                                 >;
INSTANTIATE_TYPED_TEST_SUITE_P(GeneratedTyped, LJFunctorTestGlobals, MyTypes);
