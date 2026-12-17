/**
 * @file ATMFunctorHWYTest.cpp
 * @author D. Martin
 * @date 11/17/25
 */

#include "ATMFunctorHWYTest.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>

#include "autopas/cells/FullParticleCell.h"
#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/utils/generators/UniformGenerator.h"
#include "molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h"
#include "molecularDynamicsLibrary/AxilrodTellerMutoFunctorHWY.h"

/**
 * Initializes the particle properties library when the test uses mixing.
 */
void ATMFunctorHWYTest::SetUp() {
  bool mixing = std::get<0>(GetParam());
  if (mixing) {
    setupPPL();
  }
}

/**
 * Registers five site types and precomputes their ATM mixing coefficients.
 */
void ATMFunctorHWYTest::setupPPL() {
  _PPL.addSiteType(0, 1.);
  _PPL.addATMParametersToSite(0, 0.6);
  _PPL.addSiteType(1, 1.5);
  _PPL.addATMParametersToSite(1, 0.8);
  _PPL.addSiteType(2, 2.);
  _PPL.addATMParametersToSite(2, 1.0);
  _PPL.addSiteType(3, 2.5);
  _PPL.addATMParametersToSite(3, 1.2);
  _PPL.addSiteType(4, 3.);
  _PPL.addATMParametersToSite(4, 1.4);
  _PPL.calculateMixingCoefficients();
}

/**
 * Compares nonempty SoA buffers by index, checking IDs exactly and positions and forces within _maxError.
 */
template <class SoA_T>
bool ATMFunctorHWYTest::SoAParticlesEqual(const autopas::SoA<SoA_T> &soa1, const autopas::SoA<SoA_T> &soa2) {
  bool ok = true;

  if (!(soa1.size() > 0)) {
    EXPECT_GT(soa1.size(), 0);
    ok = false;
  }

  if (soa1.size() != soa2.size()) {
    EXPECT_EQ(soa1.size(), soa2.size());
    ok = false;
  }

  const auto *idptr1 = soa1.template begin<Molecule::AttributeNames::id>();
  const auto *idptr2 = soa2.template begin<Molecule::AttributeNames::id>();

  const auto *xptr1 = soa1.template begin<Molecule::AttributeNames::posX>();
  const auto *yptr1 = soa1.template begin<Molecule::AttributeNames::posY>();
  const auto *zptr1 = soa1.template begin<Molecule::AttributeNames::posZ>();
  const auto *xptr2 = soa2.template begin<Molecule::AttributeNames::posX>();
  const auto *yptr2 = soa2.template begin<Molecule::AttributeNames::posY>();
  const auto *zptr2 = soa2.template begin<Molecule::AttributeNames::posZ>();

  const auto *fxptr1 = soa1.template begin<Molecule::AttributeNames::forceX>();
  const auto *fyptr1 = soa1.template begin<Molecule::AttributeNames::forceY>();
  const auto *fzptr1 = soa1.template begin<Molecule::AttributeNames::forceZ>();
  const auto *fxptr2 = soa2.template begin<Molecule::AttributeNames::forceX>();
  const auto *fyptr2 = soa2.template begin<Molecule::AttributeNames::forceY>();
  const auto *fzptr2 = soa2.template begin<Molecule::AttributeNames::forceZ>();

  const size_t n = std::min(soa1.size(), soa2.size());
  for (size_t i = 0; i < n; ++i) {
    if (idptr1[i] != idptr2[i]) {
      EXPECT_EQ(idptr1[i], idptr2[i]);
      ok = false;
    }

    auto near = [&](double a, double b, const char *msg) {
      if (std::abs(a - b) > _maxError) {
        EXPECT_NEAR(a, b, _maxError) << msg << " (i=" << i << ", id=" << idptr1[i] << ")";
        ok = false;
      }
    };

    near(xptr1[i], xptr2[i], "posX");
    near(yptr1[i], yptr2[i], "posY");
    near(zptr1[i], zptr2[i], "posZ");
    near(fxptr1[i], fxptr2[i], "forceX");
    near(fyptr1[i], fyptr2[i], "forceY");
    near(fzptr1[i], fzptr2[i], "forceZ");
  }

  return ok;
}

/**
 * Checks particle IDs, positions and forces and returns whether the current test is still free of failures.
 */
bool ATMFunctorHWYTest::particleEqual(const Molecule &p1, const Molecule &p2) {
  EXPECT_EQ(p1.getID(), p2.getID());

  EXPECT_NEAR(p1.getR()[0], p2.getR()[0], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getR()[1], p2.getR()[1], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getR()[2], p2.getR()[2], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getF()[0], p2.getF()[0], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getF()[1], p2.getF()[1], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getF()[2], p2.getF()[2], _maxError) << "for particle pair " << p1.getID();

  // clang-format off
  return not ::testing::Test::HasFailure();
  // clang-format on
}

/**
 * Checks that both cells are nonempty and equally sized, then compares their particles in storage order.
 */
bool ATMFunctorHWYTest::AoSParticlesEqual(const FMCell &cell1, const FMCell &cell2) {
  EXPECT_GT(cell1.size(), 0);
  EXPECT_EQ(cell1.size(), cell2.size());

  bool ret = true;
  for (size_t i = 0; i < std::min(cell1.size(), cell2.size()); ++i) {
    ret = ret and particleEqual(cell1._particles[i], cell2._particles[i]);
  }

  return ret;
}

/**
 * Compares SoAFunctorTriple across three cells, including particle data, potential energy and virial.
 */
template <bool mixing>
void ATMFunctorHWYTest::testATMFunctorVSATMFunctorHWYThreeCells(bool newton3, bool doDeleteSomeParticles) {
  FMCell cell1HWY;
  FMCell cell2HWY;
  FMCell cell3HWY;

  size_t numParticles = 7;

  Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(
      cell1HWY, defaultParticle, _lowCorner, {_highCorner[0] / 3.0, _highCorner[1], _highCorner[2]}, numParticles);
  autopas::generators::UniformGenerator::fillWithParticles(
      cell2HWY, defaultParticle, {_highCorner[0] / 3.0, _lowCorner[1], _lowCorner[2]},
      {(_highCorner[0] / 3.0) * 2.0, _highCorner[1], _highCorner[2]}, numParticles);
  autopas::generators::UniformGenerator::fillWithParticles(cell3HWY, defaultParticle,
                                                           {(_highCorner[0] / 3.0) * 2.0, _lowCorner[1], _lowCorner[2]},
                                                           _highCorner, numParticles);

  for (auto &particle : cell1HWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }
  for (auto &particle : cell2HWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 4) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
    particle.setTypeId(particle.getID() % 5);
  }
  for (auto &particle : cell3HWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 6) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
    particle.setTypeId(particle.getID() % 5);
  }

  // copy cells
  FMCell cell1NoHWY(cell1HWY);
  FMCell cell2NoHWY(cell2HWY);
  FMCell cell3NoHWY(cell3HWY);

  auto atmFunctorNoHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto atmFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  if constexpr (not mixing) {
    atmFunctorNoHWY.setParticleProperties(_nu);
    atmFunctorHWY.setParticleProperties(_nu);
  }

  atmFunctorHWY.initTraversal();
  atmFunctorNoHWY.initTraversal();

  ASSERT_NO_FATAL_FAILURE(assertTripletEqual(cell1HWY, cell1NoHWY, cell2HWY, cell2NoHWY, cell3HWY, cell3NoHWY,
                                             AoSParticlesEqual, "after copy initialization."));

  atmFunctorNoHWY.SoALoader(cell1NoHWY, cell1NoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorNoHWY.SoALoader(cell2NoHWY, cell2NoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorNoHWY.SoALoader(cell3NoHWY, cell3NoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorHWY.SoALoader(cell1HWY, cell1HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorHWY.SoALoader(cell2HWY, cell2HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorHWY.SoALoader(cell3HWY, cell3HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);

  ASSERT_NO_FATAL_FAILURE(assertTripletEqual(
      cell1HWY._particleSoABuffer, cell1NoHWY._particleSoABuffer, cell2HWY._particleSoABuffer,
      cell2NoHWY._particleSoABuffer, cell3HWY._particleSoABuffer, cell3NoHWY._particleSoABuffer,
      [](const auto &a, const auto &b) { return ATMFunctorHWYTest::SoAParticlesEqual(a, b); }, "after loading."));

  atmFunctorNoHWY.SoAFunctorTriple(cell1NoHWY._particleSoABuffer, cell2NoHWY._particleSoABuffer,
                                   cell3NoHWY._particleSoABuffer, newton3);
  atmFunctorHWY.SoAFunctorTriple(cell1HWY._particleSoABuffer, cell2HWY._particleSoABuffer, cell3HWY._particleSoABuffer,
                                 newton3);

  ASSERT_NO_FATAL_FAILURE(assertTripletEqual(
      cell1HWY._particleSoABuffer, cell1NoHWY._particleSoABuffer, cell2HWY._particleSoABuffer,
      cell2NoHWY._particleSoABuffer, cell3HWY._particleSoABuffer, cell3NoHWY._particleSoABuffer,
      [](const auto &a, const auto &b) { return ATMFunctorHWYTest::SoAParticlesEqual(a, b); },
      "after applying functor."));

  atmFunctorHWY.SoAExtractor(cell1HWY, cell1HWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell2HWY, cell2HWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell3HWY, cell3HWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell1NoHWY, cell1NoHWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell2NoHWY, cell2NoHWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell3NoHWY, cell3NoHWY._particleSoABuffer, 0);

  ASSERT_NO_FATAL_FAILURE(assertTripletEqual(cell1HWY, cell1NoHWY, cell2HWY, cell2NoHWY, cell3HWY, cell3NoHWY,
                                             AoSParticlesEqual, "after extracting."));

  atmFunctorHWY.endTraversal(newton3);
  atmFunctorNoHWY.endTraversal(newton3);

  EXPECT_NEAR(atmFunctorHWY.getPotentialEnergy(), atmFunctorNoHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(atmFunctorHWY.getVirial(), atmFunctorNoHWY.getVirial(), _maxError) << "global virial";
}

/**
 * Compares SoAFunctorPair across two cells, including particle data, potential energy and virial.
 */
template <bool mixing>
void ATMFunctorHWYTest::testATMFunctorVSATMFunctorHWYTwoCells(bool newton3, bool doDeleteSomeParticles) {
  FMCell cell1HWY;
  FMCell cell2HWY;

  size_t numParticles = 7;

  Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(
      cell1HWY, defaultParticle, _lowCorner, {_highCorner[0] / 2, _highCorner[1], _highCorner[2]}, numParticles);
  autopas::generators::UniformGenerator::fillWithParticles(
      cell2HWY, defaultParticle, {_highCorner[0] / 2, _lowCorner[1], _lowCorner[2]}, _highCorner, numParticles);

  for (auto &particle : cell1HWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }
  for (auto &particle : cell2HWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 4) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
    particle.setTypeId(particle.getID() % 5);
  }

  // copy cells
  FMCell cell1NoHWY(cell1HWY);
  FMCell cell2NoHWY(cell2HWY);

  auto atmFunctorNoHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto atmFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  if constexpr (not mixing) {
    atmFunctorNoHWY.setParticleProperties(_nu);
    atmFunctorHWY.setParticleProperties(_nu);
  }

  atmFunctorHWY.initTraversal();
  atmFunctorNoHWY.initTraversal();

  ASSERT_NO_FATAL_FAILURE(
      assertPairEqual(cell1HWY, cell1NoHWY, cell2HWY, cell2NoHWY, AoSParticlesEqual, "after copy initialization."));

  atmFunctorNoHWY.SoALoader(cell1NoHWY, cell1NoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorNoHWY.SoALoader(cell2NoHWY, cell2NoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorHWY.SoALoader(cell1HWY, cell1HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorHWY.SoALoader(cell2HWY, cell2HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);

  ASSERT_NO_FATAL_FAILURE(assertPairEqual(
      cell1HWY._particleSoABuffer, cell1NoHWY._particleSoABuffer, cell2HWY._particleSoABuffer,
      cell2NoHWY._particleSoABuffer,
      [](const auto &a, const auto &b) { return ATMFunctorHWYTest::SoAParticlesEqual(a, b); }, "after loading."));

  atmFunctorNoHWY.SoAFunctorPair(cell1NoHWY._particleSoABuffer, cell2NoHWY._particleSoABuffer, newton3);
  atmFunctorHWY.SoAFunctorPair(cell1HWY._particleSoABuffer, cell2HWY._particleSoABuffer, newton3);

  ASSERT_NO_FATAL_FAILURE(assertPairEqual(
      cell1HWY._particleSoABuffer, cell1NoHWY._particleSoABuffer, cell2HWY._particleSoABuffer,
      cell2NoHWY._particleSoABuffer,
      [](const auto &a, const auto &b) { return ATMFunctorHWYTest::SoAParticlesEqual(a, b); },
      "after applying functor."));

  atmFunctorHWY.SoAExtractor(cell1HWY, cell1HWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell2HWY, cell2HWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell1NoHWY, cell1NoHWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cell2NoHWY, cell2NoHWY._particleSoABuffer, 0);

  ASSERT_NO_FATAL_FAILURE(
      assertPairEqual(cell1HWY, cell1NoHWY, cell2HWY, cell2NoHWY, AoSParticlesEqual, "after extracting."));

  atmFunctorHWY.endTraversal(newton3);
  atmFunctorNoHWY.endTraversal(newton3);

  EXPECT_NEAR(atmFunctorHWY.getPotentialEnergy(), atmFunctorNoHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(atmFunctorHWY.getVirial(), atmFunctorNoHWY.getVirial(), _maxError) << "global virial";
}

/**
 * Compares SoAFunctorSingle within one cell, including particle data, potential energy and virial.
 */
template <bool mixing>
void ATMFunctorHWYTest::testATMFunctorVSATMFunctorHWYOneCell(bool newton3, bool doDeleteSomeParticles) {
  FMCell cellHWY;

  size_t numParticles = 7;

  Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(cellHWY, defaultParticle, _lowCorner, _highCorner,
                                                           numParticles);

  for (auto &particle : cellHWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }

  // copy cells
  FMCell cellNoHWY(cellHWY);

  auto atmFunctorNoHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto atmFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  if constexpr (not mixing) {
    atmFunctorNoHWY.setParticleProperties(_nu);
    atmFunctorHWY.setParticleProperties(_nu);
  }

  ASSERT_TRUE(AoSParticlesEqual(cellHWY, cellNoHWY)) << "Cells not equal after copy initialization.";

  atmFunctorHWY.initTraversal();
  atmFunctorNoHWY.initTraversal();

  atmFunctorNoHWY.SoALoader(cellNoHWY, cellNoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  atmFunctorHWY.SoALoader(cellHWY, cellHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);

  ASSERT_TRUE(SoAParticlesEqual(cellHWY._particleSoABuffer, cellNoHWY._particleSoABuffer))
      << "Cells not equal after loading.";

  atmFunctorNoHWY.SoAFunctorSingle(cellNoHWY._particleSoABuffer, newton3);
  atmFunctorHWY.SoAFunctorSingle(cellHWY._particleSoABuffer, newton3);

  ASSERT_TRUE(SoAParticlesEqual(cellHWY._particleSoABuffer, cellNoHWY._particleSoABuffer))
      << "Cells not equal after applying functor.";

  atmFunctorHWY.SoAExtractor(cellHWY, cellHWY._particleSoABuffer, 0);
  atmFunctorHWY.SoAExtractor(cellNoHWY, cellNoHWY._particleSoABuffer, 0);

  ASSERT_TRUE(AoSParticlesEqual(cellHWY, cellNoHWY)) << "Cells 1 not equal after extracting.";

  atmFunctorHWY.endTraversal(newton3);
  atmFunctorNoHWY.endTraversal(newton3);

  EXPECT_NEAR(atmFunctorHWY.getPotentialEnergy(), atmFunctorNoHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(atmFunctorHWY.getVirial(), atmFunctorNoHWY.getVirial(), _maxError) << "global virial";
}

/**
 * Runs both AoS functors on the same particle triplets and compares forces, potential energy and virial.
 */
template <bool mixing>
void ATMFunctorHWYTest::testATMFunctorVSATMFunctorHWYAoS(bool newton3, bool doDeleteSomeParticles) {
  FMCell cellHWY;

  constexpr size_t numParticles = 7;

  Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(cellHWY, defaultParticle, _lowCorner, _highCorner,
                                                           numParticles);

  for (auto &particle : cellHWY) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) {
        autopas::internal::markParticleAsDeleted(particle);
      }
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }

  // copy cells
  FMCell cellNoHWY(cellHWY);

  auto atmFunctorNoHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctor<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto atmFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::AxilrodTellerMutoFunctorHWY<Molecule, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  if constexpr (not mixing) {
    atmFunctorNoHWY.setParticleProperties(_nu);
    atmFunctorHWY.setParticleProperties(_nu);
  }

  ASSERT_TRUE(AoSParticlesEqual(cellHWY, cellNoHWY)) << "Cells not equal after copy initialization.";

  atmFunctorHWY.initTraversal();
  atmFunctorNoHWY.initTraversal();

  for (size_t i = 0; i < numParticles; ++i) {
    for (size_t j = newton3 ? i + 1 : 0; j < numParticles; ++j) {
      if (j == i) continue;
      for (size_t k = newton3 ? j + 1 : 0; k < numParticles; ++k) {
        if (k == i || k == j) continue;

        atmFunctorNoHWY.AoSFunctor(cellNoHWY[i], cellNoHWY[j], cellNoHWY[k], newton3);
        atmFunctorHWY.AoSFunctor(cellHWY[i], cellHWY[j], cellHWY[k], newton3);
      }
    }
  }

  ASSERT_TRUE(AoSParticlesEqual(cellHWY, cellNoHWY)) << "Cells not equal after applying AoSfunctor.";

  atmFunctorHWY.endTraversal(newton3);
  atmFunctorNoHWY.endTraversal(newton3);

  EXPECT_NEAR(atmFunctorHWY.getPotentialEnergy(), atmFunctorNoHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(atmFunctorHWY.getVirial(), atmFunctorNoHWY.getVirial(), _maxError) << "global virial";
}

/**
 * Checks that pair and triple interactions leave neighbor forces unchanged when Newton3 is disabled.
 */
TEST(ATMFunctorHWYViewTest, nonNewton3PreservesNeighborForces) {
  mdLib::AxilrodTellerMutoFunctorHWY<Molecule> functor(5.);
  functor.setParticleProperties(1.);
  FMCell first, second, third;
  first.addParticle(Molecule({0., 0., 0.}, {}, 0, 0));
  second.addParticle(Molecule({1., 0., 0.}, {}, 1, 0));
  second.addParticle(Molecule({0., 1., 0.}, {}, 2, 0));
  third.addParticle(Molecule({0., 0., 1.}, {}, 3, 0));
  functor.SoALoader(first, first._particleSoABuffer, 0, false);
  functor.SoALoader(second, second._particleSoABuffer, 0, false);
  functor.SoALoader(third, third._particleSoABuffer, 0, false);

  // Adding even a zero force can change the bit pattern of a signaling NaN.
  auto *fx = second._particleSoABuffer.begin<Molecule::AttributeNames::forceX>();
  const auto sentinel = std::numeric_limits<double>::signaling_NaN();
  functor.initTraversal();
  fx[1] = sentinel;
  functor.SoAFunctorPair(first._particleSoABuffer, second._particleSoABuffer, false);
  EXPECT_EQ(std::bit_cast<uint64_t>(fx[1]), std::bit_cast<uint64_t>(sentinel));
  fx[1] = sentinel;
  functor.SoAFunctorTriple(first._particleSoABuffer, second._particleSoABuffer, third._particleSoABuffer, false);
  EXPECT_EQ(std::bit_cast<uint64_t>(fx[1]), std::bit_cast<uint64_t>(sentinel));
  functor.endTraversal(false);
}

/**
 * Checks that Newton3 updates the last particle in a partial SIMD block without writing beyond the view.
 */
TEST(ATMFunctorHWYViewTest, newton3PreservesForcesBeyondAlignedView) {
  const size_t lanes = mdLib::_vecLengthDouble;
  if (lanes == 1) GTEST_SKIP() << "A partial vector requires multiple lanes.";

  mdLib::AxilrodTellerMutoFunctorHWY<Molecule> functor(5.);
  functor.setParticleProperties(1.);
  FMCell first, second, third;
  first.addParticle(Molecule({0., 0., 0.}, {}, 0, 0));
  second.addParticle(Molecule({1., 0., 0.}, {}, 1, 0));
  const size_t viewSize = lanes + 1;
  for (size_t k = 0; k < 2 * lanes; ++k) {
    third.addParticle(Molecule({0., 1., static_cast<double>(k) / viewSize}, {}, k + 2, 0));
  }
  functor.SoALoader(first, first._particleSoABuffer, 0, false);
  functor.SoALoader(second, second._particleSoABuffer, 0, false);
  functor.SoALoader(third, third._particleSoABuffer, 0, false);

  // Even adding zero can quiet a signaling NaN. Compare bits to detect writes past the view.
  auto *fx = third._particleSoABuffer.begin<Molecule::AttributeNames::forceX>();
  const double sentinel = std::numeric_limits<double>::signaling_NaN();
  std::fill(fx + viewSize, fx + 2 * lanes, sentinel);
  auto view = third._particleSoABuffer.constructView(0, viewSize);
  functor.initTraversal();
  functor.SoAFunctorTriple(first._particleSoABuffer, second._particleSoABuffer, view, true);
  functor.endTraversal(true);

  // Only one triplet contributes to the last particle in the view.
  mdLib::AxilrodTellerMutoFunctor<Molecule> reference(5.);
  reference.setParticleProperties(1.);
  reference.initTraversal();
  reference.AoSFunctor(first[0], second[0], third[viewSize - 1], true);
  reference.endTraversal(true);
  const auto expected = third[viewSize - 1].getF()[0];
  ASSERT_TRUE(std::isfinite(expected));
  EXPECT_NEAR(fx[viewSize - 1], expected, 1e-12);
  for (size_t k = viewSize; k < 2 * lanes; ++k) {
    EXPECT_EQ(std::bit_cast<uint64_t>(fx[k]), std::bit_cast<uint64_t>(sentinel));
  }
}

/**
 * Checks the hit rate and FLOP count for active triplets and owned particles with and without Newton3.
 */
TEST(ATMFunctorHWYCounterTest, countsActiveTripletsAndOwnedContributions) {
  ParticlePropertiesLibrary<double, size_t> ppl(2.);
  ppl.addSiteType(0, 1.);
  ppl.addATMParametersToSite(0, 1.);
  ppl.calculateMixingCoefficients();
  mdLib::AxilrodTellerMutoFunctorHWY<Molecule, true, autopas::FunctorN3Modes::Both, true, true> functor(2., ppl);

  FMCell first, second, third;
  first.addParticle(Molecule({0., 0., 0.}, {}, 0, 0));
  second.addParticle(Molecule({1., 0., 0.}, {}, 1, 0));
  third.addParticle(Molecule({0., 1., 0.}, {}, 2, 0));
  third.addParticle(Molecule({0., 0., 1.}, {}, 3, 0));
  third.addParticle(Molecule({8., 0., 0.}, {}, 4, 0));
  functor.SoALoader(first, first._particleSoABuffer, 0, false);
  functor.SoALoader(second, second._particleSoABuffer, 0, false);
  functor.SoALoader(third, third._particleSoABuffer, 0, false);
  auto *ownership = third._particleSoABuffer.begin<Molecule::AttributeNames::ownershipState>();
  ownership[0] = autopas::OwnershipState::halo;
  ownership[1] = autopas::OwnershipState::dummy;

  for (bool newton3 : {true, false}) {
    functor.initTraversal();
    EXPECT_EQ(functor.getNumFLOPs(), 0u);
    EXPECT_DOUBLE_EQ(functor.getHitRate(), 0.);
    functor.SoAFunctorTriple(first._particleSoABuffer, second._particleSoABuffer, third._particleSoABuffer, newton3);
    functor.endTraversal(newton3);
    EXPECT_DOUBLE_EQ(functor.getHitRate(), 0.5);
    // Seven distances, one accepted triplet, and contributions from owned i (and j with Newton3).
    EXPECT_EQ(functor.getNumFLOPs(), 7 * 8 + (newton3 ? 100 + 23 : 59 + 13));
  }
}

/**
 * Compares the AoS results of the Highway and reference ATM functors.
 */
TEST_P(ATMFunctorHWYTest, testATMFunctorVSATMFunctorHWYAoS) {
  const auto [mixing, newton3, doDeleteSomeParticle] = GetParam();
  if (mixing) {
    testATMFunctorVSATMFunctorHWYAoS<true>(newton3, doDeleteSomeParticle);
  } else {
    testATMFunctorVSATMFunctorHWYAoS<false>(newton3, doDeleteSomeParticle);
  }
}

/**
 * Compares the Highway and reference ATM functors for interactions within one aligned SoA cell.
 */
TEST_P(ATMFunctorHWYTest, testATMFunctorVSATMFunctorHWYOneCellAlignedAccess) {
  const auto [mixing, newton3, doDeleteSomeParticle] = GetParam();
  if (mixing) {
    testATMFunctorVSATMFunctorHWYOneCell<true>(newton3, doDeleteSomeParticle);
  } else {
    testATMFunctorVSATMFunctorHWYOneCell<false>(newton3, doDeleteSomeParticle);
  }
}

/**
 * Compares the Highway and reference ATM functors for interactions between two aligned SoA cells.
 */
TEST_P(ATMFunctorHWYTest, testATMFunctorVSATMFunctorHWYTwoCellsAlignedAccess) {
  const auto [mixing, newton3, doDeleteSomeParticle] = GetParam();
  if (mixing) {
    testATMFunctorVSATMFunctorHWYTwoCells<true>(newton3, doDeleteSomeParticle);
  } else {
    testATMFunctorVSATMFunctorHWYTwoCells<false>(newton3, doDeleteSomeParticle);
  }
}

/**
 * Compares the Highway and reference ATM functors for interactions across three aligned SoA cells.
 */
TEST_P(ATMFunctorHWYTest, testATMFunctorVSATMFunctorHWYThreeCellsAlignedAccess) {
  const auto [mixing, newton3, doDeleteSomeParticle] = GetParam();
  if (mixing) {
    testATMFunctorVSATMFunctorHWYThreeCells<true>(newton3, doDeleteSomeParticle);
  } else {
    testATMFunctorVSATMFunctorHWYThreeCells<false>(newton3, doDeleteSomeParticle);
  }
}

/**
 * Builds the test name from the mixing, Newton3 and particle deletion settings.
 */
static auto toString = [](const auto &info) {
  const auto [mixing, newton3, doDeleteSomeParticle] = info.param;
  std::stringstream resStream;
  resStream << (mixing ? "mixingEnabled" : "mixingDisabled") << "_" << (newton3 ? "N3" : "noN3") << "_"
            << (doDeleteSomeParticle ? "withDeletions" : "noDeletions");
  std::string res = resStream.str();
  std::replace(res.begin(), res.end(), '-', '_');
  std::replace(res.begin(), res.end(), '.', '_');
  return res;
};

INSTANTIATE_TEST_SUITE_P(Generated, ATMFunctorHWYTest,
                         ::testing::Combine(::testing::Bool(), ::testing::Bool(), ::testing::Bool()), toString);