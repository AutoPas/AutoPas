/**
 * @file LJFunctorTestHWY.cpp
 * @author Luis Gall
 * @date 23/04/24
 */

#include "LJFunctorTestHWY.h"

#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "autopas/baseFunctors/CellFunctor.h"
#include "autopas/cells/FullParticleCell.h"
#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/utils/generators/UniformGenerator.h"
#include "molecularDynamicsLibrary/LJFunctor.h"

void LJFunctorTestHWY::SetUp() {
  bool mixing = std::get<0>(GetParam());
  if (mixing) {
    setupPPL();
    setupPPLScalingCutoff();
  }
}

void LJFunctorTestHWY::setupPPL() {
  _PPL.addSiteType(0, 1.0);
  _PPL.addLJParametersToSite(0, 1.0, 1.4);
  _PPL.addSiteType(1, 1.5);
  _PPL.addLJParametersToSite(1, 1.1, 1.3);
  _PPL.addSiteType(2, 2.);
  _PPL.addLJParametersToSite(2, 1.2, 1.2);
  _PPL.addSiteType(3, 2.5);
  _PPL.addLJParametersToSite(3, 1.3, 1.1);
  _PPL.addSiteType(4, 3.);
  _PPL.addLJParametersToSite(4, 1.5, 1.0);
  _PPL.calculateMixingCoefficients();
}

void LJFunctorTestHWY::setupPPLScalingCutoff() {
  _PPLScalingCutoff.addSiteType(0, 1.0);
  _PPLScalingCutoff.addLJParametersToSite(0, 1.0, 1.2);
  _PPLScalingCutoff.addSiteType(1, 1.5);
  _PPLScalingCutoff.addLJParametersToSite(1, 1.1, 0.6);
  _PPLScalingCutoff.addSiteType(2, 2.);
  _PPLScalingCutoff.addLJParametersToSite(2, 1.2, 0.1);
  _PPLScalingCutoff.calculateMixingCoefficients();
}

template <class SoAType>
bool LJFunctorTestHWY::checkSoAParticlesAreEqual(const autopas::SoA<SoAType> &soa1, const autopas::SoA<SoAType> &soa2) {
  EXPECT_GT(soa1.size(), 0);
  EXPECT_EQ(soa1.size(), soa2.size());

  const unsigned long *const __restrict idptr1 = soa1.template begin<Molecule::AttributeNames::id>();
  const unsigned long *const __restrict idptr2 = soa2.template begin<Molecule::AttributeNames::id>();

  const double *const __restrict xptr1 = soa1.template begin<Molecule::AttributeNames::posX>();
  const double *const __restrict yptr1 = soa1.template begin<Molecule::AttributeNames::posY>();
  const double *const __restrict zptr1 = soa1.template begin<Molecule::AttributeNames::posZ>();
  const double *const __restrict xptr2 = soa2.template begin<Molecule::AttributeNames::posX>();
  const double *const __restrict yptr2 = soa2.template begin<Molecule::AttributeNames::posY>();
  const double *const __restrict zptr2 = soa2.template begin<Molecule::AttributeNames::posZ>();

  const double *const __restrict fxptr1 = soa1.template begin<Molecule::AttributeNames::forceX>();
  const double *const __restrict fyptr1 = soa1.template begin<Molecule::AttributeNames::forceY>();
  const double *const __restrict fzptr1 = soa1.template begin<Molecule::AttributeNames::forceZ>();
  const double *const __restrict fxptr2 = soa2.template begin<Molecule::AttributeNames::forceX>();
  const double *const __restrict fyptr2 = soa2.template begin<Molecule::AttributeNames::forceY>();
  const double *const __restrict fzptr2 = soa2.template begin<Molecule::AttributeNames::forceZ>();

  for (size_t i = 0; i < soa1.size(); ++i) {
    EXPECT_EQ(idptr1[i], idptr2[i]);

    EXPECT_NEAR(xptr1[i], xptr2[i], _maxError) << "for particle pair " << idptr1[i] << " and i=" << i;
    EXPECT_NEAR(yptr1[i], yptr2[i], _maxError) << "for particle pair " << idptr1[i] << " and i=" << i;
    EXPECT_NEAR(zptr1[i], zptr2[i], _maxError) << "for particle pair " << idptr1[i] << " and i=" << i;
    EXPECT_NEAR(fxptr1[i], fxptr2[i], _maxError) << "for particle pair " << idptr1[i] << " and i=" << i;
    EXPECT_NEAR(fyptr1[i], fyptr2[i], _maxError) << "for particle pair " << idptr1[i] << " and i=" << i;
    EXPECT_NEAR(fzptr1[i], fzptr2[i], _maxError) << "for particle pair " << idptr1[i] << " and i=" << i;
  }

  return not HasFailure();
}

bool LJFunctorTestHWY::checkParticlesAreEqual(const Molecule &p1, const Molecule &p2) {
  EXPECT_EQ(p1.getID(), p2.getID());

  EXPECT_NEAR(p1.getR()[0], p2.getR()[0], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getR()[1], p2.getR()[1], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getR()[2], p2.getR()[2], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getF()[0], p2.getF()[0], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getF()[1], p2.getF()[1], _maxError) << "for particle pair " << p1.getID();
  EXPECT_NEAR(p1.getF()[2], p2.getF()[2], _maxError) << "for particle pair " << p1.getID();

  return not HasFailure();
}

bool LJFunctorTestHWY::checkAoSParticlesAreEqual(const FMCell &cell1, const FMCell &cell2) {
  EXPECT_GT(cell1.size(), 0);
  EXPECT_EQ(cell1.size(), cell2.size());

  bool allEqual = true;

  for (size_t i = 0; i < std::min(cell1.size(), cell2.size()); ++i) {
    if (not checkParticlesAreEqual(cell1._particles[i], cell2._particles[i])) {
      allEqual = false;
    }
  }

  return allEqual;
}

template <bool mixing, bool sorted>
void LJFunctorTestHWY::testLJFunctorvsLJFunctorHWYTwoCells(bool newton3, bool doDeleteSomeParticles,
                                                           VectorizationPattern pattern,
                                                           autopas::SortingDirectionOption direction, bool reversed) {
  std::array<double, 3> cell1Low{}, cell1High{}, cell2Low{}, cell2High{}, sortingDirection{};

  switch (direction) {
    case autopas::SortingDirectionOption::face:
      cell1Low = _lowCorner;
      cell1High = _highCorner;
      cell2Low = {_highCorner[0], _lowCorner[1], _lowCorner[2]};
      cell2High = {2 * _highCorner[0], _highCorner[1], _highCorner[2]};
      sortingDirection = {1.0, 0.0, 0.0};
      break;
    case autopas::SortingDirectionOption::edge:
      cell1Low = _lowCorner;
      cell1High = _highCorner;
      cell2Low = {_highCorner[0], _highCorner[1], _lowCorner[2]};
      cell2High = {2 * _highCorner[0], 2 * _highCorner[1], _highCorner[2]};
      sortingDirection = {1.0 / std::sqrt(2.0), 1.0 / std::sqrt(2.0), 0.0};
      break;
    case autopas::SortingDirectionOption::corner:
      cell1Low = _lowCorner;
      cell1High = _highCorner;
      cell2Low = _highCorner;
      cell2High = {2 * _highCorner[0], 2 * _highCorner[1], 2 * _highCorner[2]};
      sortingDirection = {1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)};
      break;
  }

  // Swapping cell1 and cell2 leaves the sorting axis unchanged but makes cell1 the one with higher projections.
  if (reversed) {
    std::swap(cell1Low, cell2Low);
    std::swap(cell1High, cell2High);
  }

  const size_t numParticles = 23;
  const Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);

  FMCell cell1Ref, cell2Ref;
  autopas::generators::UniformGenerator::fillWithParticles(cell1Ref, defaultParticle, cell1Low, cell1High,
                                                           numParticles);
  autopas::generators::UniformGenerator::fillWithParticles(cell2Ref, defaultParticle, cell2Low, cell2High,
                                                           numParticles);

  for (auto &particle : cell1Ref) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 11) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 12) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) particle.setTypeId(particle.getID() % 5);
  }
  for (auto &particle : cell2Ref) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 4) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 20) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 17) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) particle.setTypeId(particle.getID() % 5);
  }

  FMCell cell1HWY(cell1Ref), cell2HWY(cell2Ref);

  constexpr bool shifting = true;

  auto ljFunctor = [&]() {
    if constexpr (mixing)
      return mdLib::LJFunctor<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    else
      return mdLib::LJFunctor<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
  }();

  auto ljFunctorHWY = [&]() {
    if constexpr (mixing)
      return mdLib::LJFunctorHWY<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff,
                                                                                                std::ref(_PPL));
    else
      return mdLib::LJFunctorHWY<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
  }();
  ljFunctorHWY.setVecPattern(pattern);

  if constexpr (not mixing) {
    ljFunctor.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
    ljFunctorHWY.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
  }

  ljFunctor.initTraversal();
  ljFunctorHWY.initTraversal();

  ljFunctor.SoALoader(cell1Ref, cell1Ref._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctor.SoALoader(cell2Ref, cell2Ref._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctorHWY.SoALoader(cell1HWY, cell1HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctorHWY.SoALoader(cell2HWY, cell2HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);

  ljFunctor.SoAFunctorPair(cell1Ref._particleSoABuffer, cell2Ref._particleSoABuffer, newton3);

  if constexpr (sorted) {
    autopas::internal::CellFunctor<FMCell, decltype(ljFunctorHWY), /*bidirectional=*/false> cf(
        ljFunctorHWY, _cutoff, autopas::DataLayoutOption::soa, newton3);
    cf.setSoASortingThresholds(autopas::SortingThresholdInfoSingle{0});
    cf.processCellPair(cell1HWY, cell2HWY, sortingDirection);
  } else {
    ljFunctorHWY.SoAFunctorPair(cell1HWY._particleSoABuffer, cell2HWY._particleSoABuffer, newton3);
  }

  EXPECT_TRUE(checkSoAParticlesAreEqual(cell1HWY._particleSoABuffer, cell1Ref._particleSoABuffer))
      << "cell1 mismatch after applying functor.";
  EXPECT_TRUE(checkSoAParticlesAreEqual(cell2HWY._particleSoABuffer, cell2Ref._particleSoABuffer))
      << "cell2 mismatch after applying functor.";

  ljFunctor.endTraversal(newton3);
  ljFunctorHWY.endTraversal(newton3);

  EXPECT_NEAR(ljFunctor.getPotentialEnergy(), ljFunctorHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(ljFunctor.getVirial(), ljFunctorHWY.getVirial(), _maxError) << "global virial";
}

template <bool mixing>
void LJFunctorTestHWY::testLJFunctorvsLJFunctorHWYTwoCellsUseUnalignedViews(bool newton3, bool doDeleteSomeParticles,
                                                                            VectorizationPattern pattern) {
  const std::array<double, 3> cell1Low = _lowCorner;
  const std::array<double, 3> cell1High = _highCorner;
  const std::array<double, 3> cell2Low = {_highCorner[0], _lowCorner[1], _lowCorner[2]};
  const std::array<double, 3> cell2High = {2 * _highCorner[0], _highCorner[1], _highCorner[2]};

  const size_t numParticles = 23;
  const Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);

  FMCell cell1Ref, cell2Ref;
  autopas::generators::UniformGenerator::fillWithParticles(cell1Ref, defaultParticle, cell1Low, cell1High,
                                                           numParticles);
  autopas::generators::UniformGenerator::fillWithParticles(cell2Ref, defaultParticle, cell2Low, cell2High,
                                                           numParticles);

  for (auto &particle : cell1Ref) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 11) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 12) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) particle.setTypeId(particle.getID() % 5);
  }
  for (auto &particle : cell2Ref) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 4) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 20) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 17) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) particle.setTypeId(particle.getID() % 5);
  }

  FMCell cell1HWY(cell1Ref), cell2HWY(cell2Ref);

  constexpr bool shifting = true;

  auto ljFunctor = [&]() {
    if constexpr (mixing)
      return mdLib::LJFunctor<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    else
      return mdLib::LJFunctor<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
  }();

  auto ljFunctorHWY = [&]() {
    if constexpr (mixing)
      return mdLib::LJFunctorHWY<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff,
                                                                                                std::ref(_PPL));
    else
      return mdLib::LJFunctorHWY<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
  }();
  ljFunctorHWY.setVecPattern(pattern);

  if constexpr (not mixing) {
    ljFunctor.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
    ljFunctorHWY.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
  }

  ljFunctor.initTraversal();
  ljFunctorHWY.initTraversal();

  ljFunctor.SoALoader(cell1Ref, cell1Ref._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctor.SoALoader(cell2Ref, cell2Ref._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctorHWY.SoALoader(cell1HWY, cell1HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctorHWY.SoALoader(cell2HWY, cell2HWY._particleSoABuffer, 0, /*skipSoAResize*/ false);

  // Both the reference and the HWY functor operate on sub-views starting at index 1 (dropping particle 0), so
  // neither the pointers passed to the kernels nor the trip count are aligned to the SIMD vector width.
  auto refView1 = cell1Ref._particleSoABuffer.constructView(1, cell1Ref.size());
  auto refView2 = cell2Ref._particleSoABuffer.constructView(1, cell2Ref.size());
  ljFunctor.SoAFunctorPair(refView1, refView2, newton3);

  auto hwyView1 = cell1HWY._particleSoABuffer.constructView(1, cell1HWY.size());
  auto hwyView2 = cell2HWY._particleSoABuffer.constructView(1, cell2HWY.size());
  ljFunctorHWY.SoAFunctorPair(hwyView1, hwyView2, newton3);

  EXPECT_TRUE(checkSoAParticlesAreEqual(cell1HWY._particleSoABuffer, cell1Ref._particleSoABuffer))
      << "cell1 mismatch after applying functor.";
  EXPECT_TRUE(checkSoAParticlesAreEqual(cell2HWY._particleSoABuffer, cell2Ref._particleSoABuffer))
      << "cell2 mismatch after applying functor.";

  ljFunctor.endTraversal(newton3);
  ljFunctorHWY.endTraversal(newton3);

  EXPECT_NEAR(ljFunctor.getPotentialEnergy(), ljFunctorHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(ljFunctor.getVirial(), ljFunctorHWY.getVirial(), _maxError) << "global virial";
}

template <bool mixing>
void LJFunctorTestHWY::testLJFunctorvsLJFunctorHWYOneCell(bool newton3, bool doDeleteSomeParticles,
                                                          bool useUnalignedViews, VectorizationPattern pattern) {
  FMCell cellHWY;

  const size_t numParticles = 23;

  const Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(cellHWY, defaultParticle, _lowCorner, _highCorner,
                                                           numParticles);

  for (auto &particle : cellHWY) {
    if (doDeleteSomeParticles) {
      // pick some arbitrary particles to be marked as deleted
      if (particle.getID() == 3) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 11) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 12) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }

  // copy cells
  FMCell cellNoHWY(cellHWY);
  constexpr bool shifting = true;

  auto ljFunctor = [&]() {
    if constexpr (mixing) {
      return mdLib::LJFunctor<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::LJFunctor<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto ljFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::LJFunctorHWY<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff,
                                                                                                std::ref(_PPL));
    } else {
      return mdLib::LJFunctorHWY<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();
  ljFunctorHWY.setVecPattern(pattern);

  if constexpr (not mixing) {
    ljFunctor.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
    ljFunctorHWY.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
  }

  EXPECT_TRUE(checkAoSParticlesAreEqual(cellHWY, cellNoHWY)) << "Cells not equal after copy initialization.";

  ljFunctorHWY.initTraversal();
  ljFunctor.initTraversal();

  ljFunctor.SoALoader(cellNoHWY, cellNoHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctorHWY.SoALoader(cellHWY, cellHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);

  EXPECT_TRUE(checkSoAParticlesAreEqual(cellHWY._particleSoABuffer, cellNoHWY._particleSoABuffer))
      << "Cells not equal after loading.";

  if (useUnalignedViews) {
    ljFunctor.SoAFunctorSingle(cellNoHWY._particleSoABuffer.constructView(1, cellNoHWY.size()), newton3);
    ljFunctorHWY.SoAFunctorSingle(cellHWY._particleSoABuffer.constructView(1, cellHWY.size()), newton3);
  } else {
    ljFunctor.SoAFunctorSingle(cellNoHWY._particleSoABuffer, newton3);
    ljFunctorHWY.SoAFunctorSingle(cellHWY._particleSoABuffer, newton3);
  }
  EXPECT_TRUE(checkSoAParticlesAreEqual(cellHWY._particleSoABuffer, cellNoHWY._particleSoABuffer))
      << "Cells not equal after applying functor.";

  ljFunctorHWY.SoAExtractor(cellHWY, cellHWY._particleSoABuffer, 0);
  ljFunctorHWY.SoAExtractor(cellNoHWY, cellNoHWY._particleSoABuffer, 0);

  EXPECT_TRUE(checkAoSParticlesAreEqual(cellHWY, cellNoHWY)) << "Cells not equal after extracting.";

  ljFunctorHWY.endTraversal(newton3);
  ljFunctor.endTraversal(newton3);

  EXPECT_NEAR(ljFunctor.getPotentialEnergy(), ljFunctorHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(ljFunctor.getVirial(), ljFunctorHWY.getVirial(), _maxError) << "global virial";
}

template <bool mixing>
void LJFunctorTestHWY::testLJFunctorvsLJFunctorHWYVerlet(bool newton3, bool doDeleteSomeParticles) {
  using namespace autopas::utils::ArrayMath::literals;

  FMCell cellAVX;

  constexpr size_t numParticles = 23;

  const Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(cellAVX, defaultParticle, _lowCorner, _highCorner,
                                                           numParticles);

  for (auto &particle : cellAVX) {
    if (doDeleteSomeParticles) {
      // pick some arbitrary particles to be marked as deleted
      if (particle.getID() == 3) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 11) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 12) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }

  // generate neighbor lists
  std::array<std::vector<size_t, autopas::AlignedAllocator<size_t>>, numParticles> neighborLists;
  for (size_t i = 0; i < numParticles; ++i) {
    for (size_t j = newton3 ? i + 1 : 0; j < numParticles; ++j) {
      if (i == j) {
        continue;
      }
      auto dr = cellAVX[i].getR() - cellAVX[j].getR();
      double dr2 = autopas::utils::ArrayMath::dot(dr, dr);
      if (dr2 <= _interactionLengthSquare) {
        neighborLists[i].push_back(j);
      }
    }
  }

  // copy cells
  FMCell cellHWY(cellAVX);
  constexpr bool shifting = true;
  auto ljFunctor = [&]() {
    if constexpr (mixing) {
      return mdLib::LJFunctor<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::LJFunctor<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto ljFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::LJFunctorHWY<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff,
                                                                                                std::ref(_PPL));
    } else {
      return mdLib::LJFunctorHWY<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  if constexpr (not mixing) {
    ljFunctor.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
    ljFunctorHWY.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
  }

  EXPECT_TRUE(checkAoSParticlesAreEqual(cellAVX, cellHWY)) << "Cells not equal after copy initialization.";

  ljFunctor.initTraversal();
  ljFunctorHWY.initTraversal();

  ljFunctorHWY.SoALoader(cellHWY, cellHWY._particleSoABuffer, 0, /*skipSoAResize*/ false);
  ljFunctor.SoALoader(cellAVX, cellAVX._particleSoABuffer, 0, /*skipSoAResize*/ false);

  EXPECT_TRUE(checkSoAParticlesAreEqual(cellAVX._particleSoABuffer, cellHWY._particleSoABuffer))
      << "Cells not equal after loading.";

  for (size_t i = 0; i < numParticles; ++i) {
    ljFunctorHWY.SoAFunctorVerlet(cellHWY._particleSoABuffer, i, neighborLists[i], newton3);
    ljFunctor.SoAFunctorVerlet(cellAVX._particleSoABuffer, i, neighborLists[i], newton3);
  }

  EXPECT_TRUE(checkSoAParticlesAreEqual(cellAVX._particleSoABuffer, cellHWY._particleSoABuffer))
      << "Cells not equal after applying functor.";

  ljFunctor.SoAExtractor(cellAVX, cellAVX._particleSoABuffer, 0);
  ljFunctor.SoAExtractor(cellHWY, cellHWY._particleSoABuffer, 0);

  EXPECT_TRUE(checkAoSParticlesAreEqual(cellAVX, cellHWY)) << "Cells not equal after extracting.";

  ljFunctor.endTraversal(newton3);
  ljFunctorHWY.endTraversal(newton3);

  EXPECT_NEAR(ljFunctor.getPotentialEnergy(), ljFunctorHWY.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(ljFunctor.getVirial(), ljFunctorHWY.getVirial(), _maxError) << "global virial";
}

template <bool mixing>
void LJFunctorTestHWY::testLJFunctorvsLJFunctorHWYAoS(bool newton3, bool doDeleteSomeParticles) {
  FMCell cellHWY;

  constexpr size_t numParticles = 23;

  const Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);
  autopas::generators::UniformGenerator::fillWithParticles(cellHWY, defaultParticle, _lowCorner, _highCorner,
                                                           numParticles);

  for (auto &particle : cellHWY) {
    if (doDeleteSomeParticles) {
      // pick some arbitrary particles to be marked as deleted
      if (particle.getID() == 3) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 11) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 12) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) {
      particle.setTypeId(particle.getID() % 5);
    }
  }

  // copy cells
  FMCell cellNoHWY(cellHWY);
  constexpr bool shifting = true;

  auto ljFunctor = [&]() {
    if constexpr (mixing) {
      return mdLib::LJFunctor<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff, _PPL);
    } else {
      return mdLib::LJFunctor<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  auto ljFunctorHWY = [&]() {
    if constexpr (mixing) {
      return mdLib::LJFunctorHWY<Molecule, shifting, true, autopas::FunctorN3Modes::Both, true>(_cutoff,
                                                                                                std::ref(_PPL));
    } else {
      return mdLib::LJFunctorHWY<Molecule, shifting, false, autopas::FunctorN3Modes::Both, true>(_cutoff);
    }
  }();

  if constexpr (not mixing) {
    ljFunctor.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
    ljFunctorHWY.setParticleProperties(_epsilon * 24.0, _sigma * _sigma);
  }

  EXPECT_TRUE(checkAoSParticlesAreEqual(cellHWY, cellNoHWY)) << "Cells not equal after copy initialization.";

  ljFunctorHWY.initTraversal();
  ljFunctor.initTraversal();

  for (size_t i = 0; i < numParticles; ++i) {
    for (size_t j = newton3 ? i + 1 : 0; j < numParticles; ++j) {
      if (i == j) {
        continue;
      }
      ljFunctor.AoSFunctor(cellNoHWY[i], cellNoHWY[j], newton3);
      ljFunctorHWY.AoSFunctor(cellHWY[i], cellHWY[j], newton3);
    }
  }

  EXPECT_TRUE(checkAoSParticlesAreEqual(cellHWY, cellNoHWY)) << "Cells not equal after applying AoSfunctor.";

  ljFunctorHWY.endTraversal(newton3);
  ljFunctor.endTraversal(newton3);

  EXPECT_NEAR(ljFunctorHWY.getPotentialEnergy(), ljFunctor.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(ljFunctorHWY.getVirial(), ljFunctor.getVirial(), _maxError) << "global virial";
}

template <bool mixing>
void LJFunctorTestHWY::testScalingCutoffSoAVsAoS(bool newton3, const bool doDeleteSomeParticles,
                                                 VectorizationPattern pattern, const ScalingCutoffSoAPath soaPath) {
  using namespace autopas::utils::ArrayMath::literals;
  using LJFunctorScalingCutoff =
      mdLib::LJFunctorHWY<Molecule, /*shifting*/ true, mixing, autopas::FunctorN3Modes::Both, /*globals*/ true,
                          /*countFLOPs*/ false, /*relevantForTuning*/ true, /*scalingCutoff*/ true>;
  const auto makeFunctor = [&]() {
    if constexpr (mixing) {
      return LJFunctorScalingCutoff(_cutoff, std::ref(_PPLScalingCutoff));
    } else {
      LJFunctorScalingCutoff functor(_cutoff);
      functor.setParticleProperties(_epsilon * 24., _sigmaScalingCutoff * _sigmaScalingCutoff);
      return functor;
    }
  };

  double maxSigmaSquared = _sigmaScalingCutoff * _sigmaScalingCutoff;
  if constexpr (mixing) {
    maxSigmaSquared = 0.;
    for (size_t typeId = 0; typeId < _PPLScalingCutoff.getNumberRegisteredSiteTypes(); ++typeId) {
      maxSigmaSquared = std::max(maxSigmaSquared, _PPLScalingCutoff.getMixingSigmaSquared(typeId, typeId));
    }
  }
  const double maxCutoff = _cutoff * std::sqrt(maxSigmaSquared);

  // Sigma squared of a pair, for counting the pairs whose interaction the scaling decides.
  const auto pairSigmaSquared = [&](const Molecule &i, const Molecule &j) {
    if constexpr (mixing) {
      return _PPLScalingCutoff.getMixingSigmaSquared(i.getTypeId(), j.getTypeId());
    } else {
      return _sigmaScalingCutoff * _sigmaScalingCutoff;
    }
  };

  const bool twoCells = soaPath == ScalingCutoffSoAPath::pair or soaPath == ScalingCutoffSoAPath::pairSorted;
  constexpr size_t numParticles = 23;
  [[maybe_unused]] const size_t numTypes = _PPLScalingCutoff.getNumberRegisteredSiteTypes();
  const Molecule defaultParticle({0, 0, 0}, {0, 0, 0}, 0, 0);

  FMCell cell1AoS, cell2AoS;
  autopas::generators::UniformGenerator::fillWithParticles(cell1AoS, defaultParticle, _lowCorner, _highCorner,
                                                           numParticles);
  if (twoCells) {
    autopas::generators::UniformGenerator::fillWithParticles(
        cell2AoS, defaultParticle, {_highCorner[0], _lowCorner[1], _lowCorner[2]},
        {2 * _highCorner[0], _highCorner[1], _highCorner[2]}, numParticles);
  }
  for (auto &particle : cell1AoS) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 3) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 11) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 12) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) particle.setTypeId(particle.getID() % numTypes);
  }
  for (auto &particle : cell2AoS) {
    if (doDeleteSomeParticles) {
      if (particle.getID() == 4) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 20) autopas::internal::markParticleAsDeleted(particle);
      if (particle.getID() == 17) autopas::internal::markParticleAsDeleted(particle);
    }
    if constexpr (mixing) particle.setTypeId(particle.getID() % numTypes);
  }
  FMCell cell1SoA(cell1AoS), cell2SoA(cell2AoS);

  // Reference: the AoS functor on every pair that the SoA path handles.
  auto functorAoS = makeFunctor();
  size_t numPairsDecidedByScaling = 0;
  const auto applyAoS = [&](Molecule &i, Molecule &j) {
    const auto dr = i.getR() - j.getR();
    const double dr2 = autopas::utils::ArrayMath::dot(dr, dr);
    const double cutoffSquare = _cutoff * _cutoff;
    if (not i.isDummy() and not j.isDummy() and
        (dr2 <= cutoffSquare) != (dr2 <= cutoffSquare * pairSigmaSquared(i, j))) {
      ++numPairsDecidedByScaling;
    }
    functorAoS.AoSFunctor(i, j, newton3);
  };
  functorAoS.initTraversal();
  if (twoCells) {
    for (auto &i : cell1AoS) {
      for (auto &j : cell2AoS) {
        applyAoS(i, j);
      }
    }
  } else {
    for (size_t i = 0; i < cell1AoS.size(); ++i) {
      for (size_t j = newton3 ? i + 1 : 0; j < cell1AoS.size(); ++j) {
        if (i != j) {
          applyAoS(cell1AoS[i], cell1AoS[j]);
        }
      }
    }
  }
  functorAoS.endTraversal(newton3);
  ASSERT_GT(numPairsDecidedByScaling, 0) << "The scaling does not change whether any pair interacts.";

  auto functorSoA = makeFunctor();
  functorSoA.setVecPattern(pattern);
  functorSoA.initTraversal();
  functorSoA.SoALoader(cell1SoA, cell1SoA._particleSoABuffer, 0, /*skipSoAResize*/ false);
  if (twoCells) {
    functorSoA.SoALoader(cell2SoA, cell2SoA._particleSoABuffer, 0, /*skipSoAResize*/ false);
  }
  switch (soaPath) {
    case ScalingCutoffSoAPath::single:
      functorSoA.SoAFunctorSingle(cell1SoA._particleSoABuffer, newton3);
      break;
    case ScalingCutoffSoAPath::pair:
      functorSoA.SoAFunctorPair(cell1SoA._particleSoABuffer, cell2SoA._particleSoABuffer, newton3);
      break;
    case ScalingCutoffSoAPath::pairSorted: {
      autopas::internal::CellFunctor<FMCell, LJFunctorScalingCutoff, /*bidirectional=*/false> cellFunctor(
          functorSoA, maxCutoff, autopas::DataLayoutOption::soa, newton3);
      cellFunctor.setSoASortingThresholds(autopas::SortingThresholdInfoSingle{0});
      cellFunctor.processCellPair(cell1SoA, cell2SoA, {1., 0., 0.});
      break;
    }
    case ScalingCutoffSoAPath::verlet: {
      const double interactionLengthSquare = (maxCutoff + _skin) * (maxCutoff + _skin);
      std::vector<std::vector<size_t, autopas::AlignedAllocator<size_t>>> neighborLists(cell1SoA.size());
      for (size_t i = 0; i < cell1SoA.size(); ++i) {
        for (size_t j = newton3 ? i + 1 : 0; j < cell1SoA.size(); ++j) {
          const auto dr = cell1SoA[i].getR() - cell1SoA[j].getR();
          if (i != j and autopas::utils::ArrayMath::dot(dr, dr) <= interactionLengthSquare) {
            neighborLists[i].push_back(j);
          }
        }
      }
      for (size_t i = 0; i < cell1SoA.size(); ++i) {
        functorSoA.SoAFunctorVerlet(cell1SoA._particleSoABuffer, i, neighborLists[i], newton3);
      }
      break;
    }
  }
  functorSoA.SoAExtractor(cell1SoA, cell1SoA._particleSoABuffer, 0);
  if (twoCells) {
    functorSoA.SoAExtractor(cell2SoA, cell2SoA._particleSoABuffer, 0);
  }
  functorSoA.endTraversal(newton3);

  EXPECT_TRUE(checkAoSParticlesAreEqual(cell1SoA, cell1AoS)) << "cell1 mismatch after applying functor.";
  if (twoCells) {
    EXPECT_TRUE(checkAoSParticlesAreEqual(cell2SoA, cell2AoS)) << "cell2 mismatch after applying functor.";
  }
  EXPECT_NEAR(functorSoA.getPotentialEnergy(), functorAoS.getPotentialEnergy(), _maxError) << "global uPot";
  EXPECT_NEAR(functorSoA.getVirial(), functorAoS.getVirial(), _maxError) << "global virial";
}

/**
 * Checks that the HWY Functor computes forces that match the AutoVec functor in the AoS case.
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYAoS) {
  auto [mixing, newton3, doDeleteSomeParticle, _] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYAoS<true>(newton3, doDeleteSomeParticle);
  } else {
    testLJFunctorvsLJFunctorHWYAoS<false>(newton3, doDeleteSomeParticle);
  }
}

/**
 * Checks that the HWY Functor computes forces that match the AutoVec functor in the SoA Verlet case.
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYVerlet) {
  // different vectorization patterns are currently not supported for Verlet Functor
  auto [mixing, newton3, doDeleteSomeParticle, _] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYVerlet<true>(newton3, doDeleteSomeParticle);
  } else {
    testLJFunctorvsLJFunctorHWYVerlet<false>(newton3, doDeleteSomeParticle);
  }
}

/**
 * Checks that the HWY Functor computes forces that match the AutoVec functor in the SoA Single (with aligned views)
 * case.
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYOneCellAlignedAccess) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYOneCell<true>(newton3, doDeleteSomeParticle, false, vecPattern);
  } else {
    testLJFunctorvsLJFunctorHWYOneCell<false>(newton3, doDeleteSomeParticle, false, vecPattern);
  }
}

/**
 * Checks that the HWY Functor computes forces that match the AutoVec functor in the SoA Single (with unaligned views)
 * case.
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYOneCellUseUnalignedViews) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYOneCell<true>(newton3, doDeleteSomeParticle, true, vecPattern);
  } else {
    testLJFunctorvsLJFunctorHWYOneCell<false>(newton3, doDeleteSomeParticle, true, vecPattern);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference for face-adjacent cells
 * (sorting axis {1,0,0}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsFace) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::face, false);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                      autopas::SortingDirectionOption::face, false);
  }
}

/**
 * Checks that the HWY SoAFunctorPairSorted matches the autovec reference for face-adjacent cells
 * (sorting axis {1,0,0}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsSortedFace) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                    autopas::SortingDirectionOption::face, false);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::face, false);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference for edge-adjacent cells
 * (sorting axis {1/√2, 1/√2, 0}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsEdge) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::edge, false);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                      autopas::SortingDirectionOption::edge, false);
  }
}

/**
 * Checks that the HWY SoAFunctorPairSorted matches the autovec reference for edge-adjacent cells
 * (sorting axis {1/√2, 1/√2, 0}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsSortedEdge) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                    autopas::SortingDirectionOption::edge, false);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::edge, false);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference for corner-adjacent cells
 * (sorting axis {1/√3, 1/√3, 1/√3}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsCorner) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::corner, false);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                      autopas::SortingDirectionOption::corner, false);
  }
}

/**
 * Checks that the HWY SoAFunctorPairSorted matches the autovec reference for corner-adjacent cells
 * (sorting axis {1/√3, 1/√3, 1/√3}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsSortedCorner) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                    autopas::SortingDirectionOption::corner, false);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::corner, false);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference when cell2 is to the LEFT of cell1
 * (face adjacency, sorting axis {1,0,0}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsFaceReversed) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::face, true);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                      autopas::SortingDirectionOption::face, true);
  }
}

/**
 * Checks that the HWY SoAFunctorPairSorted matches the autovec reference when cell2 is to the LEFT of cell1
 * (face adjacency, sorting axis {1,0,0}). Exercises minIndex > 0 (left-side j pruning).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsSortedFaceReversed) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                    autopas::SortingDirectionOption::face, true);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::face, true);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference when cell2 is to the LEFT of cell1
 * (edge adjacency, sorting axis {1/√2, 1/√2, 0}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsEdgeReversed) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::edge, true);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                      autopas::SortingDirectionOption::edge, true);
  }
}

/**
 * Checks that the HWY SoAFunctorPairSorted matches the autovec reference when cell2 is to the LEFT of cell1
 * (edge adjacency, sorting axis {1/√2, 1/√2, 0}). Exercises minIndex > 0 (left-side j pruning).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsSortedEdgeReversed) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                    autopas::SortingDirectionOption::edge, true);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::edge, true);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference when cell2 is to the LEFT of cell1
 * (corner adjacency, sorting axis {1/√3, 1/√3, 1/√3}).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsCornerReversed) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::corner, true);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, false>(newton3, doDeleteSomeParticle, vecPattern,
                                                      autopas::SortingDirectionOption::corner, true);
  }
}

/**
 * Checks that the HWY SoAFunctorPairSorted matches the autovec reference when cell2 is to the LEFT of cell1
 * (corner adjacency, sorting axis {1/√3, 1/√3, 1/√3}). Exercises minIndex > 0 (left-side j pruning).
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsSortedCornerReversed) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCells<true, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                    autopas::SortingDirectionOption::corner, true);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCells<false, true>(newton3, doDeleteSomeParticle, vecPattern,
                                                     autopas::SortingDirectionOption::corner, true);
  }
}

/**
 * Checks that the HWY SoAFunctorPair matches the autovec reference in the pair-cell (with unaligned views) case,
 * i.e. both cells are passed as sub-views starting at a non-zero, non-vector-aligned offset.
 */
TEST_P(LJFunctorTestHWY, testLJFunctorVSLJFunctorHWYTwoCellsUseUnalignedViews) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testLJFunctorvsLJFunctorHWYTwoCellsUseUnalignedViews<true>(newton3, doDeleteSomeParticle, vecPattern);
  } else {
    testLJFunctorvsLJFunctorHWYTwoCellsUseUnalignedViews<false>(newton3, doDeleteSomeParticle, vecPattern);
  }
}

/**
 * Checks SoAFunctorSingle with the scaling cutoff against the AoS functor.
 */
TEST_P(LJFunctorTestHWY, testScalingCutoffOneCell) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testScalingCutoffSoAVsAoS<true>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::single);
  } else {
    testScalingCutoffSoAVsAoS<false>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::single);
  }
}

/**
 * Checks SoAFunctorPair with the scaling cutoff against the AoS functor.
 */
TEST_P(LJFunctorTestHWY, testScalingCutoffTwoCells) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testScalingCutoffSoAVsAoS<true>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::pair);
  } else {
    testScalingCutoffSoAVsAoS<false>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::pair);
  }
}

/**
 * Checks SoAFunctorPairSorted with the scaling cutoff against the AoS functor.
 */
TEST_P(LJFunctorTestHWY, testScalingCutoffTwoCellsSorted) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testScalingCutoffSoAVsAoS<true>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::pairSorted);
  } else {
    testScalingCutoffSoAVsAoS<false>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::pairSorted);
  }
}

/**
 * Checks SoAFunctorVerlet with the scaling cutoff against the AoS functor.
 */
TEST_P(LJFunctorTestHWY, testScalingCutoffVerlet) {
  // different vectorization patterns are currently not supported for Verlet Functor
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = GetParam();
  if (mixing) {
    testScalingCutoffSoAVsAoS<true>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::verlet);
  } else {
    testScalingCutoffSoAVsAoS<false>(newton3, doDeleteSomeParticle, vecPattern, ScalingCutoffSoAPath::verlet);
  }
}

namespace {
/**
 * LJFunctorHWY with shift, mixing, globals, and the scaling cutoff.
 */
using LJFunctorScalingCutoff =
    mdLib::LJFunctorHWY<Molecule, /*shifting*/ true, /*mixing*/ true, autopas::FunctorN3Modes::Both, /*globals*/ true,
                        /*countFLOPs*/ false, /*relevantForTuning*/ true, /*scalingCutoff*/ true>;
/**
 * LJFunctorHWY with shift, mixing, and globals, but without the scaling cutoff.
 */
using LJFunctorMixing =
    mdLib::LJFunctorHWY<Molecule, /*shifting*/ true, /*mixing*/ true, autopas::FunctorN3Modes::Both, /*globals*/ true>;

/**
 * Cutoff of the analytic tests. Pair cutoffs are 2.5 for types (0, 0), 3.75 for (0, 1), and 5 for (1, 1).
 */
constexpr double analyticCutoff = 2.5;

/**
 * Builds a particle properties library with two types of sigma 1 and 2.
 * @param cutoff
 * @param scaleCutoffBySigma
 * @return
 */
ParticlePropertiesLibrary<double, size_t> twoTypePPL(double cutoff, bool scaleCutoffBySigma) {
  ParticlePropertiesLibrary<double, size_t> ppl{cutoff, scaleCutoffBySigma};
  ppl.addSiteType(0, 1.);
  ppl.addLJParametersToSite(0, 1., 1.);
  ppl.addSiteType(1, 1.);
  ppl.addLJParametersToSite(1, 1., 2.);
  ppl.calculateMixingCoefficients();
  return ppl;
}
}  // namespace

/**
 * Checks that two particles interact up to the cutoff times their mixed sigma, and that the force within this cutoff is
 * the same as without the scaling cutoff.
 */
TEST_F(LJFunctorTestHWYScalingCutoff, pairCutoffDependsOnTypes) {
  auto pplScaled = twoTypePPL(analyticCutoff, true);
  // The reference has no scaling cutoff, but covers the largest pair cutoff.
  auto pplReference = twoTypePPL(analyticCutoff * 2., false);
  LJFunctorScalingCutoff functor(analyticCutoff, std::ref(pplScaled));
  LJFunctorMixing functorReference(analyticCutoff * 2., std::ref(pplReference));

  struct Case {
    size_t typeA;
    size_t typeB;
    double distance;
    bool interacts;
  };
  for (const auto &[typeA, typeB, distance, interacts] : std::vector<Case>{{0, 0, 2.4, true},
                                                                           {0, 0, 2.6, false},
                                                                           {0, 1, 3.7, true},
                                                                           {0, 1, 3.8, false},
                                                                           {1, 1, 2.6, true},
                                                                           {1, 1, 4.9, true},
                                                                           {1, 1, 5.1, false}}) {
    SCOPED_TRACE("types " + std::to_string(typeA) + " and " + std::to_string(typeB) + " at distance " +
                 std::to_string(distance));
    Molecule a({0., 0., 0.}, {0., 0., 0.}, 0, typeA);
    Molecule b({distance, 0., 0.}, {0., 0., 0.}, 1, typeB);
    Molecule aReference(a), bReference(b);
    functor.AoSFunctor(a, b, true);
    functorReference.AoSFunctor(aReference, bReference, true);
    if (interacts) {
      EXPECT_NE(a.getF()[0], 0.);
      EXPECT_DOUBLE_EQ(a.getF()[0], aReference.getF()[0]);
      EXPECT_DOUBLE_EQ(b.getF()[0], bReference.getF()[0]);
    } else {
      EXPECT_EQ(a.getF()[0], 0.);
      EXPECT_EQ(b.getF()[0], 0.);
    }
  }
}

/**
 * Checks that the shifted potential of two particles at exactly their pair cutoff is zero, i.e., that the shift of the
 * particle properties library matches the functor's pair cutoff.
 */
TEST_F(LJFunctorTestHWYScalingCutoff, shiftedPotentialIsZeroAtPairCutoff) {
  auto ppl = twoTypePPL(analyticCutoff, true);
  for (const auto &[typeA, typeB, pairCutoff] :
       std::vector<std::tuple<size_t, size_t, double>>{{0, 0, 2.5}, {0, 1, 3.75}, {1, 1, 5.}}) {
    SCOPED_TRACE("types " + std::to_string(typeA) + " and " + std::to_string(typeB));
    LJFunctorScalingCutoff functor(analyticCutoff, std::ref(ppl));
    Molecule a({0., 0., 0.}, {0., 0., 0.}, 0, typeA);
    Molecule b({pairCutoff, 0., 0.}, {0., 0., 0.}, 1, typeB);
    functor.initTraversal();
    functor.AoSFunctor(a, b, true);
    functor.endTraversal(true);
    // The pair is exactly at the cutoff, which still counts as inside.
    EXPECT_NE(a.getF()[0], 0.);
    EXPECT_NEAR(functor.getPotentialEnergy(), 0., 1e-14);
  }
}

/**
 * Checks that without mixing, two particles interact up to exactly the cutoff times sigma, where the shifted potential
 * is zero, and not beyond.
 */
TEST_F(LJFunctorTestHWYScalingCutoff, withoutMixing) {
  using LJFunctorScalingCutoffNoMixing =
      mdLib::LJFunctorHWY<Molecule, /*shifting*/ true, /*mixing*/ false, autopas::FunctorN3Modes::Both,
                          /*globals*/ true, /*countFLOPs*/ false, /*relevantForTuning*/ true, /*scalingCutoff*/ true>;
  constexpr double sigma = 2.;
  constexpr double pairCutoff = analyticCutoff * sigma;
  LJFunctorScalingCutoffNoMixing functor(analyticCutoff);
  functor.setParticleProperties(24., sigma * sigma);

  Molecule a({0., 0., 0.}, {0., 0., 0.}, 0, 0);
  Molecule b({pairCutoff, 0., 0.}, {0., 0., 0.}, 1, 0);
  functor.initTraversal();
  functor.AoSFunctor(a, b, true);
  functor.endTraversal(true);
  EXPECT_NE(a.getF()[0], 0.);
  EXPECT_NEAR(functor.getPotentialEnergy(), 0., 1e-14);

  Molecule c({0., 0., 0.}, {0., 0., 0.}, 2, 0);
  Molecule d({pairCutoff * 1.01, 0., 0.}, {0., 0., 0.}, 3, 0);
  functor.AoSFunctor(c, d, true);
  EXPECT_EQ(c.getF()[0], 0.);
}

/**
 * Checks that the functor rejects a particle properties library whose scaleCutoffBySigma does not match.
 */
TEST_F(LJFunctorTestHWYScalingCutoff, throwsIfPPLDoesNotMatch) {
  auto pplScaled = twoTypePPL(analyticCutoff, true);
  auto pplUnscaled = twoTypePPL(analyticCutoff, false);
  EXPECT_ANY_THROW(LJFunctorScalingCutoff(analyticCutoff, std::ref(pplUnscaled)));
  EXPECT_ANY_THROW(LJFunctorMixing(analyticCutoff, std::ref(pplScaled)));
  EXPECT_NO_THROW(LJFunctorScalingCutoff(analyticCutoff, std::ref(pplScaled)));
}

/**
 * Checks that the pair cutoff of the functor equals the cutoff times the mean of the particles' sizes, which is what
 * containers assume via autopas::ParticleBase::getSize().
 */
TEST_F(LJFunctorTestHWYScalingCutoff, getSizeMatchesPairCutoff) {
  const auto ppl = std::make_shared<ParticlePropertiesLibrary<>>(twoTypePPL(analyticCutoff, true));
  mdLib::MoleculeLJ::setParticlePropertiesLibrary(ppl);
  for (size_t typeA = 0; typeA < 2; ++typeA) {
    for (size_t typeB = 0; typeB < 2; ++typeB) {
      const Molecule a({0., 0., 0.}, {0., 0., 0.}, 0, typeA);
      const Molecule b({0., 0., 0.}, {0., 0., 0.}, 1, typeB);
      EXPECT_DOUBLE_EQ(analyticCutoff * std::sqrt(ppl->getMixingSigmaSquared(typeA, typeB)),
                       analyticCutoff * (a.getSize() + b.getSize()) / 2.)
          << "types " << typeA << " and " << typeB;
    }
  }
  // Without a particle properties library, the default size of ParticleBase is used.
  mdLib::MoleculeLJ::setParticlePropertiesLibrary(nullptr);
  EXPECT_EQ(Molecule({0., 0., 0.}, {0., 0., 0.}, 0, 1).getSize(), 1.);
}

std::vector<VectorizationPattern> patterns{VectorizationPattern::p1xVec, VectorizationPattern::p2xVecDiv2,
                                           VectorizationPattern::pVecDiv2x2, VectorizationPattern::pVecx1};

static auto toString = [](const auto &info) {
  auto [mixing, newton3, doDeleteSomeParticle, vecPattern] = info.param;

  const auto &names = autopas::VectorizationPatternOption::getOptionNames();
  const std::string &vecStr = names.at(vecPattern);

  std::stringstream resStream;
  resStream << vecStr << (mixing ? "mixing" : "NoMixing") << (newton3 ? "N3" : "NoN3") << "_"
            << (doDeleteSomeParticle ? "withDeletions" : "NoDeletions");

  std::string res = resStream.str();
  std::replace(res.begin(), res.end(), '-', '_');
  std::replace(res.begin(), res.end(), '.', '_');
  return res;
};

INSTANTIATE_TEST_SUITE_P(Generated, LJFunctorTestHWY,
                         ::testing::Combine(::testing::Bool(), ::testing::Bool(), ::testing::Bool(),
                                            ::testing::ValuesIn(patterns)),
                         toString);
