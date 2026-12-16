/**
 * @file ForceCalculationTest.cpp
 * @author F. Gratl
 * @date 13.04.18
 */

#include "ForceCalculationTest.h"

#include "autopas/AutoPasDecl.h"
#include "autopas/utils/generators/GridGenerator.h"
#include "molecularDynamicsLibrary/LJFunctor.h"
#include "molecularDynamicsLibrary/MoleculeLJ.h"

extern template class autopas::AutoPas<mdLib::MoleculeLJ>;
extern template bool autopas::AutoPas<mdLib::MoleculeLJ>::computeInteractions(
    mdLib::LJFunctor<mdLib::MoleculeLJ, /* shifting */ false, /*mixing*/ false, autopas::FunctorN3Modes::Both,
                     /*globals*/ false, /*countFLOPs*/ false, /*relevantForTuning*/ true> *);

void ForceCalculationTest::testLJ(double particleSpacing, double cutoff, autopas::DataLayoutOption dataLayoutOption,
                                  std::array<std::array<double, 3>, 4> expectedForces, double tolerance) {
  autopas::AutoPas<mdLib::MoleculeLJ> autoPas;
  std::array<double, 3> boxMin = {0., 0., 0.};
  std::array<double, 3> boxMax = {3., 3., 3.};

  //@todo test this with all containers and traversals
  autoPas.setBoxMin(boxMin);
  autoPas.setBoxMax(boxMax);
  autoPas.setCutoff(cutoff);
  autoPas.setAllowedContainers({autopas::ContainerOption::linkedCells});
  autoPas.setAllowedTraversals({autopas::TraversalOption::lc_c08});
  autoPas.setAllowedDataLayouts({dataLayoutOption});

  autoPas.init();
  mdLib::MoleculeLJ defaultParticle;

  autopas::generators::GridGenerator::fillWithParticles(autoPas, {2, 2, 1}, defaultParticle,
                                                        {particleSpacing, particleSpacing, particleSpacing});

  mdLib::LJFunctor<mdLib::MoleculeLJ, /* shifting */ false, /*mixing*/ false, autopas::FunctorN3Modes::Both,
                   /*globals*/ false, /*countFLOPs*/ false, /*relevantForTuning*/ true>
      functor(cutoff);
  functor.setParticleProperties(24, 1);

  autoPas.computeInteractions(&functor);

  for (auto p = autoPas.begin(); p.isValid(); ++p) {
    auto id = p->getID();
    EXPECT_NEAR(expectedForces[id][0], p->getF()[0], tolerance) << "ParticleID: " << id;
    EXPECT_NEAR(expectedForces[id][1], p->getF()[1], tolerance) << "ParticleID: " << id;
    EXPECT_NEAR(expectedForces[id][2], p->getF()[2], tolerance) << "ParticleID: " << id;
  }
}

/**
 * Four particles on a square with spacing sigma = 1, where the LJ potential is zero but the force is repulsive (24).
 * The cutoff of 1.1 excludes the diagonal pairs, so each particle is pushed away from its two edge neighbors.
 * AoS data layout.
 */
TEST_F(ForceCalculationTest, testLJwithU0AoS) {
  double spacing = 1;
  double cutoff = 1.1;

  std::array<std::array<double, 3>, 4> expectedForces = {{{-24, -24, 0}, {24, -24, 0}, {-24, 24, 0}, {24, 24, 0}}};
  double tolerance = 1e-13;

  testLJ(spacing, cutoff, autopas::DataLayoutOption::aos, expectedForces, tolerance);
}

/**
 * Same as testLJwithU0AoS, but with the SoA data layout.
 */
TEST_F(ForceCalculationTest, testLJwithU0SoA) {
  double spacing = 1;
  double cutoff = 1.1;

  std::array<std::array<double, 3>, 4> expectedForces = {{{-24, -24, 0}, {24, -24, 0}, {-24, 24, 0}, {24, 24, 0}}};
  double tolerance = 1e-13;

  testLJ(spacing, cutoff, autopas::DataLayoutOption::soa, expectedForces, tolerance);
}

/**
 * Four particles on a square with spacing 2^(1/6) * sigma, the minimum of the LJ potential, where the force vanishes.
 * The cutoff of 1.3 excludes the diagonal pairs, so all forces must be zero.
 * AoS data layout.
 */
TEST_F(ForceCalculationTest, testLJwithF0AoS) {
  double spacing = std::pow(2, 1.0 / 6);
  double cutoff = 1.3;

  std::array<std::array<double, 3>, 4> expectedForces = {{{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}};
  double tolerance = 1e-13;

  testLJ(spacing, cutoff, autopas::DataLayoutOption::aos, expectedForces, tolerance);
}

/**
 * Same as testLJwithF0AoS, but with the SoA data layout.
 */
TEST_F(ForceCalculationTest, testLJwithF0SoA) {
  double spacing = std::pow(2, 1.0 / 6);
  double cutoff = 1.3;

  std::array<std::array<double, 3>, 4> expectedForces = {{{0, 0, 0}, {0, 0, 0}, {0, 0, 0}, {0, 0, 0}}};
  double tolerance = 1e-13;

  testLJ(spacing, cutoff, autopas::DataLayoutOption::soa, expectedForces, tolerance);
}