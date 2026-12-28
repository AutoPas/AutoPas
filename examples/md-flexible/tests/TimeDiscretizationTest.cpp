/**
 * @file TimeDiscretizationTest.cpp
 * @author N. Fottner
 * @date 05/22/19.
 */

#include "TimeDiscretizationTest.h"

#include <memory>

#include "autopas/utils/Quaternion.h"

namespace {
void fillWithParticlesAndInit(autopas::AutoPas<ParticleType> &autopasContainer) {
  // Init autopas
  autopasContainer.setBoxMin({0., 0., 0.});
  autopasContainer.setBoxMax({5., 5., 5.});
  autopasContainer.init();

  // Define dummy particle
  ParticleType dummy;
  dummy.setF({0., 0., 1.});
  dummy.setV({0., 0., 1.});
#if MD_FLEXIBLE_MODE == MULTISITE
  dummy.setTorque({1., 0., 0.});
  dummy.setAngularVel({1., 0., 0.});
  dummy.setQuaternion({0., 0., 0., 1.});
#elif MD_FLEXIBLE_MODE == DEM
  dummy.setTorque({1., -2., 3.});
  dummy.setAngularVel({1., 0., 0.});
  dummy.setTemperature(10.);
  dummy.setHeatFlux(5.);
#endif

  // Use dummy to fill container
  autopas::generators::GridGenerator::fillWithParticles(autopasContainer, {2, 2, 2}, dummy, {1, 1, 1}, {0., 0., 0.});
}

void initPPL(ParticlePropertiesLibraryType &PPL) {
#if MD_FLEXIBLE_MODE == MULTISITE
  PPL.addSiteType(0, 0.5);
  PPL.addLJParametersToSite(0, 1., 1.);
  PPL.addMolType(0, {0, 0}, {{-0.05, 0, 0}, {0.05, 0, 0}}, {1., 1., 1.});
#elif MD_FLEXIBLE_MODE == DEM
  PPL.addSiteType(0, 1.);
  PPL.addDEMParametersToSite(0, 0.5, 2.0);
#else
  PPL.addSiteType(0, 1.);
  PPL.addLJParametersToSite(0, 1., 1.);
#endif
  PPL.calculateMixingCoefficients();
}
}  // namespace

/**
 * Tests velocity updates using the Störmer-Verlet algorithm across multiple timesteps.
 */
TEST_F(TimeDiscretizationTest, testCalculateVelocities) {
  const auto autoPas = std::make_shared<autopas::AutoPas<ParticleType>>();
  const auto PPL = std::make_shared<ParticlePropertiesLibraryType>(1.0);

  fillWithParticlesAndInit(*autoPas);
  initPPL(*PPL);

  // First timestep
  TimeDiscretization::calculateVelocities(*autoPas, *PPL, 0.1);
  for (auto iter = autoPas->begin(); iter.isValid(); ++iter) {
    // only velocity in one direction is expected, as the force is initialized to point only in z-direction.
    EXPECT_EQ(iter->getV()[0], 0);
    EXPECT_EQ(iter->getV()[1], 0);
    // Störmer-Verlet: 1 + (0+1)/2 * 0.1 = 1.05
    EXPECT_DOUBLE_EQ(iter->getV()[2], 1.05);

    // set force for next iteration
    iter->setOldF(iter->getF());
    iter->setF({0, 0, 2});
  }

  // Second timestep
  TimeDiscretization::calculateVelocities(*autoPas, *PPL, 0.1);
  for (auto iter = autoPas->begin(); iter.isValid(); ++iter) {
    // only velocity in one direction is expected
    EXPECT_EQ(iter->getV()[0], 0);
    EXPECT_EQ(iter->getV()[1], 0);
    // Störmer-Verlet: 1.05 + (1+2)/2 * 0.1 = 1.2
    EXPECT_DOUBLE_EQ(iter->getV()[2], 1.2);
  }
}

/**
 * Tests position updates via the Störmer-Verlet algorithm and verifies force resetting to global force.
 */
TEST_F(TimeDiscretizationTest, testCalculatePositions) {
  auto autoPas = std::make_shared<autopas::AutoPas<ParticleType>>();
  auto PPL = std::make_shared<ParticlePropertiesLibraryType>(1.0);

  fillWithParticlesAndInit(*autoPas);
  initPPL(*PPL);

  // Set verlet skin to something large so no error messages are displayed
  autoPas->setVerletSkin(10.);

  // The reference positions are the position of the particles in the AutoPas container before
  // calling calculatePositions.
  const std::vector<std::array<double, 3>> referencePositions1 = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {1, 1, 0},
                                                                  {0, 0, 1}, {1, 0, 1}, {0, 1, 1}, {1, 1, 1}};

  // Create vector of the forces the particles were initialized with
  std::vector<std::array<double, 3>> referenceForces{};
  referenceForces.reserve(8);
  for (auto iter = autoPas->begin(); iter.isValid(); ++iter) {
    referenceForces.push_back(iter->getF());
  }

  size_t index = 0;
  TimeDiscretization::calculatePositionsAndResetForces(*autoPas, *PPL, 0.1, {0., 0., 0.}, {0., 0., 0.}, false);
  for (auto iter = autoPas->begin(); iter.isValid(); ++iter) {
    // only change in one direction is expected
    EXPECT_EQ(iter->getR()[0], referencePositions1[index][0]);
    EXPECT_EQ(iter->getR()[1], referencePositions1[index][1]);
    // Störmer-Verlet: 0.1 * 1 + 0.1^2 * (1 / 2) = 0.105
    EXPECT_DOUBLE_EQ(iter->getR()[2], referencePositions1[index][2] + 0.105);

    // expect force to be reset
    constexpr std::array<double, 3> expectedF = {0., 0., 0.};
    EXPECT_EQ(iter->getF()[0], expectedF[0]);
    EXPECT_EQ(iter->getF()[1], expectedF[1]);
    EXPECT_EQ(iter->getF()[2], expectedF[2]);
#if MD_FLEXIBLE_MODE == DEM
    // expect torque and heat flux to be reset to zero in DEM mode
    EXPECT_DOUBLE_EQ(iter->getTorque()[0], 0.);
    EXPECT_DOUBLE_EQ(iter->getTorque()[1], 0.);
    EXPECT_DOUBLE_EQ(iter->getTorque()[2], 0.);
    EXPECT_DOUBLE_EQ(iter->getHeatFlux(), 0.);
#endif

    // expect old force to be the force the particles were initialized with
    EXPECT_DOUBLE_EQ(iter->getOldF()[0], referenceForces[index][0]);
    EXPECT_DOUBLE_EQ(iter->getOldF()[1], referenceForces[index][1]);
    EXPECT_DOUBLE_EQ(iter->getOldF()[2], referenceForces[index][2]);

    // set force and velocity for next iteration
    iter->setF({0, 0, 2});
    iter->setV({0, 0, .5});

    ++index;
  }

  // The reference positions are the position of the particles in the AutoPas container before
  // calling calculatePositions.
  const std::vector<std::array<double, 3>> referencePositions2 = {{0, 0, 0.105}, {1, 0, 0.105}, {0, 1, 0.105},
                                                                  {1, 1, 0.105}, {0, 0, 1.105}, {1, 0, 1.105},
                                                                  {0, 1, 1.105}, {1, 1, 1.105}};

  TimeDiscretization::calculatePositionsAndResetForces(*autoPas, *PPL, 0.1, {0., 0., 0.}, {0., 0., 0.}, false);
  index = 0;

  for (auto iter = autoPas->begin(); iter.isValid(); ++iter) {
    EXPECT_EQ(iter->getR()[0], referencePositions2[index][0]);
    EXPECT_EQ(iter->getR()[1], referencePositions2[index][1]);
    // Störmer-Verlet: 0.1 * .5 + 0.1^2 * (2 / 2) = 0.06
    EXPECT_DOUBLE_EQ(iter->getR()[2], referencePositions2[index][2] + 0.06);
    ++index;
  }

  // Check that force is reset correctly to some non-zero global force.
  TimeDiscretization::calculatePositionsAndResetForces(*autoPas, *PPL, 0.1, {-4.5, 2.3, 0.01}, {0., 0., 0.}, false);
  for (auto iter = autoPas->begin(); iter.isValid(); ++iter) {
    EXPECT_DOUBLE_EQ(iter->getF()[0], -4.5);
    EXPECT_DOUBLE_EQ(iter->getF()[1], 2.3);
    EXPECT_DOUBLE_EQ(iter->getF()[2], 0.01);
  }
}

/**
 * Tests angular velocity integration for multi-site molecules, and verifies that an exception is thrown in single-site
 * mode.
 */
TEST_F(TimeDiscretizationTest, testCalculateAngularVelocities) {
  using autopas::utils::ArrayMath::add;
  using autopas::utils::ArrayMath::div;
  using autopas::utils::ArrayMath::mul;
  using autopas::utils::ArrayMath::mulScalar;
  using autopas::utils::quaternion::convertQuaternionTo3DVec;
  using autopas::utils::quaternion::qConjugate;
  using autopas::utils::quaternion::qMul;
  using autopas::utils::quaternion::rotatePosition;
  using autopas::utils::quaternion::rotatePositionBackwards;

  const auto autopasContainer = std::make_shared<autopas::AutoPas<ParticleType>>();
  const auto PPL = std::make_shared<ParticlePropertiesLibraryType>(1.0);

  constexpr double deltaT = 0.1;

  // Init autopas
  autopasContainer->setBoxMin({0., 0., 0.});
  autopasContainer->setBoxMax({4., 4., 4.});
  autopasContainer->init();

  // Init PPL
  PPL->addSiteType(0, 0.5);
#if MD_FLEXIBLE_MODE == MULTISITE
  PPL->addLJParametersToSite(0, 1, 1);
  const std::array<double, 3> momentOfInertiaM = {5.23606798, 0.76393202, 6.};
  PPL->addMolType(0, {0, 0, 0},
                  {{0.74349607, 1.20300191, 0.}, {0.3249197, -1.37638192, 0.}, {-1.37638192, -0.3249197, 0.}},
                  momentOfInertiaM);
  // comment on seemingly random site positions + MoI:
  // this molecule looks like
  //
  //             x
  //             |
  //     sqrt(2) |
  //            CoM
  //   sqrt(2)/     \ sqrt(2)
  //        /         \
  //      x             x
  //
  // Site positions have been chosen such the momentOfInertia is diagonal (and thus represented only by 3 doubles)
  PPL->calculateMixingCoefficients();

  // add particles
  ParticleType mol1;
  mol1.setR({2., 2., 2.});
  mol1.setQuaternion({0.7071067811865475, 0.7071067811865475, 0., 0.});
  mol1.setF({0., 0., 1.});
  mol1.setV({0., 0., 1.});
  mol1.setTorque({1., 0., 0.});
  mol1.setAngularVel({1., 0., 0.});
  mol1.setTypeId(0);
  mol1.setID(0);
  autopasContainer->addParticle(mol1);

  ParticleType mol2;
  mol2.setR({3., 3., 3.});
  mol2.setQuaternion({-0.7071067811865475, 0.7071067811865475, 0., 0.});
  mol2.setF({0., 0., 1.});
  mol2.setV({0., 0., 1.});
  mol2.setTorque({0., 1., 0.});
  mol2.setAngularVel({1., 0., 0.});
  mol2.setTypeId(0);
  mol2.setID(1);
  autopasContainer->addParticle(mol2);

  // Derive expected Angular Velocities
  // mol 1
  // convert angular velocity to angular momentum (requiring some awkward rotations)
  const auto angVelWHalf1 = mol1.getAngularVel();
  const auto angVelMHalf1 = rotatePositionBackwards(mol1.getQuaternion(), angVelWHalf1);
  const auto angMomMHalf1 = mul(angVelMHalf1, momentOfInertiaM);
  const auto angMomWHalf1 = rotatePosition(mol1.getQuaternion(), angMomMHalf1);

  // half step with angular momentum
  const auto angMomWFullStep1 = add(angMomWHalf1, mulScalar(mol1.getTorque(), 0.5 * deltaT));

  // convert angular momentum back to angular velocity
  const auto angMomMFullStep1 = rotatePositionBackwards(mol1.getQuaternion(), angMomWFullStep1);
  const auto angVelMFullStep1 = div(angMomMFullStep1, momentOfInertiaM);
  const auto angVelWFullStep1 = rotatePosition(mol1.getQuaternion(), angVelMFullStep1);

  // mol 2
  // convert angular velocity to angular momentum (requiring some awkward rotations)
  const auto angVelWHalf2 = mol2.getAngularVel();
  const auto angVelMHalf2 = rotatePositionBackwards(mol2.getQuaternion(), angVelWHalf2);
  const auto angMomMHalf2 = mul(angVelMHalf2, momentOfInertiaM);
  const auto angMomWHalf2 = rotatePosition(mol2.getQuaternion(), angMomMHalf2);

  // half step with angular momentum
  const auto angMomWFullStep2 = add(angMomWHalf2, mulScalar(mol2.getTorque(), 0.5 * deltaT));

  // convert angular momentum back to angular velocity
  const auto angMomMFullStep2 = rotatePositionBackwards(mol2.getQuaternion(), angMomWFullStep2);
  const auto angVelMFullStep2 = div(angMomMFullStep2, momentOfInertiaM);
  const auto angVelWFullStep2 = rotatePosition(mol2.getQuaternion(), angVelMFullStep2);

  // obtain angular velocities as determined by TimeDiscretization::calculateAngularVelocities
  TimeDiscretization::calculateAngularVelocities(*autopasContainer, *PPL, deltaT);

  // compare
  auto mol = autopasContainer->begin(autopas::IteratorBehavior::owned);

  EXPECT_NEAR(mol->getAngularVel()[0], angVelWFullStep1[0], 1e-15);
  EXPECT_NEAR(mol->getAngularVel()[1], angVelWFullStep1[1], 1e-15);
  EXPECT_NEAR(mol->getAngularVel()[2], angVelWFullStep1[2], 1e-15);

  ++mol;

  EXPECT_NEAR(mol->getAngularVel()[0], angVelWFullStep2[0], 1e-15);
  EXPECT_NEAR(mol->getAngularVel()[1], angVelWFullStep2[1], 1e-15);
  EXPECT_NEAR(mol->getAngularVel()[2], angVelWFullStep2[2], 1e-15);

  // Check no additional molecules were created
  ++mol;
  EXPECT_FALSE(mol.isValid());

#elif MD_FLEXIBLE_MODE == DEM
  const double radius0 = 0.5;
  const double mass0 = 0.5;
  const double radius1 = 1.2;
  const double mass1 = 2.0;
  PPL->addDEMParametersToSite(0, radius0, 1.0);
  PPL->addSiteType(1, mass1);
  PPL->addDEMParametersToSite(1, radius1, 2.0);
  PPL->calculateMixingCoefficients();

  ParticleType p0;
  p0.setID(0);
  p0.setTypeId(0);
  p0.setR({1., 1., 1.});
  p0.setAngularVel({1., -2., 3.});
  p0.setTorque({0.2, -0.4, 0.6});
  autopasContainer->addParticle(p0);

  ParticleType p1;
  p1.setID(1);
  p1.setTypeId(1);
  p1.setR({2., 2., 2.});
  p1.setAngularVel({0., 0.5, -1.});
  p1.setTorque({1.5, 0., -3.});
  autopasContainer->addParticle(p1);

  TimeDiscretization::calculateAngularVelocities(*autopasContainer, *PPL, deltaT);

  const double invI0 = 1. / (0.4 * mass0 * radius0 * radius0);
  const double invI1 = 1. / (0.4 * mass1 * radius1 * radius1);
  const std::array<double, 3> expectedAngVel0 = {1. + 0.2 * invI0 * deltaT, -2. - 0.4 * invI0 * deltaT,
                                                 3. + 0.6 * invI0 * deltaT};
  const std::array<double, 3> expectedAngVel1 = {0. + 1.5 * invI1 * deltaT, 0.5, -1. - 3. * invI1 * deltaT};

  size_t checkedCount = 0;
  for (auto iter = autopasContainer->begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const auto &expected = (iter->getID() == 0) ? expectedAngVel0 : expectedAngVel1;
    EXPECT_NEAR(iter->getAngularVel()[0], expected[0], 1e-14);
    EXPECT_NEAR(iter->getAngularVel()[1], expected[1], 1e-14);
    EXPECT_NEAR(iter->getAngularVel()[2], expected[2], 1e-14);
    ++checkedCount;
  }
  EXPECT_EQ(checkedCount, 2ul);

#else
  PPL->addLJParametersToSite(0, 1, 1);
  PPL->calculateMixingCoefficients();

  // add particles
  ParticleType mol1;
  mol1.setR({2., 2., 2.});
  mol1.setF({0., 0., 1.});
  mol1.setV({0., 0., 1.});
  mol1.setTypeId(0);
  mol1.setID(0);
  autopasContainer->addParticle(mol1);

  // try to calculate angular velocity
  EXPECT_ANY_THROW(TimeDiscretization::calculateAngularVelocities(*autopasContainer, *PPL, deltaT););
#endif
}

/**
 * Tests temperature integration for DEM particles via first-order Euler, and verifies that non-DEM modes throw.
 */
TEST_F(TimeDiscretizationTest, testCalculateTemperatures) {
  const auto autopasContainer = std::make_shared<autopas::AutoPas<ParticleType>>();
  const auto PPL = std::make_shared<ParticlePropertiesLibraryType>(1.0);

  constexpr double deltaT = 0.05;

  autopasContainer->setBoxMin({0., 0., 0.});
  autopasContainer->setBoxMax({4., 4., 4.});
  autopasContainer->init();

#if MD_FLEXIBLE_MODE == DEM
  const double mass0 = 2.0;
  const double specificHeat0 = 1.5;
  const double mass1 = 0.5;
  const double specificHeat1 = 4.0;
  PPL->addSiteType(0, mass0);
  PPL->addDEMParametersToSite(0, 0.5, specificHeat0);
  PPL->addSiteType(1, mass1);
  PPL->addDEMParametersToSite(1, 0.75, specificHeat1);
  PPL->calculateMixingCoefficients();

  ParticleType p0;
  p0.setID(0);
  p0.setTypeId(0);
  p0.setR({1., 1., 1.});
  p0.setTemperature(300.0);
  p0.setHeatFlux(12.0);
  autopasContainer->addParticle(p0);

  ParticleType p1;
  p1.setID(1);
  p1.setTypeId(1);
  p1.setR({2., 2., 2.});
  p1.setTemperature(250.0);
  p1.setHeatFlux(-6.0);
  autopasContainer->addParticle(p1);

  TimeDiscretization::calculateTemperatures(*autopasContainer, *PPL, deltaT);

  const double expectedTemp0 = 300.0 + (12.0 / (mass0 * specificHeat0)) * deltaT;
  const double expectedTemp1 = 250.0 + (-6.0 / (mass1 * specificHeat1)) * deltaT;

  size_t checkedCount = 0;
  for (auto iter = autopasContainer->begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const double expected = (iter->getID() == 0) ? expectedTemp0 : expectedTemp1;
    EXPECT_DOUBLE_EQ(iter->getTemperature(), expected);
    ++checkedCount;
  }
  EXPECT_EQ(checkedCount, 2ul);
#else
  initPPL(*PPL);
  ParticleType p;
  p.setID(0);
  p.setTypeId(0);
  p.setR({2., 2., 2.});
  autopasContainer->addParticle(p);

  EXPECT_ANY_THROW(TimeDiscretization::calculateTemperatures(*autopasContainer, *PPL, deltaT));
#endif
}

/**
 * Tests quaternion updates and torque resetting according to rotational velocity-Verlet integration (Rozmanov 2010).
 */
TEST_F(TimeDiscretizationTest, testCalculateQuaternion) {
  using autopas::utils::ArrayMath::add;
  using autopas::utils::ArrayMath::cross;
  using autopas::utils::ArrayMath::div;
  using autopas::utils::ArrayMath::L2Norm;
  using autopas::utils::ArrayMath::mul;
  using autopas::utils::ArrayMath::mulScalar;
  using autopas::utils::ArrayMath::normalize;
  using autopas::utils::ArrayMath::sub;
  using autopas::utils::quaternion::convertQuaternionTo3DVec;
  using autopas::utils::quaternion::qConjugate;
  using autopas::utils::quaternion::qMul;
  using autopas::utils::quaternion::rotateVectorOfPositions;

  const auto autopasContainer = std::make_shared<autopas::AutoPas<ParticleType>>();
  const auto PPL = std::make_shared<ParticlePropertiesLibraryType>(1.0);

  constexpr double deltaT = 0.1;

#if MD_FLEXIBLE_MODE == MULTISITE

  // Init autopas
  autopasContainer->setBoxMin({0., 0., 0.});
  autopasContainer->setBoxMax({4., 4., 4.});
  autopasContainer->init();

  // Init PPL
  PPL->addSiteType(0, 0.5);
  PPL->addLJParametersToSite(0, 1., 1.);
  PPL->addMolType(0, {0, 0, 0},
                  {{0.74349607, 1.20300191, 0.}, {0.3249197, -1.37638192, 0.}, {-1.37638192, -0.3249197, 0.}},
                  {5.23606798, 0.76393202, 6.});
  // comment on seemingly random site positions + MoI:
  // this molecule looks like
  //
  //             x
  //             |
  //     sqrt(2) |
  //            CoM
  //   sqrt(2)/     \ sqrt(2)
  //        /         \
  //      x             x
  //
  // Site positions have been chosen such the momentOfInertia is diagonal (and thus represented only by 3 doubles)
  PPL->calculateMixingCoefficients();

  // add particle
  ParticleType mol;
  mol.setR({2., 2., 2.});
  mol.setQuaternion({0., 0., 0., 1.});
  mol.setF({0., 0., 1.});
  mol.setV({0., 0., 1.});
  mol.setTorque({1., 0., 0.});
  mol.setAngularVel({1., 0., 0.});
  mol.setTypeId(0);
  autopasContainer->addParticle(mol);

  // derive expected new quaternion by working through algorithm from Rozmanov, 2010, Robust rotational-velocity-Verlet
  // integration methods (method A) step-by-step. To ensure no mistakes, we strictly follow algorithm in paper (as
  // opposed to variation in function)

  const auto momentOfInertiaM = PPL->getMomentOfInertia(mol.getTypeId());

  // (17)
  const auto angularVelocityM0 =
      convertQuaternionTo3DVec(qMul(qConjugate(mol.getQuaternion()), qMul(mol.getAngularVel(), mol.getQuaternion())));
  const auto angularMomentumM0 = mul(angularVelocityM0, momentOfInertiaM);

  const auto angularMomentumW0 = convertQuaternionTo3DVec(
      qMul(mol.getQuaternion(), qMul(angularMomentumM0, qConjugate(mol.getQuaternion()))));  // this is used later

  // (18)
  const auto torqueM0 =
      convertQuaternionTo3DVec(qMul(qConjugate(mol.getQuaternion()), qMul(mol.getTorque(), mol.getQuaternion())));

  // (19)
  const auto angularVelM0 = div(angularMomentumM0, momentOfInertiaM);

  // (20)
  const auto derivAngularMomentumM0 = sub(torqueM0, cross(angularVelM0, angularMomentumM0));

  // (21)
  const auto angularMomentumMHalf = add(angularMomentumM0, mulScalar(derivAngularMomentumM0, 0.5 * deltaT));

  // (22)
  const auto derivQHalf0 = mulScalar(qMul(mol.getQuaternion(), div(angularMomentumMHalf, momentOfInertiaM)), 0.5);

  // (23)
  const auto qHalf0 = normalize(add(mol.getQuaternion(), mulScalar(derivQHalf0, 0.5 * deltaT)));

  // (24)
  const auto angularMomentumWHalf = add(angularMomentumW0, mulScalar(mol.getTorque(), 0.5 * deltaT));

  // (25)
  auto qHalfK = qHalf0;
  auto qHalfKp1 = qHalf0;
  auto derivQHalfKp1 = derivQHalf0;
  qHalfK[0] += 2e-13;  // ensuring while loop runs at least once
  while (L2Norm(sub(qHalfKp1, qHalfK)) > 1e-13) {
    qHalfK = qHalfKp1;
    const auto angularMomentumMHalfKp1 =
        convertQuaternionTo3DVec(qMul(qConjugate(qHalfK), qMul(angularMomentumWHalf, qHalfK)));
    const auto angularVelocityHalfKp1 = div(angularMomentumMHalfKp1, momentOfInertiaM);
    derivQHalfKp1 = mulScalar(qMul(qHalfK, angularVelocityHalfKp1), 0.5);
    qHalfKp1 = normalize(add(mol.getQuaternion(), mulScalar(derivQHalfKp1, 0.5 * deltaT)));
  }

  // (26)
  const auto qExpected = normalize(add(mol.getQuaternion(), mulScalar(derivQHalfKp1, deltaT)));

  // Obtaining angularVelocityWHalf (Not part of original algorithm but needed for implementation in md-flexible)
  const auto angularVelocityMHalf = div(angularMomentumMHalf, momentOfInertiaM);
  const auto angularVelocityWHalfExpected =
      convertQuaternionTo3DVec(qMul(mol.getQuaternion(), qMul(angularVelocityMHalf, qConjugate(mol.getQuaternion()))));

  // Run TimeDiscretization::calculateQuaternions
  TimeDiscretization::calculateQuaternionsAndResetTorques(*autopasContainer, *PPL, deltaT, {0, 0, 0}, {0, 0, 0});

  auto resultantMol = autopasContainer->begin(autopas::IteratorBehavior::owned);

  // Compare values
  EXPECT_DOUBLE_EQ(qExpected[0], resultantMol->getQuaternion()[0]);
  EXPECT_DOUBLE_EQ(qExpected[1], resultantMol->getQuaternion()[1]);
  EXPECT_DOUBLE_EQ(qExpected[2], resultantMol->getQuaternion()[2]);
  EXPECT_DOUBLE_EQ(qExpected[3], resultantMol->getQuaternion()[3]);

  EXPECT_DOUBLE_EQ(angularVelocityWHalfExpected[0], resultantMol->getAngularVel()[0]);
  EXPECT_DOUBLE_EQ(angularVelocityWHalfExpected[1], resultantMol->getAngularVel()[1]);
  EXPECT_DOUBLE_EQ(angularVelocityWHalfExpected[2], resultantMol->getAngularVel()[2]);

  EXPECT_DOUBLE_EQ(0., resultantMol->getTorque()[0]);
  EXPECT_DOUBLE_EQ(0., resultantMol->getTorque()[1]);
  EXPECT_DOUBLE_EQ(0., resultantMol->getTorque()[2]);

  // Confirm no extra molecules were created
  ++resultantMol;
  EXPECT_FALSE(resultantMol.isValid());

  // Reset torques using a non-zero global force
  TimeDiscretization::calculateQuaternionsAndResetTorques(*autopasContainer, *PPL, deltaT, {0.1, -10, 1.}, {0, 0, 0});

  auto resultantMolWithGlobalForce = autopasContainer->begin(autopas::IteratorBehavior::owned);

  // From the current quaternion, calculate the expected torque
  std::array<double, 3> expectedTorque{0., 0., 0.};
  const auto unrotatedSitePositions = PPL->getSitePositions(0);
  const auto rotatedSitePosition =
      rotateVectorOfPositions(resultantMolWithGlobalForce->getQuaternion(), unrotatedSitePositions);
  for (size_t site = 0; site < PPL->getNumSites(0); site++) {
    expectedTorque = add(expectedTorque, cross(rotatedSitePosition[site], {0.1, -10., 1.}));
  }

  EXPECT_DOUBLE_EQ(expectedTorque[0], resultantMolWithGlobalForce->getTorque()[0]);
  EXPECT_DOUBLE_EQ(expectedTorque[1], resultantMolWithGlobalForce->getTorque()[1]);
  EXPECT_DOUBLE_EQ(expectedTorque[2], resultantMolWithGlobalForce->getTorque()[2]);

#else
  // Init autopas
  autopasContainer->setBoxMin({0., 0., 0.});
  autopasContainer->setBoxMax({4., 4., 4.});
  autopasContainer->init();

  // Init PPL
  PPL->addSiteType(0, 0.5);
#if MD_FLEXIBLE_MODE == DEM
  PPL->addDEMParametersToSite(0, 0.5, 1.0);
#else
  PPL->addLJParametersToSite(0, 1, 1);
#endif
  PPL->calculateMixingCoefficients();

  // add particle
  ParticleType mol;
  mol.setR({2., 2., 2.});
  mol.setF({0., 0., 1.});
  mol.setV({0., 0., 1.});
  mol.setTypeId(0);
  autopasContainer->addParticle(mol);

  // Try to calculate the quaternion
  EXPECT_ANY_THROW(
      TimeDiscretization::calculateQuaternionsAndResetTorques(*autopasContainer, *PPL, deltaT, {0, 0, 0}, {0, 0, 0}));
#endif
}

#ifndef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
/**
 * Test the mechanism that throws an exception when particles travel faster than skin/2/rebuildFreq
 */
TEST_F(TimeDiscretizationTest, testFastParticlesCheck) {
  auto autoPas = std::make_shared<autopas::AutoPas<ParticleType>>();
  auto PPL = std::make_shared<ParticlePropertiesLibraryType>(1.0);

  autoPas->setBoxMin({0., 0., 0.});
  autoPas->setBoxMax({10., 10., 10.});
  autoPas->setVerletSkin(.2);
  autoPas->setVerletRebuildFrequency(10);
  autoPas->init();

  initPPL(*PPL);

  const auto deltaT = 0.1;
  // slow particle -> no exception
#if MD_FLEXIBLE_MODE == MULTISITE
  autoPas->addParticle(
      ParticleType({0., 0., 0.}, {0.05, 0., 0.}, {0.7071067811865475, 0.7071067811865475, 0., 0.}, {0., 0., 0.}, 0));
#elif MD_FLEXIBLE_MODE == DEM
  autoPas->addParticle(ParticleType({0., 0., 0.}, {0.05, 0., 0.}, {0., 0., 0.}, 0));
#else
  autoPas->addParticle(ParticleType({0., 0., 0.}, {0.05, 0., 0.}, 0));
#endif
  EXPECT_NO_THROW(
      TimeDiscretization::calculatePositionsAndResetForces(*autoPas, *PPL, deltaT, {0., 0., 0.}, {0., 0., 0.}, true))
      << "Updating the position of a slow particle should not throw an exception.";
  // fast particle -> exception
  autoPas->begin()->setV({1., 0., 0.});
  EXPECT_THROW(
      TimeDiscretization::calculatePositionsAndResetForces(*autoPas, *PPL, deltaT, {0., 0., 0.}, {0., 0., 0.}, true),
      std::runtime_error)
      << "The particle moved farther than the allowed change in position but no exception was thrown.";
}
#endif

/**
 * Tests position updates and force resetting with mass-scaled gravity and constant global force on particles with
 * differing masses.
 */
TEST_F(TimeDiscretizationTest, testCalculatePositionsWithGravity) {
  auto autoPas = std::make_shared<autopas::AutoPas<ParticleType>>();
  autoPas->setBoxMin({0., 0., 0.});
  autoPas->setBoxMax({10., 10., 10.});
  autoPas->setCutoff(1.0);
  autoPas->setVerletSkin(1.0);
  autoPas->init();

  ParticlePropertiesLibraryType PPL(1.0);
#if MD_FLEXIBLE_MODE == MULTISITE
  PPL.addSiteType(0, 1.0);
  PPL.addLJParametersToSite(0, 1., 1.);
  PPL.addSiteType(1, 2.5);
  PPL.addLJParametersToSite(1, 1., 1.);
  PPL.addMolType(0, {0}, {{0., 0., 0.}}, {1., 1., 1.});
  PPL.addMolType(1, {1}, {{0., 0., 0.}}, {1., 1., 1.});
#elif MD_FLEXIBLE_MODE == DEM
  PPL.addSiteType(0, 1.0);
  PPL.addDEMParametersToSite(0, 0.5, 1.0);
  PPL.addSiteType(1, 2.5);
  PPL.addDEMParametersToSite(1, 0.5, 1.0);
#else
  PPL.addSiteType(0, 1.0);
  PPL.addLJParametersToSite(0, 1., 1.);
  PPL.addSiteType(1, 2.5);
  PPL.addLJParametersToSite(1, 1., 1.);
#endif
  PPL.calculateMixingCoefficients();

  ParticleType p0;
  p0.setID(0);
  p0.setTypeId(0);
  p0.setR({1., 1., 1.});
  p0.setV({0., 0., 0.});
  p0.setF({0., 0., 0.});

  ParticleType p1;
  p1.setID(1);
  p1.setTypeId(1);
  p1.setR({2., 2., 2.});
  p1.setV({0., 0., 0.});
  p1.setF({0., 0., 0.});

  autoPas->addParticle(p0);
  autoPas->addParticle(p1);

  constexpr double deltaT = 0.1;
  constexpr std::array<double, 3> globalForce = {1.0, 0.0, 0.0};
  constexpr std::array<double, 3> gravity = {0.0, 0.0, -9.81};

  // Step 1: Initial call resets forces to F_global + m * gravity
  TimeDiscretization::calculatePositionsAndResetForces(*autoPas, PPL, deltaT, globalForce, gravity, false);

  for (auto iter = autoPas->begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    if (iter->getID() == 0) {
      // mass = 1.0 -> F = {1.0, 0.0, -9.81}
      EXPECT_DOUBLE_EQ(iter->getF()[0], 1.0);
      EXPECT_DOUBLE_EQ(iter->getF()[1], 0.0);
      EXPECT_DOUBLE_EQ(iter->getF()[2], -9.81);
    } else if (iter->getID() == 1) {
      // mass = 2.5 -> F = {1.0, 0.0, -24.525}
      EXPECT_DOUBLE_EQ(iter->getF()[0], 1.0);
      EXPECT_DOUBLE_EQ(iter->getF()[1], 0.0);
      EXPECT_DOUBLE_EQ(iter->getF()[2], -24.525);
    }
  }

  // Step 2: Now positions will be updated according to F / (2 * m) * deltaT^2
  // For gravity (z-axis): displacement = 0.5 * (-9.81) * (0.1)^2 = -0.04905 for BOTH particles
  // For global force (x-axis): displacement = 1.0 / (2 * m) * (0.1)^2 = 0.005 / m
  // p0: dx = 0.005 / 1.0 = 0.005
  // p1: dx = 0.005 / 2.5 = 0.002
  TimeDiscretization::calculatePositionsAndResetForces(*autoPas, PPL, deltaT, globalForce, gravity, false);

  for (auto iter = autoPas->begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    if (iter->getID() == 0) {
      EXPECT_DOUBLE_EQ(iter->getR()[0], 1.0 + 0.005);
      EXPECT_DOUBLE_EQ(iter->getR()[1], 1.0);
      EXPECT_DOUBLE_EQ(iter->getR()[2], 1.0 - 0.04905);
    } else if (iter->getID() == 1) {
      EXPECT_DOUBLE_EQ(iter->getR()[0], 2.0 + 0.002);
      EXPECT_DOUBLE_EQ(iter->getR()[1], 2.0);
      EXPECT_DOUBLE_EQ(iter->getR()[2], 2.0 - 0.04905);
    }
  }
}

#if MD_FLEXIBLE_MODE == MULTISITE
/**
 * Tests quaternion integration and torque resetting under gravity for multi-site molecules with asymmetric site masses.
 */
TEST_F(TimeDiscretizationTest, testCalculateQuaternionWithGravity) {
  auto autopasContainer = std::make_shared<autopas::AutoPas<ParticleType>>();
  autopasContainer->setBoxMin({0., 0., 0.});
  autopasContainer->setBoxMax({10., 10., 10.});
  autopasContainer->init();

  ParticlePropertiesLibrary<> PPL(1.0);
  PPL.addSiteType(0, 1.0);
  PPL.addLJParametersToSite(0, 1., 1.);
  PPL.addSiteType(1, 3.0);
  PPL.addLJParametersToSite(1, 1., 1.);
  PPL.addMolType(0, {0, 1}, {{-1.0, 0., 0.}, {1.0, 0., 0.}}, {1., 1., 1.});
  PPL.calculateMixingCoefficients();

  ParticleType mol;
  mol.setR({5., 5., 5.});
  mol.setQuaternion({1., 0., 0., 0.});
  mol.setF({0., 0., 0.});
  mol.setV({0., 0., 0.});
  mol.setTorque({0., 0., 0.});
  mol.setAngularVel({0., 0., 0.});
  mol.setTypeId(0);
  autopasContainer->addParticle(mol);

  constexpr double deltaT = 0.01;
  constexpr std::array<double, 3> globalForce = {0., 0., 0.};
  constexpr std::array<double, 3> gravity = {0., 0., -10.};

  // Torque: site 0 is at {-1, 0, 0} with force {0, 0, -10} -> torque = {0, -10, 0}
  //         site 1 is at {1, 0, 0} with force {0, 0, -30}  -> torque = {0, 30, 0}
  // Total torque: {0, 20, 0}
  TimeDiscretization::calculateQuaternionsAndResetTorques(*autopasContainer, PPL, deltaT, globalForce, gravity);

  auto resultantMol = autopasContainer->begin(autopas::IteratorBehavior::owned);
  EXPECT_DOUBLE_EQ(resultantMol->getTorque()[0], 0.);
  EXPECT_DOUBLE_EQ(resultantMol->getTorque()[1], 20.);
  EXPECT_DOUBLE_EQ(resultantMol->getTorque()[2], 0.);
}
#endif
// @todo: move tests to new class SimulationTest.cpp -> Issue #641
// https://github.com/AutoPas/AutoPas/issues/641
// @note: since this issue was made, these tests have been converted to templates for either Molecule or
// MultisiteMolecule

// TEST_F(TimeDiscretizationTest, calculatePairwiseForces) {
//   auto autoPas = std::make_shared<autopas::AutoPas<Molecule>>();
//   fillWithParticlesAndInit(*autoPas);

//   ParticlePropertiesLibraryType particlePropertiesLibrary = ParticlePropertiesLibraryType(3.0);
//   particlePropertiesLibrary.addType(0, 4.0, 4.0, 4.0);
//   particlePropertiesLibrary.calculateMixingCoefficients();

//   bool wasTuningIteration = false;

//   TimeDiscretization::calculatePairwiseForces(*autoPas, particlePropertiesLibrary, 0.1,
//                                               MDFlexConfig::FunctorOption::lj12_6, wasTuningIteration);

//   const std::vector<std::array<double, 3>> expectedForces = {
//       {-3.22083e+09, -3.22083e+09, -3.22083e+09}, {3.22083e+09, -3.22083e+09, -3.22083e+09},
//       {-3.22083e+09, 3.22083e+09, -3.22083e+09},  {3.22083e+09, 3.22083e+09, -3.22083e+09},
//       {-3.22083e+09, -3.22083e+09, 3.22083e+09},  {3.22083e+09, -3.22083e+09, 3.22083e+09},
//       {-3.22083e+09, 3.22083e+09, 3.22083e+09},   {3.22083e+09, 3.22083e+09, 3.22083e+09}};

//   int particleIndex = 0;
//   for (auto particle = autoPas->begin(); particle.isValid(); ++particle) {
//     const std::array<double, 3> force = particle->getF();

//     EXPECT_NEAR(force[0], expectedForces[particleIndex][0], 1e+9);
//     EXPECT_NEAR(force[1], expectedForces[particleIndex][1], 1e+9);
//     EXPECT_NEAR(force[2], expectedForces[particleIndex][2], 1e+9);

//     ++particleIndex;
//   }
// }

// TEST_F(TimeDiscretizationTest, calculateGlobalForces) {
//   auto autoPas = std::make_shared<autopas::AutoPas<Molecule>>();
//   fillWithParticlesAndInit(*autoPas);

//   const std::array<double, 3> globalForce = {0.0, -1.0, 0.0};

//   TimeDiscretization::calculateGlobalForces(*autoPas, globalForce);

//   const std::array<double, 3> expectedForce = {0, -1, 1};

//   for (auto particle = autoPas->begin(); particle.isValid(); ++particle) {
//     const std::array<double, 3> force = particle->getF();

//     EXPECT_EQ(force[0], expectedForce[0]);
//     EXPECT_EQ(force[1], expectedForce[1]);
//     EXPECT_EQ(force[2], expectedForce[2]);
//   }
// }
