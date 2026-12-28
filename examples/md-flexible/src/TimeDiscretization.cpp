/**
 * @file TimeDiscretization.cpp
 * @author N. Fottner
 * @date 13/05/19
 */
#include "TimeDiscretization.h"

#include <cmath>
#include <iostream>
#include <stdexcept>

#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/Quaternion.h"
#include "autopas/utils/WrapOpenMP.h"

namespace TimeDiscretization {

void calculatePositionsAndResetForces(autopas::AutoPas<ParticleType> &autoPasContainer,
                                      const ParticlePropertiesLibraryType &particlePropertiesLibrary,
                                      const double &deltaT, const std::array<double, 3> &globalForce,
                                      const std::array<double, 3> &gravity, bool fastParticlesThrow) {
  using autopas::utils::ArrayUtils::operator<<;
  using autopas::utils::ArrayMath::dot;
  using namespace autopas::utils::ArrayMath::literals;
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
  AUTOPAS_OPENMP(parallel)
#else
  const auto maxAllowedDistanceMoved =
      autoPasContainer.getVerletSkin() / autoPasContainer.getVerletRebuildFrequency() / 2.;
  const auto maxAllowedDistanceMovedSquared = maxAllowedDistanceMoved * maxAllowedDistanceMoved;

  bool throwException = false;

  AUTOPAS_OPENMP(parallel reduction(|| : throwException))
#endif
  for (auto iter = autoPasContainer.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const auto m = particlePropertiesLibrary.getMolMass(iter->getTypeId());
    auto v = iter->getV();
    auto f = iter->getF();
    iter->setOldF(f);
    iter->setF(globalForce + gravity * m);
#if MD_FLEXIBLE_MODE == DEM
    iter->setTorque({0., 0., 0.});
    iter->setHeatFlux(0.);
#endif
    v *= deltaT;
    f *= (deltaT * deltaT / (2 * m));
    const auto displacement = v + f;
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
    iter->addR(displacement);
#else
    // Sanity check that particles are not too fast for the Verlet skin technique. Only makes sense if skin > 0.
    if (not iter->addRDistanceCheck(displacement, maxAllowedDistanceMovedSquared) and
        maxAllowedDistanceMovedSquared > 0) {
      const auto distanceMoved = std::sqrt(dot(displacement, displacement));
      // If this condition is violated once this is not necessarily an error. Only if the total distance traveled over
      // the whole rebuild frequency is farther than the skin we lose interactions.
      AUTOPAS_OPENMP(critical)
      std::cerr << "A particle moved farther than verletSkinPerTimestep/2: " << distanceMoved << " > "
                << autoPasContainer.getVerletSkin() / autoPasContainer.getVerletRebuildFrequency()
                << "/2 = " << maxAllowedDistanceMoved << "\n"
                << *iter << "\nNew Position: " << iter->getR() + displacement << std::endl;
      if (fastParticlesThrow) {
        throwException = true;
      }
    }
#endif
  }
#ifndef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
  if (throwException) {
    throw std::runtime_error("At least one particle was too fast!");
  }
#endif
}

void calculateQuaternionsAndResetTorques(autopas::AutoPas<ParticleType> &autoPasContainer,
                                         const ParticlePropertiesLibraryType &particlePropertiesLibrary,
                                         const double &deltaT, const std::array<double, 3> &globalForce,
                                         const std::array<double, 3> &gravity) {
  using namespace autopas::utils::ArrayMath::literals;
  using autopas::utils::ArrayMath::cross;
  using autopas::utils::ArrayMath::div;
  using autopas::utils::ArrayMath::dot;
  using autopas::utils::ArrayMath::L2Norm;
  using autopas::utils::ArrayMath::normalize;
  using autopas::utils::quaternion::qMul;
  using autopas::utils::quaternion::rotatePosition;
  using autopas::utils::quaternion::rotatePositionBackwards;
  using autopas::utils::quaternion::rotateVectorOfPositions;

#if MD_FLEXIBLE_MODE == MULTISITE

  const auto halfDeltaT = 0.5 * deltaT;

  const double tol = 1e-13;  // tolerance given in paper
  const double tolSquared = tol * tol;
  const bool hasGlobalForce = std::any_of(globalForce.begin(), globalForce.end(), [](double i) {
    return std::abs(i) > std::numeric_limits<double>::epsilon();
  });
  const bool hasGravity = std::any_of(gravity.begin(), gravity.end(),
                                      [](double i) { return std::abs(i) > std::numeric_limits<double>::epsilon(); });

  AUTOPAS_OPENMP(parallel)
  for (auto iter = autoPasContainer.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    // Calculate Quaternions
    const auto q = iter->getQuaternion();
    const auto angVelW = iter->getAngularVel();  // angular velocity in world frame
    const auto angVelM =
        rotatePositionBackwards(q, angVelW);  // angular velocity in molecular frame  (equivalent to (17))
    const auto torqueW = iter->getTorque();
    const auto torqueM = rotatePositionBackwards(q, torqueW);  // (18)

    const auto I = particlePropertiesLibrary.getMomentOfInertia(iter->getTypeId());  // moment of inertia

    const auto angMomentumM = I * angVelM;                                                 // equivalent to (19)
    const auto derivativeAngMomentumM = torqueM - cross(angVelM, angMomentumM);            // (20)
    const auto angMomentumMHalfStep = angMomentumM + derivativeAngMomentumM * halfDeltaT;  // (21)

    auto derivativeQHalfStep = qMul(q, div(angMomentumMHalfStep, I)) * 0.5;  // (22)

    auto qHalfStep = normalize(q + derivativeQHalfStep * halfDeltaT);  // (23)

    const auto angVelWHalfStep = angVelW + rotatePosition(q, torqueM / I) * halfDeltaT;  // equivalent to (24)

    // (25) start
    // initialise qHalfStepOld to be outside tolerable distance from qHalfStep to satisfy while statement
    auto qHalfStepOld = qHalfStep;
    qHalfStepOld[0] += 2 * tol;

    while (dot(qHalfStep - qHalfStepOld, qHalfStep - qHalfStepOld) > tolSquared) {
      qHalfStepOld = qHalfStep;
      const auto angVelMHalfStep =
          rotatePositionBackwards(qHalfStepOld, angVelWHalfStep);  // equivalent to first two lines of (25)
      derivativeQHalfStep = qMul(qHalfStepOld, angVelMHalfStep) * 0.5;
      qHalfStep = normalize(q + derivativeQHalfStep * halfDeltaT);
    }
    // (25) end

    const auto qFullStep = normalize(q + derivativeQHalfStep * deltaT);  // (26)

    iter->setQuaternion(qFullStep);
    iter->setAngularVel(angVelWHalfStep);  // save angular velocity half step, to be used by calculateAngularVelocities

    // Reset torque
    iter->setTorque({0., 0., 0.});
    if (hasGlobalForce or hasGravity) {
      // Get torque from global force and gravity
      const auto unrotatedSitePositions = particlePropertiesLibrary.getSitePositions(iter->getTypeId());
      const auto rotatedSitePositions = rotateVectorOfPositions(qFullStep, unrotatedSitePositions);
      const auto siteTypes = particlePropertiesLibrary.getSiteTypes(iter->getTypeId());
      for (size_t site = 0; site < particlePropertiesLibrary.getNumSites(iter->getTypeId()); ++site) {
        std::array<double, 3> siteForce = globalForce;
        if (hasGravity) {
          const auto siteMass = particlePropertiesLibrary.getSiteMass(siteTypes[site]);
          siteForce += gravity * siteMass;
        }
        iter->addTorque(cross(rotatedSitePositions[site], siteForce));
      }
    }
  }

#else
  autopas::utils::ExceptionHandler::exception(
      "Attempting to perform rotational integrations when md-flexible has not been compiled with multi-site support!");
#endif
}

void calculateVelocities(autopas::AutoPas<ParticleType> &autoPasContainer,
                         const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT) {
  // helper declarations for operations with vector
  using namespace autopas::utils::ArrayMath::literals;

  AUTOPAS_OPENMP(parallel)
  for (auto iter = autoPasContainer.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const auto molecularMass = particlePropertiesLibrary.getMolMass(iter->getTypeId());
    const auto force = iter->getF();
    const auto oldForce = iter->getOldF();
    const auto changeInVel = (force + oldForce) * (deltaT / (2 * molecularMass));
    iter->addV(changeInVel);
  }
}

void calculateAngularVelocities(autopas::AutoPas<ParticleType> &autoPasContainer,
                                const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT) {
  using namespace autopas::utils::ArrayMath::literals;
  using autopas::utils::quaternion::rotatePosition;
  using autopas::utils::quaternion::rotatePositionBackwards;

#if MD_FLEXIBLE_MODE == MULTISITE

  AUTOPAS_OPENMP(parallel)
  for (auto iter = autoPasContainer.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const auto torqueW = iter->getTorque();
    const auto q = iter->getQuaternion();
    const auto I = particlePropertiesLibrary.getMomentOfInertia(iter->getTypeId());  // moment of inertia

    // convert torque to molecular-frame
    const auto torqueM = rotatePositionBackwards(q, torqueW);

    // get I^-1 T in molecular-frame
    const auto torqueDivMoIM = torqueM / I;

    // convert to world-frame
    const auto torqueDivMoIW = rotatePosition(q, torqueDivMoIM);

    iter->addAngularVel(torqueDivMoIW * 0.5 * deltaT);  // (28)
  }
#elif MD_FLEXIBLE_MODE == DEM
  AUTOPAS_OPENMP(parallel)
  for (auto iter = autoPasContainer.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const std::array<double, 3> torque = iter->getTorque();
    const double mass = particlePropertiesLibrary.getSiteMass(iter->getTypeId());
    const double radius = particlePropertiesLibrary.getRadius(iter->getTypeId());
    const double momentOfInertia = 0.4 * mass * radius * radius;
    const double invMomentOfInertia = 1. / momentOfInertia;

    const std::array<double, 3> deltaAngularVel =
        autopas::utils::ArrayMath::mulScalar(torque, invMomentOfInertia * deltaT);

    iter->addAngularVel(deltaAngularVel);
  }
#else
  autopas::utils::ExceptionHandler::exception(
      "Attempting to perform rotational integrations when md-flexible has not been compiled with multi-site or DEM "
      "support!");
#endif
}

void calculateTemperatures(autopas::AutoPas<ParticleType> &autoPasContainer,
                           const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT) {
#if MD_FLEXIBLE_MODE == DEM
  AUTOPAS_OPENMP(parallel)
  for (auto iter = autoPasContainer.begin(autopas::IteratorBehavior::owned); iter.isValid(); ++iter) {
    const double mass = particlePropertiesLibrary.getSiteMass(iter->getTypeId());
    const double specificHeat = particlePropertiesLibrary.getSpecificHeat(iter->getTypeId());
    const double thermalCapacity = mass * specificHeat;
    const double heatFlux = iter->getHeatFlux();
    const double deltaTemperature = heatFlux / thermalCapacity * deltaT;

    iter->addTemperature(deltaTemperature);
  }
#else
  autopas::utils::ExceptionHandler::exception(
      "Attempting to perform DEM temperature integrations when md-flexible has not been compiled in DEM mode!");
#endif
}

}  // namespace TimeDiscretization
