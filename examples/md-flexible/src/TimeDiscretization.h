/**
 * @file TimeDiscretization.h
 * @author N. Fottner
 * @date 13/05/19
 */
#pragma once

#include "TypeDefinitions.h"
#include "autopas/AutoPasDecl.h"

/**
 * Functions for updating velocities and positions as simulation time progresses.
 */
namespace TimeDiscretization {
/**
 * Calculate and update the position for every particle using the Störmer-Verlet Algorithm.
 *
 * Specifically, the formula for this is
 *      x_{n+1} = x_n + delta_t * v_n + delta_t^2 / ( 2 * mass) * f_n
 *                      {   velTerm }   {        forceTerm          }
 *
 * In addition, pushes the force stored in the force vector to the old force vector and sets the force vector to the
 * global force plus mass-scaled gravity in preparation for the calculate forces stage.
 *
 * @param autoPasContainer The container for which to update the positions.
 * @param particlePropertiesLibrary The particle properties library for the particles in the container.
 * @param deltaT The time step width.
 * @param globalForce Base force value to which every particle is reset.
 * @param gravity Gravitational acceleration which is scaled by particle mass.
 * @param fastParticlesThrow When true throws an exception if particles moved too far for verlet technique
 * (>skin/rebuildFrequency/2). Does nothing if dynamic containers are enabled.
 */
void calculatePositionsAndResetForces(autopas::AutoPas<ParticleType> &autoPasContainer,
                                      const ParticlePropertiesLibraryType &particlePropertiesLibrary,
                                      const double &deltaT, const std::array<double, 3> &globalForce,
                                      const std::array<double, 3> &gravity, bool fastParticlesThrow);

/**
 * Calculate and update the quaternion for every particle. Uses the rotational velocity-verlet algorithm as described by
 * Rozmanov, 2010, Robust rotational-velocity-Verlet integration methods (https://doi.org/10.1103/PhysRevE.81.056706)
 * (method A); with slight adaptations to account for md-flexible primarily using (angular) velocities rather than
 * (angular) momentums. Code lines are commented with references to corresponding equations within the paper.
 *
 * In addition, resets the torques to that determined by the global force and gravity.
 *
 * @note Throws error if md-flexible is compiled without multi-site support.
 *
 * @param autoPasContainer
 * @param particlePropertiesLibrary
 * @param deltaT
 * @param globalForce
 * @param gravity
 */
void calculateQuaternionsAndResetTorques(autopas::AutoPas<ParticleType> &autoPasContainer,
                                         const ParticlePropertiesLibraryType &particlePropertiesLibrary,
                                         const double &deltaT, const std::array<double, 3> &globalForce,
                                         const std::array<double, 3> &gravity);

/**
 * Calculate and update the velocity for every particle using the Störmer-Verlet Algorithm.
 *
 * Specifically
 *      v_{n+1} = v_n + delta_t / (2 * mass) * (F_n + F_{n-1})
 *
 * @param autoPasContainer The container for which to update the velocities.
 * @param particlePropertiesLibrary The particle properties library for the particles in the container.
 * @param deltaT The time step width.
 */
void calculateVelocities(autopas::AutoPas<ParticleType> &autoPasContainer,
                         const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT);

/**
 * Calculate and update the angular velocity for every particle.
 *
 * @note Throws error if md-flexible is compiled without multi-site support.
 *
 * @note if MD_FLEXIBLE_FUNCTOR_DEM is defined, compute changes of angular velocities using the first-order Euler
 * method: w_{n+1} = w_n + delta_t * (q_n / (0.4 * mass * radius^2)) For details, refer to thesis
 * (https://mediatum.ub.tum.de/doc/1773224/1773224.pdf)
 *
 * @param autoPasContainer
 * @param particlePropertiesLibrary
 * @param deltaT
 */
void calculateAngularVelocities(autopas::AutoPas<ParticleType> &autoPasContainer,
                                const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT);

/**
 * Calculate and update the temperature for every particle using the first-order euler method.
 *
 * Specifically: T_{n+1} = T_n + delta_t * (Q_n / (mass * specificHeat))
 *
 * @param autoPasContainer
 * @param particlePropertiesLibrary
 * @param deltaT
 */
void calculateTemperatures(autopas::AutoPas<ParticleType> &autoPasContainer,
                           const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT);

/**
 * Set torques of all particles to zero.
 *
 * @param autoPasContainer
 */
void setTorquesToZero(autopas::AutoPas<ParticleType> &autoPasContainer);

/**
 * Set heat fluxes of all particles to zero.
 *
 * @param autoPasContainer
 */
void setHeatFluxesToZero(autopas::AutoPas<ParticleType> &autoPasContainer);
}  // namespace TimeDiscretization
