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
 * Reset the force of every particle to the global force plus mass-scaled gravity, and for multi-site molecules the
 * torque to that determined by the global force and gravity, without moving the particles.
 *
 * Unlike calculatePositionsAndResetForces(), the old force is not touched. Used for iterations in which the simulation
 * does not advance, e.g. while it is paused during tuning.
 *
 * @param autoPasContainer The container for which to reset the forces.
 * @param particlePropertiesLibrary The particle properties library for the particles in the container.
 * @param globalForce Base force value to which every particle is reset.
 * @param gravity Gravitational acceleration which is scaled by particle mass.
 */
void resetForcesAndTorques(autopas::AutoPas<ParticleType> &autoPasContainer,
                           const ParticlePropertiesLibraryType &particlePropertiesLibrary,
                           const std::array<double, 3> &globalForce, const std::array<double, 3> &gravity);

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
 * @param autoPasContainer
 * @param particlePropertiesLibrary
 * @param deltaT
 */
void calculateAngularVelocities(autopas::AutoPas<ParticleType> &autoPasContainer,
                                const ParticlePropertiesLibraryType &particlePropertiesLibrary, const double &deltaT);

}  // namespace TimeDiscretization
