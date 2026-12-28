/**
 * @file ParticlePropertiesLibraryBase.h
 * @author AutoPas Developers
 * @date 28.12.2026
 */

#pragma once

#include <vector>

#include "autopas/utils/ExceptionHandler.h"

/**
 * Base class storing common physical properties of particle/site types (e.g. mass and cutoff).
 *
 * Application-specific libraries (such as molecular dynamics or DEM) inherit from this class to store
 * interaction-specific parameters and precomputed mixing tables.
 *
 * @tparam floatType Floating point type used for stored properties.
 * @tparam intType Integer type used for site type IDs.
 */
template <typename floatType = double, typename intType = unsigned long>
class ParticlePropertiesLibraryBase {
 public:
  /**
   * Constructor.
   * @param cutoff Cutoff radius for pairwise/triwise interactions.
   */
  explicit ParticlePropertiesLibraryBase(const double cutoff) : _cutoff(cutoff) {}

  /**
   * Copy constructor.
   * @param other Other ParticlePropertiesLibraryBase instance to copy.
   */
  ParticlePropertiesLibraryBase(const ParticlePropertiesLibraryBase &other) = default;

  /**
   * Copy assignment operator.
   * @param other Other ParticlePropertiesLibraryBase instance to copy.
   * @return Reference to this object.
   */
  ParticlePropertiesLibraryBase &operator=(const ParticlePropertiesLibraryBase &other) = default;

  /**
   * Virtual destructor.
   */
  virtual ~ParticlePropertiesLibraryBase() = default;

  /**
   * Registers a new single site type to the library with a given mass.
   * @note New sites must be registered with consecutive siteIds starting at 0.
   * @note This only registers the site. Model-specific parameters must be added afterwards via subclass methods.
   *
   * @param siteId Unique site type ID.
   * @param mass Mass of the site type.
   */
  virtual void addSiteType(const intType siteId, const floatType mass) {
    if (_numRegisteredSiteTypes != siteId) {
      autopas::utils::ExceptionHandler::exception(
          "ParticlePropertiesLibraryBase::addSiteType(): trying to register a site type with id {}. Please "
          "register types consecutively, starting at id 0. Currently there are {} registered types.",
          siteId, _numRegisteredSiteTypes);
    }
    ++_numRegisteredSiteTypes;
    _siteMasses.emplace_back(mass);
  }

  /**
   * Calculates the mixing coefficients for all registered site types.
   */
  virtual void calculateMixingCoefficients() = 0;

  /**
   * Returns the number of registered site / single-site particle types.
   * @return Number of registered site types.
   */
  [[nodiscard]] int getNumberRegisteredSiteTypes() const { return _numRegisteredSiteTypes; }

  /**
   * Getter for the site's mass.
   * @param i Type Id of the site or single-site particle.
   * @return mass_i
   */
  [[nodiscard]] floatType getSiteMass(intType i) const { return _siteMasses[i]; }

  /**
   * Getter for a particle's / molecule's mass.
   *
   * By default (single-site particles), this returns the mass of the site with the given ID.
   * Subclasses supporting multi-site molecules may override this to return the total molecular mass.
   *
   * @param i Type Id of the particle or molecule.
   * @return mass_i
   */
  [[nodiscard]] virtual floatType getMolMass(intType i) const { return _siteMasses[i]; }

 protected:
  /**
   * Number of registered site types.
   */
  intType _numRegisteredSiteTypes{0};

  /**
   * Cutoff radius for interactions.
   */
  double _cutoff;

  /**
   * Masses of registered site types, indexed by siteId.
   */
  std::vector<floatType> _siteMasses;
};
