/**
 * @file DEMParticlePropertiesLibrary.h
 * @author Joon Kim
 * @date 28.12.2026
 */

#pragma once

#include <cmath>
#include <vector>

#include "ParticlePropertiesLibraryBase.h"
#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/ExceptionHandler.h"

namespace demLib {

/**
 * This class stores the physical properties of granular DEM particle types (mass, radius, specific heat)
 * and provides precomputed mixed values (such as geometric mean radii) for pairwise DEM interactions.
 *
 * @tparam floatType Floating point type used for stored properties.
 * @tparam intType Integer type used for site type IDs.
 */
template <typename floatType = double, typename intType = unsigned long>
class DEMParticlePropertiesLibrary : public ParticlePropertiesLibraryBase<floatType, intType> {
 public:
  /**
   * Constructor.
   * @param cutoff Cutoff radius for DEM interactions.
   */
  explicit DEMParticlePropertiesLibrary(const double cutoff)
      : ParticlePropertiesLibraryBase<floatType, intType>(cutoff) {}

  /**
   * Copy constructor.
   * @param other Other DEMParticlePropertiesLibrary instance to copy.
   */
  DEMParticlePropertiesLibrary(const DEMParticlePropertiesLibrary &other) = default;

  /**
   * Copy assignment operator.
   * @param other Other DEMParticlePropertiesLibrary instance to copy.
   * @return Reference to this object.
   */
  DEMParticlePropertiesLibrary &operator=(const DEMParticlePropertiesLibrary &other) = default;

  /**
   * Destructor.
   */
  ~DEMParticlePropertiesLibrary() override = default;

  /**
   * Registers a new DEM particle site type with a given mass.
   * @note New sites must be registered with consecutive siteIds starting at 0.
   *
   * @param siteId Unique site type ID.
   * @param mass Mass of the particle type.
   */
  void addSiteType(const intType siteId, const floatType mass) override {
    ParticlePropertiesLibraryBase<floatType, intType>::addSiteType(siteId, mass);
    if (_storeDEMData) {
      _siteRadii.emplace_back(0.0);
      _siteSpecificHeats.emplace_back(0.0);
    }
  }

  /**
   * Adds the DEM properties of a site type to the library.
   *
   * Checks if a site with the given siteId was already registered. Old values will be overwritten.
   *
   * @param siteId Unique site type ID.
   * @param radius Radius of the granular particle.
   * @param specificHeat Specific heat capacity of the granular particle.
   */
  void addDEMParametersToSite(const intType siteId, const floatType radius, const floatType specificHeat) {
    if (siteId >= this->_numRegisteredSiteTypes) {
      autopas::utils::ExceptionHandler::exception(
          "DEMParticlePropertiesLibrary::addDEMParametersToSite(): Trying to set DEM parameters for a site type "
          "with id {}, which has not been registered yet. Currently there are {} registered types.",
          siteId, this->_numRegisteredSiteTypes);
    }
    _storeDEMData = true;
    if (_siteRadii.size() != this->_numRegisteredSiteTypes) {
      _siteRadii.resize(this->_numRegisteredSiteTypes);
    }
    if (_siteSpecificHeats.size() != this->_numRegisteredSiteTypes) {
      _siteSpecificHeats.resize(this->_numRegisteredSiteTypes);
    }
    _siteRadii[siteId] = radius;
    _siteSpecificHeats[siteId] = specificHeat;
  }

  /**
   * Calculates the precomputed mixing coefficients (geometric mean radii) for all registered site type pairs.
   */
  void calculateMixingCoefficients() override {
    if (this->_numRegisteredSiteTypes == 0) {
      autopas::utils::ExceptionHandler::exception(
          "DEMParticlePropertiesLibrary::calculateMixingCoefficients() was called without any site types being "
          "registered!");
    }

    if (_storeDEMData) {
      _computedDEMMixingData.resize(this->_numRegisteredSiteTypes * this->_numRegisteredSiteTypes);
      for (size_t firstIndex = 0ul; firstIndex < this->_numRegisteredSiteTypes; ++firstIndex) {
        for (size_t secondIndex = 0ul; secondIndex < this->_numRegisteredSiteTypes; ++secondIndex) {
          const auto globalIndex = this->_numRegisteredSiteTypes * firstIndex + secondIndex;
          const floatType geometricMeanRadius = std::sqrt(_siteRadii[firstIndex] * _siteRadii[secondIndex]);
          _computedDEMMixingData[globalIndex].geometricMeanRadius = geometricMeanRadius;
        }
      }
    }
  }

  /**
   * Getter for the site's radius.
   * @param i Type Id of the particle.
   * @return radius_i
   */
  [[nodiscard]] floatType getRadius(intType i) const { return _siteRadii[i]; }

  /**
   * Getter for the site's specific heat capacity.
   * @param i Type Id of the particle.
   * @return specificHeat_i
   */
  [[nodiscard]] floatType getSpecificHeat(intType i) const { return _siteSpecificHeats[i]; }

  /**
   * Returns the precomputed geometric mean radius for one pair of site types, i.e. sqrt(r_i * r_j).
   * @param i Type Id of particle one.
   * @param j Type Id of particle two.
   * @return sqrt(r_i * r_j)
   */
  [[nodiscard]] floatType getMixingGeometricMeanRadius(intType i, intType j) const {
    return _computedDEMMixingData[i * this->_numRegisteredSiteTypes + j].geometricMeanRadius;
  }

 private:
  /**
   * Radii of registered particle types, indexed by siteId.
   */
  std::vector<floatType> _siteRadii;

  /**
   * Specific heat capacities of registered particle types, indexed by siteId.
   */
  std::vector<floatType> _siteSpecificHeats;

  /**
   * Whether DEM-specific parameters have been registered.
   */
  bool _storeDEMData{false};

  /**
   * Packed DEM mixing data for a pair of site types.
   */
  struct PackedDEMMixingData {
    floatType geometricMeanRadius;
  };

  /**
   * Precomputed pairwise DEM mixing data.
   */
  std::vector<PackedDEMMixingData, autopas::AlignedAllocator<PackedDEMMixingData>> _computedDEMMixingData;
};

}  // namespace demLib
