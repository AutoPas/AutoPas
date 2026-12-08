/**
 * @file KokkosTestParticle.h
 * @date 09.12.2026
 *
 * Test particle for the Kokkos storage tests (KokkosSoA, KokkosAoS, KokkosList).
 */

#pragma once

#ifdef AUTOPAS_ENABLE_KOKKOS

#include <Kokkos_Core.hpp>

#include <array>
#include <sstream>
#include <string>
#include <type_traits>

#include "autopas/particles/OwnershipState.h"
#include "autopas/utils/kokkos/KokkosSoA.h"

namespace kokkosTestUtils {

/**
 * Particle for the Kokkos storage tests, oriented on the design of autopas::ParticleBase.
 *
 * Differences to ParticleBase, required by the Kokkos storages:
 * - separate velocity components (velX, velY, velZ) in AttributeNames, so that every attribute is one SoA column;
 * - a KokkosSoAArraysType, i.e. the SoA storage used by KokkosList's SoA layout;
 * - no ptr attribute and no ptr column, as the Kokkos storages never need it;
 * - no virtual functions (they would make the copy constructor non-trivial, which KokkosAoS forbids) and all attribute
 *   accessors are device-callable, so that instances can live inside a Kokkos::DualView (KokkosAoS) and be read and
 *   written from device kernels.
 *
 * @tparam floatType Floating point type used for position, velocity, and force.
 * @tparam idType Integer type used for IDs.
 */
template <typename floatType = float, typename idType = unsigned int>
class KokkosTestParticle {
 public:
  /**
   * Default constructor. Zero-initializes all attributes.
   */
  KOKKOS_FUNCTION
  KokkosTestParticle() : _r{}, _v{}, _f{}, _id(0), _ownershipState(autopas::OwnershipState::owned) {}

  /**
   * Constructor of the particle.
   * @param r Position of the particle.
   * @param v Velocity of the particle.
   * @param id Id of the particle.
   * @param ownershipState OwnershipState of the particle (can be either owned, halo, or dummy).
   */
  KOKKOS_FUNCTION
  KokkosTestParticle(const std::array<floatType, 3> &r, const std::array<floatType, 3> &v, idType id,
                     autopas::OwnershipState ownershipState = autopas::OwnershipState::owned)
      : _r({r[0], r[1], r[2]}),
        _v({v[0], v[1], v[2]}),
        _f({}),
        _id(id),
        _ownershipState(ownershipState) {}

  /**
   * Get the force acting on the particle.
   * @return force
   */
  [[nodiscard]] KOKKOS_FUNCTION const Kokkos::Array<floatType, 3> &getF() const { return _f; }

  /**
   * Set the force acting on the particle.
   * @param f force
   */
  void setF(const std::array<floatType, 3> &f) { _f = {f[0], f[1], f[2]}; }

  /**
   * Get the id of the particle.
   * @return id
   */
  [[nodiscard]] KOKKOS_FUNCTION idType getID() const { return _id; }

  /**
   * Set the id of the particle.
   * @param id id
   */
  void setID(idType id) { _id = id; }

  /**
   * Get the position of the particle.
   * @return current position
   */
  [[nodiscard]] KOKKOS_FUNCTION const Kokkos::Array<floatType, 3> &getR() const { return _r; }

  /**
   * Set the position of the particle.
   * @param r new position
   */
  void setR(const std::array<floatType, 3> &r) { _r = {r[0], r[1], r[2]}; }

  /**
   * Get the velocity of the particle.
   * @return current velocity
   */
  [[nodiscard]] KOKKOS_FUNCTION const Kokkos::Array<floatType, 3> &getV() const { return _v; }

  /**
   * Set the velocity of the particle.
   * @param v new velocity
   */
  void setV(const std::array<floatType, 3> &v) { _v = {v[0], v[1], v[2]}; }

  /**
   * Defines whether the particle is owned by the current AutoPas object (aka (MPI-)process).
   * @return true if the particle is owned by the current AutoPas object, false otherwise
   */
  [[nodiscard]] bool isOwned() const { return _ownershipState == autopas::OwnershipState::owned; }

  /**
   * Defines whether the particle is a halo particle, i.e., not owned by the current AutoPas object (aka
   * (MPI-)process).
   * @return true if the particle is not owned by the current AutoPas object, false otherwise.
   */
  [[nodiscard]] bool isHalo() const { return _ownershipState == autopas::OwnershipState::halo; }

  /**
   * Returns whether the particle is a dummy particle.
   * @return true if the particle is a dummy.
   */
  [[nodiscard]] bool isDummy() const { return _ownershipState == autopas::OwnershipState::dummy; }

  /**
   * Returns the particle's ownership state.
   * @return the current OwnershipState
   */
  [[nodiscard]] autopas::OwnershipState getOwnershipState() const { return _ownershipState; }

  /**
   * Set the OwnershipState to the given value.
   * @param ownershipState
   */
  void setOwnershipState(autopas::OwnershipState ownershipState) { _ownershipState = ownershipState; }

  /**
   * Creates a string containing all data of the particle.
   * @return String representation.
   */
  [[nodiscard]] std::string toString() const {
    std::ostringstream text;
    // clang-format off
    text << "KokkosTestParticle"
         << "\nID      : " << _id
         << "\nPosition: " << _r[0] << " " << _r[1] << " " << _r[2]
         << "\nVelocity: " << _v[0] << " " << _v[1] << " " << _v[2]
         << "\nForce   : " << _f[0] << " " << _f[1] << " " << _f[2]
         << "\nOwnershipState : " << _ownershipState;
    // clang-format on
    return text.str();
  }

  /**
   * Enums used as ids for accessing and creating the Kokkos SoA.
   * In contrast to ParticleBase, there is no ptr attribute and the velocity is stored as separate components.
   */
  enum AttributeNames : int {
    id,
    posX,
    posY,
    posZ,
    velX,
    velY,
    velZ,
    forceX,
    forceY,
    forceZ,
    ownershipState
  };

  /**
   * Floating Point Type used for this particle
   */
  using ParticleSoAFloatPrecision = floatType;

  /**
   * Id Type used for this particle
   */
  using ParticleIdType = idType;

  /**
   * The type for the Kokkos SoA storage. The columns are stored in the order of AttributeNames, starting with id.
   */
  using KokkosSoAArraysType = autopas::utils::kokkos::KokkosSoA<
      AttributeNames, AttributeNames::id, idType * /*id*/, floatType * /*posX*/, floatType * /*posY*/,
      floatType * /*posZ*/, floatType * /*velX*/, floatType * /*velY*/, floatType * /*velZ*/, floatType * /*forceX*/,
      floatType * /*forceY*/, floatType * /*forceZ*/, autopas::OwnershipState * /*ownershipState*/>;

  /**
   * Reference type of an attribute, the return type of the non-const accessor.
   * @tparam attribute Attribute name.
   */
  template <AttributeNames attribute>
  using AttributeReferenceType = std::conditional_t<
      attribute == AttributeNames::id, idType &,
      std::conditional_t<attribute == AttributeNames::ownershipState, autopas::OwnershipState &, floatType &>>;

  /**
   * Non-const accessor used by KokkosAoS, which allows modifying an attribute in place.
   * @tparam attribute Attribute name.
   * @return Reference to the requested attribute.
   */
  template <AttributeNames attribute>
  KOKKOS_FUNCTION constexpr AttributeReferenceType<attribute> operator()() {
    if constexpr (attribute == AttributeNames::id) {
      return _id;
    } else if constexpr (attribute == AttributeNames::posX) {
      return _r[0];
    } else if constexpr (attribute == AttributeNames::posY) {
      return _r[1];
    } else if constexpr (attribute == AttributeNames::posZ) {
      return _r[2];
    } else if constexpr (attribute == AttributeNames::velX) {
      return _v[0];
    } else if constexpr (attribute == AttributeNames::velY) {
      return _v[1];
    } else if constexpr (attribute == AttributeNames::velZ) {
      return _v[2];
    } else if constexpr (attribute == AttributeNames::forceX) {
      return _f[0];
    } else if constexpr (attribute == AttributeNames::forceY) {
      return _f[1];
    } else if constexpr (attribute == AttributeNames::forceZ) {
      return _f[2];
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      return _ownershipState;
    } else {
      Kokkos::abort("KokkosTestParticle::operator()(): unknown attribute");
      return _id;
    }
  }

  /**
   * Const accessor used by KokkosAoS.
   * @tparam attribute Attribute name.
   * @return Value of the requested attribute.
   */
  template <AttributeNames attribute>
  KOKKOS_FUNCTION constexpr auto operator()() const {
    return get<attribute>();
  }

  /**
   * Getter, which returns the value of an attribute using the corresponding attribute name (defined in
   * AttributeNames).
   * @tparam attribute Attribute name.
   * @return Value of the requested attribute.
   */
  template <AttributeNames attribute>
  KOKKOS_FUNCTION constexpr auto get() const {
    if constexpr (attribute == AttributeNames::id) {
      return _id;
    } else if constexpr (attribute == AttributeNames::posX) {
      return _r[0];
    } else if constexpr (attribute == AttributeNames::posY) {
      return _r[1];
    } else if constexpr (attribute == AttributeNames::posZ) {
      return _r[2];
    } else if constexpr (attribute == AttributeNames::velX) {
      return _v[0];
    } else if constexpr (attribute == AttributeNames::velY) {
      return _v[1];
    } else if constexpr (attribute == AttributeNames::velZ) {
      return _v[2];
    } else if constexpr (attribute == AttributeNames::forceX) {
      return _f[0];
    } else if constexpr (attribute == AttributeNames::forceY) {
      return _f[1];
    } else if constexpr (attribute == AttributeNames::forceZ) {
      return _f[2];
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      return _ownershipState;
    } else {
      Kokkos::abort("KokkosTestParticle::get(): unknown attribute");
      return _id;
    }
  }

  /**
   * Setter, which sets an attribute using the corresponding attribute name (defined in AttributeNames).
   * @tparam attribute Attribute name.
   * @param value New value of the requested attribute.
   */
  template <AttributeNames attribute>
  KOKKOS_FUNCTION constexpr void set(std::conditional_t<
                                     attribute == AttributeNames::id, idType,
                                     std::conditional_t<attribute == AttributeNames::ownershipState, autopas::OwnershipState,
                                                        floatType>>
                                         value) {
    if constexpr (attribute == AttributeNames::id) {
      _id = value;
    } else if constexpr (attribute == AttributeNames::posX) {
      _r[0] = value;
    } else if constexpr (attribute == AttributeNames::posY) {
      _r[1] = value;
    } else if constexpr (attribute == AttributeNames::posZ) {
      _r[2] = value;
    } else if constexpr (attribute == AttributeNames::velX) {
      _v[0] = value;
    } else if constexpr (attribute == AttributeNames::velY) {
      _v[1] = value;
    } else if constexpr (attribute == AttributeNames::velZ) {
      _v[2] = value;
    } else if constexpr (attribute == AttributeNames::forceX) {
      _f[0] = value;
    } else if constexpr (attribute == AttributeNames::forceY) {
      _f[1] = value;
    } else if constexpr (attribute == AttributeNames::forceZ) {
      _f[2] = value;
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      _ownershipState = value;
    } else {
      Kokkos::abort("KokkosTestParticle::set(): unknown attribute");
    }
  }

 private:
  /**
   * Particle position as 3D coordinates.
   */
  Kokkos::Array<floatType, 3> _r;

  /**
   * Particle velocity as 3D vector.
   */
  Kokkos::Array<floatType, 3> _v;

  /**
   * Force the particle experiences as 3D vector.
   */
  Kokkos::Array<floatType, 3> _f;

  /**
   * Particle id.
   */
  idType _id;

  /**
   * Defines the state of the ownership of the particle.
   */
  autopas::OwnershipState _ownershipState;
};

}  // namespace kokkosTestUtils

#endif
