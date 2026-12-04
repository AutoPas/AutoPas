/**
 * @file KokkosParticleBase.h
 * @date 28.10.2026
 * @author Luis Gall
 */

#pragma once

#include <type_traits>

#ifdef AUTOPAS_ENABLE_KOKKOS
#include "Kokkos_Core.hpp"
#include "autopas/utils/kokkos/KokkosSoA.h"
#endif

#include "autopas/particles/OwnershipState.h"
#include "autopas/utils/ArrayMath.h"
#include "autopas/utils/ArrayUtils.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/SoAType.h"
#include "autopas/utils/markParticleAsDeleted.h"

namespace autopas {

/**
 * Convenience alias uniformly retrieving the SoA storage type of any particle class. Every particle class must provide
 * the alias template SoAArraysType (either directly or inherited from ParticleBase).
 * @tparam Particle_T type of the concrete particle class
 */
template <class Particle_T>
using ParticleSoAArraysType = typename Particle_T::template SoAArraysType<Particle_T>;

/**
 * Minimal definition of a basic particle.
 *
 * If a different Particle class should be used with AutoPas this class must be used as a base to build your own
 * Particle class.
 * @tparam floatType Floating point type to be used for the SoAs.
 * @tparam idType Integer type to be used for IDs.
 */
template <typename floatType, typename idType>
class ParticleBase {

#ifdef AUTOPAS_ENABLE_KOKKOS
  using ArrayType = Kokkos::Array<floatType, 3>;
#else
  using ArrayType = std::array<floatType, 3>;
#endif

 public:
  ParticleBase()
      : _r({0.0, 0.0, 0.0}),
        _v({0., 0., 0.}),
        _f({0.0, 0.0, 0.0}),
        _id(0),
        _ownershipState(OwnershipState::owned)
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
        ,
        _rAtRebuild({0.0, 0.0, 0.0})
#endif
  {
  }

  /**
   * Constructor of the Particle class.
   * @param r Position of the particle.
   * @param v Velocity of the particle.
   * @param id Id of the particle.
   * @param ownershipState OwnershipState of the particle (can be either owned, halo, or dummy)
   */
  ParticleBase(const std::array<floatType, 3> &r, const std::array<floatType, 3> &v, idType id,
                     OwnershipState ownershipState = OwnershipState::owned)
      : _r{r.at(0), r.at(1), r.at(2)},
        _v{v.at(0), v.at(1), v.at(2)},
        _f({0.0, 0.0, 0.0}),
        _id(id),
        _ownershipState(ownershipState)
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
        ,
        _rAtRebuild{r.at(0), r.at(1), r.at(2)}
#endif
  {
  }

  /**
   * Destructor of ParticleBase class.
   * @note Non-virtual when Kokkos is enabled: KokkosAoS requires trivially copyable particles and a virtual
   * destructor is never trivial. Particles are stored by value, so polymorphic deletion is not needed.
   */
#ifdef AUTOPAS_ENABLE_KOKKOS
  ~ParticleBase() = default;
#else
  virtual ~ParticleBase() = default;
#endif

 protected:
  /**
   * Particle position as 3D coordinates.
   */
  ArrayType _r;

#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
  /**
   * Particle position during last rebuild as 3D coordinates.
   */
  ArrayType _rAtRebuild;
#endif

  /**
   * Particle velocity as 3D vector.
   */
  ArrayType _v;

  /**
   * Force the particle experiences as 3D vector.
   */
  ArrayType _f;

  /**
   * Particle id.
   */
  idType _id;

  /**
   * Defines the state of the ownership of the particle.
   */
  OwnershipState _ownershipState;

 public:
  /**
   * Stream operator for instances of ParticleBase class.
   * @return String representation.
   */
  template <typename T, typename P>
  friend std::ostream &operator<<(std::ostream &os, const ParticleBase<T, P> &D);

  /**
   * get the force acting on the particle
   * @return force
   */
  [[nodiscard]] std::array<floatType, 3> getF() const { return {_f[0], _f[1], _f[2]}; }

  /**
   * Set the force acting on the particle
   * @param f force
   */
  void setF(const std::array<floatType, 3> &f) {
    _f[0] = f[0];
    _f[1] = f[1];
    _f[2] = f[2];
  }

  /**
   * Add a partial force to the force acting on the particle
   * @param f partial force to be added
   */
  void addF(const std::array<floatType, 3> &f) {
    _f[0] += f[0];
    _f[1] += f[1];
    _f[2] += f[2];
  }

  /**
   * Subtract a partial force from the force acting on the particle
   * @param f partial force to be subtracted
   */
  void subF(const std::array<floatType, 3> &f) {
    _f[0] -= f[0];
    _f[1] -= f[1];
    _f[2] -= f[2];
  }

  /**
   * Get the id of the particle
   * @return id
   */
  idType getID() const { return _id; }

  /**
   * Set the id of the particle
   * @param id id
   */
  void setID(idType id) { _id = id; }

  /**
   * Get the position of the particle
   * @return current position
   */
  [[nodiscard]] std::array<floatType, 3> getR() const { return {_r[0], _r[1], _r[2]}; }

  /**
   * Set the position of the particle
   * @param r new position
   */
  void setR(const std::array<floatType, 3> &r) {
    _r[0] = r[0];
    _r[1] = r[1];
    _r[2] = r[2];
  }

#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
  /**
   * Get the last rebuild position of the particle
   * @return current rebuild position
   */
  [[nodiscard]] std::array<floatType, 3> getRAtRebuild() const {
    return {_rAtRebuild[0], _rAtRebuild[1], _rAtRebuild[2]};
  }
  /**
   * Set the rebuild position of the particle
   * @param r rebuild position to be set
   */
  void setRAtRebuild(const std::array<floatType, 3> &r) {
    _rAtRebuild[0] = r[0];
    _rAtRebuild[1] = r[1];
    _rAtRebuild[2] = r[2];
  }

  /**
   * Update the rebuild position of the particle to current position
   */
  void resetRAtRebuild() { this->setRAtRebuild({_r[0], _r[1], _r[2]}); }

  /**
   * Calculate the distance since the last rebuild.
   * This is used to check if neighbor lists are still valid inside the logic handler
   * @return displacement vector of particle since rebuild
   */
  const std::array<floatType, 3> calculateDisplacementSinceRebuild() const {
    return {_rAtRebuild[0] - _r[0], _rAtRebuild[1] - _r[1], _rAtRebuild[2] - _r[2]};
  }
#endif

  /**
   * Add a distance vector to the position of the particle and check if the distance between the old and new position
   * is less than a given max distance.
   * This max distance usually should be the skin per timestep divided by two.
   *
   * @param r vector to be added
   * @param maxDistSquared The maximum expected movement distance squared.
   * @return true if dot(r - _r) < skinPerTimestepHalvedSquared
   */
  bool setRDistanceCheck(const std::array<floatType, 3> &r, double maxDistSquared) {
    using namespace autopas::utils::ArrayMath::literals;
    const std::array<floatType, 3> distanceVec = {r[0] - _r[0], r[1] - _r[1], r[2] - _r[2]};
    const floatType distanceSquared = utils::ArrayMath::dot(distanceVec, distanceVec);
    setR(r);
    const bool distanceIsFine =
        distanceSquared < maxDistSquared or autopas::utils::Math::isNearAbs(maxDistSquared, 0., 1e-12);
    if (not distanceIsFine) {
      AutoPasLog(WARN, "Particle {}: Distance between old and new position is larger than expected: {} > {}", _id,
                 distanceSquared, maxDistSquared);
    }
    return distanceIsFine;
  }

  /**
   * Add a distance vector to the position of the particle
   * @param r vector to be added
   */
  void addR(const std::array<floatType, 3> &r) {
    _r[0] += r[0];
    _r[1] += r[1];
    _r[2] += r[2];
  }

  /**
   * Add a distance vector to the position of the particle and check if the distance between the old and new position
   * is less than a given max distance.
   * This max distance usually should be the skin per timestep divided by two.
   *
   * @note uses setRDistanceCheck()
   *
   * @param r vector to be added
   * @param maxDistSquared The maximum expected movement distance squared.
   * @return true if dot(r - _r) < skinPerTimestepHalvedSquared
   */
  bool addRDistanceCheck(const std::array<floatType, 3> &r, double maxDistSquared) {
    const std::array<floatType, 3> newR = {_r[0] + r[0], _r[1] + r[1], _r[2] + r[2]};
    return setRDistanceCheck(newR, maxDistSquared);
  }

  /**
   * Get the velocity of the particle
   * @return current velocity
   */
  [[nodiscard]] std::array<floatType, 3> getV() const { return {_v[0], _v[1], _v[2]}; }

  /**
   * Set the velocity of the particle
   * @param v new velocity
   */
  void setV(const std::array<floatType, 3> &v) {
    _v[0] = v[0];
    _v[1] = v[1];
    _v[2] = v[2];
  }

  /**
   * Add a vector to the current velocity of the particle
   * @param v vector to be added
   */
  void addV(const std::array<floatType, 3> &v) {
    _v[0] += v[0];
    _v[1] += v[1];
    _v[2] += v[2];
  }

  /**
   * Creates a string containing all data of the particle.
   * @return String representation.
   * @note Non-virtual when Kokkos is enabled: even non-destructor virtual functions make the implicitly-defined
   * copy constructor non-trivial under CUDA compilation, which breaks KokkosAoS's trivially copyable requirement.
   */
#ifdef AUTOPAS_ENABLE_KOKKOS
  [[nodiscard]] std::string toString() const {
#else
  [[nodiscard]] virtual std::string toString() const {
#endif
    std::ostringstream text;
    // clang-format off
    text << "Particle"
         << "\nID      : " << _id
         << "\nPosition: "
         << autopas::utils::ArrayUtils::to_string(getR())
         << "\nVelocity: "
         << autopas::utils::ArrayUtils::to_string(getV())
         << "\nForce   : "
         << autopas::utils::ArrayUtils::to_string(getF())
         << "\nOwnershipState : "
         << _ownershipState;
    // clang-format on
    return text.str();
  }
  /**
   * Defines whether the particle is owned by the current AutoPas object (aka (MPI-)process)
   * @return true if the particle is owned by the current AutoPas object, false otherwise
   */
  [[nodiscard]] bool isOwned() const { return _ownershipState == OwnershipState::owned; }

  /**
   * Defines whether the particle is a halo particle, i.e., not owned by the current AutoPas object (aka (MPI-)process)
   * @return true if the particle is not owned by the current AutoPas object, false otherwise.
   */
  [[nodiscard]] bool isHalo() const { return _ownershipState == OwnershipState::halo; }

  /**
   * Returns whether the particle is a dummy particle.
   * @return true if the particle is a dummy.
   */
  [[nodiscard]] bool isDummy() const { return _ownershipState == OwnershipState::dummy; }

  /**
   * Returns the particle's ownership state.
   * @return the current OwnershipState
   */
  [[nodiscard]] OwnershipState getOwnershipState() const { return _ownershipState; }

  /**
   * Set the OwnershipState to the given value
   * @param ownershipState
   */
  void setOwnershipState(OwnershipState ownershipState) { _ownershipState = ownershipState; }

  /**
   * Enums used as ids for accessing and creating a dynamically sized SoA.
   */
  enum AttributeNames : int {
    ptr,
    id,
    posX,
    posY,
    posZ,
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
    rebuildX,
    rebuildY,
    rebuildZ,
#endif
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
   * The type for the host-side SoA storage. Its column order matches AttributeNames (including ptr) and it determines
   * the types of get() and set().
   * @tparam Particle_T type of the concrete particle class
   */
  template <class Particle_T = ParticleBase<floatType, idType>>
  using SoAArraysType =
      typename autopas::utils::SoAType<Particle_T * /*ptr*/, idType /*id*/, floatType /*x*/,
                                       floatType /*y*/, floatType /*z*/,
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
                                       floatType /*rebuildX*/, floatType /*rebuildY*/, floatType /*rebuildZ*/,
#endif
                                       floatType /*vx*/, floatType /*vy*/, floatType /*vz*/, floatType /*fx*/,
                                       floatType /*fy*/, floatType /*fz*/, OwnershipState /*ownershipState*/>::Type;

#ifdef AUTOPAS_ENABLE_KOKKOS
  /**
   * The type for the Kokkos SoA storage. Same columns as SoAArraysType but without ptr, so the first column is id.
   */
  using KokkosSoAArraysType = autopas::utils::kokkos::KokkosSoA<
      AttributeNames, AttributeNames::id, idType * /*id*/, floatType * /*x*/, floatType * /*y*/, floatType * /*z*/,
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
      floatType * /*rebuildX*/, floatType * /*rebuildY*/, floatType * /*rebuildZ*/,
#endif
      floatType * /*vx*/, floatType * /*vy*/, floatType * /*vz*/, floatType * /*fx*/, floatType * /*fy*/,
      floatType * /*fz*/, autopas::OwnershipState * /*ownershipState*/>;

  static_assert(std::tuple_size_v<SoAArraysType<ParticleBase>> == std::tuple_size_v<typename KokkosSoAArraysType::Type> + 1,
                "KokkosSoAArraysType must have the same columns as SoAArraysType, except for ptr.");
#endif

  /**
   * Non-const accessor used by KokkosAoS, which allows modifying an attribute in place.
   * @tparam attribute Attribute name.
   * @return this for AttributeNames::ptr, otherwise a reference to the requested attribute.
   */
  template <AttributeNames attribute>
#ifdef AUTOPAS_ENABLE_KOKKOS
  KOKKOS_INLINE_FUNCTION
#endif
  constexpr decltype(auto) operator()() {
    if constexpr (attribute == AttributeNames::ptr) {
      return this;
    } else {
      return getRef<attribute>();
    }
  }

  /**
   * Const accessor used by KokkosAoS.
   * @tparam attribute Attribute name.
   * @return Value of the requested attribute. For AttributeNames::ptr, a const pointer to this particle.
   */
  template <AttributeNames attribute>
  constexpr auto operator()() const {
    if constexpr (attribute == AttributeNames::ptr) {
      return static_cast<const ParticleBase *>(this);
    } else {
      return get<attribute>();
    }
  }

  /**
   * Getter, which returns a reference to an attribute using the corresponding attribute name (defined in
   * AttributeNames).
   * @tparam attribute Attribute name.
   * @return Reference to the requested attribute.
   */
  template <AttributeNames attribute, std::enable_if_t<attribute != AttributeNames::ptr, bool> = true>
#ifdef AUTOPAS_ENABLE_KOKKOS
  KOKKOS_INLINE_FUNCTION
#endif
  constexpr decltype(auto) getRef() {
    if constexpr (attribute == AttributeNames::id) {
      return (_id);
    } else if constexpr (attribute == AttributeNames::posX) {
      return (_r[0]);
    } else if constexpr (attribute == AttributeNames::posY) {
      return (_r[1]);
    } else if constexpr (attribute == AttributeNames::posZ) {
      return (_r[2]);
    }
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
    else if constexpr (attribute == AttributeNames::rebuildX) {
      return (_rAtRebuild[0]);
    } else if constexpr (attribute == AttributeNames::rebuildY) {
      return (_rAtRebuild[1]);
    } else if constexpr (attribute == AttributeNames::rebuildZ) {
      return (_rAtRebuild[2]);
    }
#endif
    else if constexpr (attribute == AttributeNames::velX) {
      return (_v[0]);
    } else if constexpr (attribute == AttributeNames::velY) {
      return (_v[1]);
    } else if constexpr (attribute == AttributeNames::velZ) {
      return (_v[2]);
    } else if constexpr (attribute == AttributeNames::forceX) {
      return (_f[0]);
    } else if constexpr (attribute == AttributeNames::forceY) {
      return (_f[1]);
    } else if constexpr (attribute == AttributeNames::forceZ) {
      return (_f[2]);
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      return (_ownershipState);
    } else {
      utils::ExceptionHandler::exception("ParticleBase::getRef() unknown attribute {}", attribute);
    }
  }

  /**
   * Non-const getter for the pointer of this object.
   * @tparam attribute Attribute name.
   * @return this.
   */
  template <AttributeNames attribute, std::enable_if_t<attribute == AttributeNames::ptr, bool> = true>
  constexpr typename std::tuple_element<attribute, SoAArraysType<ParticleBase>>::type::value_type get() {
    return this;
  }

  /**
   * Getter, which allows access to an attribute using the corresponding attribute name (defined in AttributeNames).
   * @tparam attribute Attribute name.
   * @return Value of the requested attribute.
   */
  template <AttributeNames attribute, std::enable_if_t<attribute != AttributeNames::ptr, bool> = true>
  constexpr typename std::tuple_element<attribute, SoAArraysType<ParticleBase>>::type::value_type get() const {
    if constexpr (attribute == AttributeNames::id) {
      return getID();
    } else if constexpr (attribute == AttributeNames::posX) {
      return getR()[0];
    } else if constexpr (attribute == AttributeNames::posY) {
      return getR()[1];
    } else if constexpr (attribute == AttributeNames::posZ) {
      return getR()[2];
    }
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
    else if constexpr (attribute == AttributeNames::rebuildX) {
      return getRAtRebuild()[0];
    } else if constexpr (attribute == AttributeNames::rebuildY) {
      return getRAtRebuild()[1];
    } else if constexpr (attribute == AttributeNames::rebuildZ) {
      return getRAtRebuild()[2];
    }
#endif
    else if constexpr (attribute == AttributeNames::velX) {
      return getV()[0];
    } else if constexpr (attribute == AttributeNames::velY) {
      return getV()[1];
    } else if constexpr (attribute == AttributeNames::velZ) {
      return getV()[2];
    } else if constexpr (attribute == AttributeNames::forceX) {
      return getF()[0];
    } else if constexpr (attribute == AttributeNames::forceY) {
      return getF()[1];
    } else if constexpr (attribute == AttributeNames::forceZ) {
      return getF()[2];
    } else if constexpr (attribute == AttributeNames::ownershipState) {
      return this->_ownershipState;
    } else {
      utils::ExceptionHandler::exception("ParticleBase::get() unknown attribute {}", attribute);
    }
  }

  /**
   * Setter, that allows seting an attribute using the corresponding attribute name (defined in AttributeNames).
   * @tparam attribute Attribute name.
   * @param value New value of the requested attribute.
   */
  template <AttributeNames attribute>
  constexpr void set(typename std::tuple_element<attribute, SoAArraysType<ParticleBase>>::type::value_type value) {
    if constexpr (attribute == AttributeNames::id) {
      setID(value);
    } else if constexpr (attribute == AttributeNames::posX) {
      _r[0] = value;
    } else if constexpr (attribute == AttributeNames::posY) {
      _r[1] = value;
    } else if constexpr (attribute == AttributeNames::posZ) {
      _r[2] = value;
    }
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
    else if constexpr (attribute == AttributeNames::rebuildX) {
      _rAtRebuild[0] = value;
    } else if constexpr (attribute == AttributeNames::rebuildY) {
      _rAtRebuild[1] = value;
    } else if constexpr (attribute == AttributeNames::rebuildZ) {
      _rAtRebuild[2] = value;
    }
#endif
    else if constexpr (attribute == AttributeNames::velX) {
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
      this->_ownershipState = value;
    } else {
      utils::ExceptionHandler::exception("ParticleBase::set() unknown attribute {}", attribute);
    }
  }

 private:
  /**
   * Marks a particle as deleted.
   * @note: This function should not be used from outside of AutoPas,
   * because the logic handler keeps track of the number of particles. Instead, use AutoPas::deleteParticle(iterator).
   * @note: From within autopas, you might want to use internal::markParticleAsDeleted(Particle &particle)
   */
  void markAsDeleted() {
    // Set ownership as dummy.
    setOwnershipState(OwnershipState::dummy);
  }

  /**
   * Function to access hidden particle.markAsDeleted() to mark it as internal.
   * @tparam T
   */
  template <class T>
  friend void internal::markParticleAsDeleted(T &);
};

/**
 * Stream operator for instances of ParticleBase class.
 * This function enables passing ParticleBase objects to an ostream via `<<`
 * @tparam Floating point type to be used for the SoAs.
 * @param os
 * @param particle
 * @return String representation.
 */
template <typename floatType, typename idType>
std::ostream &operator<<(std::ostream &os, const ParticleBase<floatType, idType> &particle) {
  using utils::ArrayUtils::operator<<;
  os << "Particle"
     << "\nID      : " << particle._id << "\nPosition: " << particle.getR() << "\nVelocity: " << particle.getV()
     << "\nForce   : " << particle.getF() << "\nOwnershipState : " << particle._ownershipState;
  // clang-format on
  return os;
}

}  // namespace autopas
