/**
* @file DsKokkosTraversalInterface.h
* @date 05.11.2025
* @author Luis Gall
*/

#pragma once

#include <Kokkos_Core.hpp>

#include "autopas/containers/TraversalInterface.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/kokkos/KokkosList.h"

namespace autopas {

template <class Functor_T, class Particle_T>
class DsKokkosTraversalInterface : public TraversalInterface {
public:
  explicit DsKokkosTraversalInterface(Functor_T& functor, DataLayoutOption dataLayout, bool newton3)
      : TraversalInterface(dataLayout, newton3), _functor(functor) {}

  void traverseParticles() override {
    // TODO: implement
  }

  void initTraversal() override {
    // TODO: implement
  }

  void endTraversal() override {
    // TODO: implement
  }

  /**
   * Sets the list of owned particles the traversal operates on.
   * The list is referenced non-owning; the container retains ownership and outlives the traversal.
   * @param particles list of owned particles
   */
  void setOwnedParticles(utils::kokkos::KokkosList<Particle_T>& particles) { _ownedParticles = &particles; }

  /**
   * Sets the list of halo particles the traversal operates on.
   * The list is referenced non-owning; the container retains ownership and outlives the traversal.
   * @param particles list of halo particles
   */
  void setHaloParticles(utils::kokkos::KokkosList<Particle_T>& particles) { _haloParticles = &particles; }

  /**
   * Copies the list of owned particles used during the traversal into the given output list.
   * @param output list the owned particles are copied into
   */
  void retrieveOwnedParticles(utils::kokkos::KokkosList<Particle_T>& output) {
    if (_ownedParticles == nullptr) {
      utils::ExceptionHandler::exception(
          "DsKokkosTraversalInterface::retrieveOwnedParticles(): No owned particles were set. Call setOwnedParticles() "
          "before the traversal.");
    }
    output = *_ownedParticles;
  }

  /**
   * Returns whether a list of owned particles has been set.
   * @return true if a list of owned particles has been set
   */
  [[nodiscard]] bool hasOwnedParticles() const { return _ownedParticles != nullptr; }

  /**
   * Returns whether a list of halo particles has been set.
   * @return true if a list of halo particles has been set
   */
  [[nodiscard]] bool hasHaloParticles() const { return _haloParticles != nullptr; }

protected:
  Functor_T& _functor;

  /**
  * Non-owning pointer to the list of owned particles provided by the container.
   */
  utils::kokkos::KokkosList<Particle_T>* _ownedParticles{nullptr};

  /**
   * Non-owning pointer to the list of halo particles provided by the container.
   */
  utils::kokkos::KokkosList<Particle_T>* _haloParticles{nullptr};
};

}  // namespace autopas
