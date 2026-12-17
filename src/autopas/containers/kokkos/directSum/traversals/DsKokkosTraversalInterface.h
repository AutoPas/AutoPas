/**
 * @file DsKokkosTraversalInterface.h
 * @date 05.11.2025
 * @author Luis Gall
 */

#pragma once

#include "autopas/containers/TraversalInterface.h"
#include "autopas/containers/kokkos/KokkosTraversalInterface.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/kokkos/KokkosList.h"

namespace autopas {

/**
 * Particle-type-only anchor for DirectSum Kokkos traversals.
 * The container casts to this base to hand its particle lists to the traversal without
 * knowing the traversal's functor or execution space.
 * @tparam Particle_T
 */
template <class Particle_T>
class DsKokkosTraversalInterfaceBase {
 public:
  virtual ~DsKokkosTraversalInterfaceBase() = default;

  /**
   * Sets the list of owned particles the traversal operates on.
   * The list is referenced non-owning; the container retains ownership and outlives the traversal.
   * @param particles list of owned particles
   */
  virtual void setOwnedParticles(utils::kokkos::KokkosList<Particle_T> &particles) = 0;

  /**
   * Sets the list of halo particles the traversal operates on.
   * The list is referenced non-owning; the container retains ownership and outlives the traversal.
   * @param particles list of halo particles
   */
  virtual void setHaloParticles(utils::kokkos::KokkosList<Particle_T> &particles) = 0;
};

/**
 * Interface for DirectSum Kokkos traversals.
 * Bundles the execution space and functor of the traversal with the particle lists provided by
 * the container, so that the traversal can synchronize the functor's required attributes and
 * mark its computed attributes in initTraversal() and endTraversal().
 * @tparam Particle_T
 * @tparam ExecutionSpace_T Kokkos execution space the traversal is executed in
 * @tparam Functor_T Functor type the traversal invokes
 */
template <class Particle_T, typename ExecutionSpace_T, class Functor_T>
class DsKokkosTraversalInterface : public TraversalInterface,
                                   public DsKokkosTraversalInterfaceBase<Particle_T>,
                                   public KokkosTraversalInterface<ExecutionSpace_T, Functor_T> {
 public:
  explicit DsKokkosTraversalInterface(Functor_T &functor, DataLayoutOption dataLayout, bool newton3)
      : TraversalInterface(dataLayout, newton3), _functor(functor) {}

  void traverseParticles() final {
    this->performTraversal(*_ownedParticles, *_haloParticles);
    this->performTraversal(*_ownedParticles, *_ownedParticles);
  }

  void initTraversal() override {
    if (_ownedParticles == nullptr or _haloParticles == nullptr) {
      utils::ExceptionHandler::exception(
          "DsKokkosTraversalInterface::initTraversal(): Not all particle lists were set. Call setOwnedParticles() and "
          "setHaloParticles() before the traversal.");
    }
    this->syncNeeded(*_ownedParticles);
    this->syncNeeded(*_haloParticles);
    this->syncComputed(*_ownedParticles);
  }

  void endTraversal() override { this->modifyComputed(*_ownedParticles); }

  void setOwnedParticles(utils::kokkos::KokkosList<Particle_T> &particles) override { _ownedParticles = &particles; }

  void setHaloParticles(utils::kokkos::KokkosList<Particle_T> &particles) override { _haloParticles = &particles; }

  /**
   * Copies the list of owned particles used during the traversal into the given output list.
   * @param output list the owned particles are copied into
   */
  void retrieveOwnedParticles(utils::kokkos::KokkosList<Particle_T> &output) {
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
  virtual void performTraversal(const utils::kokkos::KokkosList<Particle_T> &listA,
                                const utils::kokkos::KokkosList<Particle_T> &listB) = 0;

  /**
   * Non-owning pointer to the list of owned particles provided by the container.
   */
  utils::kokkos::KokkosList<Particle_T> *_ownedParticles{nullptr};

  /**
   * Non-owning pointer to the list of halo particles provided by the container.
   */
  utils::kokkos::KokkosList<Particle_T> *_haloParticles{nullptr};

  Functor_T &_functor;
};

}  // namespace autopas
