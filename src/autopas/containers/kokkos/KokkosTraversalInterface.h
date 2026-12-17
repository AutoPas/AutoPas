/**
 * @file KokkosTraversalInterface.h
 * @author Luis Gall
 * @date 16.12.2026
 */

#pragma once

#include <utility>

namespace autopas {

/**
 * Interface for Kokkos-based traversals.
 * Bundles the execution space a traversal runs in with the functor it invokes, so that
 * synchronization helpers can derive the required particle attributes from the functor.
 * @tparam ExecutionSpace_T Kokkos execution space the traversal is executed in
 * @tparam Functor_T Functor type the traversal invokes
 */
template <typename ExecutionSpace_T, typename Functor_T>
class KokkosTraversalInterface {
 public:
  virtual ~KokkosTraversalInterface() = default;

 protected:
  /**
   * Synchronizes all particle attributes required by the functor to the execution space of the traversal.
   * @param particles list of particles to synchronize
   */
  void syncNeeded(auto &particles) const {
    [&]<std::size_t... I>(std::index_sequence<I...>) {
      (particles.template sync<ExecutionSpace_T, Functor_T::getNeededAttr()[I]>(), ...);
    }
    (std::make_index_sequence<Functor_T::getNeededAttr().size()>{});
  }

  /**
   * Synchronizes all particle attributes computed by the functor to the execution space of the traversal.
   * This clears the modified flag of the host view of these attributes, so that marking them as modified
   * in the execution space of the traversal after the computation is accepted by Kokkos::DualView.
   * The synced values are overwritten by the traversal's computation.
   * @param particles list of particles to synchronize
   */
  void syncComputed(auto &particles) const {
    [&]<std::size_t... I>(std::index_sequence<I...>) {
      (particles.template sync<ExecutionSpace_T, Functor_T::getComputedAttr()[I]>(), ...);
    }
    (std::make_index_sequence<Functor_T::getComputedAttr().size()>{});
  }

  /**
   * Marks all particle attributes computed by the functor as modified in the execution space of the traversal.
   * @param particles list of particles whose computed attributes were modified
   */
  void modifyComputed(auto &particles) const {
    [&]<std::size_t... I>(std::index_sequence<I...>) {
      (particles.template modify<ExecutionSpace_T, Functor_T::getComputedAttr()[I]>(), ...);
    }
    (std::make_index_sequence<Functor_T::getComputedAttr().size()>{});
  }
};

}  // namespace autopas