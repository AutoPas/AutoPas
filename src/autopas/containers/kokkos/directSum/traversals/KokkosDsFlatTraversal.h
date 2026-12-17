/**
* @file KokkosDsFlatTraversal.h
 * @date 31. October 2025
 * @author Luis Gall
 */

#pragma once

#include "autopas/containers/kokkos/KokkosTraversalInterface.h"
#include "autopas/containers/kokkos/directSum/traversals/DsKokkosTraversalInterface.h"

namespace autopas {

template <class Particle_T, class Functor_T, typename ExecutionSpace_T>
class KokkosDsFlatTraversal : public DsKokkosTraversalInterface<Functor_T, Particle_T>, public KokkosTraversalInterface<ExecutionSpace_T> {
  public:

  explicit KokkosDsFlatTraversal(Functor_T& functor, DataLayoutOption dataLayout, bool useNewton3) : DsKokkosTraversalInterface<Functor_T, Particle_T>(functor, dataLayout, useNewton3) {}

  [[nodiscard]] TraversalOption getTraversalType() const override {
    return TraversalOption::ds_kokkos_flat;
  }

  [[nodiscard]] bool isApplicableToDomain() const override {
    return true;
  }
};

}