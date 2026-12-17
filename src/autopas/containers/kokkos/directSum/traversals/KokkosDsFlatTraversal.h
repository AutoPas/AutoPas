/**
 * @file KokkosDsFlatTraversal.h
 * @date 31. October 2025
 * @author Luis Gall
 */

#pragma once

#include "autopas/containers/kokkos/directSum/traversals/DsKokkosTraversalInterface.h"

namespace autopas {

template <class Particle_T, class Functor_T, typename ExecutionSpace_T>
class KokkosDsFlatTraversal : public DsKokkosTraversalInterface<Particle_T, ExecutionSpace_T, Functor_T> {
 public:
  explicit KokkosDsFlatTraversal(Functor_T &functor, DataLayoutOption dataLayout, bool useNewton3)
      : DsKokkosTraversalInterface<Particle_T, ExecutionSpace_T, Functor_T>(functor, dataLayout, useNewton3) {}

  [[nodiscard]] TraversalOption getTraversalType() const override { return TraversalOption::ds_kokkos_flat; }

  [[nodiscard]] bool isApplicableToDomain() const override { return true; }

 protected:
  void performTraversal(const utils::kokkos::KokkosList<Particle_T> &listA,
                        const utils::kokkos::KokkosList<Particle_T> &listB) override {
    // TODO: implement
  }
};

}  // namespace autopas