/**
 *@file KokkosDataLayoutConverter.h
 *@author Luis Gall
 *@date 13.11.2025
 */

#pragma once

#include <Kokkos_Core.hpp>

namespace autopas::utils::kokkos {

class KokkosDataLayoutConverter {
 public:
  template <typename ExecSpace, bool useHostView, class Input, class Output, std::size_t... I>
  static void convert(Input &srcParticles, Output &dstParticles, size_t numParticles) {
    // AoS to SoA
    Kokkos::parallel_for(
        "autopas::KokkosDataLayoutConverter::convertToSoA", Kokkos::RangePolicy<ExecSpace>(0, numParticles),
        KOKKOS_LAMBDA(size_t i) {
          ((dstParticles.template operator()<I, useHostView>(i) = srcParticles.template operator()<I, useHostView>(i)),
           ...);
        });
  }
};

}  // namespace autopas::utils::kokkos