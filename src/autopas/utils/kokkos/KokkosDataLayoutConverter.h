/**
 *@file KokkosDataLayoutConverter.h
 *@author Luis Gall
 *@date 13.11.2025
 */

#pragma once

#include <Kokkos_Core.hpp>

#include "KokkosSpaces.h"

namespace autopas::utils::kokkos {

class KokkosDataLayoutConverter {
 public:
  /**
   * Converts the given attributes of the particles [0, numParticles) from the input to the output layout. The
   * converted attributes have to be stored by both layouts, e.g. for an SoA side, the attributes returned by its
   * storedAttributes().
   * @tparam ExecSpace_T Execution space the conversion kernel runs in.
   * @tparam useDeviceView If true, the kernel reads and writes the device views, otherwise the host views.
   * @tparam Input_T Input layout, e.g. KokkosSoA or KokkosAoS.
   * @tparam Output_T Output layout, e.g. KokkosSoA or KokkosAoS.
   * @tparam AttributeNames_T Enum naming the attributes, usually Particle_T::AttributeNames.
   * @tparam Attributes Attribute names to convert.
   * @param srcParticles Layout to read from.
   * @param dstParticles Layout to write to.
   * @param numParticles Number of particles to convert.
   */
  template <typename ExecSpace_T, bool useDeviceView, class Input_T, class Output_T, typename AttributeNames_T,
            AttributeNames_T... Attributes>
  static void convert(Input_T &srcParticles, Output_T &dstParticles, size_t numParticles,
                      AttributeSequence<AttributeNames_T, Attributes...>) {
    Kokkos::parallel_for(
        "autopas::KokkosDataLayoutConverter::convert", Kokkos::RangePolicy<ExecSpace_T>(0, numParticles),
        KOKKOS_LAMBDA(size_t i) {
          ((dstParticles.template operator()<Attributes, useDeviceView>(i) =
                srcParticles.template operator()<Attributes, useDeviceView>(i)),
           ...);
        });
  }
};

}  // namespace autopas::utils::kokkos