/**
 * @file SoAView.h
 * @authors humig
 * @date 07.07.2019
 */

#pragma once

#include "autopas/utils/ExceptionHandler.h"

namespace autopas {

template <class SoAArraysType>
class SoA;

/**
 * View on a fixed part of a SoA between a start index and an end index.
 *
 * It is the user`s responsibility to ensure that modifications to the underlying SoA don't let the start index get
 * bigger than the highest index in the SoA, or the end index higher than the number of entries in the SoA.
 *
 * @tparam SoAArraysType The SoAArrayType of the SoA.
 */
template <class SoAArraysType>
class SoAView {
 public:
  /**
   * Default constructor of SoAView to allow storing it in containers.
   */
  SoAView() : _soa(nullptr), _startIndex(0), _endIndex(0) {}

  /**
   * Constructs a view on \p soa that starts at \p startIndex (inclusive) and ends at \p endIndex (exclusive).
   *
   * \p startIndex and \p endIndex have to be between 0 (inclusive) and `soa->size()` (inclusive). \p
   * endIndex has to be greater or equal to \p startIndex.
   * @param soa The SoA to view.
   * @param startIndex The index of the first entry to view of the SoA.
   * @param endIndex The index of the entry after the last entry to view of the SoA.
   */
  SoAView(SoA<SoAArraysType> *soa, size_t startIndex, size_t endIndex)
      : _soa(soa), _startIndex(startIndex), _endIndex(endIndex) {
    if (not(soa->size() >= endIndex and endIndex >= startIndex)) /* @todo C++20 [[unlikely]] */ {
      utils::ExceptionHandler::exception("SoAView: Trying to view particles outside of the SoA.");
    }
  }

  /**
   * Constructs a SoAView on the whole content of \p soa.
   * @param soa The SoA to view.
   */
  explicit SoAView(SoA<SoAArraysType> *soa) : _soa(soa), _startIndex(0), _endIndex(soa->size()) {}

  /**
   * Implicit constructor that converts a SoA to SoAView.
   * @param soa The SoA to view.
   */
  SoAView(SoA<SoAArraysType> &soa) : _soa(&soa), _startIndex(0), _endIndex(soa.size()) {}

  /**
   * Returns a pointer to the given attribute vector.
   * @tparam attribute ID of the desired attribute.
   * @return Pointer to the beginning of the attribute vector
   */
  template <size_t attribute>
  [[nodiscard]] auto begin() {
    return _soa->template begin<attribute>() + _startIndex;
  }

  /**
   * Returns a pointer to the given attribute vector const.
   * @tparam attribute ID of the desired attribute.
   * @return Pointer to the beginning of the attribute vector const
   */
  template <size_t attribute>
  [[nodiscard]] auto begin() const {
    return _soa->template begin<attribute>() + _startIndex;
  }

  /**
   * Returns the number of particles in the view.
   *
   * @return Number of particles.
   */
  [[nodiscard]] size_t size() const { return _endIndex - _startIndex; }

  /**
   * Returns whether the memory for the given attribute at the view's begin
   * is aligned.
   * @param alignment The alignment to check.
   * @return whether the memory at the view's begin is aligned.
   */
  template <size_t attribute>
  [[nodiscard]] bool isAligned(std::size_t alignment) const {
    if (alignment == 0) return false;
    const auto ptr = begin<attribute>();
    const auto addr = reinterpret_cast<std::uintptr_t>(ptr);
    return (addr % alignment) == 0;
  }

  /**
   * Whether all selected attributes allow full blocks of the requested lane count.
   * Any excess lanes must be constructed padding after the logical end of each
   * attribute. Interior views can use this path only if their size is a multiple of lanes.
   * Alignment must be checked separately. Recheck after modifying the underlying SoA.
   * @param lanes Number of elements per SIMD block.
   * @return True if all selected attributes cover the view rounded up to full blocks.
   */
  template <size_t... attributes>
  [[nodiscard]] bool hasPaddedTail(size_t lanes) const {
    if (_soa == nullptr or lanes == 0) return false;
    const size_t extra = (lanes - size() % lanes) % lanes;
    if (extra == 0) return ((_endIndex <= _soa->_lengths[attributes]) and ...);
    if (_endIndex != _soa->size()) return false;
    return (((_endIndex == _soa->_lengths[attributes]) and
             (extra <= _soa->soaStorage.template get<attributes>().size() - _endIndex)) and
            ...);
  }

 private:
  friend class SoA<SoAArraysType>;
  /**
   * The underlying SoA.
   */
  SoA<SoAArraysType> *_soa;

  /**
   * The start index of the view in the SoA. (Inclusive)
   */
  size_t _startIndex;

  /**
   * The end index of the view in the SoA. (Exclusive)
   */
  size_t _endIndex;
};

}  // namespace autopas
