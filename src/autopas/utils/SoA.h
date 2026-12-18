/**
 * @file SoA.h
 * @authors tchipevn, seckler
 * @date 18.01.2018
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <initializer_list>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/SoAStorage.h"
#include "autopas/utils/SoAType.h"
#include "autopas/utils/SoAView.h"
#include "hwy/highway.h"

namespace autopas {

/**
 * Structure of arrays with independent logical attribute lengths. Each attribute owns
 * value-initialized padding for both cache-line blocks and full 64-bit SIMD vectors.
 * Raw pointers may access padding only after checking SoAView::hasPaddedTail().
 * @tparam SoAArraysType The SoAArrayType to be used for storage.
 */
template <class SoAArraysType>
class SoA {
 public:
  /**
   * Default constructor.
   */
  SoA() = default;

  /**
   * Copy constructor.
   * @param soa SoA to copy.
   */
  SoA(const SoA &soa) = default;

  /**
   * Resizes all Vectors to the given length.
   * @param length new length.
   */
  void resizeArrays(size_t length) {
    forEachAttribute([&](auto index) { resizeAttribute<index.value>(length); });
  }

  /**
   * Pushes a given value to the desired attribute array.
   * @tparam attribute Index of array to push to.
   * @param value Value to push.
   */
  template <std::size_t attribute>
  void push(const double value) {
    const auto index = _lengths[attribute];
    resizeAttribute<attribute>(index + 1);
    begin<attribute>()[index] = value;
  }

  /**
   * Writes / updates the value of an attribute for a specific particle.
   * @tparam attribute Attribute to update.
   * @tparam ValueType type of the attribute
   * @param particleId Particle to update.
   * @param value New value.
   */
  template <int attribute, class ValueType>
  void write(size_t particleId, const ValueType &value) {
    checkIndex<attribute>(particleId);
    begin<attribute>()[particleId] = value;
  }

  /**
   * Appends the other SoA buffer to this.
   * @param other Other buffer.
   */
  void append(const SoA<SoAArraysType> &other) {
    if (other.size() > 0) {
      append_impl(other, std::make_index_sequence<std::tuple_size<SoAArraysType>::value>{});
    }
  }

  /**
   * Appends the other SoA buffer to this.
   * @param other Other buffer.
   */
  void append(const SoAView<SoAArraysType> &other) {
    if (other.size() > 0) {
      append_impl(other, std::make_index_sequence<std::tuple_size<SoAArraysType>::value>{});
    }
  }

  /**
   * Appends the specified attributes from the other SoA buffer to this.
   * @tparam attributes Attributes to append.
   * @param other Other buffer.
   */
  template <int... attributes>
  void append(const SoA<SoAArraysType> &other) {
    if (other.size() > 0) {
      const auto newSize = size() + other.size();
      append_impl(other, std::index_sequence<attributes...>{});
      resizeArrays(newSize);
    }
  }

  /**
   * Writes or updates values of attributes for a specific particle.
   * @tparam attributes Array of attributes to update.
   * @tparam ValueArrayType type of the array
   * @param particleId Particle to update.
   * @param values New value.
   */
  template <int... attributes, class ValueArrayType>
  void writeMultiple(size_t particleId, const ValueArrayType &values) {
    write_impl<attributes...>(particleId, values);
  }

  /**
   * Specialized version to pass arrays without specifying it directly.
   * @tparam attributes
   * @tparam N
   * @param particleId
   * @param values
   */
  template <int... attributes, size_t N = sizeof...(attributes)>
  inline void writeMultiple(size_t particleId, const std::array<double, N> &values) {
    write_impl<attributes...>(particleId, values);
  }

  /**
   * Reads from all given attribute arrays at position `particleId`.
   * @tparam ArrayLength length of the returned array. Should be equal
   * attributes.size().
   * @tparam attributes Attributes to read from.
   * @param particleId Position to read from.
   * @return Array of attributes ordered by given attribute order.
   */
  template <int... attributes>
  std::array<double, sizeof...(attributes)> readMultiple(size_t particleId) const {
    std::array<double, sizeof...(attributes)> retArray;
    if (particleId >= size()) {
      autopas::utils::ExceptionHandler::exception(
          "SoA::read: requested particle id ({}) is bigger than number of particles ({})", particleId, size());
      return retArray;
    }
    read_impl<attributes...>(particleId, retArray);
    return retArray;
  }

  /**
   * Reads the value of a given attribute of a given particle.
   * @tparam attribute Attribute to read from.
   * @param particleId Position to read from.
   * @return Attribute value.
   */
  template <std::size_t attribute>
  auto read(size_t particleId) const {
    checkIndex<attribute>(particleId);
    return begin<attribute>()[particleId];
  }

  /**
   * Returns a pointer to the given attribute vector.
   * @tparam attribute ID of the desired attribute.
   * @return Pointer to the beginning of the attribute vector
   */
  template <std::size_t attribute>
  auto begin() {
    return soaStorage.template get<attribute>().data();
  }

  /**
   * Returns a const pointer to the given attribute vector.
   * @tparam attribute ID of the desired attribute.
   * @return Pointer to the beginning of the attribute vector
   */
  template <std::size_t attribute>
  auto begin() const {
    return soaStorage.template get<attribute>().data();
  }

  /**
   * Returns the number of particles.
   *
   * Since not necessarily all arrays are filled the length of the longest array is returned.
   *
   * @return Number of particles.
   */
  inline size_t size() const {
    if constexpr (std::tuple_size_v<SoAArraysType> == 0) return 0;
    return *std::max_element(_lengths.begin(), _lengths.end());
  }

  /**
   * delete all particles in the soa
   */
  void clear() { resizeArrays(0); }

  /**
   * swap the position of two particles in the soa
   * @param a position of the first particle
   * @param b position of the second particle
   */
  void swap(std::size_t a, std::size_t b) {
    // A logical particle must exist in every column being swapped.
    for (const auto length : _lengths) {
      if (a >= length or b >= length) throw std::out_of_range("SoA swap exceeds logical attribute size");
    }
    soaStorage.apply([=](auto &list) { std::swap(list[a], list[b]); });
  }

  /**
   * Delete the last particle in the SoA.
   */
  void pop_back() {
    forEachAttribute([&](auto index) {
      const auto length = _lengths[index];
      if (length > 0) resizeAttribute<index.value>(length - 1);
    });
  }

  /**
   * Constructs a SoAView for the whole SoA and returns it.
   * @return the constructed SoAView on the whole SoA.
   */
  SoAView<SoAArraysType> constructView() { return {this, 0, size()}; }

  /**
   * Constructs a view that starts at \p startIndex (inclusive) and ends at \p endIndex (exclusive).
   *
   * \p startIndex and \p endIndex have to be between 0 (inclusive) and `this->size()` (inclusive). \p
   * endIndex has to be greater or equal to \p startIndex.
   * @param startIndex The index of the first entry to view.
   * @param endIndex The index of the entry after the last entry to view.
   * @return the constructed SoAView from \p startIndex (inclusive) to \p endIndex (exclusive).
   */
  SoAView<SoAArraysType> constructView(size_t startIndex, size_t endIndex) { return {this, startIndex, endIndex}; }

 private:
  // actual implementation of read
  template <int attribute, int... attributes, class ValueArrayType>
  void read_impl(size_t particleId, ValueArrayType &values, int _current = 0) const {
    values[_current] = read<attribute>(particleId);
    read_impl<attributes...>(particleId, values, _current + 1);
  }

  // stop of recursive read call
  template <class ValueArrayType>
  void read_impl(size_t particleId, ValueArrayType &values, int _current = 0) const {}

  // actual implementation of the write function.
  // uses a recursive call.
  template <int attribute, int... attributes, class ValueArrayType>
  void write_impl(size_t particleId, const ValueArrayType &values, int _current = 0) {
    write<attribute>(particleId, values[_current]);
    write_impl<attributes...>(particleId, values, _current + 1);
  }

  // Stop of the recursive write_impl call
  template <class ValueArrayType>
  void write_impl(size_t particleId, const ValueArrayType &values, int _current = 0) {}

  template <size_t attribute>
  void checkIndex(size_t index) const {
    if (index >= _lengths[attribute]) throw std::out_of_range("SoA attribute index out of range");
  }

  template <size_t attribute>
  void resizeAttribute(size_t length) {
    auto &data = soaStorage.template get<attribute>();
    using T = typename std::tuple_element_t<attribute, SoAArraysType>::value_type;
    const auto oldLength = _lengths[attribute];
    if (length == oldLength) return;
    constexpr size_t block = std::max<size_t>(1, DEFAULT_CACHE_LINE_SIZE / sizeof(T));
    size_t extra = (block - length % block) % block;
#if HWY_HAVE_SCALABLE
    // All attributes accessed together need the same number of particle lanes. Round independently
    // because a scalable vector need not be a multiple or divisor of a cache line.
    const size_t lanes = hwy::HWY_NAMESPACE::Lanes(hwy::HWY_NAMESPACE::ScalableTag<int64_t>{});
    extra = std::max(extra, (lanes - length % lanes) % lanes);
#endif
    if (length > data.max_size() - extra) throw std::length_error("SoA attribute too large");
    const auto oldStorageSize = data.size();
    data.resize(length + extra);
    // Discard removed particles and clear any former writable padding that becomes logical.
    if (length < oldLength) {
      std::fill(data.begin() + length, data.end(), T{});
    } else {
      std::fill(data.begin() + oldLength, data.begin() + std::min(length, oldStorageSize), T{});
    }
    _lengths[attribute] = length;
  }

  template <class F>
  static void forEachAttribute(F f) {
    [&]<size_t... I>(std::index_sequence<I...>) { (f(std::integral_constant<size_t, I>{}), ...); }
    (std::make_index_sequence<std::tuple_size_v<SoAArraysType>>{});
  }

  template <size_t attribute>
  void appendRange(const SoA &source, size_t start, size_t count) {
    if (count == 0) return;
    if (start > source._lengths[attribute] or count > source._lengths[attribute] - start)
      throw std::out_of_range("SoA view exceeds logical attribute size");
    const size_t offset = _lengths[attribute];
    if (count > soaStorage.template get<attribute>().max_size() - offset)
      throw std::length_error("SoA attribute too large");
    resizeAttribute<attribute>(offset + count);
    // Resolve the source pointer after resizing: the source may refer to this SoA.
    std::copy_n(source.template begin<attribute>() + start, count, begin<attribute>() + offset);
  }

  template <std::size_t... Is>
  void append_impl(const SoA &source, std::index_sequence<Is...>) {
    (appendRange<Is>(source, 0, source._lengths[Is]), ...);
  }

  template <std::size_t... Is>
  void append_impl(const SoAView<SoAArraysType> &view, std::index_sequence<Is...>) {
    // Before changing the target, perform a preliminary check of the sparse columns.
    if (((view._endIndex > view._soa->_lengths[Is]) or ...))
      throw std::out_of_range("SoA view exceeds logical attribute size");
    (appendRange<Is>(*view._soa, view._startIndex, view.size()), ...);
  }

  friend class SoAView<SoAArraysType>;
  std::array<size_t, std::tuple_size_v<SoAArraysType>> _lengths{};

  // ------------- members ---------------

  // storage container for the SoA's
  utils::SoAStorage<SoAArraysType> soaStorage;
};
}  // namespace autopas
