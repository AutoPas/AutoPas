/**
 * @file SoA.h
 * @authors tchipevn, seckler
 * @date 18.01.2018
 */

#pragma once

#include <algorithm>
#include <cassert>
#include <concepts>
#include <span>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/AutoPasMacros.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/SoAStorage.h"
#include "autopas/utils/SoAView.h"

namespace autopas {

/**
 * Structure of the array class.
 * @tparam SoAArraysType The SoAArrayType to be used for storage.
 */
template <class SoAArraysType>
class SoA {
 public:
  /**
   * Number of base attributes defined in SoAArraysType.
   */
  static constexpr size_t NumBaseAttrs = std::tuple_size_v<SoAArraysType>;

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
   * Copy assignment operator.
   * @param soa SoA to copy.
   * @return *this
   */
  SoA &operator=(const SoA &soa) = default;

  /**
   * Move constructor.
   * @param soa SoA to move from.
   */
  SoA(SoA &&soa) noexcept = default;

  /**
   * Move assignment operator.
   * @param soa SoA to move from.
   * @return *this
   */
  SoA &operator=(SoA &&soa) noexcept = default;

  /**
   * Resizes all base vectors and all existing extra columns to the given length.
   * @param length new length.
   */
  void resizeArrays(size_t length) {
    _size = length;
    soaStorage.apply([=](auto &list) { list.resize(length); });
    for (auto &col : _extraColumns) {
      col.resize(length);
    }
  }

  /**
   * Resizes only the arrays for the specified attributes, allocating extra columns as needed.
   * @tparam attributes Attributes to resize.
   * @param length new length.
   */
  template <size_t... attributes>
  void resizeArraysForAttributes(const size_t length) {
    _size = length;
    if constexpr (sizeof...(attributes) > 0) {
      constexpr size_t maxAttr = std::max({size_t{0}, attributes...});
      if constexpr (maxAttr >= NumBaseAttrs) {
        ensureExtraColumnCount(maxAttr - NumBaseAttrs + 1);
      }
      (resizeSingleAttributeUnchecked<attributes>(length), ...);
    }
  }

  /**
   * Pushes a given value to the desired attribute array.
   * @tparam attribute Index of array to push to.
   * @param value Value to push.
   */
  template <size_t attribute>
  void push(const double value) {
    auto &column = getOrCreateColumnVector<attribute>();
    column.push_back(value);
    _size = std::max(_size, column.size());
  }

  /**
   * Writes / updates the value of an attribute for a specific particle.
   * @tparam attribute Attribute to update.
   * @tparam ValueType type of the attribute
   * @param particleId Particle to update.
   * @param value New value.
   */
  template <size_t attribute, class ValueType>
  void write(size_t particleId, const ValueType &value) {
    if (particleId >= _size) {
      utils::ExceptionHandler::exception("SoA::write: requested particle id ({}) is out of range for SoA size ({}).",
                                         particleId, _size);
      return;
    }
    if constexpr (attribute < NumBaseAttrs) {
      auto &column = soaStorage.template get<attribute>();
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::write: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
            column.size());
        return;
      }
      column[particleId] = value;
    } else {
      constexpr size_t extraIdx = attribute - NumBaseAttrs;
      if (extraIdx >= _extraColumns.size()) {
        utils::ExceptionHandler::exception("SoA::write: requested extra column ({}) is out of range ({} allocated).",
                                           extraIdx, _extraColumns.size());
        return;
      }
      auto &column = _extraColumns[extraIdx];
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::write: requested particle id ({}) is out of range for extra column size ({}).", particleId,
            column.size());
        return;
      }
      column[particleId] = value;
    }
  }

  /**
   * Appends the other SoA buffer to this.
   * Clamps each column to other.size() and aligns destination columns to this->size() before inserting.
   * @param other Other buffer.
   */
  void append(const SoA<SoAArraysType> &other) { appendImpl(other); }

  /**
   * Appends the other SoAView buffer to this.
   * Handles partially sized columns safely by only appending columns that contain data in the view, aligning
   * destination columns to this->size() before inserting.
   * @param other Other buffer.
   */
  void append(const SoAView<SoAArraysType> &other) { appendImpl(other); }

  /**
   * Appends the specified attributes from the other SoA or SoAView buffer to this.
   * @tparam attributes Attributes to append.
   * @tparam SoASource_T SoA or SoAView type.
   * @param other Other buffer.
   */
  template <size_t... attributes, class SoASource_T>
  requires(std::same_as<SoASource_T, SoA<SoAArraysType>> or
           std::same_as<SoASource_T, SoAView<SoAArraysType>>) void append(const SoASource_T &other) {
    const size_t otherSize = other.size();
    if (otherSize > 0) {
      const size_t oldSize = _size;
      (appendSingleArray<attributes>(other, oldSize, otherSize), ...);
      _size = oldSize + otherSize;
    }
  }

  /**
   * Writes or updates values of attributes for a specific particle.
   * @tparam attributes Array of attributes to update.
   * @tparam ValueArrayType type of the array
   * @param particleId Particle to update.
   * @param values New value.
   */
  template <size_t... attributes, class ValueArrayType>
  void writeMultiple(size_t particleId, const ValueArrayType &values) {
    if (particleId >= _size) {
      utils::ExceptionHandler::exception(
          "SoA::writeMultiple: requested particle id ({}) is out of range for SoA size ({}).", particleId, _size);
      return;
    }
    write_impl<attributes...>(particleId, values);
  }

  /**
   * Specialized version to pass arrays without specifying it directly.
   * @tparam attributes
   * @tparam N
   * @param particleId
   * @param values
   */
  template <size_t... attributes, size_t N = sizeof...(attributes)>
  void writeMultiple(size_t particleId, const std::array<double, N> &values) {
    if (particleId >= _size) {
      utils::ExceptionHandler::exception(
          "SoA::writeMultiple: requested particle id ({}) is out of range for SoA size ({}).", particleId, _size);
      return;
    }
    write_impl<attributes...>(particleId, values);
  }

  /**
   * Reads from all given attribute arrays at position `particleId`.
   * @tparam attributes Attributes to read from.
   * @param particleId Position to read from.
   * @return Array of attributes ordered by given attribute order.
   */
  template <size_t... attributes>
  std::array<double, sizeof...(attributes)> readMultiple(size_t particleId) const {
    std::array<double, sizeof...(attributes)> retArray;
    if (particleId >= size()) {
      utils::ExceptionHandler::exception(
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
  template <size_t attribute>
  auto read(size_t particleId) const {
    if constexpr (attribute < NumBaseAttrs) {
      const auto &column = soaStorage.template get<attribute>();
      using ValueT = typename std::remove_cvref_t<decltype(column)>::value_type;
      if (particleId >= _size) {
        utils::ExceptionHandler::exception("SoA::read: requested particle id ({}) is out of range for SoA size ({}).",
                                           particleId, _size);
        return ValueT{};
      }
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::read: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
            column.size());
        return ValueT{};
      }
      return column[particleId];
    } else {
      constexpr size_t extraIdx = attribute - NumBaseAttrs;
      if (particleId >= _size) {
        utils::ExceptionHandler::exception("SoA::read: requested particle id ({}) is out of range for SoA size ({}).",
                                           particleId, _size);
        return 0.;
      }
      if (extraIdx >= _extraColumns.size()) {
        utils::ExceptionHandler::exception("SoA::read: requested extra column ({}) is out of range ({} allocated).",
                                           extraIdx, _extraColumns.size());
        return 0.;
      }
      const auto &column = _extraColumns[extraIdx];
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::read: requested particle id ({}) is out of range for extra column size ({}).", particleId,
            column.size());
        return 0.;
      }
      return column[particleId];
    }
  }

  /**
   * Returns a pointer to the given attribute vector.
   * Caller must ensure any extra-column attribute has been allocated.
   * @tparam attribute ID of the desired attribute.
   * @return Pointer to the beginning of the attribute vector.
   */
  template <size_t attribute>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE auto begin() {
    if constexpr (attribute < NumBaseAttrs) {
      return soaStorage.template get<attribute>().data();
    } else {
      assert(_extraColumns.size() > attribute - NumBaseAttrs);
      return _extraColumns[attribute - NumBaseAttrs].data();
    }
  }

  /**
   * Returns a const pointer to the given attribute vector.
   * Caller must ensure any extra-column attribute has been allocated.
   * @tparam attribute ID of the desired attribute.
   * @return Pointer to the beginning of the attribute vector.
   */
  template <size_t attribute>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE auto begin() const {
    if constexpr (attribute < NumBaseAttrs) {
      return soaStorage.template get<attribute>().data();
    } else {
      assert(_extraColumns.size() > attribute - NumBaseAttrs);
      return _extraColumns[attribute - NumBaseAttrs].data();
    }
  }

  /**
   * Returns a pointer to the given extra column vector.
   * Caller must ensure the extra column has been allocated.
   * @tparam extraIndex 0-based index of the extra column.
   * @return Pointer to the beginning of the extra column vector.
   */
  template <size_t extraIndex>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE double *extraBegin() {
    return begin<NumBaseAttrs + extraIndex>();
  }

  /**
   * Returns a const pointer to the given extra column vector.
   * Caller must ensure the extra column has been allocated.
   * @tparam extraIndex 0-based index of the extra column.
   * @return Const pointer to the beginning of the extra column vector.
   */
  template <size_t extraIndex>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE const double *extraBegin() const {
    return begin<NumBaseAttrs + extraIndex>();
  }

  /**
   * Returns the number of valid elements for the given attribute (clamped to size()).
   * @tparam attribute ID of the desired attribute.
   * @return Number of valid elements in the attribute's array.
   */
  template <size_t attribute>
  [[nodiscard]] size_t size() const {
    if constexpr (attribute < NumBaseAttrs) {
      return std::min(soaStorage.template get<attribute>().size(), _size);
    } else {
      if (_extraColumns.size() <= attribute - NumBaseAttrs) {
        return 0;
      }
      return std::min(_extraColumns[attribute - NumBaseAttrs].size(), _size);
    }
  }

  /**
   * Returns the number of particles.
   * @return Number of particles.
   */
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE size_t size() const { return _size; }

  /**
   * Returns the number of dynamically allocated extra columns.
   * @return Number of extra columns.
   */
  [[nodiscard]] size_t numExtraColumns() const { return _extraColumns.size(); }

  /**
   * Returns a const span over the valid elements of the given extra column (clamped to size()).
   * @param col Index of the extra column (0-based).
   * @return Span of elements, or an empty span if col is out of range.
   */
  [[nodiscard]] std::span<const double> extraColumn(size_t col) const {
    if (col < _extraColumns.size()) {
      const auto &column = _extraColumns[col];
      return {column.data(), std::min(column.size(), _size)};
    }
    return {};
  }

  /**
   * delete all particles in the soa
   */
  void clear() {
    _size = 0;
    soaStorage.apply([](auto &list) { list.clear(); });
    for (auto &col : _extraColumns) {
      col.clear();
    }
  }

  /**
   * swap the position of two particles in the soa
   * @param a position of the first particle
   * @param b position of the second particle
   */
  void swap(size_t a, size_t b) {
    assert(a < _size and b < _size);
    soaStorage.apply([=](auto &list) {
      if (a < list.size() and b < list.size()) {
        std::swap(list[a], list[b]);
      }
    });
    for (auto &col : _extraColumns) {
      if (a < col.size() and b < col.size()) {
        std::swap(col[a], col[b]);
      }
    }
  }

  /**
   * Delete the last particle in the SoA.
   */
  void pop_back() {
    if (_size == 0) {
      return;
    }
    --_size;
    soaStorage.apply([newSize = _size](auto &list) {
      if (list.size() > newSize) {
        list.resize(newSize);
      }
    });
    for (auto &col : _extraColumns) {
      if (col.size() > _size) {
        col.resize(_size);
      }
    }
  }

  /**
   * Constructs a SoAView for the whole SoA and returns it.
   * @return the constructed SoAView on the whole SoA.
   */
  AUTOPAS_ALWAYS_INLINE SoAView<SoAArraysType> constructView() { return SoAView<SoAArraysType>{this}; }

  /**
   * Constructs a view that starts at \p startIndex (inclusive) and ends at \p endIndex (exclusive).
   *
   * \p startIndex and \p endIndex have to be between 0 (inclusive) and `this->size()` (inclusive). \p
   * endIndex has to be greater or equal to \p startIndex.
   * @param startIndex The index of the first entry to view.
   * @param endIndex The index of the entry after the last entry to view.
   * @return the constructed SoAView from \p startIndex (inclusive) to \p endIndex (exclusive).
   */
  AUTOPAS_ALWAYS_INLINE SoAView<SoAArraysType> constructView(size_t startIndex, size_t endIndex) {
    return {this, startIndex, endIndex};
  }

 private:
  // actual implementation of read
  template <size_t attribute, size_t... attributes, class ValueArrayType>
  void read_impl(size_t particleId, ValueArrayType &values, int _current = 0) const {
    if constexpr (attribute < NumBaseAttrs) {
      const auto &column = soaStorage.template get<attribute>();
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::readMultiple: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
            column.size());
        return;
      }
      values[_current] = column[particleId];
    } else {
      constexpr size_t extraIdx = attribute - NumBaseAttrs;
      if (extraIdx >= _extraColumns.size()) {
        utils::ExceptionHandler::exception(
            "SoA::readMultiple: requested extra column ({}) is out of range ({} allocated).", extraIdx,
            _extraColumns.size());
        return;
      }
      const auto &column = _extraColumns[extraIdx];
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::readMultiple: requested particle id ({}) is out of range for extra column size ({}).", particleId,
            column.size());
        return;
      }
      values[_current] = column[particleId];
    }
    read_impl<attributes...>(particleId, values, _current + 1);
  }

  // stop of recursive read call
  template <class ValueArrayType>
  void read_impl(size_t particleId, ValueArrayType &values, int _current = 0) const {}

  // actual implementation of the write function.
  // uses a recursive call.
  template <size_t attribute, size_t... attributes, class ValueArrayType>
  void write_impl(size_t particleId, const ValueArrayType &values, int _current = 0) {
    if constexpr (attribute < NumBaseAttrs) {
      auto &column = soaStorage.template get<attribute>();
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::writeMultiple: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
            column.size());
        return;
      }
      column[particleId] = values[_current];
    } else {
      constexpr size_t extraIdx = attribute - NumBaseAttrs;
      if (extraIdx >= _extraColumns.size()) {
        utils::ExceptionHandler::exception(
            "SoA::writeMultiple: requested extra column ({}) is out of range ({} allocated).", extraIdx,
            _extraColumns.size());
        return;
      }
      auto &column = _extraColumns[extraIdx];
      if (particleId >= column.size()) {
        utils::ExceptionHandler::exception(
            "SoA::writeMultiple: requested particle id ({}) is out of range for extra column size ({}).", particleId,
            column.size());
        return;
      }
      column[particleId] = values[_current];
    }
    write_impl<attributes...>(particleId, values, _current + 1);
  }

  // Stop of the recursive write_impl call
  template <class ValueArrayType>
  void write_impl(size_t particleId, const ValueArrayType &values, int _current = 0) {}

  // ensures _extraColumns holds at least minColumns vectors
  void ensureExtraColumnCount(const size_t minColumns) {
    if (_extraColumns.size() < minColumns) {
      _extraColumns.resize(minColumns);
    }
  }

  // returns reference to the vector backing attribute, allocating extra columns if needed
  template <size_t attribute>
  auto &getOrCreateColumnVector() {
    if constexpr (attribute < NumBaseAttrs) {
      return soaStorage.template get<attribute>();
    } else {
      ensureExtraColumnCount(attribute - NumBaseAttrs + 1);
      return _extraColumns[attribute - NumBaseAttrs];
    }
  }

  // resizes a single attribute array, assuming any required extra column already exists
  template <size_t attribute>
  void resizeSingleAttributeUnchecked(size_t length) {
    if constexpr (attribute < NumBaseAttrs) {
      soaStorage.template get<attribute>().resize(length);
    } else {
      assert(_extraColumns.size() > attribute - NumBaseAttrs);
      _extraColumns[attribute - NumBaseAttrs].resize(length);
    }
  }

  // internal begin accessor matching SoAView::rawBegin for uniform use in appendSingleArray
  template <size_t attribute>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE auto rawBegin() const {
    return begin<attribute>();
  }

  [[nodiscard]] bool isAliasing(const SoA<SoAArraysType> &other) const { return &other == this; }

  [[nodiscard]] bool isAliasing(const SoAView<SoAArraysType> &other) const { return other._soa == this; }

  [[nodiscard]] static size_t sourceStartIndex(const SoA<SoAArraysType> & /*other*/) { return 0; }

  [[nodiscard]] static size_t sourceStartIndex(const SoAView<SoAArraysType> &other) { return other._startIndex; }

  // aligns dst to oldSize and appends count elements from srcBegin (or from dst + selfStartIndex when self-aliasing)
  template <class Vec_T, class Elem_T>
  static void appendVectorRange(Vec_T &dst, const Elem_T *srcBegin, size_t selfStartIndex, size_t count, size_t oldSize,
                                bool selfAlias) {
    if (dst.size() != oldSize) {
      dst.resize(oldSize);
    }
    if (selfAlias) [[unlikely]] {
      dst.resize(oldSize + count);
      std::copy_n(dst.data() + selfStartIndex, count, dst.data() + oldSize);
    } else {
      dst.insert(dst.end(), srcBegin, srcBegin + count);
    }
  }

  // helper function to append a single array from a SoA or SoAView
  template <size_t attribute, class SoASource_T>
  void appendSingleArray(const SoASource_T &other, size_t oldSize, size_t otherSize) {
    const size_t count = std::min(other.template size<attribute>(), otherSize);
    if (count == 0) {
      return;
    }
    auto &currentVector = getOrCreateColumnVector<attribute>();
    appendVectorRange(currentVector, other.template rawBegin<attribute>(), sourceStartIndex(other), count, oldSize,
                      isAliasing(other));
  }

  // appends all base and extra columns from a SoA or SoAView
  template <class SoASource_T>
  void appendImpl(const SoASource_T &other) {
    const size_t otherSize = other.size();
    if (otherSize > 0) {
      const size_t oldSize = _size;
      append_impl(other, oldSize, otherSize, std::make_index_sequence<NumBaseAttrs>{});
      const size_t numExtra = other.numExtraColumns();
      ensureExtraColumnCount(numExtra);
      const bool selfAlias = isAliasing(other);
      const size_t selfStart = sourceStartIndex(other);
      for (size_t col = 0; col < numExtra; ++col) {
        if (const auto otherCol = other.extraColumn(col); not otherCol.empty()) {
          appendVectorRange(_extraColumns[col], otherCol.data(), selfStart, otherCol.size(), oldSize, selfAlias);
        }
      }
      _size = oldSize + otherSize;
    }
  }

  // actual implementation of append for base attributes from a SoA or SoAView
  template <class SoASource_T, size_t... Is>
  void append_impl(const SoASource_T &other, size_t oldSize, size_t otherSize, std::index_sequence<Is...>) {
    (appendSingleArray<Is>(other, oldSize, otherSize), ...);
  }

  // ------------- members ---------------

  // storage container for base SoA's
  utils::SoAStorage<SoAArraysType> soaStorage;

  // storage container for dynamically allocated extra double columns
  std::vector<std::vector<double, AlignedAllocator<double>>> _extraColumns;

  // tracked size of the SoA
  size_t _size{0};
};
}  // namespace autopas
