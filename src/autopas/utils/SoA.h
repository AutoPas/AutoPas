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
#include <utility>
#include <vector>

#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/AutoPasMacros.h"
#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/ExtraSoAColumn.h"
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
   * Resizes only the base attribute arrays for the specified attributes.
   * @tparam attributes Base attributes to resize (must be < NumBaseAttrs).
   * @param length new length.
   */
  template <size_t... attributes>
  void resizeArraysForAttributes(const size_t length) {
    static_assert(((attributes < NumBaseAttrs) and ...),
                  "SoA::resizeArraysForAttributes only accepts base attributes; use resizeExtraColumn<T>() or "
                  "resizeExtraColumns<Ts...>() for extra columns.");
    _size = length;
    (soaStorage.template get<attributes>().resize(length), ...);
  }

  /**
   * Resizes a single functor-specific extra column (0-based), binding or rebinding it to element type T.
   * @tparam T Element type of the extra column.
   * @param col 0-based index of the extra column.
   * @param length new length.
   */
  template <typename T>
  void resizeExtraColumn(size_t col, const size_t length) {
    _size = length;
    ensureExtraColumnCount(col + 1);
    _extraColumns[col].template resize<T>(length);
  }

  /**
   * Resizes extra columns 0..sizeof...(Ts)-1 with their corresponding element types Ts...
   * @tparam Ts Element types for extra columns 0, 1, ...
   * @param length new length.
   */
  template <typename... Ts>
  void resizeExtraColumns(const size_t length) {
    _size = length;
    if constexpr (sizeof...(Ts) > 0) {
      ensureExtraColumnCount(sizeof...(Ts));
      resizeExtraColumnsImpl<Ts...>(length, std::index_sequence_for<Ts...>{});
    }
  }

  /**
   * Pushes a given value to the desired base attribute array.
   * @tparam attribute Index of base array to push to.
   * @param value Value to push.
   */
  template <size_t attribute>
  void push(const double value) {
    static_assert(attribute < NumBaseAttrs, "Use extraPush<T>(col, value) for extra columns.");
    auto &column = soaStorage.template get<attribute>();
    column.push_back(value);
    _size = std::max(_size, column.size());
  }

  /**
   * Pushes a given value of type T to the specified extra column (0-based).
   * @tparam T Element type of the extra column.
   * @param col 0-based index of the extra column.
   * @param value Value to push.
   */
  template <typename T>
  void extraPush(size_t col, const T &value) {
    ensureExtraColumnCount(col + 1);
    const size_t newColSize = _extraColumns[col].template push<T>(value);
    _size = std::max(_size, newColSize);
  }

  /**
   * Writes / updates the value of a base attribute for a specific particle.
   * @tparam attribute Base attribute to update.
   * @tparam ValueType type of the attribute
   * @param particleId Particle to update.
   * @param value New value.
   */
  template <size_t attribute, class ValueType>
  void write(size_t particleId, const ValueType &value) {
    static_assert(attribute < NumBaseAttrs, "Use extraWrite<T>(col, particleId, value) for extra columns.");
    if (particleId >= _size) {
      utils::ExceptionHandler::exception("SoA::write: requested particle id ({}) is out of range for SoA size ({}).",
                                         particleId, _size);
      return;
    }
    auto &column = soaStorage.template get<attribute>();
    if (particleId >= column.size()) {
      utils::ExceptionHandler::exception(
          "SoA::write: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
          column.size());
      return;
    }
    column[particleId] = value;
  }

  /**
   * Writes / updates the value of an extra column (0-based) for a specific particle.
   * @tparam T Element type of the extra column.
   * @param col 0-based index of the extra column.
   * @param particleId Particle to update.
   * @param value New value.
   */
  template <typename T>
  void extraWrite(size_t col, size_t particleId, const T &value) {
    if (particleId >= _size) {
      utils::ExceptionHandler::exception(
          "SoA::extraWrite: requested particle id ({}) is out of range for SoA size ({}).", particleId, _size);
      return;
    }
    if (col >= _extraColumns.size()) {
      utils::ExceptionHandler::exception("SoA::extraWrite: requested extra column ({}) is out of range ({} allocated).",
                                         col, _extraColumns.size());
      return;
    }
    _extraColumns[col].template write<T>(particleId, value);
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
   * Reads the value of a given base attribute of a given particle.
   * @tparam attribute Base attribute to read from.
   * @param particleId Position to read from.
   * @return Attribute value.
   */
  template <size_t attribute>
  auto read(size_t particleId) const {
    static_assert(attribute < NumBaseAttrs, "Use extraRead<T>(col, particleId) for extra columns.");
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
  }

  /**
   * Reads the value of an extra column (0-based) for a specific particle.
   * @tparam T Element type of the extra column.
   * @param col 0-based index of the extra column.
   * @param particleId Position to read from.
   * @return Extra column value.
   */
  template <typename T>
  [[nodiscard]] T extraRead(size_t col, size_t particleId) const {
    if (particleId >= _size) {
      utils::ExceptionHandler::exception(
          "SoA::extraRead: requested particle id ({}) is out of range for SoA size ({}).", particleId, _size);
      return T{};
    }
    if (col >= _extraColumns.size()) {
      utils::ExceptionHandler::exception("SoA::extraRead: requested extra column ({}) is out of range ({} allocated).",
                                         col, _extraColumns.size());
      return T{};
    }
    return _extraColumns[col].template read<T>(particleId);
  }

  /**
   * Returns a pointer to the given base attribute vector.
   * @tparam attribute ID of the desired base attribute (must be < NumBaseAttrs).
   * @return Pointer to the beginning of the attribute vector.
   */
  template <size_t attribute>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE auto begin() {
    static_assert(attribute < NumBaseAttrs, "Use extraBegin<T, extraIndex>() for extra columns.");
    return soaStorage.template get<attribute>().data();
  }

  /**
   * Returns a const pointer to the given base attribute vector.
   * @tparam attribute ID of the desired base attribute (must be < NumBaseAttrs).
   * @return Pointer to the beginning of the attribute vector.
   */
  template <size_t attribute>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE auto begin() const {
    static_assert(attribute < NumBaseAttrs, "Use extraBegin<T, extraIndex>() for extra columns.");
    return soaStorage.template get<attribute>().data();
  }

  /**
   * Returns a pointer to the given extra column vector.
   * Caller must ensure the extra column has been allocated with element type T.
   * @tparam T Element type of the extra column.
   * @tparam extraIndex 0-based index of the extra column.
   * @return Pointer to the beginning of the extra column vector.
   */
  template <typename T, size_t extraIndex>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE T *extraBegin() {
    assert(_extraColumns.size() > extraIndex);
    return _extraColumns[extraIndex].template data<T>();
  }

  /**
   * Returns a const pointer to the given extra column vector.
   * Caller must ensure the extra column has been allocated with element type T.
   * @tparam T Element type of the extra column.
   * @tparam extraIndex 0-based index of the extra column.
   * @return Const pointer to the beginning of the extra column vector.
   */
  template <typename T, size_t extraIndex>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE const T *extraBegin() const {
    assert(_extraColumns.size() > extraIndex);
    return _extraColumns[extraIndex].template data<T>();
  }

  /**
   * Returns the number of valid elements for the given attribute (clamped to size()).
   * Works for both base attributes (< NumBaseAttrs) and extra columns (>= NumBaseAttrs).
   * @tparam attribute ID of the desired attribute.
   * @return Number of valid elements in the attribute's array.
   */
  template <size_t attribute>
  [[nodiscard]] size_t size() const {
    if constexpr (attribute < NumBaseAttrs) {
      return std::min(soaStorage.template get<attribute>().size(), _size);
    } else {
      return extraSize(attribute - NumBaseAttrs);
    }
  }

  /**
   * Returns the number of valid elements for the given extra column (clamped to size()).
   * @param col Index of the extra column (0-based).
   * @return Number of valid elements in the extra column.
   */
  [[nodiscard]] size_t extraSize(size_t col) const {
    if (col >= _extraColumns.size()) {
      return 0;
    }
    return std::min(_extraColumns[col].size(), _size);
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
   * @tparam T Element type of the extra column.
   * @param col Index of the extra column (0-based).
   * @return Span of elements, or an empty span if col is out of range or untyped.
   */
  template <typename T>
  [[nodiscard]] std::span<const T> extraColumn(size_t col) const {
    if (col < _extraColumns.size()) {
      return _extraColumns[col].template span<T>(_size);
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
      col.swapElements(a, b);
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
      col.popBackTo(_size);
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
    static_assert(attribute < NumBaseAttrs, "SoA::readMultiple only accepts base attributes.");
    const auto &column = soaStorage.template get<attribute>();
    if (particleId >= column.size()) {
      utils::ExceptionHandler::exception(
          "SoA::readMultiple: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
          column.size());
      return;
    }
    values[_current] = column[particleId];
    read_impl<attributes...>(particleId, values, _current + 1);
  }

  // stop of recursive read call
  template <class ValueArrayType>
  void read_impl(size_t particleId, ValueArrayType &values, int _current = 0) const {}

  // actual implementation of the write function.
  // uses a recursive call.
  template <size_t attribute, size_t... attributes, class ValueArrayType>
  void write_impl(size_t particleId, const ValueArrayType &values, int _current = 0) {
    static_assert(attribute < NumBaseAttrs, "SoA::writeMultiple only accepts base attributes.");
    auto &column = soaStorage.template get<attribute>();
    if (particleId >= column.size()) {
      utils::ExceptionHandler::exception(
          "SoA::writeMultiple: requested particle id ({}) is out of range for attribute array size ({}).", particleId,
          column.size());
      return;
    }
    column[particleId] = values[_current];
    write_impl<attributes...>(particleId, values, _current + 1);
  }

  // Stop of the recursive write_impl call
  template <class ValueArrayType>
  void write_impl(size_t particleId, const ValueArrayType &values, int _current = 0) {}

  // ensures _extraColumns holds at least minColumns columns
  void ensureExtraColumnCount(const size_t minColumns) {
    if (_extraColumns.size() < minColumns) {
      _extraColumns.resize(minColumns);
    }
  }

  template <typename... Ts, size_t... Is>
  void resizeExtraColumnsImpl(const size_t length, std::index_sequence<Is...>) {
    (_extraColumns[Is].template resize<Ts>(length), ...);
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

  [[nodiscard]] static const internal::ExtraSoAColumn *sourceExtraColumn(const SoA<SoAArraysType> &other, size_t col) {
    return col < other._extraColumns.size() ? &other._extraColumns[col] : nullptr;
  }

  [[nodiscard]] static const internal::ExtraSoAColumn *sourceExtraColumn(const SoAView<SoAArraysType> &other,
                                                                         size_t col) {
    return (other._soa != nullptr and col < other._soa->_extraColumns.size()) ? &other._soa->_extraColumns[col]
                                                                              : nullptr;
  }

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

  // helper function to append a single base or extra column from a SoA or SoAView
  template <size_t attribute, class SoASource_T>
  void appendSingleArray(const SoASource_T &other, size_t oldSize, size_t otherSize) {
    if constexpr (attribute < NumBaseAttrs) {
      const size_t count = std::min(other.template size<attribute>(), otherSize);
      if (count == 0) {
        return;
      }
      auto &currentVector = soaStorage.template get<attribute>();
      appendVectorRange(currentVector, other.template rawBegin<attribute>(), sourceStartIndex(other), count, oldSize,
                        isAliasing(other));
    } else {
      constexpr size_t col = attribute - NumBaseAttrs;
      const size_t count = std::min(other.extraSize(col), otherSize);
      if (count == 0) {
        return;
      }
      const bool selfAlias = isAliasing(other);
      ensureExtraColumnCount(col + 1);
      const auto *srcCol = selfAlias ? &_extraColumns[col] : sourceExtraColumn(other, col);
      if (srcCol != nullptr) {
        _extraColumns[col].appendFrom(*srcCol, sourceStartIndex(other), count, oldSize, selfAlias);
      }
    }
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
        const size_t count = std::min(other.extraSize(col), otherSize);
        if (count > 0) {
          const auto *srcCol = selfAlias ? &_extraColumns[col] : sourceExtraColumn(other, col);
          if (srcCol != nullptr) {
            _extraColumns[col].appendFrom(*srcCol, selfStart, count, oldSize, selfAlias);
          }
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

  // storage container for dynamically allocated variant-backed extra columns
  std::vector<internal::ExtraSoAColumn> _extraColumns;

  // tracked size of the SoA
  size_t _size{0};
};
}  // namespace autopas
