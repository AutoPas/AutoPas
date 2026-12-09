/**
 * @file ExtraSoAColumn.h
 * @date 01.12.2026
 */

#pragma once

#include <algorithm>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/AutoPasMacros.h"
#include "autopas/utils/ExceptionHandler.h"

namespace autopas::internal {

/**
 * Dynamically typed, cache-line-aligned column stored inside SoA::_extraColumns.
 *
 * Wraps a std::variant over AlignedAllocator-backed std::vectors for SIMD-friendly numeric types
 * (double, float, int64_t, int32_t, uint64_t, uint32_t, uint8_t), plus std::monostate when unbound.
 *
 * - Hot-path pointer access via data<T>() compiles down to a direct data-pointer load in Release builds
 *   (with a debug assert checking the active type).
 * - Generic SoA lifecycle operations (size, clear, swapElements, popBackTo, resize, appendFrom) dispatch
 *   through std::visit without needing the element type at the call site.
 * - Copy, move, and destruction are defaulted via std::variant.
 */
class ExtraSoAColumn {
  template <typename T>
  using AlignedVec = std::vector<T, AlignedAllocator<T>>;

  using Storage = std::variant<std::monostate, AlignedVec<double>, AlignedVec<float>, AlignedVec<int64_t>,
                               AlignedVec<int32_t>, AlignedVec<uint64_t>, AlignedVec<uint32_t>, AlignedVec<uint8_t>>;

  template <typename T>
  static constexpr bool isSupportedType =
      std::same_as<T, double> or std::same_as<T, float> or std::same_as<T, int64_t> or std::same_as<T, int32_t> or
      std::same_as<T, uint64_t> or std::same_as<T, uint32_t> or std::same_as<T, uint8_t>;

  template <typename T>
  static constexpr void validateType() {
    static_assert(isSupportedType<T>,
                  "ExtraSoAColumn supports double, float, int64_t, int32_t, uint64_t, uint32_t, and uint8_t.");
  }

 public:
  /**
   * Default constructor creating an empty, unbound column (std::monostate).
   */
  ExtraSoAColumn() = default;

  /**
   * Resizes the column to hold length elements of type T.
   * If the column already holds type T, its existing vector is resized in place (preserving capacity).
   * If the column is unbound or holds a different type (e.g. after switching functors), it is rebound to T.
   * @tparam T Element type.
   * @param length New number of elements.
   */
  template <typename T>
  void resize(size_t length) {
    validateType<T>();
    if (auto *vec = std::get_if<AlignedVec<T>>(&_storage)) {
      vec->resize(length);
    } else {
      _storage.template emplace<AlignedVec<T>>(length);
    }
  }

  /**
   * Resizes the currently active vector (if any) without changing its element type.
   * No-op if the column is unbound.
   * @param length New number of elements.
   */
  void resize(size_t length) {
    std::visit(
        [length](auto &vec) {
          if constexpr (not std::same_as<std::decay_t<decltype(vec)>, std::monostate>) {
            vec.resize(length);
          }
        },
        _storage);
  }

  /**
   * Appends a value of type T to the column, binding it to T if currently unbound.
   * Throws AutoPasException if the column is already bound to a different type.
   * @tparam T Element type.
   * @param value Value to push.
   * @return New size of this column.
   */
  template <typename T>
  size_t push(const T &value) {
    validateType<T>();
    if (std::holds_alternative<std::monostate>(_storage)) {
      auto &vec = _storage.template emplace<AlignedVec<T>>();
      vec.push_back(value);
      return vec.size();
    }
    auto *vec = std::get_if<AlignedVec<T>>(&_storage);
    if (vec == nullptr) {
      utils::ExceptionHandler::exception("SoA::extraPush: extra column holds a different element type.");
      return size();
    }
    vec->push_back(value);
    return vec->size();
  }

  /**
   * Writes a value of type T at the given index with bounds and type checks.
   * Throws AutoPasException if the column is unbound, holds a different type, or index is out of range.
   * @tparam T Element type.
   * @param index Element index.
   * @param value Value to write.
   */
  template <typename T>
  void write(size_t index, const T &value) {
    validateType<T>();
    if (std::holds_alternative<std::monostate>(_storage)) {
      utils::ExceptionHandler::exception("SoA::extraWrite: extra column is not allocated.");
      return;
    }
    auto *vec = std::get_if<AlignedVec<T>>(&_storage);
    if (vec == nullptr) {
      utils::ExceptionHandler::exception("SoA::extraWrite: extra column holds a different element type.");
      return;
    }
    if (index >= vec->size()) {
      utils::ExceptionHandler::exception(
          "SoA::extraWrite: requested particle id ({}) is out of range for extra column size ({}).", index,
          vec->size());
      return;
    }
    (*vec)[index] = value;
  }

  /**
   * Reads a value of type T at the given index with bounds and type checks.
   * Throws AutoPasException if the column is unbound, holds a different type, or index is out of range.
   * @tparam T Element type.
   * @param index Element index.
   * @return Element value at index.
   */
  template <typename T>
  [[nodiscard]] T read(size_t index) const {
    validateType<T>();
    if (std::holds_alternative<std::monostate>(_storage)) {
      utils::ExceptionHandler::exception("SoA::extraRead: extra column is not allocated.");
      return T{};
    }
    const auto *vec = std::get_if<AlignedVec<T>>(&_storage);
    if (vec == nullptr) {
      utils::ExceptionHandler::exception("SoA::extraRead: extra column holds a different element type.");
      return T{};
    }
    if (index >= vec->size()) {
      utils::ExceptionHandler::exception(
          "SoA::extraRead: requested particle id ({}) is out of range for extra column size ({}).", index, vec->size());
      return T{};
    }
    return (*vec)[index];
  }

  /**
   * Returns a mutable pointer to the underlying contiguous array of type T.
   * Caller must ensure the column is currently bound to type T.
   * @tparam T Element type.
   * @return Pointer to the first element.
   */
  template <typename T>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE T *data() {
    validateType<T>();
    auto *vec = std::get_if<AlignedVec<T>>(&_storage);
    assert(vec != nullptr and "ExtraSoAColumn::data<T>(): column does not hold elements of type T.");
    return vec->data();
  }

  /**
   * Returns a const pointer to the underlying contiguous array of type T.
   * Caller must ensure the column is currently bound to type T.
   * @tparam T Element type.
   * @return Const pointer to the first element.
   */
  template <typename T>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE const T *data() const {
    validateType<T>();
    const auto *vec = std::get_if<AlignedVec<T>>(&_storage);
    assert(vec != nullptr and "ExtraSoAColumn::data<T>() const: column does not hold elements of type T.");
    return vec->data();
  }

  /**
   * Returns a const span over at most maxSize elements of type T.
   * Returns an empty span if unbound; throws AutoPasException if bound to a different type.
   * @tparam T Element type.
   * @param maxSize Upper bound on span length (typically SoA::_size).
   * @return Span of const T elements.
   */
  template <typename T>
  [[nodiscard]] std::span<const T> span(size_t maxSize) const {
    validateType<T>();
    if (std::holds_alternative<std::monostate>(_storage)) {
      return {};
    }
    const auto *vec = std::get_if<AlignedVec<T>>(&_storage);
    if (vec == nullptr) {
      utils::ExceptionHandler::exception("SoA::extraColumn: extra column holds a different element type.");
      return {};
    }
    return {vec->data(), std::min(vec->size(), maxSize)};
  }

  /**
   * Returns the number of elements stored in the column (0 if unbound).
   * @return Number of elements.
   */
  [[nodiscard]] size_t size() const {
    return std::visit(
        [](const auto &vec) -> size_t {
          if constexpr (std::same_as<std::decay_t<decltype(vec)>, std::monostate>) {
            return 0;
          } else {
            return vec.size();
          }
        },
        _storage);
  }

  /**
   * Returns true if the column is unbound or has zero elements.
   * @return True if empty.
   */
  [[nodiscard]] bool empty() const { return size() == 0; }

  /**
   * Checks whether this column is currently bound to element type T.
   * @tparam T Element type to check.
   * @return True if the active type is T.
   */
  template <typename T>
  [[nodiscard]] bool holdsType() const {
    validateType<T>();
    return std::holds_alternative<AlignedVec<T>>(_storage);
  }

  /**
   * Clears all elements while preserving the active type and allocated capacity.
   */
  void clear() {
    std::visit(
        [](auto &vec) {
          if constexpr (not std::same_as<std::decay_t<decltype(vec)>, std::monostate>) {
            vec.clear();
          }
        },
        _storage);
  }

  /**
   * Swaps elements at indices a and b if both are within the column's size.
   * @param a First element index.
   * @param b Second element index.
   */
  void swapElements(size_t a, size_t b) {
    std::visit(
        [a, b](auto &vec) {
          if constexpr (not std::same_as<std::decay_t<decltype(vec)>, std::monostate>) {
            if (a < vec.size() and b < vec.size()) {
              std::swap(vec[a], vec[b]);
            }
          }
        },
        _storage);
  }

  /**
   * Shrinks the column to newSize if it currently has more than newSize elements.
   * @param newSize Maximum size to keep.
   */
  void popBackTo(size_t newSize) {
    std::visit(
        [newSize](auto &vec) {
          if constexpr (not std::same_as<std::decay_t<decltype(vec)>, std::monostate>) {
            if (vec.size() > newSize) {
              vec.resize(newSize);
            }
          }
        },
        _storage);
  }

  /**
   * Appends count elements starting at srcStartIndex from src into this column, aligning this column to oldSize
   * before inserting. Handles unbound or empty destinations (rebinding to src's type) and self-aliasing safely.
   * Throws AutoPasException if this column is non-empty and holds a different element type than src.
   * @param src Source extra column.
   * @param srcStartIndex Start offset inside src.
   * @param count Number of elements to append.
   * @param oldSize Logical size of destination SoA before this append.
   * @param selfAlias True when src belongs to the same SoA as this column.
   */
  void appendFrom(const ExtraSoAColumn &src, size_t srcStartIndex, size_t count, size_t oldSize, bool selfAlias) {
    if (count == 0 or std::holds_alternative<std::monostate>(src._storage)) {
      return;
    }
    std::visit(
        [&](const auto &srcVec) {
          using VecT = std::decay_t<decltype(srcVec)>;
          if constexpr (not std::same_as<VecT, std::monostate>) {
            VecT *dstVec = std::get_if<VecT>(&_storage);
            if (dstVec == nullptr) {
              if (std::holds_alternative<std::monostate>(_storage) or (oldSize == 0 and empty())) {
                dstVec = &_storage.template emplace<VecT>();
              } else {
                utils::ExceptionHandler::exception(
                    "SoA::append: cannot append extra column with mismatched element type.");
                return;
              }
            }
            if (dstVec->size() != oldSize) {
              dstVec->resize(oldSize);
            }
            if (selfAlias) [[unlikely]] {
              dstVec->resize(oldSize + count);
              std::copy_n(dstVec->data() + srcStartIndex, count, dstVec->data() + oldSize);
            } else {
              const auto *srcBegin = srcVec.data() + srcStartIndex;
              dstVec->insert(dstVec->end(), srcBegin, srcBegin + count);
            }
          }
        },
        src._storage);
  }

 private:
  Storage _storage{};
};

}  // namespace autopas::internal
