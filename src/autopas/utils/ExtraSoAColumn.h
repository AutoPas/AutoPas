/**
 * @file ExtraSoAColumn.h
 * @date 02.12.2026
 */

#pragma once

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <new>
#include <span>
#include <type_traits>
#include <typeinfo>
#include <utility>
#include <vector>

#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/AutoPasMacros.h"
#include "autopas/utils/ExceptionHandler.h"

namespace autopas::internal {

/**
 * Type-erased, cache-line-aligned column for dynamically allocated extra SoA attributes.
 *
 * A `SoA<SoAArraysType>` does not know at compile time which functor (or element types) will use its extra columns.
 * This class stores a real `std::vector<T, AlignedAllocator<T>>` directly inside a fixed-size inline byte buffer
 * alongside a static operations table for `T`:
 *
 *   +------------------------------------------+------------------------+
 *   | _storage (sizeof(AlignedVec<double>))    | _typeOps (const TypeOps *)     |
 *   | inline AlignedVec<T> via placement-new   | static vtable for T    |
 *   +------------------------------------------+------------------------+
 *
 * This gives:
 * - Zero extra heap allocations (only the vector's own 64-byte-aligned data array).
 * - Single-load hot-path access via data<T>() (compiles to a direct pointer read in Release builds).
 * - Full C++20 type safety for any non-bool value type T with alignof(T) <= DEFAULT_CACHE_LINE_SIZE.
 * - Type-agnostic SoA operations (copy, move, resize, clear, swap, popBackTo, appendFrom) via `_ops`.
 */
class ExtraSoAColumn {
  template <typename T>
  using AlignedVec = std::vector<T, AlignedAllocator<T>>;

  // A std::vector<T, AlignedAllocator<T>> only stores pointers to heap data (AlignedAllocator is stateless), so its
  // size and alignment are identical for every non-bool T. AlignedVec<double> is used as a representative stand-in
  // (automatically accounting for debug STL builds) and verified for each T in validateType<T>().
  static constexpr size_t StorageSize = sizeof(AlignedVec<double>);
  static constexpr size_t StorageAlign = alignof(AlignedVec<double>);

  // Static per-type operations table (manual vtable) used only by type-agnostic operations (copy/move/destroy,
  // resize, swap, append). Hot-path data<T>() access bypasses this table completely.
  struct TypeOps {
    const std::type_info *elementTypeInfo;
    void (*defaultConstruct)(void *dst) noexcept;
    void (*destroy)(void *ptr) noexcept;
    void (*copyConstruct)(void *dst, const void *src);
    void (*moveConstruct)(void *dst, void *src) noexcept;
    size_t (*size)(const void *ptr) noexcept;
    void (*resize)(void *ptr, size_t newSize);
    void (*swapElements)(void *ptr, size_t a, size_t b);
    void (*appendRange)(void *dst, const void *src, size_t startIndex, size_t count, size_t oldSize, bool selfAlias);
  };

  // Enforces compile-time requirements on T before constructing or accessing an AlignedVec<T> in `_storage`.
  template <typename T>
  static constexpr void validateType() {
    static_assert(std::is_same_v<T, std::remove_cvref_t<T>>,
                  "ExtraSoAColumn element type must be an unqualified value type.");
    static_assert(not std::is_same_v<T, bool>,
                  "ExtraSoAColumn does not support bool (std::vector<bool> has no contiguous data()); use uint8_t.");
    static_assert(alignof(T) <= DEFAULT_CACHE_LINE_SIZE,
                  "ExtraSoAColumn element alignment exceeds DEFAULT_CACHE_LINE_SIZE.");
    static_assert(sizeof(AlignedVec<T>) <= StorageSize and alignof(AlignedVec<T>) <= StorageAlign,
                  "AlignedVec<T> does not fit in ExtraSoAColumn inline storage.");
    static_assert(std::is_nothrow_move_constructible_v<AlignedVec<T>>,
                  "AlignedVec<T> must be nothrow move-constructible.");
  }

  // Reinterprets the raw `_storage` bytes as the live AlignedVec<T> constructed via placement-new.
  // std::launder informs the C++ object model that an AlignedVec<T> now lives at that address (zero runtime cost).
  template <typename T>
  [[nodiscard]] static AUTOPAS_ALWAYS_INLINE AlignedVec<T> &vectorAs(void *rawStorage) noexcept {
    return *std::launder(static_cast<AlignedVec<T> *>(rawStorage));
  }

  template <typename T>
  [[nodiscard]] static AUTOPAS_ALWAYS_INLINE const AlignedVec<T> &vectorAs(const void *rawStorage) noexcept {
    return *std::launder(static_cast<const AlignedVec<T> *>(rawStorage));
  }

  // Returns the singleton TypeOps table for element type T (instantiated lazily only for types actually used).
  template <typename T>
  static const TypeOps &typeOpsFor() noexcept {
    validateType<T>();
    static constexpr TypeOps typeOps{
        &typeid(T),
        [](void *dst) noexcept { ::new (dst) AlignedVec<T>(); },
        [](void *ptr) noexcept { vectorAs<T>(ptr).~AlignedVec<T>(); },
        [](void *dst, const void *src) { ::new (dst) AlignedVec<T>(vectorAs<T>(src)); },
        [](void *dst, void *src) noexcept { ::new (dst) AlignedVec<T>(std::move(vectorAs<T>(src))); },
        [](const void *ptr) noexcept -> size_t { return vectorAs<T>(ptr).size(); },
        [](void *ptr, size_t newSize) { vectorAs<T>(ptr).resize(newSize); },
        [](void *ptr, size_t a, size_t b) {
          auto &typedVector = vectorAs<T>(ptr);
          if (a < typedVector.size() and b < typedVector.size()) {
            std::swap(typedVector[a], typedVector[b]);
          }
        },
        [](void *dst, const void *src, size_t startIndex, size_t count, size_t oldSize, bool selfAlias) {
          auto &dstVec = vectorAs<T>(dst);
          const auto &srcVec = vectorAs<T>(src);
          // Align destination length to SoA::_size before appending so heterogeneous columns stay index-aligned.
          if (dstVec.size() != oldSize) {
            dstVec.resize(oldSize);
          }
          if (selfAlias) [[unlikely]] {
            dstVec.resize(oldSize + count);
            std::copy_n(dstVec.data() + startIndex, count, dstVec.data() + oldSize);
          } else {
            dstVec.insert(dstVec.end(), srcVec.data() + startIndex, srcVec.data() + startIndex + count);
          }
        },
    };
    return typeOps;
  }

  // Fast pointer compare in the common single-binary case, with std::type_info fallback across shared-library
  // boundaries.
  [[nodiscard]] static bool sameElementType(const TypeOps *a, const TypeOps *b) noexcept {
    return a == b or (a != nullptr and b != nullptr and *a->elementTypeInfo == *b->elementTypeInfo);
  }

  // Constructs an empty AlignedVec<T> into `_storage` (caller must ensure `_ops == nullptr`).
  template <typename T>
  void constructEmptyVector() noexcept {
    ::new (_storage) AlignedVec<T>();
    _typeOps = &typeOpsFor<T>();
  }

  // Moves the active vector out of `other` into empty `_storage`, leaving `other` untyped.
  void moveFrom(ExtraSoAColumn &&other) noexcept {
    if (other._typeOps != nullptr) {
      other._typeOps->moveConstruct(_storage, other._storage);
      _typeOps = other._typeOps;
      other.reset();
    }
  }

  // Verifies that this non-empty column holds elements of type T; otherwise calls ExceptionHandler::exception and
  // returns false (so callers return safely even if ExceptionBehavior::ignore is configured).
  template <typename T>
  [[nodiscard]] bool verifyElementType(const char *callerName) const {
    if (not isType<T>()) {
      utils::ExceptionHandler::exception("{}: Type mismatch (column holds '{}', requested '{}').", callerName,
                                         _typeOps->elementTypeInfo->name(), typeid(T).name());
      return false;
    }
    return true;
  }

 public:
  /**
   * Default constructor creating an empty, untyped column.
   */
  ExtraSoAColumn() noexcept = default;

  /**
   * Destructor destroying the active underlying vector, if any.
   */
  ~ExtraSoAColumn() { reset(); }

  /**
   * Copy constructor.
   * @param other Column to copy.
   */
  ExtraSoAColumn(const ExtraSoAColumn &other) {
    if (other._typeOps != nullptr) {
      other._typeOps->copyConstruct(_storage, other._storage);
      _typeOps = other._typeOps;
    }
  }

  /**
   * Copy assignment operator (strong exception guarantee via copy-and-move).
   * @param other Column to copy.
   * @return *this
   */
  ExtraSoAColumn &operator=(const ExtraSoAColumn &other) {
    if (this != &other) {
      ExtraSoAColumn tmp(other);
      *this = std::move(tmp);
    }
    return *this;
  }

  /**
   * Move constructor.
   * @param other Column to move from (left in empty/untyped state).
   */
  ExtraSoAColumn(ExtraSoAColumn &&other) noexcept { moveFrom(std::move(other)); }

  /**
   * Move assignment operator.
   * @param other Column to move from (left in empty/untyped state).
   * @return *this
   */
  ExtraSoAColumn &operator=(ExtraSoAColumn &&other) noexcept {
    if (this != &other) {
      reset();
      moveFrom(std::move(other));
    }
    return *this;
  }

  /**
   * Destroys the active vector and resets this column to the empty/untyped state.
   */
  void reset() noexcept {
    if (_typeOps != nullptr) {
      _typeOps->destroy(_storage);
      _typeOps = nullptr;
    }
  }

  /**
   * Checks whether this column currently holds elements of type T.
   * @tparam T Element type to query.
   * @return True if bound to type T.
   */
  template <typename T>
  [[nodiscard]] bool isType() const noexcept {
    validateType<T>();
    return sameElementType(_typeOps, &typeOpsFor<T>());
  }

  /**
   * Binds this column to type T (rebinding if previously untyped or bound to a different type) and resizes it.
   * @tparam T Element type.
   * @param length New element count.
   */
  template <typename T>
  void resize(size_t length) {
    validateType<T>();
    if (not isType<T>()) {
      reset();
      constructEmptyVector<T>();
    }
    vectorAs<T>(_storage).resize(length);
  }

  /**
   * Resizes the column in-place using its currently bound type (no-op if untyped).
   * @param length New element count.
   */
  void resize(size_t length) {
    if (_typeOps != nullptr) {
      _typeOps->resize(_storage, length);
    }
  }

  /**
   * Returns the raw element count of the underlying vector (0 if untyped).
   * @return Element count.
   */
  [[nodiscard]] size_t size() const noexcept { return _typeOps != nullptr ? _typeOps->size(_storage) : 0; }

  /**
   * Clears all elements while preserving the bound type and allocated capacity.
   */
  void clear() { resize(0); }

  /**
   * Shrinks the column to newSize if it currently holds more than newSize elements.
   * @param newSize Maximum allowed size.
   */
  void popBackTo(size_t newSize) {
    if (size() > newSize) {
      resize(newSize);
    }
  }

  /**
   * Swaps elements at indices a and b if both are within the column's current size.
   * @param a First index.
   * @param b Second index.
   */
  void swapElements(size_t a, size_t b) {
    if (_typeOps != nullptr) {
      _typeOps->swapElements(_storage, a, b);
    }
  }

  /**
   * Appends count elements starting at startIndex from other into this column.
   * Adopts other's type if this column is untyped or empty (oldSize == 0); throws on non-empty type mismatch.
   * @param other Source column.
   * @param startIndex Start index in other.
   * @param count Number of elements to append.
   * @param oldSize Current logical size of destination SoA (for padding alignment).
   * @param selfAlias True if other is backed by the same SoA as this column.
   */
  void appendFrom(const ExtraSoAColumn &other, size_t startIndex, size_t count, size_t oldSize, bool selfAlias) {
    if (count == 0 or other._typeOps == nullptr) {
      return;
    }
    if (_typeOps == nullptr) {
      other._typeOps->defaultConstruct(_storage);
      _typeOps = other._typeOps;
    } else if (not sameElementType(_typeOps, other._typeOps)) {
      if (oldSize == 0) {
        // Rebind empty column to source's type (e.g. after clear() when switching functors).
        reset();
        other._typeOps->defaultConstruct(_storage);
        _typeOps = other._typeOps;
      } else {
        utils::ExceptionHandler::exception(
            "SoA::append: Cannot append extra column of type '{}' into extra column of type '{}'.",
            other._typeOps->elementTypeInfo->name(), _typeOps->elementTypeInfo->name());
        return;
      }
    }
    _typeOps->appendRange(_storage, other._storage, startIndex, count, oldSize, selfAlias);
  }

  /**
   * Appends a single value of type T to this column, binding to T if previously untyped.
   * Throws on type mismatch with an already-bound column of a different type.
   * @tparam T Element type.
   * @param value Value to push.
   * @return New size of this column.
   */
  template <typename T>
  size_t push(const T &value) {
    validateType<T>();
    if (_typeOps == nullptr) {
      constructEmptyVector<T>();
    } else if (not verifyElementType<T>("SoA::extraPush")) {
      return size();
    }
    auto &typedVector = vectorAs<T>(_storage);
    typedVector.push_back(value);
    return typedVector.size();
  }

  /**
   * Returns a mutable pointer to the underlying aligned array of type T.
   * Caller must ensure this column is bound to type T.
   * @tparam T Element type.
   * @return Pointer to data.
   */
  template <typename T>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE T *data() {
    validateType<T>();
    assert(isType<T>());
    return vectorAs<T>(_storage).data();
  }

  /**
   * Returns a const pointer to the underlying aligned array of type T.
   * Caller must ensure this column is bound to type T.
   * @tparam T Element type.
   * @return Const pointer to data.
   */
  template <typename T>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE const T *data() const {
    validateType<T>();
    assert(isType<T>());
    return vectorAs<T>(_storage).data();
  }

  /**
   * Returns a const span over up to maxCount elements of type T.
   * Returns an empty span if this column is untyped; throws if bound to a different type.
   * @tparam T Element type.
   * @param maxCount Upper bound on element count (typically SoA::_size).
   * @return Span of elements.
   */
  template <typename T>
  [[nodiscard]] std::span<const T> span(size_t maxCount) const {
    validateType<T>();
    if (_typeOps == nullptr or not verifyElementType<T>("SoA::extraColumn")) {
      return {};
    }
    const auto &typedVector = vectorAs<T>(_storage);
    return {typedVector.data(), std::min(typedVector.size(), maxCount)};
  }

  /**
   * Reads the element at index with bounds and type checking.
   * @tparam T Element type.
   * @param index Element index.
   * @return Copy of element at index.
   */
  template <typename T>
  [[nodiscard]] T read(size_t index) const {
    validateType<T>();
    if (_typeOps == nullptr) {
      utils::ExceptionHandler::exception("SoA::extraRead: extra column is not allocated.");
      return T{};
    }
    if (not verifyElementType<T>("SoA::extraRead")) {
      return T{};
    }
    const auto &typedVector = vectorAs<T>(_storage);
    if (index >= typedVector.size()) {
      utils::ExceptionHandler::exception("SoA::extraRead: index ({}) out of range for column size ({}).", index,
                                         typedVector.size());
      return T{};
    }
    return typedVector[index];
  }

  /**
   * Writes value at index with bounds and type checking.
   * @tparam T Element type.
   * @param index Element index.
   * @param value Value to write.
   */
  template <typename T>
  void write(size_t index, const T &value) {
    validateType<T>();
    if (_typeOps == nullptr) {
      utils::ExceptionHandler::exception("SoA::extraWrite: extra column is not allocated.");
      return;
    }
    if (not verifyElementType<T>("SoA::extraWrite")) {
      return;
    }
    auto &typedVector = vectorAs<T>(_storage);
    if (index >= typedVector.size()) {
      utils::ExceptionHandler::exception("SoA::extraWrite: index ({}) out of range for column size ({}).", index,
                                         typedVector.size());
      return;
    }
    typedVector[index] = value;
  }

 private:
  // Inline raw buffer holding the live AlignedVec<T> when _typeOps != nullptr (uninitialized/unused when _typeOps ==
  // nullptr).
  alignas(StorageAlign) std::byte _storage[StorageSize]{};
  // Points to typeOpsFor<T>() for the active element type T, or nullptr if this column is currently untyped.
  const TypeOps *_typeOps{nullptr};
};

}  // namespace autopas::internal
