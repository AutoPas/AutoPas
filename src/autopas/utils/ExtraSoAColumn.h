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
#include <stdexcept>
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
 * Stores a `std::vector<T, AlignedAllocator<T>>` inline in a fixed-size aligned buffer alongside a static operations
 * table, giving:
 * - Zero extra heap allocations (only the aligned backing array of the vector itself).
 * - Single-load pointer access via data<T>() on the hot path.
 * - Full C++20 type safety for any non-bool value type T with alignof(T) <= DEFAULT_CACHE_LINE_SIZE.
 * - Type-agnostic lifecycle and container operations (copy, move, resize, clear, swap, popBackTo, appendFrom).
 */
class ExtraSoAColumn {
  template <typename T>
  using AlignedVec = std::vector<T, AlignedAllocator<T>>;

  static constexpr size_t StorageSize = sizeof(AlignedVec<double>);
  static constexpr size_t StorageAlign = alignof(AlignedVec<double>);

  struct Ops {
    const std::type_info *type;
    void (*defaultConstruct)(void *dst) noexcept;
    void (*destroy)(void *ptr) noexcept;
    void (*copyConstruct)(void *dst, const void *src);
    void (*moveConstruct)(void *dst, void *src) noexcept;
    size_t (*size)(const void *ptr) noexcept;
    void (*clear)(void *ptr) noexcept;
    void (*resize)(void *ptr, size_t newSize);
    void (*popBackTo)(void *ptr, size_t newSize);
    void (*swapElements)(void *ptr, size_t a, size_t b);
    void (*appendRange)(void *dst, const void *src, size_t startIndex, size_t count, size_t oldSize, bool selfAlias);
  };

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

  template <typename T>
  static const Ops &opsFor() noexcept {
    validateType<T>();
    static constexpr Ops ops{
        &typeid(T),
        // defaultConstruct
        [](void *dst) noexcept { ::new (dst) AlignedVec<T>(); },
        // destroy
        [](void *ptr) noexcept { std::launder(static_cast<AlignedVec<T> *>(ptr))->~AlignedVec<T>(); },
        // copyConstruct
        [](void *dst, const void *src) {
          ::new (dst) AlignedVec<T>(*std::launder(static_cast<const AlignedVec<T> *>(src)));
        },
        // moveConstruct
        [](void *dst, void *src) noexcept {
          ::new (dst) AlignedVec<T>(std::move(*std::launder(static_cast<AlignedVec<T> *>(src))));
        },
        // size
        [](const void *ptr) noexcept -> size_t {
          return std::launder(static_cast<const AlignedVec<T> *>(ptr))->size();
        },
        // clear
        [](void *ptr) noexcept { std::launder(static_cast<AlignedVec<T> *>(ptr))->clear(); },
        // resize
        [](void *ptr, size_t newSize) { std::launder(static_cast<AlignedVec<T> *>(ptr))->resize(newSize); },
        // popBackTo
        [](void *ptr, size_t newSize) {
          auto &vec = *std::launder(static_cast<AlignedVec<T> *>(ptr));
          if (vec.size() > newSize) {
            vec.resize(newSize);
          }
        },
        // swapElements
        [](void *ptr, size_t a, size_t b) {
          auto &vec = *std::launder(static_cast<AlignedVec<T> *>(ptr));
          if (a < vec.size() and b < vec.size()) {
            std::swap(vec[a], vec[b]);
          }
        },
        // appendRange
        [](void *dst, const void *src, size_t startIndex, size_t count, size_t oldSize, bool selfAlias) {
          auto &dstVec = *std::launder(static_cast<AlignedVec<T> *>(dst));
          const auto &srcVec = *std::launder(static_cast<const AlignedVec<T> *>(src));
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
    return ops;
  }

  [[nodiscard]] static bool sameType(const Ops *a, const Ops *b) noexcept {
    return a == b or (a != nullptr and b != nullptr and *a->type == *b->type);
  }

  template <typename T>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE AlignedVec<T> &asVectorUnchecked() noexcept {
    return *std::launder(reinterpret_cast<AlignedVec<T> *>(_storage));
  }

  template <typename T>
  [[nodiscard]] AUTOPAS_ALWAYS_INLINE const AlignedVec<T> &asVectorUnchecked() const noexcept {
    return *std::launder(reinterpret_cast<const AlignedVec<T> *>(_storage));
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
    if (other._ops != nullptr) {
      other._ops->copyConstruct(_storage, other._storage);
      _ops = other._ops;
    }
  }

  /**
   * Copy assignment operator (strong exception guarantee).
   * @param other Column to copy.
   * @return *this
   */
  ExtraSoAColumn &operator=(const ExtraSoAColumn &other) {
    if (this != &other) {
      ExtraSoAColumn tmp(other);
      reset();
      if (tmp._ops != nullptr) {
        tmp._ops->moveConstruct(_storage, tmp._storage);
        _ops = tmp._ops;
        tmp.reset();
      }
    }
    return *this;
  }

  /**
   * Move constructor.
   * @param other Column to move from (left in empty/untyped state).
   */
  ExtraSoAColumn(ExtraSoAColumn &&other) noexcept {
    if (other._ops != nullptr) {
      other._ops->moveConstruct(_storage, other._storage);
      _ops = other._ops;
      other.reset();
    }
  }

  /**
   * Move assignment operator.
   * @param other Column to move from (left in empty/untyped state).
   * @return *this
   */
  ExtraSoAColumn &operator=(ExtraSoAColumn &&other) noexcept {
    if (this != &other) {
      reset();
      if (other._ops != nullptr) {
        other._ops->moveConstruct(_storage, other._storage);
        _ops = other._ops;
        other.reset();
      }
    }
    return *this;
  }

  /**
   * Destroys the active vector and resets this column to the empty/untyped state.
   */
  void reset() noexcept {
    if (_ops != nullptr) {
      _ops->destroy(_storage);
      _ops = nullptr;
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
    return sameType(_ops, &opsFor<T>());
  }

  /**
   * Returns true if this column has been bound to any type.
   * @return True if typed.
   */
  [[nodiscard]] bool hasType() const noexcept { return _ops != nullptr; }

  /**
   * Binds this column to type T (rebinding if previously untyped or a different type) and resizes it to length.
   * @tparam T Element type.
   * @param length New element count.
   */
  template <typename T>
  void resize(size_t length) {
    validateType<T>();
    if (not isType<T>()) {
      reset();
      ::new (_storage) AlignedVec<T>();
      _ops = &opsFor<T>();
    }
    asVectorUnchecked<T>().resize(length);
  }

  /**
   * Resizes the column in-place using its currently bound type (no-op if untyped).
   * @param length New element count.
   */
  void resize(size_t length) {
    if (_ops != nullptr) {
      _ops->resize(_storage, length);
    }
  }

  /**
   * Returns the raw element count of the underlying vector (0 if untyped).
   * @return Element count.
   */
  [[nodiscard]] size_t size() const noexcept { return _ops != nullptr ? _ops->size(_storage) : 0; }

  /**
   * Clears all elements while preserving the bound type and allocated capacity.
   */
  void clear() noexcept {
    if (_ops != nullptr) {
      _ops->clear(_storage);
    }
  }

  /**
   * Shrinks the column to newSize if it currently holds more than newSize elements.
   * @param newSize Maximum allowed size.
   */
  void popBackTo(size_t newSize) {
    if (_ops != nullptr) {
      _ops->popBackTo(_storage, newSize);
    }
  }

  /**
   * Swaps elements at indices a and b if both are within the column's current size.
   * @param a First index.
   * @param b Second index.
   */
  void swapElements(size_t a, size_t b) {
    if (_ops != nullptr) {
      _ops->swapElements(_storage, a, b);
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
    if (count == 0 or other._ops == nullptr) {
      return;
    }
    if (_ops == nullptr) {
      other._ops->defaultConstruct(_storage);
      _ops = other._ops;
    } else if (not sameType(_ops, other._ops)) {
      if (oldSize == 0) {
        reset();
        other._ops->defaultConstruct(_storage);
        _ops = other._ops;
      } else {
        utils::ExceptionHandler::exception(
            "SoA::append: Cannot append extra column of type '{}' into extra column of type '{}'.",
            other._ops->type->name(), _ops->type->name());
      }
    }
    _ops->appendRange(_storage, other._storage, startIndex, count, oldSize, selfAlias);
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
    if (_ops == nullptr) {
      ::new (_storage) AlignedVec<T>();
      _ops = &opsFor<T>();
    } else if (not isType<T>()) {
      utils::ExceptionHandler::exception("SoA::extraPush: Type mismatch (column holds '{}', attempted to push '{}').",
                                         _ops->type->name(), typeid(T).name());
    }
    auto &vec = asVectorUnchecked<T>();
    vec.push_back(value);
    return vec.size();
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
    return asVectorUnchecked<T>().data();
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
    return asVectorUnchecked<T>().data();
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
    if (_ops == nullptr) {
      return {};
    }
    if (not isType<T>()) {
      utils::ExceptionHandler::exception("SoA::extraColumn: Type mismatch (column holds '{}', requested '{}').",
                                         _ops->type->name(), typeid(T).name());
    }
    const auto &vec = asVectorUnchecked<T>();
    return {vec.data(), std::min(vec.size(), maxCount)};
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
    if (_ops == nullptr) {
      throw std::out_of_range("SoA::extraRead: extra column is not allocated.");
    }
    if (not isType<T>()) {
      utils::ExceptionHandler::exception("SoA::extraRead: Type mismatch (column holds '{}', requested '{}').",
                                         _ops->type->name(), typeid(T).name());
    }
    return asVectorUnchecked<T>().at(index);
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
    if (_ops == nullptr) {
      throw std::out_of_range("SoA::extraWrite: extra column is not allocated.");
    }
    if (not isType<T>()) {
      utils::ExceptionHandler::exception("SoA::extraWrite: Type mismatch (column holds '{}', attempted to write '{}').",
                                         _ops->type->name(), typeid(T).name());
    }
    asVectorUnchecked<T>().at(index) = value;
  }

 private:
  alignas(StorageAlign) std::byte _storage[StorageSize]{};
  const Ops *_ops{nullptr};
};

}  // namespace autopas::internal
