/**
 * @file Functor.h
 *
 * @date 17 Jan 2018
 * @author tchipevn
 */

#pragma once

#include <array>
#include <tuple>
#include <type_traits>
#include <utility>

#include "autopas/options/DataLayoutOption.h"
#include "autopas/options/VectorizationPatternOption.h"
#include "autopas/utils/AlignedAllocator.h"
#include "autopas/utils/AutoPasMacros.h"
#include "autopas/utils/SoAView.h"
#include "autopas/utils/logging/FLOPLogger.h"

namespace autopas {

/**
 * Newton 3 modes for the Functor.
 */
enum class FunctorN3Modes {
  Newton3Only,
  Newton3Off,
  Both,
};

namespace internal {

/**
 * Helper trait to deduce the tuple-like return type of F::loadExtraSoAAttributes().
 * Evaluates to std::tuple<> when HasExtra is false (i.e. F::numExtraSoAAttrs == 0).
 * @tparam Particle_T Particle type passed to loadExtraSoAAttributes().
 * @tparam F Derived functor type.
 * @tparam HasExtra True if F declares at least one extra SoA attribute.
 */
template <class Particle_T, class F, bool HasExtra = (F::numExtraSoAAttrs > 0)>
struct ExtraSoAAttrsTupleHelper {
  /// Deduced tuple-like type (empty tuple when no extra SoA attributes are declared).
  using type = std::tuple<>;
};

/**
 * Specialization of ExtraSoAAttrsTupleHelper when F declares one or more extra SoA attributes.
 * @tparam Particle_T Particle type passed to loadExtraSoAAttributes().
 * @tparam F Derived functor type.
 */
template <class Particle_T, class F>
struct ExtraSoAAttrsTupleHelper<Particle_T, F, true> {
  /// Deduced tuple-like return type of F::loadExtraSoAAttributes(const Particle_T &).
  using type = std::remove_cvref_t<decltype(std::declval<const F &>().loadExtraSoAAttributes(
      std::declval<const Particle_T &>()))>;
  static_assert(std::tuple_size_v<type> == F::numExtraSoAAttrs,
                "loadExtraSoAAttributes() must return an array/tuple of size numExtraSoAAttrs.");
};

}  // namespace internal

/**
 * Functor base class.
 * Both an array of structure (AoS) and a structure of array (SoA) are supported
 * to be used with functors.
 * Newton3: A functor does not have to implement both a newton3 and a
 * non-newton3 version. Instead you can specify, which version you use by
 * overriding allowsNonNewton3 resp. allowsNewton3
 *
 * @tparam Particle_T the type of Particle
 * @tparam CRTP_T the actual type of the functor
 */
template <class Particle_T, class CRTP_T>
class Functor {
 public:
  /**
   * Structure of the SoAs defined by the particle.
   */
  using SoAArraysType = typename Particle_T::SoAArraysType;

  /**
   * Make the Implementation type template publicly available.
   */
  using Functor_T = CRTP_T;
  /**
   * Constructor
   * @param cutoff
   */
  explicit Functor(double cutoff) : _cutoff(cutoff){};

  virtual ~Functor() = default;

  /**
   * This function is called at the start of each traversal.
   * Use it for resetting global values or initializing them.
   */
  virtual void initTraversal(){};

  /**
   * This function is called at the end of each traversal.
   * You may accumulate values in this step.
   * @param newton3
   */
  virtual void endTraversal(bool newton3){};

  /**
   * Number of base attributes defined in SoAArraysType.
   */
  static constexpr size_t NumBaseAttrs = std::tuple_size_v<SoAArraysType>;

  /**
   * SoA attribute index for a functor-specific extra column (0-based).
   * @tparam extraIndex 0-based index of the extra column.
   */
  template <size_t extraIndex>
  static constexpr size_t extraAttr = NumBaseAttrs + extraIndex;

  /**
   * Number of functor-specific extra SoA columns loaded per particle.
   * Derived functors that override this to a non-zero value must also implement a public
   * `loadExtraSoAAttributes(const Particle_T &) const` returning a tuple-like object (e.g. `std::array`, `std::tuple`,
   * or `std::pair`) of size `numExtraSoAAttrs` with element types supported by `ExtraSoAColumn`
   * (`double`, `float`, `int64_t`, `int32_t`, `uint64_t`, `uint32_t`, `uint8_t`).
   */
  static constexpr size_t numExtraSoAAttrs = 0;

  /**
   * Tuple-like return type of Functor_T::loadExtraSoAAttributes(), or std::tuple<> when numExtraSoAAttrs == 0.
   * @tparam F Functor type (defaults to CRTP Functor_T; defaulted so it is evaluated lazily once Functor_T is
   * complete).
   */
  template <typename F = Functor_T>
  using ExtraSoAAttrsTuple = typename internal::ExtraSoAAttrsTupleHelper<Particle_T, F>::type;

  /**
   * Element type of the extra SoA column at 0-based index extraIndex.
   * @tparam extraIndex 0-based index of the extra column.
   * @tparam F Functor type (defaults to CRTP Functor_T).
   */
  template <size_t extraIndex, typename F = Functor_T>
  using ExtraSoAAttrType = std::remove_cvref_t<std::tuple_element_t<extraIndex, ExtraSoAAttrsTuple<F>>>;

  /**
   * Get attributes needed for computation.
   * @return Attributes needed for computation.
   * @todo C++20: make this function virtual
   */
  constexpr static std::array<typename Particle_T::AttributeNames, 0> getNeededAttr() {
    return std::array<typename Particle_T::AttributeNames, 0>{};
  }

  /**
   * Get attributes needed for computation without N3 optimization.
   * @return Attributes needed for computation.
   * @todo C++20: make this function virtual
   */
  constexpr static auto getNeededAttr(std::false_type) { return Functor_T::getNeededAttr(); }

  /**
   * Get all SoA attribute indices needed for computation (base getNeededAttr() plus functor-specific extra columns).
   * @return Array of size_t SoA attribute indices.
   */
  constexpr static auto getAllNeededAttr() { return concatWithExtraAttrs(Functor_T::getNeededAttr()); }

  /**
   * Get all read-only SoA attribute indices needed without N3 optimization (base getNeededAttr(std::false_type) plus
   * functor-specific extra columns).
   * @return Array of size_t SoA attribute indices.
   */
  constexpr static auto getAllNeededAttr(std::false_type) {
    return concatWithExtraAttrs(Functor_T::getNeededAttr(std::false_type{}));
  }

  /**
   * Get attributes computed by this functor.
   * @return Attributes computed by this functor.
   * @todo C++20: make this function virtual
   */
  constexpr static std::array<typename Particle_T::AttributeNames, 0> getComputedAttr() {
    return std::array<typename Particle_T::AttributeNames, 0>{};
  }

  /**
   * Whether this functor supports the SortedSoAView optimization path (SoAFunctorPairSorted).
   * Derived functors that set this to true must also:
   *   1. Implement getNeededAttr() and getComputedAttr().
   *   2. Override SoAFunctorPairSorted() — the default throws.
   *   3. Only list numeric (arithmetic) types in getComputedAttr(), because SortedSoAView scatters them
   *      back to the source SoA via `+=`. Non-numeric attributes cannot be accumulated this way.
   *   4. Ensure that the semantics of every computed attribute are additive: the functor accumulates into
   *      zero-initialized buffers, and SortedSoAView adds the results back with `+=`. Attributes whose
   *      correct update requires assignment (e.g. `=`) rather than accumulation must not appear in
   *      getComputedAttr().
   */
  static constexpr bool supportsSoASorting = false;

  /**
   * Copies the AoS data of the given cell in the given soa.
   *
   * @param cell Cell from where the data is loaded.
   * @param soa  Structure of arrays where the data is copied to.
   * @param offset Offset within the SoA. The data of the cell should be added to the SoA with the specified offset.
   * @param skipSoAResize If resizing of the SoA buffers should be skipped or not. If this is called with true, it must
   * be ensured before the call that there is sufficient capacity in the SoA.
   * @note The parameter skipSoAResize is usually set to false, only for VerletListsCellBased Containers it is set to
   * true, since they resize the SoA before the call to SoALoader.
   * @tparam ParticleCell Type of the cell.
   */
  template <class ParticleCell>
  void SoALoader(ParticleCell &cell, SoA<SoAArraysType> &soa, size_t offset, bool skipSoAResize) {
    SoALoaderImpl(cell, soa, offset, skipSoAResize, std::make_index_sequence<Functor_T::getNeededAttr().size()>{},
                  std::make_index_sequence<Functor_T::numExtraSoAAttrs>{});
  }

  /**
   * Resizes the SoA buffer for all needed attributes (including functor-specific extra columns) of this functor.
   * @param soa Structure of arrays to resize.
   * @param length New size of the SoA buffer.
   */
  void resizeSoA(::autopas::SoA<SoAArraysType> &soa, size_t length) {
    resizeSoAImpl(soa, length, std::make_index_sequence<Functor_T::getNeededAttr().size()>{},
                  std::make_index_sequence<Functor_T::numExtraSoAAttrs>{});
  }

  /**
   * Copies the data stored in the soa back into the cell.
   *
   * @param cell Cell where the data should be stored.
   * @param soa  Structure of arrays from where the data is loaded.
   * @param offset Offset within the SoA. The data of the soa should be
   * extracted starting at offset.
   * @tparam ParticleCell Type of the cell.
   */
  template <typename ParticleCell>
  void SoAExtractor(ParticleCell &cell, SoA<SoAArraysType> &soa, size_t offset) {
    SoAExtractorImpl(cell, soa, offset, std::make_index_sequence<Functor_T::getComputedAttr().size()>{});
  }

  /**
   * Specifies whether the functor is capable of Newton3-like functors.
   * If the functor provides an interface to soa or aos functions that utilize
   * Newton's third law of motion (actio = reactio) to reduce the computational
   * complexity this function should return true. If this is not the case this
   * function should return false.
   * @return true if and only if this functor provides an interface to
   * Newton3-like functions.
   */
  virtual bool allowsNewton3() = 0;

  /**
   * Specifies whether the functor is capable of non-Newton3-like functors.
   * If the functor provides an interface to soa or aos functions that do not
   * utilize Newton's third law of motion (actio = reactio) this function should
   * return true. If this is not the case this function should return false.
   * @return true if and only if this functor provides an interface to functions
   * that do not utilize Newton3.
   */
  virtual bool allowsNonNewton3() = 0;

  /**
   * Specifies whether the functor is capable of using the specified Vectorization Pattern in the SoA functor.
   *
   * @note This is only relevant for SoA configurations. AoS configurations always use the not-applicable (N/A)
   * vectorization pattern, so this is never queried for AoS.
   * @param vecPattern
   * @return whether the functor is capable of using the specified Vectorization Pattern
   */
  virtual bool isVecPatternAllowed(const VectorizationPatternOption::Value vecPattern) = 0;

  /**
   * Specifies whether the functor should be considered for the auto-tuning process.
   * @return true if and only if this functor is relevant for auto-tuning.
   */
  virtual bool isRelevantForTuning() = 0;

  /**
   * Returns name of functor. Intended for use with the iteration logger, to differentiate between calls to
   * computeInteractions using different functors in the logs.
   * @return name of functor.
   */
  virtual std::string getName() = 0;

  /**
   * Getter for the functor's cutoff
   * @return
   */
  [[nodiscard]] double getCutoff() const { return _cutoff; }

  /**
   * Setter for the vectorization pattern to be used
   * @param vecPattern
   */
  virtual void setVecPattern(const VectorizationPatternOption::Value vecPattern) {}

  /**
   * Get the number of FLOPs. Implementation required if FLOPLogger used.
   *
   * If derived class provides no implementation, the FLOPLogger interprets the default numeric_limits<size_t>::max()
   * output as invalid and leaves "Not Implemented" the log.
   * @return number of FLOPs
   */
  [[nodiscard]] virtual size_t getNumFLOPs() const { return std::numeric_limits<size_t>::max(); }

  /**
   * Get the hit rate. Implementation required if FLOPLogger used.
   *
   * If derived class provides no implementation, the FLOPLogger interprets the default NaN output as invalid and
   * leaves "Not Implemented" in the log.
   *
   * @return (number of kernel calls) / (number of distance calculations)
   */
  [[nodiscard]] virtual double getHitRate() const { return std::numeric_limits<double>::quiet_NaN(); }

 private:
  /**
   * Concatenates base attribute indices with functor-specific extra column indices.
   */
  template <class AttrArray_T>
  constexpr static auto concatWithExtraAttrs(const AttrArray_T &baseAttrs) {
    constexpr size_t numBase = std::tuple_size_v<AttrArray_T>;
    constexpr size_t numExtra = Functor_T::numExtraSoAAttrs;
    std::array<size_t, numBase + numExtra> result{};
    for (size_t i = 0; i < numBase; ++i) {
      result[i] = static_cast<size_t>(baseAttrs[i]);
    }
    for (size_t i = 0; i < numExtra; ++i) {
      result[numBase + i] = NumBaseAttrs + i;
    }
    return result;
  }

  /**
   * Helper to resize SoA buffer for all needed attributes (base + typed extra columns).
   */
  template <std::size_t... BaseI, std::size_t... ExtraI>
  void resizeSoAImpl(::autopas::SoA<SoAArraysType> &soa, size_t length, std::index_sequence<BaseI...>,
                     std::index_sequence<ExtraI...>) {
    soa.template resizeArraysForAttributes<static_cast<std::size_t>(Functor_T::getNeededAttr()[BaseI])...>(length);
    if constexpr (sizeof...(ExtraI) > 0) {
      soa.template resizeExtraColumns<ExtraSoAAttrType<ExtraI>...>(length);
    }
  }

  /**
   * Implements loading of SoA buffers (base particle attributes and any functor-specific extra columns) in a single
   * pass over the cell.
   * @tparam cell_t Cell type.
   * @tparam BaseI Indices into Functor_T::getNeededAttr().
   * @tparam ExtraI Indices into functor-specific extra SoA columns (0..numExtraSoAAttrs-1).
   * @param cell Cell from where the data is loaded.
   * @param soa  Structure of arrays where the data is copied to.
   * @param offset Offset within the SoA. The data of the cell should be added to the SoA with the specified offset.
   * @param skipSoAResize If resizing of the SoA buffers should be skipped or not. If this is called with true, it must
   * be ensured before the call that there is sufficient capacity in the SoA.
   */
  template <typename cell_t, std::size_t... BaseI, std::size_t... ExtraI>
  void SoALoaderImpl(cell_t &cell, ::autopas::SoA<SoAArraysType> &soa, size_t offset, bool skipSoAResize,
                     std::index_sequence<BaseI...>, std::index_sequence<ExtraI...>) {
    if (not skipSoAResize) {
      soa.template resizeArraysForAttributes<static_cast<std::size_t>(Functor_T::getNeededAttr()[BaseI])...>(
          offset + cell.size());
      if constexpr (sizeof...(ExtraI) > 0) {
        soa.template resizeExtraColumns<ExtraSoAAttrType<ExtraI>...>(offset + cell.size());
      }
    }

    if (cell.isEmpty()) return;

    /**
     * Store the start address of all needed arrays inside the SoA buffer in tuples. This avoids unnecessary look ups
     * in the following loop.
     */
    // maybe_unused necessary because gcc doesn't understand that pointer is used later
    [[maybe_unused]] auto const basePointers =
        std::make_tuple(soa.template begin<static_cast<std::size_t>(Functor_T::getNeededAttr()[BaseI])>()...);
    [[maybe_unused]] auto const extraPointers =
        std::make_tuple(soa.template extraBegin<ExtraSoAAttrType<ExtraI>, ExtraI>()...);

    auto cellIter = cell.begin();
    // load particles in SoAs
    for (size_t i = offset; cellIter != cell.end(); ++cellIter, ++i) {
      ((std::get<BaseI>(basePointers)[i] = cellIter->template get<Functor_T::getNeededAttr()[BaseI]>()), ...);
      if constexpr (Functor_T::numExtraSoAAttrs > 0) {
        const auto extraVals = static_cast<const Functor_T *>(this)->loadExtraSoAAttributes(*cellIter);
        static_assert(std::tuple_size_v<std::remove_cvref_t<decltype(extraVals)>> == Functor_T::numExtraSoAAttrs,
                      "loadExtraSoAAttributes() must return an array/tuple of size numExtraSoAAttrs.");
        ((std::get<ExtraI>(extraPointers)[i] = std::get<ExtraI>(extraVals)), ...);
      }
    }
  }

  /**
   * Implements extraction of SoA buffers.
   * @tparam cell_t Cell type.
   * @tparam I Attribute.
   * @param cell Cell.
   * @param soa SoA buffer.
   * @param offset Offset
   */
  template <typename cell_t, std::size_t... I>
  void SoAExtractorImpl(cell_t &cell, ::autopas::SoA<SoAArraysType> &soa, size_t offset, std::index_sequence<I...>) {
    if (cell.isEmpty()) return;

    /**
     * Store the start address of all needed arrays inside the SoA buffer in a tuple. This avoids unnecessary look ups
     * in the following loop.
     */
    // maybe_unused necessary because gcc doesn't understand that pointer is used later
    [[maybe_unused]] auto const pointer = std::make_tuple(soa.template begin<Functor_T::getComputedAttr()[I]>()...);

    auto cellIter = cell.begin();
    // write values in SoAs back to particles
    for (size_t i = offset; cellIter != cell.end(); ++cellIter, ++i) {
      /**
       * The following statement writes the value of all attributes defined in computedAttr back into the particle.
       * I represents the index inside computedAttr.
       * The whole expression is folded sizeof...(I) times over the comma operator. E.g. like this
       * (std::index_sequence<I...> = 0, 1):
       * (cellIter->template set<Functor_T::getComputedAttr()[0]>(std::get<0>(pointer)[i]),
       * cellIter->template set<Functor_T::getComputedAttr()[1]>(std::get<1>(pointer)[i]))
       */
      (cellIter->template set<Functor_T::getComputedAttr()[I]>(std::get<I>(pointer)[i]), ...);
    }
  }

  double _cutoff;
};

}  // namespace autopas