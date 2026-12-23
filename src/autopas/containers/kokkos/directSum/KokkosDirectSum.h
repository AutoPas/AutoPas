/**
 * @file KokkosDirectSum.h
 * @date 31 October 2025
 * @author Luis Gall
 */

#pragma once

#include <Kokkos_Core.hpp>

#include "autopas/containers/ParticleContainerInterface.h"
#include "autopas/containers/kokkos/KokkosParticleContainerInterface.h"
#include "autopas/containers/kokkos/directSum/traversals/DsKokkosTraversalInterface.h"
#include "autopas/utils/kokkos/KokkosList.h"
#include "autopas/utils/ArrayMath.h"
#include "autopas/iterators/ContainerIterator.h"

namespace autopas {

/**
 * This class stores all owned particles in a single list (meaning no cells or spatial decomposition)
 * The particle interactions are calculated directly, such that each particle interacts with every other particle
 * As a consequence, we discourage the use of this container for larger numbers of particles
 *
 * So far, the surrounding volume is not decomposed and also stored in a single list of particles (this can be subject
 * to change in future implementations)
 *
 * The most interesting feature of this class is that it allows to store particle data also in the SoA format and not
 * only AoS. For further information, we refer to the KokkosList class
 *
 * @tparam Particle_T AoS Particle type that is used with this container
 */
template <class Particle_T>
class KokkosDirectSum : public ParticleContainerInterface<Particle_T>, public KokkosParticleContainerInterface {
 public:
  KokkosDirectSum(DataLayoutOption dataLayout, const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                  double cutoff, double skin)
      : ParticleContainerInterface<Particle_T>(skin),
        _boxMin(boxMin),
        _boxMax(boxMax),
        _dataLayout(dataLayout),
        _ownedParticles(dataLayout, 0),
        _haloParticles(dataLayout, 0),
        _cutoff(cutoff) {}

  [[nodiscard]] ContainerOption getContainerType() const override { return ContainerOption::kokkosDirectSum; }

  void reserve(size_t numParticles, size_t numParticlesHaloEstimate) override {
    _ownedParticles.resize(numParticles);
    _haloParticles.resize(numParticlesHaloEstimate);
  }

  bool updateHaloParticle(const Particle_T &haloParticle) override {
    // TODO: implement
    return false;
  }

  void deleteHaloParticles() override { _haloParticles.clear(); }

  void deleteAllParticles() override {
    _haloParticles.clear();
    _ownedParticles.clear();
  }

  size_t getNumberOfParticles(IteratorBehavior behavior = IteratorBehavior::owned) const override {
    // TODO: implement loop over all particles to check which satisfy the behavior
    return -1;
  }

  /**
   * Get the total number of particles saved in the container (owned + halo + dummy).
   * @return Number of particles saved in the container (owned + halo + dummy).
   */
  size_t size() const override { return _haloParticles.size() + _ownedParticles.size(); }

  void rebuildNeighborLists(TraversalInterface *) override {
    // No-op since there are no lists to be rebuilt
  }

  void computeInteractions(TraversalInterface *traversal) override {
    prepareTraversal(*traversal);
    traversal->initTraversal();
    traversal->traverseParticles();
    traversal->endTraversal();
  }

  void setAoSSortingThresholds(std::shared_ptr<const SortingThresholdInfoInterface> aosSortingThresholds) override {
    // TODO: implement
  }

  void setSoASortingThresholds(std::shared_ptr<const SortingThresholdInfoInterface> soaSortingThresholds) override {
    // TODO: implement
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getBoxMax()
   */
  [[nodiscard]] const std::array<double, 3> &getBoxMax() const final { return _boxMax; }

  /**
   * @copydoc autopas::ParticleContainerInterface::getBoxMin()
   */
  [[nodiscard]] const std::array<double, 3> &getBoxMin() const final { return _boxMin; }

  /**
   * @copydoc autopas::ParticleContainerInterface::getCutoff()
   */
  [[nodiscard]] double getCutoff() const final { return _cutoff; }

  /**
   * @copydoc autopas::ParticleContainerInterface::setCutoff()
   */
  void setCutoff(double cutoff) final { _cutoff = cutoff; }

  /**
   * @copydoc autopas::ParticleContainerInterface::getInteractionLength()
   */
  [[nodiscard]] double getInteractionLength() const final {
    return _cutoff + ParticleContainerInterface<Particle_T>::_skin;
  }
  /**
   * Returns the verlet Skin length
   * @return _skin
   */
  [[nodiscard]] double getVerletSkin() const final { return ParticleContainerInterface<Particle_T>::_skin; }

  [[nodiscard]] std::vector<Particle_T> updateContainer(bool keepNeighborListsValid) override {
    // TODO: implement
    return {};
  }

  [[nodiscard]] TraversalSelectorInfo getTraversalSelectorInfo() const override {
    using namespace autopas::utils::ArrayMath::literals;

    return TraversalSelectorInfo{
        // KokkosDs container can be viewed as 3x3x3 grid with all the halo cells being combined
        {3, 3, 3},
        _cutoff,
        this->getBoxMax() - this->getBoxMin(),
        0};
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::begin()
   */
  [[nodiscard]] ContainerIterator<Particle_T, true, false> begin(
      IteratorBehavior behavior = IteratorBehavior::ownedOrHalo,
      utils::optRef<typename ContainerIterator<Particle_T, true, false>::ParticleVecType> additionalVectors =
          std::nullopt) override {

    // Data needs to be available on the Host and in AoS format, convertTo takes care of the sync to Host
    _ownedParticles.template convertTo<utils::kokkos::HostExecSpace, false>(DataLayoutOption::aos);
    _haloParticles.template convertTo<utils::kokkos::HostExecSpace, false>(DataLayoutOption::aos);

    return ContainerIterator<Particle_T, true, false>(*this, behavior, additionalVectors);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::begin()
   */
  [[nodiscard]] ContainerIterator<Particle_T, false, false> begin(
      IteratorBehavior behavior = IteratorBehavior::ownedOrHalo,
      utils::optRef<typename ContainerIterator<Particle_T, false, false>::ParticleVecType> additionalVectors =
          std::nullopt) const override {
    utils::ExceptionHandler::exception("const begin() is not supported for the KokkosDirectSum container");
  }

  /**
   * @copydoc LinkedCells::forEach()
   */
  template <typename Lambda>
  void forEach(Lambda, IteratorBehavior) {
    utils::ExceptionHandler::exception(
        "forEach() is not supported for the KokkosDirectSum container, use kokkosForEach instead");
  }

  /**
   * @copydoc LinkedCells::reduce()
   */
  template <typename Lambda, typename A>
  void reduce(Lambda, A &, IteratorBehavior) {
    utils::ExceptionHandler::exception(
        "forEach() is not supported for the KokkosDirectSum container, use kokkosReduce instead");
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getRegionIterator()
   */
  [[nodiscard]] ContainerIterator<Particle_T, true, true> getRegionIterator(
      const std::array<double, 3> &lowerCorner, const std::array<double, 3> &higherCorner, IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, true, true>::ParticleVecType> additionalVectors =
          std::nullopt) override {

    // Data needs to be available on the Host and in AoS format, convertTo takes care of the sync to Host
    _ownedParticles.template convertTo<utils::kokkos::HostExecSpace, false>(DataLayoutOption::aos);
    _haloParticles.template convertTo<utils::kokkos::HostExecSpace, false>(DataLayoutOption::aos);

    return ContainerIterator<Particle_T, true, true>(*this, behavior, additionalVectors, lowerCorner, higherCorner);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getRegionIterator()
   */
  [[nodiscard]] ContainerIterator<Particle_T, false, true> getRegionIterator(
      const std::array<double, 3> &lowerCorner, const std::array<double, 3> &higherCorner, IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, false, true>::ParticleVecType> additionalVectors =
          std::nullopt) const override {
    utils::ExceptionHandler::exception("const getRegionIterator() is not supported for the KokkosDirectSum container");
  }

  /**
   * @copydoc LinkedCells::forEachInRegion()
   */
  template <typename Lambda>
  void forEachInRegion(Lambda, const std::array<double, 3> &, const std::array<double, 3> &, IteratorBehavior) {
    utils::ExceptionHandler::exception(
        "forEachInRegion() is not supported for the KokkosDirectSum container, use kokkosForEachInRegion instead");
  }

  /**
   * @copydoc LinkedCells::reduceInRegion()
   */
  template <typename Lambda, typename A>
  void reduceInRegion(Lambda reduceLambda, A &result, const std::array<double, 3> &lowerCorner,
                      const std::array<double, 3> &higherCorner, IteratorBehavior behavior) {
    utils::ExceptionHandler::exception(
        "reduceInRegion() is not supported for the KokkosDirectSum container, use kokkosReduceInRegion instead");
  }

  std::tuple<const Particle_T *, size_t, size_t> getParticle(size_t cellIndex, size_t particleIndex,
                                                             IteratorBehavior iteratorBehavior,
                                                             const std::array<double, 3> &boxMin,
                                                             const std::array<double, 3> &boxMax) const override {
    return getParticleImpl<true>(cellIndex, particleIndex, iteratorBehavior,  boxMin, boxMax);
  }

  std::tuple<const Particle_T *, size_t, size_t> getParticle(size_t cellIndex, size_t particleIndex,
                                                             IteratorBehavior iteratorBehavior) const override {
    constexpr std::array<double, 3> boxMin{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(),
                                           std::numeric_limits<double>::lowest()};
    constexpr std::array<double, 3> boxMax{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                                           std::numeric_limits<double>::max()};
    return getParticleImpl<false>(cellIndex, particleIndex, iteratorBehavior, boxMin, boxMax);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::deleteParticle()
   */
  void deleteParticle(Particle_T &particle) override {
    utils::ExceptionHandler::exception(
        "deleteParticle(Particle_T&) is not supported for the KokkosDirectSum container. Use the ContainerIterator-based deletion instead.");
  }

  /**
   * This function must only be used from within the ContainerIterator.
   * It assumes that the particles are synced to the host.
   * @param cellIndex
   * @param particleIndex
   */
  void deleteParticle(size_t cellIndex, size_t particleIndex) override {

    if (cellIndex > 1) {
      return;
    }

    auto& list = cellIndex == 0 ? _ownedParticles : _haloParticles;
    if (particleIndex >= list.size()) {
      // requested particle does not exist in the list
      return;
    }

    list.template operator()<Particle_T::AttributeNames::ownershipState, false>(particleIndex) = OwnershipState::dummy;
    list.template modify<utils::kokkos::HostExecSpace, Particle_T::AttributeNames::ownershipState>();
  }

  void initiateContainerLayoutConversion() override {
    // This is called once the ContainerIterator finishes the iteration (begin or getRegionIterator) when isValid() is
    // false Consequently, the initial data layout has to be restored
    if (_dataLayout != DataLayoutOption::aos) {
      _ownedParticles.template convertTo<utils::kokkos::HostExecSpace, false>(_dataLayout);
    }
  };

 protected:
  void addParticleImpl(const Particle_T &particle) override {
    std::lock_guard<AutoPasLock> guard{ownedLock};
    _ownedParticles.addParticle(particle);
  }

  void addHaloParticleImpl(const Particle_T &particle) override {
    std::lock_guard<AutoPasLock> guard{haloLock};
    _haloParticles.addParticle(particle);
  }

 private:
  /**
   * Container specific implementation for getParticle. See ParticleContainerInterface::getParticle().
   * This function assumes that _ownedParticles and _haloParticles are synced to the Host space and converted to aos
   *
   * @tparam regionIter
   * @param cellIndex
   * @param particleIndex
   * @param iteratorBehavior
   * @param boxMin
   * @param boxMax
   * @return tuple<ParticlePointer, CellIndex, ParticleIndex>
   */
  template <bool regionIter>
  std::tuple<const Particle_T *, size_t, size_t> getParticleImpl(size_t cellIndex, size_t particleIndex,
                                                                 IteratorBehavior iteratorBehavior,
                                                                 const std::array<double, 3> &boxMin,
                                                                 const std::array<double, 3> &boxMax) const {

    // Near 1:1 clone of DirectSum::getParticleImpl

    // first and last relevant cell index
    const auto [startCellIndex, endCellIndex] = [&]() -> std::tuple<size_t, size_t> {
      // shortcuts to limit the iterator to only part of the domain.
      if (not(iteratorBehavior & IteratorBehavior::halo)) {
        // only owned region
        return {0, 0};
      }
      if (not(iteratorBehavior & IteratorBehavior::owned)) {
        // only halo region
        return {1, 1};
      }
      if constexpr (regionIter) {
        // if the region lies fully within the container only look at the owned cell
        if (utils::ArrayMath::less(this->getBoxMin(), boxMin) and utils::ArrayMath::less(boxMax, this->getBoxMax())) {
          return {0, 0};
        }
      }
      // all cells
      return {0, 1};
    }();

    // if we are at the start of an iteration determine this thread's cell index
    if (cellIndex == 0 and particleIndex == 0) {
      cellIndex =
          startCellIndex + ((iteratorBehavior & IteratorBehavior::forceSequential) ? 0 : autopas_get_thread_num());
    }

    // abort if the index is out of bounds, we only have one halo list and one owned list
    if (cellIndex >= 2) {
      return {nullptr, 0, 0};
    }

    size_t sizeToCheck = (cellIndex == 0) ? _ownedParticles.size() : _haloParticles.size();
    const auto &viewToCheck = (cellIndex == 0) ? _ownedParticles.getAoS() : _haloParticles.getAoS();

    // check the data behind the indices
    if (particleIndex >= sizeToCheck or
        not containerIteratorUtils::particleFulfillsIteratorRequirements<regionIter>(
            viewToCheck.getView().view_host()(particleIndex), iteratorBehavior, boxMin, boxMax)) {
      // either advance them to something interesting or invalidate them.
      std::tie(cellIndex, particleIndex) =
          advanceIteratorIndices<regionIter>(cellIndex, particleIndex, iteratorBehavior, boxMin, boxMax);
    }

    // shortcut if the given index doesn't exist
    if (cellIndex >= 2) {
      return {nullptr, 0, 0};
    }

    const auto &viewToExtract = (cellIndex == 0) ? _ownedParticles.getAoS() : _haloParticles.getAoS();
    const Particle_T *retPtr = &(viewToExtract.getView().view_host()(particleIndex));

    return {retPtr, cellIndex, particleIndex};
  }

  /**
   * Given a pair of cell-/particleIndex and iterator restrictions either returns the next indices that match these
   * restrictions or indices that are out of bounds (e.g. cellIndex >= cells.size())
   * @tparam regionIter
   * @param cellIndex
   * @param particleIndex
   * @param iteratorBehavior
   * @param boxMin
   * @param boxMax
   * @return tuple<cellIndex, particleIndex>
   */
  template <bool regionIter>
  std::tuple<size_t, size_t> advanceIteratorIndices(size_t cellIndex, size_t particleIndex,
                                                    IteratorBehavior iteratorBehavior,
                                                    const std::array<double, 3> &boxMin,
                                                    const std::array<double, 3> &boxMax) const {
    // Find the indices for the next particle
    const size_t stride = (iteratorBehavior & IteratorBehavior::forceSequential) ? 1 : autopas_get_num_threads();

    do {
      // advance to the next particle
      ++particleIndex;

      // If this breaches the end of a cell, find the next non-empty cell and reset particleIndex.
      while (particleIndex >= (cellIndex == 0 ? _ownedParticles.size() : _haloParticles.size())) {
        cellIndex += stride;
        particleIndex = 0;
        // If there are no more reasonable cells return invalid indices.
        if (cellIndex > ((not(iteratorBehavior & IteratorBehavior::halo)) ? 0 : 1)) {
          return {std::numeric_limits<decltype(cellIndex)>::max(), std::numeric_limits<decltype(particleIndex)>::max()};
        }
      }
    } while (not containerIteratorUtils::particleFulfillsIteratorRequirements<regionIter>(
        ((cellIndex == 0) ? _ownedParticles.getAoS().getView().view_host()(particleIndex)
                          : _haloParticles.getAoS().getView().view_host()(particleIndex)),
        iteratorBehavior, boxMin, boxMax));

    // the indices returned at this point should always be valid
    return {cellIndex, particleIndex};
  }

  /**
   * Checks if a given traversal is allowed for KokkosDirectSum and sets it up for the force interactions.
   * This includes passing the Kokkos Lists for owned and halo particles to the traversal.
   * @tparam Traversal Traversal type. E.g. pairwise, triwise
   * @param traversal
   */
  template <typename Traversal>
  void prepareTraversal(Traversal &traversal) {
    auto *kokkosDsTraversal = dynamic_cast<DsKokkosTraversalInterfaceBase<Particle_T> *>(&traversal);

    if (kokkosDsTraversal) {
      kokkosDsTraversal->setOwnedParticles(_ownedParticles);
      kokkosDsTraversal->setHaloParticles(_haloParticles);
    } else {
      utils::ExceptionHandler::exception(
          "The selected traversal is not compatible with the KokkosDirectSum container. TraversalID: {}",
          traversal.getTraversalType());
    }
  }

  mutable AutoPasLock ownedLock{};
  mutable AutoPasLock haloLock{};

  DataLayoutOption _dataLayout{DataLayoutOption::soa};
  utils::kokkos::KokkosList<Particle_T> _ownedParticles{};
  utils::kokkos::KokkosList<Particle_T> _haloParticles{};
  std::array<double, 3> _boxMin{};
  std::array<double, 3> _boxMax{};
  double _cutoff{};
};
}  // namespace autopas