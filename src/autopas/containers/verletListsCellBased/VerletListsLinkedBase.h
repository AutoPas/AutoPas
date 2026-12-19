/**
 * @file VerletListsLinkedBase.h
 * @author nguyen
 * @date 17.12.18
 */

#pragma once

#include "autopas/containers/LeavingParticleCollector.h"
#include "autopas/containers/ParticleContainerInterface.h"
#include "autopas/containers/linkedCells/LinkedCells.h"
#include "autopas/utils/ArrayMath.h"
#include "autopas/utils/markParticleAsDeleted.h"

namespace autopas {

/**
 * Base class for Verlet lists which use an underlying linked cells container.
 * Implementation have to use a constant cutoff radius of the interaction.
 * Cells are created using a cell size of at least cutoff + skin radius.
 * @tparam Particle_T
 */
template <class Particle_T>
class VerletListsLinkedBase : public ParticleContainerInterface<Particle_T> {
 public:
  /**
   * Type of the Particle.
   */
  using ParticleType = Particle_T;

  /**
   * Type of the ParticleCell used by the underlying linked cells.
   */
  using ParticleCellType = typename LinkedCells<Particle_T>::ParticleCellType;

  /**
   * Constructor of the VerletListsLinkedBase class.
   * The neighbor lists are build using a search radius of cutoff + skin.LinkedParticleCell::Particle_T
   * *rebuildFrequency
   * @param boxMin the lower corner of the domain
   * @param boxMax the upper corner of the domain
   * @param cutoff the cutoff radius of the interaction
   * @param skin   the skin radius
   * @param cellSizeFactor cell size factor relative to cutoff. Verlet lists are only implemented for values >= 1.0
   */
  VerletListsLinkedBase(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax, const double cutoff,
                        const double skin, const double cellSizeFactor)
      : ParticleContainerInterface<Particle_T>(skin),
        _linkedCells(boxMin, boxMax, cutoff, skin, std::max(1.0, cellSizeFactor)) {
    if (cellSizeFactor < 1.0) {
      // Throw exception - this config should have been caught by LogicHandler. Note: This is not a fundamental issue
      // with the algorithm but simply has not been implemented.
      utils::ExceptionHandler::exception(
          "Trying to construct a VerletListsLinkedBase with CSF < 1.0! This should never occur as the LogicHandler "
          "should reject this (as Configuration::hasCompatibleValues should return false).");
    }
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::setAoSSortingThresholds()
   * This container does not use a CellFunctor, so the function has no effect here.
   */
  void setAoSSortingThresholds(std::shared_ptr<const SortingThresholdInfoInterface> aosSortingThresholds) override {}

  /**
   * @copydoc autopas::ParticleContainerInterface::setSoASortingThresholds()
   * This container does not use a CellFunctor, so the function has no effect here.
   */
  void setSoASortingThresholds(std::shared_ptr<const SortingThresholdInfoInterface> soaSortingThresholds) override {}

  void reserve(size_t numParticles, size_t numParticlesHaloEstimate) override {
    _linkedCells.reserve(numParticles, numParticlesHaloEstimate);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::addParticleImpl
   * @note This function invalidates the neighbor lists.
   */
  void addParticleImpl(const Particle_T &p) override {
    _neighborListIsValid.store(false, std::memory_order_relaxed);
    // position is already checked, so call impl directly.
    _linkedCells.addParticleImpl(p);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::addHaloParticleImpl
   * @note This function invalidates the neighbor lists.
   */
  void addHaloParticleImpl(const Particle_T &haloParticle) override {
    _neighborListIsValid.store(false, std::memory_order_relaxed);
    // position is already checked, so call impl directly.
    _linkedCells.addHaloParticleImpl(haloParticle);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::size()
   */
  size_t size() const override { return _linkedCells.size(); }

  /**
   * @copydoc autopas::ParticleContainerInterface::getNumberOfParticles()
   */
  [[nodiscard]] size_t getNumberOfParticles(IteratorBehavior behavior) const override {
    return _linkedCells.getNumberOfParticles(behavior);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::deleteHaloParticles
   * @note This function invalidates the neighbor lists.
   */
  void deleteHaloParticles() override {
    _neighborListIsValid.store(false, std::memory_order_relaxed);
    _linkedCells.deleteHaloParticles();
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::deleteAllParticles
   * @note This function invalidates the neighbor lists.
   */
  void deleteAllParticles() override {
    _neighborListIsValid.store(false, std::memory_order_relaxed);
    _linkedCells.deleteAllParticles();
  }

  std::tuple<const Particle_T *, size_t, size_t> getParticle(size_t cellIndex, size_t particleIndex,
                                                             IteratorBehavior iteratorBehavior,
                                                             const std::array<double, 3> &boxMin,
                                                             const std::array<double, 3> &boxMax) const override {
    return getParticleImpl<true>(cellIndex, particleIndex, iteratorBehavior, boxMin, boxMax);
  }
  std::tuple<const Particle_T *, size_t, size_t> getParticle(size_t cellIndex, size_t particleIndex,
                                                             IteratorBehavior iteratorBehavior) const override {
    // this is not a region iter hence we stretch the bounding box to the numeric max
    constexpr std::array<double, 3> boxMin{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(),
                                           std::numeric_limits<double>::lowest()};

    constexpr std::array<double, 3> boxMax{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                                           std::numeric_limits<double>::max()};
    return getParticleImpl<false>(cellIndex, particleIndex, iteratorBehavior, boxMin, boxMax);
  }

  /**
   * Container specific implementation for getParticle. See ParticleContainerInterface::getParticle().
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
    return _linkedCells.template getParticleImpl<regionIter>(cellIndex, particleIndex, iteratorBehavior, boxMin,
                                                             boxMax);
  }

  void deleteParticle(Particle_T &particle) override {
    // This function doesn't actually delete anything as it would mess up the references in the lists.
    internal::markParticleAsDeleted(particle);
  }

  void deleteParticle(size_t cellIndex, size_t particleIndex) override {
    // This function doesn't actually delete anything as it would mess up the references in the lists.
    internal::markParticleAsDeleted(this->_linkedCells.getCells()[cellIndex][particleIndex]);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::updateContainer()
   * @note This function invalidates the neighbor lists.
   */
  [[nodiscard]] std::vector<Particle_T> updateContainer(bool keepNeighborListsValid) override {
    if (keepNeighborListsValid) {
      return autopas::LeavingParticleCollector::collectParticlesAndMarkNonOwnedAsDummy(_linkedCells);
    }
    _neighborListIsValid.store(false, std::memory_order_relaxed);
    return _linkedCells.updateContainer(false);
  }

  /**
   * Searches the provided halo particle and updates the found particle.
   * Searches for the provided particle within the halo cells of the container
   * and overwrites the found particle with the provided particle.
   * @param haloParticle
   * @return true if a particle was found and updated, false if it was not found.
   */
  bool updateHaloParticle(const Particle_T &haloParticle) override {
    const auto skinHalf = 0.5 * this->getVerletSkin();
    const bool updateSuccessful = _linkedCells.getCellBlock().updateHaloParticle(haloParticle, skinHalf);
    if (updateSuccessful) {
      return true;
    }
    AutoPasLog(TRACE,
               "updateHaloParticle was not able to update particle at "
               "[{}, {}, {}]",
               haloParticle.getR()[0], haloParticle.getR()[1], haloParticle.getR()[2]);
    return false;
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::begin()
   */
  [[nodiscard]] ContainerIterator<Particle_T, true, false> begin(
      IteratorBehavior behavior = IteratorBehavior::ownedOrHalo,
      utils::optRef<typename ContainerIterator<Particle_T, true, false>::ParticleVecType> additionalVectors =
          std::nullopt) override {
    return _linkedCells.begin(behavior, additionalVectors);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::begin()
   */
  [[nodiscard]] ContainerIterator<Particle_T, false, false> begin(
      IteratorBehavior behavior = IteratorBehavior::ownedOrHalo,
      utils::optRef<typename ContainerIterator<Particle_T, false, false>::ParticleVecType> additionalVectors =
          std::nullopt) const override {
    return _linkedCells.begin(behavior, additionalVectors);
  }

  /**
   * @copydoc autopas::LinkedCells::forEach()
   */
  template <typename Lambda>
  void forEach(Lambda forEachLambda, IteratorBehavior behavior) {
    return _linkedCells.forEach(forEachLambda, behavior);
  }

  /**
   * @copydoc forEach()
   * @note const version
   */
  template <typename Lambda>
  void forEach(Lambda forEachLambda, IteratorBehavior behavior) const {
    return _linkedCells.forEach(forEachLambda, behavior);
  }

  /**
   * @copydoc autopas::LinkedCells::reduce()
   */
  template <typename Lambda, typename A>
  void reduce(Lambda reduceLambda, A &result, IteratorBehavior behavior) {
    return _linkedCells.reduce(reduceLambda, result, behavior);
  }

  /**
   * @copydoc reduce()
   * @note const version
   */
  template <typename Lambda, typename A>
  void reduce(Lambda reduceLambda, A &result, IteratorBehavior behavior) const {
    return _linkedCells.reduce(reduceLambda, result, behavior);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getRegionIterator()
   */
  [[nodiscard]] ContainerIterator<Particle_T, true, true> getRegionIterator(
      const std::array<double, 3> &lowerCorner, const std::array<double, 3> &higherCorner, IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, true, true>::ParticleVecType> additionalVectors =
          std::nullopt) override {
    return _linkedCells.getRegionIterator(lowerCorner, higherCorner, behavior, additionalVectors);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getRegionIterator()
   */
  [[nodiscard]] ContainerIterator<Particle_T, false, true> getRegionIterator(
      const std::array<double, 3> &lowerCorner, const std::array<double, 3> &higherCorner, IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, false, true>::ParticleVecType> additionalVectors =
          std::nullopt) const override {
    return _linkedCells.getRegionIterator(lowerCorner, higherCorner, behavior, additionalVectors);
  }

  /**
   * @copydoc autopas::LinkedCells::forEachInRegion()
   */
  template <typename Lambda>
  void forEachInRegion(Lambda forEachLambda, const std::array<double, 3> &lowerCorner,
                       const std::array<double, 3> &higherCorner, IteratorBehavior behavior) {
    _linkedCells.forEachInRegion(forEachLambda, lowerCorner, higherCorner, behavior);
  }

  /**
   * @copydoc forEachInRegion()
   * @note const version
   */
  template <typename Lambda>
  void forEachInRegion(Lambda forEachLambda, const std::array<double, 3> &lowerCorner,
                       const std::array<double, 3> &higherCorner, IteratorBehavior behavior) const {
    _linkedCells.forEachInRegion(forEachLambda, lowerCorner, higherCorner, behavior);
  }

  /**
   * @copydoc autopas::LinkedCells::reduceInRegion()
   */
  template <typename Lambda, typename A>
  void reduceInRegion(Lambda reduceLambda, A &result, const std::array<double, 3> &lowerCorner,
                      const std::array<double, 3> &higherCorner, IteratorBehavior behavior) {
    _linkedCells.reduceInRegion(reduceLambda, result, lowerCorner, higherCorner, behavior);
  }

  /**
   * @copydoc reduceInRegion()
   * @note const version
   */
  template <typename Lambda, typename A>
  void reduceInRegion(Lambda reduceLambda, A &result, const std::array<double, 3> &lowerCorner,
                      const std::array<double, 3> &higherCorner, IteratorBehavior behavior) const {
    _linkedCells.reduceInRegion(reduceLambda, result, lowerCorner, higherCorner, behavior);
  }

  /**
   * Get the dimension of the used cellblock including the haloboxes.
   * @return the dimensions of the used cellblock
   */
  [[nodiscard]] const std::array<std::size_t, 3> &getCellsPerDimension() const {
    return _linkedCells.getCellBlock().getCellsPerDimensionWithHalo();
  }

  /**
   * Generates a traversal selector info for this container.
   * @return Traversal selector info for this container.
   */
  [[nodiscard]] TraversalSelectorInfo getTraversalSelectorInfo() const override {
    return TraversalSelectorInfo(this->_linkedCells.getCellBlock().getCellsPerDimensionWithHalo(),
                                 this->getInteractionLength(), this->_linkedCells.getCellBlock().getCellLength(), 0);
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getBoxMax()
   */
  [[nodiscard]] const std::array<double, 3> &getBoxMax() const final { return _linkedCells.getBoxMax(); }

  /**
   * @copydoc autopas::ParticleContainerInterface::getBoxMin()
   */
  [[nodiscard]] const std::array<double, 3> &getBoxMin() const final { return _linkedCells.getBoxMin(); }

  /**
   * @copydoc autopas::ParticleContainerInterface::getCutoff()
   */
  [[nodiscard]] double getCutoff() const final { return _linkedCells.getCutoff(); }

  /**
   * @copydoc autopas::ParticleContainerInterface::setCutoff()
   */
  void setCutoff(double cutoff) final { _linkedCells.setCutoff(cutoff); }

  /**
   * @copydoc autopas::ParticleContainerInterface::getVerletSkin()
   */
  [[nodiscard]] double getVerletSkin() const final { return _linkedCells.getVerletSkin(); }

  /**
   * @copydoc autopas::ParticleContainerInterface::getInteractionLength()
   */
  [[nodiscard]] double getInteractionLength() const final { return _linkedCells.getInteractionLength(); }

 protected:
  /// internal linked cells storage, handles Particle storage and used to build verlet lists
  LinkedCells<Particle_T> _linkedCells;

  /// specifies if the neighbor list is currently valid
  std::atomic<bool> _neighborListIsValid{false};

  /// specifies if the current verlet list was built for newton3
  bool _verletBuiltNewton3{false};
};

}  // namespace autopas
