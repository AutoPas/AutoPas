/**
 * @file Octree.h
 *
 * @author Johannes Spies
 * @date 09.04.2021
 */

#pragma once

#include <cstdio>
#include <list>
#include <stack>

#include "autopas/cells/FullParticleCell.h"
#include "autopas/containers/CellBasedParticleContainer.h"
#include "autopas/containers/CellBorderAndFlagManager.h"
#include "autopas/containers/LeavingParticleCollector.h"
#include "autopas/containers/cellTraversals/CellTraversal.h"
#include "autopas/containers/octree/OctreeLeafNode.h"
#include "autopas/containers/octree/OctreeNodeInterface.h"
#include "autopas/containers/octree/OctreeNodeWrapper.h"
#include "autopas/containers/octree/traversals/OTTraversalInterface.h"
#include "autopas/iterators/ContainerIterator.h"
#include "autopas/utils/ParticleCellHelpers.h"
#include "autopas/utils/inBox.h"
#include "autopas/utils/logging/OctreeLogger.h"
#include "autopas/utils/markParticleAsDeleted.h"

namespace autopas {

/**
 * The octree is a CellBasedParticleContainer that consists internally of two octrees. One for owned and one for halo
 * particles. It abuses the CellBasedParticleContainer::_cell vector to hold the root nodes for each.
 *
 * The tree consists of OctreeNodeWrapper objects, which
 *
 * @note Octree has a particular to interpret the index of the ContainerIterator. For details see getParticleImpl().
 *
 * @tparam Particle_T
 */
template <class Particle_T>
class Octree : public CellBasedParticleContainer<OctreeNodeWrapper<Particle_T>>,
               public internal::CellBorderAndFlagManager {
 public:
  /**
   * The particle cell used in this CellBasedParticleContainer
   */
  using ParticleCellType = OctreeNodeWrapper<Particle_T>;

  /**
   * The particle type used in this container.
   */
  using ParticleType = typename ParticleCellType::ParticleType;

  /**
   * This particle container contains two cells. Both cells are octrees.
   * - this->_cells[CellTypes::OWNED] yields the octree that contains all owned particles
   * - this->_cells[CellTypes::HALO] yields the octree that contains all halo particles
   */
  enum CellTypes : int { OWNED = 0, HALO = 1 };

  /**
   * A cell index that is definitely always invalid.
   */
  constexpr static size_t invalidCellIndex = 9;

  /**
   * Construct a new octree with two sub-octrees: One for the owned particles and one for the halo particles.
   * @param boxMin The minimum coordinate of the enclosing box
   * @param boxMax The maximum coordinate of the enclosing box
   * @param cutoff The cutoff radius
   * @param skin The skin radius
   * @param cellSizeFactor The cell size factor
   * @param aosSortingThresholdFallback The threshold for AoS sorting.
   * @param soaSortingThresholdFallback Sum of the SoA buffer sizes of two cells from which SoA sorting should be
   * enabled.
   */
  Octree(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax, const double cutoff,
         const double skin, const double cellSizeFactor, const size_t aosSortingThresholdFallback,
         const size_t soaSortingThresholdFallback)
      : CellBasedParticleContainer<ParticleCellType>(boxMin, boxMax, cutoff, skin, aosSortingThresholdFallback,
                                                     soaSortingThresholdFallback) {
    using namespace autopas::utils::ArrayMath::literals;

    if (cellSizeFactor != 1.0) {
      // Throw exception - this config should have been caught by LogicHandler. Note: This is not a fundamental issue
      // with the algorithm but simply has not been implemented.
      utils::ExceptionHandler::exception(
          "Trying to construct an Octree with CSF != 1.0! This should never occur as the LogicHandler "
          "should reject this (as Configuration::hasCompatibleValues should return false).");
    }

    // @todo Obtain this from a configuration, reported in https://github.com/AutoPas/AutoPas/issues/624
    int unsigned treeSplitThreshold = 16;

    double interactionLength = this->getInteractionLength();

    // Create the octree for the owned particles
    this->_cells.push_back(
        OctreeNodeWrapper<Particle_T>(boxMin, boxMax, treeSplitThreshold, interactionLength, cellSizeFactor));

    // Extend the halo region with cutoff + skin in all dimensions
    auto haloBoxMin = boxMin - interactionLength;
    auto haloBoxMax = boxMax + interactionLength;
    // Create the octree for the halo particles
    this->_cells.push_back(
        OctreeNodeWrapper<Particle_T>(haloBoxMin, haloBoxMax, treeSplitThreshold, interactionLength, cellSizeFactor));

    // set type of particles in the two cells
    this->_cells[CellTypes::OWNED].setPossibleParticleOwnerships(OwnershipState::owned);
    this->_cells[CellTypes::HALO].setPossibleParticleOwnerships(OwnershipState::halo);

    // one buffer per thread for the owned and the halo particles that are not yet sorted into the octrees
    for (const auto cellType : {CellTypes::OWNED, CellTypes::HALO}) {
      _particlesToAdd[cellType].resize(autopas_get_max_threads());
      for (auto &buffer : _particlesToAdd[cellType]) {
        buffer.setPossibleParticleOwnerships(this->_cells[cellType].getPossibleParticleOwnerships());
      }
    }
  }

  [[nodiscard]] std::vector<ParticleType> updateContainer(bool keepNeighborListValid) override {
    // invalidParticles: all outside boxMin/Max
    std::vector<Particle_T> invalidParticles{};

    if (keepNeighborListValid) {
      invalidParticles = LeavingParticleCollector::collectParticlesAndMarkNonOwnedAsDummy(*this);
    } else {
      // This is a very primitive and inefficient way to rebuild the container:

      // @todo Make this less indirect. (Find a better way to iterate all particles inside the octree to change
      //   this function back to a function that actually copies all particles out of the octree.)
      //   The problem is captured by https://github.com/AutoPas/AutoPas/issues/622

      // 1. Copy all particles out of the container
      std::vector<Particle_T *> particleRefs;
      this->_cells[CellTypes::OWNED].collectAllParticles(particleRefs);
      for (auto &buffer : _particlesToAdd[CellTypes::OWNED]) {
        for (auto &particle : buffer._particles) {
          particleRefs.push_back(&particle);
        }
      }
      std::vector<Particle_T> particles{};
      particles.reserve(particleRefs.size());

      for (auto *p : particleRefs) {
        if (p->isDummy()) {
          // don't do anything with dummies. They will just be dropped when the container is rebuilt.
          continue;
        } else if (utils::inBox(p->getR(), this->getBoxMin(), this->getBoxMax())) {
          particles.push_back(*p);
        } else {
          invalidParticles.push_back(*p);
        }
      }

      // 2. Clear the container
      this->deleteAllParticles();

      // 3. Insert the particles back into the container
      for (auto &particle : particles) {
        this->_cells[CellTypes::OWNED].addParticle(particle);
      }
    }

    return invalidParticles;
  }

  void computeInteractions(TraversalInterface *traversal) override {
    if (not particlesToAddEmpty()) {
      utils::ExceptionHandler::exception(
          "Octree::computeInteractions(): Particles were added after the last updateContainer() or "
          "rebuildNeighborLists(), so they are not sorted into the octrees and the traversal would miss them.");
    }
    if (auto *traversalInterface = dynamic_cast<OTTraversalInterface<ParticleCellType> *>(traversal)) {
      traversalInterface->setCells(&this->_cells);
    }
    if (auto *cellTraversal = dynamic_cast<CellTraversal<OctreeLeafNode<Particle_T>> *>(traversal)) {
      cellTraversal->setAoSSortingThresholds(*this->_aosSortingThresholds);
      cellTraversal->setSoASortingThresholds(*this->_soaSortingThresholds);
    }

    traversal->initTraversal();
    traversal->traverseParticles();
    traversal->endTraversal();
  }

  /**
   * @copydoc ParticleContainerInterface::getContainerType()
   */
  [[nodiscard]] ContainerOption getContainerType() const override { return ContainerOption::octree; }

  void reserve(size_t numParticles, size_t numParticlesHaloEstimate) override {
    // TODO create a balanced tree and reserve space in the leaves.
  }

  /**
   * @copydoc ParticleContainerInterface::addParticleImpl()
   */
  void addParticleImpl(const ParticleType &p) override {
    _particlesToAdd[CellTypes::OWNED][autopas_get_thread_num()].addParticle(p);
  }

  /**
   * @copydoc ParticleContainerInterface::addHaloParticleImpl()
   */
  void addHaloParticleImpl(const ParticleType &haloParticle) override {
    _particlesToAdd[CellTypes::HALO][autopas_get_thread_num()].addParticle(haloParticle);
  }

  /**
   * @copydoc ParticleContainerInterface::updateHaloParticle()
   */
  bool updateHaloParticle(const ParticleType &haloParticle) override {
    // Iterating the halo cell is not thread safe.
    std::lock_guard<AutoPasLock> cellLock(this->_cells[CellTypes::HALO].getCellLock());
    if (internal::checkParticleInCellAndUpdateByIDAndPosition(this->_cells[CellTypes::HALO], haloParticle,
                                                              0.5 * this->getVerletSkin())) {
      return true;
    }
    for (auto &buffer : _particlesToAdd[CellTypes::HALO]) {
      std::lock_guard<AutoPasLock> bufferLock(buffer.getCellLock());
      if (internal::checkParticleInCellAndUpdateByIDAndPosition(buffer, haloParticle, 0.5 * this->getVerletSkin())) {
        return true;
      }
    }
    return false;
  }

  /**
   * The octree has no neighbor lists. Instead, this sorts the particles that were added since the last
   * updateContainer() into the octrees.
   * @param traversal Not used.
   */
  void rebuildNeighborLists(TraversalInterface *traversal) override {
    for (const auto cellType : {CellTypes::OWNED, CellTypes::HALO}) {
      for (auto &buffer : _particlesToAdd[cellType]) {
        for (const auto &particle : buffer._particles) {
          this->_cells[cellType].addParticle(particle);
        }
        buffer.clear();
      }
    }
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
   * @note In this context cell == leaf cell
   * @note The index encodes the location in the octree. Each digit signifies which child of the node to enter.
   * The right most digit selects the tree, the next the child of the root, and so on. So for example 31 would be the
   * fourth child (3) in the halo tree (1). If this is not a leaf node, we recursively follow the first children
   * (= prepend zeros) until the deepest level is found.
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
  std::tuple<const ParticleType *, size_t, size_t> getParticleImpl(size_t cellIndex, size_t particleIndex,
                                                                   IteratorBehavior iteratorBehavior,
                                                                   const std::array<double, 3> &boxMin,
                                                                   const std::array<double, 3> &boxMax) const {
    using namespace autopas::utils::ArrayMath::literals;
    // FIXME think about parallelism.
    // This `if` currently disables it but should be replaced with logic that determines the start index.
    if (autopas_get_thread_num() > 0 and not(iteratorBehavior & IteratorBehavior::forceSequential)) {
      return {nullptr, 0, 0};
    }
    // if owned particles are not interesting jump directly to the halo tree
    // FIXME: with num threads > 1 the start cell IDs will have to be set to more complicated values here
    if (cellIndex == 0 and not(iteratorBehavior & IteratorBehavior::owned)) {
      cellIndex = HALO;
    }

    // shortcut if the given index doesn't exist
    if (cellIndex < 10 and cellIndex > HALO) {
      return {nullptr, 0, 0};
    }

    std::array<double, 3> boxMinWithSafetyMargin = boxMin;
    std::array<double, 3> boxMaxWithSafetyMargin = boxMax;
    if constexpr (regionIter) {
      // We extend the search box for cells here since particles might have moved
      boxMinWithSafetyMargin -= 0.5 * this->getVerletSkin();
      boxMaxWithSafetyMargin += 0.5 * this->getVerletSkin();
    }

    std::vector<size_t> currentCellIndex{};
    OctreeLeafNode<Particle_T> *currentCellPtr = nullptr;

    std::tie(currentCellIndex, currentCellPtr) = getLeafCellByIndex(cellIndex);
    // check the data behind the indices
    if (particleIndex >= currentCellPtr->size() or
        not containerIteratorUtils::particleFulfillsIteratorRequirements<regionIter>(
            (*currentCellPtr)[particleIndex], iteratorBehavior, boxMin, boxMax)) {
      // either advance them to something interesting or invalidate them.
      std::tie(currentCellPtr, particleIndex) =
          advanceIteratorIndices<regionIter>(currentCellIndex, currentCellPtr, particleIndex, iteratorBehavior, boxMin,
                                             boxMax, boxMinWithSafetyMargin, boxMaxWithSafetyMargin);
    }

    // shortcut if the given index doesn't exist
    if (currentCellPtr == nullptr) {
      return {nullptr, 0, 0};
    }
    // parse cellIndex and get referenced cell and particle
    const Particle_T *retPtr = &((*currentCellPtr)[particleIndex]);

    // if no err value was set, convert cell index from vec to integer
    if (currentCellIndex.empty()) {
      cellIndex = invalidCellIndex;
    } else {
      cellIndex = 0;
      // needs signed int to prevent underflow
      for (int i = static_cast<int>(currentCellIndex.size()) - 1; i >= 0; --i) {
        cellIndex *= 10;
        cellIndex += currentCellIndex[i];
      }
    }

    return {retPtr, cellIndex, particleIndex};
  }

  /**
   * Helper function to retrieve the pointer to a leaf cell as well as properly parse the cell index.
   *
   * @note This function assumes the given index is valid. If it is not some exceptions might be thrown or operator[]
   * might access invalid memory
   *
   * @param cellIndex Index in the tree as integer
   * @return tuple<index as vector, pointer to cell>
   */
  std::tuple<std::vector<size_t>, OctreeLeafNode<Particle_T> *> getLeafCellByIndex(size_t cellIndex) const {
    // parse cellIndex and get referenced cell and particle
    std::vector<size_t> currentCellIndex;
    // constant heuristic for the tree depth
    currentCellIndex.reserve(10);
    currentCellIndex.push_back(cellIndex % 10);
    cellIndex /= 10;
    OctreeNodeInterface<Particle_T> *currentCell = this->_cells[currentCellIndex.back()].getRaw();
    // don't restrict loop via cellIndex because it might have "hidden" leading 0
    while (currentCell->hasChildren()) {
      currentCellIndex.push_back(cellIndex % 10);
      cellIndex /= 10;
      currentCell = currentCell->getChild(currentCellIndex.back());
    }
    return {currentCellIndex, dynamic_cast<OctreeLeafNode<Particle_T> *>(currentCell)};
  }

  /**
   * @copydoc ParticleContainerInterface::deleteParticle()
   */
  void deleteParticle(Particle_T &particle) override {
    // This function doesn't actually delete anything. The particle is removed when the container is rebuilt.
    internal::markParticleAsDeleted(particle);
  }

  void deleteParticle(size_t cellIndex, size_t particleIndex) override {
    // This function doesn't actually delete anything. The particle is removed when the container is rebuilt.
    auto [cellIndexVector, cell] = getLeafCellByIndex(cellIndex);
    internal::markParticleAsDeleted(cell->_particles[particleIndex]);
  }

  /**
   * @copydoc ParticleContainerInterface::begin()
   */
  [[nodiscard]] ContainerIterator<Particle_T, true, false> begin(
      IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, true, false>::ParticleVecType> additionalVectors) override {
    auto allAdditionalVectors = gatherAdditionalVectors(additionalVectors, _particlesToAdd);
    return ContainerIterator<Particle_T, true, false>(*this, behavior, std::ref(allAdditionalVectors));
  }

  /**
   * @copydoc ParticleContainerInterface::begin()
   */
  [[nodiscard]] ContainerIterator<Particle_T, false, false> begin(
      IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, false, false>::ParticleVecType> additionalVectors =
          std::nullopt) const override {
    auto allAdditionalVectors = gatherAdditionalVectors(additionalVectors, _particlesToAdd);
    return ContainerIterator<Particle_T, false, false>(*this, behavior, std::ref(allAdditionalVectors));
  }

  /**
   * @copydoc ParticleContainerInterface::getRegionIterator()
   */
  [[nodiscard]] ContainerIterator<Particle_T, true, true> getRegionIterator(
      const std::array<double, 3> &lowerCorner, const std::array<double, 3> &higherCorner, IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, true, true>::ParticleVecType> additionalVectors =
          std::nullopt) override {
    auto allAdditionalVectors = gatherAdditionalVectors(additionalVectors, _particlesToAdd);
    return ContainerIterator<Particle_T, true, true>(*this, behavior, std::ref(allAdditionalVectors), lowerCorner,
                                                     higherCorner);
  }

  /**
   * @copydoc ParticleContainerInterface::getRegionIterator()
   */
  [[nodiscard]] ContainerIterator<Particle_T, false, true> getRegionIterator(
      const std::array<double, 3> &lowerCorner, const std::array<double, 3> &higherCorner, IteratorBehavior behavior,
      utils::optRef<typename ContainerIterator<Particle_T, false, true>::ParticleVecType> additionalVectors =
          std::nullopt) const override {
    auto allAdditionalVectors = gatherAdditionalVectors(additionalVectors, _particlesToAdd);
    return ContainerIterator<Particle_T, false, true>(*this, behavior, std::ref(allAdditionalVectors), lowerCorner,
                                                      higherCorner);
  }

  /**
   * @copydoc ParticleContainerInterface::getTraversalSelectorInfo()
   */
  [[nodiscard]] TraversalSelectorInfo getTraversalSelectorInfo() const override {
    using namespace autopas::utils::ArrayMath::literals;

    // this is a dummy since it is not actually used
    const std::array<unsigned long, 3> dims = {1, 1, 1};
    const std::array<double, 3> cellLength = this->getBoxMax() - this->getBoxMin();
    return TraversalSelectorInfo(dims, this->getInteractionLength(), cellLength, 0);
  }

  /**
   * Get the total number of particles saved in the container (owned + halo + dummy).
   * @return Number of particles saved in the container (owned + halo + dummy).
   */
  [[nodiscard]] size_t size() const override {
    size_t numParticles = this->_cells[CellTypes::OWNED].size() + this->_cells[CellTypes::HALO].size();
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        numParticles += buffer.size();
      }
    }
    return numParticles;
  }

  /**
   * @copydoc autopas::ParticleContainerInterface::getNumberOfParticles()
   */
  [[nodiscard]] size_t getNumberOfParticles(IteratorBehavior behavior) const override {
    size_t numParticles = this->_cells[CellTypes::OWNED].getNumberOfParticles(behavior) +
                          this->_cells[CellTypes::HALO].getNumberOfParticles(behavior);
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        numParticles += buffer.getNumberOfParticles(behavior);
      }
    }
    return numParticles;
  }

  void deleteHaloParticles() override {
    this->_cells[CellTypes::HALO].clear();
    for (auto &buffer : _particlesToAdd[CellTypes::HALO]) {
      buffer.clear();
    }
  }

  void deleteAllParticles() override {
    for (auto &buffers : _particlesToAdd) {
      for (auto &buffer : buffers) {
        buffer.clear();
      }
    }
    CellBasedParticleContainer<ParticleCellType>::deleteAllParticles();
  }

  [[nodiscard]] bool cellCanContainHaloParticles(std::size_t i) const override {
    if (i > 1) {
      throw std::runtime_error("[Octree.h]: This cell container (octree) contains only two cells");
    }
    return i == CellTypes::HALO;
  }

  [[nodiscard]] bool cellCanContainOwnedParticles(std::size_t i) const override {
    if (i > 1) {
      throw std::runtime_error("[Octree.h]: This cell container (octree) contains only two cells");
    }
    return i == CellTypes::OWNED;
  }

  /**
   * Execute code on all particles in this container as defined by a lambda function.
   * @tparam Lambda (Particle_T &p) -> void
   * @param forEachLambda code to be executed on all particles
   * @param behavior @see IteratorBehavior
   */
  template <typename Lambda>
  void forEach(Lambda forEachLambda, IteratorBehavior behavior = IteratorBehavior::ownedOrHalo) {
    auto forEachBehaviorLambda = [&](auto &p) {
      if (behavior.contains(p)) {
        forEachLambda(p);
      }
    };
    if (behavior & IteratorBehavior::owned) this->_cells[OWNED].forEach(forEachBehaviorLambda);
    if (behavior & IteratorBehavior::halo) this->_cells[HALO].forEach(forEachBehaviorLambda);
    for (auto &buffers : _particlesToAdd) {
      for (auto &buffer : buffers) {
        buffer.forEach(forEachLambda, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * @copydoc forEach()
   * @note const version
   */
  template <typename Lambda>
  void forEach(Lambda forEachLambda, IteratorBehavior behavior = IteratorBehavior::ownedOrHalo) const {
    auto forEachBehaviorLambda = [&](const auto &p) {
      if (behavior.contains(p)) {
        forEachLambda(p);
      }
    };
    if (behavior & IteratorBehavior::owned) this->_cells[OWNED].forEach(forEachBehaviorLambda);
    if (behavior & IteratorBehavior::halo) this->_cells[HALO].forEach(forEachBehaviorLambda);
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        buffer.forEach(forEachLambda, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * Reduce properties of particles as defined by a lambda function.
   * @tparam Lambda (Particle_T p, A initialValue) -> void
   * @tparam A type of particle attribute to be reduced
   * @param reduceLambda code to reduce properties of particles
   * @param result reference to result of type A
   * @param behavior @see IteratorBehavior default: @see IteratorBehavior::ownedOrHalo
   */
  template <typename Lambda, typename A>
  void reduce(Lambda reduceLambda, A &result, IteratorBehavior behavior = IteratorBehavior::ownedOrHalo) {
    auto reduceBehaviorLambda = [&](auto &p, A &res) {
      if (behavior.contains(p)) {
        reduceLambda(p, res);
      }
    };
    if (behavior & IteratorBehavior::owned) this->_cells[OWNED].reduce(reduceBehaviorLambda, result);
    if (behavior & IteratorBehavior::halo) this->_cells[HALO].reduce(reduceBehaviorLambda, result);
    for (auto &buffers : _particlesToAdd) {
      for (auto &buffer : buffers) {
        buffer.reduce(reduceLambda, result, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * @copydoc reduce()
   * @note const version
   */
  template <typename Lambda, typename A>
  void reduce(Lambda reduceLambda, A &result, IteratorBehavior behavior = IteratorBehavior::ownedOrHalo) const {
    auto reduceBehaviorLambda = [&](const auto &p, A &res) {
      if (behavior.contains(p)) {
        reduceLambda(p, res);
      }
    };
    if (behavior & IteratorBehavior::owned) this->_cells[OWNED].reduce(reduceBehaviorLambda, result);
    if (behavior & IteratorBehavior::halo) this->_cells[HALO].reduce(reduceBehaviorLambda, result);
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        buffer.reduce(reduceLambda, result, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * @copydoc LinkedCells::forEachInRegion()
   */
  template <typename Lambda>
  void forEachInRegion(Lambda forEachLambda, const std::array<double, 3> &lowerCorner,
                       const std::array<double, 3> &higherCorner, IteratorBehavior behavior) {
    using namespace autopas::utils::ArrayMath::literals;
    // Particles can move out of their leaf by up to skin/2 between rebuilds, so leaves are searched with that margin.
    const auto searchMin = lowerCorner - 0.5 * this->getVerletSkin();
    const auto searchMax = higherCorner + 0.5 * this->getVerletSkin();
    auto forEachInRegionLambda = [&](auto &p) {
      if (utils::inBox(p.getR(), lowerCorner, higherCorner)) {
        forEachLambda(p);
      }
    };
    if (behavior & IteratorBehavior::owned)
      this->_cells[OWNED].forEachInRegion(forEachInRegionLambda, searchMin, searchMax);
    if (behavior & IteratorBehavior::halo)
      this->_cells[HALO].forEachInRegion(forEachInRegionLambda, searchMin, searchMax);
    for (auto &buffers : _particlesToAdd) {
      for (auto &buffer : buffers) {
        buffer.forEach(forEachLambda, lowerCorner, higherCorner, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * @copydoc forEachInRegion()
   * @note const version
   */
  template <typename Lambda>
  void forEachInRegion(Lambda forEachLambda, const std::array<double, 3> &lowerCorner,
                       const std::array<double, 3> &higherCorner, IteratorBehavior behavior) const {
    using namespace autopas::utils::ArrayMath::literals;
    // Particles can move out of their leaf by up to skin/2 between rebuilds, so leaves are searched with that margin.
    const auto searchMin = lowerCorner - 0.5 * this->getVerletSkin();
    const auto searchMax = higherCorner + 0.5 * this->getVerletSkin();
    auto forEachInRegionLambda = [&](const auto &p) {
      if (utils::inBox(p.getR(), lowerCorner, higherCorner)) {
        forEachLambda(p);
      }
    };
    if (behavior & IteratorBehavior::owned)
      this->_cells[OWNED].forEachInRegion(forEachInRegionLambda, searchMin, searchMax);
    if (behavior & IteratorBehavior::halo)
      this->_cells[HALO].forEachInRegion(forEachInRegionLambda, searchMin, searchMax);
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        buffer.forEach(forEachLambda, lowerCorner, higherCorner, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * @copydoc LinkedCells::reduceInRegion()
   */
  template <typename Lambda, typename A>
  void reduceInRegion(Lambda reduceLambda, A &result, const std::array<double, 3> &lowerCorner,
                      const std::array<double, 3> &higherCorner, IteratorBehavior behavior) {
    using namespace autopas::utils::ArrayMath::literals;
    // Particles can move out of their leaf by up to skin/2 between rebuilds, so leaves are searched with that margin.
    const auto searchMin = lowerCorner - 0.5 * this->getVerletSkin();
    const auto searchMax = higherCorner + 0.5 * this->getVerletSkin();
    auto reduceInRegionLambda = [&](auto &p, A &res) {
      if (utils::inBox(p.getR(), lowerCorner, higherCorner)) {
        reduceLambda(p, res);
      }
    };
    if (behavior & IteratorBehavior::owned)
      this->_cells[OWNED].reduceInRegion(reduceInRegionLambda, result, searchMin, searchMax);
    if (behavior & IteratorBehavior::halo)
      this->_cells[HALO].reduceInRegion(reduceInRegionLambda, result, searchMin, searchMax);
    for (auto &buffers : _particlesToAdd) {
      for (auto &buffer : buffers) {
        buffer.reduce(reduceLambda, result, lowerCorner, higherCorner, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

  /**
   * @copydoc reduceInRegion()
   * @note const version
   */
  template <typename Lambda, typename A>
  void reduceInRegion(Lambda reduceLambda, A &result, const std::array<double, 3> &lowerCorner,
                      const std::array<double, 3> &higherCorner, IteratorBehavior behavior) const {
    using namespace autopas::utils::ArrayMath::literals;
    // Particles can move out of their leaf by up to skin/2 between rebuilds, so leaves are searched with that margin.
    const auto searchMin = lowerCorner - 0.5 * this->getVerletSkin();
    const auto searchMax = higherCorner + 0.5 * this->getVerletSkin();
    auto reduceInRegionLambda = [&](const auto &p, A &res) {
      if (utils::inBox(p.getR(), lowerCorner, higherCorner)) {
        reduceLambda(p, res);
      }
    };
    if (behavior & IteratorBehavior::owned)
      this->_cells[OWNED].reduceInRegion(reduceInRegionLambda, result, searchMin, searchMax);
    if (behavior & IteratorBehavior::halo)
      this->_cells[HALO].reduceInRegion(reduceInRegionLambda, result, searchMin, searchMax);
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        buffer.reduce(reduceLambda, result, lowerCorner, higherCorner, behavior);
      }
    }
    if (not(behavior & IteratorBehavior::ownedOrHalo))
      utils::ExceptionHandler::exception("Encountered invalid iterator behavior!");
  }

 private:
  /**
   * Given a pair of cell-/particleIndex and iterator restrictions either returns the next indices that match these
   * restrictions or indices that are out of bounds.
   *
   * @tparam regionIter
   * @param currentCellIndex In/Out parameter
   * @param currentCellPtr
   * @param particleIndex
   * @param iteratorBehavior
   * @param boxMin The actual search box min
   * @param boxMax The actual search box max
   * @param boxMinWithSafetyMargin Search box min that includes a surrounding of skin
   * @param boxMaxWithSafetyMargin Search box max that includes a surrounding of skin
   * @return tuple<nextLeafCell, nextParticleIndex>
   */
  template <bool regionIter>
  std::tuple<OctreeLeafNode<Particle_T> *, size_t> advanceIteratorIndices(
      std::vector<size_t> &currentCellIndex, OctreeNodeInterface<Particle_T> *const currentCellPtr,
      size_t particleIndex, IteratorBehavior iteratorBehavior, const std::array<double, 3> &boxMin,
      const std::array<double, 3> &boxMax, const std::array<double, 3> &boxMinWithSafetyMargin,
      const std::array<double, 3> &boxMaxWithSafetyMargin) const {
    // TODO: parallelize at the higher tree levels. Choose tree level to parallelize via log_8(numThreads)
    const size_t minLevel = 0;
    //        (iteratorBehavior & IteratorBehavior::forceSequential) or autopas_get_num_threads() == 1
    //            ? 0
    //            : static_cast<size_t>(std::ceil(std::log(static_cast<double>(autopas_get_num_threads())) /
    //            std::log(8.)));
    OctreeNodeInterface<Particle_T> *currentCellInterfacePtr = currentCellPtr;
    OctreeLeafNode<Particle_T> *currentLeafCellPtr = nullptr;

    // helper function:
    auto cellIsRelevant = [&](const OctreeNodeInterface<Particle_T> *const cellPtr) {
      bool isRelevant = cellPtr->size() > 0;
      if constexpr (regionIter) {
        isRelevant = utils::boxesOverlap(cellPtr->getBoxMin(), cellPtr->getBoxMax(), boxMinWithSafetyMargin,
                                         boxMaxWithSafetyMargin);
      }
      return isRelevant;
    };

    // find the next particle of interest which might be in a different cell
    do {
      // advance to the next particle
      ++particleIndex;

      // this loop finds the next relevant leaf cell or triggers a return
      // flag for weird corner cases. See further down.
      bool forceJumpToNextCell = false;
      // If this breaches the end of a cell, find the next non-empty cell and reset particleIndex.
      while (particleIndex >= currentCellInterfacePtr->size() or forceJumpToNextCell) {
        // CASE: we are at the end of a branch
        // => Move up until there are siblings that were not touched yet
        while (currentCellIndex.back() == 7) {
          currentCellInterfacePtr = currentCellInterfacePtr->getParent();
          currentCellIndex.pop_back();
          // If there are no more cells in the branch that we are responsible for set invalid parameters and return.
          if (currentCellIndex.size() < minLevel or currentCellIndex.empty()) {
            currentCellIndex.clear();
            return {nullptr, std::numeric_limits<decltype(particleIndex)>::max()};
          }
        }

        // Switch to the next child of the same parent
        ++currentCellIndex.back();
        // Identify the next (inner) cell pointer
        if (currentCellIndex.size() == 1) {
          // if we are already beyond everything
          if (currentCellIndex.back() > HALO) {
            return {nullptr, std::numeric_limits<decltype(particleIndex)>::max()};
          }
          // special case: the current thread should ALSO iterate halo particles
          if ((iteratorBehavior & IteratorBehavior::halo)
              /* FIXME: for parallelization: and ((iteratorBehavior & IteratorBehavior::forceSequential) or autopas_get_num_threads() == 1) */) {
            currentCellInterfacePtr = this->_cells[HALO].getRaw();
          } else {
            // don't jump to the halo tree -> set invalid parameters and return
            currentCellIndex.clear();
            return {nullptr, std::numeric_limits<decltype(particleIndex)>::max()};
          }
        } else {
          currentCellInterfacePtr = currentCellInterfacePtr->getParent()->getChild(currentCellIndex.back());
        }
        // check that the inner cell is actually interesting, otherwise skip it.
        if (not cellIsRelevant(currentCellInterfacePtr)) {
          forceJumpToNextCell = true;
          continue;
        }
        // The inner cell is relevant so descend to its first relevant leaf
        forceJumpToNextCell = false;
        while (currentCellInterfacePtr->hasChildren() and not forceJumpToNextCell) {
          // find the first child in the relevant region
          size_t firstRelevantChild = 0;
          // if the child is irrelevant (empty or outside the region) skip it
          const auto *childToCheck = currentCellInterfacePtr->getChild(firstRelevantChild);
          while (not cellIsRelevant(childToCheck)) {
            ++firstRelevantChild;
            childToCheck = currentCellInterfacePtr->getChild(firstRelevantChild);
            if (firstRelevantChild > 7) {
              // weird corner case: we descended into this branch because it overlaps with the region and has particles
              // BUT the particles are not inside the children which are in the region,
              // hence no child fulfills both requirements and all are irrelevant.
              forceJumpToNextCell = true;
              break;
            }
          }
          currentCellIndex.push_back(firstRelevantChild);
          currentCellInterfacePtr = currentCellInterfacePtr->getChild(firstRelevantChild);
        }
        particleIndex = 0;
      }

      // at this point we should point to a leaf. All other cases should have hit a return earlier.
      currentLeafCellPtr = dynamic_cast<OctreeLeafNode<Particle_T> *>(currentCellInterfacePtr);
      // sanity check
      if (currentLeafCellPtr == nullptr) {
        utils::ExceptionHandler::exception("Expected a leaf node but didn't get one!");
      }

    } while (not containerIteratorUtils::particleFulfillsIteratorRequirements<regionIter>(
        (*currentLeafCellPtr)[particleIndex], iteratorBehavior, boxMin, boxMax));
    return {currentLeafCellPtr, particleIndex};
  }

  /**
   * Helper for begin() and getRegionIterator() that appends the non-empty buffers of _particlesToAdd to the additional
   * vectors passed to the container (e.g. the buffers of the LogicHandler).
   *
   * It is static and templated on the buffer type, so that const and non-const callers get pointers of the constness
   * that their ContainerIterator expects.
   *
   * @tparam ParticleVec_T Vector of pointers to particle vectors, as used by ContainerIterator.
   * @tparam ParticlesToAdd_T Type of _particlesToAdd, possibly const.
   * @param additionalVectors Additional vectors passed to the container.
   * @param particlesToAdd _particlesToAdd of the calling container.
   * @return The additional vectors followed by the non-empty buffers.
   */
  template <class ParticleVec_T, class ParticlesToAdd_T>
  static ParticleVec_T gatherAdditionalVectors(utils::optRef<ParticleVec_T> additionalVectors,
                                               ParticlesToAdd_T &particlesToAdd) {
    ParticleVec_T allAdditionalVectors;
    if (additionalVectors.has_value()) {
      allAdditionalVectors = additionalVectors->get();
    }
    for (auto &buffers : particlesToAdd) {
      for (auto &buffer : buffers) {
        if (not buffer.isEmpty()) {
          allAdditionalVectors.push_back(&buffer._particles);
        }
      }
    }
    return allAdditionalVectors;
  }

  /**
   * Checks whether all buffers of _particlesToAdd are empty.
   * @return True if no particle waits to be sorted into the octrees.
   */
  [[nodiscard]] bool particlesToAddEmpty() const {
    for (const auto &buffers : _particlesToAdd) {
      for (const auto &buffer : buffers) {
        if (not buffer.isEmpty()) {
          return false;
        }
      }
    }
    return true;
  }

  /**
   * Particles that were added since the last updateContainer(false) or rebuildNeighborLists() and are not yet sorted
   * into the octrees. Indexed like _cells by CellTypes, then by thread.
   *
   * Particles are only sorted in at these two points, because only there the particles in the octrees are guaranteed to
   * be inside their leaves. In between, particles move, and splitting a leaf (when an insertion makes it exceed the
   * split threshold) would lose every particle that moved out of it, as it fits into none of the new children.
   */
  std::array<std::vector<FullParticleCell<Particle_T>>, 2> _particlesToAdd;

  /**
   * A logger that can be called to log the octree data structure.
   */
  OctreeLogger<Particle_T> logger;
};

}  // namespace autopas
