/**
 * @file RemainderTriwiseInteractionHandler.h
 * @author muehlhaeusser
 * @date 12.02.1997
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <memory>
#include <mutex>
#include <numeric>
#include <utility>
#include <vector>

#include "autopas/cells/FullParticleCell.h"
#include "autopas/utils/ArrayMath.h"
#include "autopas/utils/ArrayUtils.h"
#include "autopas/utils/ParticleConcept.h"
#include "autopas/utils/TraceTimer.h"
#include "autopas/utils/logging/Logger.h"

namespace autopas {

/**
 * Handles triwise interactions involving particle buffers (particles not yet inserted into the main container).
 * This includes Buffer <-> Container and Buffer <-> Buffer interactions.
 *
 * @tparam Particle_T
 */
template <utils::ParticleType Particle_T>
class RemainderTriwiseInteractionHandler {
 public:
  /**
   * Constructor for RemainderTriwiseInteractionHandler
   * @param spatialLocks  Domain locks passed by LogicHandler
   */
  explicit RemainderTriwiseInteractionHandler(
      std::vector<std::vector<std::vector<std::unique_ptr<std::mutex>>>> &spatialLocks)
      : _spatialLocks(spatialLocks) {}

  /**
   * Performs the interactions ParticleContainer::computeInteractions() did not cover.
   *
   * These interactions are:
   *  - particleBuffer    <-> container
   *  - haloParticleBuffer -> container
   *  - particleBuffer    <-> particleBuffer
   *  - haloParticleBuffer -> particleBuffer
   *
   * @note Buffers need to have at least one (potentially itself empty) cell. They must not be an empty vector of cells.
   *
   * @tparam newton3
   * @tparam ContainerType Type of the particle container.
   * @tparam TriwiseFunctor Functor type to use for the interactions.
   * @param f
   * @param container Reference to the container. Preferably pass the container with the actual static type.
   * @param particleBuffers vector of particle buffers. These particles' force vectors will be updated.
   * @param haloParticleBuffers vector of halo particle buffers. These particles' force vectors will not necessarily be
   * updated.
   */
  template <bool newton3, class ContainerType, class TriwiseFunctor>
  void computeRemainderInteractions(TriwiseFunctor *f, ContainerType &container,
                                    std::vector<FullParticleCell<Particle_T>> &particleBuffers,
                                    std::vector<FullParticleCell<Particle_T>> &haloParticleBuffers) {
    // Vector to collect pointers to all buffer particles
    std::vector<Particle_T *> bufferParticles;
    const auto numOwnedBufferParticles = collectBufferParticles(bufferParticles, particleBuffers, haloParticleBuffers);

    // The following part performs the main remainder traversal.

    // TraceTimers are only active with log level TRACE
    autopas::utils::TraceTimer timerBufferBufferBuffer;
    autopas::utils::TraceTimer timerBufferBufferContainer;
    autopas::utils::TraceTimer timerBufferContainerContainer;
    timerBufferBufferBuffer.start();

    // Step 1: Triwise interactions of all particles in the buffers (owned and halo)
    remainderHelper3bBufferBufferBufferAoS(bufferParticles, numOwnedBufferParticles, f);

    timerBufferBufferBuffer.stop();
    timerBufferBufferContainer.start();

    // Step 2: Triwise interactions of 2 buffer particles with 1 container particle
    remainderHelper3bBufferBufferContainerAoS(bufferParticles, numOwnedBufferParticles, container, f);

    timerBufferBufferContainer.stop();
    timerBufferContainerContainer.start();

    // Step 3: Triwise interactions of 1 buffer particle and 2 container particles
    remainderHelper3bBufferContainerContainerAoS<newton3>(bufferParticles, container, f);
    timerBufferContainerContainer.stop();

    AutoPasLog(TRACE, "Timer Buffer <-> Buffer <-> Buffer       : {}", timerBufferBufferBuffer.getTotalTime());
    AutoPasLog(TRACE, "Timer Buffer <-> Buffer <-> Container    : {}", timerBufferBufferContainer.getTotalTime());
    AutoPasLog(TRACE, "Timer Buffer <-> Container <-> Container : {}", timerBufferContainerContainer.getTotalTime());
  }

 private:
  /**
   * Reference to spatial locks to lock regional access to the container.
   */
  std::vector<std::vector<std::vector<std::unique_ptr<std::mutex>>>> &_spatialLocks;

  /**
   * Reusable buffer storing (projected position along normalized domain diagonal, buffer particle pointer), sorted by
   * projected position. Kept as a member to reuse allocated capacity across timesteps.
   */
  std::vector<std::pair<double, Particle_T *>> _sortedBufferParticles;

  /**
   * Reusable storage for candidate container-particle pairs per buffer particle (indexed by position in
   * _sortedBufferParticles). Each inner vector holds all pairs (p2, p3) of container particles that form a valid
   * within-cutoff triplet with the corresponding buffer particle p1. Kept as a member to reuse allocated capacity
   * across timesteps.
   */
  std::vector<std::vector<std::pair<Particle_T *, Particle_T *>>> _bufferParticleContainerPairs;

  /**
   * Reusable storage for slicing buffer particles into bins of thickness >= cutoff along the normalized domain
   * diagonal. The outer vector indexes slices; each inner vector stores pairs of (index in _sortedBufferParticles,
   * buffer particle pointer). Kept as a member to reuse allocated capacity across timesteps.
   */
  std::vector<std::vector<std::pair<size_t, Particle_T *>>> _binnedBufferParticles;

  /**
   * Helper Method for computeRemainderInteractions. This method collects pointers to all owned halo particle buffers.
   *
   * @param bufferParticles Reference to a vector of particle pointers which will be filled with pointers to all buffer
   * particles (owned and halo).
   * @param particleBuffers Vector of particle buffers.
   * @param haloParticleBuffers Vector of halo particle buffers.
   * @return Number of owned buffer particles. The bufferParticles vector is two-way split, with the first half being
   * owned buffer particles and the second half being halo buffer particles.
   */
  size_t collectBufferParticles(std::vector<Particle_T *> &bufferParticles,
                                std::vector<FullParticleCell<Particle_T>> &particleBuffers,
                                std::vector<FullParticleCell<Particle_T>> &haloParticleBuffers) {
    // Reserve the needed amount
    auto cellToVec = [](auto &cell) -> std::vector<Particle_T> & { return cell._particles; };

    const size_t numOwnedBufferParticles =
        std::transform_reduce(particleBuffers.begin(), particleBuffers.end(), 0, std::plus<>(),
                              [&](auto &vec) { return cellToVec(vec).size(); });

    const size_t numHaloBufferParticles =
        std::transform_reduce(haloParticleBuffers.begin(), haloParticleBuffers.end(), 0, std::plus<>(),
                              [&](auto &vec) { return cellToVec(vec).size(); });

    bufferParticles.reserve(numOwnedBufferParticles + numHaloBufferParticles);

    // Collect owned buffer particles
    for (auto &buffer : particleBuffers) {
      for (auto &p : buffer._particles) {
        bufferParticles.push_back(&p);
      }
    }
    // Collect halo buffer particles
    for (auto &buffer : haloParticleBuffers) {
      for (auto &p : buffer._particles) {
        bufferParticles.push_back(&p);
      }
    }
    return numOwnedBufferParticles;
  }

  /**
   * Helper Method for computeRemainderInteractions. This method calculates all interactions between all triplets
   * within the buffer particles.
   *
   * @tparam TriwiseFunctor Functor type to use for the interactions.
   * @param bufferParticles Vector of Particle pointers containing pointers to all buffer particles (owned and halo).
   * @param numOwnedBufferParticles
   * @param f
   */
  template <class TriwiseFunctor>
  void remainderHelper3bBufferBufferBufferAoS(const std::vector<Particle_T *> &bufferParticles,
                                              const size_t numOwnedBufferParticles, TriwiseFunctor *f) {
    AUTOPAS_OPENMP(parallel for)
    for (auto i = 0; i < numOwnedBufferParticles; ++i) {
      Particle_T &p1 = *bufferParticles[i];

      for (auto j = 0; j < bufferParticles.size(); ++j) {
        if (i == j) continue;
        Particle_T &p2 = *bufferParticles[j];

        for (auto k = j + 1; k < bufferParticles.size(); ++k) {
          if (k == i) continue;
          Particle_T &p3 = *bufferParticles[k];

          f->AoSFunctor(p1, p2, p3, false);
        }
      }
    }
  }

  /**
   * Helper Method for computeRemainderInteractions. This method calculates all interactions between two buffer
   * particles and one particle from the container.
   *
   * @tparam ContainerType Type of the particle container.
   * @tparam TriwiseFunctor Functor type to use for the interactions.
   * @param bufferParticles Vector of Particle pointers containing pointers to all buffer particles (owned and halo).
   * @param numOwnedBufferParticles Number of owned particles. (First half of the bufferParticles).
   * @param container
   * @param f
   */
  template <class ContainerType, class TriwiseFunctor>
  void remainderHelper3bBufferBufferContainerAoS(const std::vector<Particle_T *> &bufferParticles,
                                                 size_t numOwnedBufferParticles, ContainerType &container,
                                                 TriwiseFunctor *f) {
    using utils::ArrayUtils::static_cast_copy_array;
    using namespace autopas::utils::ArrayMath::literals;

    const auto haloBoxMin = container.getBoxMin() - container.getInteractionLength();
    const auto interactionLengthInv = 1. / container.getInteractionLength();
    const double cutoff = container.getCutoff();

    AUTOPAS_OPENMP(parallel for)
    for (auto i = 0; i < bufferParticles.size(); ++i) {
      Particle_T &p1 = *bufferParticles[i];
      const auto min = p1.getR() - cutoff;
      const auto max = p1.getR() + cutoff;

      for (auto j = 0; j < bufferParticles.size(); ++j) {
        if (j == i) continue;
        Particle_T &p2 = *bufferParticles[j];
        container.forEachInRegion(
            [&](auto &p3) {
              const auto lockCoords = static_cast_copy_array<size_t>((p3.getR() - haloBoxMin) * interactionLengthInv);
              if (i < numOwnedBufferParticles) f->AoSFunctor(p1, p2, p3, false);
              if (!p3.isHalo() && i < j) {
                const std::lock_guard<std::mutex> lock(*_spatialLocks[lockCoords[0]][lockCoords[1]][lockCoords[2]]);
                f->AoSFunctor(p3, p1, p2, false);
              }
            },
            min, max, IteratorBehavior::ownedOrHalo);
      }
    }
  }

  /**
   * Helper Method for computeRemainderInteractions. This method calculates all interactions between the buffer
   * particles and any two particles from the container.
   *
   * Execution proceeds in four steps:
   *  1. Project and sort all buffer particles along the normalized domain diagonal.
   *  2. In parallel (read-only on container particles), collect all container particle pairs (p2, p3) within cutoff of
   *     each buffer particle p1 (and within cutoff of each other).
   *  3. Group the sorted buffer particles into slices along the normalized domain diagonal where each slice has
   *     thickness >= cutoff.
   *  4. Iterate over the slices in a 3-color scheme (color 0, 1, 2). Slices of the same color are separated by at
   *     least two intervening slices (> 2 * cutoff along the unit diagonal), guaranteeing disjoint interaction spheres
   *     and race-free parallel force accumulation on container particles.
   *
   * @tparam newton3
   * @tparam ContainerType Type of the particle container.
   * @tparam TriwiseFunctor Functor type to use for the interactions.
   * @param bufferParticles Vector of Particle pointers containing pointers to all buffer particles (owned and halo).
   * @param container
   * @param f
   */
  template <bool newton3, class ContainerType, class TriwiseFunctor>
  void remainderHelper3bBufferContainerContainerAoS(const std::vector<Particle_T *> &bufferParticles,
                                                    ContainerType &container, TriwiseFunctor *f) {
    using namespace autopas::utils::ArrayMath::literals;
    if (bufferParticles.empty()) {
      return;
    }

    const size_t numBufferParticles = bufferParticles.size();
    const double cutoff = container.getCutoff();
    const double cutoffSquared = cutoff * cutoff;

    // Step 1: Project and sort all buffer particles along the normalized domain diagonal.
    const auto boxExtent = container.getBoxMax() - container.getBoxMin();
    const double diagonalLength = utils::ArrayMath::L2Norm(boxExtent);
    const auto normalizedDomainDiagonal = utils::ArrayMath::normalize(boxExtent);
    _sortedBufferParticles.clear();
    if (_sortedBufferParticles.capacity() < numBufferParticles) {
      _sortedBufferParticles.reserve(numBufferParticles);
    }
    for (auto *pPtr : bufferParticles) {
      _sortedBufferParticles.emplace_back(utils::ArrayMath::dot(pPtr->getR(), normalizedDomainDiagonal), pPtr);
    }
    std::sort(_sortedBufferParticles.begin(), _sortedBufferParticles.end(),
              [](const auto &a, const auto &b) { return a.first < b.first; });

    // Step 2: Find all valid container-particle pairs (p2, p3) for each buffer particle p1.
    // This pass is fully parallel because container particles are only read here.
    if (_bufferParticleContainerPairs.size() < numBufferParticles) {
      _bufferParticleContainerPairs.resize(numBufferParticles);
    }

    // Estimate the number of pairs per buffer particle to reserve capacity on first use (clamped to container size).
    const double searchVolume = 8. * cutoff * cutoff * cutoff;
    const double domainVolume = utils::ArrayMath::prod(boxExtent);
    const double containerSize = static_cast<double>(container.size());
    const double numParticlesPerSearchVolume =
        domainVolume > 0. ? std::min(containerSize, containerSize * (searchVolume / domainVolume)) : containerSize;
    const auto estimatedPairsPerParticle =
        static_cast<size_t>(0.5 * numParticlesPerSearchVolume * numParticlesPerSearchVolume);

    AUTOPAS_OPENMP(parallel for schedule(static))
    for (size_t i = 0; i < numBufferParticles; ++i) {
      auto &pairsForParticle = _bufferParticleContainerPairs[i];
      pairsForParticle.clear();
      if (pairsForParticle.capacity() < estimatedPairsPerParticle) {
        pairsForParticle.reserve(estimatedPairsPerParticle);
      }

      const auto &[pProjection, p1Ptr] = _sortedBufferParticles[i];
      const auto pos1 = p1Ptr->getR();
      const auto boxMin = pos1 - cutoff;
      const auto boxMax = pos1 + cutoff;

      auto p2Iter = container.getRegionIterator(
          boxMin, boxMax, IteratorBehavior::ownedOrHalo | IteratorBehavior::forceSequential, std::nullopt);
      for (; p2Iter.isValid(); ++p2Iter) {
        const auto pos2 = p2Iter->getR();
        const auto p1p2Dist = pos2 - pos1;
        if (utils::ArrayMath::dot(p1p2Dist, p1p2Dist) > cutoffSquared) {
          continue;
        }
        auto p3Iter = p2Iter;
        ++p3Iter;
        for (; p3Iter.isValid(); ++p3Iter) {
          const auto pos3 = p3Iter->getR();
          const auto p2p3Dist = pos3 - pos2;
          if (utils::ArrayMath::dot(p2p3Dist, p2p3Dist) > cutoffSquared) {
            continue;
          }
          const auto p1p3Dist = pos3 - pos1;
          if (utils::ArrayMath::dot(p1p3Dist, p1p3Dist) > cutoffSquared) {
            continue;
          }
          // All pairwise distances are within cutoff, so record this container pair for p1.
          pairsForParticle.emplace_back(&(*p2Iter), &(*p3Iter));
        }
      }
    }

    // Step 3: Slice sorted buffer particles into bins of thickness >= cutoff along the normalized domain diagonal.
    // Starting a new bin whenever (pProjection - binStart > cutoff) avoids empty bins while ensuring that any two
    // bins separated by 3 indices are strictly more than 2 * cutoff apart.
    const double estimatedNumBins = std::max(1.0, diagonalLength / cutoff);
    const auto estimatedSizePerBin =
        static_cast<size_t>(std::max(1.0, static_cast<double>(numBufferParticles) / estimatedNumBins));

    size_t numBins = 1;
    if (_binnedBufferParticles.empty()) {
      _binnedBufferParticles.emplace_back();
    }
    _binnedBufferParticles[0].clear();
    if (_binnedBufferParticles[0].capacity() < estimatedSizePerBin) {
      _binnedBufferParticles[0].reserve(estimatedSizePerBin);
    }

    double binStart = _sortedBufferParticles[0].first;
    for (size_t i = 0; i < numBufferParticles; ++i) {
      const auto &[pProjection, pPtr] = _sortedBufferParticles[i];
      if (pProjection - binStart > cutoff) {
        binStart = pProjection;
        ++numBins;
        if (_binnedBufferParticles.size() < numBins) {
          _binnedBufferParticles.emplace_back();
        }
        _binnedBufferParticles[numBins - 1].clear();
        if (_binnedBufferParticles[numBins - 1].capacity() < estimatedSizePerBin) {
          _binnedBufferParticles[numBins - 1].reserve(estimatedSizePerBin);
        }
      }
      _binnedBufferParticles[numBins - 1].emplace_back(i, pPtr);
    }

    // Step 4: Process bins in 3 colors in parallel. Same-colored bins are > 2 * cutoff apart, so their interaction
    // spheres cannot overlap and force updates on container particles are race-free.
    for (size_t color = 0; color < 3; ++color) {
      AUTOPAS_OPENMP(parallel for schedule(dynamic))
      for (size_t binIdx = color; binIdx < numBins; binIdx += 3) {
        for (const auto &[p1Index, p1Ptr] : _binnedBufferParticles[binIdx]) {
          for (const auto &[p2Ptr, p3Ptr] : _bufferParticleContainerPairs[p1Index]) {
            if constexpr (newton3) {
              f->AoSFunctor(*p1Ptr, *p2Ptr, *p3Ptr, true);
            } else {
              if (p1Ptr->isOwned()) {
                f->AoSFunctor(*p1Ptr, *p2Ptr, *p3Ptr, false);
              }
              if (p2Ptr->isOwned()) {
                f->AoSFunctor(*p2Ptr, *p1Ptr, *p3Ptr, false);
              }
              if (p3Ptr->isOwned()) {
                f->AoSFunctor(*p3Ptr, *p1Ptr, *p2Ptr, false);
              }
            }
          }
        }
      }
    }
  }
};
}  // namespace autopas