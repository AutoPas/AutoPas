/**
 * @file ClosestPackedGenerator.h
 * @author S. Newcome
 * @date 28.09.2026
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "autopas/utils/ExceptionHandler.h"
#include "autopas/utils/ParticleTypeTrait.h"
#include "autopas/utils/generators/FCCGenerator.h"
#include "autopas/utils/generators/HCPGenerator.h"

/**
 * Generator for closest packed particle lattices (FCC or HCP), including the choice of the particle spacing for a
 * target density. Moved here from md-flexible's CubeClosestPacked.
 */
namespace autopas::generators::ClosestPackedGenerator {

/**
 * Structure type of closest packing.
 */
enum LatticeStructure { FCC, HCP };

/**
 * Helper to calculate the total particle count for a given lattice structure and spacing.
 * @param boxMin
 * @param boxMax
 * @param spacing
 * @param structure
 * @param centered
 * @return particle count
 */
inline size_t calculateParticleCount(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                     const double spacing, const LatticeStructure structure, const bool centered) {
  switch (structure) {
    case FCC:
      return FCCGenerator::getNumberOfParticles(boxMin, boxMax, spacing, centered);
    case HCP:
      return HCPGenerator::getNumberOfParticles(boxMin, boxMax, spacing, centered);
    default:
      utils::ExceptionHandler::exception(
          "ClosestPackedGenerator: Unknown lattice structure. Possible values: (fcc hcp)");
  }
  return 0;
}

/**
 * Computes an optimized particle spacing for a target density in a given bounding box.
 * Ensures particles are never compressed below the theoretical bulk spacing s0 = cbrt(sqrt(2) / density),
 * but may increase the spacing (s >= s0) to make the resulting total particle count as close to
 * round(density * volume) as possible.
 *
 * When `centered` is true, the chosen spacing is further expanded uniformly up to the largest isotropic spacing
 * s_fit >= s that preserves the same whole-unit-cell counts in every dimension. This eliminates unnecessary boundary
 * margins while keeping the crystal undistorted (producing an exact seamless periodic lattice on cubic FCC boxes and
 * closing the tightest axis on non-cubic or HCP boxes).
 *
 * @param boxMin Minimum box coordinates.
 * @param boxMax Maximum box coordinates.
 * @param targetDensity Target particle density.
 * @param structure Lattice structure (FCC or HCP).
 * @param centered If true, lattice uses centered whole periodic unit cells and expands spacing uniformly to fit.
 * @return Optimized particle spacing s >= s0.
 */
inline double optimizeSpacingForDensity(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                        const double targetDensity, const LatticeStructure structure,
                                        const bool centered) {
  const double volume = (boxMax[0] - boxMin[0]) * (boxMax[1] - boxMin[1]) * (boxMax[2] - boxMin[2]);

  // Spacing for a theoretical infinite lattice (s0)
  const double spacingExact = std::cbrt(std::sqrt(2.0) / targetDensity);
  const auto targetParticles = static_cast<size_t>(std::round(targetDensity * volume));

  const auto countAtExactSpacing = calculateParticleCount(boxMin, boxMax, spacingExact, structure, centered);

  double bestSpacing = spacingExact;
  if (countAtExactSpacing > targetParticles) {
    // If countAtExactSpacing > targetParticles, search for a spacing s >= s0 to reduce particle count to
    // targetParticles.
    double spacingLow = spacingExact;
    double spacingHigh = spacingExact * 1.2;
    size_t countAtHighSpacing = calculateParticleCount(boxMin, boxMax, spacingHigh, structure, centered);
    while (countAtHighSpacing > targetParticles and countAtHighSpacing > 1) {
      spacingLow = spacingHigh;
      spacingHigh *= 1.2;
      countAtHighSpacing = calculateParticleCount(boxMin, boxMax, spacingHigh, structure, centered);
    }

    // Binary search for the transition around targetParticles
    constexpr size_t maxIterations = 20;
    constexpr double tolerance = 1e-10;
    for (size_t iter = 0; iter < maxIterations and (spacingHigh - spacingLow) > tolerance; ++iter) {
      const double spacingMid = spacingLow + 0.5 * (spacingHigh - spacingLow);
      const size_t countMid = calculateParticleCount(boxMin, boxMax, spacingMid, structure, centered);
      if (countMid > targetParticles) {
        spacingLow = spacingMid;
      } else {
        spacingHigh = spacingMid;
      }
    }

    // spacingLow gives count > targetParticles, spacingHigh gives count <= targetParticles.
    const size_t countLow = calculateParticleCount(boxMin, boxMax, spacingLow, structure, centered);
    const size_t countHigh = calculateParticleCount(boxMin, boxMax, spacingHigh, structure, centered);

    const size_t diffLow = (countLow >= targetParticles) ? (countLow - targetParticles) : (targetParticles - countLow);
    const size_t diffHigh =
        (countHigh >= targetParticles) ? (countHigh - targetParticles) : (targetParticles - countHigh);

    // Pick whichever is closer to targetParticles
    bestSpacing = (diffHigh <= diffLow) ? spacingHigh : spacingLow;
  }

  if (centered) {
    // Expand spacing uniformly to the largest isotropic spacing that keeps the exact same whole-unit-cell counts.
    const std::array<double, 3> unitPeriod = (structure == FCC)
                                                 ? std::array<double, 3>{std::sqrt(2.0), std::sqrt(2.0), std::sqrt(2.0)}
                                                 : std::array<double, 3>{1.0, std::sqrt(3.0), std::sqrt(8.0 / 3.0)};
    constexpr double floorTolerance = 1e-12;
    double maxFittingSpacing = std::numeric_limits<double>::infinity();
    for (size_t d = 0; d < 3; ++d) {
      const double boxLength = boxMax[d] - boxMin[d];
      if (boxLength <= 0.0) {
        return bestSpacing;
      }
      const auto cells =
          static_cast<size_t>(std::floor((boxLength / (bestSpacing * unitPeriod[d])) * (1.0 + floorTolerance)));
      if (cells >= 1) {
        maxFittingSpacing = std::min(maxFittingSpacing, boxLength / (static_cast<double>(cells) * unitPeriod[d]));
      }
    }
    if (std::isfinite(maxFittingSpacing) and maxFittingSpacing > bestSpacing) {
      const size_t countBefore = calculateParticleCount(boxMin, boxMax, bestSpacing, structure, true);
      if (calculateParticleCount(boxMin, boxMax, maxFittingSpacing, structure, true) == countBefore) {
        bestSpacing = maxFittingSpacing;
      }
    }
  }

  return bestSpacing;
}

/**
 * Fills any container with particles arranged in a closest packed lattice.
 * Particle IDs start from the default particle.
 * @tparam Container Arbitrary container class that supports addParticle().
 * @param container
 * @param boxMin
 * @param boxMax
 * @param defaultParticle Blueprint particle.
 * @param spacing closest distance between neighboring particles
 * @param structure
 * @param centered If true, places whole periodic unit cells centered symmetrically in the box.
 */
template <class Container>
void fillWithParticles(Container &container, const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                       const typename utils::ParticleTypeTrait<Container>::value &defaultParticle, const double spacing,
                       const LatticeStructure structure, const bool centered) {
  switch (structure) {
    case FCC:
      FCCGenerator::fillWithParticles(container, boxMin, boxMax, defaultParticle, spacing, centered);
      break;
    case HCP:
      HCPGenerator::fillWithParticles(container, boxMin, boxMax, defaultParticle, spacing, centered);
      break;
    default:
      utils::ExceptionHandler::exception(
          "ClosestPackedGenerator: Unknown lattice structure. Possible values: (fcc hcp)");
  }
}

}  // namespace autopas::generators::ClosestPackedGenerator