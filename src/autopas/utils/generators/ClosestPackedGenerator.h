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
#include "autopas/utils/logging/Logger.h"

/**
 * Generator for closest packed particle lattices (FCC or HCP), including the choice of the particle spacing for a
 * target density.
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

namespace internal {

/**
 * Finds a spacing near spacingExact whose particle count is as close as possible to targetParticles.
 * Uses monotonicity of particle count with respect to spacing: brackets targetParticles, then binary searches.
 */
inline double findClosestSpacing(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                 const double spacingExact, const size_t targetParticles,
                                 const LatticeStructure structure, const bool centered) {
  auto countAt = [&](double spacing) { return calculateParticleCount(boxMin, boxMax, spacing, structure, centered); };

  const size_t initialCount = countAt(spacingExact);
  if (initialCount == targetParticles) {
    return spacingExact;
  }

  // Bracket targetParticles so that countAt(spacingLow) >= targetParticles >= countAt(spacingHigh).
  double spacingLow = spacingExact;
  double spacingHigh = spacingExact;
  constexpr size_t maxBracketSteps = 100;
  if (initialCount > targetParticles) {
    for (size_t step = 0; step < maxBracketSteps; ++step) {
      spacingHigh *= 1.2;
      const size_t countHigh = countAt(spacingHigh);
      if (countHigh <= targetParticles or countHigh <= 1) {
        break;
      }
      spacingLow = spacingHigh;
    }
  } else {
    for (size_t step = 0; step < maxBracketSteps; ++step) {
      spacingLow *= 0.8;
      if (countAt(spacingLow) >= targetParticles) {
        break;
      }
      spacingHigh = spacingLow;
    }
  }

  // Binary search for the transition across targetParticles.
  constexpr size_t maxIterations = 30;
  constexpr double tolerance = 1e-10;
  for (size_t iter = 0; iter < maxIterations and (spacingHigh - spacingLow) > tolerance; ++iter) {
    const double spacingMid = spacingLow + 0.5 * (spacingHigh - spacingLow);
    if (countAt(spacingMid) > targetParticles) {
      spacingLow = spacingMid;
    } else {
      spacingHigh = spacingMid;
    }
  }

  // Pick whichever endpoint is closer to targetParticles (preferring the larger spacing on ties).
  const size_t countLow = countAt(spacingLow);
  const size_t countHigh = countAt(spacingHigh);
  const size_t diffLow = (countLow >= targetParticles) ? (countLow - targetParticles) : (targetParticles - countLow);
  const size_t diffHigh =
      (countHigh >= targetParticles) ? (countHigh - targetParticles) : (targetParticles - countHigh);
  return (diffHigh <= diffLow) ? spacingHigh : spacingLow;
}

/**
 * Expands a centered lattice spacing uniformly to the largest isotropic spacing that keeps the exact same
 * whole-unit-cell counts in every dimension.
 */
inline double expandSpacingToFitUnitCells(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                          const double spacing, const LatticeStructure structure) {
  const std::array<double, 3> unitPeriod = (structure == FCC)
                                               ? std::array<double, 3>{std::sqrt(2.0), std::sqrt(2.0), std::sqrt(2.0)}
                                               : std::array<double, 3>{1.0, std::sqrt(3.0), std::sqrt(8.0 / 3.0)};
  constexpr double floorTolerance = 16.0 * std::numeric_limits<double>::epsilon();
  double maxFittingSpacing = std::numeric_limits<double>::infinity();
  for (size_t d = 0; d < 3; ++d) {
    const double boxLength = boxMax[d] - boxMin[d];
    const auto cells =
        static_cast<size_t>(std::floor((boxLength / (spacing * unitPeriod[d])) * (1.0 + floorTolerance)));
    if (cells >= 1) {
      maxFittingSpacing = std::min(maxFittingSpacing, boxLength / (static_cast<double>(cells) * unitPeriod[d]));
    }
  }
  if (std::isfinite(maxFittingSpacing) and maxFittingSpacing > spacing) {
    const size_t countBefore = calculateParticleCount(boxMin, boxMax, spacing, structure, true);
    if (calculateParticleCount(boxMin, boxMax, maxFittingSpacing, structure, true) == countBefore) {
      return maxFittingSpacing;
    }
  }
  return spacing;
}

}  // namespace internal

/**
 * Computes an optimized particle spacing for a target density in a given bounding box.
 * Starting from the theoretical bulk spacing s0 = cbrt(sqrt(2) / density), searches upward when the initial particle
 * count exceeds round(density * volume) or downward when it falls below, picking whichever spacing makes the resulting
 * total particle count as close to round(density * volume) as possible.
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
 * @return Optimized particle spacing.
 */
inline double optimizeSpacingForDensity(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                        const double targetDensity, const LatticeStructure structure,
                                        const bool centered) {
  const double boxLengthX = boxMax[0] - boxMin[0];
  const double boxLengthY = boxMax[1] - boxMin[1];
  const double boxLengthZ = boxMax[2] - boxMin[2];
  if (targetDensity <= 0.0 or boxLengthX <= 0.0 or boxLengthY <= 0.0 or boxLengthZ <= 0.0) {
    AutoPasLog(WARN,
               "ClosestPackedGenerator::optimizeSpacingForDensity: Non-positive target density ({}) or box extent.",
               targetDensity);
    return 0.0;
  }

  const double volume = boxLengthX * boxLengthY * boxLengthZ;
  const double spacingExact = std::cbrt(std::sqrt(2.0) / targetDensity);
  const auto targetParticles = static_cast<size_t>(std::round(targetDensity * volume));

  double bestSpacing = internal::findClosestSpacing(boxMin, boxMax, spacingExact, targetParticles, structure, centered);
  if (centered) {
    // This is useful for seamless periodic boundaries
    bestSpacing = internal::expandSpacingToFitUnitCells(boxMin, boxMax, bestSpacing, structure);
  }

  const size_t achievedCount = calculateParticleCount(boxMin, boxMax, bestSpacing, structure, centered);
  const double achievedDensity = static_cast<double>(achievedCount) / volume;
  const double relativeErrorPercent = std::abs(achievedDensity - targetDensity) / targetDensity * 100.0;
  if (relativeErrorPercent > 1.0) {
    AutoPasLog(WARN,
               "ClosestPackedGenerator: Achieved density ({:.6g}, {} particles) differs from target density ({:.6g}) "
               "by {:.2f}%.",
               achievedDensity, achievedCount, targetDensity, relativeErrorPercent);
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