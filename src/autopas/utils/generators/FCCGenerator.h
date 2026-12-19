/**
 * @file FCCGenerator.h
 * @author muehlhaeusser
 * @date 05.09.2026
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "autopas/utils/ParticleTypeTrait.h"
#include "autopas/utils/logging/Logger.h"

/**
 * Generator for a face-centered cubic (FCC) particle grid.
 */
namespace autopas::generators::FCCGenerator {

namespace internal {
/**
 * Basis coordinates for conventional cubic FCC unit cell normalized by lattice constant a.
 */
inline constexpr std::array<std::array<double, 3>, 4> fccBasis = {{
    {0.0, 0.0, 0.0},
    {0.5, 0.5, 0.0},
    {0.5, 0.0, 0.5},
    {0.0, 0.5, 0.5},
}};

/**
 * Layout parameters for centered periodic FCC unit-cell placement.
 */
struct CenteredLayout {
  /// Number of periodic unit cells placed along each axis.
  std::array<size_t, 3> numCells{0, 0, 0};
  /// Symmetric wall margin from boxMin to the first atom plane along each axis.
  std::array<double, 3> offset{0.0, 0.0, 0.0};
  /// Active basis atom offsets in absolute coordinates (first numActiveBasis entries are valid).
  std::array<std::array<double, 3>, 4> activeBasis{};
  /// Number of active basis atoms per unit cell.
  size_t numActiveBasis{0};
};

/**
 * Computes a centered whole-unit-cell FCC layout within [boxMin, boxMax).
 *
 * Each dimension fits an integer number of periodic cubic unit cells centered symmetrically inside the box. This
 * guarantees that periodic boundary images remain at least `spacing` apart (provided each box dimension is at least
 * `spacing`) while reducing to the standard a/4 wall standoff when the box length is an exact multiple of a. If a
 * dimension is narrower than one unit cell, only basis atoms with zero offset in that dimension are placed at the
 * midpoint.
 *
 * @param boxMin Minimum box coordinates.
 * @param boxMax Maximum box coordinates.
 * @param latticeConstant FCC cubic lattice constant a = sqrt(2) * spacing.
 * @return Layout describing cell counts, centering offsets, and active basis offsets (in absolute coordinates).
 */
inline CenteredLayout computeCenteredLayout(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                            const double latticeConstant) {
  CenteredLayout layout;
  if (latticeConstant <= 0.0) {
    AutoPasLog(WARN, "FCCGenerator::computeCenteredLayout: Non-positive lattice constant ({}). Returning empty layout.",
               latticeConstant);
    return layout;
  }

  constexpr double floorTolerance = 16.0 * std::numeric_limits<double>::epsilon();
  std::array<double, 3> boxLength{};
  std::array<bool, 3> fullCell{};
  for (size_t d = 0; d < 3; ++d) {
    boxLength[d] = boxMax[d] - boxMin[d];
    if (boxLength[d] <= 0.0) {
      return layout;
    }
    const auto cells = static_cast<size_t>(std::floor((boxLength[d] / latticeConstant) * (1.0 + floorTolerance)));
    if (cells >= 1) {
      layout.numCells[d] = cells;
      fullCell[d] = true;
    } else {
      layout.numCells[d] = 1;
      fullCell[d] = false;
    }
  }

  std::array<double, 3> maxBasis = {0.0, 0.0, 0.0};
  for (const auto &basis : fccBasis) {
    if ((fullCell[0] or basis[0] == 0.0) and (fullCell[1] or basis[1] == 0.0) and (fullCell[2] or basis[2] == 0.0)) {
      const std::array<double, 3> scaledBasis = {
          basis[0] == 0.0 ? 0.0 : basis[0] * latticeConstant,
          basis[1] == 0.0 ? 0.0 : basis[1] * latticeConstant,
          basis[2] == 0.0 ? 0.0 : basis[2] * latticeConstant,
      };
      layout.activeBasis[layout.numActiveBasis++] = scaledBasis;
      for (size_t d = 0; d < 3; ++d) {
        maxBasis[d] = std::max(maxBasis[d], scaledBasis[d]);
      }
    }
  }

  for (size_t d = 0; d < 3; ++d) {
    const double span =
        fullCell[d] ? (static_cast<double>(layout.numCells[d] - 1) * latticeConstant + maxBasis[d]) : 0.0;
    layout.offset[d] = 0.5 * (boxLength[d] - span);
  }

  return layout;
}

}  // namespace internal

/**
 * Calculates the number of particles generated in an FCC lattice within [boxMin, boxMax) in O(1) time.
 * @param boxMin
 * @param boxMax
 * @param spacing Nearest-neighbor distance d.
 * @param centeredAlignment If true, places whole periodic unit cells centered symmetrically in the box.
 * @return Number of particles.
 */
inline size_t getNumberOfParticles(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                   const double spacing = 1.0, const bool centeredAlignment = false) {
  if (spacing <= 0.0) {
    AutoPasLog(WARN, "FCCGenerator::getNumberOfParticles: Non-positive spacing ({}). Returning 0.", spacing);
    return 0;
  }

  const double latticeConstant = std::sqrt(2.0) * spacing;
  if (centeredAlignment) {
    const auto layout = internal::computeCenteredLayout(boxMin, boxMax, latticeConstant);
    return layout.numActiveBasis * layout.numCells[0] * layout.numCells[1] * layout.numCells[2];
  }

  if (boxMax[0] <= boxMin[0] or boxMax[1] <= boxMin[1] or boxMax[2] <= boxMin[2]) {
    return 0;
  }

  auto countIndices = [&](const double bMin, const double bMax, const double basisVal) -> size_t {
    const double basisOffset = basisVal * latticeConstant;
    const double startPos = bMin + basisOffset;
    if (startPos >= bMax) {
      return 0;
    }
    const size_t numCells = std::max<size_t>(1, static_cast<size_t>(std::ceil((bMax - bMin) / latticeConstant)));
    auto posAt = [&](const size_t idx) { return (bMin + static_cast<double>(idx) * latticeConstant) + basisOffset; };
    size_t count = std::min(numCells, static_cast<size_t>(std::ceil((bMax - startPos) / latticeConstant)));
    while (count > 0 and posAt(count - 1) >= bMax) {
      --count;
    }
    while (count < numCells and posAt(count) < bMax) {
      ++count;
    }
    return count;
  };

  size_t totalCount = 0;
  for (const auto &basis : internal::fccBasis) {
    size_t basisCount = 1;
    for (size_t d = 0; d < 3; ++d) {
      basisCount *= countIndices(boxMin[d], boxMax[d], basis[d]);
    }
    totalCount += basisCount;
  }
  return totalCount;
}

/**
 * Fills any container with particles arranged in a conventional Face-Centered Cubic (FCC) lattice.
 * Particle IDs start from the default particle.
 * @tparam Container Arbitrary container class that supports addParticle().
 * @param container
 * @param boxMin
 * @param boxMax
 * @param defaultParticle Blueprint particle.
 * @param spacing Nearest-neighbor distance d.
 * @param centeredAlignment If true, places whole periodic unit cells centered symmetrically in the box.
 */
template <class Container>
void fillWithParticles(Container &container, const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                       const typename utils::ParticleTypeTrait<Container>::value &defaultParticle =
                           typename utils::ParticleTypeTrait<Container>::value(),
                       const double spacing = 1.0, const bool centeredAlignment = false) {
  if (spacing <= 0.0) {
    AutoPasLog(WARN, "FCCGenerator::fillWithParticles: Non-positive spacing ({}). No particles generated.", spacing);
    return;
  }

  const double latticeConstant = std::sqrt(2.0) * spacing;
  size_t id = defaultParticle.getID();

  if (centeredAlignment) {
    const auto [numCells, offset, activeBasis, numActiveBasis] =
        internal::computeCenteredLayout(boxMin, boxMax, latticeConstant);
    auto cellOriginCoord = [&](const size_t d, const size_t idx) {
      const double coord = boxMin[d] + offset[d] + (idx > 0 ? static_cast<double>(idx) * latticeConstant : 0.0);
      return (coord >= boxMax[d]) ? std::nextafter(boxMax[d], boxMin[d]) : coord;
    };
    for (size_t z = 0; z < numCells[2]; ++z) {
      for (size_t y = 0; y < numCells[1]; ++y) {
        for (size_t x = 0; x < numCells[0]; ++x) {
          const std::array<double, 3> cellOrigin = {
              cellOriginCoord(0, x),
              cellOriginCoord(1, y),
              cellOriginCoord(2, z),
          };
          for (size_t b = 0; b < numActiveBasis; ++b) {
            const std::array<double, 3> pos = {
                cellOrigin[0] + activeBasis[b][0],
                cellOrigin[1] + activeBasis[b][1],
                cellOrigin[2] + activeBasis[b][2],
            };
            auto p = defaultParticle;
            p.setR(pos);
            p.setID(id++);
            container.addParticle(p);
          }
        }
      }
    }
    return;
  }

  if (boxMax[0] <= boxMin[0] or boxMax[1] <= boxMin[1] or boxMax[2] <= boxMin[2]) {
    return;
  }

  const size_t numCellsX = std::max<size_t>(1, std::ceil((boxMax[0] - boxMin[0]) / latticeConstant));
  const size_t numCellsY = std::max<size_t>(1, std::ceil((boxMax[1] - boxMin[1]) / latticeConstant));
  const size_t numCellsZ = std::max<size_t>(1, std::ceil((boxMax[2] - boxMin[2]) / latticeConstant));

  for (size_t z = 0; z < numCellsZ; ++z) {
    for (size_t y = 0; y < numCellsY; ++y) {
      for (size_t x = 0; x < numCellsX; ++x) {
        const std::array<double, 3> cellOrigin = {
            boxMin[0] + static_cast<double>(x) * latticeConstant,
            boxMin[1] + static_cast<double>(y) * latticeConstant,
            boxMin[2] + static_cast<double>(z) * latticeConstant,
        };
        for (const auto &basis : internal::fccBasis) {
          const std::array<double, 3> pos = {
              cellOrigin[0] + basis[0] * latticeConstant,
              cellOrigin[1] + basis[1] * latticeConstant,
              cellOrigin[2] + basis[2] * latticeConstant,
          };
          if (pos[0] >= boxMin[0] and pos[0] < boxMax[0] and pos[1] >= boxMin[1] and pos[1] < boxMax[1] and
              pos[2] >= boxMin[2] and pos[2] < boxMax[2]) {
            auto p = defaultParticle;
            p.setR(pos);
            p.setID(id++);
            container.addParticle(p);
          }
        }
      }
    }
  }
}

}  // namespace autopas::generators::FCCGenerator
