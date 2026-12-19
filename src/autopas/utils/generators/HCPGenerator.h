/**
 * @file HCPGenerator.h
 * @author F. Gratl
 * @date 21.08.20
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include "autopas/utils/ParticleTypeTrait.h"
#include "autopas/utils/logging/Logger.h"

/**
 * Generator for a hexagonally closest packed particle grid.
 */
namespace autopas::generators::HCPGenerator {

namespace internal {

/**
 * Layout parameters for centered periodic orthorhombic HCP unit-cell placement.
 */
struct CenteredLayout {
  /// Number of periodic orthorhombic unit cells placed along each axis.
  std::array<size_t, 3> numCells{0, 0, 0};
  /// Orthorhombic unit-cell periods (spacing, 2 * spacingRow, 2 * spacingLayer).
  std::array<double, 3> period{0.0, 0.0, 0.0};
  /// Symmetric wall margin from boxMin to the first atom plane along each axis.
  std::array<double, 3> offset{0.0, 0.0, 0.0};
  /// Active basis atom offsets in absolute coordinates (first numActiveBasis entries are valid).
  std::array<std::array<double, 3>, 4> activeBasis{};
  /// Number of active basis atoms per unit cell.
  size_t numActiveBasis{0};
};

/**
 * Computes a centered whole-unit-cell HCP layout within [boxMin, boxMax).
 *
 * Uses the 4-atom orthorhombic periodic HCP unit cell with periods (spacing, 2 * spacingRow, 2 * spacingLayer). Each
 * dimension fits an integer number of periodic unit cells centered symmetrically inside the box. This guarantees that
 * periodic boundary images remain at least `spacing` apart (provided each box dimension is at least `spacing`) while
 * reducing to the standard (spacing/4, yOffset, spacingLayer/2) wall standoff when the box lengths are exact multiples
 * of the unit-cell periods. If a dimension is narrower than one unit cell, only basis atoms with zero offset in that
 * dimension are placed at the midpoint.
 *
 * @param boxMin Minimum box coordinates.
 * @param boxMax Maximum box coordinates.
 * @param spacing Nearest-neighbor distance.
 * @return Layout describing cell counts, unit-cell periods, centering offsets, and active basis offsets.
 */
inline CenteredLayout computeCenteredLayout(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                            const double spacing) {
  CenteredLayout layout;
  if (spacing <= 0.0) {
    AutoPasLog(WARN, "HCPGenerator::computeCenteredLayout: Non-positive spacing ({}). Returning empty layout.",
               spacing);
    return layout;
  }

  const double spacingRow = spacing * std::sqrt(3. / 4.);
  const double spacingLayer = spacing * std::sqrt(2. / 3.);
  const double xOffset = spacing * 0.5;
  const double yOffset = spacing * std::sqrt(1. / 12.);

  layout.period = {spacing, 2.0 * spacingRow, 2.0 * spacingLayer};

  const std::array<std::array<double, 3>, 4> hcpBasis = {{
      {0.0, 0.0, 0.0},
      {xOffset, spacingRow, 0.0},
      {xOffset, yOffset, spacingLayer},
      {0.0, spacingRow + yOffset, spacingLayer},
  }};

  constexpr double floorTolerance = 16.0 * std::numeric_limits<double>::epsilon();
  std::array<double, 3> boxLength{};
  std::array<bool, 3> fullCell{};
  for (size_t d = 0; d < 3; ++d) {
    boxLength[d] = boxMax[d] - boxMin[d];
    if (boxLength[d] <= 0.0) {
      return layout;
    }
    const auto cells = static_cast<size_t>(std::floor((boxLength[d] / layout.period[d]) * (1.0 + floorTolerance)));
    if (cells >= 1) {
      layout.numCells[d] = cells;
      fullCell[d] = true;
    } else {
      layout.numCells[d] = 1;
      fullCell[d] = false;
    }
  }

  std::array<double, 3> maxBasis = {0.0, 0.0, 0.0};
  for (const auto &basis : hcpBasis) {
    if ((fullCell[0] or basis[0] == 0.0) and (fullCell[1] or basis[1] == 0.0) and (fullCell[2] or basis[2] == 0.0)) {
      layout.activeBasis[layout.numActiveBasis++] = basis;
      for (size_t d = 0; d < 3; ++d) {
        maxBasis[d] = std::max(maxBasis[d], basis[d]);
      }
    }
  }

  for (size_t d = 0; d < 3; ++d) {
    const double span =
        fullCell[d] ? (static_cast<double>(layout.numCells[d] - 1) * layout.period[d] + maxBasis[d]) : 0.0;
    layout.offset[d] = 0.5 * (boxLength[d] - span);
  }

  return layout;
}

}  // namespace internal

/**
 * Calculates the number of particles generated in an HCP lattice within [boxMin, boxMax) in O(1) time.
 * @param boxMin
 * @param boxMax
 * @param spacing Nearest-neighbor distance d.
 * @param centeredAlignment If true, places whole periodic unit cells centered symmetrically in the box.
 * @return Number of particles.
 */
inline size_t getNumberOfParticles(const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                                   const double spacing = 1.0, const bool centeredAlignment = false) {
  if (spacing <= 0.0) {
    AutoPasLog(WARN, "HCPGenerator::getNumberOfParticles: Non-positive spacing ({}). Returning 0.", spacing);
    return 0;
  }

  if (centeredAlignment) {
    const auto layout = internal::computeCenteredLayout(boxMin, boxMax, spacing);
    return layout.numActiveBasis * layout.numCells[0] * layout.numCells[1] * layout.numCells[2];
  }

  const double spacingRow = spacing * sqrt(3. / 4.);
  const double spacingLayer = spacing * sqrt(2. / 3.);
  const double xOffset = spacing * 1. / 2.;
  const double yOffset = spacing * sqrt(1. / 12.);

  auto countSteps = [](const double start, const double stop, const double step) -> size_t {
    if (stop <= start or step <= 0.0) {
      return 0;
    }
    const auto count = static_cast<size_t>(std::ceil((stop - start) / step));
    return count;
  };

  const size_t numLayersZ = countSteps(boxMin[2], boxMax[2], spacingLayer);
  if (numLayersZ == 0) {
    return 0;
  }
  const size_t numEvenLayers = (numLayersZ + 1) / 2;
  const size_t numOddLayers = numLayersZ / 2;

  const double startYEven = boxMin[1];
  const size_t nyEvenLayer = countSteps(startYEven, boxMax[1], spacingRow);

  const double startYOdd = boxMin[1] + yOffset;
  const size_t nyOddLayer = countSteps(startYOdd, boxMax[1], spacingRow);

  const double startXEvenRow = boxMin[0];
  const size_t nxEvenRow = countSteps(startXEvenRow, boxMax[0], spacing);

  const double startXOddRow = boxMin[0] + xOffset;
  const size_t nxOddRow = countSteps(startXOddRow, boxMax[0], spacing);

  const size_t nyEvenLayerEvenRows = (nyEvenLayer + 1) / 2;
  const size_t nyEvenLayerOddRows = nyEvenLayer / 2;
  const size_t particlesPerEvenLayer = nyEvenLayerEvenRows * nxEvenRow + nyEvenLayerOddRows * nxOddRow;

  const size_t nyOddLayerOddRows = (nyOddLayer + 1) / 2;
  const size_t nyOddLayerEvenRows = nyOddLayer / 2;
  const size_t particlesPerOddLayer = nyOddLayerOddRows * nxOddRow + nyOddLayerEvenRows * nxEvenRow;

  return numEvenLayers * particlesPerEvenLayer + numOddLayers * particlesPerOddLayer;
}

/**
 * Fills any container (also AutoPas object) with hexagonally closest packed particles.
 * Particle properties will be used from the default particle. Particle IDs start from the default particle.
 * @tparam Container Arbitrary container class that needs to support addParticle().
 * @param container
 * @param boxMin
 * @param boxMax
 * @param defaultParticle
 * @param spacing Distance between all neighboring particles
 * @param centeredAlignment If true, places whole periodic unit cells centered symmetrically in the box.
 */
template <class Container>
void fillWithParticles(Container &container, const std::array<double, 3> &boxMin, const std::array<double, 3> &boxMax,
                       const typename utils::ParticleTypeTrait<Container>::value &defaultParticle =
                           typename utils::ParticleTypeTrait<Container>::value(),
                       const double spacing = 1., const bool centeredAlignment = false) {
  if (spacing <= 0.0) {
    AutoPasLog(WARN, "HCPGenerator::fillWithParticles: Non-positive spacing ({}). No particles generated.", spacing);
    return;
  }

  size_t id = defaultParticle.getID();

  if (centeredAlignment) {
    const auto [numCells, period, offset, activeBasis, numActiveBasis] =
        internal::computeCenteredLayout(boxMin, boxMax, spacing);
    auto cellOriginCoord = [&](const size_t d, const size_t idx) {
      const double coord = boxMin[d] + offset[d] + (idx > 0 ? static_cast<double>(idx) * period[d] : 0.0);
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

  // Spacing in y direction when only moving 60° on the unit circle. Or the height in an equilateral triangle.
  const double spacingRow = spacing * sqrt(3. / 4.);
  // Spacing in z direction. Height in an equilateral tetrahedron.
  const double spacingLayer = spacing * sqrt(2. / 3.);
  // Shorter part of the bisectrix when split at the intersection of all bisectrices.
  const double xOffset = spacing * 1. / 2.;
  // Shorter part of the bisectrix when split at the intersection of all bisectrices.
  const double yOffset = spacing * sqrt(1. / 12.);

  // The packing alternates between odd and even layers and rows
  bool evenLayer = true;

  for (double z = boxMin[2]; z < boxMax[2]; z += spacingLayer) {
    const double startY = evenLayer ? boxMin[1] : boxMin[1] + yOffset;
    bool evenRow = evenLayer;  // To ensure layers are alternating as for hexagonal close packed.
    for (double y = startY; y < boxMax[1]; y += spacingRow) {
      const double startX = evenRow ? boxMin[0] : boxMin[0] + xOffset;
      for (double x = startX; x < boxMax[0]; x += spacing) {
        auto p = defaultParticle;
        p.setR({x, y, z});
        p.setID(id++);
        container.addParticle(p);
      }
      evenRow = not evenRow;
    }
    evenLayer = not evenLayer;
  }
};
};  // namespace autopas::generators::HCPGenerator
