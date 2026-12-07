/**
 * @file ParticleCellHelpers.h
 * @author seckler
 * @date 17.06.19
 */

#pragma once
#include "autopas/utils/ArrayMath.h"

namespace autopas::internal {
/**
 * Updates a found particle within cellI to the values of particleI.
 * Checks whether a particle with the same id as particleI is within the cell
 * cellI and close to particleI, and overwrites the particle with particleI, if it is found.
 * @param cell
 * @param particle
 * @param absError maximal distance the previous particle is allowed to be away from the new particle.
 * @tparam CellType
 * @return true if the particle was updated, false otherwise.
 * @note The position is checked, because there might be more than one particle with the same id in the same cell or in
 * neighboring cells.
 * @note The cell is not locked. If iterating the cell is not thread safe, the caller has to lock it.
 */
template <class CellType>
static bool checkParticleInCellAndUpdateByIDAndPosition(CellType &cell, const typename CellType::ParticleType &particle,
                                                        double absError) {
  using namespace autopas::utils::ArrayMath::literals;
  for (auto &p : cell) {
    if (p.getID() == particle.getID()) {
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
      // Measure against the position at the last list rebuild, not last iteration's position. A halo that moved
      // >= absError since the rebuild is not matched and ends up in the halo buffer (remainder traversal).
      const auto distanceVec = p.getRAtRebuild() - particle.getR();
#else
      auto distanceVec = p.getR() - particle.getR();
#endif
      auto distanceSqr = autopas::utils::ArrayMath::dot(distanceVec, distanceVec);
      if (distanceSqr < absError * absError) {
#ifdef AUTOPAS_ENABLE_DYNAMIC_CONTAINERS
        // Preserve the _rAtRebuild for the halo particles as this is used to check for the dynamic rebuild/ add fast
        // particle criteria. Also, this is what is relevant for this AutoPas's container correctness.
        const auto rAtRebuild = p.getRAtRebuild();
        p = particle;
        p.setRAtRebuild(rAtRebuild);
#else
        p = particle;
#endif
        // found the particle, returning.
        return true;
      }
    }
  }
  return false;
}
}  // namespace autopas::internal
