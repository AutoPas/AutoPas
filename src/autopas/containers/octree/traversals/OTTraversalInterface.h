/**
 * @file OTTraversalInterface.h
 *
 * @author Johannes Spies
 * @date 11.05.2021
 */

#pragma once

#include "autopas/baseFunctors/CellFunctor.h"
#include "autopas/containers/cellTraversals/CellTraversal.h"
#include "autopas/containers/octree/OctreeNodeWrapper.h"
#include "autopas/options/DataLayoutOption.h"
#include "autopas/utils/DataLayoutConverter.h"

namespace autopas {

/**
 * This interface exists to provide a row interface for octree to add its cells.
 */
template <typename ParticleCell>
class OTTraversalInterface : public TraversalInterface {
  /**
   * The particle type used in this traversal.
   */
  using ParticleType = typename ParticleCell::ParticleType;

 public:
  /**
   * Create a new traversal interface, which provides functionality that is required by all octree traversals.
   *
   * @param interactionLength The interaction length
   * @param dataLayout
   * @param useNewton3
   */
  OTTraversalInterface(double interactionLength, DataLayoutOption dataLayout, bool useNewton3)
      : TraversalInterface(dataLayout, useNewton3), _interactionLength(interactionLength) {}

  /**
   * Notify the traversal about the cells that it is able to traverse.
   * @param cells A vector of size 2 containing the owned and the halo octrees.
   */
  void setCells(std::vector<OctreeNodeWrapper<ParticleType>> *cells) { _cells = cells; }

 protected:
  /**
   * Gather all leaves and load the SoA/AoS buffers.
   *
   * @param dataLayoutConverter The converter to convert the buffers
   * @param wrapper The octree to load the leaves from
   * @param leaves The list to store the leaves in
   */
  template <typename PairwiseFunctor>
  void loadBuffers(utils::DataLayoutConverter<PairwiseFunctor> &dataLayoutConverter,
                   OctreeNodeWrapper<ParticleType> *wrapper, std::vector<OctreeLeafNode<ParticleType> *> &leaves) {
    wrapper->appendAllLeaves(leaves);
    AUTOPAS_OPENMP(parallel for schedule(dynamic))
    for (size_t i = 0; i < leaves.size(); i++) {
      dataLayoutConverter.loadDataLayout(*leaves[i]);
    }
  }

  /**
   * Unload the SoA/AoS buffers and clear the gathered leaves list.
   *
   * @param dataLayoutConverter The converter to convert the buffers
   * @param leaves The list to unload the leaves from
   */
  template <typename PairwiseFunctor>
  void unloadBuffers(utils::DataLayoutConverter<PairwiseFunctor> &dataLayoutConverter,
                     std::vector<OctreeLeafNode<ParticleType> *> &leaves) {
    AUTOPAS_OPENMP(parallel for schedule(dynamic))
    for (size_t i = 0; i < leaves.size(); i++) {
      dataLayoutConverter.storeDataLayout(*leaves[i]);
    }

    // Remove the cached leaves
    leaves.clear();
  }

  /**
   * Get the octree cell that contains the owned octree.
   *
   * @return A pointer to a wrapper containing the octree root
   */
  OctreeNodeWrapper<ParticleType> *getOwned() { return dynamic_cast<OctreeNodeWrapper<ParticleType> *>(&(*_cells)[0]); }

  /**
   * Get the octree cell that contains the halo octree.
   *
   * @return A pointer to a wrapper containing the octree root
   */
  OctreeNodeWrapper<ParticleType> *getHalo() { return dynamic_cast<OctreeNodeWrapper<ParticleType> *>(&(*_cells)[1]); }

  /**
   * A list containing two cells. The cell at index 0 contains the owned octree, the cell at index 1 contains the halo
   * octree.
   */
  std::vector<OctreeNodeWrapper<ParticleType>> *_cells;

  /**
   * A list of all leaves in the owned octree
   */
  std::vector<OctreeLeafNode<ParticleType> *> _ownedLeaves;

  /**
   * A list of all leaves in the halo octree
   */
  std::vector<OctreeLeafNode<ParticleType> *> _haloLeaves;

  /**
   * The interaction length is used for finding neighbors
   */
  double _interactionLength;
};

}  // namespace autopas
