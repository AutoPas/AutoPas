/**
 * @file OctreeTests.cpp
 * @author Johannes Spies
 * @date 15.04.2021
 */

#include "OctreeTests.h"

#include <testingHelpers/commonTypedefs.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include "autopas/cells/FullParticleCell.h"
#include "autopas/containers/octree/Octree.h"
#include "autopas/containers/octree/OctreeDirection.h"
#include "autopas/containers/octree/OctreeNodeInterface.h"
#include "autopas/containers/octree/traversals/OTC18Traversal.h"
#include "autopas/options/DataLayoutOption.h"
#include "autopas/options/Newton3Option.h"
#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/tuning/selectors/ContainerSelector.h"
#include "autopas/tuning/selectors/TraversalSelector.h"
#include "autopas/utils/WrapOpenMP.h"
#include "mocks/MockPairwiseFunctor.h"
#include "testingHelpers/EmptyPairwiseFunctor.h"
#include "tests/forEach/ForEachTestHelper.h"

using ::testing::_;

/**
 * Test whether the parallel octree traversal calculates the same forces as the sequential OTC01 traversal
 * for both AoS and SoA data layouts.
 */
TEST_F(OctreeTest, testParallelTraversalForces) {
  using namespace autopas;

#ifndef AUTOPAS_USE_OPENMP
  GTEST_SKIP() << "OpenMP is not enabled.";
#else
  constexpr double cutoff = 1.0;
  constexpr double skin = 0.1;
  constexpr size_t numParticles = 500;
  constexpr size_t numHaloParticles = 50;

  const std::array<double, 3> boxMin{0., 0., 0.};
  const std::array<double, 3> boxMax{10., 10., 10.};

  // Save the original OpenMP thread setting.
  const int originalNumThreads = autopas_get_max_threads();

  // Restore the original setting when leaving the test.
  struct ThreadCountGuard {
    int original;
    ~ThreadCountGuard() { autopas_set_num_threads(original); }
  } threadCountGuard{originalNumThreads};

  // Use deterministic particle positions.
  std::vector<std::array<double, 3>> positions;
  positions.reserve(numParticles);

  for (size_t i = 0; i < numParticles; ++i) {
    positions.push_back({0.5 + (i % 10) * 0.85, 0.5 + ((i / 10) % 10) * 0.85, 0.5 + (i / 100) * 0.85});
  }

  // Halo particles near the positive x-boundary.
  std::vector<std::array<double, 3>> haloPositions;
  haloPositions.reserve(numHaloParticles);

  for (size_t i = 0; i < numHaloParticles; ++i) {
    haloPositions.push_back({10.2, 0.5 + (i % 10) * 0.85, 0.5 + (i / 10) * 0.85});
  }

  // Runs OTC01 with the specified number of threads
  // and returns forces indexed by particle ID.
  auto calculateForces = [&](DataLayoutOption dataLayout, int threadCount) {
    autopas_set_num_threads(threadCount);

    auto container = ContainerSelector<Molecule>::generateContainer(
        ContainerOption::octree,
        ContainerSelectorInfo{boxMin, boxMax, cutoff, 1.0, skin, 32, 8, 8, LoadEstimatorOption::none});

    // Use the production LJ functor, not Google Mock.
    LJFunctorType<true, false, FunctorN3Modes::Both, false> functor{cutoff};

    functor.setParticleProperties(24.0, 1.0);
    functor.setVecPattern(VectorizationPatternOption::p1xVec);

    // Insert identical owned particles.
    for (size_t i = 0; i < positions.size(); ++i) {
      container->addParticle(Molecule(positions[i], {0., 0., 0.}, i));
    }

    // Insert identical halo particles.
    for (size_t i = 0; i < haloPositions.size(); ++i) {
      Molecule particle(haloPositions[i], {0., 0., 0.}, numParticles + i);

      particle.setOwnershipState(OwnershipState::halo);
      container->addHaloParticle(particle);
    }

    // Select the existing OTC01 traversal.
    auto traversal = TraversalSelector::generateTraversal<FullParticleCell<Molecule>, decltype(functor)>(
        TraversalOption::ot_c01, functor, container->getTraversalSelectorInfo(), dataLayout,
        false  // Newton3 disabled
    );

    if (not traversal) {
      throw std::runtime_error("Traversal creation failed");
    }

    // Execute interactions.
    functor.initTraversal();
    container->rebuildNeighborLists(traversal.get());
    container->computeInteractions(traversal.get());
    functor.endTraversal(false);

    // Collect owned-particle forces.
    std::vector<std::array<double, 3>> forces(numParticles);

    size_t collected = 0;
    for (auto it = container->begin(IteratorBehavior::owned); it.isValid(); ++it) {
      forces.at(it->getID()) = it->getF();
      ++collected;
    }

    if (collected != numParticles) {
      throw std::runtime_error("Incorrect owned-particle count");
    }

    return forces;
  };

  // Test both AoS and SoA data layouts.
  for (auto layout : {DataLayoutOption::aos, DataLayoutOption::soa}) {
    // Reference: OTC01 running with one thread.
    const auto sequentialForces = calculateForces(layout, 1);

    // Parallel: same OTC01 traversal running with four threads.
    const auto parallelForces = calculateForces(layout, 4);

    ASSERT_EQ(sequentialForces.size(), parallelForces.size());

    // Compare every force component.
    for (size_t i = 0; i < sequentialForces.size(); ++i) {
      for (size_t d = 0; d < 3; ++d) {
        const double expected = sequentialForces[i][d];
        const double actual = parallelForces[i][d];

        const double tolerance = 1e-10 * std::max(1.0, std::abs(expected));

        EXPECT_NEAR(actual, expected, tolerance) << "Particle: " << i << ", dimension: " << d
                                                 << ", layout: " << (layout == DataLayoutOption::aos ? "AoS" : "SoA");
      }
    }
  }
#endif
}

/**
 * This test checks (pairwise) whether the boxes split on one layer are correctly aligned with themselves.
 */
TEST_F(OctreeTest, testDebugIndexing) {
  using namespace autopas;

  // insert more than 4 dummy particles to trigger splitting of the root leaf.

  std::array<double, 3> min = {0, 0, 0}, max = {1, 1, 1};
  std::unique_ptr<OctreeNodeInterface<ParticleFP64>> root =
      std::make_unique<OctreeLeafNode<ParticleFP64>>(min, max, nullptr, 4, 0.1, 1.0);
  // Add some dummy particles that split the nodes
  int dummyParticleCount = 8;
  for (int i = 0; i < 8; ++i) {
    auto ret = root->insert(ParticleFP64({0.01f, (double)i / (double)dummyParticleCount, 0.01f}, {0, 0, 0}, 0));
    if (ret) root = std::move(ret);
  }

  int axisPairs[3][4][2] = {
      {
          // x axis cases
          {0b000, 0b100},
          {0b001, 0b101},
          {0b010, 0b110},
          {0b011, 0b111},
      },
      {
          // y axis cases
          {0b000, 0b010},
          {0b001, 0b011},
          {0b100, 0b110},
          {0b101, 0b111},
      },
      {
          // z axis cases
          {0b000, 0b001},
          {0b010, 0b011},
          {0b100, 0b101},
          {0b110, 0b111},
      },
  };

  ASSERT_TRUE(root->hasChildren());
  for (int axis = 0; axis < 3; ++axis) {
    for (int option = 0; option < 4; ++option) {
      int box1Index = axisPairs[axis][option][0];
      int box2Index = axisPairs[axis][option][1];

      OctreeNodeInterface<ParticleFP64> *box1 = root->getChild(box1Index);
      OctreeNodeInterface<ParticleFP64> *box2 = root->getChild(box2Index);
      ASSERT_NE(box1, box2);

      auto box1Min = box1->getBoxMin();
      auto box1Max = box1->getBoxMax();
      auto box2Min = box2->getBoxMin();
      auto box2Max = box2->getBoxMax();
      ASSERT_GE(box1Max[axis], box2Min[axis]);
      ASSERT_LT(box1Min[axis], box2Min[axis]);
    }
  }
}

static bool isOdd(int n) { return (n % 2) == 1; }

/**
 * Evaluate the plane equation
 * <n, x-a> = 0
 * for n=planeNormal, a=pointOnPlane, x=test and <.,.> denotes the default inner product.
 *
 * @param planeNormal The normal vector of the plane
 * @param pointOnPlane An arbitrary point on the plane
 * @param test A point to put in the plane vector
 * @return A value close to zero if test lays in the plane
 */
static double planeEquation(std::array<double, 3> planeNormal, std::array<double, 3> pointOnPlane,
                            std::array<double, 3> test) {
  double inner = 0;
  for (int d = 0; d < 3; ++d) {
    inner += planeNormal[d] * (test[d] - pointOnPlane[d]);
  }
  return inner;
}

/**
 * Get the axis that the face is perpendicular to.
 *
 * @param f The face
 * @return An axis index: 0, 1 or 2
 */
static int getAxis(autopas::octree::Face f) { return (f - 1) >> 1; }

/**
 * This testcase checks if the indexing of octree node children works as intended.
 */
TEST_F(OctreeTest, testChildIndexing) {
  using namespace autopas::utils::ArrayMath::literals;
  using namespace autopas;

  // Create an inner node that is split once.
  std::array<double, 3> min = {0, 0, 0}, max = {1, 1, 1};
  OctreeInnerNode<ParticleFP64> inner(min, max, nullptr, 16, 1, 1.0);

  // Get the center of the node
  std::array<double, 3> center = (min + max) * 0.5;

  // Check if the child indexing works
  using Node = OctreeNodeInterface<ParticleFP64>;

  // LDB
  int ldbIndex = vertexToIndex(octree::LDB);
  Node *ldb = inner.getChild(ldbIndex);
  ASSERT_EQ(ldb->getBoxMin(), min);
  ASSERT_EQ(ldb->getBoxMax(), center);

  // LDF
  int ldfIndex = vertexToIndex(octree::LDF);
  Node *ldf = inner.getChild(ldfIndex);
  ASSERT_EQ(ldf->getBoxMin()[0], min[0]);
  ASSERT_EQ(ldf->getBoxMin()[1], min[1]);
  ASSERT_EQ(ldf->getBoxMin()[2], center[2]);
  ASSERT_EQ(ldf->getBoxMax()[0], center[0]);
  ASSERT_EQ(ldf->getBoxMax()[1], center[1]);
  ASSERT_EQ(ldf->getBoxMax()[2], max[2]);

  // LUB
  int lubIndex = vertexToIndex(octree::LUB);
  Node *lub = inner.getChild(lubIndex);
  ASSERT_EQ(lub->getBoxMin()[0], min[0]);
  ASSERT_EQ(lub->getBoxMin()[1], center[1]);
  ASSERT_EQ(lub->getBoxMin()[2], min[2]);
  ASSERT_EQ(lub->getBoxMax()[0], center[0]);
  ASSERT_EQ(lub->getBoxMax()[1], max[1]);
  ASSERT_EQ(lub->getBoxMax()[2], center[2]);

  // LUF
  int lufIndex = vertexToIndex(octree::LUF);
  Node *luf = inner.getChild(lufIndex);
  ASSERT_EQ(luf->getBoxMin()[0], min[0]);
  ASSERT_EQ(luf->getBoxMin()[1], center[1]);
  ASSERT_EQ(luf->getBoxMin()[2], center[2]);
  ASSERT_EQ(luf->getBoxMax()[0], center[0]);
  ASSERT_EQ(luf->getBoxMax()[1], max[1]);
  ASSERT_EQ(luf->getBoxMax()[2], max[2]);

  // RDB
  int rdbIndex = vertexToIndex(octree::RDB);
  Node *rdb = inner.getChild(rdbIndex);
  ASSERT_EQ(rdb->getBoxMin()[0], center[0]);
  ASSERT_EQ(rdb->getBoxMin()[1], min[1]);
  ASSERT_EQ(rdb->getBoxMin()[2], min[2]);
  ASSERT_EQ(rdb->getBoxMax()[0], max[0]);
  ASSERT_EQ(rdb->getBoxMax()[1], center[1]);
  ASSERT_EQ(rdb->getBoxMax()[2], center[2]);

  // RDF
  int rdfIndex = vertexToIndex(octree::RDF);
  Node *rdf = inner.getChild(rdfIndex);
  ASSERT_EQ(rdf->getBoxMin()[0], center[0]);
  ASSERT_EQ(rdf->getBoxMin()[1], min[1]);
  ASSERT_EQ(rdf->getBoxMin()[2], center[2]);
  ASSERT_EQ(rdf->getBoxMax()[0], max[0]);
  ASSERT_EQ(rdf->getBoxMax()[1], center[1]);
  ASSERT_EQ(rdf->getBoxMax()[2], max[2]);

  // RUB
  int rubIndex = vertexToIndex(octree::RUB);
  Node *rub = inner.getChild(rubIndex);
  ASSERT_EQ(rub->getBoxMin()[0], center[0]);
  ASSERT_EQ(rub->getBoxMin()[1], center[1]);
  ASSERT_EQ(rub->getBoxMin()[2], min[2]);
  ASSERT_EQ(rub->getBoxMax()[0], max[0]);
  ASSERT_EQ(rub->getBoxMax()[1], max[1]);
  ASSERT_EQ(rub->getBoxMax()[2], center[2]);

  // RUF
  int rufIndex = vertexToIndex(octree::RUF);
  Node *ruf = inner.getChild(rufIndex);
  ASSERT_EQ(ruf->getBoxMin(), center);
  ASSERT_EQ(ruf->getBoxMax(), max);
}

template <typename Particle_T>
static void verifyFaceNeighbor(autopas::octree::Face face, autopas::OctreeNodeInterface<Particle_T> *node,
                               autopas::OctreeNodeInterface<Particle_T> *neighbor) {
  using namespace autopas;

  int touchAxis = getAxis(face);
  int touchAxisDir = isOdd(face) ? -1 : 1;
  int oppositeDir = -1 * touchAxisDir;

  auto nodePointInclInFacePlane = (touchAxisDir == -1) ? node->getBoxMin() : node->getBoxMax();
  auto neighborPointInclInFacePlane = (oppositeDir == -1) ? neighbor->getBoxMin() : neighbor->getBoxMax();

  std::array<double, 3> normal = {0, 0, 0};
  normal[touchAxis] = 1;

  // Check if the face touches the other cube
  ASSERT_DOUBLE_EQ(planeEquation(normal, nodePointInclInFacePlane, neighborPointInclInFacePlane), 0.0);
  ASSERT_DOUBLE_EQ(planeEquation(normal, neighborPointInclInFacePlane, nodePointInclInFacePlane), 0.0);

  int overlapAxis1 = (touchAxis + 1) % 3;
  int overlapAxis2 = (overlapAxis1 + 1) % 3;

  // Check if the neighbor has volume with the leaf in the direction of the face
  ASSERT_TRUE(node->enclosesVolumeWithOtherOnAxis(overlapAxis1, neighbor));
  ASSERT_TRUE(node->enclosesVolumeWithOtherOnAxis(overlapAxis2, neighbor));
}

/**
 * Create a 3D point in a given box
 * @param min The minimum coordinate of the box
 * @param max The maximum coordinate of the box
 * @return A poorly random-sampled point in the box
 */
static std::array<double, 3> random3D(std::array<double, 3> min, std::array<double, 3> max) {
  using namespace autopas::utils::ArrayMath::literals;
  using namespace autopas;

  // Create a random point in the [0,0,0] to [1,1,1] cube
  std::array<double, 3> randomPosition = {(double)rand() / (double)RAND_MAX, (double)rand() / (double)RAND_MAX,
                                          (double)rand() / (double)RAND_MAX};

  // Map in the given space
  std::array<double, 3> dim = max - min;
  randomPosition *= dim;  // Map [0,1] to [0,width on axis]
  randomPosition += min;

  return randomPosition;
}

/**
 * Get a particle from a random distribution between min and max
 * @param min The minimum coordinate of the cube from which the position is sampled
 * @param max The maximum coordinate of the cube from which the position is sampled
 * @return A particle with no speed and id 0
 */
static autopas::ParticleBaseFP64 getRandomlyDistributedParticle(std::array<double, 3> min, std::array<double, 3> max) {
  auto randomPosition = random3D(min, max);
  return autopas::ParticleBaseFP64(randomPosition, {0, 0, 0}, 0);
}

/**
 * Create an octree filled with particles whose positions are created by a very bad random number generator
 * @param rootRef A reference in which the newly generated octree will be saved
 * @param min The minimum coordinate of the octree's bounding box
 * @param max The maximum coordinate of the octree's bounding box
 * @param randomParticleCount How many particles should be spawned
 */
static std::unique_ptr<autopas::OctreeNodeInterface<autopas::ParticleBaseFP64>> createRandomOctree(
    std::array<double, 3> min, std::array<double, 3> max, int randomParticleCount, int treeSplitThreshold = 16) {
  using namespace autopas;
  std::unique_ptr<OctreeNodeInterface<autopas::ParticleBaseFP64>> root =
      std::make_unique<OctreeLeafNode<ParticleFP64>>(min, max, nullptr, treeSplitThreshold, 1, 1.0);
  for (int particleIndex = 0; particleIndex < randomParticleCount; ++particleIndex) {
    auto randomParticle = getRandomlyDistributedParticle(min, max);
    auto ret = root->insert(randomParticle);
    if (ret) root = std::move(ret);
  }
  return root;
}

/**
 * This testcase
 * 1. instantiates an octree data structure (not the octree container itself),
 * 2. puts a fixed number of randomly distributed particles in it,
 * 3. obtains all leaves in the octree and
 * 4. checks for each leaf whether the neighbor finding routines return sane nodes for each available direction.
 * TODO: Write when a neighbor is considered sane
 */
TEST_F(OctreeTest, testNeighborLocator) {
  using namespace autopas;

  // Create an octree with a random particle configuration.
  srand(1234);
  std::unique_ptr<OctreeNodeInterface<ParticleFP64>> root = createRandomOctree({0, 0, 0}, {1, 1, 1}, 1000);

  // Find all leaves
  std::vector<OctreeLeafNode<ParticleFP64> *> leaves;
  root->appendAllLeaves(leaves);
  // Log the leaves
  FILE *out = OctreeLogger<ParticleFP64>::leavesToJSON(fopen("leaves.json", "w"), leaves);
  if (out) {
    fclose(out);
  }

  // Check the properties of each found neighbor for each leaf.
  int leafIndex = 0;
  for (auto leaf : leaves) {
    // Check for each available face if the returned neighbor is valid.
    for (auto face : octree::Tables::faces) {
      auto neighbor = leaf->GTEQ_FACE_NEIGHBOR(face);
      if (neighbor != nullptr) {
        verifyFaceNeighbor(face, leaf, neighbor);

        auto neighborLeaves = neighbor->getNeighborLeaves(face);

        for (auto neighborLeaf : neighborLeaves) {
          ASSERT_NE(neighborLeaf, nullptr);
          verifyFaceNeighbor(face, leaf, neighborLeaf);
        }
      } else {
        // TODO(johannes): The only case in which it is allowed for the GTEQ_FACE_NEIGHBOR method to return nullptr is
        //  when the requested face is also on a face of the enclosing min/max cube. This can be checked in this branch.
      }
    }

    // Check for each available edge if the returned neighbor is valid.
    for (auto edge : octree::Tables::edges) {
      auto neighbor = leaf->GTEQ_EDGE_NEIGHBOR(edge);
      if (neighbor != nullptr) {
      } else {
        // TODO(johannes): Check if the leaf is touching the border in this direction
      }
    }

    // Check for each available vertex if the returned neighbor is valid.
    for (auto vertex : octree::Tables::vertices) {
      auto neighbor = leaf->GTEQ_VERTEX_NEIGHBOR(vertex);
      if (neighbor != nullptr) {
        // Get all corners of the leaf and the neighbor

        // See if there matches only one
      } else {
        // TODO(johannes): Check if the leaf is touching the border in this direction
      }
    }

    ++leafIndex;
  }
}

/**
 * Check if the getEnclosedVolumeWith function works as expected
 */
TEST_F(OctreeTest, testOverlapVolume) {
  using namespace autopas;
  ASSERT_DOUBLE_EQ(OctreeNodeInterface<ParticleFP64>::getEnclosedVolumeWith({0, 0, 0}, {1, 1, 1}, {1, 0, 0}, {2, 1, 1}),
                   0);
  ASSERT_DOUBLE_EQ(OctreeNodeInterface<ParticleFP64>::getEnclosedVolumeWith({0, 0, 0}, {1, 1, 1}, {0, 0, 0}, {1, 1, 1}),
                   1);
  ASSERT_DOUBLE_EQ(
      OctreeNodeInterface<ParticleFP64>::getEnclosedVolumeWith({0, 0, 0}, {1, 1, 1}, {0.5, 0.5, 0.5}, {1, 1, 1}),
      0.5 * 0.5 * 0.5);
}

/**
 * Create a octree filled with particles randomly distributed across a fixed box. Then, for each particle it is checked
 * whether the range neighbor finding algorithm only finds boxes that are valid.
 */
TEST_F(OctreeTest, testRangeNeighborFinding) {
  using namespace autopas;
  using namespace autopas::utils::ArrayMath::literals;

  // Create an octree with a random particle configuration.
  std::array<double, 3> min = {0, 0, 0}, max = {1, 1, 1};
  srand(1234);
  std::unique_ptr<OctreeNodeInterface<ParticleFP64>> root = createRandomOctree(min, max, 1000);

  // Iterate all particles
  std::vector<OctreeLeafNode<ParticleFP64> *> leaves;
  root->appendAllLeaves(leaves);

  // Pick random points and see if the found boxes contain the point
  for (int pointIndex = 0; pointIndex < 1000; ++pointIndex) {
    auto randomPosition = random3D(min, max);

    for (double pseudoInteractionLength : {0.1, 1.0}) {
      auto pseudoBoxMin = randomPosition - pseudoInteractionLength;
      auto pseudoBoxMax = randomPosition + pseudoInteractionLength;

      auto containingBoxes = root->getLeavesInRange(pseudoBoxMin, pseudoBoxMax);
      for (OctreeLeafNode<ParticleFP64> *leaf : containingBoxes) {
        ASSERT_GE(leaf->getEnclosedVolumeWith(pseudoBoxMin, pseudoBoxMax), 0);
      }
    }
  }
}

/**
 * Test whether the leaf splitting behavior is correct for a leaf that cannot split.
 */
TEST_F(OctreeTest, testUnableToSplit) {
  using namespace autopas;

  // Create a small octree with a high interaction length
  std::array<double, 3> min = {}, max = {1, 1, 1};
  int unsigned treeSplitThreshold = 4;
  std::unique_ptr<OctreeNodeInterface<ParticleFP64>> root =
      std::make_unique<OctreeLeafNode<ParticleFP64>>(min, max, nullptr, treeSplitThreshold, 1.0, 1.0);
  ASSERT_FALSE(root->hasChildren());

  // Insert particles
  srand(1234);
  for (int unsigned i = 0; i < 2 * treeSplitThreshold; ++i) {
    auto particle = getRandomlyDistributedParticle(min, max);
    auto ret = root->insert(particle);
    if (ret) root = std::move(ret);

    // The node should never split because of the interaction length
    ASSERT_FALSE(root->hasChildren());
  }
}

/**
 * Test whether the leaf splitting behavior is correct for a leaf that can split.
 */
TEST_F(OctreeTest, testAbleToSplit) {
  using namespace autopas;

  // Create a small octree with a high interaction length
  std::array<double, 3> min = {}, max = {1, 1, 1};
  int unsigned treeSplitThreshold = 4;
  std::unique_ptr<OctreeNodeInterface<ParticleFP64>> root =
      std::make_unique<OctreeLeafNode<ParticleFP64>>(min, max, nullptr, treeSplitThreshold, .5, 1.);
  ASSERT_FALSE(root->hasChildren());

  // Insert particles, the first should not cause the octree to split
  srand(1234);
  for (int unsigned i = 0; i < treeSplitThreshold; ++i) {
    auto particle = getRandomlyDistributedParticle(min, max);
    auto ret = root->insert(particle);
    if (ret) root = std::move(ret);
    ASSERT_FALSE(root->hasChildren());
  }

  // These should cause the octree to split
  for (int unsigned i = 0; i < treeSplitThreshold; ++i) {
    auto particle = getRandomlyDistributedParticle(min, max);
    auto ret = root->insert(particle);
    if (ret) root = std::move(ret);
    ASSERT_TRUE(root->hasChildren());
  }
}

#if !defined(AUTOPAS_USE_OPENMP)
std::pair<OctreeTest::Vector3DList, std::vector<std::tuple<unsigned long, unsigned long, double>>>
OctreeTest::calculateForcesAndPairs(autopas::ContainerOption containerOption, autopas::TraversalOption traversalOption,
                                    autopas::DataLayoutOption dataLayoutOption, autopas::Newton3Option newton3Option,
                                    size_t numParticles, size_t numHaloParticles, std::array<double, 3> boxMin,
                                    std::array<double, 3> boxMax, double cellSizeFactor, double cutoff, double skin,
                                    unsigned int rebuildFrequency, double interactionLength,
                                    Vector3DList particlePositions, Vector3DList haloParticlePositions) {
  using namespace autopas;

  double _cutoffsquare = cutoff * cutoff;
  static constexpr double _eps{1.};
  static constexpr double _sig{1.};

  // Construct container
  auto container = ContainerSelector<Molecule>::generateContainer(
      containerOption, ContainerSelectorInfo{boxMin, boxMax, cutoff, cellSizeFactor, skin, 32, 8, 8,
                                             autopas::LoadEstimatorOption::none});

  // Create a functor that is able to calculate forces
  LJFunctorType<true /*applyShift*/, false /*useMixing*/, autopas::FunctorN3Modes::Both, false /*calculateGlobals*/>
      ljFunctor{cutoff};
  ljFunctor.setParticleProperties(_eps * 24, _sig * _sig);

  for (int unsigned i = 0; i < numParticles; ++i) {
    auto position = particlePositions[i];
    auto particle = Molecule(position, {0, 0, 0}, i);
    container->addParticle(particle);
  }

  for (int unsigned i = 0; i < numHaloParticles; ++i) {
    auto position = haloParticlePositions[i];
    auto particle = Molecule(position, {0, 0, 0}, numParticles + i);
    particle.setOwnershipState(autopas::OwnershipState::halo);
    container->addHaloParticle(particle);
  }

  // Obtain a compatible traversal
  auto traversal = TraversalSelector::generateTraversal<FullParticleCell<Molecule>, decltype(mockFunctor)>(
      traversalOption, mockFunctor, container->getTraversalSelectorInfo(), dataLayoutOption, newton3Option);

  // Specify the behavior that should be executed for each particle pair
  int unsigned numPairs = 0;
  std::vector<std::tuple<unsigned long, unsigned long, double>> particlePairs;
  bool useNewton3 = newton3Option == Newton3Option::enabled;
  EXPECT_CALL(mockFunctor, AoSFunctor(_, _, useNewton3))
      // For the call with a reference container which may use SortedCellView the functor is maybe not called depending
      // on the cutoff and particle distribution. But for Octree we check if the functor is called at least once.
      .Times(testing::AtLeast(containerOption != ContainerOption::octree ? 0 : 1))
      .WillRepeatedly(testing::WithArgs<0, 1>([&](auto &i, auto &j) {
        ++numPairs;

        // Store the particle pair interaction if it is within cutoff range
        auto dr = utils::ArrayMath::sub(i.getR(), j.getR());
        double dr2 = utils::ArrayMath::dot(dr, dr);
        // Exclude halo interactions from the diff since they are the wrong way around sometimes.
        if (dr2 <= _cutoffsquare and i.getID() < numParticles and j.getID() < numHaloParticles) {
          particlePairs.template emplace_back(i.getID(), j.getID(), dr2);
        }

        // Do, what the LJ functor would do
        ljFunctor.AoSFunctor(i, j, useNewton3);
      }));

  // non useNewton3 variant should not happen
  EXPECT_CALL(mockFunctor, AoSFunctor(_, _, not useNewton3)).Times(0);

  // Perform the traversal
  mockFunctor.initTraversal();
  container->rebuildNeighborLists(traversal.get());
  container->computeInteractions(traversal.get());
  mockFunctor.endTraversal(newton3Option);

  // NOTE(johannes): This is an interesting metric, find out whether there is "turning" point in which the octree has
  //  less interactions
  // printf("Johannes' AoS functor called %d times\n", numPairs);

  // Obtain all calculated forces
  std::vector<std::array<double, 3>> forces(numParticles), positions(numParticles);
  for (auto it = container->begin(IteratorBehavior::owned); it.isValid(); ++it) {
    EXPECT_TRUE(it->isOwned());
    auto f = it->getF();
    auto r = it->getR();
    auto id = it->getID();
    forces.at(id) = f;
    positions.at(id) = r;
  }

  return std::make_pair(forces, particlePairs);
}

/**
 * Only take the pairs that are in ref and missing in cal.
 * @param ref The set of reference interactions
 * @param cal The set of interactions to test
 * @return A list of interactions that are missing in cal
 */
static std::vector<std::tuple<unsigned long, unsigned long, double>> onlyFromRef(
    std::vector<std::tuple<unsigned long, unsigned long, double>> &ref,
    std::vector<std::tuple<unsigned long, unsigned long, double>> &cal) {
  using namespace autopas;
  std::vector<std::tuple<unsigned long, unsigned long, double>> result;
  for (auto r : ref) {
    bool found = false;
    for (auto c : cal) {
      if (std::get<0>(r) == std::get<0>(c) and std::get<1>(r) == std::get<1>(c)) {
        found = true;
        break;
      }
    }
    if (!found) {
      result.push_back(r);
    }
  }
  return result;
}

TEST_P(OctreeTest, testCustomParticleDistribution) {
  using namespace autopas::utils::ArrayMath::literals;
  using namespace autopas;

  auto [boxMax, numParticles, numHaloParticles] = GetParam();

  // Stolen from the traversalTest
  constexpr double rel_err_tolerance = 1.0e-10;
  constexpr double rel_err_tolerance_globals = 1.0e-12;

  std::array<double, 3> _boxMin{0, 0, 0};
  double _cutoff{1.};
  double skin = _cutoff * 0.1;
  unsigned int rebuildFrequency = 1;
  double interactionLength = _cutoff + skin;

  // Obtain a starting configuration
  auto containerOption = ContainerOption::octree;
  auto traversalOption = TraversalOption::ot_c01;
  auto dataLayoutOption = DataLayoutOption::aos;
  auto newton3Option = Newton3Option::disabled;
  auto cellSizeFactor = 1;

  // Pre-generate the particles

  // Initialize the RNG in order to be able to initialize both containers with the same particles
  srand(1234);

  // Fill a smaller portion of the octree region with particles
  std::vector<std::array<double, 3>> particlePositions;
  auto boxCenter = _boxMin + boxMax;
  boxCenter *= 0.5;
  for (int unsigned i = 0; i < numParticles; ++i) {
    auto position = random3D(_boxMin, boxMax);
    particlePositions.push_back(position);
  }

  // Fill the area around the octree with halo particles
  std::vector<std::array<double, 3>> haloParticlePositions;
  auto haloMin = _boxMin - interactionLength;
  auto haloMax = boxMax + interactionLength;
  for (int unsigned i = 0; i < numHaloParticles;) {
    auto position = random3D(haloMin, haloMax);
    if (!utils::inBox(position, _boxMin, boxMax)) {
      haloParticlePositions.push_back(position);
      ++i;
    }
  }

  // Calculate the forces using the octree
  auto [calculatedForces, calculatedPairs] =
      calculateForcesAndPairs(containerOption, traversalOption, dataLayoutOption, newton3Option, numParticles,
                              numHaloParticles, _boxMin, boxMax, cellSizeFactor, _cutoff, skin, rebuildFrequency,
                              interactionLength, particlePositions, haloParticlePositions);

  // Calculate the forces using the reference implementation
  auto [referenceForces, referencePairs] = calculateForcesAndPairs(
      autopas::ContainerOption::linkedCells, autopas::TraversalOption::lc_c08, autopas::DataLayoutOption::aos,
      autopas::Newton3Option::enabled, numParticles, numHaloParticles, _boxMin, boxMax, cellSizeFactor, _cutoff, skin,
      rebuildFrequency, interactionLength, particlePositions, haloParticlePositions);

  // Calculate which pairs are in the set difference between the reference pairs and the calculated pairs
  // std::sort(calculatedPairs.begin(), calculatedPairs.end());
  // std::sort(referencePairs.begin(), referencePairs.end());
  std::vector<std::tuple<long unsigned, long unsigned, double>> diff = onlyFromRef(referencePairs, calculatedPairs);
  // std::set_difference(referencePairs.begin(), referencePairs.end(), calculatedPairs.begin(), calculatedPairs.end(),
  //                     std::inserter(diff, diff.begin()));
  EXPECT_EQ(diff.size(), 0);

  // A very strange lambda expression to get the position of a halo or owned particle by one consecutive index
  auto getParticlePosition = [particlePositions = particlePositions, haloParticlePositions = haloParticlePositions,
                              numParticles = numParticles, numHaloParticles = numHaloParticles](int unsigned index) {
    std::array<double, 3> result{0, 0, 0};
    if (index < numParticles) {
      result = particlePositions[index];
    } else if (index < (numParticles + numHaloParticles)) {
      result = haloParticlePositions[index - numParticles];
    } else {
      // NOTE: Cannot use FAIL or any ASSERTion by googletest here, since they have a "return;" statement built in that
      // does not comply with the return value (std::array => non-void) of this lambda.
      throw std::runtime_error("[OctreeTests.cpp] Index out of range");
    }
    return result;
  };

  // Check whether the forces generated by the octree match the reference forces
  for (size_t i = 0; i < numParticles; ++i) {
    // Check if calculated forces match
    for (unsigned int d = 0; d < 3; ++d) {
      double calculatedForce = calculatedForces[i][d];
      double referenceForce = referenceForces[i][d];
      EXPECT_NEAR(calculatedForce, referenceForce, std::fabs(calculatedForce * rel_err_tolerance))
          << "#p" << numParticles << " #hp" << numHaloParticles << " Particle id: " << i;
    }
  }

  // Print missing interactions
  for (std::tuple<long unsigned, long unsigned, double> &tup : diff) {
    long unsigned a = std::get<0>(tup);
    long unsigned b = std::get<1>(tup);

    double dr = std::sqrt(std::get<2>(tup));
    auto p1 = getParticlePosition(a);
    auto p2 = getParticlePosition(b);
    printf("Interaction between particles %lu<->%lu (positions: %f, %f, %f, %f, %f, %f, distance: %f) is missing\n", a,
           b, p1[0], p1[1], p1[2], p2[0], p2[1], p2[2], dr);
  }
}

/**
 * Lambda to generate a readable string out of the parameters of this test.
 */
static auto toString = [](const auto &info) {
  auto [boxMax, numParticles, numHaloParticles] = info.param;
  std::stringstream resStream;
  resStream << boxMax[0] << "_" << boxMax[1] << "_" << boxMax[2] << "_NP" << std::to_string(numParticles) << "_NH"
            << std::to_string(numHaloParticles);
  std::string res = resStream.str();
  std::replace(res.begin(), res.end(), '-', '_');
  std::replace(res.begin(), res.end(), '.', '_');
  return res;
};

static std::vector<GeneratorSpec> getTestParams() {
  std::vector<GeneratorSpec> result = {};
  for (auto boxMax :
       std::vector<std::array<double, 3>>{{1.5, 1.5, 1.5}, {3.0, 3.0, 3.0}, {10.0, 10.0, 10.0}, {20.0, 20.0, 20.0}}) {
    for (auto numParticles : {40, 50, 60, 300}) {
      for (auto numHaloParticles : {0, 1, 5, 10, 80, 100}) {
        result.emplace_back(boxMax, numParticles, numHaloParticles);
      }
    }
  }
  return result;
}

INSTANTIATE_TEST_SUITE_P(OctreeTestGenerated, OctreeTest, ::testing::ValuesIn(getTestParams()), toString);
#endif

/**
 * Test whether the counter creates correct IDs
 */
TEST_F(OctreeTest, testLeafIDs) {
  using namespace autopas;

  // Create an octree with a random particle configuration.
  srand(1234);
  std::unique_ptr<OctreeNodeInterface<ParticleFP64>> root = createRandomOctree({0, 0, 0}, {100, 100, 100}, 1000, 4);

  // Get leaves
  std::vector<OctreeLeafNode<ParticleFP64> *> leaves;
  root->appendAllLeaves(leaves);
  OTC18Traversal<ParticleFP64, MockPairwiseFunctor<ParticleFP64>>::assignIDs(leaves);

  std::vector<int> ids, expected;
  for (int i = 0; i < leaves.size(); ++i) {
    ids.push_back(leaves[i]->getID());
    expected.push_back(i);
  }

  ASSERT_THAT(ids, ::testing::UnorderedElementsAreArray(expected));
}

/**
 * Adds a particle while an owned particle has moved into the region of a neighboring leaf inside the domain, as if it
 * moved there since the last container update. Splitting its old leaf at that moment used to lose the particle,
 * because it fits into none of the new children. Checks that no particle is lost.
 */
TEST_F(OctreeTest, testAddParticleWhileOwnedParticleMovedToNeighborLeaf) {
  using namespace autopas;

  // The interaction length is 1.2, so the root [0,10)^3 can split into leaves of [0,5)^3, which can split once more.
  Octree<Molecule> octree({0., 0., 0.}, {10., 10., 10.}, 1., 0.2, 1., 8, 100);
  // 16 particles (the split threshold) in the leaf [0,5)^3 and one in [5,10)^3, so that the root splits.
  for (size_t id = 0; id < 15; ++id) {
    // Add 15 "boring" particles
    octree.addParticle(Molecule({1. + 0.1 * static_cast<double>(id), 1., 1.}, {0., 0., 0.}, id));
  }
  // Add the particle which will move
  octree.addParticle(Molecule({4.95, 1., 1.}, {0., 0., 0.}, 15));
  // Add another to cause a split
  octree.addParticle(Molecule({7., 7., 7.}, {0., 0., 0.}, 16));
  ASSERT_TRUE(octree.updateContainer(false).empty());

  // Particle 15 moves from the leaf [0,5)^3 into the leaf [5,10)x[0,5)x[0,5).
  octree.forEach(
      [](auto &particle) {
        if (particle.getID() == 15) {
          particle.setR({5.05, 1., 1.});
        }
      },
      IteratorBehavior::owned);
  // The leaf [0,5)^3 still holds 16 particles, so inserting this particle into it would split it.
  // This addition would previously cause particle 15 to be lost.
  octree.addParticle(Molecule({2.5, 2., 2.}, {0., 0., 0.}, 17));

  EXPECT_TRUE(octree.updateContainer(false).empty());
  constexpr size_t numParticles = 18;
  EXPECT_EQ(octree.getNumberOfParticles(IteratorBehavior::owned), numParticles);
  EXPECT_EQ(octree.size(), numParticles);
}

/**
 * Particles added to the octree are only sorted into it by updateContainer() or rebuildNeighborLists(), otherwise they
 * are left in _particlesToAdd. These are not included in force calculations as this is simply meant as a temporary
 * buffer. Checks for an error if a force calculation is attempted with a particle in _particlesToAdd.
 */
TEST_F(OctreeTest, testComputeInteractionsThrowsWithUnsortedParticles) {
  using namespace autopas;

  constexpr double cutoff = 1.;
  constexpr double skin = 0.2;
  Octree<Molecule> octree({0., 0., 0.}, {10., 10., 10.}, cutoff, skin, 1., 8, 100);
  EmptyPairwiseFunctor<Molecule> functor;
  OTC18Traversal<Molecule, EmptyPairwiseFunctor<Molecule>> traversal(functor, cutoff, cutoff + skin,
                                                                     DataLayoutOption::aos, true);

  // The added particle.
  octree.addParticle(Molecule({1., 1., 1.}, {0., 0., 0.}, 0));
  EXPECT_ANY_THROW(octree.computeInteractions(&traversal));

  // After rebuild should be valid
  octree.rebuildNeighborLists(&traversal);
  EXPECT_NO_THROW(octree.computeInteractions(&traversal));
}

/**
 * Between rebuilds, particles can move out of their leaf by up to skin/2. Moves an owned and a halo particle out of
 * their leaves and checks that forEachInRegion() and reduceInRegion() still find them in a region that overlaps only
 * other leaves.
 */
TEST_F(OctreeTest, testForEachAndReduceInRegionFindParticlesThatLeftTheirLeaf) {
  using namespace autopas;

  constexpr double cutoff = 1.;
  constexpr double skin = 0.2;
  Octree<Molecule> octree({0., 0., 0.}, {10., 10., 10.}, cutoff, skin, 1., 8, 100);
  EmptyPairwiseFunctor<Molecule> functor;
  OTC18Traversal<Molecule, EmptyPairwiseFunctor<Molecule>> traversal(functor, cutoff, cutoff + skin,
                                                                     DataLayoutOption::aos, true);

  // Adds an owned particle at z = 1 and a halo particle with the ID offset by haloIDOffset at z = -0.5.
  constexpr size_t haloIDOffset = 100;
  auto addOwnedAndHaloParticle = [&](double x, double y, size_t id) {
    octree.addParticle(Molecule({x, y, 1.}, {0., 0., 0.}, id));
    Molecule haloParticle({x, y, -0.5}, {0., 0., 0.}, haloIDOffset + id);
    haloParticle.setOwnershipState(OwnershipState::halo);
    octree.addHaloParticle(haloParticle);
  };
  // The owned tree [0,10)^3 and the halo tree [-1.2,11.2)^3 are both centred at 5. In both, 16 particles (the split
  // threshold) in the leaf left of x = 5 and one right of it make the root split.
  for (size_t id = 0; id < 15; ++id) {
    // Add 15 "boring" particles
    addOwnedAndHaloParticle(1. + 0.1 * static_cast<double>(id), 1., id);
  }
  // Add the particle which will move
  constexpr size_t moverID = 15;
  addOwnedAndHaloParticle(4.97, 1., moverID);
  // Add another to cause a split
  addOwnedAndHaloParticle(7., 7., 16);
  // updateContainer(false) would delete the halo particles, so the particles are sorted into the trees by this instead.
  octree.rebuildNeighborLists(&traversal);

  // Both movers move by 0.08 < skin/2 out of their leaf into the region of the leaf right of x = 5.
  octree.forEach(
      [&](auto &particle) {
        if (particle.getID() % haloIDOffset == moverID) {
          particle.setR({5.05, particle.getR()[1], particle.getR()[2]});
        }
      },
      IteratorBehavior::ownedOrHalo);

  const std::array<double, 3> regionMin{5.02, 0.5, -1.};
  const std::array<double, 3> regionMax{6., 1.5, 1.5};
  // Sanity check that the movers are in none of the leaves that overlap the region.
  for (const auto cellType : {Octree<Molecule>::OWNED, Octree<Molecule>::HALO}) {
    for (const auto *leaf : octree.getCells()[cellType].getRaw()->getLeavesInRange(regionMin, regionMax)) {
      for (const auto &particle : *leaf) {
        ASSERT_NE(particle.getID() % haloIDOffset, moverID)
            << "The test setup does not move the particle out of its leaf.";
      }
    }
  }

  const std::vector<std::pair<IteratorBehavior, std::vector<size_t>>> expectedIDsByBehavior{
      {IteratorBehavior::owned, {moverID}},
      {IteratorBehavior::halo, {haloIDOffset + moverID}},
      {IteratorBehavior::ownedOrHalo, {moverID, haloIDOffset + moverID}}};
  for (const auto &behaviorAndExpectedIDs : expectedIDsByBehavior) {
    const auto &behavior = behaviorAndExpectedIDs.first;
    const auto &expectedIDs = behaviorAndExpectedIDs.second;
    SCOPED_TRACE(behavior.to_string());
    ForEachTestHelper::forEachParticleTest(
        [&](auto lambda) { octree.forEachInRegion(lambda, regionMin, regionMax, behavior); }, expectedIDs);
    ForEachTestHelper::reduceParticlesTest(
        [&](auto lambda, size_t &result) { octree.reduceInRegion(lambda, result, regionMin, regionMax, behavior); },
        expectedIDs);
  }
}
