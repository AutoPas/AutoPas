/**
 * @file RegularGridDecomposition.cpp
 * @author J. Körner
 * @date 19.04.2021
 */
#include "RegularGridDecomposition.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numeric>
#include <span>

#include "DomainTools.h"
#include "autopas/AutoPas.h"
#include "autopas/utils/ArrayMath.h"
#include "autopas/utils/ArrayUtils.h"
#include "autopas/utils/Math.h"
#include "autopas/utils/Quaternion.h"
#include "autopas/utils/WrapOpenMP.h"
#include "src/ParticleCommunicator.h"
#include "src/TypeDefinitions.h"

RegularGridDecomposition::RegularGridDecomposition(const MDFlexConfig &configuration)
    : _loadBalancerOption(configuration.loadBalancer.value),
      _cutoffWidth(configuration.cutoff.value),
      _skinWidth(configuration.verletSkinRadius.value),
      _rebuildFrequency(configuration.verletRebuildFrequency.value),
#if MD_FLEXIBLE_MODE == DEM
      _demElasticStiffness(configuration.demElasticStiffness.value),
      _demNormalViscosity(configuration.demNormalViscosity.value),
#endif
      _globalBoxMin(configuration.boxMin.value),
      _globalBoxMax(configuration.boxMax.value),
      _boundaryType(configuration.boundaryOption.value),
      _mpiCommunicationNeeded(
#if defined(AUTOPAS_INCLUDE_MPI)
          true
#else
          false
#endif
      ) {
  autopas::AutoPas_MPI_Comm_size(AUTOPAS_MPI_COMM_WORLD, &_subdomainCount);
  // if there is only one rank, but we are running with MPI we actually do not need it.
  if (_subdomainCount == 1) {
    _mpiCommunicationNeeded = false;
  }

  _decomposition = DomainTools::generateDecomposition(_subdomainCount, configuration.subdivideDimension.value);

#if MD_FLEXIBLE_MODE == DEM
  // For DEM reflection, a spherical particle interacts with a reflective boundary when its distance to the wall is
  // smaller than its radius.
  double maxRadius{0};
  for (const auto &[_, radius] : configuration.radiusMap.value) {
    maxRadius = std::max(maxRadius, radius);
  }
  _maxReflectiveSkin = maxRadius;
#else
  // For reflection, we interact particles with their 'mirror' only if it would cause a repulsive force. This occurs
  // only for particles within sixthRootOfTwo * sigma / 2.0 of the boundary. For minimal redundant iterating over
  // particles, we iterate once over particles within the largest possible range where a particle might experience a
  // repulsion, i.e. sixthRootOfTwo * maxSigma / 2.0.
  double maxSigma{0};
  for (const auto &[_, sigma] : configuration.sigmaMap.value) {
    maxSigma = std::max(maxSigma, sigma);
  }
  _maxReflectiveSkin = sixthRootOfTwo * maxSigma / 2.;
#endif

  // initialize _communicator and _domainIndex
  initializeMPICommunicator();
  // initialize _planarCommunicators and domainID
  initializeLocalDomain();
  // initialize _localBoxMin/Max
  initializeLocalBox();
  // initialize _neighborDomainIndices
  initializeNeighborIndices();

  _threadHaloBuffers.resize(autopas::autopas_get_max_threads());

#if defined(MD_FLEXIBLE_ENABLE_ALLLBL)
  if (_loadBalancerOption == options::LoadBalancerOption::all) {
    _allLoadBalancer = std::make_unique<ALL::ALL<double, double>>(ALL::TENSOR, _dimensionCount, 0);
    _allLoadBalancer->setCommunicator(reinterpret_cast<MPI_Comm>(_communicator));

    const double minDomainSize = 2 * (_cutoffWidth + _skinWidth);
    _allLoadBalancer->setMinDomainSize({minDomainSize, minDomainSize, minDomainSize});
    _allLoadBalancer->setup();
  }
#else
  if (_domainIndex == 0 and _loadBalancerOption == options::LoadBalancerOption::all) {
    throw std::runtime_error(
        "RegularGridDecomposition.cpp: Constructor called with loadBalancerOption == ALL but "
        "ALL load balancer has been disabled during compile time.");
  }
#endif
}

RegularGridDecomposition::~RegularGridDecomposition() = default;

void RegularGridDecomposition::update(const double &work) {
  if (_mpiCommunicationNeeded) {
    switch (_loadBalancerOption) {
      case options::LoadBalancerOption::invertedPressure: {
        balanceWithInvertedPressureLoadBalancer(work);
        break;
      }
      case options::LoadBalancerOption::all: {
        balanceWithAllLoadBalancer(work);
        break;
      }
      default: {
        // do nothing
      }
    }
  }
}

void RegularGridDecomposition::initializeMPICommunicator() {
  // have to cast away const because MPI requires it
  autopas::AutoPas_MPI_Cart_create(AUTOPAS_MPI_COMM_WORLD, _dimensionCount, _decomposition.data(),
                                   const_cast<int *>(_periods.data()), true, &_communicator);
  autopas::AutoPas_MPI_Comm_rank(_communicator, &_domainIndex);
}

void RegularGridDecomposition::initializeLocalDomain() {
  // have to cast away const because MPI requires it
  autopas::AutoPas_MPI_Cart_get(_communicator, _dimensionCount, _decomposition.data(),
                                const_cast<int *>(_periods.data()), _domainId.data());

  // Create planar communicators used for diffuse load balancing.
  for (int i = 0; i < _dimensionCount; ++i) {
    if (_mpiCommunicationNeeded) {
      const int key = _decomposition[(i + 1) % _dimensionCount] * _domainId[(i + 2) % _dimensionCount] +
                      _domainId[(i + 1) % _dimensionCount];
      autopas::AutoPas_MPI_Comm_split(_communicator, _domainId[i], key, &_planarCommunicators[i]);
    } else {
      _planarCommunicators[i] = AUTOPAS_MPI_COMM_WORLD;
    }
  }
}

void RegularGridDecomposition::initializeLocalBox() {
  for (int i = 0; i < 3; ++i) {
    const double localBoxWidth = (_globalBoxMax[i] - _globalBoxMin[i]) / static_cast<double>(_decomposition[i]);

    _localBoxMin[i] = _domainId[i] * localBoxWidth + _globalBoxMin[i];
    _localBoxMax[i] = (_domainId[i] + 1) * localBoxWidth + _globalBoxMin[i];
  }
}

void RegularGridDecomposition::initializeNeighborIndices() {
  for (int i = 0; i < 3; ++i) {
    auto neighborIndex = i * 2;
    auto precedingNeighborId = _domainId;
    precedingNeighborId[i] = (--precedingNeighborId[i] + _decomposition[i]) % _decomposition[i];
    _neighborDomainIndices[neighborIndex] = DomainTools::convertIdToIndex(precedingNeighborId, _decomposition);

    ++neighborIndex;
    auto succeedingNeighborId = _domainId;
    succeedingNeighborId[i] = (++succeedingNeighborId[i] + _decomposition[i]) % _decomposition[i];
    _neighborDomainIndices[neighborIndex] = DomainTools::convertIdToIndex(succeedingNeighborId, _decomposition);
  }
}

bool RegularGridDecomposition::isInsideLocalDomain(const std::array<double, 3> &coordinates) const {
  return DomainTools::isInsideDomain(coordinates, _localBoxMin, _localBoxMax);
}

std::array<int, 6> RegularGridDecomposition::getExtentOfSubdomain(const int subdomainIndex) const {
  return DomainTools::getExtentOfSubdomain(subdomainIndex, _decomposition);
}

void RegularGridDecomposition::collectCornerHaloParticle(const ParticleType &particle, const int dimensionIndex,
                                                         const bool atGlobalMinBoundary, const bool atGlobalMaxBoundary,
                                                         std::vector<ParticleType> &leftTarget,
                                                         std::vector<ParticleType> &rightTarget) const {
  const double coord = particle.getR()[dimensionIndex];
  const double haloWidth = _cutoffWidth + _skinWidth;

  const bool nearLeftBoundary =
      coord >= _localBoxMin[dimensionIndex] - _skinWidth and coord < _localBoxMin[dimensionIndex] + haloWidth;
  const bool nearRightBoundary =
      coord >= _localBoxMax[dimensionIndex] - haloWidth and coord < _localBoxMax[dimensionIndex] + _skinWidth;

  if (not nearLeftBoundary and not nearRightBoundary) {
    return;
  }

  // Pick left or right side (left takes precedence if both overlap on very narrow domains).
  auto &targetBuffer = nearLeftBoundary ? leftTarget : rightTarget;
  const bool wrapAround = nearLeftBoundary ? atGlobalMinBoundary : atGlobalMaxBoundary;
  const double globalBoxExtent = _globalBoxMax[dimensionIndex] - _globalBoxMin[dimensionIndex];
  const double wrapShift = nearLeftBoundary ? globalBoxExtent : -globalBoxExtent;

  targetBuffer.push_back(particle);
  if (wrapAround) {
    auto position = particle.getR();
    position[dimensionIndex] += wrapShift;
    targetBuffer.back().setR(position);
  }
}

void RegularGridDecomposition::collectParticlesForHaloExchange(AutoPasType &autoPasContainer, const int dimensionIndex,
                                                               const std::array<double, _dimensionCount> &boxMin,
                                                               const std::array<double, _dimensionCount> &boxMax,
                                                               const bool wrapAround, const double wrapShift,
                                                               std::vector<ParticleType> &targetBuffer) {
  for (auto particleIter = autoPasContainer.getRegionIterator(boxMin, boxMax, autopas::IteratorBehavior::owned);
       particleIter.isValid(); ++particleIter) {
    targetBuffer.push_back(*particleIter);
    if (wrapAround) {
      auto position = particleIter->getR();
      position[dimensionIndex] += wrapShift;
      targetBuffer.back().setR(position);
    }
  }
}

void RegularGridDecomposition::exchangeHaloParticles(AutoPasType &autoPasContainer) {
  using autopas::utils::Math::isNearRel;
  using namespace autopas::utils::ArrayMath::literals;

  // Reuse _haloParticles across iterations without calling clear()/resize() down each step to avoid repeated
  // sequential destruction and construction. haloCount tracks the exact number of valid halo particles written in this
  // step (<= _haloParticles.size()); only the prefix [0, haloCount) is passed to addHaloParticles().
  size_t haloCount = 0;
  const double haloWidth = _cutoffWidth + _skinWidth;

  // Estimate the number of halo particles from the halo-to-domain volume ratio (+10% margin) and pre-size
  // _haloParticles so OpenMP threads can copy into it in parallel without reallocating.
  const auto localBoxDimensions = _localBoxMax - _localBoxMin;
  const auto localBoxVolume = std::reduce(localBoxDimensions.begin(), localBoxDimensions.end(), 1., std::multiplies());
  const auto haloBoxDimensions = localBoxDimensions + 2 * haloWidth;
  const auto haloBoxVolume = std::reduce(haloBoxDimensions.begin(), haloBoxDimensions.end(), 1., std::multiplies());
  const auto haloActualVolume = haloBoxVolume - localBoxVolume;
  const auto estimatedHaloCount =
      static_cast<size_t>(autoPasContainer.getNumberOfParticles() * (haloActualVolume / localBoxVolume) * 1.1);
  if (_haloParticles.size() < estimatedHaloCount) {
    _haloParticles.resize(estimatedHaloCount);
  }

  for (int dimensionIndex = 0; dimensionIndex < _dimensionCount; ++dimensionIndex) {
    const auto periodicBCs = _boundaryType[dimensionIndex] == options::BoundaryTypeOption::periodic;
    const auto atGlobalMinBoundary = isNearRel(_localBoxMin[dimensionIndex], _globalBoxMin[dimensionIndex]);
    const auto atGlobalMaxBoundary = isNearRel(_localBoxMax[dimensionIndex], _globalBoxMax[dimensionIndex]);

    // completely bypass Halo particle exchange in this dimension if boundaries in this direction are not periodic
    // *and* if both local boundaries are the global boundaries in this dimension
    if (not periodicBCs and atGlobalMinBoundary and atGlobalMaxBoundary) {
      continue;
    }

    // See documentation for _neighborDomainIndices to explain the indexing
    const int leftNeighbor = _neighborDomainIndices[(dimensionIndex * 2) % _neighborCount];
    const int rightNeighbor = _neighborDomainIndices[(dimensionIndex * 2 + 1) % _neighborCount];
    const bool isSelfNeighbor = not _mpiCommunicationNeeded or leftNeighbor == _domainIndex;
    const bool collectLeft = periodicBCs or not atGlobalMinBoundary;
    const bool collectRight = periodicBCs or not atGlobalMaxBoundary;
    const size_t prevHaloSize = haloCount;

    auto leftBoxMax = _localBoxMax;
    leftBoxMax[dimensionIndex] = _localBoxMin[dimensionIndex] + haloWidth;
    auto rightBoxMin = _localBoxMin;
    rightBoxMin[dimensionIndex] = _localBoxMax[dimensionIndex] - haloWidth;
    const double globalBoxExtent = _globalBoxMax[dimensionIndex] - _globalBoxMin[dimensionIndex];

    if (isSelfNeighbor) {
      // Single-rank / self-neighbor along this dimension: collect left region, right region, and corner halos from
      // previous dimensions in a single parallel pass directly into _haloParticles.
      collectHaloParticlesIntoBuffer(
          _haloParticles, haloCount,
          [&](std::vector<ParticleType> &localBuf, const size_t threadID, const size_t numThreads) {
            if (collectLeft) {
              collectParticlesForHaloExchange(autoPasContainer, dimensionIndex, _localBoxMin, leftBoxMax,
                                              atGlobalMinBoundary, globalBoxExtent, localBuf);
            }
            if (collectRight) {
              collectParticlesForHaloExchange(autoPasContainer, dimensionIndex, rightBoxMin, _localBoxMax,
                                              atGlobalMaxBoundary, -globalBoxExtent, localBuf);
            }
            const size_t begin = (prevHaloSize * threadID) / numThreads;
            const size_t end = (prevHaloSize * (threadID + 1)) / numThreads;
            for (size_t i = begin; i < end; ++i) {
              collectCornerHaloParticle(_haloParticles[i], dimensionIndex, atGlobalMinBoundary, atGlobalMaxBoundary,
                                        localBuf, localBuf);
            }
          });
    } else {
      size_t leftCount = 0;
      size_t rightCount = 0;
      if (collectLeft) {
        collectHaloParticlesIntoBuffer(
            _particlesForLeftNeighbor, leftCount,
            [&](std::vector<ParticleType> &localBuf, size_t /*threadID*/, size_t /*numThreads*/) {
              collectParticlesForHaloExchange(autoPasContainer, dimensionIndex, _localBoxMin, leftBoxMax,
                                              atGlobalMinBoundary, globalBoxExtent, localBuf);
            });
      }
      if (collectRight) {
        collectHaloParticlesIntoBuffer(
            _particlesForRightNeighbor, rightCount,
            [&](std::vector<ParticleType> &localBuf, size_t /*threadID*/, size_t /*numThreads*/) {
              collectParticlesForHaloExchange(autoPasContainer, dimensionIndex, rightBoxMin, _localBoxMax,
                                              atGlobalMaxBoundary, -globalBoxExtent, localBuf);
            });
      }
      _particlesForLeftNeighbor.resize(leftCount);
      _particlesForRightNeighbor.resize(rightCount);
      // Collect corner halo particles from previous dimensions into the left and right buffers.
      for (size_t i = 0; i < prevHaloSize; ++i) {
        collectCornerHaloParticle(_haloParticles[i], dimensionIndex, atGlobalMinBoundary, atGlobalMaxBoundary,
                                  _particlesForLeftNeighbor, _particlesForRightNeighbor);
      }

      // Exchange halo particles with neighbors and append received particles to _haloParticles.
      _receivedParticlesBuffer.clear();
      sendAndReceiveParticlesLeftAndRight(_particlesForLeftNeighbor, _particlesForRightNeighbor,
                                          _receivedParticlesBuffer, leftNeighbor, rightNeighbor);
      const size_t newSize = haloCount + _receivedParticlesBuffer.size();
      if (newSize > _haloParticles.size()) {
        _haloParticles.resize(newSize);
      }
      // Copy received particles into the halo buffer after the previously collected halo particles.
      std::ranges::copy(_receivedParticlesBuffer, _haloParticles.begin() + haloCount);
      haloCount = newSize;
    }
  }
  autoPasContainer.addHaloParticles(std::span<const ParticleType>(_haloParticles.data(), haloCount));
}

void RegularGridDecomposition::exchangeMigratingParticles(AutoPasType &autoPasContainer,
                                                          std::vector<ParticleType> &emigrants) {
  using autopas::utils::Math::isNearRel;
  if (not _mpiCommunicationNeeded and emigrants.empty()) {
    return;
  }
  // Dedicated buffers for migrating particles so we do not overwrite/destroy the large halo buffers.
  std::vector<ParticleType> migratingToLeft;
  std::vector<ParticleType> migratingToRight;
  std::vector<ParticleType> remainingEmigrants;
  std::vector<ParticleType> receivedMigratingParticles;
  for (int dimensionIndex = 0; dimensionIndex < _dimensionCount; ++dimensionIndex) {
    // if this rank spans the whole dimension but is not periodic -> skip.
    if (_boundaryType[dimensionIndex] != options::BoundaryTypeOption::periodic and
        isNearRel(_localBoxMin[dimensionIndex], _globalBoxMin[dimensionIndex]) and
        isNearRel(_localBoxMax[dimensionIndex], _globalBoxMax[dimensionIndex]))
      continue;

    // If the ALL load balancer is used, it may happen that particles migrate to a non-adjacent domain.
    // Therefore, we need to migrate particles as many times as there are grid cells along the dimension.
    const int maximumSendSteps =
        _loadBalancerOption == options::LoadBalancerOption::all ? _decomposition[dimensionIndex] : 1;

    for (int gridIndex = 0; gridIndex < maximumSendSteps; ++gridIndex) {
      // See documentation for _neighborDomainIndices to explain the indexing
      const int leftNeighbor = _neighborDomainIndices[(dimensionIndex * 2) % _neighborCount];
      const int rightNeighbor = _neighborDomainIndices[(dimensionIndex * 2 + 1) % _neighborCount];

      categorizeParticlesIntoLeftAndRightNeighbor(emigrants, dimensionIndex, migratingToLeft, migratingToRight,
                                                  remainingEmigrants);
      emigrants.swap(remainingEmigrants);

      // clear the buffer as it will hold the newly received immigrants
      receivedMigratingParticles.clear();
      sendAndReceiveParticlesLeftAndRight(migratingToLeft, migratingToRight, receivedMigratingParticles, leftNeighbor,
                                          rightNeighbor);
      // custom openmp reduction to concatenate all local vectors to one at the end of a parallel region
      AUTOPAS_OPENMP(declare reduction(vecMergeParticle :                                                 \
                                       std::remove_reference_t<decltype(emigrants)> :                     \
                                           omp_out.insert(omp_out.end(), omp_in.begin(), omp_in.end())))
      // make sure each buffer gets filled equally while not inducing scheduling overhead
      AUTOPAS_OPENMP(parallel for reduction(vecMergeParticle : emigrants) \
                                  schedule(static, std::max(1ul, receivedMigratingParticles.size() / autopas::autopas_get_max_threads())))
      // we can't use range based for loops here because clang accepts this only starting with version 11
      for (size_t i = 0; i < receivedMigratingParticles.size(); ++i) {
        const auto &particle = receivedMigratingParticles[i];
        if (isInsideLocalDomain(particle.getR())) {
          autoPasContainer.addParticle(particle);
        } else {
          emigrants.push_back(particle);
        }
      }
    }
  }
  // sanity check: if the simulation is a closed system there should be no emigrants left at this point.
  if (std::ranges::all_of(_boundaryType,
                          [](const auto &boundary) {
                            return boundary == options::BoundaryTypeOption::periodic or
                                   boundary == options::BoundaryTypeOption::reflective;
                          }) and
      not emigrants.empty()) {
    using autopas::utils::ArrayUtils::operator<<;
    std::stringstream ss;
    ss << "Rank " << _domainIndex << ": All boundaries are periodic or reflective but " << emigrants.size()
       << " migrants could not be re-inserted:\n"
       << autopas::utils::ArrayUtils::to_string(emigrants, "\n", {"", ""}) << "\n\n"
       << "Local box min: " << _localBoxMin << "\n"
       << "Local box max: " << _localBoxMax;
    throw std::runtime_error(ss.str());
  }
}

void RegularGridDecomposition::reflectParticlesAtBoundaries(AutoPasType &autoPasContainer,
                                                            ParticlePropertiesLibraryType &particlePropertiesLib) {
  using autopas::utils::Math::isNearRel;
  std::array<double, _dimensionCount> reflSkinMin{}, reflSkinMax{};

  for (int dimensionIndex = 0; dimensionIndex < _dimensionCount; ++dimensionIndex) {
    // skip if boundary is not reflective
    if (_boundaryType[dimensionIndex] != options::BoundaryTypeOption::reflective) continue;

    auto reflect = [&](bool isUpper) {
      const auto boundaryPosition = isUpper ? reflSkinMax[dimensionIndex] : reflSkinMin[dimensionIndex];

      AUTOPAS_OPENMP(parallel)
      for (auto p = autoPasContainer.getRegionIterator(reflSkinMin, reflSkinMax, autopas::IteratorBehavior::owned);
           p.isValid(); ++p) {
        // Check that particle is within 6th root of 2 * sigma
        const auto position = p->getR();
        const auto distanceToBoundary = std::abs(position[dimensionIndex] - boundaryPosition);

#if MD_FLEXIBLE_MODE == DEM
        const double radius = particlePropertiesLib.getRadius(p->getTypeId());
        const double overlap = radius - distanceToBoundary;
        if (overlap > 0.) {
          const double wallNormal = isUpper ? -1. : 1.;
          const double relVelNormal = p->getV()[dimensionIndex] * wallNormal;
          const double normalForceMag =
              std::max(0., _demElasticStiffness * overlap - _demNormalViscosity * relVelNormal);
          std::array<double, 3> force{0., 0., 0.};
          force[dimensionIndex] = wallNormal * normalForceMag;
          p->addF(force);
        }
#else
        // For single-site molecules, we discard molecules further than sixthRootOfTwo * sigma, and are left only with
        // molecules who will experience repulsion from the boundary.

        // For multi-site molecules, we discard molecules with center-of-mass further than sixthRootOfTwo * the largest
        // sigma of any site of that molecule. Some molecules may still experience attraction in which case their force
        // is reset to before the force interaction.
        //
        // Note, there is a scenario where a molecule has center-of-mass further than sixthRootOfTwo * sigma, but has a
        // site closer than this distance, with a large enough epsilon, that repulsion would occur. For computational
        // cost reasons, this scenario is neglected - no repulsion occurs. This *should*, in theory, with an appropriate
        // step-size and molecular model, not cause any problems.

        // To produce a "mirrored" multi-site molecule that could be used with the multi-site molecule functor requires
        // adding 3 additional molecule types for every molecule type, as we would require relative site positions
        // mirrored in all 3-dimensions. Then the reflected relative site positions can be rotated using the mirrored
        // quaternion produced by quaternion::qMirror.
        //
        // As this is nasty, we reimplement the kernel of the lennard-jones force here. We also use this for
        // single-site molecules, primarily for consistency, but it is also suspected to be cheaper than creating a
        // mirror particle for use with the actual functor.

        // Calculates force acting on site from another site
        const auto LJKernel = [](const std::array<double, 3> sitePosition,
                                 const std::array<double, 3> mirrorSitePosition, const double sigmaSquared,
                                 const double epsilon24) {
          const auto displacement = autopas::utils::ArrayMath::sub(sitePosition, mirrorSitePosition);
          const auto distanceSquared = autopas::utils::ArrayMath::dot(displacement, displacement);

          const auto inverseDistanceSquared = 1. / distanceSquared;
          const auto lj2 = sigmaSquared * inverseDistanceSquared;
          const auto lj6 = lj2 * lj2 * lj2;
          const auto lj12 = lj6 * lj6;
          const auto lj12m6 = lj12 - lj6;
          const auto scalarMultiple = epsilon24 * (lj12 + lj12m6) * inverseDistanceSquared;

          return autopas::utils::ArrayMath::mulScalar(displacement, scalarMultiple);
        };

        const bool reflectMoleculeFlag =
            distanceToBoundary < sixthRootOfTwo * 0.5 *
#if MD_FLEXIBLE_MODE == MULTISITE
                                     particlePropertiesLib.getMoleculesLargestSigma(p->getTypeId());
#else
                                     particlePropertiesLib.getSigma(p->getTypeId());
#endif

        if (reflectMoleculeFlag) {
#if MD_FLEXIBLE_MODE == MULTISITE
          // Keep track of current force and torque to see if molecule is repulsed, and, if not, reset the force.
          const auto currentForce = p->getF();
          const auto currentTorque = p->getTorque();

          // load site positions and types
          const auto unrotatedSitePositions = particlePropertiesLib.getSitePositions(p->getTypeId());
          const auto rotatedSitePositions =
              autopas::utils::quaternion::rotateVectorOfPositions(p->getQuaternion(), unrotatedSitePositions);
          const auto exactSitePositions = [rotatedSitePositions, position]() {
            std::vector<std::array<double, 3>> returnedPositions{};
            returnedPositions.reserve(rotatedSitePositions.size());
            for (const auto &rotatedSitePosition : rotatedSitePositions) {
              returnedPositions.push_back(autopas::utils::ArrayMath::add(rotatedSitePosition, position));
            }
            return returnedPositions;
          }();
          const auto siteTypes = particlePropertiesLib.getSiteTypes(p->getTypeId());

          // get positions of opposing mirror sites
          const auto exactMirrorSitePositions = [exactSitePositions, boundaryPosition, dimensionIndex]() {
            std::vector<std::array<double, 3>> returnedPositions{};
            returnedPositions.reserve(exactSitePositions.size());
            for (const auto &exactSitePosition : exactSitePositions) {
              auto mirrorPosition = exactSitePosition;
              const auto displacementToBoundary = boundaryPosition - exactSitePosition[dimensionIndex];
              mirrorPosition[dimensionIndex] += 2 * displacementToBoundary;
              returnedPositions.push_back(mirrorPosition);
            }
            return returnedPositions;
          }();

          // Add forces + torques for molecule-to-molecule interaction
          for (int site = 0; site < particlePropertiesLib.getNumSites(p->getTypeId()); site++) {
            for (int mirrorSite = 0; mirrorSite < particlePropertiesLib.getNumSites(p->getTypeId()); mirrorSite++) {
              const auto sigmaSquared = particlePropertiesLib.getMixingSigmaSquared(siteTypes[site], siteTypes[site]);
              const auto epsilon24 = particlePropertiesLib.getMixing24Epsilon(siteTypes[site], siteTypes[site]);
              const auto force =
                  LJKernel(exactSitePositions[site], exactMirrorSitePositions[mirrorSite], sigmaSquared, epsilon24);
              p->addF(force);
              p->addTorque((autopas::utils::ArrayMath::cross(rotatedSitePositions[site], force)));
            }
          }
#else
          const auto siteType = p->getTypeId();
          const auto mirrorPosition = [position, boundaryPosition, dimensionIndex]() {
            const auto displacementToBoundary = boundaryPosition - position[dimensionIndex];
            auto returnedPosition = position;
            returnedPosition[dimensionIndex] += 2 * displacementToBoundary;
            return returnedPosition;
          }();
          const auto sigmaSquared = particlePropertiesLib.getMixingSigmaSquared(siteType, siteType);
          const auto epsilon24 = particlePropertiesLib.getMixing24Epsilon(siteType, siteType);
          const auto force = LJKernel(position, mirrorPosition, sigmaSquared, epsilon24);
          p->addF(force);
#endif

#if MD_FLEXIBLE_MODE == MULTISITE
          // test if attraction has occurred
          const bool reflectionIsAttractive = isUpper ? p->getF()[dimensionIndex] - currentForce[dimensionIndex] > 0
                                                      : p->getF()[dimensionIndex] - currentForce[dimensionIndex] < 0;
          // reset force if no attraction has occurred
          if (reflectionIsAttractive) {
            p->setF(currentForce);
            p->setTorque(currentTorque);
          }
#endif
        }
#endif
      }
    };

    // apply if we are at a global boundary on lower end of the dimension
    if (isNearRel(_localBoxMin[dimensionIndex], _globalBoxMin[dimensionIndex])) {
      reflSkinMin = _globalBoxMin;
      reflSkinMax = _globalBoxMax;
      reflSkinMax[dimensionIndex] = _globalBoxMin[dimensionIndex] + _maxReflectiveSkin;

      reflect(false);
    }
    // apply if we are at a global boundary on upper end of the dimension
    if (isNearRel(_localBoxMax[dimensionIndex], _globalBoxMax[dimensionIndex])) {
      reflSkinMin = _globalBoxMin;
      reflSkinMax = _globalBoxMax;
      reflSkinMin[dimensionIndex] = _globalBoxMax[dimensionIndex] - _maxReflectiveSkin;

      reflect(true);
    }
  }
}

void RegularGridDecomposition::sendAndReceiveParticlesLeftAndRight(const std::vector<ParticleType> &particlesToLeft,
                                                                   const std::vector<ParticleType> &particlesToRight,
                                                                   std::vector<ParticleType> &receivedParticlesBuffer,
                                                                   const int leftNeighbor,
                                                                   const int rightNeighbor) const {
  // only actually send / receive if we are not sending / receiving to ourselves
  if (_mpiCommunicationNeeded and leftNeighbor != _domainIndex) {
    ParticleCommunicator particleCommunicator(_communicator);

    particleCommunicator.sendParticles(particlesToLeft, leftNeighbor);
    particleCommunicator.sendParticles(particlesToRight, rightNeighbor);

    particleCommunicator.receiveParticles(receivedParticlesBuffer, leftNeighbor);
    particleCommunicator.receiveParticles(receivedParticlesBuffer, rightNeighbor);

    particleCommunicator.waitForSendRequests();
  } else {
    receivedParticlesBuffer.insert(receivedParticlesBuffer.end(), particlesToLeft.begin(), particlesToLeft.end());
    receivedParticlesBuffer.insert(receivedParticlesBuffer.end(), particlesToRight.begin(), particlesToRight.end());
  }
}

void RegularGridDecomposition::categorizeParticlesIntoLeftAndRightNeighbor(
    const std::vector<ParticleType> &particles, const size_t direction,
    std::vector<ParticleType> &leftNeighborParticles, std::vector<ParticleType> &rightNeighborParticles,
    std::vector<ParticleType> &uncategorizedParticles) const {
  using autopas::utils::Math::isNearRel;
  using namespace autopas::utils::ArrayMath::literals;
  const std::array<double, _dimensionCount> globalBoxDimensions = _globalBoxMax - _globalBoxMin;

  leftNeighborParticles.clear();
  rightNeighborParticles.clear();
  uncategorizedParticles.clear();

  // The chosen size is the best guess based on the particles vector being distributed into three other vectors.
  const auto sizeEstimate = particles.size() / 3;
  leftNeighborParticles.reserve(sizeEstimate);
  rightNeighborParticles.reserve(sizeEstimate);
  uncategorizedParticles.reserve(sizeEstimate);

  for (const auto &particle : particles) {
    auto position = particle.getR();
    // if the particle is left of the box
    if (position[direction] < _localBoxMin[direction]) {
      leftNeighborParticles.push_back(particle);

      // if the particle is outside the global box move it to the other side (periodic boundary)
      if (isNearRel(_localBoxMin[direction], _globalBoxMin[direction])) {
        // TODO: check if this failsafe is really reasonable.
        //  It should only trigger if a particle's position was already inside the box?
        const auto periodicPosition = position[direction] + globalBoxDimensions[direction];
        const auto justInsideOfBox = std::nextafter(_globalBoxMax[direction], _globalBoxMin[direction]);
        position[direction] = std::min(justInsideOfBox, periodicPosition);
        leftNeighborParticles.back().setR(position);
      }
      // if the particle is right of the box
    } else if (position[direction] >= _localBoxMax[direction]) {
      rightNeighborParticles.push_back(particle);

      // if the particle is outside the global box move it to the other side (periodic boundary)
      if (isNearRel(_localBoxMax[direction], _globalBoxMax[direction])) {
        // TODO: check if this failsafe is really reasonable.
        //  It should only trigger if a particle's position was already inside the box?
        const auto periodicPosition = position[direction] - globalBoxDimensions[direction];
        position[direction] = std::max(_globalBoxMin[direction], periodicPosition);
        rightNeighborParticles.back().setR(position);
      }
    } else {
      uncategorizedParticles.push_back(particle);
    }
  }
}

void RegularGridDecomposition::balanceWithInvertedPressureLoadBalancer(double work) {
  using autopas::utils::Math::isNearRel;
  // This is a dummy variable which is not being used. It is required by the non-blocking MPI_Send calls.
  autopas::AutoPas_MPI_Request dummyRequest{};

  auto oldLocalBoxMin = _localBoxMin;
  auto oldLocalBoxMax = _localBoxMax;

  std::array<double, 3> averageWorkInPlane{};

  for (size_t i = 0; i < _dimensionCount; ++i) {
    const int domainCountInPlane =
        _decomposition[(i + 1) % _dimensionCount] * _decomposition[(i + 2) % _dimensionCount];

    // Calculate the average work in the process grid plane
    averageWorkInPlane[i] = work;
    if (domainCountInPlane > 1) {
      autopas::AutoPas_MPI_Allreduce(AUTOPAS_MPI_IN_PLACE, &averageWorkInPlane[i], 1, AUTOPAS_MPI_DOUBLE,
                                     AUTOPAS_MPI_SUM, _planarCommunicators[i]);
      averageWorkInPlane[i] = averageWorkInPlane[i] / domainCountInPlane;
    }

    // Get neighbour indices
    const int leftNeighbor = _neighborDomainIndices[i * 2];
    const int rightNeighbor = _neighborDomainIndices[i * 2 + 1];

    // Send average work in plane to neighbours
    if (not isNearRel(_localBoxMin[i], _globalBoxMin[i])) {
      autopas::AutoPas_MPI_Isend(&averageWorkInPlane[i], 1, AUTOPAS_MPI_DOUBLE, leftNeighbor, 0, _communicator,
                                 &dummyRequest);
      autopas::AutoPas_MPI_Isend(&oldLocalBoxMax[i], 1, AUTOPAS_MPI_DOUBLE, leftNeighbor, 0, _communicator,
                                 &dummyRequest);
    }

    if (not isNearRel(_localBoxMax[i], _globalBoxMax[i])) {
      autopas::AutoPas_MPI_Isend(&averageWorkInPlane[i], 1, AUTOPAS_MPI_DOUBLE, rightNeighbor, 0, _communicator,
                                 &dummyRequest);
      autopas::AutoPas_MPI_Isend(&oldLocalBoxMin[i], 1, AUTOPAS_MPI_DOUBLE, rightNeighbor, 0, _communicator,
                                 &dummyRequest);
    }
  }

  for (size_t i = 0; i < _dimensionCount; ++i) {
    // Get neighbour indices
    const int leftNeighbor = _neighborDomainIndices[i * 2];
    const int rightNeighbor = _neighborDomainIndices[i * 2 + 1];

    double neighborPlaneWork{}, neighborBoundary{}, balancedPosition{};
    if (not isNearRel(_localBoxMin[i], _globalBoxMin[i])) {
      // Receive average work from neighbour planes.
      autopas::AutoPas_MPI_Recv(&neighborPlaneWork, 1, AUTOPAS_MPI_DOUBLE, leftNeighbor, 0, _communicator,
                                AUTOPAS_MPI_STATUS_IGNORE);
      autopas::AutoPas_MPI_Recv(&neighborBoundary, 1, AUTOPAS_MPI_DOUBLE, leftNeighbor, 0, _communicator,
                                AUTOPAS_MPI_STATUS_IGNORE);

      // Calculate balanced positions and only shift by half the resulting distance to prevent localBox min to be larger
      // than localBoxMax.
      balancedPosition = DomainTools::balanceAdjacentDomains(neighborPlaneWork, averageWorkInPlane[i], neighborBoundary,
                                                             oldLocalBoxMax[i], 2 * (_cutoffWidth + _skinWidth));
      _localBoxMin[i] += (balancedPosition - _localBoxMin[i]) / 2;
    }

    if (not isNearRel(_localBoxMax[i], _globalBoxMax[i])) {
      // Receive average work from neighbour planes.
      autopas::AutoPas_MPI_Recv(&neighborPlaneWork, 1, AUTOPAS_MPI_DOUBLE, rightNeighbor, 0, _communicator,
                                AUTOPAS_MPI_STATUS_IGNORE);
      autopas::AutoPas_MPI_Recv(&neighborBoundary, 1, AUTOPAS_MPI_DOUBLE, rightNeighbor, 0, _communicator,
                                AUTOPAS_MPI_STATUS_IGNORE);

      // Calculate balanced positions and only shift by half the resulting distance to prevent localBox min to be larger
      // than localBoxMax.
      balancedPosition =
          DomainTools::balanceAdjacentDomains(averageWorkInPlane[i], neighborPlaneWork, oldLocalBoxMin[i],
                                              neighborBoundary, 2 * (_cutoffWidth + _skinWidth));
      _localBoxMax[i] += (balancedPosition - _localBoxMax[i]) / 2;
    }
  }
}

autopas::AutoPas_MPI_Comm RegularGridDecomposition::getCommunicator() const { return _communicator; }

void RegularGridDecomposition::balanceWithAllLoadBalancer(const double &work) {
#if defined(MD_FLEXIBLE_ENABLE_ALLLBL)
  std::vector<ALL::Point<double>> domain(2, ALL::Point<double>(3));

  for (int i = 0; i < 3; ++i) {
    domain[0][i] = _localBoxMin[i];
    domain[1][i] = _localBoxMax[i];
  }

  _allLoadBalancer->setVertices(domain);
  _allLoadBalancer->setWork(work);
  _allLoadBalancer->balance();

  std::vector<ALL::Point<double>> updatedVertices = _allLoadBalancer->getVertices();

  for (int i = 0; i < 3; ++i) {
    _localBoxMin[i] = updatedVertices[0][i];
    _localBoxMax[i] = updatedVertices[1][i];
  }
#else
  throw std::runtime_error(
      "RegularGridDecomposition::balanceWithAllLoadBalancer()"
      " called but md-flexible was compiled without ALL.");
#endif
}
