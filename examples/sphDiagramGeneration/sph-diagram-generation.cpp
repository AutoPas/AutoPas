/**
 * @file sph-diagram-generation.cpp
 * @date 25.01.2018
 * @author seckler
 */

#include <array>
#include <iostream>

#include "SPHLibrary/autopassph.h"
#include "autopas/AutoPas.h"
#include "autopas/utils/generators/UniformGenerator.h"

using Particle = sphLib::SPHParticle;
using AutoPasContainer = autopas::AutoPas<Particle>;

template <class Functor>
double measureDataLayout(autopas::DataLayoutOption dataLayout, Functor *func, const std::array<double, 3> &boxMin,
                         const std::array<double, 3> &boxMax, double cutoff, double skin, unsigned int rebuildFrequency,
                         const std::set<autopas::ContainerOption> &containerOptions,
                         autopas::TraversalOption traversalType, bool useNewton3, int numParticles, int numIterations);

void addParticles(AutoPasContainer &sph_system, int numParticles) {
  // Place SPH particles

  std::mt19937 generator(42);

  std::array<double, 3> boxMin(sph_system.getBoxMin()), boxMax(sph_system.getBoxMax());

  for (int i = 0; i < numParticles; ++i) {
    auto id = static_cast<unsigned long>(i);
    Particle particle(autopas::generators::UniformGenerator::randomPosition(generator, boxMin, boxMax), {0., 0., 0.},
                      id, 0.75, 0.012, 0.);
    sph_system.addParticle(particle);
  }

  for (auto part = sph_system.begin(); part.isValid(); ++part) {
    part->setMass(part->getMass() * boxMax[0] * boxMax[1] * boxMax[2] / (double)(numParticles));
  }

  // Set the end time
}

int main(int argc, char *argv[]) {
  std::array<double, 3> boxMin({0., 0., 0.}), boxMax{};
  boxMax[0] = 0.15;
  boxMax[1] = boxMax[2] = boxMax[0] / 1.0;
  double cutoff = .03;

  sphLib::SPHCalcDensityFunctor<Particle> densfunc;
  sphLib::SPHCalcHydroForceFunctor<Particle> hydrofunc;

  int numParticles;
  int numIterations;
  std::set<autopas::ContainerOption> containerOptions;
  int functorTypeInt = 0;
  enum FunctorType { densityFunctor, hydroForceFunctor } functorType = densityFunctor;

  double skin = 0.;
  unsigned int rebuildFrequency = 10;
  bool useNewton3 = true;
  try {
    if (argc >= 9) {
      boxMax[0] = boxMax[1] = boxMax[2] = std::stod(argv[8]);
    }
    if (argc >= 8) {
      useNewton3 = std::stoi(argv[7]);
    }
    if (argc >= 7) {
      rebuildFrequency = std::stoi(argv[6]);
      skin = std::stod(argv[5]);
    }
    if (argc >= 5) {
      functorTypeInt = std::stoi(argv[4]);
    }
    if (argc >= 4) {
      containerOptions = autopas::ContainerOption::parseOptions(argv[3]);
      numIterations = std::stoi(argv[2]);
      numParticles = std::stoi(argv[1]);
      if (containerOptions.size() != 1) {
        throw std::runtime_error(
            "Currently choosing of multiple containers is not allowed, please select only one container!");
      }
    } else {
      throw std::runtime_error("too few arguments");
    }
  } catch (const std::exception &e) {
    std::cerr << "ERROR parsing the input arguments: " << e.what() << std::endl
              << "sph-diagram-generation requires the following arguments:" << std::endl
              << "numParticles numIterations containerType [functorType [skin rebuildFrequency [useNewton3 "
                 "[boxSize]]]]:"
              << std::endl
              << std::endl
              << "containerType should be either linked-cells, direct sum, verlet lists or verlet lists cells"
              << std::endl
              << "functorType should be either 0 (density functor) or 1 (hydro force functor)" << std::endl;
    exit(1);
  }

  if (functorTypeInt <= hydroForceFunctor) {
    functorType = static_cast<FunctorType>(functorTypeInt);
  } else {
    std::cerr << "Error: wrong functorType " << functorTypeInt << std::endl
              << "functorType should be either 0 (density functor) or 1 (hydro force functor)" << std::endl;
    exit(2);
  }

  autopas::TraversalOption traversalType;
  switch (*containerOptions.begin()) {
    case autopas::ContainerOption::linkedCells: {
      traversalType = autopas::TraversalOption::lc_c08;
      break;
    }
    case autopas::ContainerOption::directSum: {
      traversalType = autopas::TraversalOption::ds_sequential;
      break;
    }
    case autopas::ContainerOption::verletListsCells: {
      if (useNewton3) {
        traversalType = autopas::TraversalOption::lc_c18;
      } else {
        traversalType = autopas::TraversalOption::lc_c01;
      }
      break;
    }
    case autopas::ContainerOption::verletLists: {
      traversalType = autopas::TraversalOption::vl_list_iteration;
      break;
    }
    default:
      std::cerr << "Error: containerType " << containerOptions.begin()->to_string() << " not yet supported."
                << std::endl;
      exit(2);
  }

  auto runMeasurement = [&](auto *func) {
    const double mfupsAoS =
        measureDataLayout(autopas::DataLayoutOption::aos, func, boxMin, boxMax, cutoff, skin, rebuildFrequency,
                          containerOptions, traversalType, useNewton3, numParticles, numIterations);
    const double mfupsSoA =
        measureDataLayout(autopas::DataLayoutOption::soa, func, boxMin, boxMax, cutoff, skin, rebuildFrequency,
                          containerOptions, traversalType, useNewton3, numParticles, numIterations);
    std::cout << numParticles << "\t" << numIterations << "\t" << mfupsAoS << "\t" << mfupsSoA << std::endl;
  };

  if (functorType == densityFunctor) {
    runMeasurement(&densfunc);
  } else if (functorType == hydroForceFunctor) {
    runMeasurement(&hydrofunc);
  } else {
    std::cout << "wrong functor given" << std::endl;
    exit(2);
  }
}

template <class Functor>
double measureDataLayout(autopas::DataLayoutOption dataLayout, Functor *func, const std::array<double, 3> &boxMin,
                         const std::array<double, 3> &boxMax, double cutoff, double skin, unsigned int rebuildFrequency,
                         const std::set<autopas::ContainerOption> &containerOptions,
                         autopas::TraversalOption traversalType, bool useNewton3, int numParticles, int numIterations) {
  AutoPasContainer autoPas;
  autoPas.setBoxMin(boxMin);
  autoPas.setBoxMax(boxMax);
  autoPas.setCutoff(cutoff);
  autoPas.setVerletSkin(skin * cutoff);
  autoPas.setVerletRebuildFrequency(rebuildFrequency);
  autoPas.setAllowedContainers(containerOptions);
  autoPas.setAllowedNewton3Options({useNewton3 ? autopas::Newton3Option::enabled : autopas::Newton3Option::disabled});
  autoPas.setAllowedDataLayouts({dataLayout});
  autoPas.setAllowedVecPatterns({autopas::VectorizationPatternOption::p1xVec});
  autoPas.setAllowedTraversals({traversalType});
  autoPas.init();

  addParticles(autoPas, numParticles);

  autopas::utils::Timer t;
  t.start();
  for (int i = 0; i < numIterations; ++i) {
    autoPas.computeInteractions(func);
  }
  const double elapsedTime = t.stop();

  return numParticles * numIterations / elapsedTime * 1e-9;
}
