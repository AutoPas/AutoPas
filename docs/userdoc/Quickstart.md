# Quickstart

This guide walks through integrating AutoPas into a C++20 CMake project and running a minimal short-range particle simulation.

## 1. CMake Integration

AutoPas requires a **C++20 compiler** (e.g., GCC 13+ or Clang 17+) and **CMake 3.18+**. **OpenMP** is enabled by default for shared-memory parallelism and can be disabled with `-DAUTOPAS_OPENMP=OFF`. All core dependencies are bundled in AutoPas (see [Building AutoPas](Building.md) for details).

### Option A: `FetchContent`

```cmake
cmake_minimum_required(VERSION 3.18)
project(my_autopas_app LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

include(FetchContent)
FetchContent_Declare(
  AutoPas
  GIT_REPOSITORY https://github.com/AutoPas/AutoPas.git
  GIT_TAG master # or a release tag such as v3.0.0
)
# Skip building AutoPas's own tests and examples when embedding as a library
set(AUTOPAS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(AUTOPAS_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(AutoPas)

add_executable(my_autopas_app main.cpp)
target_link_libraries(my_autopas_app PRIVATE autopas)
```

### Option B: Git Submodule / Local Checkout (`add_subdirectory`)

```cmake
cmake_minimum_required(VERSION 3.18)
project(my_autopas_app LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(AUTOPAS_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(AUTOPAS_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
add_subdirectory(external/AutoPas)

add_executable(my_autopas_app main.cpp)
target_link_libraries(my_autopas_app PRIVATE autopas)
```

> **Note on `-march` flags:** When AutoPas is embedded via `add_subdirectory` or `FetchContent`, `AUTOPAS_TARGET_ARCH` defaults to empty so your project controls architecture flags. Pass `-DAUTOPAS_TARGET_ARCH=native` (or e.g. `x86-64-v3`) to let AutoPas set `-march` automatically. See [Building AutoPas](Building.md#target-architecture-and-vectorization) and the [CMake Options Reference](CMakeOptions.md).

---

## 2. Minimal Pairwise Simulation (`main.cpp`)

For a simple simulation that only needs positions, velocities, forces, and IDs, you can use `autopas::ParticleBaseFP64` directly without writing a custom particle class.

```cpp
#include <array>
#include <iostream>

#include "autopas/AutoPas.h"
#include "autopas/baseFunctors/PairwiseFunctor.h"
#include "autopas/particles/ParticleDefinitions.h"
#include "autopas/utils/ArrayMath.h"

using Particle = autopas::ParticleBaseFP64;

// Minimal pairwise functor implementing a simple repulsive spring within cutoff.
class RepulsiveFunctor : public autopas::PairwiseFunctor<Particle, RepulsiveFunctor> {
 public:
  using SoAArraysType = Particle::SoAArraysType;

  explicit RepulsiveFunctor(double cutoff)
      : PairwiseFunctor<Particle, RepulsiveFunctor>(cutoff), _cutoffSq(cutoff * cutoff) {}

  void AoSFunctor(Particle &i, Particle &j, bool newton3) override {
    using namespace autopas::utils::ArrayMath::literals;
    if (i.getOwnershipState() == autopas::OwnershipState::dummy ||)
        j.getOwnershipState() == autopas::OwnershipState::dummy) {
      return;
    }
    const auto dr = i.getR() - j.getR();
    const double drSq = autopas::utils::ArrayMath::dot(dr, dr);
    if (drSq == 0.0 || drSq >= _cutoffSq) {
      return;
    }
    const auto force = dr * (1.0 - drSq / _cutoffSq);
    i.addF(force);
    if (newton3) {
      j.subF(force);
    }
  }

  bool isRelevantForTuning() override { return true; }
  bool allowsNewton3() override { return true; }
  bool allowsNonNewton3() override { return true; }
  std::string getName() override { return "RepulsiveFunctor"; }

 private:
  double _cutoffSq;
};

int main() {
  constexpr double cutoff = 2.0;
  constexpr double dt = 0.01;

  autopas::AutoPas<Particle> autoPas;
  autoPas.setBoxMin({0.0, 0.0, 0.0});
  autoPas.setBoxMax({10.0, 10.0, 10.0});
  autoPas.setCutoff(cutoff);
  autoPas.setVerletSkin(0.2);
  autoPas.setVerletRebuildFrequency(10);
  // Restrict to AoS because RepulsiveFunctor above only implements AoSFunctor().
  autoPas.setAllowedDataLayouts({autopas::DataLayoutOption::aos});
  autoPas.init();

  // Add a few particles inside [boxMin, boxMax)
  autoPas.addParticle(Particle({4.5, 5.0, 5.0}, {0.0, 0.0, 0.0}, 0));
  autoPas.addParticle(Particle({5.5, 5.0, 5.0}, {0.0, 0.0, 0.0}, 1));
  autoPas.addParticle(Particle({5.0, 5.8, 5.0}, {0.0, 0.0, 0.0}, 2));

  RepulsiveFunctor functor{cutoff};

  for (int step = 0; step < 20; ++step) {
    // 1. Reset forces and compute interactions (triggers auto-tuning internally)
    for (auto &p : autoPas) {
      p.setF({0.0, 0.0, 0.0});
    }
    autoPas.computeInteractions(&functor);

    // 2. Advance positions (simple Euler step for illustration)
    using namespace autopas::utils::ArrayMath::literals;
    for (auto &p : autoPas) {
      p.setV(p.getV() + p.getF() * dt);
      p.setR(p.getR() + p.getV() * dt);
    }

    // 3. Update internal data structures and handle leaving particles (boundary conditions)
    auto emigrants = autoPas.updateContainer();
    (void)emigrants;  // Apply periodic / reflective / MPI boundary conditions here
  }

  for (const auto &p : autoPas) {
    std::cout << "Particle " << p.getID() << " at (" << p.getR()[0] << ", " << p.getR()[1] << ", " << p.getR()[2]
              << ")\n";
  }
  return 0;
}
```

---

## 3. Combining Two-Body and Three-Body Interactions

AutoPas also supports **triwise (3-body)** functors derived from [`TriwiseFunctor`](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/baseFunctors/TriwiseFunctor.h), which can be combined with a pairwise functor in the same simulation loop:

```cpp
// Enable both pairwise and triwise interaction types before calling init()
autoPas.setAllowedInteractionTypeOptions(
    {autopas::InteractionTypeOption::pairwise, autopas::InteractionTypeOption::triwise});
// If your triwise functor only implements AoSFunctor(), restrict its data layout as well:
autoPas.setAllowedDataLayouts({autopas::DataLayoutOption::aos}, autopas::InteractionTypeOption::triwise);
autoPas.init();

// Inside each timestep:
autoPas.computeInteractions(&pairwiseFunctor);
autoPas.computeInteractions(&triwiseFunctor);
```

AutoPas's `TuningManager` tunes both interaction types and selects a combined configuration pair that accounts for container-switching rebuild costs (comparing each tuner's optimum against shared container/cell-size-factor candidates). For a complete production-grade example using Lennard-Jones (2-body) + Axilrod-Teller-Muto (3-body), see [`examples/md-flexible/input/3BodyTest.yaml`](https://github.com/AutoPas/AutoPas/blob/master/examples/md-flexible/input/3BodyTest.yaml).

---

## Next Steps

- Understand the full simulation lifecycle (including halo exchange): [Simulation Loop](SimulationLoop.md)
- Add custom particle attributes, SoA vectorization, or triwise functors: [Custom Applications](CustomApplications.md)
- Configure tuning strategies, Early Stopping, or Energy Tuning: [AutoTuning](AutoTuning.md)
- Learn how to iterate over particles in parallel with OpenMP: [Iterating Through Particles](Iterators.md)
