# AutoPas User Documentation

Welcome to the AutoPas user documentation. AutoPas is a C++20 node-level library for **automated algorithm selection** in short-range particle simulations, supporting both **two-body (pairwise)** and **three-body (triwise)** interactions.

## Getting Started

- **[Quickstart](Quickstart.md):** Integrate AutoPas via CMake (`FetchContent` or `add_subdirectory`) and run a minimal self-contained C++20 simulation (including a 2-body + 3-body extension).
- **[Building AutoPas](Building.md):** Compiler requirements, bundled dependencies, optional CMake flags (Rules-Based & Fuzzy Tuning, Energy Measurements via PMT, target architecture / vectorization).
- **[CMake Options Reference](CMakeOptions.md):** Concise table of all user- and developer-facing CMake flags, defaults, and `md-flexible` functor options.
- **[md-flexible Example](https://github.com/AutoPas/AutoPas/blob/master/examples/md-flexible/README.md):** Ready-to-run molecular dynamics proxy application for single-site / multi-site Lennard-Jones and 3-body Axilrod-Teller-Muto simulations.

## User Guides

- **[Simulation Loop](SimulationLoop.md):** How AutoPas fits into a standard time-stepping particle simulation (movement, container updates, halo exchange, pairwise & triwise force evaluation).
- **[Custom Applications](CustomApplications.md):** Writing custom particle classes, `PairwiseFunctor` / `TriwiseFunctor` force kernels (AoS, SoA, vectorization patterns), and combining multiple functors.
- **[AutoTuning](AutoTuning.md):** How `AutoTuner` and `TuningManager` work, tuning strategies (Predictive, Rule-Based, Fuzzy, MPI), Early Stopping, SoA Sorting, Vectorization Patterns, Energy Tuning, and joint 2-body + 3-body tuning.
- **[Iterating Through Particles](Iterators.md):** Range-based loops, `ContainerIterator`, region iterators, OpenMP parallel iteration, deletion during iteration, and `forEach`/`reduce`.
- **[Logging](Logging.md):** Runtime log levels (`AutoPasLog`) and compile-time CSV loggers (`IterationLogger`, `TuningDataLogger`, `TuningResultLogger`, `PredictionLogger`, `LiveInfoLogger`, `FLOPLogger`).

## Internals & Development

*These pages document internal design details and testing workflows useful when contributing to AutoPas or debugging advanced setups:*

- **[Container Interface Model](ContainerInterfaceModel.md):** Internal Verlet-like update model, static vs. standard dynamic vs. FPB rebuilding, `LogicHandler` buffers, and halo reinsertion.
- **[Particle Ownership Model](ParticleOwnershipModel.md):** `owned`, `halo`, and `dummy` particle states and enforcement rules.
- **[Testing](Testing.md):** Running and debugging GTest / MPI / example test suites and generating coverage reports.

## API Reference

- **C++ API Reference (Doxygen):** <https://autopas.github.io/doxygen_documentation/git-master/>
- **md-flexible API Reference (Doxygen):** <https://autopas.github.io/doxygen_documentation_md-flexible/git-master/>
