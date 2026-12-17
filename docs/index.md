# AutoPas Documentation

{{ version_badge }} {bdg-secondary}`C++20` {bdg-secondary}`OpenMP` {bdg-secondary}`MPI` {bdg-info}`2-Body & 3-Body` {bdg-light}`BSD-2-Clause`

**AutoPas** is an open-source C++20 node-level library for **automated algorithm selection** in short-range particle simulations. It decouples particle containers, parallel traversals, data layouts (AoS/SoA), Newton's third law optimizations, and portable SIMD force kernels behind a uniform interface — continuously selecting optimal algorithms at runtime for **runtime or energy efficiency**.

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} Getting Started
:link: userdoc/Quickstart
:link-type: doc
:shadow: sm

Integrate AutoPas via CMake (`FetchContent` or `add_subdirectory`), configure build flags, and run your first 2-body + 3-body C++20 simulation.
:::

:::{grid-item-card} User Guides
:link: userdoc/SimulationLoop
:link-type: doc
:shadow: sm

Learn the simulation loop, custom particles & functors (`PairwiseFunctor` / `TriwiseFunctor`), online auto-tuning, iterators, and CSV logging.
:::

:::{grid-item-card} C++ API Reference
:link: api/autopas
:link-type: doc
:shadow: sm

Browse the public C++20 interface (`AutoPas`, `ParticleBase`, `PairwiseFunctor` / `TriwiseFunctor`, options, and bundled MD kernels).
:::

:::{grid-item-card} Internals & Development
:link: userdoc/ContainerInterfaceModel
:link-type: doc
:shadow: sm

Dive into AutoPas's container update model, dynamic rebuilding, particle ownership states, and GoogleTest / MPI testing workflows.
:::

::::

```{toctree}
:maxdepth: 2
:caption: Getting Started
:hidden:

userdoc/Quickstart
userdoc/Building
userdoc/CMakeOptions
md-flexible Example <https://github.com/AutoPas/AutoPas/blob/master/examples/md-flexible/README.md>
```

```{toctree}
:maxdepth: 2
:caption: User Guides
:hidden:

userdoc/SimulationLoop
userdoc/CustomApplications
userdoc/AutoTuning
userdoc/Iterators
userdoc/Logging
```

```{toctree}
:maxdepth: 2
:caption: Internals & Development
:hidden:

userdoc/ContainerInterfaceModel
userdoc/ParticleOwnershipModel
userdoc/Testing
```

```{toctree}
:maxdepth: 2
:caption: API Reference
:hidden:

api/autopas
api/particles
api/functors
api/options
api/md_library
Full Internal API (Doxygen) <https://autopas.github.io/doxygen_documentation/git-master/>
md-flexible API (Doxygen) <https://autopas.github.io/doxygen_documentation_md-flexible/git-master/>
```
