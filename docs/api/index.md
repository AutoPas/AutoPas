# C++ API Reference

This section documents AutoPas's **public C++20 interface**, generated from Doxygen XML via Breathe.
The public API is centered around three core abstractions — **`AutoPas`**, **`ParticleBase`**, and **`Functor` / `PairwiseFunctor` / `TriwiseFunctor`** — complemented by strongly-typed configuration options.

For internal container/traversal implementations, inheritance diagrams, and browsable source code, see the [Full / Developer C++ API Reference (Doxygen)](https://autopas.github.io/doxygen_documentation/git-master/).

::::{grid} 1 1 2 2
:gutter: 3

:::{grid-item-card} AutoPas (Main Interface)
:link: autopas
:link-type: doc
:shadow: sm

`autopas::AutoPas` — domain setup, particle management, force evaluation, iterators, and online auto-tuning configuration.
:::

:::{grid-item-card} Particles & Ownership
:link: particles
:link-type: doc
:shadow: sm

`autopas::ParticleBase` & `autopas::OwnershipState` — base particle interface for custom simulations (plus built-in `mdLib::MoleculeLJ`).
:::

:::{grid-item-card} Functors (2-Body & 3-Body)
:link: functors/index
:link-type: doc
:shadow: sm

`Functor`, `PairwiseFunctor`, and `TriwiseFunctor` CRTP interfaces for custom force kernels, plus built-in LJ & ATM functors.
:::

:::{grid-item-card} Configuration Options
:link: options/index
:link-type: doc
:shadow: sm

Compact reference of all algorithmic search-space and auto-tuning `Option` enums and `autopas::Configuration`.
:::

::::

## Quick Class Overview

| Class / Abstraction | Header | Role |
| :--- | :--- | :--- |
| `autopas::AutoPas<Particle_T>` | `autopas/AutoPas.h` | Main simulation container & auto-tuner entry point |
| `autopas::ParticleBase<FloatType, IdType>` | `autopas/particles/ParticleBase.h` | Base particle class storing position, velocity, force, ID, and ownership |
| `autopas::Functor<Particle_T, CRTP_T>` | `autopas/baseFunctors/Functor.h` | Shared base for AoS/SoA lifecycle and global values |
| `autopas::PairwiseFunctor<Particle_T, CRTP_T>` | `autopas/baseFunctors/PairwiseFunctor.h` | CRTP base for two-body short-range kernels |
| `autopas::TriwiseFunctor<Particle_T, CRTP_T>` | `autopas/baseFunctors/TriwiseFunctor.h` | CRTP base for three-body short-range kernels |
| `autopas::Configuration` | `autopas/tuning/Configuration.h` | Concrete algorithmic configuration tuple selected by the auto-tuner |

```{toctree}
:maxdepth: 2
:hidden:

autopas
particles
functors/index
options/index
```
