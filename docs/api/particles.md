# Particles & Ownership

Custom applications derive their particle class from `autopas::ParticleBase` (or the double-precision alias `autopas::ParticleBaseFP64`), adding any application-specific attributes (e.g., mass, charge, or species type ID).

## Core Particle Interface

### `autopas::ParticleBase`

```{doxygenclass} autopas::ParticleBase
:members:
```

### `autopas::OwnershipState`

```{doxygenenum} autopas::OwnershipState
```

---

## Built-in Molecular Dynamics Particle

### `mdLib::MoleculeLJ`

Provided by the bundled `molecularDynamicsLibrary` for Lennard-Jones and Axilrod–Teller–Muto simulations.

```{doxygenclass} mdLib::MoleculeLJ
:members:
```
