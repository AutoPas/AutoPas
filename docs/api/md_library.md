# Built-in MD Library

In addition to the core library interfaces, AutoPas ships an optional `molecularDynamicsLibrary` (`AUTOPAS_BUILD_MD_LIBRARY=ON`) containing ready-to-use molecular dynamics particles and force functors. These also serve as concrete reference implementations for writing your own custom functors.

| Class | Header | Description |
| :--- | :--- | :--- |
| `mdLib::MoleculeLJ` | `molecularDynamicsLibrary/MoleculeLJ.h` | Single-site particle extending `ParticleBaseFP64` with `typeId` |
| `mdLib::LJFunctorHWY` | `molecularDynamicsLibrary/LJFunctorHWY.h` | Portable Google Highway SIMD Lennard-Jones 12-6 functor |
| `mdLib::LJFunctor` | `molecularDynamicsLibrary/LJFunctor.h` | Auto-vectorized Lennard-Jones 12-6 functor |
| `mdLib::AxilrodTellerMutoFunctor` | `molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h` | Three-body Axilrod–Teller–Muto dispersion functor |

---

## Lennard-Jones Particle

```{doxygenclass} mdLib::MoleculeLJ
:members:
```

## Lennard-Jones Functor (Google Highway SIMD)

```{doxygenclass} mdLib::LJFunctorHWY
:members:
```

## Lennard-Jones Functor (Auto-Vectorized)

```{doxygenclass} mdLib::LJFunctor
:members:
```

## Axilrod–Teller–Muto Functor (3-Body)

```{doxygenclass} mdLib::AxilrodTellerMutoFunctor
:members:
```
