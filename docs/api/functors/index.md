# Functors

AutoPas decouples short-range physics kernels from particle containers and parallel traversals using **CRTP functor interfaces**:

| Functor | Header | Arity | Description |
| :--- | :--- | :---: | :--- |
| `autopas::Functor` | `autopas/baseFunctors/Functor.h` | Base | Common AoS/SoA lifecycle, global accumulation, and vectorization pattern hooks |
| `autopas::PairwiseFunctor` | `autopas/baseFunctors/PairwiseFunctor.h` | 2-body | CRTP base for custom pairwise interactions |
| `autopas::TriwiseFunctor` | `autopas/baseFunctors/TriwiseFunctor.h` | 3-body | CRTP base for custom three-body interactions |
| `mdLib::LJFunctorHWY` | `molecularDynamicsLibrary/LJFunctorHWY.h` | 2-body | Portable Google Highway SIMD Lennard-Jones 12-6 functor |
| `mdLib::LJFunctor` | `molecularDynamicsLibrary/LJFunctor.h` | 2-body | Auto-vectorized Lennard-Jones 12-6 functor |
| `mdLib::AxilrodTellerMutoFunctor` | `molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h` | 3-body | Three-body Axilrod–Teller–Muto dispersion functor |

```{toctree}
:maxdepth: 2

interfaces
md_functors
```
