# Functors

To define your short-range interaction, derive from `autopas::PairwiseFunctor` (two-body) or `autopas::TriwiseFunctor` (three-body) using CRTP. See [Custom Applications](../userdoc/CustomApplications.md) for a walkthrough and [Built-in MD Library](md_library.md) for ready-to-use reference implementations.

## Minimal Methods to Implement

| Method | Required? | Role |
| :--- | :---: | :--- |
| `AoSFunctor(i, j, newton3)` / `AoSFunctor(i, j, k, newton3)` | Required | Scalar particle pair / triplet force calculation |
| `allowsNewton3()` & `allowsNonNewton3()` | Required | Declare whether Newton's third law optimizations are supported |
| `isVecPatternAllowed(vecPattern)` | Required | Declare whether a given SIMD `VectorizationPatternOption::Value` is supported |
| `isRelevantForTuning()` | Required | Return `true` so AutoPas times this functor during auto-tuning |
| `getName()` | Required | Return a descriptive functor name for logging and tuning output |
| `SoAFunctorSingle`, `SoAFunctorPair`, `SoAFunctorVerlet` *(or 3-body equivalents)* | Optional | Vectorized Structure-of-Arrays kernels |
| `getNeededAttr()` & `getComputedAttr()` | Optional (SoA) | Declare which particle attributes are loaded into / extracted from SoA buffers |

---

## Common Base

```{doxygenclass} autopas::Functor
:members:
```

## Two-Body (Pairwise)

```{doxygenclass} autopas::PairwiseFunctor
:members:
```

## Three-Body (Triwise)

```{doxygenclass} autopas::TriwiseFunctor
:members:
```
