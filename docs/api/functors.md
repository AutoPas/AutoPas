# Functors

AutoPas separates short-range physics kernels from particle storage and parallel traversals through CRTP functor interfaces.

## Base Functor Interfaces

### `autopas::Functor`

```{doxygenclass} autopas::Functor
:members:
```

### `autopas::PairwiseFunctor`

```{doxygenclass} autopas::PairwiseFunctor
:members:
```

### `autopas::TriwiseFunctor`

```{doxygenclass} autopas::TriwiseFunctor
:members:
```

## Built-in Molecular Dynamics Functors

### `mdLib::LJFunctorHWY`

```{doxygenclass} mdLib::LJFunctorHWY
:members:
```

### `mdLib::LJFunctor`

```{doxygenclass} mdLib::LJFunctor
:members:
```

### `mdLib::AxilrodTellerMutoFunctor`

```{doxygenclass} mdLib::AxilrodTellerMutoFunctor
:members:
```
