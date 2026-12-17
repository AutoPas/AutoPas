# Main Interface (`autopas::AutoPas`)

Include `autopas/AutoPas.h` (or `autopas/AutoPasDecl.h` + `autopas/AutoPasImpl.h` when using explicit template instantiations).

## Method Groups at a Glance

| Group | Key Methods |
| :--- | :--- |
| **Lifecycle & Updates** | `init()`, `updateContainer()`, `resizeBox()`, `forceRetune()`, `finalize()` |
| **Particle Management** | `reserve()`, `addParticle()`, `addParticles()`, `addHaloParticle()`, `deleteParticle()`, `deleteAllParticles()` |
| **Force Evaluation** | `computeInteractions(Functor *)` |
| **Iteration & Reduction** | `begin()`, `end()`, `forEach()`, `reduce()`, `getRegionIterator()`, `forEachInRegion()`, `reduceInRegion()` |
| **Domain & Verlet Setup** | `setBoxMin()`, `setBoxMax()`, `setCutoff()`, `setVerletSkin()`, `setVerletRebuildFrequency()`, `setAllowedCellSizeFactors()` |
| **Auto-Tuning Parameters** | `setTuningInterval()`, `setNumSamples()`, `setEarlyStoppingFactor()`, `setSelectorStrategy()`, `setUseLOESSSmoothening()` |
| **Algorithmic Search Space** | `setAllowedContainers()`, `setAllowedTraversals()`, `setAllowedDataLayouts()`, `setAllowedNewton3Options()`, `setAllowedVecPatterns()`, `setAllowedInteractionTypeOptions()`, `getCurrentConfigs()` |
| **Strategies, Energy, MPI & Sorting** | `setTuningStrategyOption()`, `setTuningMetricOption()`, `setEnergySensorOption()`, `setMPICommunicator()`, `setAoSSortingThreshold()`, `setSoASortingThreshold()` |

---

## `autopas::AutoPas`

```{doxygenclass} autopas::AutoPas
:members:
```

## Supporting Types

### `autopas::DeleteParticleResult`

```{doxygenstruct} autopas::DeleteParticleResult
:members:
```
