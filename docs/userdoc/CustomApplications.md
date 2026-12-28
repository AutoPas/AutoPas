# Custom Applications

AutoPas can be used as the core of arbitrary (short-range) particle simulations.
The repository comes with a few example applications that can be found in [`applicationLibrary`](https://github.com/AutoPas/AutoPas/blob/master/applicationLibrary). 
To create a new custom application, custom particle and functor classes have to be created. 

## Custom Particles
Your particle class is an object-oriented representation of your particle model.
For compatibility, it should inherit from [`ParticleBase`](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/particles/ParticleBase.h).
This provides basic features like ID, 3D position, 3D force, and an [OwnershipState](ParticleOwnershipModel.md), as well as, amongst others, functionalities to automatically convert the particle into an SoA representation.

For this to work, the new particle type has to define a few things to help the code generation:
- `enum AttributeNames`:
  This enum has to have an entry for (at least) all class members that are used inside the functor.
  The minimal set of values is what is defined in [`ParticleBase`](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/particles/ParticleBase.h).
  Hence, it is best practice to copy this definition in the new class and extend it as necessary.
- `SoAArraysType`:
  This type definition is a type alias for `autopas::utils::SoAType<...>`, which expects as templates the respective types for the aforementioned `AttributeNames`.
- `get()` and `set()` methods templated with the previously defined `AttributeNames`.

As an example see [`MoleculeLJ`](https://github.com/AutoPas/AutoPas/blob/master/applicationLibrary/molecularDynamics/molecularDynamicsLibrary/MoleculeLJ.h).

### Multiple Particle Types
AutoPas only supports a single particle class.
Therefore, if you want to handle multiple particle types e.g. asteroids vs satellites then you have to differentiate between them manually.
This could be achieved via the introduction of an indicator member in your particle class e.g. `typeId` or having the class itself contain the fields for all types.

## Custom Functors
The functor is a class that defines the interaction of particles, also sometimes referred to as the force kernel. 
AutoPas supports pairwise interactions as well as interactions between triplets of particles.
For compatibility, your functor must inherit from either [`PairwiseFunctor`](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/baseFunctors/PairwiseFunctor.h) or [`TriwiseFunctor`](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/baseFunctors/TriwiseFunctor.h).
These classes suggest how to calculate and store the interactions, as well as some properties of the calculation.

The critical elements to implement are:
- `AoSFunctor()`:
  This function defines how particles interact when stored in the Array-of-Structs format, which is the particle class itself (`AoSFunctor(i, j, newton3)` for `PairwiseFunctor`, `AoSFunctor(i, j, k, newton3)` for `TriwiseFunctor`).
  This always has to be implemented.
- All versions of `SoAFunctor*()`:
  These functions define the same interaction as `AoSFunctor`, optimized for Structure-of-Arrays (SoA) data layouts:
  - `PairwiseFunctor`: `SoAFunctorSingle(soa, newton3)`, `SoAFunctorPair(soa1, soa2, newton3)`, and `SoAFunctorVerlet(soa, indexFirst, neighborList, newton3)`.
  - `TriwiseFunctor`: `SoAFunctorSingle(soa, newton3)`, `SoAFunctorPair(soa1, soa2, newton3)`, `SoAFunctorTriple(soa1, soa2, soa3, newton3)`, and `SoAFunctorVerlet(soa, indexFirst, neighborList, newton3)`.
  It is possible to omit the SoA methods and avoid their usage by restricting allowed data layouts to `DataLayoutOption::aos` for the corresponding interaction type — e.g., `setAllowedDataLayouts({DataLayoutOption::aos}, InteractionTypeOption::triwise)` (or `InteractionTypeOption::all`; omitting the second argument defaults to `pairwise`).
- `isVecPatternAllowed()` and `setVecPattern()` (optional, for explicit SIMD functors):
  Functors supporting multiple SIMD register layouts (e.g. `mdLib::LJFunctorHWY`) can override these methods to advertise and apply [`VectorizationPatternOption`](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/options/VectorizationPatternOption.h) choices during auto-tuning. By default, only `p1xVec` (for SoA) and `NA` (for AoS) are allowed.
- `allowsNewton3()` and `allowsNonNewton3()`:
  Indicator functions to tell AutoPas if the functor supports optimizations using Newton's third law of motion.
  Should the functor calculate global forces, e.g. potential energy or virial, this must be implemented in a way that supports a mixture of all supported Newton3 modes within one iteration.
- `getNeededAttr()` and `getComputedAttr()`:
  Indicator functions that return a `std::array` of all `AttributeNames`, which the functor needs to load from the particle to perform the calculation, as well as which fields are written.
- `isRelevantForTuning()`:
  Indicator function to tell the tuning mechanism if iterations using this functor should be considered or not.
- `getNumFLOPs()` and `getHitRate()`:
  These functions return the number of FLOPs per traversal of the container and the hit-rate (the ratio of distance calculations
  that lead to functor interactions e.g. force contributions.) These functions are only used if `AUTOPAS_LOG_FLOPS` is
  set to `ON`. If unimplemented, these functions return 0, making the statistics produced by the FLOP logger useless, but
  otherwise not affecting the simulation.
- `getName()`:
  This function should return the name of the functor as a `std::string`.

As an example for a pairwise functor see [`SPHCalcDensityFunctor`](https://github.com/AutoPas/AutoPas/blob/master/applicationLibrary/sph/SPHLibrary/SPHCalcDensityFunctor.h).
As an example for a triwise functor see [`AxilrodTellerMutoFunctor`](https://github.com/AutoPas/AutoPas/blob/master/applicationLibrary/molecularDynamics/molecularDynamicsLibrary/AxilrodTellerMutoFunctor.h).

### Using multiple functors
AutoPas is able to work with simulation setups that use multiple functors of the same or different interaction types to describe different forces.

#### Multiple functors of different interaction types
AutoPas supports pairwise and triwise functors which can be combined within the same timestep to calculate different force components (e.g., two-body Lennard-Jones plus three-body Axilrod-Teller-Muto).
Each interaction type has its own `AutoTuner`, orchestrated by the `TuningManager`, which uses a heuristic to select a combined pair of configurations (comparing each tuner's individual optimum against configurations that share a container and cell size factor to account for switching rebuild costs; see [AutoTuning](AutoTuning.md#multiple-interaction-types)).
An example input file to set up such a simulation can be found in [`3BodyTest.yaml`](https://github.com/AutoPas/AutoPas/blob/master/examples/md-flexible/input/3BodyTest.yaml).

#### Multiple functors of the same interaction type
A demonstration of this is the [sph example](https://github.com/AutoPas/AutoPas/blob/master/examples/sph/).
There exist some caveats that have to be considered when using multiple functors of the same interaction type (e.g. all pairwise):
* All functors need to support the same Newton3 options.
  If there is one functor not supporting Newton3, you have to disable Newton3 support for AutoPas by calling
  ```c++
  autopas.setAllowedNewton3Options({false});
  ```
  Otherwise, the algorithm selection might choose a configuration with Newton3 and fail to apply the functor that does not support it.
* If you have `n` functors within one iteration and update the particle position only at the end or start of the iteration,
  the Verlet rebuild interval (when using static or standard dynamic rebuilding; ignored in `FPB` mode, where remainder traversal times are accumulated across all `computeInteractions()` calls in the iteration), and the number of collected samples have to be a multiple of `n`.
* Functors must be marked as (not) relevant for tuning by specifying `Functor::isRelevantForTuning()`.
  Functors marked as relevant should have a near-identical performance profile, otherwise, the sampling of configurations will be distorted.
  It is recommended, to only mark the most expensive functor as relevant.

## Related Files and Folders
- `src/autopas/particles/ParticleBase.h`
- `src/autopas/baseFunctors/PairwiseFunctor.h`
- `src/autopas/baseFunctors/TriwiseFunctor.h`
- `applicationLibrary/`