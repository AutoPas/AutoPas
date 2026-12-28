# AutoTuning

One of the primary features of AutoPas is the dynamic automated algorithm selection for the force calculation.
Since AutoPas follows the philosophy of [Convention over Configuration](https://en.wikipedia.org/wiki/Convention_over_configuration), it will automatically tune itself to find the optimum of all its internal algorithm configurations.
However, this naive tuning is just an exhaustive search by trialling all algorithms over successive iterations.
While this is guaranteed to find the optimum, it is very costly and inefficient.
Therefore, AutoPas offers a bunch of [Tuning Strategies](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/options/TuningStrategyOption.h) that can be applied and combined for an optimal experience.

## Tuning Loop
To better understand what the strategies do, we first take a look at the way AutoPas does its tuning.

The basic idea is that the [AutoTuner](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/tuning/AutoTuner.h) class determines a configuration, which the [LogicHandler](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/LogicHandler.h) then assembles and applies to the [ParticleContainer](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/containers/ParticleContainerInterface.h).
Since the AutoTuner's whole responsibility is providing the next configuration to trial, the [TuningManager](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/tuning/TuningManager.h) acts as a middleman between the LogicHandler and AutoTuner.
In order to determine the optimal configuration, the AutoTuner has a queue of candidates that it tries out by using it for one interaction computation in order to measure their performance.
Those iterations while candidate configurations are evaluated are referred to as a tuning phase.
AutoPas works on the assumption that particle simulations evolve very slow and thus the simulation state of subsequent iterations is sufficiently similar to compare the configurations' performances.
Therefore, the simulation can advance with each iteration during tuning and doesn't have to pause.
When the queue is fully processed, the configuration with the optimal measurement is determined to be the current algorithm optimum and is used until the start of the next tuning phase.

### Tuning Interval
The interval between the start of two tuning phases can be configured by the user.
Iterations for sampling the configurations do count against this interval, so if a tuning interval of 1000 is set, tuning will start at iterations 0, 1000, and 2000.
Should the tuning take longer than one interval, the subsequent tuning phases are skipped until the first is complete.

### Tuning Strategies
By default, the AutoTuner configuration queue is filled with all applicable configurations and processed sequentially.
Tuning strategies can filter, reorder, or otherwise modify this queue.
After each sampling of a configuration, tuning strategies receive the measurement, called evidence, which they can use to change how they modify the queue. 
For example, the predictive tuning strategy can use evidence from past tuning phases to filter the current tuning phase's queue.
Tuning strategies can also use live information (`LiveInfo`) about the current state of the domain, such as density, homogeneity, or particle distribution, to filter or rank the queue:
- **Predictive Tuning** (`predictive-tuning`): extrapolates configuration performance from previous tuning phases to focus on candidates near the optimum.
- **Slow Config Filter** (`slow-config-filter`) & **MPI Divide and Conquer** (`mpi-divide-and-conquer`): dynamically prune poor configurations or distribute the search space across similar MPI ranks.
- **Rule-Based Tuning** (`rule-based-tuning`): applies user-defined rules (e.g., excluding `DirectSum` once particle counts exceed a threshold).
- **Fuzzy Tuning** (`fuzzy-tuning`): uses a fuzzy logic rule system over `LiveInfo` domain characteristics to predict strong configurations without rigid hard thresholds.

Note that the Antlr grammars and generated parsering logic for Rule-Based and Fuzzy Tuning are not actively maintained.
We recommend reading the instructions in [CONTRIBUTING.md](https://github.com/AutoPas/AutoPas/blob/master/.github/CONTRIBUTING.md#rule-based-tuning-and-antlr) on how to regenerate the parsing logic and grammars.
Example rule sets for both strategies are given in `examples/md-flexible/input/`; however, note that these too are not actively maintained.
Both strategies require enabling `AUTOPAS_ENABLE_RULES_BASED_AND_FUZZY_TUNING=ON` at CMake configure time (see [Building AutoPas](Building.md#rules-based-tuning-fuzzy-tuning)).

Multiple strategies can be activated at the same time.
They are all applied in every decision process in the order they are specified in the vector of `TuningStrategyOption`s passed to AutoPas.

### Sampling, Selecting, Early Stopping, and Smoothing
For each evidence, AutoPas combines multiple subsequent measurements, called samples.
This is necessary for two reasons.
First, Verlet based algorithms require iterations with rebuild steps that take significantly longer than those without.
Thus at least two iterations are necessary to calculate a weighted average.
Second, especially measurements from iterations, which take significantly less time than one second, tend to be noisy.
This is tackled by reducing all measurements of a type (rebuilding vs. not-rebuilding) for one configuration with a [SelectorStrategy](https://github.com/AutoPas/AutoPas/blob/master/src/autopas/options/SelectorStrategyOption.h).
Whilst gathering many samples can help reduce the noise, it can also be costly due to having to gather many samples for sub-optimal configurations.
Two mechanisms help mitigate this overhead:
- **Early Stopping:** Configured via `AutoPas::setEarlyStoppingFactor()` (or `early-stopping-factor`), this aborts further resampling of a candidate configuration as soon as its preliminary runtime exceeds the current best configuration by the given factor.
- **LOESS Smoothing:** When data from at least two previous tuning phases already exists, a variation of [LOESS](https://en.wikipedia.org/wiki/Local_regression) can be applied via `AutoPas::setUseLOESSSmoothening(true)` to mitigate positive outliers. Use this feature with caution since it can sometimes lead to undesirable tuning outcomes; when in doubt, compare the reduced vs. smoothed values from the `TuningDataLogger`.

### Additional Tunable Parameters
Beyond containers, traversals, data layouts, Newton3, load estimators, and cell size factors, AutoPas supports tuning or adapting:
- **Vectorization Patterns:** Explicit SIMD functors (such as Google Highway kernels) can expose multiple SIMD register tiling patterns (`1xVectorLength`, `2xVectorLengthDiv2`, `VectorLengthDiv2x2`, `VectorLengthx1`) configured via `AutoPas::setAllowedVecPatterns()`.
- **SoA & AoS Cell Sorting Thresholds:** AutoPas can optionally run an automatic startup microbenchmark (`AutoPas::setUseSortingThresholdBenchmark(true)`) for pairwise functors to determine optimal cell-sorting thresholds for AoS and SoA cell pairs. This requires the functor to implement `Functor::supportsSoASorting == true`.
- **Dynamic Neighbor-List Rebuilding:** Controlled by the `AUTOPAS_ENABLE_DYNAMIC_CONTAINERS` CMake option (`OFF`, `ON`, or `FPB`). With `ON` (default), neighbor lists rebuild automatically when any particle moves at least `verletSkin / 2` since the last rebuild or when `verletRebuildFrequency` is reached. With `FPB` (Fast Particles Buffer), fast-moving particles are buffered and rebuilds are triggered dynamically once buffer remainder-traversal cost exceeds rebuild cost, ignoring `verletRebuildFrequency` for actual rebuilds (while AutoTuners still use a velocity-based rebuild-frequency estimate to weight rebuild vs. non-rebuild samples). See [Container Interface Model](ContainerInterfaceModel.md#dynamic-rebuilding).

## Tuning Metric
AutoPas not only offers tuning for minimal runtime (`TuningMetricOption::time`).
The tuning metric can also be switched to minimize energy consumption (`TuningMetricOption::energy`) using RAPL or LIKWID via PMT, which requires enabling `AUTOPAS_ENABLE_ENERGY_MEASUREMENTS=ON` at CMake configure time.
See [Building AutoPas](Building.md#energy-measurements-and-tuning) for instructions on how to compile and configure energy support.

## Multiple Interaction Types
AutoPas supports algorithms for both pairwise (2-body) and triwise (3-body) interactions, which are often combined within the same simulation.
For such simulations, the `TuningManager` orchestrates two separate `AutoTuner` instances — one for pairwise and one for triwise interactions.
After both `AutoTuner`s have finished tuning, the optimal configurations are determined by aiming for the lowest combined cost per timestep.
This takes into account that AutoPas must rebuild between functor calls whenever the pairwise and triwise configurations use a different container or cell size factor.

## Related Files and Folders
- `src/autopas/tuning/TuningManager.h`
- `src/autopas/tuning/AutoTuner.h`
- `src/autopas/tuning/tuningStrategy/TuningStrategyInterface.h`