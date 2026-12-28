# Logging

AutoPas contains multiple loggers with different purposes that can help shed light on the black box.
Under the hood, they use [spdlog](https://github.com/gabime/spdlog).
When deactivated via `CMake`, these loggers do not add any run time overhead.
All CSV loggers below can also be enabled together with `-DAUTOPAS_LOG_ALL=ON`.

## AutoPasLog
This is the main general-purpose logger.
It supports all spdlog-levels, which are also accessible via the type alias `autopas::Logger::LogLevel`.
These levels can be (de)activated at compile time via the `CMake` variable `AUTOPAS_MIN_LOG_LVL`.
At run time, this logger's compiled levels can be set, e.g., via:

```c++
autopas::Logger::get()->set_level(autopas::Logger::LogLevel::debug);
```

To conveniently use this logger, a macro is provided that takes the log level in all caps, a message string which will be formatted by [fmt](https://github.com/fmtlib/fmt) followed by any number of arguments:
```c++
AutoPasLog(INFO, "Message with two arguments: {} {}", arg0, arg1);
```

## IterationLogger
Creates a CSV file containing information about the configuration, timings (container traversal, remainder traversal, rebuild, total, tuning), and optional energy measurements of every single call to `computeInteractions()`.
When compiled with `-DAUTOPAS_ENABLE_DYNAMIC_CONTAINERS=FPB`, eight additional FPB columns are included between `tuning[ns]` and any energy columns: `numParticlesBuffer`, `numParticlesOwned`, `numParticlesHalo`, `numParticlesFast`, `estimateNumParticlesBuffer`, `estimateRemainderTraversal[ns]`, `estimateRebuildNeighborLists[ns]`, and `doDynamicRebuild`.
This logger is switched on/off via the `CMake` variable `AUTOPAS_LOG_ITERATIONS`.

## LiveInfoLogger
Creates a CSV file logging the domain characteristics gathered by `LiveInfo` (such as density, homogeneity, and particle distribution statistics) on each iteration.
This logger is switched on/off via the `CMake` variable `AUTOPAS_LOG_LIVEINFO`.
Note that this comes with a noticeable performance overhead and is therefore not recommended for production runs.

## OctreeLogger
Provides `OctreeLogger::logTree(...)` to write an octree's leaf boxes to a `.vtk` file directly, and optional JSON traversal logging during octree traversal when compiled with `-DAUTOPAS_LOG_OCTREE=1`.

## PredictionLogger
Creates a CSV containing the predictions made by the PredictiveTuning strategy.
This logger is switched on/off via the `CMake` variable `AUTOPAS_LOG_PREDICTIONS`.

## TuningDataLogger
Creates a CSV containing all data that is collected for tuning purposes.
This is the raw data that is available to
the tuning algorithms.
This logger is switched on/off via the `CMake` variable `AUTOPAS_LOG_TUNINGDATA`.

## TuningResultLogger
Creates a CSV containing the results of every tuning phase.
It is beneficial if only the high-level end results are of interest.
This logger is switched on/off via the `CMake` variable `AUTOPAS_LOG_TUNINGRESULTS`.

## FLOPLogger
Creates a CSV containing the "useful" FLOP count and hit rate per particle interaction.
By "useful" FLOPs, we mean avoiding anything which does not contribute to the particle interaction, e.g. FLOPs spent on masked vector registers.
As this is subjective, please refer to the documentation of the functor you are using for more details.
By hit rate, we mean the proportion of evaluated pair (or triplet, for triwise functors) candidates whose distances are within the cutoff.
If a functor has not implemented `getNumFLOPs` or `getHitRate`, "Not Implemented" will be outputted instead.
This logger is switched on/off via the `CMake` variable `AUTOPAS_LOG_FLOPS`.

## Related Files and Folders
- `src/autopas/utils/logging/`
- `cmake/modules/autopas_logging.cmake`