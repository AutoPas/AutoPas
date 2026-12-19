/**
 * @file DensityGridLogger.h
 * @author Hannes Neubauer
 * @date 28/11/2026
 */

#pragma once

#include <spdlog/async.h>

#include "autopas/tuning/Configuration.h"
#include "autopas/tuning/tuningStrategy/LiveInfo.h"

namespace autopas {
/**
 * Helper to log the density grid of the LiveInfo (LiveInfo::getDensityGrid()) to a csv file.
 * The densityGrid is the number of owned particles in each bin on a grid with 64 x 64 x 64 bins.
 *
 * It uses an asynchronous spd logger to write a csv file named "AutoPas_densityGridLogger_<dateStamp>.csv".
 *
 * Unlike LiveInfoLogger, this logger only writes every N-th iteration, because one line includes the whole grid
 * (64 x 64 x 64 = 262,144 counts). N is read from the variable AUTOPAS_DENSITYGRID_INTERVAL when the logger is
 * constructed.
 *
 * By default logging the data is disabled. It can be enabled by setting the cmake variable AUTOPAS_LOG_DENSITYGRID
 * to ON.
 */
class DensityGridLogger {
 public:
  /**
   * Constructor reads the log interval from AUTOPAS_DENSITYGRID_INTERVAL and initializes the logger.
   * @param outputSuffix Suffix for all output files produced by this class.
   */
  explicit DensityGridLogger(const std::string &outputSuffix = "");

  /**
   * Destructor drops the logger from the spd registry.
   */
  ~DensityGridLogger();

  /**
   * Log the density grid of the given live info to the csv file, if the iteration is a multiple of N.
   * @param liveInfo The liveInfo Struct to log.
   * @param boxMin Lower corner of the box.
   * @param boxMax Upper corner of the box.
   * @param iteration The iteration number.
   */
  void logDensityGrid(const LiveInfo &liveInfo, const std::array<double, 3> &boxMin,
                      const std::array<double, 3> &boxMax, size_t iteration);

 private:
  std::string _loggerName;
  std::string _outputFileName;
#ifdef AUTOPAS_LOG_DENSITYGRID
  bool headerWritten = false;
  size_t _logInterval = 0;
#endif
};
}  // namespace autopas
