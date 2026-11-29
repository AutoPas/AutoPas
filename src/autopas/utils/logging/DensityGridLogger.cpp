/**
 * @file DensityGridLogger.cpp
 * @author Hannes Neubauer
 * @date 29/11/2026
 */

#include "DensityGridLogger.h"

#include "utils/Timer.h"

#ifdef AUTOPAS_LOG_DENSITYGRID
namespace {
/**
 * Reads the log interval from AUTOPAS_DENSITYGRID_INTERVAL.
 * @return The log interval in iterations, or zero if the variable is not set or invalid.
 */
size_t readLogInterval() {
  const char *value = std::getenv("AUTOPAS_DENSITYGRID_INTERVAL");
  if (value == nullptr) {
    autopas::utils::ExceptionHandler::exception(
        "DensityGridLogger: AutoPas was compiled with AUTOPAS_LOG_DENSITYGRID=ON, so the variable "
        "AUTOPAS_DENSITYGRID_INTERVAL must be set to the log interval in iterations, e.g. "
        "AUTOPAS_DENSITYGRID_INTERVAL=200");
    return 0;
  }

  const char *last = value + std::strlen(value);
  size_t interval = 0;
  const auto [end, error] = std::from_chars(value, last, interval);
  // THe input is invalid, if
  // - it does not start with a digit.
  // - something follows the number.
  // - the number is zero.
  if (error != std::errc{} or end != last or interval == 0) {
    autopas::utils::ExceptionHandler::exception(
        "DensityGridLogger: AUTOPAS_DENSITYGRID_INTERVAL must be a positive integer but is \"{}\".", value);
    return 0;
  }
  return interval;
}
}  // namespace
// namespace
#endif

autopas::DensityGridLogger::DensityGridLogger(const std::string &outputSuffix)
    : _loggerName("DensityGridLogger" + outputSuffix) {
#ifdef AUTOPAS_LOG_DENSITYGRID
  _logInterval = readLogInterval();

  const auto *fillerAfterSuffix = outputSuffix.empty() or outputSuffix.back() == '_' ? "" : "_";
  _outputFileName =
      "AutoPas_densityGridLogger_" + outputSuffix + fillerAfterSuffix + utils::Timer::getDateStamp() + ".csv";

  // create and register the actual logger
  auto logger = spdlog::basic_logger_mt<spdlog::async_factory>(_loggerName, _outputFileName);
  // set pattern to provide date
  logger->set_pattern("%Y-%m-%d %T,%v");
  // Write every row to the file right away.
  logger->flush_on(spdlog::level::info);
#endif
}

autopas::DensityGridLogger::~DensityGridLogger() {
#ifdef AUTOPAS_LOG_DENSITYGRID
  spdlog::drop(_loggerName);
#endif
}

void autopas::DensityGridLogger::logDensityGrid(const LiveInfo &liveInfo, const std::array<double, 3> &boxMin,
                                                const std::array<double, 3> &boxMax, size_t iteration) {
#ifdef AUTOPAS_LOG_DENSITYGRID

  // Only log every N-th iteration.
  if (_logInterval == 0 or iteration % _logInterval != 0) {
    return;
  }

  if (not headerWritten) {
    // Start of workaround: Because we want to use an asynchronous logger we can't quickly switch patterns for the
    // header. Create and register a non-asychronous logger to write the header.
    const auto headerLoggerName = _loggerName + "header";
    auto headerLogger = spdlog::basic_logger_mt(headerLoggerName, _outputFileName);
    // set the pattern to the message only
    headerLogger->set_pattern("%v");
    // print csv header
    headerLogger->info(
        "Date,"
        "Iteration,"
        "numBinsX,"
        "numBinsY,"
        "numBinsZ,"
        "boxMinX,"
        "boxMinY,"
        "boxMinZ,"
        "boxMaxX,"
        "boxMaxY,"
        "boxMaxZ,"
        "numParticles,"
        "particleCountsPerBin");
    spdlog::drop(headerLoggerName);
    // End of workaround
    headerWritten = true;
  }

  const auto &counts = liveInfo.getDensityGrid();
  const auto numParticles = std::accumulate(counts.begin(), counts.end(), size_t{0});

  // fmt::join writes the counts https://fmt.dev/latest/api/#range-and-tuple-formatting
  spdlog::get(_loggerName)
      ->info("{},32,32,32,{},{},{},{},{},{},{},{}", iteration, boxMin[0], boxMin[1], boxMin[2], boxMax[0], boxMax[1],
             boxMax[2], numParticles, fmt::join(counts, ","));
#endif
}
