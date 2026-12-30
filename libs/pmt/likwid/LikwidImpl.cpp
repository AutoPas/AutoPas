#include "LikwidImpl.h"

#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <utility>

#include <likwid.h>

namespace pmt::likwid {

LikwidImpl::LikwidImpl(std::string event_group_name)
    : event_group(std::move(event_group_name)) {
  // Load the topology module
  if (topology_init() < 0) {
    throw std::runtime_error("Failed to initialize LIKWID's topology module");
  }

  // CpuTopology_t contains information about the topology of the CPUs
  CpuTopology_t topo = get_cpuTopology();

  // Get number of sockets
  const int nr_sockets = topo->numSockets;

  // Get number of hardware threads
  const int nr_threads = topo->numHWThreads;

  // Measure only one active CPU per socket
  std::vector<int> cpus;
  cpus.reserve(nr_sockets);
  for (int socket = 0; socket < nr_sockets; socket++) {
    for (int i = 0; i < nr_threads; i++) {
      if (socket == topo->threadPool[i].packageId &&
          topo->threadPool[i].inCpuSet) {
        cpus.push_back(topo->threadPool[i].apicId);
        break;
      }
    }
  }

  if (cpus.empty()) {
    topology_finalize();
    throw std::runtime_error(
        "No active CPUs found in LIKWID topology cpuset");
  }

  nr_groups = static_cast<int>(cpus.size());
  joules_per_socket_.assign(nr_groups, 0.0);

  // Initialize the perfmon module once across all selected socket CPUs
  if (perfmon_init(nr_groups, cpus.data()) < 0) {
    topology_finalize();
    throw std::runtime_error(
        "Failed to initialize LIKWID's performance monitoring module");
  }

  // Add eventset string to the perfmon module
  group_id_ = perfmon_addEventSet(event_group.c_str());
  if (group_id_ < 0) {
    perfmon_finalize();
    topology_finalize();
    throw std::runtime_error("Failed to add event string " + event_group +
                             " to LIKWID's performance monitoring module");
  }

  // Setup the eventset identified by group ID
  if (perfmon_setupCounters(group_id_) < 0) {
    perfmon_finalize();
    topology_finalize();
    throw std::runtime_error("Failed to setup group " +
                             std::to_string(group_id_) +
                             " in LIKWID's performance monitoring module");
  }

  // Start all counters in the previously set up event set
  if (perfmon_startCounters() < 0) {
    perfmon_finalize();
    topology_finalize();
    throw std::runtime_error("Failed to start counters for group " +
                             std::to_string(group_id_));
  }

  nr_events = perfmon_getNumberOfEvents(group_id_);
  for (int i = 0; i < nr_events; i++) {
    char *event_name = perfmon_getEventName(group_id_, i);
    // Energy counters are different across CPU vendors and generations, but
    // they do contain the word "ENERGY". We store the event IDs to only
    // query those in GetMeasurements()
    if (event_name != nullptr && strstr(event_name, "ENERGY") != nullptr) {
      relevant_event_ids.push_back(i);
    }
  }

  if (relevant_event_ids.empty()) {
    perfmon_stopCounters();
    perfmon_finalize();
    topology_finalize();
    throw std::runtime_error("No ENERGY events found in LIKWID event group " +
                             event_group);
  }

  previous_time = GetTime();
}  // end constructor

LikwidImpl::~LikwidImpl() {
  perfmon_stopCounters();
  perfmon_finalize();
  topology_finalize();
}  // end destructor

State LikwidImpl::GetState() {
  State state(nr_groups + 1);
  state.timestamp_ = GetTime();

  const double duration = seconds(previous_time, state.timestamp_);
  double total_watts = 0.0;
  std::vector<double> current_measurements = GetMeasurements();
  for (int i = 0; i < nr_groups; i++) {
    joulesTotal += current_measurements[i];
    joules_per_socket_[i] += current_measurements[i];
    state.joules_[i + 1] = joules_per_socket_[i];
    state.watt_[i + 1] =
        (duration > 0.0) ? (current_measurements[i] / duration) : 0.0;
    total_watts += state.watt_[i + 1];
  }

  state.joules_[0] = joulesTotal;
  state.watt_[0] = total_watts;
  previous_time = state.timestamp_;

  return state;
}

std::vector<double> LikwidImpl::GetMeasurements() {
  std::vector<double> measurements(nr_groups, 0.0);

  // Read performance counters once for the single group spanning all sockets
  if (perfmon_readGroupCounters(group_id_) != 0) {
    throw std::runtime_error("perfmon_readGroupCounters() failed");
  }

  // Accumulate energy results for the representative CPU of each socket
  for (int threadId = 0; threadId < nr_groups; threadId++) {
    for (int eventId : relevant_event_ids) {
      double result = perfmon_getLastResult(group_id_, eventId, threadId);
      measurements[threadId] += result;
    }
  }

  return measurements;
}

}  // namespace pmt::likwid