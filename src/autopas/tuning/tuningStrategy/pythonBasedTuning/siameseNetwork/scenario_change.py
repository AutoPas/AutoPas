# @File: scenario_change.py
# @Author Hannes Neubauer
# @Date 21-12-2026

""" Decides at the beginning of every scheduled tuning phase whether AutoPas should tune,
only if the distance between the state of the last tuning phase and the current one is larger than a threshold lambda.
The state is the density grid (trained model, MSE, CORR) or LiveInfo statistics (baselines LIVEINFO, DT).
"""

import argparse
import json
import os

import numpy as np

from sequences import BIN_SIZES, is_possible, to_input_size
from volsim.distance_model import DistanceModel
from volsim.metrics import Metric
from grid_log import coarsen, find, load_live_info

TRAINED_MODELS = ("VOLSIM", "MS_IDENTITY", "MS_RAND") # entropy labels, linear labels, untrained random weights (only feature normalization)
GRID_METRICS = ("MSE", "CORR")
STATISTICS_DISTANCE = ("LIVEINFO", "DT")

# Statistics of the baselines (Table 4.1). LIVEINFO: every LiveInfo entry that depends on the particles, as in the
# prototype: cell bins (8 statistics, numCells, numEmptyCells, estimatedNumNeighborInteractions), the 2
# particle-dependent bin entries, blurred bins (8 statistics) and numOwnedParticles.
LIVEINFO_STATISTICS = (
    "minParticlesPerCell", "lowerQuartileParticlesPerCell", "medianParticlesPerCell", "upperQuartileParticlesPerCell",
    "maxParticlesPerCell", "meanParticlesPerCell", "particlesPerCellStdDev", "relativeParticlesPerCellStdDev",
    "numCells", "numEmptyCells", "estimatedNumNeighborInteractions",
    "particleDependentBinMaxDensity", "particleDependentBinDensityStdDev",
    "minParticlesPerBlurredBin", "lowerQuartileParticlesPerBlurredBin", "medianParticlesPerBlurredBin",
    "upperQuartileParticlesPerBlurredBin", "maxParticlesPerBlurredBin", "meanParticlesPerBlurredBin",
    "particlesPerBlurredBinStdDev", "relativeParticlesPerBlurredBinStdDev",
    "numOwnedParticles",
)
# DT: the default features of randomForest/train.py without threadCount and skin, which do not change during a run
DT_FEATURES = ("meanParticlesPerCell", "medianParticlesPerCell", "maxParticlesPerCell",
               "relativeParticlesPerCellStdDev", "numCells", "numEmptyCells")

DENSITY_GRID_BINS = 64  # bins per dimension of LiveInfo's density grid (LiveInfo::buildDensityGridBinStructure)

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
# Files used if no model file is given: the model shipped with AutoPas and the statistics of the training runs
DEFAULT_MODEL_FILES = {"VOLSIM": "models/VOLSIM.pth", "LIVEINFO": "models/statistics.json",
                       "DT": "models/statistics.json"}
# Threshold presets, from tuning often to tuning rarely
PRESETS = ("aggressive", "medium", "conservative", "minimal")
# distance -> preset -> {bin size: lambda}. TODO: values after the evaluation, from the replay distances of the
# validation runs
THRESHOLD_PRESETS = {}

class ScenarioChangeTrigger:
    """
    Stores the state of the last tuning phase (the so called reference state) and compares every scheduled tuning phase with it.

    Works analogous to PythonBasedTuning in randomForest/predict.py: initialized when the C++ class is constructed,
    should_tune called at every scheduled tuning phase.
    """

    def __init__(self, distance: str, thresholds: str, model_file: str = ""):
        """
        Load the distance and thresholds.
        
        Args:
            distance (str): One of TRAINED_MODELS, GRID_METRICS or STATISTICS_DISTANCE.
            thresholds (str): A preset name (PRESETS) or a JSON object bin size -> threshold lambda, e.g.
                '{"8": 0.3, "16": 0.25}'.
            model_file (str): Empty: the default file in DEFAULT_MODEL_FILES. Otherwise TRAINED_MODELS: the Model.pth
                written by training.py. STATISTICS_DISTANCE: a JSON file with the standard deviation of every statistic
                over the training runs, used to scale the statistics before the Euclidean distance. Unused for
                GRID_METRICS.
        """
        # No model file given: the default file of this distance, if it has one
        if not model_file and distance in DEFAULT_MODEL_FILES:
            model_file = os.path.join(SCRIPT_DIR, DEFAULT_MODEL_FILES[distance])
        if distance in TRAINED_MODELS:
            if not os.path.exists(model_file):
                raise FileNotFoundError(f"Model file not found: {model_file}")
            self.metric = DistanceModel.load(model_file, useGPU=False)
        elif distance in GRID_METRICS:
            self.metric = Metric(distance)
        elif distance in STATISTICS_DISTANCE:
            if not os.path.exists(model_file):
                raise FileNotFoundError(f"Statistics file not found: {model_file}")
            with open(model_file) as file:
                self.statistics = json.load(file)[distance]
        else:
            raise ValueError(f"Unknown distance {distance}, expected one of "
                             f"{TRAINED_MODELS + GRID_METRICS + STATISTICS_DISTANCE}.")

        self.distance = distance
        # thresholds: a preset name or a JSON object bin size -> lambda
        if thresholds in PRESETS:
            if thresholds not in THRESHOLD_PRESETS.get(distance, {}):
                raise ValueError(f"The preset {thresholds} has no values for {distance} yet.")
            thresholds_by_bins = THRESHOLD_PRESETS[distance][thresholds]
        else:
            try:
                thresholds_by_bins = json.loads(thresholds)
            except json.JSONDecodeError:
                raise ValueError(f"thresholds must be one of {PRESETS} or a JSON object, got: {thresholds!r}")
        self.thresholds = {int(bins): float(threshold) for bins, threshold in thresholds_by_bins.items()}
        self.bins = None  # chosen at the first call
        self.reference = None  # state of the last tuning phase

    def should_tune(self, iteration: int, live_info_json: str, grid, forced: bool = False) -> str:
        """
        Called by C++ at every scheduled tuning phase.

        Args:
            iteration (int): Current iteration, only written into the answer to make the logs readable.
            live_info_json (str): LiveInfo as JSON, as PythonBasedTuning passes it to randomForest/predict.py.
            grid: LiveInfo's density grid (LiveInfo::getDensityGrid()), 64x64x64 particle counts, flat with x as the
                fastest index, as in the DensityGridLogger.
            forced (bool): True at a forced retune. No distance is computed then, this state only becomes the reference.

        Returns:
            str: JSON with "iteration", "tune" (bool), "distance" (null at the first call or if forced) and "bins".
        """
        live_info = json.loads(live_info_json)
        # flat counts -> [z, y, x], the same layout as grid_log.load_density_grid
        grid = np.asarray(grid, dtype=np.float32).reshape(DENSITY_GRID_BINS, DENSITY_GRID_BINS, DENSITY_GRID_BINS)

        # Bin size: chosen once, at the first call, because AutoPas is constructed before particles are added.
        # The finest possible one, with the same rule as in training (sequences.is_possible).
        if self.bins is None:
            box_size = np.array([live_info["domainSizeX"], live_info["domainSizeY"], live_info["domainSizeZ"]])
            interaction_length = live_info["cutoff"] + live_info["skin"]
            self.bins = max(b for b in BIN_SIZES if is_possible(grid.sum(), box_size, interaction_length, b))
            if self.bins not in self.thresholds:
                raise KeyError(f"No threshold for bin size {self.bins}, given: {sorted(self.thresholds)}.")

        # State: the statistics named in the statistics file, or the grid as network input [64, 64, 64, 1],
        # exactly as sequences.py writes the training data
        if self.distance in STATISTICS_DISTANCE:
            state = np.array([live_info[name] for name in self.statistics], dtype=np.float64)
        else:
            state = to_input_size(coarsen(grid[np.newaxis], self.bins)[0])[..., np.newaxis]

        # First call (no tuning phase yet) or forced retune: tune without a distance and keep this state as the reference.
        if self.reference is None or forced:
            self.reference = state
            return json.dumps({"iteration": iteration, "tune": True, "distance": None, "bins": self.bins})

        if self.distance in STATISTICS_DISTANCE:
            # standardized Euclidean distance, Eq. (4.4) of the thesis
            sigma = np.array(list(self.statistics.values()), dtype=np.float64)
            distance = float(np.sqrt(np.sum(((state - self.reference) / sigma) ** 2)))
        else:
            # normalize=True: both grids scaled jointly to VolSiM's data range, as in training and in the
            # stage 1 evaluation (TransformsInference with normalize="single" in training.py)
            distance = float(self.metric.computeDistance(self.reference, state, normalize=True,
                                                         interpolate=False)[0])

        # The reference only moves when AutoPas tunes, so slow changes add up until they exceed lambda
        tune = distance > self.thresholds[self.bins]
        if tune:
            self.reference = state
        return json.dumps({"iteration": iteration, "tune": bool(tune), "distance": distance, "bins": self.bins})

def fit_statistics(run_dirs: list) -> dict:
    """
    Standard deviation sigma_k of every statistic over all logged iterations of the training runs (Eq. 4.4).
    Written once into the statistics file. Statistics that are constant over all training runs carry no information
    and would divide by zero, so they are left out.
    """
    values = {name: [] for name in dict.fromkeys(LIVEINFO_STATISTICS + DT_FEATURES)}
    for run_dir in run_dirs:
        live_info = load_live_info(find(run_dir, "liveInfoLogger"))
        for name in values:
            values[name].append(live_info[name])
    sigma = {name: float(np.std(np.concatenate(v))) for name, v in values.items()}
    constant = [name for name, s in sigma.items() if s == 0]
    if constant:
        print(f"Left out, constant over all training runs: {constant}")
    return {distance: {name: sigma[name] for name in names if sigma[name] > 0}
            for distance, names in (("LIVEINFO", LIVEINFO_STATISTICS), ("DT", DT_FEATURES))}


def replay(run_dir: str, distance: str, thresholds: str, model_file: str, interval: int):
    """
    Replays a logged run as C++ would at runtime: should_tune at every scheduled tuning phase (every interval
    iterations) with the logged density grid and LiveInfo. The interval must be a multiple of the grid logging
    interval, other iterations have no grid and are skipped.
    """
    data = np.load(os.path.join(run_dir, "density_grid.npz"))
    live_info = load_live_info(find(run_dir, "liveInfoLogger"))
    row_of_iteration = {int(iteration): row for row, iteration in enumerate(live_info["Iteration"])}
    trigger = ScenarioChangeTrigger(distance, thresholds, model_file)

    tuned = 0
    print("iteration  bins  distance  tune")
    for iteration, grid in zip(data["iterations"], data["counts"]):
        if iteration % interval != 0:
            continue
        row = row_of_iteration[int(iteration)]
        live_info_json = json.dumps({name: float(values[row]) for name, values in live_info.items()})
        answer = json.loads(trigger.should_tune(int(iteration), live_info_json, grid.ravel()))
        tuned += answer["tune"]
        shown = "-" if answer["distance"] is None else f"{answer['distance']:.4g}"
        print(f"{answer['iteration']:9d}  {answer['bins']:4d}  {shown:>8}  {'yes' if answer['tune'] else 'no'}")
    print(f"{tuned} scheduled tuning phases tune")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    replay_parser = commands.add_parser("replay", help="At which scheduled tuning phases of a logged run would "
                                                       "AutoPas tune?")
    replay_parser.add_argument("run_dir", help="Folder of one run with density_grid.npz and the LiveInfoLogger csv")
    replay_parser.add_argument("--distance", required=True,
                               choices=TRAINED_MODELS + GRID_METRICS + STATISTICS_DISTANCE)
    replay_parser.add_argument("--thresholds", required=True, help='JSON bin size -> lambda, e.g. \'{"8": 0.3}\'')
    replay_parser.add_argument("--model-file", default="", help="Model.pth or statistics file, see __init__")
    replay_parser.add_argument("--interval", type=int, default=1000, help="tuning interval of AutoPas")

    fit_parser = commands.add_parser("fit-statistics", help="Write the statistics file for LIVEINFO and DT")
    fit_parser.add_argument("run_dirs", nargs="+", help="Folders of the training runs")
    fit_parser.add_argument("--out", default="statistics.json")

    args = parser.parse_args()
    if args.command == "replay":
        replay(args.run_dir, args.distance, args.thresholds, args.model_file, args.interval)
    else:
        with open(args.out, "w") as file:
            json.dump(fit_statistics(args.run_dirs), file, indent=2)
        print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()