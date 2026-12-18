""" Get sequences with 11 states from the density grids of md-flexible runs, follwing VolSiM (Kohl et al. 2023, Sec. 4).

We use VolSiM's method [B]: all 11 states of a sequence come from the same run, with a constant step Delta between two
consecutive states. As in method [A], an initial condition is varied (initial temperature, heating rate or quench
temperature), but between the runs to get more diverse data, not within a sequence. Delta is chosen once per scenario
by calibrating on VolSiM's difficulty r.

1. Load the density grids of all runs of the scenario (density_grid.npz from grid_log.py)
and sum them to the used bin size (bins x bins x bins, the resolution used for training).
2. For each candidate Delta (--steps, by default 1, 2, 5, 10, 20, 50, 100 logged grids, after we run again with more candidates close to
the best value), take equidistant start indices t0 in every run, the first one at the first logged grid and the last one at the latest possible start 
and between those another 8 equidistant start indices in between. From every start t0, we take 11 states t0, t0 + Delta, ... t0 + 10 Delta.

3. For every such sequnece gained from step 2, we compute VolSiM's difficulty r: the MSE of all 55 pairs (s_i, s_j), min-max normalised to [0, 1]
and its Pearson correlation with the linear distance (j - i) / 10 (Kohl et al. 2023, Section 4)

4. Print one line per candidate Delta with the mean, minimum and maximum of r, the share of sequences in VolSiM's target range 0.65 to 0.85
and the mean r per start position from early to late (averaged over the runs of the scenario, over the varied parameters).
One line will contain:
step    iterations  mean r  min r   max r   in 0.65-0.85    mean r per start position (early to late)

5. Finally we choose only one Delta per scenario: the one with the largest share in the target range of the difficulty r.
VolSiM also calibrates Delta on a small sample and uses that value for the complete data set.

"""

import argparse
import os

import numpy as np

from grid_log import coarsen

NUM_STATES = 11 # s_0, ..., s_10 (n = 10), as in VolSiM
BIN_SIZES = (8, 16, 32, 64) # bins per dimension the method can use, with 64 being the largest possible
INPUT_SIZE = 64 # network input size per dimension for every bin size
MIN_MEAN_PARTICLES_PER_BIN = 10 # mean over all bins


def load_grids(run_dir: str, bins: int):
    """Iterations [T] and grids [T, bins, bins, bins] (float32) of a run, from the density_grid.npz of grid_log.py."""
    data = np.load(os.path.join(run_dir, "density_grid.npz"))
    return data["iterations"], coarsen(data["counts"], bins).astype(np.float32)

def load_box_size(run_dir: str) -> np.ndarray:
    """Box size [3] of a run, from the density_grid.npz of grid_log.py."""
    data = np.load(os.path.join(run_dir, "density_grid.npz"))
    return data["box_max"] - data["box_min"]


def is_possible(num_particles: float, box_size: np.ndarray, interaction_length: float, bins: int) -> bool:
    """A bin size is possible for a run if
    - its bins hold at least 10 particles on average, the same rule as the particle-dependent bins in AutoPas, and
    - its smallest bin edge is at least the interaction length (cutoff + skin), the cell size of AutoPas' containers:
      finer bins mainly show structure that hardly changes the force calculation.
    The coarsest grid (8x8x8) is always possible, so that small runs still get a grid.
    At runtime the method uses the finest possible bin size, in training every possible one."""
    if bins == BIN_SIZES[0]:
        return True
    enough_particles = num_particles / bins ** 3 >= MIN_MEAN_PARTICLES_PER_BIN
    bins_not_finer_than_cells = box_size.min() / bins >= interaction_length
    return enough_particles and bins_not_finer_than_cells


def to_input_size(states: np.ndarray) -> np.ndarray:
    """Grids [..., bins, bins, bins] as network input [..., 64, 64, 64]: every bin becomes a block of
    (64 / bins) x (64 / bins) x (64 / bins) voxels holding its count. The average pooling of VolSiM's scale blocks
    (factors 2, 4, 8 in volsim/base_models.py) then gives back the 32x32x32, 16x16x16 and 8x8x8 grids exactly.
    np.repeat instead of scipy.ndimage.zoom(order=0), as zoom gives uneven blocks (8 -> 64: 5, 9, ..., 9, 5)."""
    f = INPUT_SIZE // states.shape[-1]
    return states.repeat(f, axis=-3).repeat(f, axis=-2).repeat(f, axis=-1)


def start_indices(num_grids: int, step: int, num_starts: int) -> np.ndarray:
    """Equidistant start indices from the first logged grid to the latest start that still fits 11 states."""
    last_start = num_grids - 1 - (NUM_STATES - 1) * step
    if last_start < 0:
        return np.array([], dtype=int)
    return np.unique(np.linspace(0, last_start, num_starts).round().astype(int))


def difficulty(states: np.ndarray) -> float:
    """VolSiM's difficulty r of one sequence (Kohl et al. 2023, Sec. 4): the MSE of all pairs (s_i, s_j), min-max
    normalised to [0, 1], correlated (Pearson) with the linear distances (j - i) / n. Target range: 0.65 to 0.85.
    VolSiM publishes no code for this step, so it is implemented from the paper. The MSE is the same as in
    volsim/metrics.py (skimage.metrics.mean_squared_error)."""
    n = len(states) - 1
    pairs = [(i, j) for i in range(n + 1) for j in range(i + 1, n + 1)]
    mse = np.array([np.mean((states[i] - states[j]) ** 2) for i, j in pairs])
    if mse.max() == mse.min():
        return float("nan")  # all states identical
    mse = (mse - mse.min()) / (mse.max() - mse.min())
    linear = np.array([(j - i) / n for i, j in pairs])
    return float(np.corrcoef(mse, linear)[0, 1])


def calibrate(run_dirs: list, bins: int, steps: list, num_starts: int):
    """Print r for every step (in logged grids), over equidistant start times in all runs of one scenario."""
    runs = [load_grids(run_dir, bins) for run_dir in run_dirs]
    log_interval = runs[0][0][1] - runs[0][0][0]
    print(f"{bins}x{bins}x{bins} bins, {len(runs)} runs, up to {num_starts} equidistant starts per run and step")
    print(f"{'step':>5} {'iterations':>10} {'mean r':>7} {'min r':>6} {'max r':>6} {'in 0.65-0.85':>13}   "
          f"mean r per start position (early -> late)")
    for step in steps:
        r = []  # one row per run, one column per start position
        for _, grids in runs:
            starts = start_indices(len(grids), step, num_starts)
            r.append([difficulty(grids[s:s + (NUM_STATES - 1) * step + 1:step]) for s in starts])
        if len(r[0]) == 0:
            continue  # this step is too large for the runs
        r = np.array(r)  # the runs of one scenario have the same length, so every row has the same starts
        values = r[~np.isnan(r)]
        inside = np.mean((values >= 0.65) & (values <= 0.85))
        per_start = " ".join(f"{v:5.2f}" for v in np.nanmean(r, axis=0))
        print(f"{step:5d} {step * log_interval:10d} {values.mean():7.2f} {values.min():6.2f} {values.max():6.2f} "
              f"{inside:12.0%}   {per_start}")


def write(run_dirs: list, scenario: str, bins: int, step: int, num_starts: int, interaction_length: float, out: str):
    """Save each sequence of one scenario as its own file, in the folder structure that VolSiM reads:
    <out>/<bins>x<bins>x<bins>/<scenario>/sim_<run>/density_<iteration of s_0>.npz
    Each file holds arr_0 (the 11 states, shape [11, 64, 64, 64, 1], as VolSiM expects) and
    iterations (the iteration of each state, only for us)."""
    scenario_dir = os.path.join(out, f"{bins}x{bins}x{bins}", scenario)
    for run_dir in run_dirs:
        iterations, grids = load_grids(run_dir, bins)
        num_particles, box_size = grids[0].sum(), load_box_size(run_dir)
        if not is_possible(num_particles, box_size, interaction_length, bins):
            print(f"{run_dir}: skipped, {bins}x{bins}x{bins} not possible ({num_particles / bins ** 3:.1f} particles "
                  f"per bin, smallest bin edge {box_size.min() / bins:.2f}, interaction length {interaction_length})")
            continue
        starts = start_indices(len(grids), step, num_starts)
        if len(starts) == 0:
            print(f"{run_dir}: skipped, too few grids for step {step}")
            continue
        sim_dir = os.path.join(scenario_dir, "sim_" + os.path.basename(os.path.normpath(run_dir)))
        os.makedirs(sim_dir)  # fails if the folder exists, so sequences of different steps are never mixed
        for s in starts:
            states = slice(s, s + (NUM_STATES - 1) * step + 1, step)
            np.savez_compressed(os.path.join(sim_dir, f"density_{iterations[s]:06d}.npz"),
                                arr_0=to_input_size(grids[states])[..., np.newaxis], iterations=iterations[states])
        print(f"{sim_dir}: {len(starts)} sequences, {grids[0].sum() / bins ** 3:.1f} particles per bin")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    cal = sub.add_parser("calibrate", help="Print r for several steps")
    cal.add_argument("run_dirs", nargs="+", help="Run folders of one scenario, each with a density_grid.npz")
    cal.add_argument("--bins", type=int, default=8, help="Bins per dimension (64, 32, 16 or 8)", choices=BIN_SIZES)
    cal.add_argument("--steps", type=int, nargs="+", default=[1, 2, 5, 10, 20, 50, 100],
                     help="Candidate steps between the states, in logged grids")
    cal.add_argument("--starts", type=int, default=10, help="Equidistant start times per run and step")

    wri = sub.add_parser("write", help="Write the sequences in VolSiM's data format")
    wri.add_argument("run_dirs", nargs="+", help="Run folders of one scenario, each with a density_grid.npz")
    wri.add_argument("--scenario", required=True, help="Name of the scenario, e.g. el")
    wri.add_argument("--step", type=int, required=True, help="Step between the states, in logged grids (from calibrate)")
    wri.add_argument("--bins", type=int, default=8, help="Bins per dimension (64, 32, 16 or 8)", choices=BIN_SIZES)
    wri.add_argument("--starts", type=int, default=10, help="Equidistant start times per run")
    wri.add_argument("--out", required=True, help="Data folder outside the repository, e.g. ~/thesis_data/sequences")
    wri.add_argument("--interaction-length", type=float, required=True,
                     help="cutoff + verlet-skin-radius of the scenario (top of md-flexible.out)")

    args = parser.parse_args()
    if args.command == "calibrate":
        calibrate(args.run_dirs, args.bins, args.steps, args.starts)
    elif args.command == "write":
        write(args.run_dirs, args.scenario, args.bins, args.step, args.starts, args.interaction_length, args.out)


if __name__ == "__main__":
    main()
