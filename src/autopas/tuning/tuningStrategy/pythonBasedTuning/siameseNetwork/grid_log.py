""" With this, we read the logs of the DensityGridLogger and the LiveInfoLogger of one md-flexible run.

The density grids are saved as density_grid.npz, so the next steps do not have to parse the huge csv files.

"""

import argparse
import csv
import glob
import os

import numpy as np


def find(run_dir: str, logger: str) -> str:
    """ Patho of the only AutoPas_<logger>_*.csv in run_dir"""
    files = glob.glob(os.path.join(run_dir, f"AutoPas_{logger}_*.csv"))
    if len(files) != 1:
        raise FileNotFoundError(f"Expected one AutoPas_{logger}_*.csv in {run_dir}, found {len(files)}.")
    return files[0]

def load_density_grid(path: str):
    """Iterations [T], particle counts [T, z, y, x], box_min [3] and box_max [3] from the DensityGridLogger csv.

    A row is: Date, Iteration, numBinsX/Y/Z, boxMinX/Y/Z, boxMaxX/Y/Z, numParticles, counts. In the counts, x is the
    fastest index (ThreeDimensionalMapping::threeToOneD), so reshape(nz, ny, nx) gives [z, y, x].
    """
    iterations, grids = [], []
    with open(path) as file:
        file.readline()  # header
        for line in file:
            values = line.rstrip().split(",")
            nx, ny, nz = int(values[2]), int(values[3]), int(values[4])
            counts = np.array(values[12:], dtype=np.uint16).reshape(nz, ny, nx)
            if counts.sum() != int(values[11]):
                raise ValueError(f"Iteration {values[1]}: the counts do not add up to numParticles.")
            iterations.append(int(values[1]))
            grids.append(counts)
    box_min = np.array(values[5:8], dtype=float)
    box_max = np.array(values[8:11], dtype=float)
    return np.array(iterations), np.stack(grids), box_min, box_max


def coarsen(grids: np.ndarray, bins: int) -> np.ndarray:
    """Sum counts [T, n, n, n] down to [T, bins, bins, bins]. Exact, because bins divides n (64 -> 32, 16, 8)."""
    num_grids, n = grids.shape[0], grids.shape[1]
    if n % bins != 0:
        raise ValueError(f"{bins} bins per dimension do not divide {n}.")
    f = n // bins
    return grids.reshape(num_grids, bins, f, bins, f, bins, f).sum(axis=(2, 4, 6))


def load_live_info(path: str) -> dict:
    """LiveInfoLogger csv (one row per iteration) as {column: values over the iterations}, without the Date column."""
    with open(path) as file:
        rows = list(csv.DictReader(file))
    return {key: np.array([float(row[key]) for row in rows]) for key in rows[0] if key != "Date"}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run_dir", help="Folder of one run with the AutoPas_densityGridLogger_*.csv")
    args = parser.parse_args()

    iterations, grids, box_min, box_max = load_density_grid(find(args.run_dir, "densityGridLogger"))
    out = os.path.join(args.run_dir, "density_grid.npz")
    np.savez_compressed(out, iterations=iterations, counts=grids, box_min=box_min, box_max=box_max)
    print(f"{out}: {len(iterations)} grids, iterations {iterations[0]} to {iterations[-1]}, "
          f"{grids.shape[1:]} bins, {grids[0].sum()} particles, box {box_min} to {box_max}")


if __name__ == "__main__":
    main()