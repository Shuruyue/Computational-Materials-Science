"""The corners of the grains in Task 4 (lecture notes §15.6), stored for the notebook.

    python run_corners.py              # every case that is missing: about 45 minutes with 3 processes
    python run_corners.py --force      # everything again

results/corners_*.json holds the records of a case; data/corners_*.npz the values of every grain in the large boxes
(not in the repository, and the notebook does not need it).
"""
from __future__ import annotations

from pathlib import Path

from corner_motion import network_run, symmetric_run
from run_growth import LARGE_SEPARATE
from stored_runs import StoredRuns                          # week 13

KINDS = {"network": network_run, "symmetric": symmetric_run}
NETWORK = [p | dict(kind="network") for p in LARGE_SEPARATE]                     # the same runs as in run_growth.py
SYMMETRIC = [dict(kind="symmetric", n_sides=n, N=N, R0=16, dt=0.25) for n, N in ((4, 96), (3, 160))]
CASES = NETWORK + SYMMETRIC


def run(kind, **params):
    return KINDS[kind](**params)


def case_name(p):
    what = f"N{p['N']}_seed{p['seed']}" if p["kind"] == "network" else f"{p['n_sides']}_sides_N{p['N']}_R{p['R0']}"
    return f"corners_{what}_dt{p['dt']:g}"


CODE = ["allen_cahn.py", "grains.py", "growth_runs.py", "corner_motion.py", "../../week13/work/spectral_ch.py"]
RUNS = StoredRuns(Path(__file__).resolve().parent, CODE, case_name, run, "run_corners.py")

if __name__ == "__main__":
    RUNS.command_line(CASES, workers=3)
