"""The shrinking circles of Task 2 (lecture notes §15.3), stored for the notebook.

    python run_circles.py              # every case that is missing: about two minutes with 8 processes (21 cases)
    python run_circles.py --force      # everything again

results/circle_*.json holds t and R(t) of a case.
"""
from __future__ import annotations

from pathlib import Path

from single_grains import shrinking_circle
from stored_runs import StoredRuns                          # week 13

RADII = (10, 20, 40, 60, 80)
STEPS = (0.5, 0.25, 0.1, 0.05, 0.02, 0.01)
SPACINGS = (1.0, 0.5, 0.25)


def _circle(R0, N, dt, every, dx=1.0, model="double well"):
    return dict(R0=R0, N=N, dt=dt, every=every, dx=dx, model=model)


WELLS = [_circle(R0, 256, 0.5, 2.0) for R0 in RADII]
TWO_PARAMETERS = [_circle(R0, 256, 0.5, 2.0, model="two order parameters") for R0 in RADII]
FINER = [_circle(20, 128, 0.5, 2.0, dx=0.5), _circle(40, 256, 0.5, 2.0, dx=0.5), _circle(60, 320, 0.5, 2.0, dx=0.5)]
BY_STEP = [_circle(20, 128, dt, 1.0) for dt in STEPS]
BY_DX = [_circle(20, round(128 / dx), 0.05, 1.0, dx=dx) for dx in SPACINGS]
CASES = BY_DX[::-1] + TWO_PARAMETERS[::-1] + FINER[::-1] + WELLS[::-1] + BY_STEP[::-1]


def run(**params):
    t, R = shrinking_circle(**params)
    return dict(t=t.tolist(), R=R.tolist()), {}


def case_name(p):
    kind = "" if p["model"] == "double well" else "_two_parameters"
    return f"circle_R{p['R0']}_N{p['N']}_dx{p['dx']:g}_dt{p['dt']:g}_every{p['every']:g}{kind}"


RUNS = StoredRuns(Path(__file__).resolve().parent, ["allen_cahn.py", "single_grains.py", "../../week13/work/spectral_ch.py"],
                  case_name, run, "run_circles.py")

if __name__ == "__main__":
    RUNS.command_line([p for i, p in enumerate(CASES) if p not in CASES[:i]], workers=8)
