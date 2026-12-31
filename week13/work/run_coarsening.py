"""The long runs of Tasks 3 and 4 (lecture notes §14.5–14.7), stored for the notebook.

    python run_coarsening.py              # every case that is missing: about 15 minutes with 6 processes
    python run_coarsening.py --workers 2  # fewer processes at a time
    python run_coarsening.py --force      # everything again

results/<name>.json holds the records and S(k) of a case; data/<name>.npz the fields c(x, y) of Figures 3 and 5
(float32, 4 MB in all). data/ is not in the repository: without it the notebook leaves out those panels.
"""
from __future__ import annotations

from pathlib import Path

from coarsening import coarsening_run
from stored_runs import StoredRuns

MAIN = [dict(N=512, c0=0.0, seed=s, dt=0.5, T_end=1e4, field_times=[50, 300, 1000, 10000] if s == 1 else [])
        for s in (1, 2, 3, 4)]
DROPLETS = [dict(N=512, c0=0.4, seed=s, dt=0.5, T_end=1e4, field_times=[10000] if s == 5 else []) for s in (5, 6, 7, 8)]
SMALL_BOX = [dict(N=256, c0=0.0, seed=s, dt=0.5, T_end=2e4) for s in range(1, 17)]
LARGE_BOX = [dict(N=512, c0=0.0, seed=s, dt=0.5, T_end=2e4) for s in (1, 2, 3, 4)]
STEP_CHECK = [dict(N=256, c0=0.0, seed=1, dt=0.25, T_end=1e4), SMALL_BOX[0], dict(N=256, c0=0.0, seed=1, dt=1.0, T_end=1e4)]
EARLY_CHECK = dict(N=256, c0=0.0, seed=1, dt=0.5, T_end=1e4, dt_early=0.025)
SENSITIVITY = dict(N=256, c0=0.0, seed=1, dt=0.5, T_end=1e4, perturbation=1e-10)
CASES = LARGE_BOX + MAIN + DROPLETS + STEP_CHECK + SMALL_BOX[1:] + [EARLY_CHECK, SENSITIVITY]


def case_name(p):
    name = f"ch_N{p['N']}_c{p['c0']:g}_seed{p['seed']}_dt{p['dt']:g}_T{p['T_end']:g}"
    if "dt_early" in p:
        name += f"_early{p['dt_early']:g}"
    if "perturbation" in p:
        name += f"_perturbed{p['perturbation']:g}"
    return name


RUNS = StoredRuns(Path(__file__).resolve().parent, ["spectral_ch.py", "structure_factor.py", "coarsening.py"],
                  case_name, coarsening_run, "run_coarsening.py")

if __name__ == "__main__":
    RUNS.command_line(CASES, workers=6, needs_arrays=lambda p: bool(p.get("field_times")))
