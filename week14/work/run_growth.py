"""The long runs of Tasks 3 and 4 and of the small-grain test (lecture notes §15.4–15.6), stored for the notebook.

    python run_growth.py              # every case that is missing: about an hour with 6 processes
    python run_growth.py --workers 2  # fewer processes at a time
    python run_growth.py --force      # everything again

results/<name>.json holds the records of a case; data/<name>.npz the fields of Figure 2 and the grain maps (int16) of
Figure 3. data/ is not in the repository: without it the notebook leaves out those panels.
"""
from __future__ import annotations

from pathlib import Path

from growth_runs import polycrystal_run, small_grains_run, two_phase_run
from stored_runs import StoredRuns                          # week 13

KINDS = {"two_phase": two_phase_run, "polycrystal": polycrystal_run, "small_grains": small_grains_run}

SEEDS = (1, 2, 3, 4)
TWO_PHASE = [dict(kind="two_phase", N=512, seed=s, dt=0.1, T_end=1000, keep_fields=s == 1) for s in SEEDS]
LARGE_BOX = [dict(kind="two_phase", N=1024, seed=s, dt=0.1, T_end=1000) for s in SEEDS]


def _grains(seed, dt=0.25, **more):
    return dict(kind="polycrystal", N=384, n=700, p=16, seed=seed, dt=dt, T_end=1500) | more


GRAINS = [_grains(s, keep_labels=True) for s in (1, 2)]
GREEDY = [_grains(s, colouring="greedy") for s in (1, 2)]
GRAINS_STEP = [_grains(1, dt=0.125), _grains(1, dt=0.5)]
LARGE_GRAINS = [_grains(s, N=768, n=2800) for s in (1, 2)]
SEPARATE = [_grains(s, reassign_every=5, keep_labels=s == 1) for s in (1, 2)]            # no mergers
LARGE_SEPARATE = [_grains(s, N=768, n=2800, reassign_every=5) for s in (1, 2)]
ONE_EACH = [_grains(1, N=192, n=175, p=175, T_end=1000, colouring="one each"),           # the check of these runs
            _grains(1, N=192, n=175, T_end=1000, reassign_every=5)]


def _small(n_sides, N, R0, dt=0.25, dx=1.0, **more):
    return dict(kind="small_grains", n_sides=n_sides, N=N, dx=dx, R0=R0, dt=dt) | more


SMALL = [_small(4, 96, 16), _small(4, 128, 24), _small(4, 192, 36), _small(4, 256, 48, stop=0.08),
         _small(3, 160, 16), _small(3, 240, 24), _small(3, 320, 32, stop=0.08)]
SMALL_STEP = [_small(4, 128, 24, dt=0.5), _small(4, 128, 24, dt=0.125)]
SMALL_DX = [_small(4, 192, 16, dx=0.5), _small(4, 256, 24, dx=0.5), _small(3, 320, 16, dx=0.5)]
CASES = (LARGE_SEPARATE + LARGE_GRAINS + GRAINS_STEP[:1] + ONE_EACH + SEPARATE + LARGE_BOX + GRAINS + GREEDY
         + GRAINS_STEP[1:] + TWO_PHASE + SMALL[::-1] + SMALL_STEP + SMALL_DX)


def run(kind, **params):
    return KINDS[kind](**params)


def case_name(p):
    if p["kind"] == "two_phase":
        return f"two_phase_N{p['N']}_seed{p['seed']}_dt{p['dt']:g}"
    if p["kind"] == "polycrystal":
        colours = p.get("colouring", "two rings").replace(" ", "_") + ("_reassigned" if p.get("reassign_every") else "")
        return f"grains_N{p['N']}_{colours}_seed{p['seed']}_dt{p['dt']:g}"
    return f"small_{p['n_sides']}_sides_N{p['N']}_dx{p['dx']:g}_R{p['R0']}_dt{p['dt']:g}"


RUNS = StoredRuns(Path(__file__).resolve().parent,
                  ["allen_cahn.py", "grains.py", "growth_runs.py", "../../week13/work/spectral_ch.py"],
                  case_name, run, "run_growth.py")

if __name__ == "__main__":
    RUNS.command_line(CASES, workers=6, needs_arrays=lambda p: bool(p.get("keep_fields") or p.get("keep_labels")))
