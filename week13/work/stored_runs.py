"""Week 13: long runs computed in parallel and kept in files, so that notebooks and figures only read them.

Each case has its own results/<name>.json: parameters, records (plain numbers at full precision), run time, date and a
SHA-256 of the source files that compute it. A case is computed again only when its file is missing, its parameters
differ or that code has changed, so an interrupted batch goes on with the cases that are left. Large arrays (fields,
grain maps) go to data/<name>.npz, which is not in the repository; the run_*.py script of the week makes them again.
"""
from __future__ import annotations

import argparse
import datetime
import json
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

sys.path.append(str(Path(__file__).resolve().parents[2] / "week09" / "work"))
from case_store import code_hash                   # noqa: E402  (week 9: SHA-256 of source files)


class StoredRuns:
    """run(**params) -> (records: dict of numbers and nested lists, arrays: dict of NumPy arrays, possibly empty)."""

    def __init__(self, folder, code_files, name, run, script):
        self.folder, self.name, self.run, self.script = Path(folder), name, run, script
        self.code_files = [self.folder / f for f in code_files]

    def _json(self, params):
        return self.folder / "results" / f"{self.name(params)}.json"

    def _npz(self, params):
        return self.folder / "data" / f"{self.name(params)}.npz"

    def load(self, params):
        """The stored records, lists as arrays; raises when they are missing or out of date."""
        path = self._json(params)
        if not path.exists():
            raise FileNotFoundError(f"{path.name} is missing: run python {self.script}")
        d = json.loads(path.read_text(encoding="utf-8"))
        if d["params"] != json.loads(json.dumps(params)) or d["code_sha256"] != code_hash(self.code_files):
            raise ValueError(f"{path.name} was computed with other parameters or other code: run python {self.script}")
        records = {k: np.array(v) if isinstance(v, list) else v for k, v in d["records"].items()}
        return records | {"seconds": d["seconds"]}

    def load_arrays(self, params):
        """The large arrays of a case, or None when data/ has no file for it."""
        path = self._npz(params)
        if not path.exists():
            return None
        with np.load(path) as z:
            return {k: z[k] for k in z.files}

    def current(self, params):
        try:
            return bool(self.load(params))
        except (FileNotFoundError, ValueError):
            return False

    def compute(self, params):
        start = time.perf_counter()
        records, arrays = self.run(**params)
        seconds = round(time.perf_counter() - start, 1)
        path = self._json(params)
        path.parent.mkdir(exist_ok=True)
        if arrays:
            self._npz(params).parent.mkdir(exist_ok=True)
            np.savez_compressed(self._npz(params), **arrays)
        d = dict(params=params, code_sha256=code_hash(self.code_files), seconds=seconds,
                 python=platform.python_version(), numpy=np.__version__,
                 date=datetime.datetime.now().isoformat(timespec="seconds"), records=records)
        text = json.dumps(d, separators=(",", ":")).replace('],"', '],\n"') + "\n"
        tmp = path.with_suffix(".tmp")
        tmp.write_text(text, encoding="utf-8", newline="\n")
        tmp.replace(path)
        return path.stem, seconds

    def command_line(self, cases, workers, needs_arrays=lambda params: False):
        """The command line of a run_*.py script: computes the cases that are missing or out of date."""
        ap = argparse.ArgumentParser()
        ap.add_argument("--workers", type=int, default=workers, help="processes at a time")
        ap.add_argument("--force", action="store_true", help="compute every case again")
        args = ap.parse_args()
        todo = [p for p in cases if args.force or not self.current(p)
                or (needs_arrays(p) and self.load_arrays(p) is None)]
        print(f"{len(cases)} cases, {len(todo)} to compute", flush=True)
        with ProcessPoolExecutor(args.workers) as pool:
            for job in as_completed([pool.submit(self.compute, p) for p in todo]):
                name, seconds = job.result()
                print(f"  {name}: {seconds:.0f} s", flush=True)
