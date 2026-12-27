"""Results of the long runs (the trench filling of Task A3, about two minutes in all) kept in a JSON file, one
entry per case, written as soon as the case finishes.

A case is identified by its parameters; it is computed only when the file has no entry for those parameters or when
the code that computes it has changed (a SHA-256 of the listed source files, line endings normalised, is stored in
the file; a different hash discards every entry). An interrupted run therefore resumes with the cases that are
missing, and changing a figure never recomputes anything. Floats are written with repr, so they come back
bit for bit. force=True recomputes every case.
"""
from __future__ import annotations

import datetime
import hashlib
import json
import platform
import time
from pathlib import Path

import numpy as np


def code_hash(files) -> str:
    h = hashlib.sha256()
    for f in files:
        h.update(Path(f).read_text(encoding="utf-8").replace("\r\n", "\n").encode("utf-8"))
    return h.hexdigest()


class CaseStore:
    def __init__(self, path, code_files, force=False):
        self.path = Path(path)
        self.code = code_hash(code_files)
        self.cases = {}
        self.computed = self.loaded = 0
        if self.path.exists() and not force:
            data = json.loads(self.path.read_text(encoding="utf-8"))
            if data.get("code_sha256") == self.code:
                self.cases = data["cases"]

    def get(self, params: dict, compute) -> dict:
        """The stored result for these parameters, or compute() (a dict of floats, ints and lists) stored at once."""
        key = json.dumps(params, sort_keys=True)
        if key in self.cases:
            self.loaded += 1
            return self.cases[key]["result"]
        t0 = time.perf_counter()
        result = compute()
        self.cases[key] = dict(params=params, result=result, seconds=round(time.perf_counter() - t0, 3),
                               date=datetime.datetime.now().isoformat(timespec="seconds"),
                               python=platform.python_version(), numpy=np.__version__)
        self.computed += 1
        self._save()
        return result

    def _save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        data = dict(code_sha256=self.code, cases=self.cases)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=1), encoding="utf-8", newline="\n")
        tmp.replace(self.path)
