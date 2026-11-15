#!/usr/bin/env python3
"""Order-free search for a seed whose stream contains a published group of values.

A group of n published values `T` is "contained" in a stream if some n consecutive draws x, put in
increasing order, satisfy  sorted(T) = a + b * sorted(x)  for one pair (a, b) within 3e-9 (the
published values are rounded to 9 decimals).  Ordering is ignored, so a shuffled group is found too.
Generators tried per seed: legacy NumPy uniform and normal (np.random.RandomState, also MATLAB's
rand for the uniform stream), NumPy default_rng uniform and normal, Python random.random.

Usage: python seedscan.py <csv column> <first row> <last row> <first seed> <last seed> [--legacy-only]
       e.g. python seedscan.py Rab5 361 377 0 100000 --legacy-only   (the flag skips the three slower generators)
"""
import csv
import random
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CSV = HERE / "Life-Science-Alliance-2025-PMC12521748-10.26508--lsa.202403020-endosome-colocalization.csv"
TOL = 3e-9
N_DRAWS = 800


LEGACY_ONLY = False


def streams(seed):
    rs = np.random.RandomState(seed)
    yield "numpy_legacy uniform", rs.random_sample(N_DRAWS)
    rs = np.random.RandomState(seed)
    yield "numpy_legacy normal", rs.standard_normal(N_DRAWS)
    if LEGACY_ONLY:
        return
    g = np.random.default_rng(seed)
    yield "default_rng uniform", g.random(N_DRAWS)
    g = np.random.default_rng(seed)
    yield "default_rng normal", g.standard_normal(N_DRAWS)
    r = random.Random(seed)
    yield "python random", np.array([r.random() for _ in range(N_DRAWS)])


def scan(values, seeds):
    """Yield (seed, generator, position, a, b, max_residual) for every consecutive window that fits."""
    t = np.sort(np.asarray(values, float))
    n = len(t)
    for seed in seeds:
        for name, x in streams(seed):
            w = np.sort(np.lib.stride_tricks.sliding_window_view(x, n), axis=1)
            mx = w.mean(1, keepdims=True)
            sxx = ((w - mx) ** 2).sum(1)
            b = ((w - mx) * (t - t.mean())).sum(1) / sxx
            a = t.mean() - b * mx[:, 0]
            resid = np.abs(t[None, :] - (a[:, None] + b[:, None] * w)).max(1)
            for p in np.where(resid < TOL)[0]:
                yield seed, name, int(p), float(a[p]), float(b[p]), float(resid[p])


def column_values(column, first_row, last_row):
    with open(CSV, newline="") as f:
        return [float(r[column]) for r in csv.DictReader(f)
                if first_row <= int(r["sheet_row"]) <= last_row and r[column] != ""]


if __name__ == "__main__":
    LEGACY_ONLY = "--legacy-only" in sys.argv
    col, r0, r1, s0, s1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    vals = column_values(col, r0, r1)
    hits = list(scan(vals, range(s0, s1 + 1)))
    for h in hits:
        print("HIT", h)
    print(f"{col} rows {r0}-{r1} ({len(vals)} values), seeds {s0}-{s1}: {len(hits)} windows fit")
