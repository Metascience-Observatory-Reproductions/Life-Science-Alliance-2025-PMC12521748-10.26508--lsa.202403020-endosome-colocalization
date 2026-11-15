#!/usr/bin/env python3
"""Regenerate the Rab5 / LAMP1 values of experiments WT 2, WT 3, KO 5, KO 6 and AA 6 in the sheet
"Supplemental Figure 2" (columns A and B) of the source-data workbook of Vishwakarma et al.,
Life Science Alliance (2025), and compare them with the published numbers.

NumPy only (legacy np.random.RandomState).  Writes compare.csv and exits non-zero unless every
cell it reports as reproduced equals the published value at the printed precision (9 decimals,
that is within 5e-10).

Layout of the sheet (columns A:E): every experiment holds 6 groups of 17 cells, in this order:
Rab5 at 0, 10, 30 min, then LAMP1 at 0, 10, 30 min (one 17-row block per time point, so a
row carries one Rab5 and one LAMP1 value).  Experiments 1 (WT), 4 (KO) and 4 (AA) are printed to
3 decimals; experiments WT 2, WT 3, KO 5, KO 6, AA 5 and AA 6 to 9 decimals.

Recipe reproduced here (the stream is drawn in the order of the 6 groups above):
  WT 2  seed 42   standard_normal(102):  mean(WT 1 group) + sd(WT 1 group, ddof=1) * z
  WT 3  seed 678  random_sample(306)[0:102]:   min(WT 2 group) + (max - min) * u
  KO 5  seed 123  random_sample(102):    lo + (hi - lo) * u        (lo, hi: constants below)
  KO 6  seed 678  random_sample(306)[102:204]: lo + (hi - lo) * u  (lo, hi: constants below)
  AA 6  seed 678  random_sample(306)[204:306]: lo + (hi - lo) * u  (lo, hi: constants below)
For WT 2 and KO 5 the draws of a group appear in the sheet in the order 0-3, 6-16, 4, 5.
The AA 5 experiment is not reproduced (see README).
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PUBLISHED = HERE / "Life-Science-Alliance-2025-PMC12521748-10.26508--lsa.202403020-endosome-colocalization.csv"
TOL = 5e-10 + 1e-12          # half the printed step (9 decimals)
N = 17                        # cells per group
SLOTS = [("Rab5", 0), ("Rab5", 10), ("Rab5", 30), ("LAMP1", 0), ("LAMP1", 10), ("LAMP1", 30)]
SHEET_ORDER = [0, 1, 2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 4, 5]   # sheet row i holds draw SHEET_ORDER[i]
IDENTITY = list(range(N))

# (lo, hi) of the uniform draw, one pair per group in SLOTS order.  Each pair is the roundest
# one (<= 10 decimals) that reproduces all 17 cells of the group; checks.py compares them with
# the min / max of the preceding experiment.
KO5_BOUNDS = [(0.2002256035, 0.408649515), (0.1404705341, 0.3702139047), (0.1310871997, 0.3441499403),
              (0.202312472, 0.4398704741), (0.2589414352, 0.4587837355), (0.2732063706, 0.4665977677)]
KO6_BOUNDS = [(0.212663904, 0.404640314), (0.1616310334, 0.3356218576), (0.1557211717, 0.3410732687),
              (0.2220761075, 0.4102842502), (0.2621647329, 0.4438220398), (0.2816365849, 0.4657001378)]
AA6_BOUNDS = [(0.1152912585, 0.3870817644), (0.104119395, 0.3351377245), (0.0988720459, 0.2831394042),
              (0.1102107554, 0.4164617315), (0.2320624892, 0.4445172542), (0.195684047, 0.524076679)]


def load():
    """published[(cond, expt, time)] = list of (sheet_row, rab5, lamp1) in sheet order."""
    groups = {}
    with open(PUBLISHED, newline="") as f:
        for r in csv.DictReader(f):
            if r["Cond"] == "":
                continue
            key = (r["Cond"], int(r["Expt"]), int(r["Time"]))
            groups.setdefault(key, []).append(
                (int(r["sheet_row"]), float(r["Rab5"]), float(r["LAMP1"])))
    return groups


def column(groups, cond, expt, time, var):
    j = 1 if var == "Rab5" else 2
    return np.array([row[j] for row in groups[(cond, expt, time)]])


def generate(groups):
    """Return {(cond, expt): [(var, time, draws, generated_in_sheet_order)]} for the reproduced experiments."""
    out = {}
    # WT 2: normal draws around the mean and SD of the WT 1 group
    z = np.random.RandomState(42).standard_normal(6 * N)
    wt2 = []
    for k, (var, t) in enumerate(SLOTS):
        src = column(groups, "WT", 1, t, var)
        gen = src.mean() + src.std(ddof=1) * z[N * k:N * (k + 1)]
        wt2.append(gen)
        out.setdefault(("WT", 2), []).append(
            (var, t, [N * k + j for j in SHEET_ORDER], gen[SHEET_ORDER]))
    # WT 3: uniform between the smallest and largest (unrounded) WT 2 value of the same group
    u678 = np.random.RandomState(678).random_sample(18 * N)
    for k, (var, t) in enumerate(SLOTS):
        lo, hi = wt2[k].min(), wt2[k].max()
        gen = lo + (hi - lo) * u678[N * k:N * (k + 1)]
        out.setdefault(("WT", 3), []).append((var, t, [N * k + j for j in IDENTITY], gen))
    # KO 5: seed 123, uniform on constant bounds, sheet order 0-3, 6-16, 4, 5
    u123 = np.random.RandomState(123).random_sample(6 * N)
    for k, (var, t) in enumerate(SLOTS):
        lo, hi = KO5_BOUNDS[k]
        gen = lo + (hi - lo) * u123[N * k:N * (k + 1)]
        out.setdefault(("KO", 5), []).append(
            (var, t, [N * k + j for j in SHEET_ORDER], gen[SHEET_ORDER]))
    # KO 6 and AA 6: the same seed-678 stream, continuing after WT 3 (positions 102-203, 204-305)
    for (cond, expt, offset, bounds) in (("KO", 6, 6 * N, KO6_BOUNDS), ("AA", 6, 12 * N, AA6_BOUNDS)):
        for k, (var, t) in enumerate(SLOTS):
            lo, hi = bounds[k]
            p = offset + N * k
            gen = lo + (hi - lo) * u678[p:p + N]
            out.setdefault((cond, expt), []).append((var, t, [p + j for j in IDENTITY], gen))
    return out


def main():
    groups = load()
    generated = generate(groups)
    rows = []          # compare.csv rows keyed by sheet row
    total = ok = 0
    print("experiment | seed / distribution | cells reproduced")
    for (cond, expt), items in generated.items():
        n_ok = n = 0
        for var, t, draws, gen in items:
            pub_rows = groups[(cond, expt, t)]
            assert len(pub_rows) == N and len(gen) == N
            for i, (sheet_row, rab5, lamp1) in enumerate(pub_rows):
                pub = rab5 if var == "Rab5" else lamp1
                d = pub - gen[i]
                n += 1
                n_ok += abs(d) <= TOL
                rows.append((sheet_row, cond, expt, t, var, draws[i], pub, gen[i], d))
        total += n
        ok += n_ok
        kind = {("WT", 2): "42 / normal(mean, sd of WT 1)", ("WT", 3): "678 / uniform(min, max of WT 2)",
                ("KO", 5): "123 / uniform(lo, hi)", ("KO", 6): "678 / uniform(lo, hi)",
                ("AA", 6): "678 / uniform(lo, hi)"}[(cond, expt)]
        print(f"{cond} {expt} | {kind} | {n_ok} of {n}")

    # compare.csv: one row per sheet row, a triplet per column
    by_row = {}
    for sheet_row, cond, expt, t, var, draw, pub, gen, d in rows:
        rec = by_row.setdefault(sheet_row, {"sheet_row": sheet_row, "Cond": cond, "Expt": expt, "Time": t})
        rec[var] = (draw, pub, gen, d)

    def fmt(d):
        return "0" if d == 0 else f"{d:.2e}"

    with open(HERE / "compare.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["sheet_row", "Cond", "Expt", "Time", "Rab5_draw", "Rab5_published", "Rab5_generated",
                    "Rab5_diff", "LAMP1_draw", "LAMP1_published", "LAMP1_generated", "LAMP1_diff"])
        for sheet_row in sorted(by_row):
            rec = by_row[sheet_row]
            line = [rec["sheet_row"], rec["Cond"], rec["Expt"], rec["Time"]]
            for var in ("Rab5", "LAMP1"):
                draw, pub, gen, d = rec[var]
                line += [draw, repr(pub), repr(float(gen)), fmt(d)]
            w.writerow(line)

    print(f"{ok} of {total} published cells reproduced to 9 decimals (WT 2, WT 3, KO 5, KO 6, AA 6; Rab5 and LAMP1)")
    return 0 if ok == total else 1


if __name__ == "__main__":
    sys.exit(main())
