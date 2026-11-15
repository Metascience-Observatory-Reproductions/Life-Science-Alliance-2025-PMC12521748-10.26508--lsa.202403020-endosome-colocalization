#!/usr/bin/env python3
"""Consistency checks on the sheet "Supplemental Figure 2" that need no generator (1-5, 8-9) or
that only use the recipe in replay.py (6-7).  Run: python checks.py"""

import csv
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy import stats

import replay
import seedscan

HERE = Path(__file__).resolve().parent
rows = list(csv.DictReader(open(replay.PUBLISHED, newline="")))
groups = replay.load()
N = replay.N
SLOTS = replay.SLOTS


def ndec(text):
    return len(text.split(".")[1]) if "." in text else 0


print("1. Printed precision per experiment (columns A:B, Rab5 and LAMP1; share of cells with >= 7 decimals)")
for cond, expt in [("WT", 1), ("WT", 2), ("WT", 3), ("KO", 4), ("KO", 5), ("KO", 6), ("AA", 4), ("AA", 5), ("AA", 6)]:
    cells = [r[c] for r in rows if r["Cond"] == cond and r["Expt"] == str(expt) for c in ("Rab5", "LAMP1")]
    longs = sum(ndec(c) >= 7 for c in cells)
    print(f"   {cond} {expt}: {len(cells)} cells, {longs} with >= 7 decimals, max {max(ndec(c) for c in cells)} decimals")

print("2. Group sizes (legend of Figure S2A, B: 'Each point represents an independent experiment ... 51 cells/condition')")
sizes = {k: len(v) for k, v in groups.items()}
print(f"   groups (cond, expt, time): {len(sizes)}; sizes: {sorted(set(sizes.values()))}; experiments per condition: "
      + ", ".join(f"{c}: {sorted({e for (cc, e, t) in sizes if cc == c})}" for c in ("WT", "KO", "AA"))
      + f"; cells per condition, time point and marker: {3 * N}")

print("3. Row order of the draws: WT 2 and KO 5 hold draws 0-3, 6-16, 4, 5 of each group; WT 3, KO 6, AA 6 hold them in order")
draws = defaultdict(list)
with open(HERE / "compare.csv", newline="") as f:
    for r in csv.DictReader(f):
        key = (r["Cond"], int(r["Expt"]), int(r["Time"]))
        draws[key].append((int(r["Rab5_draw"]), int(r["LAMP1_draw"])))
for cond, expt in [("WT", 2), ("KO", 5), ("WT", 3), ("KO", 6), ("AA", 6)]:
    kinds = set()
    for t in (0, 10, 30):
        rab = [d[0] - min(x[0] for x in draws[(cond, expt, t)]) for d in draws[(cond, expt, t)]]
        kinds.add(tuple(rab) == tuple(replay.SHEET_ORDER) and "0-3,6-16,4,5" or tuple(rab) == tuple(range(N)) and "in order" or "other")
    print(f"   {cond} {expt}: {sorted(kinds)}")
pos = sorted(d[0] for e in (("WT", 3), ("KO", 6), ("AA", 6)) for t in (0, 10, 30) for d in draws[(e[0], e[1], t)])
pos += sorted(d[1] for e in (("WT", 3), ("KO", 6), ("AA", 6)) for t in (0, 10, 30) for d in draws[(e[0], e[1], t)])
print(f"   seed-678 draws used by WT 3, KO 6, AA 6: {len(pos)} values, positions {min(pos)}-{max(pos)}, "
      f"each used once: {sorted(pos) == list(range(18 * N))}")

print("4. WT 2 = normal(mean, SD of the WT 1 group of the same marker and time): fitted mean / SD against the WT 1 values")
z = np.random.RandomState(42).standard_normal(6 * N)
for k, (var, t) in enumerate(SLOTS):
    pub = replay.column(groups, "WT", 2, t, var)
    zz = z[N * k:N * (k + 1)][replay.SHEET_ORDER]
    b, a = np.polyfit(zz, pub, 1)
    src = replay.column(groups, "WT", 1, t, var)
    print(f"   {var:5s} {t:2d} min: fitted mean {a:.9f} SD {b:.9f} | WT 1 mean {src.mean():.9f} SD (n-1) {src.std(ddof=1):.9f}"
          f" | diff {a - src.mean():+.1e} {b - src.std(ddof=1):+.1e}")

print("5. Bounds of the uniform draws against min / max of the preceding experiment (published values)")
u678 = np.random.RandomState(678).random_sample(18 * N)
u123 = np.random.RandomState(123).random_sample(6 * N)


def fitted_bounds(pub, u):
    # pub = lo + (hi - lo) * u  ->  least-squares lo, hi (unrounded draws u)
    b, a = np.polyfit(u, pub, 1)
    return a, a + b


rep = [("WT 3", ("WT", 3), ("WT", 2), u678, 0, False), ("KO 5", ("KO", 5), ("KO", 4), u123, 0, True),
       ("KO 6", ("KO", 6), ("KO", 5), u678, 6 * N, False), ("AA 6", ("AA", 6), ("AA", 5), u678, 12 * N, False)]
for label, (cond, expt), (scond, sexpt), u, off, perm in rep:
    diffs_lo, diffs_hi = [], []
    for k, (var, t) in enumerate(SLOTS):
        pub = replay.column(groups, cond, expt, t, var)
        uu = u[off + N * k:off + N * (k + 1)]
        uu = uu[replay.SHEET_ORDER] if perm else uu
        lo, hi = fitted_bounds(pub, uu)
        src = replay.column(groups, scond, sexpt, t, var)
        diffs_lo.append(lo - src.min())
        diffs_hi.append(hi - src.max())
    print(f"   {label}: fitted lo - min({scond} {sexpt}) in [{min(diffs_lo):+.1e}, {max(diffs_lo):+.1e}], "
          f"hi - max in [{min(diffs_hi):+.1e}, {max(diffs_hi):+.1e}] (6 groups)")
print("   (KO 5 against KO 4, whose values are printed to 3 decimals: the bounds are not its min / max)")

print("6. Does round(generated, 9) equal the published text exactly?")
n = same = 0
with open(HERE / "compare.csv", newline="") as f:
    for r in csv.DictReader(f):
        for var in ("Rab5", "LAMP1"):
            n += 1
            same += round(float(r[f"{var}_generated"]), 9) == float(r[f"{var}_published"])
print(f"   {same} of {n} cells equal the generated value rounded to 9 decimals")

print("7. Experiment averages per bar of Figure S2A, B (mean of the 17 cells of each experiment; bars show mean +- SD of 3 experiments)")
means = {}
for var in ("Rab5", "LAMP1"):
    for cond, exps in (("WT", (1, 2, 3)), ("KO", (4, 5, 6)), ("AA", (4, 5, 6))):
        for t in (0, 10, 30):
            means[(var, cond, t)] = [replay.column(groups, cond, e, t, var).mean() for e in exps]
src = {"3-decimal experiments (WT 1, KO 4, AA 4)": 3, "reproduced experiments (WT 2, WT 3, KO 5, KO 6, AA 6)": 5, "AA 5": 1}
print("   experiment averages from: " + ", ".join(f"{k}: {v * 6}" for k, v in src.items()) + " of 54")
for var in ("Rab5", "LAMP1"):
    for cond in ("WT", "KO", "AA"):
        cells = "; ".join(f"{t} min {np.mean(means[(var, cond, t)]):.3f} +- {np.std(means[(var, cond, t)], ddof=1):.3f}" for t in (0, 10, 30))
        print(f"   {var:5s} {cond}: {cells}")
    # balanced two-way ANOVA (condition x time) on the 3 experiment averages per bar
    y = np.array([[means[(var, c, t)] for t in (0, 10, 30)] for c in ("WT", "KO", "AA")])   # (3, 3, 3)
    gm = y.mean()
    ss_c = 9 * ((y.mean((1, 2)) - gm) ** 2).sum()
    ss_t = 9 * ((y.mean((0, 2)) - gm) ** 2).sum()
    cell = y.mean(2)
    ss_ct = 3 * ((cell - y.mean((1, 2))[:, None] - y.mean((0, 2))[None, :] + gm) ** 2).sum()
    ss_e = ((y - cell[:, :, None]) ** 2).sum()
    df_e = 18
    out = []
    for name, ss, df in (("condition", ss_c, 2), ("time", ss_t, 2), ("interaction", ss_ct, 4)):
        f_val = (ss / df) / (ss_e / df_e)
        out.append(f"{name} F({df},{df_e}) = {f_val:.2f}, p = {stats.f.sf(f_val, df, df_e):.2g}")
    print(f"   {var} two-way ANOVA on experiment averages: " + "; ".join(out))
print("   (the panels carry significance stars only; the plotted figure is not in the article PDF, so no star could be compared)")

print("8. AA 5 (rows 361-411) and the second block (columns G:K, rows 112-488): order-free seed scan, seeds 0-2000")
tests = [("AA 5 Rab5 0 min", "Rab5", 361, 377), ("AA 5 LAMP1 0 min", "LAMP1", 361, 377),
         ("block 2: Rab5.2 WT 2, 0 min", "Rab5.2", 166, 183), ("block 2: Rab11 WT 2, 0 min", "Rab11", 166, 183),
         ("block 2: Rab11 AA 4, 0 min", "Rab11", 112, 129)]
for label, column, r0, r1 in tests:
    vals = seedscan.column_values(column, r0, r1)
    hits = list(seedscan.scan(vals, range(0, 2001)))
    print(f"   {label}: {len(vals)} values, windows that fit any of 5 generators: {len(hits)}")
vals = seedscan.column_values("Rab5", 259, 275)
print(f"   positive control, KO 5 Rab5 0 min (seeds 100-130): {[(h[0], h[1], h[2]) for h in seedscan.scan(vals, range(100, 131))]}")

print("9. Short (< 7 decimals) cells inside groups that are otherwise printed to 9 decimals")
for label, cols, key in (("columns A:B", ("Rab5", "LAMP1"), ("Cond", "Expt", "Time")),
                         ("columns G:H", ("Rab5.2", "Rab11"), ("Cond.2", "Expt.2", "Time.2"))):
    for c in cols:
        grp = defaultdict(list)
        for r in rows:
            if r[c] != "":
                grp[tuple(r[k] for k in key)].append((int(r["sheet_row"]), r[c]))
        found = []
        for g, cells in grp.items():
            longs = [x for x in cells if ndec(x[1]) >= 7]
            if len(longs) > len(cells) / 2:
                found += [f"{c}{row}={v}" for row, v in cells if ndec(v) < 7]
        print(f"   {label}, {c}: {found if found else 'none'}")
