# Reproducing data in "Mitochondrial dysfunction alters early endosome trafficking via microtubule reorganization" with a random number generator

**Summary**

- 510 values in the source-data workbook for Figure S2 (sheet "Supplemental Figure 2", columns Rab5 and LAMP1, rows 157-360 and 412-462: experiments WT 2, WT 3, KO 5, KO 6, AA 6) equal the output of seeded NumPy generators at the 9 decimals printed.
- The recipe: WT 2 is `normal(mean, SD)` of the 3-decimal WT 1 values (seed 42); WT 3, KO 6 and AA 6 are `uniform(min, max)` of the preceding experiment's values, from one seed-678 stream; KO 5 is `uniform`, seed 123.
- The legend of Figure S2 describes the values as Pearson’s coefficients: "Each point represents an independent experiment, with small points representing individual cells (51 cells/condition)". Nothing in the article says they were generated or simulated.
- Not reproduced: experiments WT 1, KO 4, AA 4 (3 decimals), AA 5, and the second block of the sheet (columns G:K); see "Not explained".

## Paper

Anjali Vishwakarma, Lilia Chihki, Kiran Todkar, Mathieu Ouellet, Marc Germain. "Mitochondrial dysfunction alters early endosome trafficking via microtubule reorganization". *Life Science Alliance* 9(1): e202403020 (2025).
DOI: <https://doi.org/10.26508/lsa.202403020>. Europe PMC: <https://europepmc.org/article/PMC/PMC12521748>.

## Dataset

Supplementary source-data workbook `LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx` (PMC Open Access), sheet "Supplemental Figure 2". The `.csv` named like this repository transcribes the whole sheet (rows 4-488, sheet row first; `.2` marks the second block, columns G:K).

- Columns A:E (`Rab5`, `LAMP1`, `Time`, `Cond`, `Expt`; header "Supplemental Figure 2A, B") hold one value per cell. Each experiment has 6 groups of 17 cells (Rab5 at 0, 10, 30 min, then LAMP1 at 0, 10, 30 min); WT has experiments 1-3, KO and AA 4-6.
- Columns G:K (`Rab5.2`, `Rab11`, ...; header also "Supplemental Figure 2A, B", presumably panels C, D) hold groups of 18 cells.

What the paper says. Legend of Figure S2: "(A, B) Dextran trafficking in OPA1 KO MEFs and AA-treated WT MEFs. (A, B) Cells were pulsed with dextran for 5 min, then chased for the indicated times, and Pearson’s coefficients were calculated between dextran and Rab5 (A) or LAMP1 (B) from the same images as in Fig 2. Each point represents an independent experiment, with small points representing individual cells (51 cells/condition). Bars show the average ± SD for three experiments per condition." (C, D) is the same for transferrin with "54 cells/condition". Data Availability: "All data that support the conclusions of this work are available within the article and supplemental files."

## Finding

```python
import numpy as np
ORDER = [0,1,2,3,6,7,8,9,10,11,12,13,14,15,16,4,5]        # WT 2 and KO 5: sheet row i holds draw ORDER[i]
# k = 0..5: the 6 groups of each experiment
z = np.random.RandomState(42).standard_normal(102)
WT2[k] = WT1[k].mean() + WT1[k].std(ddof=1) * z[17*k:17*k+17][ORDER]
u = np.random.RandomState(678).random_sample(306)
WT3[k] = WT2[k].min() + (WT2[k].max() - WT2[k].min()) * u[17*k:17*k+17]
KO6[k] = lo + (hi - lo) * u[102+17*k:119+17*k]    # lo, hi = min, max of KO 5 group k
AA6[k] = lo + (hi - lo) * u[204+17*k:221+17*k]    # lo, hi = min, max of AA 5 group k
KO5[k] = lo + (hi - lo) * np.random.RandomState(123).random_sample(102)[17*k:17*k+17][ORDER]
```

- **WT 2** (rows 157-207): normal draws around the mean and SD of the 3-decimal WT 1 group of the same marker and time; no fitted constant.
- **WT 3** (rows 208-258): uniform between the smallest and largest unrounded WT 2 value of the group; no fitted constant.
- **KO 5** (rows 259-309), **KO 6** (rows 310-360), **AA 6** (rows 412-462): uniform on a range (lo, hi) per group. For KO 6 and AA 6 the range equals the min and max of the preceding experiment (KO 5, AA 5), to within 1e-9 (the sheet's rounding). KO 5's range is not the min and max of KO 4 (check 5).
- **Stream positions.** Seed 678 is one stream: WT 3 uses draws 0-101, KO 6 draws 102-203, AA 6 draws 204-305, in sheet order. Seed 42 draws 0-101 for WT 2 and seed 123 draws 0-101 for KO 5. The three seeds and two distributions apply to different cells.

Run: `python replay.py` prints, last line:
`510 of 510 published cells reproduced to 9 decimals (WT 2, WT 3, KO 5, KO 6, AA 6; Rab5 and LAMP1)`

## Published vs generated values

Both rounded as printed (9 decimals). First and last row of each experiment; all 510 cells are in `compare.csv`, with exact generated values and differences.

<table>
<tr><th rowspan="2">sheet row</th><th rowspan="2">Cond, Expt, Time (min)</th><th colspan="2">Rab5</th><th colspan="2">LAMP1</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>157</td><td>WT 2, 0</td><td>0.363700379</td><td>0.363700379</td><td>0.282568147</td><td>0.282568147</td></tr>
<tr><td>207</td><td>WT 2, 30</td><td>0.335162926</td><td>0.335162926</td><td>0.614032032</td><td>0.614032032</td></tr>
<tr><td colspan="6">…</td></tr>
<tr><td>208</td><td>WT 3, 0</td><td>0.326914681</td><td>0.326914681</td><td>0.286559436</td><td>0.286559436</td></tr>
<tr><td>258</td><td>WT 3, 30</td><td>0.412559502</td><td>0.412559502</td><td>0.43877673</td><td>0.438776730</td></tr>
<tr><td colspan="6">…</td></tr>
<tr><td>259</td><td>KO 5, 0</td><td>0.345386435</td><td>0.345386435</td><td>0.398616342</td><td>0.398616342</td></tr>
<tr><td>309</td><td>KO 5, 30</td><td>0.238009897</td><td>0.238009897</td><td>0.409539344</td><td>0.409539344</td></tr>
<tr><td colspan="6">…</td></tr>
<tr><td>310</td><td>KO 6, 0</td><td>0.297379439</td><td>0.297379439</td><td>0.25497805</td><td>0.254978050</td></tr>
<tr><td>360</td><td>KO 6, 30</td><td>0.218294287</td><td>0.218294287</td><td>0.453241821</td><td>0.453241821</td></tr>
<tr><td colspan="6">…</td></tr>
<tr><td>412</td><td>AA 6, 0</td><td>0.379676704</td><td>0.379676704</td><td>0.297272622</td><td>0.297272622</td></tr>
<tr><td>462</td><td>AA 6, 30</td><td>0.19508114</td><td>0.195081140</td><td>0.239531825</td><td>0.239531825</td></tr>
</table>

## Supporting observations (`python checks.py`)

1. **Printed precision.** WT 1, KO 4 and AA 4 (306 cells in columns A:B) have at most 3 decimals. WT 2, WT 3, KO 5, KO 6, AA 5 and AA 6 (612 cells) are printed to 9 decimals; 611 of them have at least 7 decimals (the exception, `LAMP1` row 257, is 0.503641, reproduced as 0.503641000).
2. **Group sizes.** All 27 groups have 17 cells; three experiments per condition give 51 cells per condition, time point and marker, the legend's "51 cells/condition".
3. **WT 2 parameters.** The mean and SD fitted to WT 2 equal the mean and SD (n-1) of the WT 1 group of the same marker and time, to 1.7e-10 or less, in all 6 groups.
4. **Uniform ranges.** The fitted lo and hi of WT 3, KO 6 and AA 6 equal the min and max of WT 2, KO 5 and AA 5 to within 8e-10 (the sheet's rounding). AA 6's range is the AA 5 range even though the AA 5 cells are not reproduced.
5. **KO 5.** The fitted range is not that of KO 4: lo differs by up to 1.9e-2 and hi by up to 4.0e-2.
6. **Draw order.** WT 2 and KO 5 hold the draws of each group in the order 0-3, 6-16, 4, 5; WT 3, KO 6 and AA 6 hold them in order. The 306 seed-678 draws are each used once (positions 0-305).
7. **Rounding.** `round(generated, 9)` equals the published number in 510 of 510 cells.
8. **Experiment averages.** Of the 54 experiment averages behind the bars of Figure S2A, B (3 conditions x 3 times x 2 markers x 3 experiments), 18 come from 3-decimal experiments, 30 from reproduced experiments and 6 from AA 5. A two-way ANOVA (condition x time) on them gives, for LAMP1, condition p = 1.2e-10 and time p = 9.7e-12. The figure is not in the article PDF, so no star was compared.

## Technical notes

- `np.random.RandomState(seed)` is the legacy MT19937 generator seeded with `init_genrand(seed)`. Its `standard_normal` uses the legacy polar method, which MATLAB's `randn` and R's `rnorm` do not follow, so the WT 2 recipe is NumPy's. The Methods say "Data analysis and statistical procedures were conducted using R"; R's `set.seed` does not give these streams, so no R or MATLAB replay is provided.
- The screen's kit ("Generator details", below) lists 30 blocks of 11 or 17 contiguous draws, 435 values, with constants fitted per block: 403 reproduce at the printed precision and some blocks miss a few cells by one unit of the last digit. `replay.py` derives WT 2 and WT 3 without constants and uses better constants for the rest, so all 17 cells of every group reproduce (510), once the draws of WT 2 and KO 5 are used in the order 0-3, 6-16, 4, 5.
- `replay.py` accepts a difference of at most 5e-10 (9 decimals printed). The (lo, hi) constants of KO 5, KO 6 and AA 6 are the roundest with at most 10 decimals that reproduce all 17 cells of a group; nearby constants also do.

## Not explained

- **AA 5** (rows 361-411, 102 cells, 9 decimals) is not reproduced. `screen/seedscan_AA5_Rab5_0min.txt` scans seeds 0-200,000 (legacy NumPy uniform and normal) for its first group and finds no fit; `checks.py` check 8 scans seeds 0-2,000 with five generators. AA 6 uses AA 5's range, but how AA 5 was made is unknown.
- **KO 5's range** (lo, hi per group) matches no group in the sheet; it is not KO 4's min and max. Why WT 2 and KO 5 (not the others) hold draws 4 and 5 at the end of each group is also unknown.
- **Second block** (columns G:K, Figure S2C, D, groups of 18 cells, "54 cells/condition"). `Rab5.2` is printed to 9 decimals from experiment 2 on and `Rab11` from AA 4 on, with five 3-decimal cells inside the long groups (`Rab11` rows 154, 168, 169, 185, 187). No window fits in the same scans (`checks.py` check 8; `screen/seedscan_block2_Rab5_WT2_0min.txt`). These cells are not claimed.
- **Experiments WT 1, KO 4, AA 4** (3 decimals). The screen reported nothing for them and nothing in the sheet shows how they arose; WT 1 supplies the parameters of WT 2.

## Open checks

- Compare the plotted Figure S2 with the experiment averages (check 8) and its stars with the ANOVA.
- Look for raw images or analysis files behind experiments 2, 3, 5, 6 and AA 5; find the generator of AA 5 and the second block, if any.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access supplementary-spreadsheet screen, 2026-11-13).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.

This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(123)`, then `0.2002256034 + 0.2084239116 * np.random.random_sample(17)` | `rng(123)`, then `0.2002256034 + 0.2084239116 * rand(17, 1)` | 6–16 | 11 of 11 |
| F1B2 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(123)`, then `0.14047053158813358 + 0.22974337477815915 * np.random.random_sample(34)` | `rng(123)`, then `0.14047053158813358 + 0.22974337477815915 * rand(34, 1)` | 23–33 | 5 of 10 |
| F1B3 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(123)`, then `0.1310871997 + 0.2130627408 * np.random.random_sample(51)` | `rng(123)`, then `0.1310871997 + 0.2130627408 * rand(51, 1)` | 40–50 | 11 of 11 |
| F1B4 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(123)`, then `0.2023124718 + 0.2375580024 * np.random.random_sample(68)` | `rng(123)`, then `0.2023124718 + 0.2375580024 * rand(68, 1)` | 57–67 | 11 of 11 |
| F1B5 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(123)`, then `0.2589414352 + 0.1998423003 * np.random.random_sample(85)` | `rng(123)`, then `0.2589414352 + 0.1998423003 * rand(85, 1)` | 74–84 | 11 of 11 |
| F1B6 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(123)`, then `0.2732063706 + 0.1933913972 * np.random.random_sample(102)` | `rng(123)`, then `0.2732063706 + 0.1933913972 * rand(102, 1)` | 91–101 | 11 of 11 |
| F2B1 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(42)`, then `np.random.normal(0.3325882354, 0.0626359112, 17)` | — | 6–16 | 11 of 11 |
| F2B2 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(42)`, then `np.random.normal(0.3112941177, 0.093312489, 34)` | — | 23–33 | 11 of 11 |
| F2B3 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(42)`, then `np.random.normal(0.31400000034010567, 0.10750174322091556, 51)` | — | 40–50 | 7 of 11 |
| F2B4 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(42)`, then `np.random.normal(0.3046470588240192, 0.05733557001143421, 68)` | — | 57–67 | 8 of 11 |
| F2B5 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(42)`, then `np.random.normal(0.4701764705, 0.12734561, 85)` | — | 74–84 | 11 of 11 |
| F2B6 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(42)`, then `np.random.normal(0.6030000001, 0.113641432, 102)` | — | 91–101 | 11 of 11 |
| F3B1 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.2127481837 + 0.2187554853 * np.random.random_sample(17)` | `rng(678)`, then `0.2127481837 + 0.2187554853 * rand(17, 1)` | 0–16 | 17 of 17 |
| F3B2 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.17834731885113125 + 0.3057874867211575 * np.random.random_sample(34)` | `rng(678)`, then `0.17834731885113125 + 0.3057874867211575 * rand(34, 1)` | 17–33 | 13 of 17 |
| F3B3 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.103332044 + 0.324310439 * np.random.random_sample(51)` | `rng(678)`, then `0.103332044 + 0.324310439 * rand(51, 1)` | 34–50 | 17 of 17 |
| F3B4 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.212663904 + 0.19197641 * np.random.random_sample(119)` | `rng(678)`, then `0.212663904 + 0.19197641 * rand(119, 1)` | 102–118 | 17 of 17 |
| F3B5 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.1616310334 + 0.1739908242 * np.random.random_sample(136)` | `rng(678)`, then `0.1616310334 + 0.1739908242 * rand(136, 1)` | 119–135 | 17 of 17 |
| F3B6 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.15572117119888573 + 0.18535209721078352 * np.random.random_sample(153)` | `rng(678)`, then `0.15572117119888573 + 0.18535209721078352 * rand(153, 1)` | 136–152 | 11 of 16 |
| F3B7 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.1152912584 + 0.271790506 * np.random.random_sample(221)` | `rng(678)`, then `0.1152912584 + 0.271790506 * rand(221, 1)` | 204–220 | 17 of 17 |
| F3B8 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.1041193952 + 0.2310183293 * np.random.random_sample(238)` | `rng(678)`, then `0.1041193952 + 0.2310183293 * rand(238, 1)` | 221–237 | 17 of 17 |
| F3B9 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'Supplemental Fig | `np.random.seed(678)`, then `0.0988720459 + 0.1842673586 * np.random.random_sample(255)` | `rng(678)`, then `0.0988720459 + 0.1842673586 * rand(255, 1)` | 238–254 | 17 of 17 |
| F3B10 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.23606187018708072 + 0.14634598449424085 * np.random.random_sample(68)` | `rng(678)`, then `0.23606187018708072 + 0.14634598449424085 * rand(68, 1)` | 51–67 | 12 of 17 |
| F3B11 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.1365634315873712 + 0.5328635410469728 * np.random.random_sample(85)` | `rng(678)`, then `0.1365634315873712 + 0.5328635410469728 * rand(85, 1)` | 68–84 | 10 of 16 |
| F3B12 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.4366840659 + 0.2763941375 * np.random.random_sample(102)` | `rng(678)`, then `0.4366840659 + 0.2763941375 * rand(102, 1)` | 85–101 | 17 of 17 |
| F3B13 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.2220761073 + 0.1882081429 * np.random.random_sample(170)` | `rng(678)`, then `0.2220761073 + 0.1882081429 * rand(170, 1)` | 153–169 | 17 of 17 |
| F3B14 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.262164733 + 0.1816573067 * np.random.random_sample(187)` | `rng(678)`, then `0.262164733 + 0.1816573067 * rand(187, 1)` | 170–186 | 17 of 17 |
| F3B15 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.2816365849 + 0.1840635529 * np.random.random_sample(204)` | `rng(678)`, then `0.2816365849 + 0.1840635529 * rand(204, 1)` | 187–203 | 17 of 17 |
| F3B16 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.1102107554 + 0.3062509761 * np.random.random_sample(272)` | `rng(678)`, then `0.1102107554 + 0.3062509761 * rand(272, 1)` | 255–271 | 17 of 17 |
| F3B17 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.2320624891 + 0.2124547652 * np.random.random_sample(289)` | `rng(678)`, then `0.2320624891 + 0.2124547652 * rand(289, 1)` | 272–288 | 17 of 17 |
| F3B18 | LSA-2024-03020_SdataF1.1_F2_F3_F4_F5_F6_FS2_FS3_FS4_FS5.xlsx [Supplemental Figure 2], column 'LAMP1' | `np.random.seed(678)`, then `0.195684047 + 0.328392632 * np.random.random_sample(306)` | `rng(678)`, then `0.195684047 + 0.328392632 * rand(306, 1)` | 289–305 | 17 of 17 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
- **Normal draws** count standard-normal values (NumPy's legacy polar method, generated in pairs).
- **MATLAB.** `rng(seed); rand` gives the same stream as NumPy's `RandomState(seed).random_sample`;
  `rng('default')` is seed 5489. `replay.m` runs in MATLAB and in GNU Octave (Octave loads the
  MT19937 state file).
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `Life-Science-Alliance-2025-PMC12521748-10.26508--lsa.202403020-endosome-colocalization.csv` | the whole sheet "Supplemental Figure 2" (rows 4-488), transcribed |
| `replay.py` | regenerates the 510 values with NumPy and compares them; writes `compare.csv` |
| `compare.csv` | published, generated (exact) and difference for every reproduced cell |
| `checks.py` | the supporting observations above |
| `seedscan.py` | order-free seed search used for AA 5 and the second block |
| `screen/` | saved output of the seed scans |
| `requirements.txt` | `numpy`, `scipy` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.m` (MATLAB/Octave), and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python seedscan.py Rab5 361 377 0 2000 --legacy-only
cd rngdetect_replay_kit && python replay.py && octave --no-gui --quiet replay.m
```

**Funding stated** (Acknowledgements). "This work was supported by grants from the Natural Sciences and Engineering Research Council of Canada and the Fondation de l’UQTR. K Todkar was a recipient of a Queen Elizabeth II Diamond Jubilee scholarship and a Fonds du Québec-Santé scholarship. L Chihki was a recipient of Fonds du Québec-Santé scholarships."

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.
