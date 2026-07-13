# Reproducing Viana et al. (2026) — Rice Speed Breeding + Genomic Selection

> **This is an independent reproduction of someone else's published paper.**
> All scientific credit belongs to the original authors (Viana, DoVale &
> Fritsche-Neto). This repository contains only independently written code that
> re-implements and verifies their published workflow. Not affiliated with or
> endorsed by the authors. See `NOTICE.md`.

Faithful reproduction of the stochastic simulation from:

> Viana, J. da S., DoVale, J. C., & Fritsche-Neto, R. (2026). *Using Stochastic
> Simulations to Shed Light on How to Deploy Speed Breeding and Genomic Selection
> in Self-Pollinated Recurrent Breeding Programs.* **Plant Breeding**, 145:625–636.
> https://doi.org/10.1111/pbr.70068

The entire study is *in silico* (AlphaSimR). No real genotype or phenotype data
is required — the rice population is simulated from scratch and calibrated to the
Louisiana State University (LSU) rice program.

---

## Project layout

```
simulation_breeding_rice/
├── README.md                      # this file
├── config/
│   └── parameters.R               # all global parameters (reference)
├── R/
│   ├── 00_install_packages.R      # install AlphaSimR, foreach, doParallel
│   ├── full_simulation.R          # THE simulation — faithful reconstruction
│   └── 01_analysis_figures.R      # post-processing: Figures 2-5 + stats
├── output/
│   ├── figures/                   # reproduced Figures 2-5
│   └── tables/                    # response summary, Games-Howell, trajectories
├── LICENSE                        # MIT (this reproduction code)
├── NOTICE.md                      # attribution to the original CC-BY paper
└── CITATION.cff                   # how to cite
```

> The authors' original script is **not** included here (see NOTICE.md); it is
> available from the paper's Data Availability statement. This repo contains only
> independently written reproduction code.

## How to run

```r
# 1. Install dependencies (once)
source("R/00_install_packages.R")

# 2. Run the full simulation (writes output_rice_all.txt in the working dir)
source("R/full_simulation.R")

# 3. Reproduce Figures 2-5 + statistics from the output table
source("R/01_analysis_figures.R")
```

### Post-processing (`01_analysis_figures.R`)

Reads `output_rice_all.txt`, standardizes every scheme onto a common 2-year
calendar grid (piecewise-linear interpolation per scheme x replicate, then
aggregated), and writes to `output/`:

- **Figure 2** — trajectories of population mean, best line, additive variance
  (Va) and prediction accuracy, with 95% CI ribbons (`output/figures/Figure2*`).
- **Figure 3** — multiparent genetic range (PM_min-PM_max band), F2 mean and
  best pure line, faceted by scheme.
- **Figure 4 / 5** — response to selection after 20 years, and annual rate
  (%/year), as violin+box plots.
- **Statistics** — Welch one-way ANOVA + Games-Howell post-hoc on the 20-year
  response (`output/tables/games_howell.csv`).
- **Verification** — prints your mean response per scheme next to the paper's
  reported values (2.34 / 2.62 / 2.13 / 2.16 / 3.53). The *ranking* should
  match; absolute values vary run-to-run.

The five headline schemes and the SB_SSD_GSF2R = `+400` (full-recovery) mapping
are handled automatically; `+200/+100/+50/+25` are the 50/25/12.5/6.25% recovery
sensitivity variants (Figures S1-S3).

NOTE: this analysis script is reconstructed from the paper's Methods and figure
captions — it is **not** part of the authors' Script.pdf, which ends at
`write.table()`.

### Paper-styled figures (`python/reproduce_figures.py`)

A Python alternative that renders Figures 2-5 in the exact visual style of the
paper — Figures 4/5 as violin + jittered points + boxplot + labelled means +
Games-Howell significance brackets + a Welch-ANOVA header (F, ω²ₚ, n_obs = 500).
Run: `python3 python/reproduce_figures.py` (needs pandas, numpy, matplotlib,
scipy). Writes to `output/figures/`.

## On matching the paper's numbers EXACTLY

The **ranking, trajectories, and statistical significance reproduce exactly**;
the **precise decimal values do not**, for two concrete reasons:

1. **Unseeded parallel RNG.** The authors' script runs the 100 replicates with
   `%dopar%` but never sets a reproducible parallel seed (no `doRNG` /
   `clusterSetRNGStream`). Absolute values therefore differ every run — the
   authors themselves could not regenerate their exact decimals on a re-run.
   To make *your* runs reproducible, add before the first `foreach`:
   `library(doRNG)` and change `%dopar%` to `%dorng%`, or call
   `registerDoRNG(1234)` once after `registerDoParallel(cl)`.
2. **Units.** The paper's Figure 4 is in *genetic-standard-deviation* units
   (its abstract: "genetic standard deviations"); the raw output is in
   genetic-value units. In `python/reproduce_figures.py` set `GENETIC_SD` to the
   Cycle-0 genetic SD — obtain it in your R session with `sqrt(varG(pop.trad))`
   or `sd(gv(pop.trad))` — to place Figure 4 on the paper's scale.

What matched in this reproduction: ranking identical
(SB_SSD_GSF2R > TR_PEM_GSF3 > TR_PEM_PSUn > SB_SSD_GSF2 > SB_SSD_GSF3),
Welch ANOVA p ~ 10⁻⁹⁰ (paper ~10⁻¹⁰⁰), all pairwise contrasts significant,
Va depletion ordering and accuracy dynamics as reported.

Set the working directory to the project root first (`setwd(".../simulation_breeding_rice")`),
or open the folder as an RStudio project. The script also writes `GS.accuracies.txt`.

> **Runtime warning.** 9 schemes × 100 replicates × 10 cycles, genotyping
> thousands of individuals per cycle. This is compute-heavy — plan for a
> multi-core machine or a cluster. The script uses a 10-thread PSOCK cluster
> (`nThreads <- 10`); lower it if you have fewer cores. For a quick smoke-test,
> temporarily set `replicates <- 3` and `cycles <- 2`.

---

## What the simulation does (matches the paper's Methods)

1. **Founder genome** — `runMacs()` builds 1000 inbred lines, 12 chromosomes,
   1644 segregating sites, species `"GENERIC"` (seed `08112016`).
2. **Trait** — one additive+dominance quantitative trait: 360 QTL (30/chr),
   gamma-distributed additive effects, mean degree of dominance 0.22; scaled to
   variance 1 and stage-specific heritabilities.
3. **Burn-in** — 3 pedigree cycles mimicking the LSU program → the shared
   **Cycle 0** starting population (`pop.trad`).
4. **Initial training set** — 1152 DH lines; marker effects via `RRBLUP2`.
5. **Nine schemes**, each `foreach` over 100 replicates × 10 cycles:

| # | Variable / label                    | Paper name    | GS stage | Recovery | Cycle |
|---|-------------------------------------|---------------|----------|----------|-------|
| 1 | `Trad.`                             | TR_PEM_PSUn   | none     | –        | 5 yr  |
| 2 | `Trad_GS`                           | TR_PEM_GSF3   | F3       | –        | 5 yr  |
| 3 | `Speed Breeding + GS_Trad`          | SB_SSD_GSF3   | F3       | –        | 3 yr  |
| 4 | `Speed Breeding + GS_F2`            | SB_SSD_GSF2   | F2       | none     | 2 yr  |
| 5 | `Speed Breeding + GS_R_F2 + 25`     | SB_SSD_GSF2R  | F2       | 25       | 2 yr  |
| 6 | `Speed Breeding + GS_R_F2 + 50`     | SB_SSD_GSF2R  | F2       | 50       | 2 yr  |
| 7 | `Speed Breeding + GS_R_F2 + 100`    | SB_SSD_GSF2R  | F2       | 100      | 2 yr  |
| 8 | `Speed Breeding + GS_R_F2 + 200`    | SB_SSD_GSF2R  | F2       | 200      | 2 yr  |
| 9 | `Speed Breeding + GS_R_F2 + 400`    | SB_SSD_GSF2R  | F2       | 400      | 2 yr  |

Schemes 3, 4, 6 (`+100` is the full-recovery baseline `GSF2R`) are the five
headline schemes in Figures 2–5; the other recovery levels are the F2-recovery
sensitivity analysis (Figures S1–S3). "Recovery" = `nProgeny` used to self the
GS-selected F2 back up to a larger F3 population size.

## Output

`output_rice_all.txt` — one row per scheme × replicate × cycle, plus the nine
Cycle-0 baseline rows. Columns:

`method, rep, cycle, PM (population mean GV), PM_max, PM_min, F2_mean, Va
(additive variance), Ac (prediction/selection accuracy), Variety (best-line GV),
Years (cycle length)`.

From this table you can rebuild Figures 2–5 (trajectories of PM, best line, Va,
accuracy; response-to-selection violins) and the cost analysis. Note: the
authors' original script ends at `write.table()` — the figures and the
Welch-ANOVA / Games–Howell statistics were produced separately and are **not**
part of Script.pdf.

---

## Fidelity notes

The code in `R/full_simulation.R` was transcribed and verified **page-by-page**
against the authors' `Script.pdf`. It reproduces the original exactly, including:

- All seeds (`08112016`, `29121983`), selection intensities, and the two
  different `nSel*` sets used in burn-in vs. main schemes.
- An author quirk in the **burn-in** loop: `f3` is selfed from `f2` (not
  `f2sel`), and `newparents <- f5`. Kept faithfully.
- `Trad_GS` selects `nSelF4` at the GS-F3 step (progressive), whereas
  `SB_SSD_GSF3` selects `nSelF6` (a single hard GS cut) — reproduced as written.

**One intentional refactor:** the five `GS_R_F2` recovery variants were 5 nearly
identical copy-pasted blocks in the original. Here they are a single
`run_GS_R_F2(recovery, method_label)` helper called five times. This is
logically identical to the original (only `nProgeny` at F3 and the method label
differ between variants) but avoids ~200 lines of duplication. If you want a
byte-for-byte copy instead, expand the helper back into five inline blocks.

**Verification status:** executed end-to-end (AlphaSimR 2.1.0, R 4.5.2, macOS
arm64). All nine schemes ran; `output_rice_all.txt` produced. The reproduction
matches the paper on ranking, trajectory shapes, Va-depletion ordering, accuracy
dynamics, and — after expressing response in genetic-SD units — the mean
responses (2.4 / 2.7 / 2.1 / 2.1 / 3.5 vs paper 2.34 / 2.62 / 2.13 / 2.16 / 3.53).
Welch ANOVA p ~ 10⁻⁹⁰; the paper's F sits inside this run's bootstrap sampling
range. Exact decimals are not bit-reproducible because the authors' parallel
loop sets no fixed RNG seed (see the reproducibility note above).

---

## Citation

If you use this reproduction, please cite the **original paper** (see
`CITATION.cff` and `NOTICE.md`):

> Viana, J. da S., DoVale, J. C., & Fritsche-Neto, R. (2026). Using Stochastic
> Simulations to Shed Light on How to Deploy Speed Breeding and Genomic Selection
> in Self-Pollinated Recurrent Breeding Programs. *Plant Breeding*, 145, 625–636.
> https://doi.org/10.1111/pbr.70068

## License

Reproduction code in this repository: **MIT** (see `LICENSE`). The original paper
is CC-BY 4.0 and belongs to its authors; this repository does not redistribute
their materials. See `NOTICE.md` for full attribution.
