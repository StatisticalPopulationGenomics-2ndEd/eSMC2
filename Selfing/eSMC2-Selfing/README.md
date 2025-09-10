# Constant‑Selfing Demography with **eSMC2**

This directory contains a compact tutorial showing how to infer

- a genome‑wide self‑fertilisation rate (σ), and
- a time‑resolved effective population size trajectory *N*ₑ(*t*)

from whole‑genome sequence data using **eSMC2** (Sellinger et al. 2020, *PLOS Genetics*).

---

## Files included

| file | format | purpose |
|------|--------|---------|
| `eSMC2_selfing_tutorial.Rmd`  | R Markdown | source of the tutorial (renders HTML + PDF) |
| `eSMC2_selfing_tutorial.html` | Web page   | click‑through tutorial with code blocks |
| `eSMC2_selfing_tutorial.pdf`  | PDF        | printer‑friendly version |
| `CEU_regions.mhs`             | text       | multi‑het‑sep input (20 haplotypes, chr 1) |
| `eSMC2_CEU_chr1_results.RData`| binary     | pre‑computed eSMC2 fit (skips 5–10 min run‑time) |

> Note: The Rmd loads up to 20 haplotypes from `CEU_regions.mhs` and, for speed, thins to 10 in the example code. Adjust `M` or remove thinning for your use case.

---

## What you’ll see

- **σ̂ (selfing rate)** — printed in the console after the fit (e.g. `σ̂ = 0.91`).  
- **Demography plot** — log₁₀ *N*ₑ(*t*) vs. generations (x‑axis on log scale).  
  Up‑steps suggest expansions; down‑steps indicate contractions or bottlenecks.
- The example assumes **constant σ** for the genome; the inferred *N*ₑ(*t*) is **after** accounting for the mating system.

---

## Adapting to your data

Edit the top of the Rmd:
- `M` (haplotypes), `mu` and `r` (per‑bp, per‑generation), `nStates` (time‑bin resolution),
- `data_dir`, `file_mhs` (path to your multi‑het‑sep input).

---

## Citation

Sellinger, T. et al. (2020). *Inference of past demography, dormancy and self‑fertilization rates from whole genome sequence data*. **PLOS Genetics**.