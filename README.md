
# eSMC2 — Tutorials for the *Statistical Population Genomics* Book Chapter

This project gathers **worked examples**, helper scripts and a tiny
demo data set that accompany the “Inference of Biological Traits using the
Sequentially Markovian Coalescent” chapter (<link to chapter>).

| topic | tool / section | folder |
|-------|----------------|--------|
| **Self‑fertilisation (σ)**<br>  • constant σ<br>  • shift outcrossing → selfing<br>  • F‑based quick estimate | eSMC2<br>teSMC<br>heterozygosity formula | `Selfing/eSMC2‑Selfing/`<br>`Selfing/teSMC‑Transition/`<br>`Selfing/Heterozygosity/` |
| **Dormancy (β)** | eSMC2 | `eSMC2‑Dormancy/` |
| **Sweepstakes / β‑coalescent (α)** | SMBC | `SMBC-Sweepstakes/` |
| **Multiple markers** | SMCtheo, SMCm | `SMCtheo/` |
| **Data preprocessing** | VCF → mask → multi‑het‑sep | `SMC_data_processing/` |

---

## 1 Quick start

1. **Clone the repo**

   ```bash
   git clone https://gitlab.lrz.de/population_genetics/populationgenomicschapter.git
   cd populationgenomicschapter
   ```

2. Open any `*.html` or `*.pdf` inside the tutorial folders for an
   immediate walk‑through (no software required).

3. To **rerun the code** you need R (≥ 4.1) plus the `eSMC2` package
   (see install guide below).

---

## 2 Installing **eSMC2**

1. Download the latest **eSMC2** `.tar.gz` from  
   <https://github.com/TPPSellinger/eSMC2/releases>

2. Install it in R:

```r
# install devtools once
install.packages("devtools")
library(devtools)

# local path to the .tar.gz you downloaded from
# https://github.com/TPPSellinger/eSMC2/releases
path <- "~/Downloads/eSMC2_5.1.3.tar.gz"   # adjust as needed
install_local(path)

# no root permissions? install into a personal library
withr::with_libpaths(new = "~/R/local_lib",
                     install_local(path))
```
---

## 3 Input format – “Segregating matrix”

`eSMC2()` expects a **segregating matrix**:

* **Rows 1 … *M***  → *haplotypes* (A/C/G/T or 0/1/2/3).  
* **Row *M* + 1**   → number of *called* sites per column (as
  in MSMC).  
* **Row *M* + 2**   → genomic *position* (1‑based).

Columns ≙ SNPs.  
Conversion from VCF is explained in `SMC_data_processing/`
and mirrors the MSMC guide.

---

## 4 Plotting in eSMC2

`eSMC2()` returns scaled quantities (coalescent units) to remain model‑agnostic.  
To visualise results on a real‑time axis and in effective population
size (diploids), you have to **rescale** them with the mutation rate you
supplied to the model.

| symbol | returned by `eSMC2` | meaning | rescaling factor | becomes |
|--------|--------------------|---------|------------------|---------|
| `Tc`   | `results$Tc` | lower & upper bound of each hidden‑state interval (in coalescent units) | $2N_e$ generations → multiply by $N_e$ | time grid (generations ago) |
| `Xi`   | `results$Xi` | population‑size parameter for each interval: $\\Xi_t = N_{e,t}/N_{e,0}$ | multiply by $N_{e,0}$ | effective $N_e(t)$ |

The “hidden” scaling factor $N_{e,0}$ can be recovered from the mutation
rate that maximises the likelihood (`results$mu`) and the empirical
mutation rate you provided (`mu`).

---

### Time axis (generations)

```r
# generations ago for the midpoint of each interval
Ne0  <- results$mu / mu          # inferred 2Ne (diploids) in generations
time <- results$Tc * Ne0         # coalescent units × generations
```

If you prefer calendar years, multiply by the generation time in years
(e.g. `gen_time <- 1` for annual plants).

---

### Population size (diploids)

```r
Ne_t <- results$Xi * 0.5 * Ne0   # Xi × (Ne0 / 2)   because Ne0 is 2Ne
```

Plot `log10(Ne_t)` against time (log‑scaled x‑axis) to reproduce the
classic MSMC/MSMC2 stepwise skyline.
These formulas are identical to the post‑processing steps documented for
MSMC2; only the object names differ.

### Example plot

```r
plot(time, log10(Ne_t), type = "s", log = "x",
     xlab = "Generations ago", ylab = expression(log[10]~N[e]),
     main = "eSMC2 demography plot")
```
![Example skyline](example_plot.png)

---

## 5 Warnings & good practice

| ⚠︎ Computational cost increases when … | ⚠︎ Accuracy decreases when … |
|--------------------------------------|---------------------------|
| • > 1 chromosome in one analysis is used<br>• > 10 haplotypes are simultaneously analyzed<br>• > 60 hidden states are used | • < 30 hidden states are used<br>• sequences < 1 Mb<br>• < 1000 SNPs<br>• ρ ≫ θ per bp |

Depending on the ecological parameters, the recombination rate can be undersetimated if, per base pair, the recombination rate is higher than the mutation rate.

`eSMC2` **cannot disentangle selfing from seed‑banking**—avoid simultaneous estimation unless strong priors are available.

---

## 6 Repository layout

```text
PopulationGenomicsChapter/
├── Selfing/
│   ├── eSMC2‑Selfing/
│   ├── teSMC‑Transition/
│   └── Heterozygosity/
├── Dormancy/
├── SMBC/
├── SMCtheo/
│   └── SMCm/
└── SMC_data_processing/
```

Each sub‑folder contains its own README plus runnable example.

---

## 7 Citing this work

* Sellinger T. et al. (2020), *Inference of past demography, dormancy and self‑fertilization rates from whole genome sequence data.* **PLOS Genetics**.  
* Sellinger T. et al. (2021), *Limits and convergence properties of the sequentially Markovian coalescent.* **Molecular Ecology Resources**.
* Struett S. et al. (2023), *Joint inference of evolutionary transitions to self-fertilization and demographic history using whole-genome sequences.* **Elife**.
* Korfmann K. (2024), *Simultaneous Inference of Past Demography and Selection from the Ancestral Recombination Graph under the Beta Coalescent.* **PCI**.
* Sellinger T. et al. (2024), *Improved inference of population histories by integrating genomic and epigenomic data.* **Elife**.

---

_Last updated: 2025‑07‑25_
