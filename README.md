
# eSMC2 — Tutorials for the *Statistical Population Genomics* Book Chapter

This project gathers **worked examples**, helper scripts and a tiny
demo data set that accompany the “Inference of Biological Traits using the
Sequentially Markovian Coalescent” chapter (<link to chapter>).

| topic | tool / section | folder |
|-------|----------------|--------|
| **Self‑fertilisation (σ)**<br>  • constant σ<br>  • shift outcrossing → selfing<br>  • F‑based quick estimate | eSMC2<br>teSMC<br>heterozygosity formula | `Selfing/eSMC2‑Selfing/`<br>`Selfing/teSMC‑Transition/`<br>`Selfing/Heterozygosity/` |
| **Dormancy (β)** | eSMC2 | `Dormancy/` |
| **Sweepstakes / β‑coalescent (α)** | SMBC | `SMBC/` |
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
Conversion from VCF is automated in `SMC_data_processing/`
and mirrors the MSMC guide.

---

## 4 Regularisation penalty (optional)

Population‑size parameters $\Xi$ can be L1/L2‑penalised:

$$
\mathrm{LH}_{\text{pen}} = \mathrm{LH}
- L_1\!\left(10^{|\log_{10} \Xi|}\right)
- L_2\!\left(10^{|\log_{10} \Xi|^2}\right)
$$

We **recommend bounding** `BoxP` instead; penalties are mainly for
testing.

---

## 5 Plotting without helper functions

* **Time axis** (generations ago):

  ```r
  time <- results$Tc * (results$mu / mu) * gen_time
  ```

* **Population size** (diploids):

  ```r
  Ne_t <- results$Xi * (results$mu / (2 * mu))
  ```

These formulas follow MSMC/MSMC2 scaling.

---

## 6 Warnings & good practice

| ⚠︎ Computational cost explodes when … | ⚠︎ Accuracy suffers when … |
|--------------------------------------|---------------------------|
| • > 1 chromosome in the same fit<br>• > 10 haplotypes analysed<br>• > 80 hidden states | • < 30 hidden states<br>• sequences < 1 Mb<br>• < 1000 SNPs<br>• ρ ≫ θ per bp |

*Recombination* can be underestimated when ρ > θ and challenging life‑history
parameters apply.  
`eSMC2` **cannot disentangle selfing from seed‑banking**—avoid
simultaneous estimation unless strong priors are available.

Always use the **latest tag** (bug fixes & new features).

---

## 7 Repository layout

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

## 8 Citing this work

* Sellinger T. et al. (2020)
  *Inference of past demography, dormancy and self‑fertilization rates from whole genome sequence data.* **PLOS Genetics**.  
* Sellinger T. et al. (2021)  
  *Limits and convergence properties of the sequentially Markovian coalescent.* **Molecular Ecology Resources**.
* Struett S. et al. (2023)  
  *Joint inference of evolutionary transitions to self-fertilization and demographic history using whole-genome sequences.* **Elife**.
* Korfmann K. (2024)  
  *Simultaneous Inference of Past Demography and Selection from the Ancestral Recombination Graph under the Beta Coalescent.* **PCI**.
* Sellinger T. et al. (2024)  
  *Improved inference of population histories by integrating genomic and epigenomic data.* **Elife**.

---

_Last updated: 2025‑07‑25_
