# eSMC2: Constant‑Selfing Demographic Inference

This tutorial shows how to infer **effective population size (N<sub>e</sub>(t))** *and* a **single, genome‑wide self‑fertilisation rate (σ)** from whole‑genome data with **eSMC2** (Sellinger _etal._ 2020).  
A minimal data set from the CEU population is included so the script runs in seconds on a laptop.

> **Quick start**
> ```
> Rscript run_eSMC2_selfing.R
> ```

---

## 1  Dependencies

| R package | why | install  |
|-----------|-----|----------|
| **eSMC2** | hidden‑Markov implementation | `remotes::install_github("ThibautS/eSMC2")` |
| **data.table** | fast I/O | `install.packages("data.table")` |
| **ggplot2** | plotting | `install.packages("ggplot2")` |

Tested with R 4.4.0 on macOS 14 and Ubuntu 24.04.

---

## 2  Input format

`CEU_regions.mhs` is a **multi‑het‑sep** file (one line per haplotype, one column per genomic block).  
If you have phased VCFs, convert them with  
```bash
python smcTools/vcf2smc.py …