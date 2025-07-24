# eSMC2: Constant‑Selfing Demographic Inference

This tutorial shows how to infer **effective population size (N<sub>e</sub>(t))** *and* a **single, genome‑wide self‑fertilisation rate (σ)** from whole‑genome data with **eSMC2** (Sellinger _et al._ 2020).  
A minimal data set of *Arabidopsis thaliana* from the CEU population is included so the script runs in seconds on a laptop.

> **Quick start**
> ```
> Rscript run_eSMC2_selfing.R
> ```

---

## 1  Dependencies

| R package | install  |
|-----------|----------|
| **devtools** | `install.packages("devtools)` |
| **eSMC2** | `devtools::install_local(~Downloads/eSMC2_5.1.3.tar.gz)` |
| **data.table** | `install.packages("data.table")` |
| **ggplot2** | `install.packages("ggplot2")` |

Tested with R 4.4.0 on macOS 14 and Ubuntu 24.04.

---

## 2  Input format

`CEU_regions.mhs` is a **multi‑het‑sep** file (one line per haplotype, one column per genomic block).  
If you have phased VCFs, convert them with  
```bash
python smcTools/vcf2smc.py …