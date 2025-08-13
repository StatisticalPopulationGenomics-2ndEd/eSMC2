# SMCm – SNP + methylation tutorial (eSMC2)

This repository contains a runnable example showing how to infer past demography with **SMCm** (an eSMC2 extension that integrates SNPs and DNA methylation). We reproduce Thibaut Sellinger’s tutorial with three SMCm variants plus an eSMC2 baseline, and we present precomputed CSVs so the R Markdown can be knitted immediately.

---

## What’s here

| file / pattern | format | purpose |
|---|---|---|
| `SMCm_tutorial.html` | web page | tutorial with code + figures |
| `SMCm_tutorial.pdf`  | PDF | printer‑friendly tutorial |
| `SMCm_tutorial.Rmd`  | R Markdown | source Rmd — knit to rebuild HTML/PDF (uses CSVs if present) |
| `SMCm_precompute.R`  | R script | runs SMCm in 3 modes + eSMC2 baseline, writes the CSVs below |
| `SMCm_mat_save_p.csv` | CSV | precomputed **log10** of inferred \\(N_e(t)\\) (plotted on y‑axis) |
| `SMCm_mat_save_t.csv` | CSV | precomputed **time in generations** (x‑axis) |
| `SMCm_sigma.csv`      | CSV | selfing rate \\(\\sigma\\) per run (optional summary) |
| `Input_Tutorial_7_D1.txt … Input_Tutorial_7_D5.txt` | text (multihetsep‑style) | **Example inputs** for 5 scaffolds (SNPs with methylation recoded as `M/D/C`) |

> **Note.** How to build the `Input_Tutorial_7_D*.txt` files from VCF+methylome is explained (as *explain‑only*, `eval=FALSE`) at the top of the Rmd (“Build Input_… from VCF + methylome”).

---

## Quick start

1. Open **`SMCm_tutorial.html`** (or the PDF) to read the tutorial.
2. To knit from the Rmd using the shipped CSVs, just open **`SMCm_tutorial.Rmd`** and Knit.
3. To **recompute** results from the inputs, run in this folder:
   ```bash
   Rscript SMCm_precompute.R .
   ```
   This regenerates `SMCm_mat_save_p.csv`, `SMCm_mat_save_t.csv`, and `SMCm_sigma.csv` that the Rmd will plot.

### Plot only one scaffold/chromosome
Inside the plotting chunk of the Rmd, set:
```r
chr_to_plot <- 1L  # pick 1..5
```
The CSVs encode 4 rows per scaffold in this order: **SMCm‑Site**, **SMCm‑Region**, **SMCm‑Site+Region**, **eSMC2**.

---

## What the scripts do

- **`SMCm_precompute.R`**
  - Loads `Input_Tutorial_7_D1..5.txt` (5 scaffolds).
  - Runs four fits per scaffold:
    1. **SMCm‑Site** (`Region = FALSE`) — site‑level methylation only.
    2. **SMCm‑Region** (`Region = 2`) — region‑level methylation only.
    3. **SMCm‑Site+Region** (`Region = TRUE`) — both components.
    4. **eSMC2 baseline** — methylation letters collapsed to `C`.
  - Writes compact CSVs used by the Rmd figure.
- **`SMCm_tutorial.Rmd`**
  - Explains the input format and the `Region` modes.
  - Plots the stepwise \\(\\log_{10} N_e(t)\\) curves from the CSVs.
  - Includes a short **single‑scaffold** plotting option.

---

## Inputs (multihetsep‑style)

Each `Input_Tutorial_7_D<CHR>.txt` stores **M = 10 haplotypes** plus two footer rows:  
row `M+1` = confidently called sites between columns; row `M+2` = genomic positions.  
Methylation is embedded in the haplotype letters via `M/D/C`. Building these from VCF + methylome is demonstrated in the Rmd with `Get_real_methylation_data()` and `create_realinput_meth_msmc2()`.

---

## Known vs. estimated epimutation rates (optional)

By default we **fix** site epimutation rates with tight boxes (`BoxM = BoxU = c(1,1)`).  
To **estimate** them (paper‑style SMPs‑only comparison), run an extra site‑only SMCm with wider boxes, e.g.:
```r
SMCm(..., Region = FALSE, BoxM = c(2,6), BoxU = c(2,6))
```
and plot that as an additional curve.

---

## Software

- R ≥ 4.1  
- Packages: `MASS`, `readr`, `rlist`, `expm`, `BB`, `parallel`, `combinat`, `GenomicRanges`, `data.table`, `eSMC2`  
  (Some `eSMC2` builds do **not** accept an `ER` argument in `eSMC2()`; this repo’s scripts already avoid passing it.)

---

## Citation

Sellinger, T. *et al.* (2024). *Improved inference of population histories by integrating genomic and epigenomic data*. **eLife**.

---

