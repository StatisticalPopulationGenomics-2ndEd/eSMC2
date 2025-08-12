# SMCtheo – Multi-marker Tutorial (eSMC2)

This folder contains a **minimal example** showing how to infer past demography
with **SMC_marker_theo** (part of **eSMC2**) by combining segregating sites with
one or more **genome-wide marker channels** (e.g., presence/absence tracks).
We illustrate three runs: (i) 1 marker with a known rate, (ii) 2 markers with
both rates known, and (iii) 2 markers where the second rate is **estimated**
via `Estimate_marker_rate()`.

| file / pattern | format | purpose |
|---|---|---|
| `SMC_marker_theo_tutorial.html` | web page | tutorial with code and figures |
| `SMC_marker_theo_tutorial.pdf`  | PDF | printer-friendly version |
| `SMC_marker_theo_tutorial.Rmd`  | R Markdown | source document—knit to regenerate HTML/PDF |
| `SMC_marker_precompute.R` | R script | pre-compute runs and (re)write CSVs consumed by the Rmd |
| `Tutorial_6_A_marker_1_theo_x*.txt` | text (multihetsep-style) | **Example inputs** with SNPs + **1 marker channel** integrated in the columns |
| `Tutorial_6_A_marker_2_theo_x*.txt` | text (multihetsep-style) | **Example inputs** with SNPs + **2 marker channels** integrated in the columns |
| `Tutorial_6_A_mat_save_p_real.csv` | CSV | precomputed log10 of inferred \(N_e(t)\) (used by plotting) |
| `Tutorial_6_A_mat_save_t_real.csv` | CSV | precomputed time grid in generations (used by plotting) |
| `Tutorial_6_A_mat_save_r_real.csv` | CSV | precomputed mean \(\rho/\mu\) per scenario (used by plotting) |
| `SMC_marker_demo.RData` | binary | compact bundle of full results from the precompute script |

## Inputs (simulated)

- Multihetsep-style text files named like  
  `Tutorial_6_A_marker_<Nb_marker>_theo_x<x>.txt` (e.g., `…_1_theo_x1.txt`, `…_2_theo_x2.txt`).  
  Each file stores **M = 10 haplotypes** plus two footer rows:  
  row `M+1` = confidently called sites between columns; row `M+2` = genomic positions.  
  The **marker channels are integrated in the haplotype letter stream** (the 2-marker files simply have more columns than the 1-marker files).
- In the tutorial we use **H = 6** haplotypes.

## What the scripts do

- **`SMC_marker_precompute.R`** loads the inputs, runs three scenarios (1 marker; 2 markers with known rates; 2 markers with one unknown rate estimated), and writes small CSVs used by the plotting code in the Rmd. It also saves a compact `.RData` with the full results.
- **`SMC_marker_theo_tutorial.Rmd`** explains the input format, shows a preview of the two-marker observation matrix, and demonstrates the three runs above. When the CSVs are already present (as they are here), you can knit directly to reproduce the figures.

## Quick start

1. Open `SMC_marker_theo_tutorial.html` (or the PDF) to read the tutorial.
2. To reproduce figures from scratch:
   - Run `SMC_marker_precompute.R` (this regenerates the CSVs and `.RData` listed above).
   - Knit `SMC_marker_theo_tutorial.Rmd` to rebuild the HTML/PDF.

## Software

- R ≥ 4.1  
- Packages: `MASS`, `readr`, `rlist`, `Matrix`, `expm`, `BB`, `parallel`, `combinat`, `eSMC2`.

## Notes on the data subset

- Simulated bottleneck (500–5,000 generations ago).  
- 6 haplotypes used.  
- Marker channels are encoded as **disjoint letter pairs** in the haplotype rows (e.g., `A/B` and `C/D`); you specify how many channels (`Nb_marker`) and their state spaces (`nb_state_marker`) at run time.