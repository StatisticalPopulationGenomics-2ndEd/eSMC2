# eSMC2-Unphased-Diploids

Tutorial and example code for running **eSMC2** with **multiple unphased diploid individuals** using its composite-likelihood framework.

## What this shows

- How to treat each **unphased diploid** as **two pseudo-haploids** (rows: hap1, hap2) and append the two `.mhs` **meta rows** (positions, cumulative distances).
- How to build a **list of per-individual matrices** and pass it as the **third positional argument** to `eSMC2()` with `NC = length(list)`.
- Why, in **highly selfing** species, within-individual heterozygosity can be too low for stable inference, and when pseudo-diploids between individuals (phasing) are preferred.

## Repository layout

- `eSMC2_on_unphased_diploids.Rmd` — main tutorial (with the accompanying HTML/PDF output).
- `CEU_regions.mhs` is used from [PopulationGenomicsChapter/Selfing/eSMC2-Selfing](../Selfing/eSMC2-Selfing/)
- Daphnia `*.mhs` are used from [PopulationGenomicsChapter/Dormancy](../Dormancy/)

## Data requirements

eSMC2 expects, for each observation matrix `O`:

- Top `M` rows: haplotypes coded **0/1/2** (`2` = missing).  
- Bottom 2 rows: **meta rows**: physical positions and cumulative genetic distances.

Two common input patterns:

1. **Combined CEU-style file (this tutorial)**  
   Many individuals share one `.mhs`. Haplotypes are **raw A/C/G/T**.  
   → Use the provided `encode_chr_01()` to convert A/C/G/T → 0/1 (biallelic sites only), then subset **(hap1, hap2, meta1, meta2)** per diploid and collect into a list.

2.**One `.mhs` per individual (Dormancy tutorial)**  
Each file has an **allele-pair** column (e.g. `TA`, `AG`).  
→ `Get_real_data()` already yields the 0/1/2 matrix. No encoding step is needed; just read each file and pass the list to `eSMC2()`.  
See the companion tutorial here: [PopulationGenomicsChapter/Dormancy](../Dormancy/).e and pass the list to `eSMC2()`.