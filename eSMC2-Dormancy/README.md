# eSMC2‑Dormancy (β) Tutorial – *Daphnia pulex*

This folder contains a **minimal example** that estimates the **germination (dormancy) rate** β
and the **demographic history** of a *Daphnia pulex* population using **eSMC2**.

---

## Files included

| file | format | purpose |
|------|--------|---------|
| `eSMC2_dormancy_tutorial.Rmd`  | R Markdown | source document—knit to regenerate HTML/PDF |
| `eSMC2_dormancy_tutorial.html` | Web page   | tutorial with code and figures |
| `eSMC2_dormancy_tutorial.pdf`  | PDF        | printer‑friendly version |
| `eSMC2_Daphnia_dormancy.RData` | binary     | pre‑computed eSMC2 fit (β + demography) |

> The Rmd will load the `.RData` if present; otherwise it runs eSMC2 and caches the result.

---

## Data subset (example)

- 6 haplotypes (3 diploid individuals)  
- 3 scaffolds: `FLTH01000001`, `FLTH01000002`, `FLTH01000003`

Even this small slice of the genome recovers a **β < 0.3**, consistent with Sellinger et al. (2020).
Using more individuals and longer genomes will tighten the demography.

---

**Note on rates:** if your species has multiple **clonal** rounds per **sexual** cycle,
scale \(r\) to a **per‑generation** value (e.g., annual recombination rate ÷ number of cycles).

---

## Citation

Sellinger, T. et al. (2020). *Inference of past demography, dormancy and self‑fertilization rates from whole genome sequence data*. **PLOS Genetics**.