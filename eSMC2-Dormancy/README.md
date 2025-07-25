# eSMC2‑Dormancy (β) Tutorial – *Daphnia pulex*

This folder contains a **minimal example** showing
how to estimate the germination (dormancy) rate β and the demographic
history of a *Daphnia pulex* population with **eSMC2**.

| file | format | purpose |
|------|--------|---------|
| `eSMC2_dormancy_tutorial.html` | web page | tutorial with code and figures |
| `eSMC2_dormancy_tutorial.pdf`  | PDF      | printer‑friendly version |
| `eSMC2_dormancy_tutorial.Rmd`  | R Markdown | source document—knit to regenerate HTML/PDF |
| `eSMC2_Daphnia_dormancy.RData` | binary   | pre‑computed eSMC2 fit (β + demography) |

## Data subset

- 6 haplotypes (3 diploid individuals)
- 3 scaffolds — FLTH01000001, FLTH01000002, FLTH01000003

Even this small slice of the genome is enough to recover a germination
probability β < 0.3, matching the findings of Sellinger et al. 2020.
Running the full Daphnia genome with more individuals will narrow the accuracy.