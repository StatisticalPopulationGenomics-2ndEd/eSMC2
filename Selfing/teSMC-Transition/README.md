# teSMC: Detecting the Transition from Outcrossing to Selfing

This repository contains a worked example (HTML **and** PDF) showing how to use
**teSMC()** to date a transition to self-fertilisation and to recover demographic history
from whole-genome data using the `eSMC2` R package.

---

## What this example shows

- How to load a multihetsep-style input (single chromosome).
- How to set species-specific `mu` and `r` and pass `rho = r/mu` to `teSMC()`.
- How to run **`teSMC()`** for a **one-transition selfing model**.
- How to convert outputs to **absolute generations** and **Ne(t)**.
- How to plot **Ne(t)** and **σ(t)** (selfing rate through time).

---

## Files

| file | format | purpose |
|------|--------|---------|
| `transition_to_selfing_tutorial.Rmd`  | R Markdown | source for the tutorial (render to HTML/PDF) |
| `transition_to_selfing_tutorial.html` | web page   | interactive walk-through with code chunks |
| `transition_to_selfing_tutorial.pdf`  | PDF        | printer-friendly version |

> The Rmd renders both outputs. PDF uses `xelatex`, so a LaTeX installation (e.g., TinyTeX/TeX Live) is needed for the PDF build.

---

## Quick preview (what to look at)

Open `transition_to_selfing_tutorial.html` and scroll to:

1. **“Run teSMC”** — shows the exact call for a **one-transition** model estimating σ.  
2. **“Plot … over time”** — side-by-side trajectories of `log10 Ne(t)` and `σ(t)`.

---

## Adapting to your data

In the Rmd, adjust:

- `M` (number of haplotypes), `NC` (chromosomes/scaffolds),
- `mu` and `r` (per-generation, per-bp; use species-specific estimates),
- `data_path` and `input_file`.

For a one-transition σ model, the template uses:

```r
model   = "One transition"
estimate= "SF"
Boxs    = list(list(c(0.5, 0.99), c(0.00, 0.10)))  # current vs ancestral σ bounds
Boxr    = list(c(1, 1))                            # keep r/mu near prior to avoid σ–ρ confounding
Big_Window = TRUE                                   # MSMC2-style time windows
```

## Citation

Struett et al. (2023) eLife: “Joint inference of evolutionary transitions to self-fertilization and demographic history using whole-genome sequences.”
