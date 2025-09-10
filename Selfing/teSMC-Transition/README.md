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