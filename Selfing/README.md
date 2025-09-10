## Selfing tutorials

Pick the tool that matches your question and data.

| folder | method | scenario | use when | outputs |
|--------|--------|----------|---------|---------|
| `Selfing_by_Heterozygosity/` | formula `σ ≈ 2F/(1+F)` | per-individual σ | You have genotypes/VCF and want a quick **per-sample** selfing estimate from (inbreeding) F. | Table of σ per individual (+ optional QC plots). |
| `eSMC2-Selfing/` | **eSMC2** | constant σ + \(N_e(t)\) | You assume **genome-wide constant σ** and want a **demography/stepwise \(N_e(t)\)** under that σ. | \(\hat{σ}\) (single value) and \( \log_{10} N_e(t) \) plot. |
| `teSMC-Transition/` | **teSMC** | transition σ(t) + \(N_e(t)\) | You suspect an **evolutionary transition in σ** (e.g., outcrossing → selfing) and want its **timing**. | Ancestral/current σ, transition time, and \(N_e(t)\)/σ(t) trajectories. |

**Input formats:**  
- `Selfing_by_Heterozygosity/`: VCF or genotype matrix  
- `eSMC2-Selfing/`, `teSMC-Transition/`: multihetsep (MSMC-style) matrices