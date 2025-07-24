###############################################
# 0. Parameters you might want to change      #
###############################################
population <- "CEU"            # label used in output
M          <- 20               # number of haplotypes to keep
mu         <- 6.95e-9          # per‑site mutation rate
r          <- 3.6e-8           # per‑site crossover rate
nStates    <- 40               # hidden states in the HMM
###############################################

# 1. Read the multi‑het‑sep file
Os <- Get_real_data(path = "./", M, file = "CEU_regions.mhs", delim = "\t")

# 2. (Optional) thin to speed up: keep first 10 individuals
Os <- lapply(Os, \(mat) mat[c(1:10, 21, 22), ])

# 3. Run eSMC2 – one call per chromosome
results <- eSMC2(
  n     = nStates,  # hidden states
  rho   = r / mu,   # ρ/θ must be supplied
  Os,                # list of segregating matrices
  SF    = TRUE,     # infer σ (selfing)
  Rho   = FALSE,    # keep ρ fixed
  BoxP  = c(3, 3),  # N_e bounds: 10^3–10^3 (i.e. let BW learn scale only)
  NC    = length(Os)  # parallel threads = nb. chromosomes
)

# 4. Inspect output
sigma_hat <- results$sigma
cat(sprintf("Genome‑wide selfing rate σ̂ = %.3f\n", sigma_hat))

# 5. Plot N_e(t)
source("plot_Ne.R")   # small helper that reproduces Fig. 1 of Sellinger2020