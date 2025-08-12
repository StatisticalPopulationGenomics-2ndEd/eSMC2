##############################################
# Pre-compute SMC_marker_theo runs (eSMC2)   #
# → writes CSVs used by the Rmd tutorial     #
#   and saves an .RData with full results    #
##############################################

set.seed(42)

suppressPackageStartupMessages({
  library(MASS); library(readr); library(rlist); library(Matrix)
  library(expm); library(BB); library(parallel); library(combinat)
  library(eSMC2)
})

# --------------------------
# User parameters
# --------------------------
# Folder containing files named like:
#   Tutorial_6_A_marker_1_theo_x1.txt
#   Tutorial_6_A_marker_2_theo_x1.txt
base_dir <- "./"

# Number of haplotypes stored *before* marker rows in each file
M <- 10

# We keep 6 haplotypes + up to 2 marker rows (indices below)
keep_rows <- c(1,2,3,4,5,6,11,12)

# Number of simulated datasets to process
nsim <- 1

# HMM / optimisation
nStates <- 40
rho_over_theta <- 1
BoxP <- c(3, 3); BoxB <- c(0.05, 1); Boxr <- c(1, 1); Boxs <- c(0, 0.99)
SB <- FALSE; SF <- FALSE; ER <- TRUE
dominant_marker <- 1L

# IMPORTANT: some versions of SMC_marker_theo reference a global `marker`.
# Define it explicitly before calling the function.
marker <- dominant_marker

# Marker settings
mu_true <- c(1e-8, 1e-4)    # Marker 1 rate, Marker 2 rate
nb_state <- c(2, 2)         # 2 states per marker (binary)

# Rate estimation search box (powers of ten: 10^-min ... 10^-max)
BoxMarker <- c(2, 8)
window_scaling <- c(1, 0)

# --------------------------
# Helper to load O exactly like your working script
# --------------------------
get_O <- function(Nb_marker, x = 1) {
  f <- file.path(base_dir, sprintf("Tutorial_6_A_marker_%d_theo_x%d.txt", Nb_marker, x))
  if (!file.exists(f)) {
    stop("Missing file: ", normalizePath(f, mustWork = FALSE), call. = FALSE)
  }
  as.matrix(
    Get_real_data(
      path = base_dir,
      M    = M,
      file = basename(f)
    )
  )[keep_rows, ]
}

# --------------------------
# Run scenarios
# --------------------------
results_Nb_marker_1         <- vector("list", nsim)
results_Nb_marker_2_known   <- vector("list", nsim)
results_Nb_marker_2_unknown <- vector("list", nsim)

for (x in seq_len(nsim)) {
  message("\n=== Dataset x = ", x, " ===")
  
  # --- 1 marker (known rate) ---
  Os1 <- get_O(1, x)
  mu_list_1 <- list(mu_true[1])
  nb_state_marker_1 <- list(nb_state[1])
  
  results_Nb_marker_1[[x]] <- SMC_marker_theo(
    n = nStates, rho = rho_over_theta, O = Os1,
    mu_marker = mu_list_1, Nb_marker = 1, nb_state_marker = nb_state_marker_1,
    Marker_supperposition = FALSE, maxit = 20,
    BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF, ER = ER, NC = 1,
    mu_b = 1, sigma = 0, beta = 1, dominant_marker = dominant_marker
  )
  message("[1-marker] mean(rho/mu) = ", signif(mean(results_Nb_marker_1[[x]]$rho / results_Nb_marker_1[[x]]$mu), 4))
  
  # --- 2 markers (both rates known) ---
  Os2 <- get_O(2, x)
  mu_list_2 <- as.list(mu_true)
  nb_state_marker_2 <- as.list(nb_state)
  
  results_Nb_marker_2_known[[x]] <- SMC_marker_theo(
    n = nStates, rho = rho_over_theta, O = Os2,
    mu_marker = mu_list_2, Nb_marker = 2, nb_state_marker = nb_state_marker_2,
    Marker_supperposition = FALSE, maxit = 20,
    BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF, ER = ER, NC = 1,
    mu_b = 1, sigma = 0, beta = 1, dominant_marker = dominant_marker
  )
  message("[2-marker known] mean(rho/mu) = ", signif(mean(results_Nb_marker_2_known[[x]]$rho / results_Nb_marker_2_known[[x]]$mu), 4))
  
  # --- 2 markers (second rate unknown -> estimate then run) ---
  mu_unknown <- list(mu_true[1], NA_real_)
  est <- Estimate_marker_rate(
    n = nStates, rho = rho_over_theta, O = Os2,
    mu_marker = mu_unknown, Nb_marker = 2, nb_state_marker = nb_state_marker_2,
    Marker_supperposition = FALSE, BoxMarker = BoxMarker, NC = 1,
    mu_b = 1, sigma = 0, beta = 1, Big_Window = FALSE, position_removed = NA,
    dominant_marker = dominant_marker, window_scaling = window_scaling
  )
  mu_hat <- est$mu_marker
  message("[2-marker est] mu_hat = (", format(mu_hat[[1]], digits = 3), ", ", format(mu_hat[[2]], digits = 3), ")")
  
  results_Nb_marker_2_unknown[[x]] <- SMC_marker_theo(
    n = nStates, rho = rho_over_theta, O = Os2,
    mu_marker = mu_hat, Nb_marker = 2, nb_state_marker = nb_state_marker_2,
    Marker_supperposition = FALSE, maxit = 20,
    BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF, ER = ER, NC = 1,
    mu_b = 1, sigma = 0, beta = 1, dominant_marker = dominant_marker
  )
  message("[2-marker unknown] mean(rho/mu) = ", signif(mean(results_Nb_marker_2_unknown[[x]]$rho / results_Nb_marker_2_unknown[[x]]$mu), 4))
}

# --------------------------
# Assemble outputs into CSVs
# --------------------------
mat_save_p <- matrix(NA_real_, nrow = 3 * nsim, ncol = nStates)
mat_save_t <- matrix(NA_real_, nrow = 3 * nsim, ncol = nStates)
mat_save_r <- matrix(NA_real_, nrow = 3, ncol = nsim)
count_p <- 0; count_t <- 0

for (marker_i in 1:2) {
  for (x in 1:nsim) {
    if (marker_i == 1) {
      Xi <- results_Nb_marker_1[[x]]$Xi
      Ne <- results_Nb_marker_1[[x]]$Ne
      Tc <- results_Nb_marker_1[[x]]$Tc
      count_p <- count_p + 1; count_t <- count_t + 1
      mat_save_r[marker_i, x] <- mean(results_Nb_marker_1[[x]]$rho / results_Nb_marker_1[[x]]$mu)
      mat_save_p[count_p, ] <- log10(Xi * 0.5 * Ne)
      mat_save_t[count_t, ] <- Tc * Ne
    } else {
      Xi <- results_Nb_marker_2_known[[x]]$Xi
      Ne <- results_Nb_marker_2_known[[x]]$Ne
      Tc <- results_Nb_marker_2_known[[x]]$Tc
      count_p <- count_p + 1; count_t <- count_t + 1
      mat_save_r[marker_i, x] <- mean(results_Nb_marker_2_known[[x]]$rho / results_Nb_marker_2_known[[x]]$mu)
      mat_save_p[count_p, ] <- log10(Xi * 0.5 * Ne)
      mat_save_t[count_t, ] <- Tc * Ne
      
      Xi <- results_Nb_marker_2_unknown[[x]]$Xi
      Ne <- results_Nb_marker_2_unknown[[x]]$Ne
      Tc <- results_Nb_marker_2_unknown[[x]]$Tc
      count_p <- count_p + 1; count_t <- count_t + 1
      mat_save_r[(marker_i + 1), x] <- mean(results_Nb_marker_2_unknown[[x]]$rho / results_Nb_marker_2_unknown[[x]]$mu)
      mat_save_p[count_p, ] <- log10(Xi * 0.5 * Ne)
      mat_save_t[count_t, ] <- Tc * Ne
    }
  }
}

# Write CSVs (the Rmd plotting code reads these)
write.csv(mat_save_p, "Tutorial_6_A_mat_save_p_real.csv", row.names = FALSE)
write.csv(mat_save_t, "Tutorial_6_A_mat_save_t_real.csv", row.names = FALSE)
write.csv(mat_save_r, "Tutorial_6_A_mat_save_r_real.csv", row.names = FALSE)

message("\nWrote CSVs:")
message("  - Tutorial_6_A_mat_save_p_real.csv")
message("  - Tutorial_6_A_mat_save_t_real.csv")
message("  - Tutorial_6_A_mat_save_r_real.csv")

# Also save the full result objects for later inspection
save(
  results_Nb_marker_1,
  results_Nb_marker_2_known,
  results_Nb_marker_2_unknown,
  file = "SMC_marker_demo.RData",
  compress = "xz"
)
message("Saved RData: SMC_marker_demo.RData")
