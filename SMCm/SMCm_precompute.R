#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(MASS); library(readr); library(rlist); library(expm); library(BB)
  library(parallel); library(combinat); library(GenomicRanges); library(data.table)
  library(eSMC2)
})

# Usage: Rscript SMCm_precompute.R [base_dir]
args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[1] else "./"
setwd(base_dir)

# ---------- Configuration ----------
CHR      <- 1:5         # chromosomes/scaffolds
M_file   <- 10L         # haplotypes stored in each Input_Tutorial_7_D*.txt
H_keep   <- 2L          # how many haplotypes to use (fast to start)
rows_keep <- c(seq_len(H_keep), M_file + 1L, M_file + 2L)  # H + distances + positions

# Mutation & recombination
mu  <- 6.95e-9
r   <- 3.6e-8
rho <- r / mu

# Methylation rates (per-bp per 2Ne), from the tutorial
rate_m_site <- 3.48e-4
rate_d_site <- 1.47e-3
rate_m_reg  <- 1.60e-4
rate_d_reg  <- 9.50e-4

meth_site   <- c(abs(log10(rate_m_site)), abs(log10(rate_d_site)))
meth_region <- c(abs(log10(rate_m_reg)),  abs(log10(rate_d_reg)))

# HMM knobs
nStates <- 40
maxit   <- 20
ER      <- FALSE
SB      <- FALSE
SF      <- TRUE

# Search boxes
BoxP <- c(3, 3)
BoxB <- c(0.05, 1)
Boxr <- c(1, 1)
Boxs <- c(0, 0.99)
BoxM <- c(1, 1)
BoxU <- c(1, 1)

# Region heuristics
window_min  <- 100
nb_site_min <- 4
pop_vect <- c(4, 4, rep(2, 16))
if (sum(pop_vect) != nStates) stop("pop_vect must sum to nStates")

# Fixed life-history
sigma0 <- 0.9
beta0  <- 1
mu_b   <- 1
Big_Window <- 4
NC <- 1

# ---------- Helpers ----------
get_O <- function(chr) {
  f <- file.path(base_dir, sprintf("Input_Tutorial_7_D%d.txt", chr))
  if (!file.exists(f)) stop("Missing file: ", f, ". Place it in: ", base_dir)
  as.matrix(Get_real_data(path = base_dir, M = M_file, file = basename(f)))[rows_keep, , drop = FALSE]
}

# ---------- Storage for outputs ----------
mat_save_p <- matrix(NA_real_, nrow = 4 * length(CHR), ncol = nStates)
mat_save_t <- matrix(NA_real_, nrow = 4 * length(CHR), ncol = nStates)
a_save_sig <- numeric(4 * length(CHR))

# ---------- Main loop ----------
row_id <- 0
for (chr in CHR) {
  message("Running scaffold ", chr, " ...")
  O <- get_O(chr)
  
  safe <- function(expr) tryCatch(expr, error = function(e) { 
    message("ERROR: ", conditionMessage(e)); 
    NULL 
  })
  
  # 1) Site-only
  res_site   <- safe(SMCm(
    n = nStates, rho = rho, O = O,
    methylation = meth_site, region_methylation = meth_region,
    BoxM = BoxM, BoxU = BoxU,
    mu_r = mu, maxit = maxit,
    BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF, ER = ER, BW = FALSE,
    NC = NC, mu_b = mu_b, sigma = sigma0, beta = beta0,
    Big_Window = Big_Window, LH_opt = FALSE,
    Region = FALSE,
    pop_vect = pop_vect
  ))
  
  # 2) Region-only
  res_region <- safe(SMCm(
    n = nStates, rho = rho, O = O,
    methylation = meth_site, region_methylation = meth_region,
    BoxM = BoxM, BoxU = BoxU,
    mu_r = mu, maxit = maxit,
    BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF, ER = ER, BW = FALSE,
    NC = NC, mu_b = mu_b, sigma = sigma0, beta = beta0,
    Big_Window = Big_Window, LH_opt = FALSE,
    Region = 2,
    window_min = window_min, nb_site_min = nb_site_min,
    pop_vect = pop_vect
  ))
  
  # 3) Site + Region
  res_both   <- safe(SMCm(
    n = nStates, rho = rho, O = O,
    methylation = meth_site, region_methylation = meth_region,
    BoxM = BoxM, BoxU = BoxU,
    mu_r = mu, maxit = maxit,
    BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF, ER = ER, BW = FALSE,
    NC = NC, mu_b = mu_b, sigma = sigma0, beta = beta0,
    Big_Window = Big_Window, LH_opt = FALSE,
    Region = TRUE,
    window_min = window_min, nb_site_min = nb_site_min,
    pop_vect = pop_vect
  ))
  
  # 4) eSMC2 baseline (collapse methylation)
  Oe <- O
  for (h in seq_len(H_keep)) {
    pos <- which(Oe[h, ] %in% c("M", "D", "C"))
    if (length(pos)) Oe[h, pos] <- "C"
  }
  
  res_e <- safe(eSMC2(
    n = nStates, rho = rho, O = Oe,
    maxit = maxit, BoxB = BoxB, BoxP = BoxP, Boxr = Boxr, Boxs = Boxs,
    pop = FALSE, SB = SB, SF = SF,
    Rho = FALSE,
    NC = NC, mu_b = mu_b, sigma = sigma0, beta = beta0,
    Big_Window = Big_Window, LH_opt = FALSE,
    pop_vect = pop_vect
  ))
  
  # Collect step curves
  runs <- list(res_site, res_region, res_both, res_e)
  for (k in 1:4) {
    row_id <- row_id + 1
    rk <- runs[[k]]
    if (!is.null(rk) && all(c("Tc","Xi") %in% names(rk)) && (k == 4 || "Ne" %in% names(rk))) {
      if (k == 4) {
        Pop <- rk$mu / mu
        mat_save_t[row_id, ] <- rk$Tc * Pop
        mat_save_p[row_id, ] <- log10(rk$Xi * 0.5 * Pop)
        a_save_sig[row_id]   <- rk$sigma
      } else {
        mat_save_t[row_id, ] <- rk$Tc * rk$Ne
        mat_save_p[row_id, ] <- log10(rk$Xi * 0.5 * rk$Ne)
        a_save_sig[row_id]   <- rk$sigma
      }
    } else {
      message(sprintf("Skipping row %d (model %d) due to missing results.", row_id, k))
    }
  } # <- closes for (k in 1:4)
}   # <- closes for (chr in CHR)

# ---------- Write outputs ----------
write.csv(mat_save_p, "SMCm_mat_save_p.csv", row.names = FALSE)
write.csv(mat_save_t, "SMCm_mat_save_t.csv", row.names = FALSE)
write.csv(a_save_sig, "SMCm_sigma.csv",    row.names = FALSE)

message("Done. Wrote: SMCm_mat_save_p.csv, SMCm_mat_save_t.csv, SMCm_sigma.csv in ", normalizePath(base_dir))
