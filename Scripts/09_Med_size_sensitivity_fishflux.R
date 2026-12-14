library(dplyr)
library(ggplot2)
library(parallel)

## 0. SETTINGS ----------------------------------------------------------------
BUDGET_S  <- 12 * 60                 # time allowed for the FishFlux calls (seconds)
N_GRID    <- NULL                    # NULL = chosen from the timing test (5 to 10 masses/species)
N_CORES   <- 1                       # parallel mclapply hung with rstan on this machine
SD_CONST  <- c(0.5, 1, 1.5, 2)       # constant dispersion scenarios (sd of log mass)
SD_START  <- 1.5; SD_END <- 0.5      # time-varying scenarios (and the reverse)
Q_MIN     <- 0.01                    # lower mass bound: quantile of observed B/N per species
K_POINTS  <- 30                      # quantile points used to integrate over sizes
CACHE     <- "FishFlux_mass_grid.rds"
OUT_R     <- "R_size_correction.rds" # R per row and scenario, for scripts 04-07
OUT_TAB   <- "size_sensitivity_summary.csv"
fluxes    <- c(Fn = "Fn_mean", Fp = "Fp_mean", Gc = "Gc_mean", Ic = "Ic_mean")
set.seed(1)

## 1. SPECIES TABLE AND MASS GRID ---------------------------------------------
# Upper mass bound: same rule as script 03 (max of Winfinity and Wmax)
wsrc <- if (all(c("Wmax", "Winfinity") %in% names(Medit_FunCatch))) {
  Medit_FunCatch |> transmute(SPECIES, W_max = pmax(Winfinity, Wmax, na.rm = TRUE))
} else {
  Medits_total |> transmute(SPECIES = sci.name, W_max = pmax(Winfinity, Wmax, na.rm = TRUE)) }
wmax_tab <- wsrc |> group_by(SPECIES) |> summarise(W_max = max(W_max, na.rm = TRUE), .groups = "drop")

sp_tab <- Medit_FunCatch |>
  filter(is.finite(MASS_IND), MASS_IND > 0) |>
  group_by(SPECIES) |>
  summarise(across(c(ac, an, ap, r, f0, Dc, Dn, Dp, K, linf, lwa, lwb, Qc, Qn, Qp, t0, h,
                     F0Nz, F0Pz, mdw, TEMP), ~ median(.x, na.rm = TRUE)),
            W_lo = quantile(MASS_IND, Q_MIN, na.rm = TRUE),
            W_obs_max = max(MASS_IND, na.rm = TRUE), .groups = "drop") |>
  left_join(wmax_tab, by = "SPECIES") |>
  mutate(W_hi = pmax(W_max, W_obs_max, na.rm = TRUE)) |>
  filter(is.finite(W_lo), is.finite(W_hi), W_lo < W_hi, is.finite(lwa), is.finite(lwb))
cat("Species:", nrow(sp_tab), "\n")

# STEP 1: dispersion implied by each species' mass range (sd of log mass ~ range / 4)
sp_tab <- sp_tab |> mutate(sd_range = log(W_hi / W_lo) / 4)
cat("\nLog-scale sd implied by the mass range of each species:\n")
print(round(quantile(sp_tab$sd_range, c(.05, .25, .5, .75, .95, 1)), 2))
cat("Share of species with implied sd > 1.5:", round(100 * mean(sp_tab$sd_range > 1.5), 1),
    "% | > 2:", round(100 * mean(sp_tab$sd_range > 2), 1), "%\n")

# theta depends on mass (SMR/MMR laws of script 03)
theta_fun <- function(M) (0.002 * M^0.836 + 0.006 * M^0.779) / (2 * 0.002 * M^0.836)

# TO CHECK: same parameter list as in script 03
make_param <- function(s, M) list(
  ac_m = s$ac, ac_sd = s$ac * 0.05, an_m = s$an, an_sd = s$an * 0.05,
  ap_m = s$ap, ap_sd = s$ap * 0.05, r_m = s$r, f0_m = s$f0, theta_m = theta_fun(M),
  Dc_m = s$Dc, Dc_sd = s$Dc * 0.05, Dn_m = s$Dn, Dn_sd = s$Dn * 0.05,
  Dp_m = s$Dp, Dp_sd = s$Dp * 0.05, k_m = s$K, linf_m = s$linf,
  lwa_m = s$lwa, lwb_m = s$lwb, Qc_m = s$Qc, Qc_sd = s$Qc * 0.05,
  Qn_m = s$Qn, Qn_sd = s$Qn * 0.05, Qp_m = s$Qp, Qp_sd = s$Qp * 0.05,
  t0_m = s$t0, h_m = s$h, F0nz_m = s$F0Nz, F0pz_m = s$F0Pz, mdw_m = s$mdw,
  v_m = s$TEMP, alpha_m = 0.836)

one_call <- function(s, M) {
  TL <- (M / s$lwa)^(1 / s$lwb)                      # length from mass, as in script 03
  out <- tryCatch({
    invisible(capture.output(
      m <- fishflux::extract(fishflux::cnp_model_mcmc(TL = TL, param = make_param(s, M)),
                             c("Fn", "Fp", "Gc", "Ic"))))
    unlist(m[1, paste0(names(fluxes), "_mean")])
  }, error = function(e) rep(NA_real_, length(fluxes)))
  names(out) <- names(fluxes); out }

## 2. FISHFLUX GRID (skipped if cached) ---------------------------------------
if (file.exists(CACHE)) {
  grid_res <- readRDS(CACHE); cat("\nGrid loaded from", CACHE, "\n")
} else {
  tt <- system.time(for (i in 1:10) one_call(sp_tab[i, ], sqrt(sp_tab$W_lo[i] * sp_tab$W_hi[i])))[["elapsed"]] / 10
  cat("Seconds per FishFlux call:", round(tt, 3), "\n")
  if (is.null(N_GRID)) N_GRID <- max(5, min(10, floor(BUDGET_S * N_CORES / (tt * nrow(sp_tab)))))
  cat("Grid points per species:", N_GRID, "| projected time (min):",
      round(tt * nrow(sp_tab) * N_GRID / N_CORES / 60, 1), "\n")
  jobs <- do.call(rbind, lapply(seq_len(nrow(sp_tab)), function(i) {
    data.frame(i = i, M = exp(seq(log(sp_tab$W_lo[i]), log(sp_tab$W_hi[i]), length.out = N_GRID))) }))
  chunks <- split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / 200))
  res <- vector("list", nrow(jobs))
  for (k in seq_along(chunks)) {
    idx <- chunks[[k]]
    res[idx] <- lapply(idx, function(j) one_call(sp_tab[jobs$i[j], ], jobs$M[j]))
    cat("chunk", k, "of", length(chunks), format(Sys.time()), "\n") }
  grid_res <- cbind(jobs, SPECIES = sp_tab$SPECIES[jobs$i], do.call(rbind, res))
  saveRDS(grid_res, CACHE) }
cat("FishFlux calls failed:", sum(!complete.cases(grid_res[, names(fluxes)])), "of", nrow(grid_res), "\n")

## 3. R PER ROW AND SCENARIO ---------------------------------------------------
dat <- Medit_FunCatch |>
  mutate(YEAR = as.numeric(YEAR), N = TOTAL_NUMBER_IN_THE_HAUL, m_bar = MASS_IND,
         row_id = row_number()) |>
  filter(is.finite(m_bar), m_bar > 0, is.finite(N), N >= 1) |>
  left_join(sp_tab |> dplyr::select(SPECIES, W_lo, W_hi), by = "SPECIES") |>
  mutate(W_lo = pmin(W_lo, m_bar / 2), W_hi = pmax(W_hi, m_bar * 2))
years <- sort(unique(dat$YEAR))

sd_by_year <- function(from, to) {
  s <- from + (to - from) * (years - min(years)) / (max(years) - min(years)); s[match(dat$YEAR, years)] }
n <- nrow(dat)
scen <- c(
  setNames(lapply(SD_CONST, function(s) list(shape = "lnorm", sd = rep(s, n))), paste0("constant_", SD_CONST)),
  list(decreasing = list(shape = "lnorm", sd = sd_by_year(SD_START, SD_END)),
       increasing = list(shape = "lnorm", sd = sd_by_year(SD_END, SD_START)),
       # STEP 2: a second shape, log-uniform between the bounds (no sd)
       loguniform = list(shape = "loguniform", sd = rep(NA_real_, n))))

u_pts <- (seq_len(K_POINTS) - 0.5) / K_POINTS
R_species <- function(d, g, sd_row, flux, shape) {
  ok <- is.finite(g[[flux]]) & g[[flux]] > 0
  if (sum(ok) < 3) return(rep(1, nrow(d)))
  f <- function(m) exp(approx(log(g$M[ok]), log(g[[flux]][ok]), xout = log(m), rule = 2)$y)
  if (shape == "lnorm") {
    mu <- log(d$m_bar) - sd_row^2 / 2
    pa <- pnorm((log(d$W_lo) - mu) / sd_row); pb <- pnorm((log(d$W_hi) - mu) / sd_row)
    P  <- pa + outer(pb - pa, u_pts); P <- pmin(pmax(P, 1e-12), 1 - 1e-12)
    m  <- exp(mu + sd_row * qnorm(P)); m <- pmin(pmax(m, d$W_lo), d$W_hi)
  } else {
    m <- exp(log(d$W_lo) + outer(log(d$W_hi) - log(d$W_lo), u_pts))
  }
  m <- m * (d$m_bar / rowMeans(m))                          # keep the mean mass = B/N
  R <- rowMeans(matrix(f(m), nrow = nrow(m))) / f(d$m_bar)
  R[!is.finite(R) | d$N == 1] <- 1; R }

res <- list(); R_cols <- list()
sp_idx <- split(seq_len(n), dat$SPECIES)
for (sc in names(scen)) for (fx in names(fluxes)) {
  R <- rep(1, n)
  for (sp in names(sp_idx)) {
    idx <- sp_idx[[sp]]; g <- grid_res[grid_res$SPECIES == sp, ]
    if (nrow(g) == 0) next
    R[idx] <- R_species(dat[idx, ], g, scen[[sc]]$sd[idx], fx, scen[[sc]]$shape) }
  R_cols[[paste("R", sc, fx, sep = "_")]] <- R
  fl <- dat$N * dat[[fluxes[[fx]]]]
  eq <- tapply(fl, dat$YEAR, sum, na.rm = TRUE)
  sm <- tapply(fl * R, dat$YEAR, sum, na.rm = TRUE)
  res[[paste(sc, fx)]] <- tibble(scenario = sc, flux = fx, year = years, ratio = as.numeric(sm / eq))
  cat("done:", sc, fx, "\n") }
res <- bind_rows(res)

## 4. EXPORT R PER ROW (for the downstream scripts 04-07) ----------------------
key_cols <- intersect(c("row_id", "HEX_ID", "HAUL_NUMBER", "YEAR", "MONTH", "HAULING_TIME", "SPECIES"), names(dat))
R_out <- bind_cols(dat |> dplyr::select(all_of(key_cols)), as_tibble(R_cols))
saveRDS(R_out, OUT_R)
cat("R per row saved in", OUT_R, "(", nrow(R_out), "rows,", length(R_cols), "columns of R )\n")

## 5. RESULTS -----------------------------------------------------------------
summ <- res |> group_by(flux, scenario) |>
  summarise(mean_ratio = mean(ratio),
            slope_log_ratio_per_year = unname(coef(lm(log(ratio) ~ year))[2]),
            change_over_period_pct = 100 * (exp(slope_log_ratio_per_year * (max(year) - min(year))) - 1),
            .groups = "drop")
write.csv(summ, OUT_TAB, row.names = FALSE)
cat("\nCommunity flux, simulated sizes / equal sizes (slope 0 = trends unchanged):\n")
print(summ, n = Inf)

p <- ggplot(res, aes(year, ratio, colour = scenario)) +
  geom_line() + geom_hline(yintercept = 1, lty = 2) + facet_wrap(~ flux) +
  labs(x = NULL, y = "Community flux: simulated / equal sizes", colour = NULL) + theme_minimal()
print(p)
