#### FLUXGLOB -- ONE script for everything after the Fig 3 script ----
#
# HOW TO USE
#   1. Run your Fig 3 script. It must leave these objects in memory:
#        FLUXGLOB_final, FLUX_years, Flux_z, Recent_summary, last_years
#   2. Run this script from top to bottom (source() it, or run it block by block the first time).
#   Slow steps are cached in Outputs/FLUXGLOB/dat_proc/cache. Set FORCE <- TRUE to recompute them.
#
# CONTENTS
#    1  Haul x species biomass table
#    2  Rarefied beta diversity per ecoregion-year (slow, cached)
#    3  Cell-year table, biomass-free responses, ecoregion-year panel
#    4  Functional redundancy: taxonomic vs functional turnover
#    5  Link tests against turnover (circular-shift permutations) + slope-heterogeneity null
#    6  Biomass vs taxonomic turnover: slopes, permutation tests, forest plot
#    7  Decomposition of flux change, per flux (biomass vs composition)
#    8  Elasticity (flux ~ biomass) with bootstrap + scenario curves (supplement)
#    9  Change per ecoregion + FIGURE 4A (flux change vs biomass change)
#   10  Abundance / body size / composition decomposition (FIGURE 4B), intervals, combined FIGURE 4
#   11  Monte Carlo over the bioenergetic rate parameters
#
# NAMES: the ecoregion-year table is called ey_panel / ey2 (NOT 'panel'), objects from different steps
# no longer overwrite each other, and map / select / compact are forced to purrr / dplyr versions.

library(tidyverse) ; library(sf) ; library(betapart) ; library(pbapply) ; library(patchwork) ; library(Matrix)
map <- purrr::map ; select <- dplyr::select ; compact <- purrr::compact ; filter <- dplyr::filter

## 0. SETTINGS ------------------------------------------------------------------------------------
need <- c("FLUXGLOB_final", "FLUX_years", "Flux_z", "Recent_summary", "last_years")
fig3_file <- "Outputs/FLUXGLOB/dat_proc/FLUXGLOB_fig3_objects.RData"          # written by the Fig 3 script
if (!all(vapply(need, exists, logical(1))) && file.exists(fig3_file)) load(fig3_file)   # fresh session: load them
if (!all(vapply(need, exists, logical(1)))) stop("Run the Fig 3 script first: missing ", paste(need[!vapply(need, exists, logical(1))], collapse = ", "))

FORCE      <- FALSE   # TRUE = ignore the cache and recompute everything
N_ITER     <- 50      # rarefaction iterations per ecoregion-year
N_PERM     <- 2000    # permutations, link tests
N_PERM_BIO <- 3000    # permutations, biomass-turnover test
N_BOOT     <- 1000    # bootstrap draws (elasticities, intervals)
N_MC       <- 300     # Monte Carlo draws, rate parameters
RUN_MC     <- TRUE    # FALSE = skip section 11
FIT_ON_ALL <- FALSE   # Figure 4A line: FALSE = fit on ecoregions with matched cells only (n = 30);
                      #                 TRUE  = fit on every ecoregion with an estimate (matched + fallback)

out_dir   <- "Outputs/FLUXGLOB"            # figures (Figure_4.png, Figure_S4-S7.png) go here, next to Figure_1-3
proc_dir  <- file.path(out_dir, "dat_proc")                         # caches, results (.rds) and tables
cache_dir <- file.path(proc_dir, "cache")
dpi_fig   <- 300                                                    # resolution of the PNG figures
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
cached <- function(name, expr) {                       # compute once, then reload from disk
  f <- file.path(cache_dir, paste0(name, ".rds"))
  if (file.exists(f) && !FORCE) { message("  [cache] ", name) ; return(readRDS(f)) }
  out <- force(expr) ; saveRDS(out, f) ; out
}

region_breaks <- c(0, 9, 22, 26, 29, 31, 38)            # same grouping as Figs 1-3
region_labels <- c("Eastern Pacific", "Western Atlantic", "Eastern Atlantic", "North & Baltic Sea", "Barents Sea", "Mediterranean Sea")
region_fill   <- setNames(c("#264653", "#2a9d8f", "#8ab17d", "#e9c46a", "#f4a261", "#e76f51"), region_labels)
add_region <- \(df) mutate(df, Region = cut(ID_Fig1, region_breaks, labels = region_labels))
elemental  <- c("Carbon production", "Nitrogen excretion", "Phosphorus excretion")

###############################################################################
## 1. HAUL x SPECIES BIOMASS TABLE (same species set as the fluxes) --------------
###############################################################################
message("== 1. hauls_b")
hauls_b <- FLUXGLOB_final |> st_drop_geometry() |>
  filter(Num > 0) |>
  mutate(biom = Weight * Num / Haul_swept_area / (Haul_duration / 60 / 24)) |>
  group_by(ID_Fig1, Year, Haul_ID, Species = Species_FLUXGLOB) |>
  summarise(biom = sum(biom, na.rm = TRUE), .groups = "drop") |>
  filter(biom > 0)

###############################################################################
## 2. RAREFIED BETA DIVERSITY PER ECOREGION-YEAR ---------------------------------
###############################################################################
# Every year rarefied to n_target hauls (years with fewer hauls dropped). Baseline = first n_base retained
# years of the ecoregion; Jaccard turnover / nestedness of every other year vs. that baseline.
# Nest_signed = Nestedness * sign(S - S_base): + richness gain, - richness loss.
message("== 2. rarefied beta (slow the first time)")
panel_beta <- function(id, n_target = 20, n_base = 3, n_iter = N_ITER) {
  d   <- hauls_b |> filter(ID_Fig1 == id)
  n_h <- d |> distinct(Year, Haul_ID) |> count(Year) |> filter(n >= n_target)
  if (nrow(n_h) < n_base + 5) return(NULL)
  d      <- d |> filter(Year %in% n_h$Year)
  spp    <- sort(unique(d$Species))
  hb     <- split(d[c("Species", "biom")], d$Haul_ID)
  hy     <- distinct(d, Year, Haul_ID)
  h_year <- split(hy$Haul_ID, hy$Year)
  years  <- as.numeric(names(h_year))
  base   <- order(years)[seq_len(n_base)]

  one_iter <- function() {
    B <- t(sapply(h_year, function(hh) {
      s <- hb[as.character(hh[sample.int(length(hh), n_target)])]
      v <- tapply(unlist(lapply(s, `[[`, "biom")), unlist(lapply(s, `[[`, "Species")), sum)
      out <- numeric(length(spp)) ; names(out) <- spp ; out[names(v)] <- v ; out
    }))
    pa  <- (B > 0) * 1
    S   <- rowSums(pa)
    p   <- B / rowSums(B)
    H   <- -rowSums(ifelse(p > 0, p * log(p), 0))
    J   <- ifelse(S > 1, H / log(S), NA_real_)                       # Pielou evenness (biomass)
    bp  <- betapart::beta.pair(pa, index.family = "jaccard")
    Jtu <- as.matrix(bp$beta.jtu) ; Jne <- as.matrix(bp$beta.jne)
    tibble(Year = years, S = S, J = J,
           Turnover   = rowMeans(Jtu[, base, drop = FALSE]),
           Nestedness = rowMeans(Jne[, base, drop = FALSE]))
  }
  res <- map_dfr(seq_len(n_iter), \(i) one_iter()) |>
    group_by(Year) |> summarise(across(c(S, J, Turnover, Nestedness), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
  S_base <- mean(res$S[res$Year %in% years[base]])
  J_base <- mean(res$J[res$Year %in% years[base]], na.rm = TRUE)
  res |> filter(!Year %in% years[base]) |>
    mutate(ID_Fig1 = id, dS = S - S_base, Nest_signed = Nestedness * sign(dS),
           S_base = S_base, J_base = J_base, .before = 1)
}
ids_er     <- sort(unique(hauls_b$ID_Fig1))
beta_panel <- cached("beta_panel", { set.seed(1) ; bind_rows(pbapply::pblapply(ids_er, panel_beta)) })

###############################################################################
## 3. CELL-YEAR TABLE, BIOMASS-FREE RESPONSES, ECOREGION-YEAR PANEL -------------
###############################################################################
message("== 3. cell-year table and ecoregion-year panel")
# ONE cell-year table used everywhere (log of the mean over hauls).
# Biomass = abundance x mean individual mass, so lB = lN + lS EXACTLY (lS is defined as lB - lN).
ny <- FLUXGLOB_final |> st_drop_geometry() |>
  filter(Num > 0, Weight > 0) |>
  group_by(Haul_ID, ID_Fig1, Year, cell) |>
  summarise(N = sum(Num) / mean(Haul_swept_area) / (mean(Haul_duration) / 60 / 24), .groups = "drop") |>
  group_by(ID_Fig1, Year, cell) |> summarise(N = mean(N), .groups = "drop")

cy <- FLUX_years |> st_drop_geometry() |>
  group_by(ID_Fig1, Year, cell, Period) |>
  summarise(B = mean(Biomass, na.rm = TRUE), Gc = mean(community_Gc, na.rm = TRUE),
            Fn = mean(community_Fn, na.rm = TRUE), Fp = mean(community_Fp, na.rm = TRUE),
            IcB = mean(Ic_benth, na.rm = TRUE), IcPi = mean(Ic_pisci, na.rm = TRUE),
            IcPl = mean(Ic_plank, na.rm = TRUE), SBT = mean(SBTemp, na.rm = TRUE), .groups = "drop") |>
  left_join(Flux_z |> filter(Flux == "Multifunctionality") |> distinct(ID_Fig1, Year, cell, Multi = Value),
            by = c("ID_Fig1", "Year", "cell")) |>
  left_join(ny, by = c("ID_Fig1", "Year", "cell")) |>
  mutate(across(c(B, Gc, Fn, Fp, IcB, IcPi, IcPl, Multi, N),
                \(x) ifelse(is.finite(x) & x > 0, log(x), NA_real_), .names = "l{.col}")) |>
  mutate(lS = lB - lN, lF = (lGc + lFn + lFp) / 3)                        # lF = elemental flux composite
cy2 <- cy |> filter(is.finite(lB), is.finite(lN), is.finite(lF))

# (a) Residual flux: deviation of log flux from the ecoregion's flux ~ biomass relation, in sigma units
resid_year <- cy |> filter(is.finite(lB)) |> group_by(ID_Fig1) |> filter(n() >= 30) |>
  group_modify(\(d, key) {
    for (v in c("lFn", "lFp", "lGc")) {
      ok <- is.finite(d[[v]]) ; r <- rep(NA_real_, nrow(d))
      r[ok] <- resid(lm(reformulate("lB", v), data = d[ok, ]))
      d[[paste0("res_", v)]] <- r / sd(r, na.rm = TRUE)
    }
    d
  }) |> ungroup() |>
  group_by(ID_Fig1, Year) |> summarise(across(starts_with("res_"), \(x) mean(x, na.rm = TRUE)), .groups = "drop")
bio_year <- cy |> group_by(ID_Fig1, Year) |> summarise(lBio = mean(lB, na.rm = TRUE), .groups = "drop")

# (b) Guild shares of ingestion, standardised within ecoregion
shares <- FLUX_years |> st_drop_geometry() |>
  mutate(Ic_tot = Ic_plank + Ic_benth + Ic_pisci) |> filter(Ic_tot > 0) |>
  group_by(ID_Fig1, Year) |>
  summarise(Plank = mean(Ic_plank / Ic_tot), Pisci = mean(Ic_pisci / Ic_tot), Benth = mean(Ic_benth / Ic_tot), .groups = "drop") |>
  group_by(ID_Fig1) |>
  mutate(across(c(Plank, Pisci, Benth), \(x) as.numeric(scale(x)), .names = "res_{.col}_sh")) |>
  ungroup() |> select(ID_Fig1, Year, ends_with("_sh") & starts_with("res_"))

# (c) Fig 3 multi-fluxes anomaly, for reference (partly biomass-driven)
multi_raw <- Flux_z |> filter(Flux == "Multifunctionality", is.finite(Z)) |>
  group_by(ID_Fig1, Year) |> summarise(Z_Multi_raw = mean(Z), .groups = "drop")

# Ecoregion-year panel. Predictors centred WITHIN ecoregion (slopes = change within ecoregions over time).
ey_panel <- beta_panel |>
  inner_join(resid_year, by = c("ID_Fig1", "Year")) |>
  inner_join(shares,     by = c("ID_Fig1", "Year")) |>
  left_join(multi_raw,   by = c("ID_Fig1", "Year")) |>
  left_join(bio_year,    by = c("ID_Fig1", "Year")) |>
  add_region() |>
  group_by(ID_Fig1) |> filter(n() >= 8) |>
  mutate(Year_c = Year - mean(Year), Turn_w = Turnover - mean(Turnover),
         Nest_w = Nest_signed - mean(Nest_signed), Bio_w = lBio - mean(lBio)) |>
  ungroup() |>
  mutate(Turn_z = as.numeric(scale(Turn_w)), Nest_z = as.numeric(scale(Nest_w)), Year_z = as.numeric(scale(Year_c)))

resp_cols <- c("res_lFn", "res_lFp", "res_lGc", "res_Plank_sh", "res_Pisci_sh", "res_Benth_sh", "Z_Multi_raw")
cat("Ecoregions:", n_distinct(ey_panel$ID_Fig1), " Ecoregion-years:", nrow(ey_panel), "\n")
cat("Gate: correlation of each response with within-ecoregion biomass (biomass-free ones should be ~0)\n")
print(round(sapply(resp_cols, \(r) cor(ey_panel[[r]], ey_panel$Bio_w, use = "complete.obs")), 2))

###############################################################################
## 4. FUNCTIONAL REDUNDANCY: TAXONOMIC vs FUNCTIONAL TURNOVER --------------------
###############################################################################
message("== 4. functional redundancy")
# Functional entity (FE) = feeding mode x body-size class (global quartiles of species median mass).
# FE_turn is ALWAYS far below Tax_turn (about 16 FEs vs hundreds of species). The informative comparison is
# FE_turn vs FE_turn_null (FE labels randomly reassigned among species):
#   FE_turn < FE_turn_null: replacement within functional groups; FE_turn > FE_turn_null: across groups.
sp_traits <- FLUXGLOB_final |> st_drop_geometry() |>
  group_by(Species = Species_FLUXGLOB) |>
  summarise(Feeding_mode = first(na.omit(Feeding_mode)), Mass = median(Weight, na.rm = TRUE), .groups = "drop") |>
  filter(!is.na(Feeding_mode), is.finite(Mass), Mass > 0) |>
  mutate(Size_class = cut(log10(Mass), quantile(log10(Mass), 0:4 / 4), include.lowest = TRUE, labels = c("XS", "S", "L", "XL")),
         FE = paste(Feeding_mode, Size_class, sep = "_"))
cat(nrow(sp_traits), "of", n_distinct(hauls_b$Species), "species have traits;", n_distinct(sp_traits$FE), "functional entities\n")

panel_func_beta <- function(id, n_target = 20, n_base = 3, n_iter = N_ITER) {
  d   <- hauls_b |> filter(ID_Fig1 == id, Species %in% sp_traits$Species)
  n_h <- d |> distinct(Year, Haul_ID) |> count(Year) |> filter(n >= n_target)
  if (nrow(n_h) < n_base + 5) return(NULL)
  d     <- d |> filter(Year %in% n_h$Year)
  spp   <- sort(unique(d$Species))
  fe    <- sp_traits$FE[match(spp, sp_traits$Species)]
  fe_lv <- sort(unique(fe))
  if (length(fe_lv) < 3) return(NULL)
  memb   <- function(f) sapply(fe_lv, \(l) as.integer(f == l))
  M      <- memb(fe)
  hs     <- split(d$Species, d$Haul_ID)
  hy     <- distinct(d, Year, Haul_ID)
  h_year <- split(hy$Haul_ID, hy$Year)
  years  <- as.numeric(names(h_year))
  base   <- order(years)[seq_len(n_base)]
  base_mean <- function(m) rowMeans(as.matrix(m)[, base, drop = FALSE])
  one_iter <- function() {
    pa <- t(sapply(h_year, function(hh) as.integer(spp %in% unlist(hs[as.character(hh[sample.int(length(hh), n_target)])]))))
    fo <- (pa %*% M > 0) * 1
    fn <- (pa %*% memb(sample(fe)) > 0) * 1
    bt <- betapart::beta.pair(pa, index.family = "jaccard")
    bo <- betapart::beta.pair(fo, index.family = "jaccard")
    bn <- betapart::beta.pair(fn, index.family = "jaccard")
    tibble(Year = years, Tax_turn = base_mean(bt$beta.jtu), Tax_nest = base_mean(bt$beta.jne),
           FE_turn = base_mean(bo$beta.jtu), FE_nest = base_mean(bo$beta.jne),
           FE_turn_null = base_mean(bn$beta.jtu), FE_nest_null = base_mean(bn$beta.jne),
           S = rowSums(pa), FE_S = rowSums(fo))
  }
  map_dfr(seq_len(n_iter), \(i) one_iter()) |>
    group_by(Year) |> summarise(across(everything(), mean), .groups = "drop") |>
    filter(!Year %in% years[base]) |> mutate(ID_Fig1 = id, .before = 1)
}
func_beta <- cached("func_beta", { set.seed(2) ; bind_rows(pbapply::pblapply(ids_er, panel_func_beta)) })

er_func <- func_beta |> group_by(ID_Fig1) |>
  summarise(across(c(Tax_turn, FE_turn, FE_turn_null, Tax_nest, FE_nest, FE_nest_null, S, FE_S), mean),
            n_years = n(), .groups = "drop") |>
  mutate(Below_null = FE_turn_null - FE_turn)
print(er_func, n = 40)
print(er_func |> summarise(med_Tax = median(Tax_turn), med_FE = median(FE_turn), med_FE_null = median(FE_turn_null),
                           prop_below_null = mean(FE_turn < FE_turn_null)))
print(wilcox.test(er_func$FE_turn, er_func$FE_turn_null, paired = TRUE))

red_er <- func_beta |> mutate(Diff = FE_turn - FE_turn_null) |> group_by(ID_Fig1) |>
  summarise(med = median(Diff), lo = quantile(Diff, .25), hi = quantile(Diff, .75), .groups = "drop")
Figure_SI_redundancy <- ggplot(red_er, aes(med, factor(ID_Fig1, levels = rev(sort(unique(ID_Fig1)))))) +
  geom_vline(xintercept = 0, lty = 2) + geom_pointrange(aes(xmin = lo, xmax = hi)) + theme_classic() +
  labs(x = "Functional turnover minus random-label expectation\n(< 0: species replaced within functional groups)", y = "Ecoregion")
ggsave(file.path(out_dir, "Figure_S6.png"), Figure_SI_redundancy, width = 6, height = 8, dpi = dpi_fig)       # functional redundancy

###############################################################################
## 5. LINK TESTS (circular-shift permutations) + SLOPE-HETEROGENEITY NULL --------
###############################################################################
message("== 5. link tests")
ey2 <- ey_panel |>
  inner_join(select(func_beta, ID_Fig1, Year, Tax_turn, FE_turn), by = c("ID_Fig1", "Year")) |>
  group_by(ID_Fig1) |> mutate(Tax_w = Tax_turn - mean(Tax_turn), FE_w = FE_turn - mean(FE_turn)) |> ungroup() |>
  mutate(Tax_z = as.numeric(scale(Tax_w)), FE_z = as.numeric(scale(FE_w))) |>
  arrange(ID_Fig1, Year)

# Mean within-ecoregion slope of y on x (with a year term). Null: each ecoregion's response series is
# rotated by a random lag: keeps its trend and autocorrelation, breaks the alignment with x.
mean_slope <- function(d, y, x)
  mean(vapply(split(d, d$ID_Fig1), \(g) unname(coef(lm(reformulate(c(x, "Year_z"), y), data = g))[2]), numeric(1)), na.rm = TRUE)
median_slope <- function(d, y, x)
  median(vapply(split(d, d$ID_Fig1), \(g) unname(coef(lm(reformulate(c(x, "Year_z"), y), data = g))[2]), numeric(1)), na.rm = TRUE)
rot <- function(d, resp)
  d |> group_by(ID_Fig1) |>
  mutate(.y = { y <- .data[[resp]] ; k <- sample.int(length(y) - 1, 1) ; c(tail(y, -k), head(y, k)) }) |> ungroup()

link_test <- cached("link_test", {
  set.seed(3)
  expand_grid(response = c(resp_cols, "Bio_w"), x = c("Tax_z", "FE_z")) |>
    mutate(out = map2(response, x, function(r, x) {
      obs  <- mean_slope(ey2, r, x)
      null <- replicate(N_PERM, mean_slope(rot(ey2, r), ".y", x))
      tibble(mean_slope = obs, null_sd = sd(null), p_perm = (1 + sum(abs(null) >= abs(obs))) / (1 + length(null)))
    })) |> unnest(out) |> mutate(p_adj = p.adjust(p_perm, "BH"))
})
print(link_test, n = 20)

# Is the spread of ecoregion-specific turnover slopes larger than trending series alone produce?
slope_sd <- function(d, y) {
  s <- d |> group_by(ID_Fig1) |>
    group_map(\(g, k) coef(lm(reformulate(c("Turn_z", "Year_z"), y), data = g))["Turn_z"])
  sd(unlist(s), na.rm = TRUE)
}
het_null <- cached("het_null", {
  set.seed(9)
  map_dfr(resp_cols, function(r) {
    obs  <- slope_sd(ey2, r)
    null <- replicate(300, slope_sd(rot(ey2, r), ".y"))
    tibble(response = r, obs_sd = obs, null_mean = mean(null), null_q95 = quantile(null, .95),
           p_perm = (1 + sum(null >= obs)) / (1 + length(null)))
  })
})
print(het_null)

###############################################################################
## 6. BIOMASS vs TAXONOMIC TURNOVER ----------------------------------------------
###############################################################################
message("== 6. biomass vs turnover")
bio_obs   <- mean_slope(ey2, "Bio_w", "Tax_z")
bio_null  <- cached("bio_null",   { set.seed(4) ; replicate(N_PERM_BIO, mean_slope(rot(ey2, "Bio_w"), ".y", "Tax_z")) })
bio_obs_m <- median_slope(ey2, "Bio_w", "Tax_z")
bio_null_m <- cached("bio_null_m", { set.seed(5) ; replicate(N_PERM_BIO, median_slope(rot(ey2, "Bio_w"), ".y", "Tax_z")) })
cat("MEAN slope:", round(bio_obs, 3), " z =", round(bio_obs / sd(bio_null), 1),
    " p =", (1 + sum(abs(bio_null) >= abs(bio_obs))) / (1 + length(bio_null)), "\n")
cat("MEDIAN slope:", round(bio_obs_m, 3), " z =", round(bio_obs_m / sd(bio_null_m), 1),
    " p =", (1 + sum(abs(bio_null_m) >= abs(bio_obs_m))) / (1 + length(bio_null_m)), "\n")
cat("exp(mean slope) - 1 =", round(exp(bio_obs) - 1, 3), " (1 SD of turnover =", round(sd(ey2$Tax_w), 3), "Jaccard units)\n")

# Per-ecoregion slopes; uncertainty = SD of the slope over ALL circular shifts of the biomass series
er_slopes <- ey2 |> group_by(ID_Fig1) |>
  group_modify(\(g, k) {
    g <- arrange(g, Year)
    m <- lm(Bio_w ~ Tax_z + Year_z, data = g)
    if (is.na(coef(m)["Tax_z"])) return(tibble())
    y <- g$Bio_w ; n <- length(y)
    sh <- vapply(seq_len(n - 1), function(j) {
      g$.y <- c(tail(y, -j), head(y, j))
      unname(coef(lm(.y ~ Tax_z + Year_z, data = g))["Tax_z"])
    }, numeric(1))
    tibble(slope = unname(coef(m)["Tax_z"]), se_perm = sd(sh, na.rm = TRUE), n_years = n)
  }) |> ungroup() |> left_join(distinct(ey2, ID_Fig1, Region), by = "ID_Fig1")
slope_med <- median(er_slopes$slope)
cat("Negative slopes:", sum(er_slopes$slope < 0), "of", nrow(er_slopes), "\n")
print(binom.test(sum(er_slopes$slope < 0), nrow(er_slopes)))
loo_slope <- map_dbl(unique(ey2$ID_Fig1), \(id) mean_slope(filter(ey2, ID_Fig1 != id), "Bio_w", "Tax_z"))
cat("Leave-one-ecoregion-out mean slope range:", round(range(loo_slope), 3), "\n")
print(er_slopes |> arrange(slope) |> head(8))

# FOREST PLOT (main text candidate), grouped by region
to_pct <- \(x) 100 * (exp(x) - 1)
pooled <- tibble(est = c(bio_obs_m, bio_obs),
                 lo  = c(bio_obs_m - 1.96 * sd(bio_null_m), bio_obs - 1.96 * sd(bio_null)),
                 hi  = c(bio_obs_m + 1.96 * sd(bio_null_m), bio_obs + 1.96 * sd(bio_null)),
                 y_lab = c("Median", "Mean"), Region = "All ecoregions", Type = "Pooled")
fp <- er_slopes |>
  transmute(est = slope, lo = slope - 1.96 * se_perm, hi = slope + 1.96 * se_perm,
            y_lab = as.character(ID_Fig1), Region = as.character(Region), Type = "Ecoregion") |>
  bind_rows(pooled) |>
  mutate(Region = factor(Region, levels = c(region_labels, "All ecoregions")),
         y_lab  = factor(y_lab, levels = c(rev(as.character(sort(unique(er_slopes$ID_Fig1)))), "Median", "Mean")),
         Class  = case_when(hi < 0 ~ "Negative", lo > 0 ~ "Positive", TRUE ~ "Not distinguishable from 0"),
         across(c(est, lo, hi), to_pct))
Figure_forest <- ggplot(fp, aes(est, y_lab, colour = Class, shape = Type)) +
  geom_vline(xintercept = 0, lty = 2) +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = .5) + geom_point(aes(size = Type)) +
  scale_colour_manual(values = c("Negative" = "#C8102E", "Positive" = "#2C7FB8", "Not distinguishable from 0" = "grey55")) +
  scale_shape_manual(values = c(Ecoregion = 16, Pooled = 18)) +
  scale_size_manual(values = c(Ecoregion = 2, Pooled = 4), guide = "none") +
  facet_grid(Region ~ ., scales = "free_y", space = "free_y", switch = "y") +
  coord_cartesian(xlim = c(-100, 150)) + theme_classic() +
  theme(strip.placement = "outside", strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 0, hjust = 1), panel.spacing = unit(.3, "lines")) +
  labs(x = "Change in fish biomass per +1 SD of taxonomic turnover (%)", y = NULL, colour = NULL, shape = NULL)
ggsave(file.path(out_dir, "Figure_S4.png"), Figure_forest, width = 7, height = 9, dpi = dpi_fig)             # biomass vs turnover, by ecoregion

# SUPPLEMENT: raw data with fitted lines, and the permutation null
pA_si <- ggplot(ey2, aes(Tax_z, Bio_w, group = ID_Fig1, colour = Region)) +
  geom_point(colour = "grey70", alpha = .2, size = .8) +
  geom_smooth(method = "lm", se = FALSE, linewidth = .5, show.legend = FALSE) +
  geom_hline(yintercept = 0, lty = 3) + geom_vline(xintercept = 0, lty = 3) +
  geom_abline(intercept = 0, slope = slope_med, linewidth = 1.2) + geom_abline(intercept = 0, slope = bio_obs, linewidth = .8, lty = 2) +
  scale_colour_manual(values = region_fill) +
  coord_cartesian(xlim = c(-3, 3), ylim = c(-2.5, 2.5)) + theme_classic() +
  labs(x = "Taxonomic turnover vs. baseline (SD, within ecoregion)", y = "Biomass anomaly (log, within ecoregion)")
pC_si <- ggplot(tibble(null = bio_null), aes(null)) + geom_histogram(bins = 40, fill = "grey80", colour = "white") +
  geom_vline(xintercept = bio_obs, colour = "firebrick", linewidth = 1) + theme_classic() +
  labs(x = "Mean slope under circular-shift null", y = "Count")
ggsave(file.path(out_dir, "Figure_S5.png"), (pA_si | pC_si) + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A"),
       width = 11, height = 4.5, dpi = dpi_fig)                                                              # raw data + permutation null

###############################################################################
## 7. DECOMPOSITION OF FLUX CHANGE, PER FLUX (biomass vs composition) ------------
###############################################################################
message("== 7. decomposition per flux")
# dLogF = beta * dLogB + residual, beta = within-cell elasticity of flux to TOTAL biomass,
# on cells sampled in BOTH periods (so changes of survey footprint cannot masquerade as change).
flux_vars <- c("Carbon production" = "lGc", "Nitrogen excretion" = "lFn", "Phosphorus excretion" = "lFp",
               "Benthivory" = "lIcB", "Piscivory" = "lIcPi", "Planktivory" = "lIcPl", "Multi-fluxes index" = "lMulti")

elig <- cy |> group_by(ID_Fig1, cell) |>
  summarise(n_obs = n(), rec = any(Period == "Recent"), his = any(Period == "Historical"), .groups = "drop") |>
  group_by(ID_Fig1) |>
  summarise(cells_total = n(), cells_both = sum(rec & his), cells_ok = sum(rec & his & n_obs >= 3), .groups = "drop") |>
  left_join(cy |> group_by(ID_Fig1) |>
              summarise(n_years = n_distinct(Year), n_recent_years = n_distinct(Year[Period == "Recent"]), .groups = "drop"), by = "ID_Fig1")
print(elig, n = 40)                                           # why an ecoregion may be missing below

decomp_all <- function(d, min_obs = 3, min_cells = 3) {
  map_dfr(names(flux_vars), function(f) {
    v  <- flux_vars[[f]]
    dd <- d |> filter(is.finite(.data[[v]]), is.finite(lB)) |> group_by(cell) |>
      filter(n() >= min_obs, any(Period == "Recent"), any(Period == "Historical")) |> ungroup()
    if (n_distinct(dd$cell) < min_cells) return(NULL)
    dd   <- dd |> group_by(cell) |> mutate(v_dm = .data[[v]] - mean(.data[[v]]), B_dm = lB - mean(lB)) |> ungroup()
    beta <- unname(coef(lm(v_dm ~ 0 + B_dm, data = dd)))
    r2   <- 1 - sum(resid(lm(v_dm ~ 0 + B_dm, data = dd))^2) / sum(dd$v_dm^2)
    cd <- dd |> group_by(cell, Period) |> summarise(v = mean(.data[[v]]), B = mean(lB), .groups = "drop") |>
      pivot_wider(names_from = Period, values_from = c(v, B)) |>
      mutate(dV = v_Recent - v_Historical, dB = B_Recent - B_Historical, dBio = beta * dB, dRes = dV - dBio)
    tibble(Flux = f, n_cells = nrow(cd), beta = beta, R2_within = r2,
           dLogB = mean(cd$dB), dLogF = mean(cd$dV), Bio_part = mean(cd$dBio), Comp_part = mean(cd$dRes))
  })
}
decomp <- cached("decomp", bind_rows(pbapply::pblapply(sort(unique(cy$ID_Fig1)), \(id) {
  out <- decomp_all(filter(cy, ID_Fig1 == id))
  if (nrow(out) == 0) NULL else mutate(out, ID_Fig1 = id, .before = 1)
}))) |> mutate(Flux = factor(Flux, levels = names(flux_vars)))
cat("Ecoregions decomposed:", n_distinct(decomp$ID_Fig1), " Missing:", paste(setdiff(1:38, decomp$ID_Fig1), collapse = ", "), "\n")
print(decomp |> group_by(Flux) |> summarise(n_ER = n(), median_beta = median(beta), median_R2_within = median(R2_within)))

###############################################################################
## 8. ELASTICITY WITH BOOTSTRAP + SCENARIO CURVES (supplement) -------------------
###############################################################################
message("== 8. elasticity bootstrap")
# beta = sum(Sxy) / sum(Sxx) over cells (within-cell demeaned); bootstrap resamples cells.
cell_stats <- function(d, v, min_obs = 3) {
  d |> filter(is.finite(.data[[v]]), is.finite(lB)) |> group_by(cell) |>
    filter(n() >= min_obs, any(Period == "Recent"), any(Period == "Historical")) |>
    mutate(x = lB - mean(lB), y = .data[[v]] - mean(.data[[v]])) |>
    summarise(Sxy = sum(x * y), Sxx = sum(x^2), .groups = "drop")
}
beta_pool <- cached("beta_pool", {
  set.seed(5)
  er_ids <- sort(unique(cy$ID_Fig1))
  bd <- map(set_names(names(flux_vars)), function(f) {
    v <- flux_vars[[f]]
    out <- map(er_ids, function(id) {
      cs <- cell_stats(filter(cy, ID_Fig1 == id), v)
      if (nrow(cs) < 3) return(NULL)
      c(sum(cs$Sxy) / sum(cs$Sxx),
        replicate(N_BOOT, { i <- sample.int(nrow(cs), replace = TRUE); sum(cs$Sxy[i]) / sum(cs$Sxx[i]) }))
    })
    names(out) <- er_ids
    compact(out)
  })
  # Pooled elasticity: median across ecoregions; each draw resamples ecoregions as well as cells
  pool_beta <- function(fluxes) {
    er_common <- Reduce(intersect, map(bd[fluxes], names))
    M   <- Reduce(`+`, map(bd[fluxes], \(l) do.call(rbind, l[er_common]))) / length(fluxes)
    est <- M[, 1] ; D <- M[, -1, drop = FALSE]
    md  <- map_dbl(seq_len(ncol(D)), \(b) median(D[sample.int(nrow(D), replace = TRUE), b]))
    tibble(beta = median(est), beta_lo = unname(quantile(md, .025)), beta_hi = unname(quantile(md, .975)), n_ER = length(er_common))
  }
  groups <- list("Elemental (C, N, P)" = elemental, "Benthivory" = "Benthivory", "Piscivory" = "Piscivory", "Planktivory" = "Planktivory")
  imap_dfr(groups, \(f, nm) mutate(pool_beta(f), Group = nm, .before = 1))
})
print(beta_pool)

# Observed range of within-cell biomass declines (where beta is not an extrapolation)
dev_b    <- cy |> filter(is.finite(lB)) |> group_by(ID_Fig1, cell) |> filter(n() >= 3) |> mutate(dev = lB - mean(lB)) |> ungroup()
declines <- dev_b$dev[dev_b$dev < 0]
q90_loss <- unname(100 * (1 - exp(quantile(declines, .10))))
cat("Within-cell biomass declines: median", round(unname(100 * (1 - exp(quantile(declines, .50))))), "%; 90% are below", round(q90_loss), "%\n")

scen <- beta_pool |> crossing(decline = c(.10, .25, .50)) |>
  mutate(est = 100 * ((1 - decline)^beta - 1), lo = 100 * ((1 - decline)^beta_hi - 1),
         hi = 100 * ((1 - decline)^beta_lo - 1), proportional = -100 * decline)
print(scen |> select(Group, decline, est, lo, hi, proportional), n = 20)
grid <- beta_pool |> crossing(decline = seq(0, .6, .01)) |>
  mutate(x = 100 * decline, est = 100 * ((1 - decline)^beta - 1), lo = 100 * ((1 - decline)^beta_hi - 1),
         hi = 100 * ((1 - decline)^beta_lo - 1), prop = -100 * decline)
grp_cols <- c("Elemental (C, N, P)" = "#2C7FB8", "Benthivory" = "#E08A1E", "Piscivory" = "#7F8C99", "Planktivory" = "#A24FBF")
Figure_SI_scenarios <- ggplot(grid, aes(x)) +
  { if (q90_loss < 60) annotate("rect", xmin = q90_loss, xmax = 60, ymin = -Inf, ymax = Inf, fill = "grey93") } +
  geom_line(aes(y = prop), lty = 2) +
  geom_ribbon(aes(ymin = lo, ymax = hi, fill = Group), alpha = .25) + geom_line(aes(y = est, colour = Group), linewidth = 1) +
  scale_colour_manual(values = grp_cols) + scale_fill_manual(values = grp_cols) +
  coord_cartesian(xlim = c(0, 60), ylim = c(-60, 0)) + theme_classic() +
  labs(x = "Loss of fish biomass (%)", y = "Change in flux (%)", colour = NULL, fill = NULL)
ggsave(file.path(out_dir, "Figure_S7.png"), Figure_SI_scenarios, width = 6, height = 4.5, dpi = dpi_fig)    # scenarios

###############################################################################
## 9. CHANGE PER ECOREGION + FIGURE 4A -------------------------------------------
###############################################################################
message("== 9. change per ecoregion and Figure 4A")
# Change recent - historical (log scale) in biomass (B), abundance (N), mean size (S) and the elemental flux composite (F).
#  Tier 'matched'  : cells sampled in both periods, >= 3 years per cell, >= 3 cells (the main estimate)
#  Tier 'fallback' : fewer matched cells or years: cells in both periods (any number), else ecoregion means
cell_diffs <- function(d, strict = TRUE) {
  d <- d |> filter(is.finite(lB), is.finite(lN), is.finite(lF))
  if (strict) d <- d |> group_by(cell) |> filter(n() >= 3) |> ungroup()
  if (nrow(d) == 0 || !all(c("Recent", "Historical") %in% d$Period)) return(NULL)
  d |> group_by(cell, Period) |> summarise(across(c(lB, lN, lS, lF), mean), .groups = "drop") |>
    pivot_wider(names_from = Period, values_from = c(lB, lN, lS, lF)) |> drop_na() |>
    transmute(cell, dB = lB_Recent - lB_Historical, dN = lN_Recent - lN_Historical,
              dS = lS_Recent - lS_Historical, dF = lF_Recent - lF_Historical)
}
delta_er <- function(d, strict = TRUE) {
  d <- d |> filter(is.finite(lB), is.finite(lN), is.finite(lF))
  if (nrow(d) == 0 || !all(c("Recent", "Historical") %in% d$Period)) return(NULL)
  cd_ <- cell_diffs(d, strict)
  if (!is.null(cd_) && nrow(cd_) > 0)
    return(tibble(dLogB = mean(cd_$dB), dLogN = mean(cd_$dN), dLogS = mean(cd_$dS), dLogF = mean(cd_$dF),
                  n_cells = nrow(cd_), method = if (strict) "matched cells" else "cells in both periods"))
  if (strict) return(NULL)
  pm <- d |> group_by(Period) |> summarise(across(c(lB, lN, lS, lF), mean), .groups = "drop") |> arrange(Period)
  tibble(dLogB = pm$lB[2] - pm$lB[1], dLogN = pm$lN[2] - pm$lN[1], dLogS = pm$lS[2] - pm$lS[1],
         dLogF = pm$lF[2] - pm$lF[1], n_cells = n_distinct(d$cell), method = "ecoregion means")
}
matched_ids <- decomp |> filter(Flux %in% elemental) |> count(ID_Fig1) |> filter(n == length(elemental)) |> pull(ID_Fig1)
cy2_split   <- split(cy2, cy2$ID_Fig1)
delta <- map_dfr(sort(unique(cy2$ID_Fig1)), function(id) {
  is_m <- id %in% matched_ids
  out  <- delta_er(cy2_split[[as.character(id)]], strict = is_m)
  if (is.null(out)) NULL else mutate(out, ID_Fig1 = id, Tier = if (is_m) "matched" else "fallback", .before = 1)
}) |> add_region()
tier   <- setNames(delta$Tier, delta$ID_Fig1)
dat_er <- filter(delta, Tier == "matched")
extra  <- filter(delta, Tier == "fallback")
missing_er <- setdiff(1:38, delta$ID_Fig1)                    # no recent or no historical data at all
cat("Matched:", nrow(dat_er), " Fallback:", nrow(extra), " No estimate (plotted at 0,0):", missing_er, "\n")
print(extra |> select(ID_Fig1, Region, n_cells, method, dLogB, dLogF))

bp        <- filter(beta_pool, Group == "Elemental (C, N, P)")       # within-cell elasticity (for the text / caption)
fit_dat   <- if (FIT_ON_ALL) delta else dat_er                       # ecoregions used for the line in Figure 4A
m_between <- lm(dLogF ~ dLogB, data = fit_dat)                       # elasticity of CHANGES among ecoregions
ci_b      <- confint(m_between)["dLogB", ]
cat("Net biomass loss in", sum(dat_er$dLogB < 0), "matched and", sum(extra$dLogB < 0), "fallback ecoregions (for the Results text)\n")
cat("Within-cell elasticity (for the caption):", round(bp$beta, 2), "[", round(bp$beta_lo, 2), ",", round(bp$beta_hi, 2), "]\n")
cat("Between-ecoregion slope (the line in Figure 4A, n =", nrow(fit_dat), "):", round(coef(m_between)[["dLogB"]], 2),
    "[", round(ci_b[[1]], 2), ",", round(ci_b[[2]], 2), "]\n")
cat("Intercept of the between-ecoregion fit:", round(coef(m_between)[[1]], 2), " R2:", round(summary(m_between)$r.squared, 2), "\n")
print(cor.test(fit_dat$dLogB, fit_dat$dLogF, method = "spearman"))
loo_b <- map_dbl(fit_dat$ID_Fig1, \(id) coef(lm(dLogF ~ dLogB, data = filter(fit_dat, ID_Fig1 != id)))[["dLogB"]])
cat("Leave-one-out between-ecoregion slope range:", round(range(loo_b), 2), "\n")
print(MASS::rlm(dLogF ~ dLogB, data = fit_dat))
cat("Sensitivity: slope on matched only =", round(coef(lm(dLogF ~ dLogB, data = dat_er))[["dLogB"]], 2),
    "; on matched + fallback =", round(coef(lm(dLogF ~ dLogB, data = delta))[["dLogB"]], 2), "\n")

# FIGURE 4A. All ecoregions as the same black-outlined filled circle (fill = region); ecoregions without
# an estimate (no recent or no historical data) are placed at (0, 0), as in Fig 3. The line and its 95%
# band are the BETWEEN-ECOREGION fit. The dashed diagonal is the proportional response.
# The panel is NOT forced to a fixed aspect (so that panels A and B have the same height); the angle of the
# "proportional" label follows the real on-screen slope (geomtextpath) or an assumed panel shape (fallback).
pts <- bind_rows(select(delta, ID_Fig1, Region, dLogB, dLogF),
                 tibble(ID_Fig1 = missing_er, dLogB = 0, dLogF = 0) |> add_region())
pct_lab <- \(r) ifelse(r == 1, "0%", sprintf("%+.0f%%", 100 * (r - 1)))
xr <- range(pts$dLogB) + c(-.15, .15)
yr <- min(pts$dLogF) - .1 + c(0, diff(xr))                     # same span as x: square panel, diagonal exactly 45 degrees
slope_txt <- sprintf("Slope = %.2f [%.2f, %.2f]", coef(m_between)[["dLogB"]], ci_b[[1]], ci_b[[2]])
x_prop <- min(xr[2], yr[2]) * .8
repel_or_text <- function(data) {
  if (requireNamespace("ggrepel", quietly = TRUE)) ggrepel::geom_text_repel(data = data, aes(label = ID_Fig1), size = 5, min.segment.length = 0.1)
  else geom_text(data = data, aes(label = ID_Fig1), vjust = -1, size = 3)
}
theme_fig <- theme_classic() +                              # shared look for panels A and B: framed panels, legend below
  theme(axis.text = element_text(size = 16, colour = "black"), axis.title = element_text(size = 18),
        legend.position = "bottom", legend.text = element_text(size = 14),
        panel.border = element_rect(colour = "black", fill = NA, linewidth = 1), axis.line = element_blank())
# 'proportional' label parallel to the dashed diagonal. geomtextpath (install.packages("geomtextpath")) rotates the
# text with the real on-screen slope, whatever the panel shape. Without it, the angle is computed for an
# ASSUMED panel height / width (panel_hw), which only approximates the layout of the combined figure.
panel_hw <- 1                                                   # panel A is square
prop_label <- if (requireNamespace("geomtextpath", quietly = TRUE)) {
  geomtextpath::geom_textabline(slope = 1, intercept = 0, label = "proportional", size = 5,
                                hjust = .85, vjust = -.4, linetype = 0)
} else {
  annotate("text", x = x_prop, y = x_prop, label = "proportional", size = 5, vjust = -.6,
           angle = atan(panel_hw * diff(xr) / diff(yr)) * 180 / pi)
}
Figure_main <- ggplot(pts, aes(dLogB, dLogF)) +
  annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf, fill = "grey95") +        # net biomass loss
  geom_hline(yintercept = 0, colour = "grey60") + geom_vline(xintercept = 0, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, lty = 2) +                                           # proportional response
  geom_smooth(data = fit_dat, aes(dLogB, dLogF), inherit.aes = FALSE, method = "lm", formula = y ~ x,
              se = TRUE, level = .95, colour = "black", fill = "grey60", alpha = .35, linewidth = .8) +
  geom_point(aes(fill = Region), shape = 21, colour = "black", size = 5, stroke = .6) +
  repel_or_text(pts) +
  prop_label +
  annotate("text", x = xr[2], y = yr[1], hjust = 1, vjust = 0, size = 5, label = slope_txt) +
  scale_fill_manual(values = region_fill, drop = FALSE) +
  scale_x_continuous(breaks = log(c(.5, .75, 1, 2, 4, 8)), labels = pct_lab(c(.5, .75, 1, 2, 4, 8))) +
  scale_y_continuous(breaks = log(c(.5, .75, 1, 1.5, 2, 3, 5, 8)), labels = pct_lab(c(.5, .75, 1, 1.5, 2, 3, 5, 8))) +
  coord_cartesian(xlim = xr, ylim = yr) + theme_fig +
  labs(x = "Change in fish biomass, recent vs. historical",
       y = "Change in elemental fluxes (C production, N and P excretion)", fill = NULL) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE, override.aes = list(size = 5)))
# (panel A is saved only as part of Figure 4, at the end of section 10)       # standalone version: square panel

###############################################################################
## 10. ABUNDANCE / BODY SIZE / COMPOSITION DECOMPOSITION + INTERVALS + FIGURE 4 --
###############################################################################
message("== 10. abundance / size / composition")
# log F ~ log N + log S within cells gives beta_N and beta_S (one pooled pair for all ecoregions). Each
# ecoregion's change in log F is split into beta_N * dLogN (abundance), beta_S * dLogS (body size) and the
# remainder ("other": may include species and trait composition, temperature effects on the rates, non-linearity,
# model and sampling noise, and the approximation of using one pooled pair of elasticities; discuss, do not oversell).
# The three parts ADD UP TO THE ECOREGION'S OWN TOTAL CHANGE (the white dot), not to 100%.
cell_ss <- cy2 |> group_by(ID_Fig1, cell) |> filter(n() >= 3) |>
  mutate(b = lB - mean(lB), a = lN - mean(lN), s = lS - mean(lS), y = lF - mean(lF)) |>
  summarise(Sbb = sum(b^2), Sby = sum(b * y), Saa = sum(a^2), Sas = sum(a * s), Sss = sum(s^2),
            Say = sum(a * y), Ssy = sum(s * y), Syy = sum(y^2), .groups = "drop")
pooled_fit <- function(s) {
  A <- matrix(c(sum(s$Saa), sum(s$Sas), sum(s$Sas), sum(s$Sss)), 2, 2)
  r <- c(sum(s$Say), sum(s$Ssy))
  b <- solve(A, r)
  c(beta_B = sum(s$Sby) / sum(s$Sbb), beta_N = b[[1]], beta_S = b[[2]],
    R2_B = sum(s$Sby)^2 / sum(s$Sbb) / sum(s$Syy), R2_NS = sum(b * r) / sum(s$Syy))
}
est <- pooled_fit(cell_ss)
set.seed(6)
pooled_draws <- t(replicate(N_BOOT, pooled_fit(cell_ss[sample.int(nrow(cell_ss), replace = TRUE), ])))
cat("Pooled within-cell elasticities (flux to biomass, abundance, body size) with 95% bootstrap intervals:\n")
print(round(rbind(estimate = est, apply(pooled_draws, 2, quantile, probs = c(.025, .975))), 3))
cat("Within-cell correlation of log abundance and log mean size:",
    round(sum(cell_ss$Sas) / sqrt(sum(cell_ss$Saa) * sum(cell_ss$Sss)), 2), "\n")

comp <- delta |> mutate(Abundance = unname(est[["beta_N"]]) * dLogN, Size = unname(est[["beta_S"]]) * dLogS,
                        Residual = dLogF - Abundance - Size)
print(comp |> summarise(across(c(dLogF, Abundance, Size, Residual), \(x) round(100 * median(abs(x)), 1))))

# Intervals: resample the cells of each ecoregion, together with the pooled elasticities
cd <- map(set_names(delta$ID_Fig1), \(id) cell_diffs(cy2_split[[as.character(id)]], strict = tier[[as.character(id)]] == "matched"))
qlo <- \(x) 100 * quantile(x, .025, names = FALSE) ; qhi <- \(x) 100 * quantile(x, .975, names = FALSE)
ci_tab <- map_dfr(names(cd), function(id) {
  x <- cd[[id]]
  if (is.null(x) || nrow(x) < 3) return(NULL)                 # intervals need at least 3 cells
  idx <- replicate(N_BOOT, sample.int(nrow(x), replace = TRUE))
  m   <- \(v) colMeans(matrix(v[idx], nrow(x)))
  dN <- m(x$dN) ; dS <- m(x$dS) ; dF <- m(x$dF)
  Ab <- pooled_draws[, "beta_N"] * dN ; Sz <- pooled_draws[, "beta_S"] * dS ; Re <- dF - Ab - Sz
  tibble(ID_Fig1 = as.numeric(id), Total_lo = qlo(dF), Total_hi = qhi(dF), Abundance_lo = qlo(Ab), Abundance_hi = qhi(Ab),
         Size_lo = qlo(Sz), Size_hi = qhi(Sz), Residual_lo = qlo(Re), Residual_hi = qhi(Re))
})
tab_decomp <- comp |> select(ID_Fig1, Tier, n_cells, dLogF, Abundance, Size, Residual) |>
  mutate(across(c(dLogF, Abundance, Size, Residual), \(x) 100 * x)) |>
  left_join(ci_tab, by = "ID_Fig1") |>
  mutate(Total_excludes_0 = Total_lo > 0 | Total_hi < 0, Residual_excludes_0 = Residual_lo > 0 | Residual_hi < 0,
         Total_pct = 100 * (exp(dLogF / 100) - 1))        # same quantity as the y axis of Figure 4A
print(tab_decomp |> mutate(across(where(is.numeric), \(x) round(x))), n = 40)
write_csv(tab_decomp, file.path(proc_dir, "Table_decomposition_intervals.csv"))
cat("Total change distinguishable from 0 in", sum(tab_decomp$Total_excludes_0, na.rm = TRUE), "of", sum(!is.na(tab_decomp$Total_lo)), "ecoregions;",
    "composition/other in", sum(tab_decomp$Residual_excludes_0, na.rm = TRUE), "\n")

# Figure 4B: all 38 ecoregions (* = fallback estimate, n/a = no estimate); white dot = total change (with interval)
comp_full <- tibble(ID_Fig1 = 1:38) |> add_region() |> left_join(select(comp, -Region), by = "ID_Fig1") |>
  mutate(dLogF = ifelse(ID_Fig1 %in% missing_er, 0, dLogF),          # no estimate: white dot at 0, as in panel A
         ypos = 39 - ID_Fig1)                                                # row position: ecoregion 1 at the top (y = 38)
dl <- comp_full |> select(ID_Fig1, Region, ypos, Abundance, Size, Residual) |>
  pivot_longer(c(Abundance, Size, Residual), names_to = "Component", values_to = "value") |>
  mutate(value = 100 * value, Component = factor(Component, levels = c("Abundance", "Size", "Residual")))
ci_plot <- comp_full |> select(ID_Fig1, Region, ypos) |> inner_join(ci_tab, by = "ID_Fig1")
# One frame for the whole panel, as in Fig 3: dotted lines between regions, region names in italics inside the panel
reg_lab <- tibble(label = c("Eastern Pacific", "Western Atlantic", "Eastern Atlantic", "North & Baltic Sea", "Barents Sea", "Mediterranean Sea"),
                  y = 39 - c(9, 22, 26, 29, 31, 38))                  # row of the last ecoregion of each region (1 = bottom)
xlim_b <- c(-85, max(dl$value, ci_plot$Total_hi, 0, na.rm = TRUE) + 8)
Figure_decomp <- ggplot(dl, aes(value, ypos)) +
  scale_y_continuous(breaks = 1:38, labels = 38:1, expand = expansion(add = .6)) +                                          # every layer uses numeric y (row = 39 - ecoregion number); the labels are the ecoregion numbers
  geom_hline(yintercept = 38.5 - c(9, 22, 26, 29, 31), lty = 3) +
  geom_text(data = reg_lab, aes(x = xlim_b[1] + 3, y = y, label = label), inherit.aes = FALSE,
            hjust = 0, fontface = "italic", size = 5) +
  geom_vline(xintercept = 0, lty = 2) +
  geom_col(aes(fill = Component), orientation = "y", width = .7, colour = "black", linewidth = .4, na.rm = TRUE) +
  geom_linerange(data = ci_plot, aes(y = ypos, xmin = Total_lo, xmax = Total_hi), inherit.aes = FALSE, linewidth = .5) +
  geom_point(data = comp_full, aes(100 * dLogF, ypos), inherit.aes = FALSE, shape = 21, fill = "white", size = 5, na.rm = TRUE) +
  scale_fill_manual(values = c(Abundance = "#2C7FB8", Size = "#E08A1E", Residual = "grey65"),
                    labels = c("Abundance", "Body size", "Other")) +
  scale_x_continuous(breaks = 100 * log(c(.5, .75, 1, 1.5, 2, 3)), labels = pct_lab(c(.5, .75, 1, 1.5, 2, 3))) +
  coord_cartesian(xlim = xlim_b) +
  labs(x = "Contribution to change in elemental fluxes", y = NULL, fill = NULL) +
  theme_fig +                                                # same text sizes, frame and legend position as panel A
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

# FIGURE 4: scatter (A) + decomposition (B)
# Panel sizes are set in inches (patchwork applies them to the PANEL area), so the top and bottom frames of A and B
# coincide and A is exactly square (its x and y spans are equal, so the diagonal is 45 degrees).
# 38 rows at 14 pt need a panel height of about 10 in or more.
panel_h <- 10 ; panel_wB <- 7.5      # A is panel_h x panel_h (square); B has the same height and is panel_wB wide
Figure_4 <- (Figure_main | Figure_decomp) +
  plot_layout(widths = unit(c(panel_h, panel_wB), "in"), heights = unit(panel_h, "in")) +
  plot_annotation(tag_levels = "A")
ggsave(file.path(out_dir, "Figure_4.png"), Figure_4, width = panel_h + panel_wB + 4.5, height = panel_h + 3.3, dpi = dpi_fig)    # tall enough for 38 labels at 14 pt

###############################################################################
## 11. MONTE CARLO OVER THE BIOENERGETIC RATE PARAMETERS -------------------------
###############################################################################
if (RUN_MC) {
  message("== 11. Monte Carlo (slow)")
  # ASSUMPTIONS: Fn_Q1/Q3, Fp_Q1/Q3, Gc_Q1/Q3 are the 25th/75th percentiles of each rate given parameter
  # uncertainty (lognormal approx.: sd_log = (log Q3 - log Q1) / 1.349). One multiplicative error per SPECIES,
  # independent across species, shared across C, N and P. Survey abundances and masses taken as given.
  sig_sp <- FLUXGLOB_final |> st_drop_geometry() |>
    transmute(sp = Species_FLUXGLOB, sGc = (log(Gc_Q3) - log(Gc_Q1)) / 1.349,
              sFn = (log(Fn_Q3) - log(Fn_Q1)) / 1.349, sFp = (log(Fp_Q3) - log(Fp_Q1)) / 1.349) |>
    mutate(across(c(sGc, sFn, sFp), \(x) ifelse(is.finite(x) & x >= 0, x, NA_real_))) |>
    group_by(sp) |> summarise(across(c(sGc, sFn, sFp), \(x) median(x, na.rm = TRUE)), .groups = "drop") |>
    mutate(across(c(sGc, sFn, sFp), \(x) ifelse(is.finite(x), x, median(x, na.rm = TRUE))))
  print(summary(select(sig_sp, -sp)))

  cs <- FLUXGLOB_final |> st_drop_geometry() |>
    mutate(sc = Num / Haul_swept_area / (Haul_duration / 60 / 24)) |>
    group_by(ID_Fig1, Year, cell, sp = Species_FLUXGLOB) |>
    summarise(Gc = sum(Gc_mean * sc, na.rm = TRUE), Fn = sum(Fn_mean * sc, na.rm = TRUE), Fp = sum(Fp_mean * sc, na.rm = TRUE), .groups = "drop")
  Hh <- FLUXGLOB_final |> st_drop_geometry() |> distinct(ID_Fig1, Year, cell, Haul_ID) |> count(ID_Fig1, Year, cell, name = "H")
  key_cy <- paste(cy2$ID_Fig1, cy2$Year, cy2$cell)
  ii <- match(paste(cs$ID_Fig1, cs$Year, cs$cell), key_cy) ; jj <- match(cs$sp, sig_sp$sp) ; ok <- !is.na(ii) & !is.na(jj)
  mk <- \(x) sparseMatrix(i = ii[ok], j = jj[ok], x = x[ok], dims = c(nrow(cy2), nrow(sig_sp)))
  M_Gc <- mk(cs$Gc) ; M_Fn <- mk(cs$Fn) ; M_Fp <- mk(cs$Fp)
  Hc <- Hh$H[match(key_cy, paste(Hh$ID_Fig1, Hh$Year, Hh$cell))]
  flux_comp <- function(eG, eN, eP)
    (log(as.numeric(M_Gc %*% eG) / Hc) + log(as.numeric(M_Fn %*% eN) / Hc) + log(as.numeric(M_Fp %*% eP) / Hc)) / 3
  one_v <- rep(1, nrow(sig_sp))
  lF0 <- flux_comp(one_v, one_v, one_v)
  cat("SANITY: rebuilt vs original lF: max |diff| =", signif(max(abs(lF0 - cy2$lF), na.rm = TRUE), 3),
      " median |diff| =", signif(median(abs(lF0 - cy2$lF), na.rm = TRUE), 3), " (should be ~0)\n")

  cid <- as.integer(factor(paste(cy2$ID_Fig1, cy2$cell))) ; keep <- tabulate(cid)[cid] >= 3
  cid_k <- as.integer(factor(cid[keep]))
  dm <- function(x) x - (rowsum(x, cid_k) / tabulate(cid_k))[cid_k]
  bb_ <- dm(cy2$lB[keep]) ; aa_ <- dm(cy2$lN[keep]) ; ss_ <- dm(cy2$lS[keep])
  Sbb_ <- sum(bb_^2) ; A_ <- matrix(c(sum(aa_^2), sum(aa_ * ss_), sum(aa_ * ss_), sum(ss_^2)), 2, 2)
  ids <- as.numeric(names(tier)) ; rows_by_er <- split(seq_len(nrow(cy2)), cy2$ID_Fig1)
  dN <- delta$dLogN[match(ids, delta$ID_Fig1)] ; dS <- delta$dLogS[match(ids, delta$ID_Fig1)] ; dB <- delta$dLogB[match(ids, delta$ID_Fig1)]
  is_matched <- ids %in% dat_er$ID_Fig1

  one_draw <- function() {
    z  <- rnorm(nrow(sig_sp)) ; e <- \(sg) exp(sg * z - sg^2 / 2)
    lF <- flux_comp(e(sig_sp$sGc), e(sig_sp$sFn), e(sig_sp$sFp))
    y  <- dm(lF[keep]) ; r <- c(sum(aa_ * y), sum(ss_ * y)) ; bb <- solve(A_, r)
    dF <- vapply(ids, function(id) {
      d <- cy2_split[[as.character(id)]] ; d$lF <- lF[rows_by_er[[as.character(id)]]]
      delta_er(d, strict = tier[[as.character(id)]] == "matched")$dLogF
    }, numeric(1))
    list(beta = c(beta_B = sum(bb_ * y) / Sbb_, beta_N = bb[[1]], beta_S = bb[[2]],
                  between_slope = cov(dB[is_matched], dF[is_matched]) / var(dB[is_matched])), dF = dF)
  }
  mc_draws <- cached("mc_draws", { set.seed(8) ; pbapply::pblapply(seq_len(N_MC), \(k) one_draw()) })

  res_beta <- do.call(rbind, map(mc_draws, "beta"))
  cat("Parameter-uncertainty intervals for the elasticities and the between-ecoregion slope:\n")
  print(round(rbind(median = apply(res_beta, 2, median), apply(res_beta, 2, quantile, probs = c(.025, .975))), 3))
  dFm   <- do.call(rbind, map(mc_draws, "dF"))
  Resid <- dFm - outer(res_beta[, "beta_N"], dN) - outer(res_beta[, "beta_S"], dS)
  qs    <- \(M, f, ...) apply(M, 2, f, ...)
  param_tab <- tibble(ID_Fig1 = ids, Tier = ifelse(is_matched, "matched", "fallback"),
                      Total_med = 100 * qs(dFm, median), Total_lo = 100 * qs(dFm, quantile, .025), Total_hi = 100 * qs(dFm, quantile, .975),
                      Resid_med = 100 * qs(Resid, median), Resid_lo = 100 * qs(Resid, quantile, .025), Resid_hi = 100 * qs(Resid, quantile, .975)) |>
    mutate(Resid_excludes_0 = Resid_lo > 0 | Resid_hi < 0)
  print(param_tab |> mutate(across(where(is.numeric), \(x) round(x))), n = 40)
  write_csv(param_tab, file.path(proc_dir, "Table_parameter_uncertainty.csv"))
  cat("Median 95% interval width from parameter uncertainty (100 x log ratio): total", round(median(param_tab$Total_hi - param_tab$Total_lo), 1),
      " composition/other", round(median(param_tab$Resid_hi - param_tab$Resid_lo), 1), "\n")
  cat("Composition/other distinguishable from 0 despite parameter uncertainty in", sum(param_tab$Resid_excludes_0), "of", nrow(param_tab), "ecoregions\n")
}

###############################################################################
## END: save the key results -------------------------------------------------------
###############################################################################
saveRDS(list(link_test = link_test, het_null = het_null, er_slopes = er_slopes, decomp = decomp, beta_pool = beta_pool,
             delta = delta, comp = comp, tab_decomp = tab_decomp, pooled_elasticities = est,
             param_tab = if (exists("param_tab")) param_tab else NULL),
        file.path(proc_dir, "FLUXGLOB_master_results.rds"))
message("Done. Figure_4.png and Figure_S4-S7.png are in ", out_dir, "; caches, tables and results are in ", proc_dir)
