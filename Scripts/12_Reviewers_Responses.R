dir.create("Outputs/tests", showWarnings = FALSE, recursive = TRUE)

load("Outputs/dat_proc/Temp_change_slopes.RData")                # gives Slopes
load("Outputs/dat_proc/Medit_FunCatch_without_NA.RData")
d <- Medit_FunCatch_without_NA

## Regions (edit here if you define them differently; numbers are MEDITS GSAs)
reg_A <- c(17, 18, 22)   # Adriatic (17, 18) and Aegean (22)
reg_B <- c(11, 16)       # Sardinia (11) and Sicily / Strait of Sicily (16)

## ------------------------------------------------------------------
## TEST 1. Trade-offs among functions across species and families
## Mass-specific rates (flux per individual divided by individual mass), median per species,
## then median per family. Rates share the same mass and temperature scaling,
## so positive correlations are expected; what matters is whether the SAME taxa top every function.
## ------------------------------------------------------------------
vars <- c("Fn_r", "Fp_r", "Gc_r", "Ic_r")
sp <- d |> filter(is.finite(MASS_IND), MASS_IND > 0) |>
  mutate(Fn_r = Fn_mean / MASS_IND, Fp_r = Fp_mean / MASS_IND,
         Gc_r = Gc_mean / MASS_IND, Ic_r = Ic_mean / MASS_IND) |>
  group_by(FAMILY, SPECIES) |>
  summarise(across(all_of(vars), ~ median(.x, na.rm = TRUE)), n = n(), .groups = "drop")
fam <- sp |> group_by(FAMILY) |>
  summarise(across(all_of(vars), ~ median(.x, na.rm = TRUE)), n_species = n(), .groups = "drop")

cor_tab <- function(df, vars, level) {
  combn(vars, 2, simplify = FALSE) |> map_dfr(function(v) {
    ok <- complete.cases(df[[v[1]]], df[[v[2]]])
    ct <- suppressWarnings(cor.test(df[[v[1]]][ok], df[[v[2]]][ok], method = "spearman"))
    tibble(level = level, var1 = v[1], var2 = v[2], n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
  })
}
t1 <- bind_rows(cor_tab(sp, vars, "species"), cor_tab(fam, vars, "family")) |>
  mutate(p_adj = p.adjust(p, "BH"))
cat("\n=== TEST 1a. Spearman correlations among mass-specific rates ===\n"); print(t1, n = Inf)

## Do the same families top all functions? Top quartile per function, permutation null
top_test <- function(df, vars, q = 0.75, nperm = 10000, seed = 1) {
  df <- df |> drop_na(all_of(vars))
  istop <- sapply(vars, function(v) df[[v]] >= quantile(df[[v]], q))
  obs <- table(factor(rowSums(istop), levels = 0:length(vars)))
  set.seed(seed)
  perm <- replicate(nperm, {
    ip <- apply(istop, 2, sample); tabulate(rowSums(ip) + 1, nbins = length(vars) + 1) })
  exp_mean <- rowMeans(perm)
  p_all <- mean(perm[length(vars) + 1, ] >= obs[length(vars) + 1])
  list(table = tibble(n_functions_in_top = 0:length(vars), observed = as.integer(obs),
                      expected_if_independent = round(exp_mean, 1)),
       n = nrow(df), p_all_functions = p_all,
       families_top_all = df[rowSums(istop) == length(vars), 1, drop = TRUE])
}
tt <- top_test(fam, vars)
cat("\n=== TEST 1b. Families in the top quartile of 0..4 functions (n =", tt$n, "families) ===\n")
print(tt$table); cat("P(as many or more families top for all functions | independence) =", tt$p_all_functions, "\n")
cat("Families in the top quartile for all functions:", paste(tt$families_top_all, collapse = ", "), "\n")
write_csv(t1, "Outputs/tests/test1_function_correlations.csv")
write_csv(tt$table, "Outputs/tests/test1_top_quartile_overlap.csv")

## ------------------------------------------------------------------
## TEST 2. Trend slopes versus position (latitude and longitude), per hexagon
## ------------------------------------------------------------------
hexinfo <- d |> group_by(HEX_ID) |>
  summarise(lat = mean(MEAN_LATITUDE_DEC, na.rm = TRUE), lon = mean(MEAN_LONGITUDE_DEC, na.rm = TRUE),
            GSA = as.numeric(as.character(names(sort(table(GSA), decreasing = TRUE))[1])), .groups = "drop") |>
  mutate(HEX_ID = as.character(HEX_ID))
xy <- tryCatch({ g <- sf::st_geometry(Slopes); if (!is.na(sf::st_crs(g))) g <- sf::st_transform(g, 4326)
sf::st_coordinates(sf::st_centroid(g)) }, error = function(e) NULL)
S <- as_tibble(sf::st_drop_geometry(Slopes)) |> mutate(HEX_ID = as.character(HEX_ID)) |> left_join(hexinfo, by = "HEX_ID")
if (!is.null(xy)) { S$lon <- coalesce(S$lon, xy[, 1]); S$lat <- coalesce(S$lat, xy[, 2]) }
cat("\nDIAGNOSTIC: hexagons in Slopes =", nrow(S), "| with lat/lon =", sum(!is.na(S$lat) & !is.na(S$lon)),
    "| with GSA =", sum(!is.na(S$GSA)), "| finite Fn slopes =", sum(is.finite(S$community_Fn_slope)), "\n")
slope_cols <- c(Fn = "community_Fn_slope", Fp = "community_Fp_slope", Gc = "community_Gc_slope",
                Ic_plank = "Ic_plank_slope", Ic_benth = "Ic_benthivorous_slope",
                Multifunctionality = "Multifunctionality_slope")
t2 <- imap_dfr(slope_cols, function(col, nm) {
  ok <- complete.cases(S[[col]], S$lat, S$lon)
  if (sum(ok) < 5) return(tibble(metric = nm, n_hex = sum(ok)))
  cl <- suppressWarnings(cor.test(S[[col]][ok], S$lat[ok], method = "spearman"))
  co <- suppressWarnings(cor.test(S[[col]][ok], S$lon[ok], method = "spearman"))
  tibble(metric = nm, n_hex = sum(ok), rho_lat = unname(cl$estimate), p_lat = cl$p.value,
         rho_lon = unname(co$estimate), p_lon = co$p.value)
}) |> mutate(p_lat_adj = p.adjust(p_lat, "BH"), p_lon_adj = p.adjust(p_lon, "BH"))
cat("\n=== TEST 2. Spearman correlation between hexagon slope and latitude / longitude ===\n"); print(t2)
cat("Note: neighbouring hexagons are spatially autocorrelated, so treat p-values as indicative.\n")
write_csv(t2, "Outputs/tests/test2_slope_vs_position.csv")

## ------------------------------------------------------------------
## TEST 3. Regional contrast in the direction of change (share of hexagons with a positive slope)
## ------------------------------------------------------------------
S <- S |> mutate(region = case_when(GSA %in% reg_A ~ "Adriatic_Aegean", GSA %in% reg_B ~ "Sardinia_Sicily", TRUE ~ "Other"))
t3 <- imap_dfr(slope_cols, function(col, nm) {
  x <- S |> filter(region != "Other", !is.na(.data[[col]])) |> mutate(pos = .data[[col]] > 0)
  tab <- table(factor(x$region, levels = c("Adriatic_Aegean", "Sardinia_Sicily")), factor(x$pos, levels = c(TRUE, FALSE)))
  ft <- fisher.test(tab)
  tibble(metric = nm, n_AA = sum(tab[1, ]), pos_AA = tab[1, 1] / sum(tab[1, ]),
         n_SS = sum(tab[2, ]), pos_SS = tab[2, 1] / sum(tab[2, ]), odds_ratio = unname(ft$estimate), p = ft$p.value)
}) |> mutate(p_adj = p.adjust(p, "BH"))
cat("\n=== TEST 3a. Adriatic+Aegean vs Sardinia+Sicily, share of hexagons with positive slope (Fisher) ===\n"); print(t3)

gsa_tab <- S |> filter(!is.na(GSA)) |> group_by(GSA) |>
  summarise(n_hex = n(), across(all_of(unname(slope_cols)), ~ mean(.x > 0, na.rm = TRUE), .names = "pos_{.col}"), .groups = "drop")
cat("\n=== TEST 3b. Share of positive slopes per GSA ===\n"); print(gsa_tab, n = Inf)
set.seed(1)
t3b <- imap_dfr(slope_cols, function(col, nm) {
  x <- S |> filter(!is.na(GSA), !is.na(.data[[col]])) |> mutate(pos = .data[[col]] > 0)
  x <- x |> filter(GSA %in% names(which(table(GSA) >= 5)))
  ct <- suppressWarnings(chisq.test(table(x$GSA, x$pos), simulate.p.value = TRUE, B = 10000))
  tibble(metric = nm, n_hex = nrow(x), n_GSA = n_distinct(x$GSA), p_heterogeneity = ct$p.value)
}) |> mutate(p_adj = p.adjust(p_heterogeneity, "BH"))
cat("\n=== TEST 3c. Heterogeneity among GSAs (GSAs with at least 5 hexagons) ===\n"); print(t3b)
write_csv(t3, "Outputs/tests/test3a_region_contrast.csv")
write_csv(gsa_tab, "Outputs/tests/test3b_share_positive_by_GSA.csv")
write_csv(t3b, "Outputs/tests/test3c_GSA_heterogeneity.csv")