suppressMessages({library(tidyverse); library(sf)})
source("Scripts/00_functions_script.R")

SCENARIOS <- c("baseline", "constant_1.5", "decreasing")   # baseline = R = 1 (sanity check vs. the original)
FLUX      <- c(Fn = "Fn", Fp = "Fp", Gc = "Gc", Ic = "Ic")
KEYS      <- c("HEX_ID", "HAUL_NUMBER", "YEAR", "MONTH", "HAULING_TIME", "SPECIES")

load("Outputs/dat_proc/Medit_FunCatch_without_NA.RData")
orig <- Medit_FunCatch_without_NA
load("Outputs/dat_proc/medits_sf_percentile.Rdata"); medits_orig <- medits_sf_percentile
R_out <- readRDS("R_size_correction.rds")

# Join R on the row keys (row_id of the sensitivity script refers to Medit_FunCatch before filtering)
as_key <- function(d) d |> mutate(across(all_of(KEYS), as.character))
Rk <- as_key(R_out) |> group_by(across(all_of(KEYS))) |>
  summarise(across(starts_with("R_"), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
cat("Duplicated keys collapsed in R table:", nrow(R_out) - nrow(Rk), "\n")
base <- as_key(orig) |> left_join(Rk, by = KEYS)
miss <- mean(is.na(base[[grep("^R_", names(base))[1]]]))
cat(sprintf("Rows without R (set to R = 1): %.2f%%\n", 100 * miss))

# Same aggregation as script 03 (lines ~168-262 and the multifunctionality block)
rebuild <- function(d) {
  per_day <- function(x) x * d$TOTAL_NUMBER_IN_THE_HAUL / d$HAUL_AREA / (d$HAUL_DURATION / 60 / 24)
  d <- d |> mutate(SWEPT_AREA = as.numeric(gsub(",", ".", SWEPT_AREA)))
  comm <- d |> mutate(
      Biomass = TOTAL_WEIGHT_IN_THE_HAUL / HAUL_AREA / (HAUL_DURATION / 60 / 24),
      community_Fn = Fn_mean * TOTAL_NUMBER_IN_THE_HAUL / HAUL_AREA / (HAUL_DURATION / 60 / 24),
      community_Fp = Fp_mean * TOTAL_NUMBER_IN_THE_HAUL / HAUL_AREA / (HAUL_DURATION / 60 / 24),
      community_Gc = Gc_mean * TOTAL_NUMBER_IN_THE_HAUL / HAUL_AREA / (HAUL_DURATION / 60 / 24)) |>
    group_by(HEX_ID, HAUL_NUMBER, YEAR, MONTH, HAULING_TIME, MEAN_LONGITUDE_DEC, MEAN_LATITUDE_DEC) |>
    summarise(Biomass = sum(Biomass), community_Fn = sum(community_Fn), community_Fp = sum(community_Fp),
              community_Gc = sum(community_Gc), .groups = "drop") |>
    mutate(top1_Biomass      = rank(-Biomass, ties.method = "first") <= 127,
           top1_community_Fn = rank(-community_Fn, ties.method = "first") <= 127,
           top1_community_Fp = rank(-community_Fp, ties.method = "first") <= 127,
           top1_community_Gc = rank(-community_Gc, ties.method = "first") <= 127)
  troph <- d |> mutate(community_Ic = Ic_mean * TOTAL_NUMBER_IN_THE_HAUL / HAUL_AREA / (HAUL_DURATION / 60 / 24)) |>
    group_by(HEX_ID, HAUL_NUMBER, YEAR, MONTH, HAULING_TIME, MEAN_LONGITUDE_DEC, MEAN_LATITUDE_DEC, Trophic_category) |>
    summarise(community_Ic = sum(community_Ic), .groups = "drop") |>
    dplyr::filter(Trophic_category %in% c("benthivorous", "generalist", "planktivorous")) |>
    mutate(Ic_plank = case_when(Trophic_category == "planktivorous" ~ community_Ic,
                                Trophic_category == "generalist" ~ 0.25 * community_Ic, TRUE ~ 0),
           Ic_benthivorous = case_when(Trophic_category == "benthivorous" ~ community_Ic,
                                       Trophic_category == "generalist" ~ 0.25 * community_Ic, TRUE ~ 0)) |>
    group_by(HEX_ID, HAUL_NUMBER, YEAR, MONTH, HAULING_TIME, MEAN_LONGITUDE_DEC, MEAN_LATITUDE_DEC) |>
    summarise(Ic_plank = sum(Ic_plank), Ic_benthivorous = sum(Ic_benthivorous), .groups = "drop") |>
    mutate(top1_community_Ic_plank = rank(-Ic_plank, ties.method = "first") <= 127,
           top1_community_Ic_benthivorous = rank(-Ic_benthivorous, ties.method = "first") <= 127)
  comm <- comm |> full_join(troph, by = c("HEX_ID", "HAUL_NUMBER", "YEAR", "MONTH", "HAULING_TIME",
                                          "MEAN_LONGITUDE_DEC", "MEAN_LATITUDE_DEC")) |>
    relocate(Ic_plank, Ic_benthivorous, .after = community_Gc)
  sfp <- comm |> mutate(Longitude = as.numeric(gsub(",", ".", MEAN_LONGITUDE_DEC)),
                        Latitude  = as.numeric(gsub(",", ".", MEAN_LATITUDE_DEC))) |> drop_na(HEX_ID) |>
    dplyr::select(YEAR, Longitude, Latitude, Biomass, top1_Biomass, community_Fn, community_Fp, community_Gc, Ic_plank,
           Ic_benthivorous, top1_community_Fn, top1_community_Fp, top1_community_Gc, top1_community_Ic_plank,
           top1_community_Ic_benthivorous) |>
    st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326)
  rc <- function(x) recode(x, "top_5%" = "Intermediate", "tail_5%" = "Intermediate", "mid" = "Intermediate",
                           "top_1%" = "High", "tail_1%" = "Low")
  sfp <- sfp |> mutate(Biomass_class = rc(percentile_class(Biomass)), community_Fn_class = rc(percentile_class(community_Fn)),
                       community_Fp_class = rc(percentile_class(community_Fp)), community_Gc_class = rc(percentile_class(community_Gc)),
                       community_Icp_class = rc(percentile_class(Ic_plank)), community_Icb_class = rc(percentile_class(Ic_benthivorous)))
  sfp |> mutate(across(all_of(c("community_Fn", "community_Fp", "community_Gc", "Ic_plank", "Ic_benthivorous")),
                       ~ (.x - min(.x, na.rm = TRUE)) / (max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)), .names = "{.col}_norm")) |>
    rowwise() |> mutate(Multifunctionality = mean(c_across(ends_with("_norm")), na.rm = TRUE)) |> ungroup() |>
    mutate(Multifunctionality_class = rc(percentile_class(Multifunctionality)))
}

summ <- list()
for (sc in SCENARIOS) {
  d <- base
  for (fx in FLUX) {
    Rc <- if (sc == "baseline") rep(1, nrow(d)) else d[[paste("R", sc, fx, sep = "_")]]
    Rc[!is.finite(Rc)] <- 1
    for (suf in c("_mean", "_Q1", "_Q3")) { v <- paste0(fx, suf); if (v %in% names(d)) d[[v]] <- d[[v]] * Rc } }
  d <- d |> dplyr::select(-starts_with("R_"))
  # restore original column types for the keys
  for (k in KEYS) d[[k]] <- orig[[k]][match(seq_len(nrow(d)), seq_len(nrow(orig)))]
  Medit_FunCatch_without_NA <- d
  medits_sf_percentile <- rebuild(d)
  out <- file.path("Outputs_size", sc, "dat_proc"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save(Medit_FunCatch_without_NA, file = file.path(out, "Medit_FunCatch_without_NA.RData"))
  save(medits_sf_percentile,      file = file.path(out, "medits_sf_percentile.Rdata"))
  summ[[sc]] <- medits_sf_percentile |> st_drop_geometry() |>
    summarise(scenario = sc, n = n(),
              across(c(community_Fn, community_Fp, community_Gc, Ic_plank, Ic_benthivorous),
                     ~ mean(.x, na.rm = TRUE)))
  cat("saved", out, "\n")
}

summ <- lapply(c("baseline","constant_1.5","decreasing"), function(sc) {
  s <- get(load(file.path("Outputs_size", sc, "dat_proc", "medits_sf_percentile.Rdata")))
  sf::st_drop_geometry(s) |> dplyr::summarise(scenario = sc,
                                              dplyr::across(c(community_Fn, community_Fp, community_Gc, Ic_plank, Ic_benthivorous),
                                                            ~ mean(.x, na.rm = TRUE))) })
res <- dplyr::bind_rows(summ); print(res)
# change relative to baseline, in %
print(cbind(res["scenario"], round(100 * (res[-1] / rep(unlist(res[1, -1]), each = 3) - 1), 1)))


# Sanity check: baseline must reproduce the original objects
b <- get(load("Outputs_size/baseline/dat_proc/medits_sf_percentile.Rdata"))
cat("baseline rows:", nrow(b), "| original rows:", nrow(medits_orig), "\n")
cat("max relative diff in sorted community_Gc:",
    max(abs(sort(b$community_Gc) / sort(medits_orig$community_Gc) - 1)), "\n")
print(bind_rows(summ))
