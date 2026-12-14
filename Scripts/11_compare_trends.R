for (f in list.files("Scripts", pattern = "_SENS\\.R$", full.names = TRUE)) {
  x <- readLines(f)
  x <- gsub('file.path("Outputs_size", SCEN, "dat_proc", "Med_all.RData")',    '"Outputs/dat_proc/Med_all.RData"',    x, fixed = TRUE)
  x <- gsub('file.path("Outputs_size", SCEN, "dat_proc", "Medit_Temp.RData")', '"Outputs/dat_proc/Medit_Temp.RData"', x, fixed = TRUE)
  writeLines(x, f)}

SCEN <- "constant_1.5"
SCEN <- "decreasing"
source("Scripts/04_temporal_change_SENS.R")
source("Scripts/06_Temporal_Change_norm_SENS.R")
source("Scripts/07. Models_SENS.R")

#### 11. Compare trend classes and slopes: original vs size-corrected scenarios (script 04 outputs) ----
suppressMessages({library(tidyverse); library(sf)})
SCENARIOS <- c("constant_1.5", "decreasing")   # add only those you ran through script 04
get_slopes <- function(path) { e <- new.env(); load(path, envir = e); sf::st_drop_geometry(e$Slopes) |> as_tibble() }
base <- get_slopes("Outputs/dat_proc/Temp_change_slopes.RData")

metrics <- tribble(~flux,   ~slope_col,                    ~class_col,
                   "Gc",    "community_Gc_slope",          "Gc_trend_class",
                   "Fn",    "community_Fn_slope",          "Fn_trend_class",
                   "Fp",    "community_Fp_slope",          "Fp_trend_class",
                   "Ic_plank", "Ic_plank_slope",           "IcP_trend_class",
                   "Ic_benth", "Ic_benthivorous_slope",    "IcB_trend_class",
                   "Multifunctionality", "Multifunctionality_slope", "Mf_trend_class")
sig <- function(x) case_when(grepl("significantly negative", x) ~ "sig-", grepl("significantly positive", x) ~ "sig+", TRUE ~ "ns")

res <- list(); trans <- list()
for (sc in SCENARIOS) {
  sens <- get_slopes(file.path("Outputs_size", sc, "dat_proc", "Temp_change_slopes.RData"))
  j <- inner_join(base, sens, by = "HEX_ID", suffix = c("_b", "_s"))
  for (i in seq_len(nrow(metrics))) {
    m <- metrics[i, ]; sb <- j[[paste0(m$slope_col, "_b")]]; ss <- j[[paste0(m$slope_col, "_s")]]
    cb <- j[[paste0(m$class_col, "_b")]];  cs <- j[[paste0(m$class_col, "_s")]]
    res[[length(res) + 1]] <- tibble(scenario = sc, flux = m$flux, n_hex = nrow(j),
      pct_same_class        = round(100 * mean(cb == cs, na.rm = TRUE), 1),
      pct_same_sign         = round(100 * mean(sign(sb) == sign(ss), na.rm = TRUE), 1),
      pct_same_signif_cat   = round(100 * mean(sig(cb) == sig(cs), na.rm = TRUE), 1),
      n_signif_sign_reversed = sum((sig(cb) == "sig-" & sig(cs) == "sig+") | (sig(cb) == "sig+" & sig(cs) == "sig-"), na.rm = TRUE),
      spearman_slopes       = round(cor(sb, ss, method = "spearman", use = "complete.obs"), 4),
      median_slope_ratio    = round(median(ss / sb, na.rm = TRUE), 3),
      pct_sig_neg_base = round(100 * mean(sig(cb) == "sig-", na.rm = TRUE), 1), pct_sig_neg_sens = round(100 * mean(sig(cs) == "sig-", na.rm = TRUE), 1),
      pct_sig_pos_base = round(100 * mean(sig(cb) == "sig+", na.rm = TRUE), 1), pct_sig_pos_sens = round(100 * mean(sig(cs) == "sig+", na.rm = TRUE), 1))
    if (m$flux %in% c("Gc", "Multifunctionality")) trans[[paste(sc, m$flux)]] <- table(base = cb, size_corrected = cs) }
}
res <- bind_rows(res); print(as.data.frame(res), row.names = FALSE); write_csv(res, "Outputs_size/trend_comparison_04.csv")
print(trans)
