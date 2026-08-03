#### Setting up          ----
rm(list = ls()) ; options(warn = -1)
library("rfishbase") ; library("phylosem") ; library("tidyverse") ; library('readxl') ; library("scales")
library("fishtree") ; library("geiger") ; library("ape") ; library("Rphylopars") ; library("brms") ; library("sf")
library("ggridges") ; library("patchwork") ; library("fishflux") ; library("leaflet") ; library("leaflet.extras")
library("rnaturalearth") ; library("rnaturalearthdata") ; library("rphylopic") ; library("FNN") ; library("pbapply")

## Charge from previous scripts
load("Outputs/FLUXGLOB/dat_proc/FLUXGLOB_community.RData")

## Functions
source("Scripts/00_functions_script.R")

## Settings
functions     <- c("Fn_geo" , "Fp_geo", "Gc_geo", "IcPl_geo", "IcPi_geo", "IcB_geo")
flower_colors <- c("#6495ED","#93C572","#F4C430","#CF9FFF","#7393B3","#FFAC1C")
Code_Fig_1b = data.frame(ID_Fig1 = seq(1,38,1), Province = c(rep("A", 9), rep("B", 13), rep("C", 4), 
                                                             rep("D", 3), rep("E", 2), rep("F", 7)))
FLUXGLOB_community = FLUXGLOB_community |> left_join(Code_Fig_1b)

### Normalization and flowering plots
last_years <- FLUXGLOB_community |> st_drop_geometry() |> group_by(ID_Fig1) |>
  summarise(last_year = max(Year), .groups = "drop")
FLUX_years <- FLUXGLOB_community |> left_join(last_years, by = "ID_Fig1") |>
  mutate(Period = if_else(Year >= last_year - 4, "Recent", "Historical"))
FLUX_cell  <- FLUX_years |> st_drop_geometry() |> group_by(ID_Fig1, Year, cell, Period) |>
  summarise(Fn_geo   = exp(mean(log(community_Fn + 1), na.rm = TRUE)) - 1,
            Fp_geo   = exp(mean(log(community_Fp + 1), na.rm = TRUE)) - 1,
            Gc_geo   = exp(mean(log(community_Gc + 1), na.rm = TRUE)) - 1,
            IcPl_geo = exp(mean(log(Ic_plank + 1), na.rm = TRUE)) - 1,
            IcPi_geo = exp(mean(log(Ic_pisci + 1), na.rm = TRUE)) - 1,
            IcB_geo  = exp(mean(log(Ic_benth + 1), na.rm = TRUE)) - 1, .groups = "drop")
FLUX_year <- FLUX_cell |> group_by(ID_Fig1, Year, Period) |> 
  summarise(Fn_geo   = median(Fn_geo, na.rm = TRUE),
            Fp_geo   = median(Fp_geo, na.rm = TRUE),
            Gc_geo   = median(Gc_geo, na.rm = TRUE),
            IcPl_geo = median(IcPl_geo, na.rm = TRUE),
            IcPi_geo = median(IcPi_geo, na.rm = TRUE),
            IcB_geo  = median(IcB_geo, na.rm = TRUE), .groups = "drop")
FLUX_recent <- FLUX_year |> filter(Period == "Recent") |> group_by(ID_Fig1) |>
  summarise(Fn_geo   = mean(Fn_geo, na.rm = TRUE),
            Fp_geo   = mean(Fp_geo, na.rm = TRUE),
            Gc_geo   = mean(Gc_geo, na.rm = TRUE),
            IcPl_geo = mean(IcPl_geo, na.rm = TRUE),
            IcPi_geo = mean(IcPi_geo, na.rm = TRUE),
            IcB_geo  = mean(IcB_geo, na.rm = TRUE), .groups = "drop")
Q99         <- FLUX_recent |> summarise(across(all_of(functions), ~ quantile(.x, 0.99, na.rm = TRUE)))

# Normalize functions
FLUX_recent_norm <- FLUX_recent
for(f in functions){q99 <- Q99[[f]] ; FLUX_recent_norm[[paste0(f, "_norm")]] <- pmin(FLUX_recent[[f]] / q99, 1)}
FLUX_recent_norm <- FLUX_recent_norm |> rowwise() |> 
  mutate(Multifunctionality = exp(mean(log(c_across(ends_with("_norm")) + 1e-6)))) |>ungroup()
Function_ref <- FLUX_recent_norm |>
  summarise(Fn = exp(mean(log(Fn_geo_norm + 1e-6))) - 1e-6,
            Fp = exp(mean(log(Fp_geo_norm + 1e-6))) - 1e-6,
            Gc = exp(mean(log(Gc_geo_norm + 1e-6))) - 1e-6,
            Be = exp(mean(log(IcB_geo_norm + 1e-6))) - 1e-6,
            Pi = exp(mean(log(IcPi_geo_norm + 1e-6))) - 1e-6,
            Pl = exp(mean(log(IcPl_geo_norm + 1e-6))) - 1e-6)
ref <- c(Function_ref$Gc, Function_ref$Fn, Function_ref$Fp, Function_ref$Be, Function_ref$Pi, Function_ref$Pl)

### Plot Half flower plots – ECOREGIONS
for (er in sort(unique(FLUX_recent_norm$ID_Fig1))) {
  tmp <- FLUX_recent_norm |> dplyr::filter(ID_Fig1 == er)
  png(filename = sprintf("Outputs/FLUXGLOB/Raw/Figure_2_ER/Figure_2_ER%02d.png", er),
    width = 1500, height = 1500, res = 300)
  half_flower(values = unlist(tmp[c("Fn_geo_norm", "Fp_geo_norm", "Gc_geo_norm",
      "IcPl_geo_norm", "IcPi_geo_norm", "IcB_geo_norm")]), center = tmp$Multifunctionality)
  dev.off()}

### Do it by province
FLUX_province      <- FLUX_year |> left_join(Code_Fig_1b, by = "ID_Fig1") |> filter(Period == "Recent") |>
  group_by(Province, ID_Fig1) |> summarise(across(all_of(functions), mean, na.rm = TRUE), .groups = "drop") |>
  group_by(Province) |> summarise( across(all_of(functions), mean, na.rm = TRUE), .groups = "drop")
Q95                <- FLUX_province |> summarise(across(all_of(functions), ~quantile(.x, 0.95, na.rm = TRUE)))
FLUX_province_norm <- FLUX_province
for(f in functions){q95 <- Q95[[f]] ; FLUX_province_norm[[paste0(f,"_norm")]] <- pmin(FLUX_province[[f]] / q95, 1)}
FLUX_province_norm <- FLUX_province_norm |> rowwise() |> 
  mutate(Multifunctionality = exp(mean(log(c_across(ends_with("_norm")) + 1e-6)))) |> ungroup()
Function_ref <- FLUX_province_norm |>
  summarise(Fn = exp(mean(log(Fn_geo_norm   + 1e-6))) - 1e-6,
            Fp = exp(mean(log(Fp_geo_norm   + 1e-6))) - 1e-6,
            Gc = exp(mean(log(Gc_geo_norm   + 1e-6))) - 1e-6,
            Be = exp(mean(log(IcB_geo_norm  + 1e-6))) - 1e-6,
            Pi = exp(mean(log(IcPi_geo_norm + 1e-6))) - 1e-6,
            Pl = exp(mean(log(IcPl_geo_norm + 1e-6))) - 1e-6)
ref <- c(Function_ref$Gc, Function_ref$Fn, Function_ref$Fp, Function_ref$Be, Function_ref$Pi, Function_ref$Pl)

### Plot Half flower plots – PROVINCES
for (pr in sort(unique(FLUX_province_norm$Province))) {
  tmp <- FLUX_province_norm |> dplyr::filter(Province == pr)
  png(filename = sprintf("Outputs/FLUXGLOB/Raw/Figure_2/Figure_2_%s.png", pr),
      width = 1500, height = 1500, res = 300)
  half_flower(values = unlist(tmp[c("Fn_geo_norm", "Fp_geo_norm", "Gc_geo_norm",
                                    "IcPl_geo_norm", "IcPi_geo_norm", "IcB_geo_norm")]), center = tmp$Multifunctionality)
  dev.off()}
