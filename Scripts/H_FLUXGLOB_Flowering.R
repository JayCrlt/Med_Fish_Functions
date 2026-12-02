#### Setting up          ----
rm(list = ls()) ; options(warn = -1)
library("rfishbase") ; library("phylosem") ; library("tidyverse") ; library('readxl') ; library("scales") ; library("FNN") 
library("fishtree") ; library("geiger") ; library("ape") ; library("Rphylopars") ; library("sf") ; library("ggnewscale")
library("rnaturalearth") ; library("rnaturalearthdata") ; library("rphylopic") ; library("brms") ; library("pbapply")
library("ggridges") ; library("patchwork") ; library("fishflux") ; library("leaflet") ; library("leaflet.extras")

## Charge from previous scripts
load("Outputs/FLUXGLOB/dat_proc/FLUXGLOB_community.RData")

## Functions
source("Scripts/00_functions_script.R")

## Settings
functions     <- c("Fn_geo" , "Fp_geo", "Gc_geo", "IcPl_geo", "IcPi_geo", "IcB_geo")
flower_colors <- c("#6495ED","#93C572","#F4C430","#CF9FFF","#7393B3","#FFAC1C")
ridge_cols    <- c(Gc="#6495ED99", Fn="#93C57299", Fp="#F4C43099", Be="#CF9FFF99", Pi="#7393B399", Pl="#FFAC1C99")
dot_cols      <- c(Gc="#0047AB75", Fn="#4F794275", Fp="#F4C43075", Be="#A300A375", Pi="#70809075", Pl="#D27D2D75")
Code_Fig_1b   <- data.frame(ID_Fig1 = seq(1,38,1), Province = c(rep("A", 9), rep("B", 13), rep("C", 4), 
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
Q99_ER     <- FLUX_recent |> summarise(across(all_of(functions), ~ quantile(.x, 0.99, na.rm = TRUE)))

# Normalize functions
FLUX_recent_norm <- FLUX_recent
for(f in functions){q99 <- Q99_ER[[f]] ; FLUX_recent_norm[[paste0(f, "_norm")]] <- pmin(FLUX_recent[[f]] / q99, 1)}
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
  png(filename = sprintf("Outputs/FLUXGLOB/Raw/Figure_2/Figure_2_ER/Figure_2_ER%02d.png", er),
    width = 1500, height = 1500, res = 300)
  half_flower(values = unlist(tmp[c("Fn_geo_norm", "Fp_geo_norm", "Gc_geo_norm",
      "IcPl_geo_norm", "IcPi_geo_norm", "IcB_geo_norm")]), center = tmp$Multifunctionality)
  dev.off()}

### Do it by province
FLUX_province      <- FLUX_year |> left_join(Code_Fig_1b, by = "ID_Fig1") |> filter(Period == "Recent") |>
  group_by(Province, ID_Fig1) |> summarise(across(all_of(functions), mean, na.rm = TRUE), .groups = "drop") |>
  group_by(Province) |> summarise( across(all_of(functions), mean, na.rm = TRUE), .groups = "drop")
FLUX_province_norm <- FLUX_province
for(f in functions){q99 <- Q99_ER[[f]] ; FLUX_province_norm[[paste0(f,"_norm")]] <- pmin(FLUX_province[[f]] / q99, 1)}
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

## Annual values (last 5 years)
ridge_df <- FLUX_year |> filter(Period == "Recent") |> left_join(Code_Fig_1b, by = "ID_Fig1")
for(f in functions){ridge_df[[paste0(f, "_norm")]] <- pmin(ridge_df[[f]] / Q99_ER[[f]], 1)}

ridge_long <- ridge_df |> dplyr::select(Province, ID_Fig1, Year, ends_with("_norm")) |>
  pivot_longer(ends_with("_norm"), names_to = "Function", values_to = "Value") |>
  mutate(Function = factor(Function, levels = c("IcPl_geo_norm", "IcPi_geo_norm", "IcB_geo_norm",
                                                "Fp_geo_norm", "Fn_geo_norm", "Gc_geo_norm"), 
                           labels = c("Pl","Pi","Be","Fp","Fn","Gc")))

ER_points <- FLUX_recent_norm |> left_join(Code_Fig_1b, by = "ID_Fig1") |>
  dplyr::select(Province, ID_Fig1, ends_with("_norm")) |>
  pivot_longer(ends_with("_norm"), names_to = "Function", values_to = "Value") |>
  mutate(Function = factor(Function, levels = c("IcPl_geo_norm", "IcPi_geo_norm", "IcB_geo_norm",
                                                "Fp_geo_norm", "Fn_geo_norm", "Gc_geo_norm"), 
                           labels = c("Pl","Pi","Be","Fp","Fn","Gc"))) |> 
  group_by(Province, Function) |> mutate(extreme = Value == min(Value) | Value == max(Value)) |> ungroup()

Fig_2 <- list() ; for (PROV in c("A", "B", "C", "D", "E", "F")) {
  Fig_2[[PROV]] <- ggplot(ridge_long |> filter(Province == PROV), aes(x = Value, y = Function)) +
  geom_vline(xintercept = c(0, 0.25, 0.50, 0.75, 1), colour = "grey45", linetype = 3, linewidth = 0.4) +
  geom_density_ridges(aes(fill = Function), alpha = 0.85, colour = "grey35", linewidth = 0.4, scale = 0.9,
    rel_min_height = 0.01, bandwidth = 0.05) +
  scale_fill_manual(values = ridge_cols, guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_point(data = ER_points |> filter(Province == PROV, !extreme), aes(x = Value, y = Function, fill = Function),
    inherit.aes = FALSE, shape = 21, size = 2, stroke = 0.35, colour = "grey20") +
  geom_point(data = ER_points |> filter(Province == PROV, extreme), aes(x = Value, y = Function, fill = Function),
    inherit.aes = FALSE, shape = 21, size = 4, stroke = 0.5, colour = "grey20") +
  scale_fill_manual(values = dot_cols, guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.50, 0.75, 1)) +
  scale_y_discrete(limits = rev(c("Gc", "Fn", "Fp", "Be", "Pi", "Pl")), expand = expansion(mult = c(0.1, 0.3))) +
  labs(x = "", y = NULL) + theme_classic(base_size = 14) +
  theme(legend.position    = "none",
        panel.background   = element_rect(fill = "grey92", colour = NA),
        panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.3),
        panel.grid.major.y = element_blank(),
        panel.grid.minor   = element_blank(),
        axis.line.y        = element_blank(),
        axis.ticks         = element_blank(),
        axis.text.y        = element_blank(),
        axis.line.x        = element_blank(),
        axis.title.x       = element_blank(),
        axis.text.x        = element_blank(),
        panel.border       = element_rect(colour = "grey45", fill = NA, linewidth = 2)) }

## Annual multifunctionality
MF_ridge  <- ridge_df |> rowwise() |> mutate(Multifunctionality = exp(mean(log(c_across(ends_with("_norm")) + 1e-6))) - 1e-6)
MF_points <- FLUX_recent_norm |> left_join(Code_Fig_1b, by = "ID_Fig1") |> 
  dplyr::select(Province, ID_Fig1, Multifunctionality) |> group_by(Province) |> 
  mutate(extreme = Multifunctionality == min(Multifunctionality) | Multifunctionality == max(Multifunctionality)) 
Fig_2down <- list() ; for (PROV in c("A", "B", "C", "D", "E", "F")) {
  Fig_2down[[PROV]] <- ggplot(MF_ridge |> filter(Province == PROV), aes(x = Multifunctionality, y = 1)) +
    geom_vline(xintercept = c(0, 0.25, 0.50, 0.75, 1), colour = "grey45", linetype = 3, linewidth = 0.4) +
    geom_density_ridges(fill = "#F8837999", alpha = 0.85, colour = "grey35", linewidth = 0.4, scale = 0.9,
                        rel_min_height = 0.01, bandwidth = 0.05) +
    scale_fill_manual(values = "#F8837999", guide = "none") +
    ggnewscale::new_scale_fill() +
    geom_point(data = MF_points |> filter(Province == PROV, !extreme), aes(x = Multifunctionality, y = 1), fill = "#F8837999",
               inherit.aes = FALSE, shape = 21, size = 2, stroke = 0.35, colour = "grey20") +
    geom_point(data = MF_points |> filter(Province == PROV, extreme), aes(x = Multifunctionality, y = 1), fill = "#F8837999",
               inherit.aes = FALSE, shape = 21, size = 4, stroke = 0.5, colour = "grey20") +
    scale_fill_manual(values = "#DC143C75", guide = "none") +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.50, 0.75, 1)) +
    scale_y_discrete(expand = expansion(mult = c(0.5, 0.5))) +
    labs(x = "Normalized Score", y = NULL) + theme_classic(base_size = 14) +
    theme(legend.position    = "none",
          panel.background   = element_rect(fill = "grey92", colour = NA),
          panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.3),
          panel.grid.major.y = element_blank(),
          panel.grid.minor   = element_blank(),
          axis.line.y        = element_blank(),
          axis.ticks.y       = element_blank(),
          axis.text.y        = element_blank(),
          axis.line.x        = element_blank(),
          axis.title.x       = element_text(size = 18),
          axis.text.x        = element_text(size = 18),
          panel.border       = element_rect(colour = "grey45", fill = NA, linewidth = 2)) }

Fig2A = Fig_2[[1]] + Fig_2down[[1]] + plot_layout(ncol = 1, heights = c(6,1))
Fig2B = Fig_2[[2]] + Fig_2down[[2]] + plot_layout(ncol = 1, heights = c(6,1))
Fig2C = Fig_2[[3]] + Fig_2down[[3]] + plot_layout(ncol = 1, heights = c(6,1))
Fig2D = Fig_2[[4]] + Fig_2down[[4]] + plot_layout(ncol = 1, heights = c(6,1))
Fig2E = Fig_2[[5]] + Fig_2down[[5]] + plot_layout(ncol = 1, heights = c(6,1))
Fig2F = Fig_2[[6]] + Fig_2down[[6]] + plot_layout(ncol = 1, heights = c(6,1))

# Export
ggsave(Fig2A, filename = "FLUXGLOB/Raw/Figure_2/Figure_2A.png", path = "Outputs/", device = "png", width = 4, height = 5, dpi = 300)  
ggsave(Fig2B, filename = "FLUXGLOB/Raw/Figure_2/Figure_2B.png", path = "Outputs/", device = "png", width = 4, height = 5, dpi = 300)  
ggsave(Fig2C, filename = "FLUXGLOB/Raw/Figure_2/Figure_2C.png", path = "Outputs/", device = "png", width = 4, height = 5, dpi = 300)  
ggsave(Fig2D, filename = "FLUXGLOB/Raw/Figure_2/Figure_2D.png", path = "Outputs/", device = "png", width = 4, height = 5, dpi = 300)  
ggsave(Fig2E, filename = "FLUXGLOB/Raw/Figure_2/Figure_2E.png", path = "Outputs/", device = "png", width = 4, height = 5, dpi = 300)  
ggsave(Fig2F, filename = "FLUXGLOB/Raw/Figure_2/Figure_2F.png", path = "Outputs/", device = "png", width = 4, height = 5, dpi = 300)  
