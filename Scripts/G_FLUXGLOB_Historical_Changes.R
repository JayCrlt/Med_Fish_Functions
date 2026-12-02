#### Setting up          ----
rm(list = ls()) ; options(warn = -1)
library("rfishbase") ; library("phylosem") ; library("tidyverse") ; library('readxl') ; library("scales")
library("fishtree") ; library("geiger") ; library("ape") ; library("Rphylopars") ; library("brms") ; library("sf")
library("ggridges") ; library("patchwork") ; library("fishflux") ; library("leaflet") ; library("leaflet.extras")
library("rnaturalearth") ; library("rnaturalearthdata") ; library("rphylopic") ; library("FNN") ; library("pbapply")

## Charge from previous scripts
Feeding <- readxl::read_excel("Data/Feeding_mode_filled.xlsx")
load("Outputs/FLUXGLOB/dat_proc/FLUXGLOB_with_fluxes.RData")

## Functions
source("Scripts/00_functions_script.R")

#### Computation (unchanged)          ----
## Merge Final dataset with feeding guilds
## One species has empty space
FLUXGLOB_final$Species_FLUXGLOB[FLUXGLOB_final$Species_FLUXGLOB == "Symphodus doderleini "] = "Symphodus doderleini"
FLUXGLOB_final = FLUXGLOB_final |> left_join(Feeding)

# Community computation at the individual level
FLUXGLOB_community = FLUXGLOB_final |> 
  mutate(Biomass = Weight * Num / Haul_swept_area / (Haul_duration / 60 / 24),
         community_Fn = Fn_mean * Num / Haul_swept_area / (Haul_duration / 60 / 24),
         community_Fp = Fp_mean * Num / Haul_swept_area / (Haul_duration / 60 / 24),
         community_Gc = Gc_mean * Num / Haul_swept_area / (Haul_duration / 60 / 24)) |> 
  group_by(Haul_ID, cell, Depth, SBTemp, ID_Fig1, Year, Month, geometry) |> 
  summarise(Biomass = sum(Biomass), community_Fn = sum(community_Fn), community_Fp = sum(community_Fp),
            community_Gc = sum(community_Gc), .groups = "drop") 

# Community computation at the trophic guild level (abundance-weighted, same scaling as Fn, Fp, Gc)
FLUXGLOB_community_comm = FLUXGLOB_final |> 
  mutate(Ic_w = Ic_mean * Num / Haul_swept_area / (Haul_duration / 60 / 24)) |> 
  group_by(Haul_ID, cell, Depth, SBTemp, ID_Fig1, Year, Month, geometry, Feeding_mode) |> 
  summarise(community_Ic = sum(Ic_w), .groups = "drop") |> 
  dplyr::filter(Feeding_mode %in% c("Benthivorous", "Generalist", "Planktivorous", "Piscivorous")) |> 
  mutate(Ic_plank = case_when(Feeding_mode == "Planktivorous" ~ community_Ic,
                              Feeding_mode == "Generalist" ~ 0.25 * community_Ic, TRUE ~ 0),
         Ic_benth = case_when(Feeding_mode == "Benthivorous"  ~ community_Ic,
                              Feeding_mode == "Generalist" ~ 0.25 * community_Ic, TRUE ~ 0),
         Ic_pisci = case_when(Feeding_mode == "Piscivorous"  ~ community_Ic,
                              Feeding_mode == "Generalist" ~ 0.25 * community_Ic, TRUE ~ 0)) |> 
  group_by(Haul_ID, cell, Depth, SBTemp, ID_Fig1, Year, Month, geometry) |> 
  summarise(Ic_plank = sum(Ic_plank), Ic_benth = sum(Ic_benth), Ic_pisci = sum(Ic_pisci), .groups = "drop")

# Merge all results
FLUXGLOB_community <- FLUXGLOB_community |> left_join(FLUXGLOB_community_comm |> sf::st_drop_geometry())
rm(FLUXGLOB_community_comm)

# Let's plot the last years
last_years <- FLUXGLOB_community |> st_drop_geometry() |> group_by(ID_Fig1) |>
  summarise(last_year = max(Year), .groups = "drop")
FLUX_years <- FLUXGLOB_community |> left_join(last_years, by = "ID_Fig1") |>
  mutate(Period = if_else(Year >= last_year - 4, "Recent", "Historical"))

FLUX_year <- FLUX_years |> st_drop_geometry() |> group_by(ID_Fig1, Year, cell, Period) |>
  summarise(Fn_geo    = exp(mean(log(community_Fn + 1), na.rm = TRUE)) - 1,
            Fp_geo    = exp(mean(log(community_Fp + 1), na.rm = TRUE)) - 1,
            Gc_geo    = exp(mean(log(community_Gc + 1), na.rm = TRUE)) - 1,
            IcPl_geo  = exp(mean(log(Ic_plank + 1), na.rm = TRUE)) - 1,
            IcPi_geo  = exp(mean(log(Ic_pisci + 1), na.rm = TRUE)) - 1,
            IcB_geo   = exp(mean(log(Ic_benth + 1), na.rm = TRUE)) - 1,
            n_hauls   = n(), .groups = "drop") |> 
  mutate(across(all_of(c("Fn_geo", "Fp_geo", "Gc_geo", "IcPl_geo", "IcPi_geo", "IcB_geo")),
      ~ pmin(.x / quantile(.x, 0.99, na.rm = TRUE), 1), .names = "{.col}_norm")) |> rowwise() |> 
  mutate(Multifunctionality = exp(mean(log(c_across(ends_with("_norm")) + 1e-6), na.rm = TRUE))) |> ungroup()

### Difference WITHIN Ecoregions
Flux_long        <- FLUX_year |> dplyr::select(ID_Fig1, Year, cell, Period, Fn_geo, Fp_geo, Gc_geo, IcPl_geo, IcPi_geo, IcB_geo, Multifunctionality) |>
  pivot_longer(cols = c(Fn_geo, Fp_geo, Gc_geo, IcPl_geo, IcPi_geo, IcB_geo, Multifunctionality), names_to = "Flux", values_to = "Value")
Baseline         <- Flux_long |> filter(Period == "Historical") |> group_by(ID_Fig1, Flux) |>
  summarise(Mean_hist = mean(Value, na.rm = TRUE), SD_hist = sd(Value, na.rm = TRUE), .groups = "drop")
Flux_z           <- Flux_long |> left_join(Baseline, by = c("ID_Fig1","Flux")) |> mutate(Z = (Value - Mean_hist) / SD_hist) |>
  mutate(ID_plot = factor(as.character(ID_Fig1), levels = rev(as.character(1:38))))
# NA -> 0 on purpose: ecoregions without a historical baseline (16) are drawn at 0, as a white dot with no interval
Recent_summary   <- Flux_z |> filter(Period == "Recent") |> group_by(ID_Fig1, Flux) |>
  summarise(median_recent = median(Z, na.rm = TRUE), q25_recent = quantile(Z, 0.25, na.rm = TRUE),
            q75_recent    = quantile(Z, 0.75, na.rm = TRUE), .groups = "drop") |>
  mutate(ID_plot = factor(as.character(ID_Fig1), levels = rev(as.character(1:38)))) |> 
  mutate(across(everything(), ~replace_na(., 0))) |> 
  mutate(significance = factor(case_when(q25_recent < 0 & q75_recent < 0 ~ "Negative", q25_recent > 0 & 
                                           q75_recent > 0 ~ "Positive", TRUE ~ "Not significant"),
                               levels = c("Negative", "Not significant", "Positive")))

### Difference ACROSS Ecoregions
Flux_long_flower_plot = Flux_long |> dplyr::filter(Period == "Recent")

#### Figure 3          ----
# One function draws every panel. Rows run from ecoregion 38 (bottom) to 1 (top), so a dotted line at 7.5 lies
# between ecoregions 31 and 32, and so on: these are the boundaries between the six regions.
sig_levels   <- c("Negative", "Not significant", "Positive")
dotted_rows  <- c(7.5, 9.5, 12.5, 16.5, 29.5)
region_names <- tibble(label = c("Eastern Pacific", "Western Atlantic", "Eastern Atlantic",
                                 "North & Baltic Sea", "Barents Sea", "Mediterranean Sea"),
                       ID_plot = factor(c("9", "22", "26", "29", "31", "38"), levels = levels(Flux_z$ID_plot)))  # last ecoregion of each region

flux_panel <- function(flux, letter, title, col, fills, y_axis = "none", x_axis = TRUE, x_title = "", region_text = FALSE) {
  # y_axis: "none", "every3" (1, 4, 7, ...) or "every2" (1, 3, 5, ...); fills = Negative, Not significant, Positive
  p <- ggplot() +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "black") +
    geom_hline(yintercept = dotted_rows, linetype = "dotted", colour = "black") +
    geom_point(data = dplyr::filter(Flux_z, Flux == flux, Period == "Historical"), aes(x = Z, y = ID_plot),
               colour = "grey40", alpha = 0.05, size = 0.9, position = position_jitter(width = 0, height = 0.12, seed = 123)) +
    geom_segment(data = dplyr::filter(Recent_summary, Flux == flux),
                 aes(x = q25_recent, xend = q75_recent, y = ID_plot, yend = ID_plot), colour = col, linewidth = 1) +
    geom_point(data = dplyr::filter(Recent_summary, Flux == flux),
               aes(x = median_recent, y = ID_plot, fill = significance), colour = col, size = 3.5, shape = 21, show.legend = FALSE) +
    scale_fill_manual(values = setNames(fills, sig_levels), drop = FALSE) +      # named, so a colour never moves to another class
    coord_cartesian(xlim = c(-3, 3))
  if (region_text)                                                               # region names inside the panel (panel G)
    p <- p + geom_text(data = region_names, aes(x = -3.25, y = ID_plot, label = label), hjust = 0, fontface = "italic", size = 5)
  {                                                  # y scale in EVERY panel: fixed row order with all 38 ecoregions (16 has no historical data)
    k <- if (y_axis == "every2") 2 else 3
    lv <- levels(Flux_z$ID_plot)
    p <- p + scale_y_discrete(limits = lv, breaks = if (y_axis == "none") NULL else lv,
                              labels = function(x) ifelse(as.numeric(as.character(x)) %% k == 1, x, ""))
  }
  p <- p + labs(x = x_title, y = "Ecoregion", title = as.expression(bquote(bold(.(letter)) ~ .(title)))) +
    theme_classic(base_size = 13) +
    theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), panel.spacing = unit(0.8, "cm"),
          axis.title.y = element_blank(), axis.line = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8))
  p <- p + if (y_axis == "none") theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
           else theme(axis.text.y = element_text(size = 13),
                    # ticks of rows WITHOUT a number in grey50, ticks of labelled rows in black (one colour per tick)
                    axis.ticks.y = element_line(colour = ifelse(as.numeric(levels(Flux_z$ID_plot)) %% (if (y_axis == "every2") 2 else 3) == 1, "black", "grey50")))
  p + if (x_axis) theme(axis.text.x = element_text(size = 13), axis.title.x = element_text(size = 15))
      else theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.title.x = element_blank())
}

Figure_3A <- flux_panel("Gc_geo",   "A.", "Carbon Production",     "#0047AB", c("#0047AB", "white", "#6495ED"), y_axis = "every3", x_axis = FALSE)
Figure_3B <- flux_panel("Fn_geo",   "B.", "Nitrogen excretion",    "#4F7942", c("#4F7942", "white", "#93C572"), x_axis = FALSE)
Figure_3C <- flux_panel("Fp_geo",   "C.", "Phosphorus excretion",  "#F4C430", c("#F4C430", "white", "#FBEC5D"), x_axis = FALSE)
Figure_3D <- flux_panel("IcB_geo",  "D.", "Benthivory",            "#A300A3", c("#A300A3", "white", "#CF9FFF"), y_axis = "every3")
Figure_3E <- flux_panel("IcPi_geo", "E.", "Piscivory",             "#708090", c("#708090", "white", "#7393B3"), x_title = "Standardized flux anomaly (σ)")
Figure_3F <- flux_panel("IcPl_geo", "F.", "Planktivory",           "#D27D2D", c("#D27D2D", "white", "#FFAC1C"))
Figure_3G <- flux_panel("Multifunctionality", "G.", "Multi-Fluxes Index", "#DC143C", c("#DC143C", "white", "#F88379"),
                        y_axis = "every2", x_title = "Standardized anomaly (σ)", region_text = TRUE)

design <- "ABCGG
           DEFGG"

(Figure_3 <- Figure_3A + Figure_3B + Figure_3C + Figure_3D + Figure_3E + Figure_3F + Figure_3G + plot_layout(design = design))

#### Export the data  ----
save(FLUXGLOB_community, file = "Outputs/FLUXGLOB/dat_proc/FLUXGLOB_community.RData")
# Objects needed by FLUXGLOB_master.R (so it can run in a fresh session)
save(FLUXGLOB_final, FLUX_years, Flux_z, Recent_summary, last_years, file = "Outputs/FLUXGLOB/dat_proc/FLUXGLOB_fig3_objects.RData")
# NOTE: this overwrites the current Figure_3.png. Rename the file here if you want to keep the old one.
ggsave(Figure_3, filename = "Figure_3.png", path = "Outputs/FLUXGLOB", device = "png", width = 14, height = 8, dpi = 300)
