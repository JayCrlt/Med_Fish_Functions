#!/bin/bash
# Run from the repo root: makes scenario-aware copies of scripts 04, 06, 07 (originals untouched).
# Each copy reads/writes Outputs_size/$SCEN/dat_proc and writes figures to Outputs_size/$SCEN/.
# Before sourcing a copy in R:  SCEN <- "constant_1.5"   (or "decreasing", "baseline")
for f in "04_temporal_change" "06_Temporal_Change_norm" "07. Models"; do
  sed -e 's#"Outputs/dat_proc/\([^"]*\)"#file.path("Outputs_size", SCEN, "dat_proc", "\1")#g' \
      -e 's#path = "Outputs/"#path = file.path("Outputs_size", SCEN)#g' \
      -e 's#^rm(list = ls())#.keep <- SCEN; rm(list = ls()); SCEN <- .keep#' \
      -e 's#"Outputs_size", SCEN, "dat_proc", "\(Med_all.RData\|Medit_Temp.RData\)"#"Outputs/dat_proc/\1"#g' \
      "Scripts/$f.R" > "Scripts/${f}_SENS.R"
done
ls Scripts/*_SENS.R
