## Code to generate heatmap based on correlation values of cancer per species

## load necessary libraries
library(data.table)
library(dplyr)
library(tidyverse)
library(pheatmap)

## read list of all species and filter to non primates
all_species <- fread("data/sp_genus_family_order.txt", header=F)$V1
non_primates_species <- fread("data/sp_genus_family_order.txt", header=F)[V3 != "Primates"]$V1

## read table of correlations and pivot to a wider matrix (cancer type x species type)
correlation.species <- fread("data/Species_correlations_g.tsv")
correlation.mat.all <- correlation.species %>% 
  pivot_wider(
   names_from = Species, values_from = Correlation
  ) %>%
  column_to_rownames("Cancer_type")

correlation.mat.non_primate <- correlation.mat.all %>% 
  select(all_of(non_primates_species))

## log transform data to see if additional visibility/interpretability is added
log_transform <- function(data) {
  return (sign(data) * log1p(abs(data)))
}

log.mat.all         <- log_transform(correlation.mat.all)
log.mat.non_primate <- log_transform(correlation.mat.non_primate)

## define function to generate heatmap based on data and conditions surrounding data
generate_heat <- function(data, arePrimatesIncluded = T, isLogTransformed = F, clusterHeatmap = T) {
  main_title <- "Species-Cancer Type Correlations"
  file_path  <- "figs/heatmap/species_all-cancer_heatmap_full-color-scale"
  width <- 23
  
  ## conditionals to modify title and filepath so unique plots are generated (avoids overwriting previous plots)
  if (arePrimatesIncluded == F) {
    main_title <- paste0(main_title, " (no primates)")
    file_path <- paste0(file_path, "-no_primates")
    width <- width - 4
  }
  if (isLogTransformed == T) {
    main_title <- paste0(main_title, " (log transform)")
    file_path <- paste0(file_path, "-log_tranform")
  }
  file_path <- paste0(file_path, ".png")
  
  
  ## define color breaks to enforce values of 0 being white in heatmap visualization
  minv <- min(data, na.rm = TRUE)
  maxv <- max(data, na.rm = TRUE)
  breaks <- c(
    seq(-1, 0, length.out = 128),
    seq(0, 1, length.out = 128)[-1]
  )
  cols <- c(
    colorRampPalette(c("navy", "white"))(127),
    colorRampPalette(c("white", "firebrick3"))(128)
  )
  
  pheatmap(
    data,
    breaks = breaks,
    color = cols,
    cluster_rows = clusterHeatmap,
    cluster_cols = clusterHeatmap,
    treeheight_row = 0,
    treeheight_col = 0,
    fontsize = 8,
    fontsize_row = 7,
    fontsize_col = 6,
    cellwidth = 6,
    cellheight = 6,
    main = main_title,
    filename = file_path,
    width = width,
    height = 16
  )
}

## generate heatmaps with combinations of primateExclusion and logTransformation
# generate_heat(data=correlation.mat.all)
# generate_heat(data=correlation.mat.non_primate, arePrimatesIncluded=F)
# generate_heat(data=log.mat.all, isLogTransformed=T)
# generate_heat(data=log.mat.non_primate, arePrimatesIncluded=F, isLogTransformed=T)

generate_heat(data=correlation.mat.non_primate, arePrimatesIncluded=F)