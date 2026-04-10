## Code to generate a plot that shows a ranked list of the species by correlation (spearman) value

## load libraries
library(data.table)
library(dplyr)
library(tidyverse)
library(reshape2)
library(svglite)
library(ggplot2)

## load data
correlation.species <- fread("data/Species_correlations_g.txt")
species <- fread('data/sp_genus_family_order.txt', header=F) 
colnames(species) <- c("species", "family", "order")

## group species by order for later visualization
correlation.orders <- correlation.species %>% left_join(species, by = "species")
species_order_arranged <- correlation.orders %>% arrange(order, species) %>% pull(species) %>% unique()
correlation.orders$species <- factor(correlation.orders$species, levels = species_order_arranged)
# View(correlations.order)

## removing primates to increase visibility of other species
non_primates <- correlation.orders %>% 
            filter(order != "Primates") %>%
            arrange(desc(correlation))
cancer_data <- non_primates # if desired, change this line to `cancer_data <- correlation.orders` to include priamtes

## Create list of available cancer types
cancer_list <- unique(correlation.orders$cancer_type)

## Create named vector matching orders
order_colors <- c("Carnivora"    = "#FF0000", "Rodentia"       = "#0000FF", "Primates"      = "#00FF00", "Cetartiodactyla" = "#FF00FF",
                  "Chiroptera"   = "#FFA500", "Perissodactyla" = "#800080", "Cingulata"     = "#008080", "Lagomorpha"      = "#A52A2A",
                  "Afrosoricida" = "#FFD700", "Eulipotyphla"   = "#717664", "Macroscelidea" = "#FFA6C9", "Dermoptera"      = "#FF1493",
                  "Hyracoidea"   = "#F88379", "Proboscidea"    = "#001219", "Pholidota"     = "#E6E6FA", "Tubulidentata"   = "#00CED1",
                  "Sirenia"      = "#FF6347", "Scandentia"     = "#4682B4", "Pilosa"        = "#D2691E"
)



## function to create plot for the spearman correlation of species against human (grouped by order)
correlation_by_order <- function(selected_cancer, saveFig = T) {
  data <- cancer_data %>% filter(cancer_type == selected_cancer)
  
  p <- ggplot(data, aes(x=species, y=correlation, color=order)) +
    geom_point(size=3, alpha=0.8) +
    scale_color_manual(values = order_colors) + 
    theme_bw() +
    theme(axis.text.x = element_text(angle=90, hjust=1, size=6),
          legend.position = "none") + 
    labs(title=paste0("Spearman Correlation - ", selected_cancer),
         y="Spearman Correlation",
         x="Species (Grouped by Order)")
      
  if (saveFig == F) {
    return (p)
  }
  output_dir <- "figs/spearman_correlation/"
  processed_cancer_name <- gsub("[^A-Za-z0-9_]+", "_", selected_cancer)
  ggsave(paste0(output_dir,"correlation_by_order-",processed_cancer_name,".png"),
         plot = p, width = 12, height = 8, dpi = 300)
}

correlation_by_order("all", saveFig=T)
correlation_by_order("breast", saveFig=T)
correlation_by_order("soft tissue sarcoma", saveFig=T)


## function to create plot for spearman correlation of species against human (descending in value)
correlation_by_value <- function(selected_cancer, saveFig = T) {
  data <- cancer_data %>% filter(cancer_type == selected_cancer) %>% arrange(desc(correlation))
  
  data$species <- factor(data$species, levels = data$species)
  
  p <- ggplot(data, aes(x = species, y = correlation, color = order)) +
    geom_point(size = 3, alpha = 0.8) +
    scale_color_manual(values = order_colors) +
    guides(color = guide_legend(ncol = 2)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 4), 
          legend.position = c(0.90, 0.75)) +
    labs(title = paste0("Spearman Correlation - ", selected_cancer),
         y = "Spearman Correlation",
         x = "Species (Ordered by Correlation)")
  
  if (saveFig == F) {
    return (p)
  }
  output_dir <- "figs/spearman_correlation/"
  processed_cancer_name <- gsub("[^A-Za-z0-9_]+", "_", selected_cancer)
  ggsave(paste0(output_dir,"ranked_correlation-",processed_cancer_name,".png"),
         plot = p, width = 12, height = 8, dpi = 300)
}
correlation_by_value("all", saveFig=T)
correlation_by_value("breast", saveFig=T)
correlation_by_value("soft tissue sarcoma", saveFig=T)

## function to return list of species names (ordered by correlation value)
ordered_species_list <- function(selected_cancer) {
  data <- cancer_data
  return (data %>%
            filter(cancer_type == selected_cancer) %>%
            arrange(desc(correlation)) %>% 
            select(species, correlation))
}
ordered_species_list("all")
ordered_species_list("breast")
ordered_species_list("soft tissue sarcoma")
