## Code to calculate spearman correlation of a subset of genes from a PhyloP results

## libraries
library(tidyverse)
library(data.table)

setwd("/orange/james.cahill/ngilman/CancerIncidencePrediction/")

# setwd("C:/Users/gi.padovani/OneDrive - University of Florida/MammalianCancer/corrected_clean_runs_tss_EH_cosmic/")
# kiley code: 
# species <- read.table('Species_list.txt')[,1] # One species per line. See example file

## function to return species path to cosmic data
cosmic_path <- function(species) {
  cosmic_folder <- "/blue/james.cahill/gi.padovani/zoonomia_ARs/corrected_clean_runs_tss_EH_cosmic/"
  cosmic_suffix <- "_corrected_clean_tss_genes_EH_cosmic.txt"
  return (paste0(cosmic_folder, species, cosmic_suffix))
}

### Load data files
## Load the human data from the cosmic path
human_data <- fread(cosmic_path("Homo_sapiens"), header=T)
species <- fread("data/sp_genus_family_order.txt", header=F)$V1
# cancer_types <- fread("data/cancer_types_filtered.txt", sep="\n", header=F)$V1
cancer_types <- fread("data/cancer_types.txt", sep="\n", header=F)$V1
cancer_subset <- TRUE

## Create empty correlation data object
correlation.vec <- vector("list", (length(species) * (length(cancer_types) + 1)))
start_t <- Sys.time()

index <- 1
for (specie in unique(species)) {
  species_data <- fread(cosmic_path(specie), header=T)
  correlation_value <- cor(human_data[,"lnlratio"], species_data[,"lnlratio"], method='spearman')
  result <- c(species = specie, cancer_type="all", correlation=correlation_value)
  correlation.vec[[index]] <- result
  index <- index + 1
  
  # if a subset isnt being provided to check against, analyze all cancer types present for a species
  if (cancer_subset == FALSE) {
    cancer_types <- unique(species_data$cancer_type)
  }
  
  for (cancer in cancer_types) {
    gene_matches <- which(species_data$cancer == cancer) # identify indices where genes are involved in the cancer subtype
    if (length(gene_matches) == 0) {
      next
    }
    subtype_correlation_value <- cor(human_data[gene_matches,"lnlratio"], species_data[gene_matches,"lnlratio"], method='spearman')
    subtype_result <- c(species = specie, cancer_type=cancer, correlation=subtype_correlation_value)
    correlation.vec[[index]] <- subtype_result
    index <- index + 1
  }
  end_t <- Sys.time()
  print(end_t - start_t)
}

correlation.mat <- do.call(rbind, correlation.vec)
end_t <- Sys.time()
print(end_t - start_t)

# save results
write.table(correlation.mat, file='data/Species_correlations_g.txt', row.names=F)

## Now reduce to the top n species per cancer type

## Create empty correlation data object
top_species <- data.frame(cancer_type=NA, species=NA, correlation=NA)
n <- 5 # The number of species you want to grab

for(j in unique(dat$cancer_type)) {
  sorted_data <- corrs_species[corrs_species$cancer_type==j,]
  sorted_data <- sorted_data[with(sorted_data, order(-correlation)),]
  for(k in 1:n) { top_species <- top_species %>% add_row(sorted_data[k,]) }
}

## Remove the first NA row, and any others
top_species <- top_species %>% drop_na()

## Save top results to file
write.table(top_species, file='Top_species_correlations_g.txt')




