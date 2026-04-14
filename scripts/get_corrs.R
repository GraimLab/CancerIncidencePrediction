## Code to calculate spearman correlation of a subset of genes from a PhyloP results

## libraries
library(tidyverse)
library(data.table)

## function to return species path to cosmic data on hipergator
cosmic_path <- function(species) {
  cosmic_folder <- "/blue/james.cahill/gi.padovani/zoonomia_ARs/corrected_clean_runs_tss_EH_cosmic/"
  cosmic_suffix <- "_corrected_clean_tss_genes_EH_cosmic.txt"
  return (paste0(cosmic_folder, species, cosmic_suffix))
}

### Load data files
## Load the human data from the cosmic path
human_data <- fread(cosmic_path("Homo_sapiens"), header=T)
species <- fread("data/sp_genus_family_order.txt", header=F)$V1
non_primates <- fread("data/sp_genus_family_order.txt", header=F)[V3 != "Primates", V1]
# cancer_types_all <- fread("data/cancer_types.txt", sep="\n", header=F)$V1
cancer_types <- fread("data/cancer_types_filtered.txt", sep="\n", header=F)$V1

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
    ## using str_detect to detect presence of cancer type in species cancer value
    gene_matches <- which(str_detect(species_data$cancer_type, cancer)) # identify indices where genes are involved in the cancer subtype
    if (length(gene_matches) == 0) {
      print(paste0("0 matches in ", specie))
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
colnames(correlation.mat) <- c("Species", "Cancer_type", "Correlation")
head(correlation.mat)

end_t <- Sys.time()
print(end_t - start_t)

# save results
write.table(correlation.mat, 
            file='data/Species_correlations_g.tsv',
            sep="\t",
            row.names=F,
            quote=F)


## TODO: extract top n species per cancer type
## if desired, add more species by increasing n
# n <- 5
# top_species <- data.frame(
#   cancer_type = character(), matrix(character(), ncol = n, dimnames = list(NULL, NULL))
# )
# 
# for(cancer in cancer_types) {
#   species.df <- as.data.frame(correlation.mat) %>%
#     filter(Species %in% non_primates, Cancer_type == cancer) %>%
#     arrange(desc(Correlation)) %>%
#     head(n) %>%
#     drop_na() %>% 
#     select(Species)
#   
#   head(species.df)
#   top_species <- rbind(top_species,
#                        data.frame(
#                          cancer_type=cancer, t(species.df)
#                       ))
# }
# top_species <- top_species %>% column_to_rownames("cancer_type")
# View(top_species)


