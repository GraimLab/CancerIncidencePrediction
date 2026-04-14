## Code to join the species data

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
human_data <- human_data[, .SD[1], by=name]

species <- fread("data/sp_genus_family_order.txt", header=F)$V1
non_primates <- fread("data/sp_genus_family_order.txt", header=F)[V3 != "Primates", V1]

## Join data based on regions
start_t <- Sys.time()
aggregated_data <- copy(human_data)
for (specie in unique(species)) {
  if (specie == "Homo_sapiens") {
    next
  }
  species_data <- fread(cosmic_path(specie))[, c("name", "lnlratio")]
  species_data <- species_data[, .SD[1], by=name]
  setnames(species_data, "lnlratio", paste0("lnlratio_", specie))
  
  aggregated_data <- merge(
    aggregated_data,
    species_data,
    by="name",
    all.x = T
  )
  
  end_t <- Sys.time()
  print(end_t - start_t)
}
general_cols <- c("chr", "start", "end", "up_distance", "down_distance", "upstream_gene", "downstream_gene", "cosmic_gene")
lnlratio.d <- paste0("lnlratio_", species[species < "D"])
lnlratio.m <- paste0("lnlratio_", species[species >= "D" & species < "M"])
lnlratio.p <- paste0("lnlratio_", species[species >= "M" & species < "P"])
lnlratio.z <- paste0("lnlratio_", species[species >= "P"])

base_cols <- setdiff(names(aggregated_data),
                     union(general_cols,
                           union(
                             union(lnlratio.d, lnlratio.m),
                             union(lnlratio.p, lnlratio.z)
                           )
                     ))

# Partition dataframe into 4 sections based on lexicogrpahical ordering of species
# force inclusion of human df

cols.d <- union(base_cols, lnlratio.d)
cols.m <- union(base_cols, setdiff(lnlratio.m, "lnlratio_Homo_sapiens"))
cols.p <- union(base_cols, lnlratio.p)
cols.z <- union(base_cols, lnlratio.z)

# save results
fwrite(aggregated_data,
            file='data/phyloP.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)

fwrite(aggregated_data[, ..cols.d], 
            file='data/phlyoP_a-c.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)
fwrite(aggregated_data[, ..cols.m], 
            file='data/phlyoP_d-l.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)
fwrite(aggregated_data[, ..cols.p], 
            file='data/phlyoP_m-o.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)
fwrite(aggregated_data[, ..cols.z], 
            file='data/phlyoP_p-z.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)

