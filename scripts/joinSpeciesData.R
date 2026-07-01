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
general_cols <- c("chr", "start", "end", "up_distance", "down_distance", "upstream_gene", "downstream_gene")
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

CANCER_TYPES <- c(
  "all", "bladder", "breast", "central nervous system", "colon",
  "colorectal", "endometrial", "gastric", "glioma", "head and neck",
  "hepatocellular", "intestine", "kidney", "leukaemia", "liver",
  "lung", "lymphoma", "melanoma", "mesothelioma", "oesophagus",
  "other tumour types", "ovarian", "paediatric", "pancreas",
  "prostate", "rare other tumour types", "renal", "sarcoma", "skin",
  "small intestine", "soft tissue sarcoma", "testicular", "thyroid",
  "urothelial", "uterine"
)

# Example dataframe
# df$cancer_names contains comma-separated cancer names
# e.g. "lung, breast, nonsense"

clean_cancer_names <- function(x) {
  parts <- trimws(unlist(strsplit(x, ",")))
  
  # Keep only valid cancer types
  matched <- parts[parts %in% CANCER_TYPES]
  
  # If none matched, return "all"
  if (length(matched) == 0) {
    return("all")
  }
  
  # Remove duplicates and recombine
  paste(unique(matched), collapse = ", ")
}

# Apply to column
aggregated_data$cancer_type <- sapply(aggregated_data$cancer_type, clean_cancer_names)

aggregated_data$cancer_type <- sapply(aggregated_data$cancer_type, function(x) {
  parts <- trimws(unlist(strsplit(as.character(x), ",")))
  
  # Remove empty strings
  parts <- parts[parts != ""]
  
  # Add "all" if not already present
  parts <- unique(c("all", parts))
  
  paste(parts, collapse = ", ")
})

# save results
fwrite(aggregated_data,
            file='data/phyloP.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)

fwrite(aggregated_data[, ..cols.d], 
            file='data/phyloP_a-c.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)
fwrite(aggregated_data[, ..cols.m], 
            file='data/phyloP_d-l.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)
fwrite(aggregated_data[, ..cols.p], 
            file='data/phyloP_m-o.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)
fwrite(aggregated_data[, ..cols.z], 
            file='data/phyloP_p-z.tsv.gz',
            sep="\t",
            row.names=F,
            quote=F)

