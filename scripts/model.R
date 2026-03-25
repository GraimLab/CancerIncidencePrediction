## Dependencies / Package Installation
if (!requireNamespace("glmnet", quietly = TRUE)) {
  install.packages("glmnet")
  library(glmnet)
} else {
  library(glmnet)
}

library(data.table)

## Loading data
zoonomia_data <- read.csv("zoonomia_IR_successful_sp.csv")
head(zoonomia_data)

y <- as.numeric(zoonomia_data$Malignancy_Prevalence)
species_names <- zoonomia_data$Zoonomia_Species
head(species_names, n=5)

# Combine lnratio of all the regions 808k for 121 species
# takes about up to 2 minutes 
start_t <- Sys.time()
x_matrix <- matrix(nrow = 0, ncol = 808537)
base_path <- "/blue/james.cahill/gi.padovani/zoonomia_ARs/complete_tss_EH_species/"

x_list <- vector("list", length(species_names))
for (i in seq_along(species_names)) {
  print(paste0("reading species #", i, " : ", species_names[i]))
  file_path <- paste0(base_path, species_names[i], "_full_tss_EH.txt")
  data <- fread(file_path)
  x_list[[i]] <- data$lnlratio
}
x_matrix <- do.call(rbind, x_list)  

end_t <- Sys.time()
print(end_t - start_t)

## Create glm models at a variety of alphas to compare mse error
alphas <- seq(0,1,0.1)
glm_list <- vector("list", length(alphas))
for (i in seq_along(glm_list)) {
  start_t <- Sys.time()
  
  # adds glm models for alpha [0.1, 1] in steps of 0.1
  glm_list[[i]] <- cv.glmnet(x_matrix, y, alpha = alphas[i])
  print(glm_list[[i]])
  
  end_t <- Sys.time()
  print(end_t - start_t)
}

# get lambda min and 1se from different glm models and plot 
lambda_min <- sapply(glm_list, function(fit) fit$lambda.min)
lambda_1se <- sapply(glm_list, function(fit) fit$lambda.1se)

plot(alphas[2:11], lambda_min[2:11],
  type = "b", lwd = 2, pch = 16, col = "steelblue",
  ylim = range(c(lambda_min[2:11], lambda_1se[2:11])),
  xlab = "Alpha", ylab = "Lambda",
  main = "Lambda.min vs Lambda.1se by Alpha")

lines(alphas[2:11], lambda_1se[2:11], type = "b", lwd = 2, pch = 16, col = "tomato")
abline(v = alphas[which.min(lambda_min[2:11])], lty = 2, col = "steelblue", lwd = 2)
abline(v = alphas[which.min(lambda_1se[2:11])], lty = 2, col = "tomato",    lwd = 2)

legend("topleft",
  legend = c("lambda.min", "lambda.1se"),
  col    = c("steelblue", "tomato"),
  lty    = 1, pch = c(16, 16))

## extract lasso model
# alpha = 1
glm_lasso <- glm_list[[length(glm_list)]]
print(glm_lasso)
plot(glm_lasso)

coefs <- coef(glm_lasso, s = "lambda.min")
nonzero_coefs <- coefs[coefs[,1] != 0, , drop = FALSE]

# subset feature matrix to variables in the model
col_indices <- as.integer(sub("V", "", rownames(nonzero_coefs)[-1]))
x_selected <- x_matrix[, col_indices]
dim(x_selected)

species_1_info <- fread(paste0(base_path, species_names[1], "_full_tss_EH.txt"))
colnames(x_selected) <- species_1_info[col_indices, name]
rownames(x_selected) <- species_names
head(x_selected)


## Save the feature matrix (species X genomic regions considered by model)
write.table(x_selected,
  file = "../results/x_selected.txt",
  sep = "\t", quote = FALSE)

## Extracting subsets of the data files to be just the regions considered by the model
for (i in 1:length(species_names)) {
  species_file <- fread(paste0(base_path, species_names[i], "_full_tss_EH.txt"))
  reg_info <- species_file[col_indices, ]
  write.table(reg_info,
    file = paste0("../results/reg_info/", species_names[i], "_reg_info.txt"),
    sep = "\t", quote = FALSE, row.names = FALSE)
}

dim(fread(paste0(base_path, species_names[1], "_full_tss_EH.txt")))
dim(fread(paste0("../results/", species_names[1], "_reg_info.txt")))



## Extracting subsets of the data files to be just the regions considered by the model
for (i in 1:length(species_names)) {
  species_file <- fread(paste0(base_path, species_names[i], "_full_tss_EH.txt"))
  reg_info <- species_file[col_indices, ]
  write.table(reg_info,
              file = paste0("../results/reg_info/", species_names[i], "_reg_info.txt"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

dim(fread(paste0(base_path, species_names[1], "_full_tss_EH.txt")))
dim(fread(paste0("../results/", species_names[1], "_reg_info.txt")))



## Extracting subsets of the data files to be just the regions considered by the model
for (i in 1:length(species_names)) {
  species_file <- fread(paste0(base_path, species_names[i], "_full_tss_EH.txt"))
  reg_info <- species_file[col_indices, ]
  write.table(reg_info,
              file = paste0("../results/reg_info/", species_names[i], "_reg_info.txt"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

dim(fread(paste0(base_path, species_names[1], "_full_tss_EH.txt")))
dim(fread(paste0("../results/", species_names[1], "_reg_info.txt")))



## Extracting subsets of the data files to be just the regions considered by the model
for (i in 1:length(species_names)) {
  species_file <- fread(paste0(base_path, species_names[i], "_full_tss_EH.txt"))
  reg_info <- species_file[col_indices, ]
  write.table(reg_info,
              file = paste0("../results/reg_info/", species_names[i], "_reg_info.txt"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

dim(fread(paste0(base_path, species_names[1], "_full_tss_EH.txt")))
dim(fread(paste0("../results/", species_names[1], "_reg_info.txt")))



