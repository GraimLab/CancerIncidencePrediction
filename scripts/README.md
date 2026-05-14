
### add_taxonomy.py
<description>

### match_code5.py
<description>

### Alphagenome.ipynb
Jupyter notebook containing API Calls to alphagenome to perform
In Silico Mutagenesis on regulatory regions that are found to be
important by the model.

### joinSpeciesData.R
R Script to concatentate lnlratios of all species into a single
file (broken into four subsections for github hosting purposes).

Result used by website to recalculate correlations for specified genes.

### model.R
Fit GLM models for predicting cancer incidence based on regulatory regions 
phyloP scores. Vary alpha parameter between trained models evaluating imapct.

10 models trained, alpha values ranging from [0, 0.1, ..., 0.9, 1]. 
Model 6 was chosen.

### get_corrs.R
Calculate spearman correlation between human and species 
based on phyloP values for regulatory regions.

### single_spearman.R
Produce dotplot with ranked spearman values by species for single cancer type.

### heatmap.R
Produce heatmap for species x cancer type based on correlation to human values.

