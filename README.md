# Cancer Incidence Prediction


**Authors:** Giada Padovani, Leslie A. Smith, Nathan P. Gilman, Geesa V Daluwatumulle, Bria S.
Smith, Ji-Hyun Lee, James A. Cahill, Kiley Graim

**Paper:** [IN SUBMISSION](replace with links)



## Abstract

Translating pre-clinical cancer discoveries into effective human treatments is challenging.
A significant barrier to success is the translation gap between model organisms and human
studies. Utilizing species with higher clinical and genomic similarity to human diseases as
non-traditional model organisms, such as dog models of breast cancer and sarcomas, can
overcome this gap, leading higher success rates and highlighting the promise of
comparative oncology. Suitable model organisms for cancer will be those who share high
genomic similarity with humans across genes associated with the given cancer. One way of
identifying genomic similarity is to analyze evolutionary information across mammals. Here,
we apply PhyloP across the 241 mammalian species in the Zoonomia genome alignment to
identify conserved and accelerated regions across mammalian species and compare it to a
null model with shuffled genomic information. We trained an elastic net model on these
scores to predict malignancy prevalence across species. The 116 genomic regions retained
by the model include enhancers linked to AR (prostate), ZEB1 (CCRCC and melanoma) and
COL3A1 (lipoblastoma). Comparing each species with human by cancer type, we found that
the orders of Rodentia and Carnivora correlate most strongly with human, although mouse
showed only weak correlation with human. For example, in soft tissue sarcoma, the hazel
dormouse shows more similarity to human than dogs. These results suggest that regulatory
evolution can guide better animal model selection by linking conservation at cancer-
associated regions to malignancy prevalence and to similarity with human, pointing to
candidates for experimental validation.

## Citation

If you find this work useful, please cite:
```bibtex
@inproceedings{Padovani2026CancerIncidencePrediction,
  title     = {CancerIncidiencePrediction},
  author    = {Padovani, Giada},
  booktitle = {conference/journal},
  year      = {2026}
}
```

---
