# **PGS**

This is a R package for penalized GEE model with grid search ([Zheng et al., Bioinformatics, 2014](http://www.ncbi.nlm.nih.gov/pubmed/24947752)). This package is designed for association study of high-dimensional/ultra-high dimensional genomic data (SNP, methylation, RNA expression, etc.) with repeated (>=2) measures (compatible with single measurement in data). The outcome should be a continuous variable.

## Function list

**BJdata** is used to load and preview PGS built-in example datasets BJmirna and BJlung.

**pgsfit** is used to fit and determine the best results from penalized GEE method across pre-specified tunning parameter grid.

**plotGrid** is used to visualize the cross-validation (CV) error grid using a heat map.

**preRank** is used to fit mixed-effect models or generalize estimation equations across genomic marks and rank by coefficients or statistics.

##Working examples

[Example: Micro RNA expression and lung function](https://github.com/YinanZheng/PGS/wiki/Example:-miRNA-expression-and-lung-function)
