# **PGS**

This is a R package for penalized GEE model with grid search ([Zheng et al., Bioinformatics, 2014](http://www.ncbi.nlm.nih.gov/pubmed/24947752)). This package is designed for association study of high-dimensional/ultra-high dimensional genomic data (SNP, methylation, RNA expression, etc.) with repeated (>=2) measures. The outcome should be continuous variables.

##Install package

>Install package "Rcpp" and "RcppArmadillo":

    install.packages("Rcpp", "RcppArmadillo")

>Please make sure the Rcpp version is >= 0.11.6

    packageVersion("Rcpp")

>Install PGS package from source. Click [HERE](https://github.com/YinanZheng/PGS/releases/download/PGS_v0.0.2/PGS_0.0.2.tar.gz) to download the current version (v0.0.2):

    install.packages("PGS_0.0.2.tar.gz", repos = NULL, type = "source")

##Working examples

[Example: Micro RNA expression and lung function](https://github.com/YinanZheng/PGS/wiki/Example-1:-miRNA-expression-and-lung-function)

## Function list

**PGS**: Run PGS model

**plotGrid**: Plot cross-validation error grid

**prLMM**: Pre-rank genomic marks using linear mixed-effect model (LMM).

**prGEE**: Pre-rank genomic marks using generalized estimation equation method (GEE).