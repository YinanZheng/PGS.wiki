# **PGS**

This is a R package for penalized GEE model with grid search ([Zheng et al., Bioinformatics, 2014](http://www.ncbi.nlm.nih.gov/pubmed/24947752)). This package is designed for association study of high-dimensional/ultra-high dimensional genomic data (SNP, methylation, RNA expression, etc.) with repeated (>=2) measures. The outcome should be a continuous variable.

##Install PGS R package

(Editing)

##Working examples

[Example: Micro RNA expression and lung function](https://github.com/YinanZheng/PGS/wiki/Example:-miRNA-expression-and-lung-function)

## Function list

**PGS**: Run PGS model

**plotGrid**: Plot cross-validation error grid

**preRank**: Pre-rank genomic marks. Currently this function enables linear mixed-effect model (LMM) and generalized estimation equation (GEE) method.