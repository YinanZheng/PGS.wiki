### 1. Prepare the example data

>Initiate a folder as your working directory.

    setwd("Your Working Directory")

>Load PGS package (install the package [here](https://github.com/YinanZheng/PGS/releases)):

    library(PGS)
    ?PGS

>Load and preview the built-in sample datasets 'BJmirna' and 'BJlung':

    BJdata()

Usually you will have two sets of data at hand: one phenotype/clinical data, one genomic data. Two datasets should be linked by identifiers such as subject ID/sample ID. You should first correctly merge the phenotype/clinical data with the genomic data. It is easier to merge only necessary phenotype/clinical variables as long as you think they are potential confounders (such as age, gender, sex, etc.)

>For more information about the two datasets:

    ?BJdata

In this example data, the subject ID is the "SID" column, the "WD" column specifies the two examination days (repeated measurements).

The miRNA data has been cleaned and normalized. You should always preprocess your genomic data before running PGS. PGS will center and scale the genomic data automatically before model fitting, then beta estimates will be turned back to original scale.

>Make sure the binary/categorical/ordinal variables are in "factor" class. In this example, "gender", "heat", and "cigwear" are binary variables denoted by character strings.

    BJlung$gender = factor(BJlung$gender)
    BJlung$heat = factor(BJlung$heat)
    BJlung$cigwear = factor(BJlung$cigwear)

>Merge mirna and pheno dataset:

    BJ_dat <- merge(BJmirna, BJlung, by=c("SID","WD"))

>The data must be sorted by study subject id and multiple measurement indicator:

    BJ_dat <- BJ_dat[with(BJ_dat, order(SID, WD)), ]

>Prepare the data:

    y.vect <- BJ_dat$FEV1       ### Extract dependent variable
    id.vect <- BJ_dat$SID       ### Extract subject ID variable to indicate repeated measures
    M <- BJ_dat[,3:168]         ### Extract microRNA data matrix (row=samples, column=miRNA probes)
    COV <- BJ_dat[,170:179]     ### Extract covariate data matrix

### 2. Sure independent screening

First we need to determine the rank of the miRNAs to prioritize the most important ones rather than the majority noise miRNAs. In PGS package, sis function can facilitate this step. To account for repeated measures, sis provides two approaches: Linear Mixed-effect Model (LMM) or Generalized Estimation Equation (GEE). sis also supports single measures using simple/multiple linear regression.

>Sure independent screening using LMM (default) and rank the miRNAs by p-values:

    sis_LMM = sis(y.vect, id.vect, M, COV)

>Sure independent screening using GEE:

    sis_GEE = sis(y.vect, id.vect, M, COV, method = "GEE")

1) For categorical/binary variables, sis will automatically create dummy variables, as long as they are in "factor" class.

2) If you just want to fit crude model without adjusting any covariates, just drop "COV", which is optional. But it is recommended to run adjusted model as it helps identify more useful biomarkers.

3) If you want to keep the detailed sure independent screening results, add parameter "write = T" in the function. sis will export the coefficient estimates and testing results to a CSV file to current working directory.

4) We recommend LMM screening as it is less likely to select false positive variables an hence PGS based on that will be more stable. You can also try GEE screening for comparison if the high-dimensional data structure is unknown. Please make sure all the input variables names (or IDs) can be found in the column names of the high-dimensional dataset (M).

>Display screening summary results:

    sis_LMM
    >A total of 166 marks were tested using LMM. 
    >1 marks with BH.FDR < 0.05

>Plot sure independent screening diagnosis plot:

    plot(sis_LMM)

Left panel shows the histogram of raw p-values from screening. Right panel shows the Q-Q plot of -log10(p-values).

![](https://github.com/YinanZheng/PGS/blob/master/image/Example_SIS.png)

>Extract the coefficient estimates and testing results from screening. Report result with BH FDR < 0.05 (parameter "fdr" = 0.05). You can also try raw p value cutoff (parameter "p") and Bonferroni adjusted p value cutoff (parameter "bonferroni"). By default, all three filter parameter is 1 to return complete screening results.

    coef(sis_LMM, fdr = 0.05)

###3. Run PGS

>Please note that every sample/participant/individual must have non-missing measures. PGS will drop any observations with at least one missing value (across genomic data and phenotype data). PGS will report missing information and put on hold for user's choice to continue PGS by dropping the observations with missing value or stop PGS. For example:

    >PGSfit = pgsfit(y.vect, id.vect, M, COV, sis_LMM, seed = 1)
    >Missing value check...
    >Missing value(s) exist in Dependent variable & Genomic data matrix. ID = 13,2. Any observation(s) with missing  value(s) will be dropped.
    >Do you want to continue? (y/n)

> Type "y" will continue to run PGS. Type "n" will stop PGS.

>If your computer have multiple cores, it is always recommended to enable parallel option (default). Drop "COV" argument if you want to fit unadjusted model. For illustration purpose, we will do a comprehensive search, therefore this fitting step takes a while (5-15 minutes).

    PGSfit = pgsfit(y.vect, id.vect, M, COV, sis_LMM_par, lambda.lim = c(3,5), pm.n = 14, pm.max = 140, seed = 1)

>Here, lambda.lim = c(3,5) confines the limit of changing lambda for PGS to tune lambda. The lambda sequence is generated by exp(-seq(lambda.lim[1], lambda.lim[2], length = lambda.n)). lambda.n specifies how many lambda to search. It is not recommended to use a number less than 30 (default); both pm.n = 14 and pm.max = 140 specify the searching range of top Pm variables. Specifically, PGS will search starting from top 10, top20, top30, ... , to top 140 variables (default is 10 levels and max Pm = n/log10(n), where n is the total number of observations). 

>Display the estimation results.

    PGSfit
    >Warning: smallest error achieved at Pm = 140 and -ln(lambda) = 4.52 but PGS did not converge within 50 iternations   (convergence error = 3.48454752804026e-05 > the preset threshold: 1e-05 . PGS will continue searching among the converged results.
    >The best selection results achieved using top 110 marks with -ln(lambda) = 4.31 

> Here we can see PGS threw a warning. The best results in terms of smallest cross-validation (CV) error can be achieved at Pm = 140 and -ln(lambda) = 4.52. However this result is not converged. Thus PGS continued to search and found the smallest CV error among converged results. After PGS fitting, a diagnosis plot is very useful for better understanding of the grid search results:

    plot(PGSfit)

![](https://github.com/YinanZheng/PGS/blob/master/image/Example_PGS.png)

> You can use p-value < 0.05 to define significant results. There is no need to adjust for multiple comparison.

    coef(PGSfit)

> coef method will retrive the nonzero significant (p<0.05) results by default (nonzero = TRUE, and p.threshold = 0.05). 

1) The purple blocks visualize the CV error (times by 10) for each combinations of Pm and lambda. The darker block, the smaller CV error. Grey blocks indicates the CV error at these Pm and lambda were too high to plot. The numbers in the blocks indicate CV error of the best model of that Pm level. The yellow number represents the combination of lambda and number of top miRNAs of the best converged model.

2) The red numbers indicates the results are not converged and should be treated carefully -- usually including too many unrelated variables (large Pm) may lead to non-converged results (such as Pm > 120 in Beijing study). If all numbers are red, you may want to play around the Pm and Lambda. If the yellow numbers appears at the leftmost or rightmost margin, you may want to include smaller or larger lambda and rerun the PGS again. If the yellow number appears at the top margin, you need to consider to include more number of input marks (larger Pm), unless the number reaches PGS's limit, i.e., the total number of observations minus numbers of covariates -- PGS will automatically trim the exceeded Pm to the limit for you.

3) The two columns in the rightmost include the number of variables with p-value < 0.05 or non-zero estimates, excluding covariates (COV). Usually the number of non-zero variables can increase when Pm increases, whereas the number of significant variables may reach a stable number (indicating no more true variables to be collected).
