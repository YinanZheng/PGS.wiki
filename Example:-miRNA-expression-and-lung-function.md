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

The miRNA data has been cleaned and normalized. You should always preprocess your genomic data before running PGS. PGS will center and scale the genomic data automatically before model fitting. It is **NOT** necessary to center and scale the covariates.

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

### 2. Pre-rank the genomic markers

First we need to determine the rank of the biomarkers, from most relevant ones to the least ones. In PGS package, preRank function can facilitate this step. To account for repeated measures, preRank provides two approaches: Linear Mixed-effect Model (LMM) or Generalized Estimation Equation (GEE).

>Site-by-site pre-ranking using LMM (default) and rank the miRNAs by p-values:

    prerank_LMM = preRank(y.vect, id.vect, M, COV)

>Site-by-site pre-ranking using GEE:

    prerank_GEE = preRank(y.vect, id.vect, M, COV, method = "GEE")

1) For categorical/binary variables, preRank will automatically create dummy variables, as long as they are in "factor" class.

2) If you just want to fit crude model without adjusting any covariates, just drop "COV", which is optional. But it is recommended to run adjusted model as it helps prioritize more relevant genomic marks.

3) If you want to keep the detailed site-by-site testing results, add parameter "write = T" in the function. preRank will export the results to a CSV file to current working directory.

###3. Run PGS

>Please note that every sample/participant/individual must have non-missing measures. PGS will drop any observations with at least one missing value (across genomic data and phenotype data). PGS will report missing information and put on hold for user's choice to continue PGS by dropping the observations with missing value or stop PGS. For example:

    >PGSfit = pgsfit(y.vect, id.vect, M, COV, preRank.vect, Pm.vect, lam.vect, seed = 2015)
    >Missing value check...
    >Missing value(s) exist in Dependent variable & Genomic data matrix. ID = 13,2. Any observation(s) with missing  value(s) will be dropped.
    >Do you want to continue? (y/n)

> Type "y" will continue to run PGS. Type "n" will stop PGS.

>We recommend LMM pre-ranking method as it is more efficient and stable based on our experiences. You can also try GEE pre-ranking results. Please make sure all the input genomic mark id can be found in the column names of the genomic dataset (M).

    preRank.vect = prerank_LMM

>Specify the vectors of tuning parameter Pm (number of top pre-ranked genomic marks) and lambda (penalization parameter)

    (Pm.vect <- seq(10,160,10))      # Initiate Pm sequence: Number of top ranking genomic marks
    (lam.vect <- exp(-seq(2,3.5, length = 30)))     # Initiate lambda sequence: Penalty parameter of PGEE

>If your computer have multiple cores, it is always recommended to enable parallel option (default). Drop "COV" argument if you want to fit unadjusted model. This fitting step takes a while (5-15 minutes).

    PGSfit <- pgsfit(y.vect, id.vect, M, COV, preRank.vect, Pm.vect, lam.vect, seed = 1)

>Display the estimation results.

    (est <- PGSfit$coefficients)

> The result matrix contains nine columns: estimate of each marks (Estimate), standard error (Std.err), z-statistics (z), P-value (P), 95% confident interval lower bound and upper bound (CI95.lower & CI95.upper), mean of each marks used to center the data (center), standard deviation of each marks used to scale the data (scale), and permutation P-value for variable selection (p.select).

>Because the estimation of penalized GEE is utilizing Newton-Raphson method, PGS will not throw away non-informative (i.e. true beta 0) marks but return very small coefficients. From PGS v0.1.3 and later version, permutation test is added in "pgsfit" function to assist variable selection. Specifically, y.vect is permuted for 101 times (using odd number to avoid ties) under the best Pm and lambda achieved based on the grid. For each variable, if the proportion of obtaining the observed estimate (beta) at least as extreme as the ones that are from permutation is less than 5%, then this variable is very likely to be an informative one. You can filter out the informative variables using p.select < 0.05. If you would like to make statistical inference, you can further use p-value < 0.05 to define significant results. There is no need to adjust for multiple comparison because penalized model circumvents multiple testing issues.

    # Select informative variables
    subset(est, p.select < 0.05)

    # Select informative and significant variables
    subset(est, p.select < 0.05 & P < 0.05)

###4. Plot the cross-validation error grid

    plotGrid(PGSfit)

>You should be be able to see a plot like this:

![](https://github.com/YinanZheng/PGS/blob/master/image/Example%20Plot.png)

The purple blocks visualize the cross-validation error for each combination of Pm and lambda. The darker block, the smaller cross-validation error. The numbers in the blocks indicate cross-validation error of the best model. The yellow number represents the combination of lambda and number of top miRNAs of the best converged model, which is reliable. The red numbers indicates the results are not converged and should be treated carefully -- usually including too many unrelated variables (large Pm) may lead to non-converged results. If all numbers are red, you may want to try smaller Pm. If the yellow numbers appears at the leftmost or rightmost margin, you may want to include smaller or larger lambda and rerun the PGS again. If the yellow number appears at the top margin, you need to consider to include more number of input marks (larger Pm), unless the number reaches PGS's limit, i.e., the total number of observations minus numbers of covariates -- PGS will automatically trim the exceeded Pm to the limit for you.