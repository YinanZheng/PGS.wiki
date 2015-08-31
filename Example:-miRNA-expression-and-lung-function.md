### 1. Prepare the example data

>Initiate a folder as your working directory. Download the latest tar.gz package [here](https://github.com/YinanZheng/PGS/releases) to the working directory.

    setwd("Your Working Directory")

>Load PGS package:

    library(PGS)

>Load the sample data:

    data(mirna)
    data(pheno)

Usually you will have two sets of data at hand: one phenotype/clinical data, one genomic data. Two datasets should be connected by some identifiers such as subject id/sample id. You should first correctly merge the phenotype/clinical data with the genomic data. It is easier to merge only necessary phenotype/clinical variables as long as you think they are potential confounders (such as age, gender, sex, etc.)

>Take a look at the data:

    head(mirna)

"mirna" dataset contains 166 whole blood miRNAs expression data for 120 participants. Each participant had two measurements with 2 weeks apart. The miRNA expression data has been pre-processed and normalized across sample. It is always required to normalize genomic data before conducting PGS.

    head(pheno)

"pheno" dataset contains phenotype/clinical information of the 120 participants'

FEV1: Forced expiratory volume in 1 second. This is the measurement of lung function. The goal is to find the associated miRNAs with lung function. The other variables in lower case column names are potential confounders that we would like to adjust for.

In this example data, the subject ID is the "SID" column, the "WD" column indicates the two examination days.

It is **NOT** necessary to scale the data, since we want to maintain the interpretability of the results.

>Merge mirna and pheno dataset:

    DATA <- merge(mirna, pheno, by=c("SID","WD"))

>The data must be sorted by study subject id and multiple measurement indicator:

    DATA <- DATA[with(DATA, order(SID, WD)), ]

>Make sure the binary/categorical/ordinal variables are in "factor" class. In this example, "gender" and "cigwear" are binary variables.

    pheno$gender = factor(pheno$gender)
    pheno$cigwear = factor(pheno$cigwear)


### 2. Pre-rank the genomic markers

First we need to determine the rank of the biomarkers. This can be done by various ways. For example, you can rank by correlation with outcomes, or rank by p-values/t-statistics from site-by site statistical testing.

In this example we used site-by-site testing, which is also recommended to produce more meaningful results in the end. To account for repeated measures, we can use either Linear Mixed-effect Model (LMM) or Generalized Estimation Equation (GEE).

>Prepare the data:

    y.vect<-DATA$FEV1              ### Extract dependent variable
    id.vect<-DATA$SID              ### Extract subjuect id variable to indicate repeated measures
    M<-DATA[,3:168]                ### Extract microRNA data matrix (row=samples, column=miRNA probes)
    COV<-DATA[,170:179]            ### Extract covariate data matrix

>Site-by-site pre-ranking using LMM:

    prerank_LMM = preRank(y.vect, id.vect, M, COV, method = "LMM", parallel = T, write = T)

>Site-by-site pre-ranking using GEE:

    prerank_GEE = preRank(y.vect, id.vect, M, COV, method = "GEE", parallel = T, write = T)

You don't have to worry about the factor variables involved in model fitting. The function will create dummy variables automatically for you, as long as you make them in "factor" class before you insert them in the function.

###3. Run PGS

>Please note that every sample/participant/individual must have non-missing measures. PGS will drop any observations with at least one missing value (across genomic data and phenotype data).

>We use LMM pre-ranking results for illustration. You can also try GEE. We only need the ordered list of miRNA IDs. Please make sure all the input genomic mark id can be found in the column names of the genomic dataset (M).

    preRank.vect = rownames(prerank_LMM)

>Specify the vectors of tuning parameter Pm (number of top pre-ranked genomic marks) and lambda (penalization parameter)

    (Pm.vect<-c(seq(30,160,10),166))      # Initiate Pm sequence: Number of top ranking genomic marks
    (lam.vect<-seq(0.02, 0.5, 0.02))      # Initiate lambda sequence: Penalty parameter of PGEE

>If your computer have multiple cores, it is always recommended to enable parallel option (default). This fitting step takes a while to finish (10-20 minutes).

    PGSfit = PGS(y.vect, id.vect, M, COV, preRank.vect, Pm.vect, lam.vect, seed = 1, parallel = TRUE)

>Display the estimation results.

    (est <- PGSfit$coefficients)

>You can use p-value < 0.05 to define significant results, since PGS circumvents multiple testing issues. From prediction point of view, you can further select predictors with absolute estimates > 0.001

    subset(est, P < 0.05)
    subset(est, abs(Estimate) > 0.001 & P < 0.05)

###4. Plot the cross-validation error grid

    plotGrid(PGSfit)

>You should be be able to see a plot like this:

![](https://github.com/YinanZheng/PGS/blob/master/image/Example%20Plot.png)

The purple blocks visualize the cross-validation error for each combination of Pm and lambda. The darker block, the smaller cross-validation error. The smaller white plus signs indicate the best model under the Pm. The bigger yellow plus sign represent the best model overall. You need to make sure no plus sign appear at the leftmost or rightmost margin, which suggest that you may need to try larger/smaller lambda.