### 1. Prepare the example data

>Initiate a folder as your working directory. Download the latest tar.gz package [here](https://github.com/YinanZheng/PGS/releases) to the working directory.

    setwd("Your Working Directory")

>Install and Load PGS package:

    install.packages("PGS_1.0.tar.gz",repos = NULL,type="source")
    library(PGS)

>Load the sample data:

    data(mirna)
    data(pheno)

`Usually you will have two sets of data at hand: one phenotype/clinical data, one genomic data. Two datasets should be connected by some identifiers such as subject id/sample id. You should first correctly merge the phenotype/clinical data with the genomic data. It is easier to merge only necessary phenotype/clinical variables as long as you think they are potential confounders (such as age, gender, sex, etc.)`

>Take a look at the data:

    head(mirna)

`"mirna" dataset contains 166 whole blood miRNAs expression data for 120 participants. Each participant has two measurement with 2 weeks apart. The miRNA expression data has been normalized across sample.`

    head(pheno)

`"pheno" dataset contains phenotype/clinical information of the 120 participants'`

`FEV1: Forced expiratory volume in 1 second. This is one measurement of lung function. The goal is to find the associated miRNAs with lung function. The other variables with lower case column names are potential confounders that we would like to adjust for.`

`In this example data, the ID is "SID" column, the "WD" column indicates the examination day.`

`Rows represent observation/record/measurement of each sample; Columns represent variables/biomarkers/predictors.`

`It is **NOT** necessary to scale the data.`

>Merge mirna and pheno dataset:

    DATA <- merge(mirna, pheno, by=c("SID","WD"))

>The data must be sorted by study subject id and multiple measurement indicator:

    DATA <- DATA[with(DATA, order(SID, WD)), ]

### 2. Pre-rank the genomic markers

`First we need to determine the rank of the biomarkers. This can be done by various ways. For example, rank by correlation with outcomes, or rank by p-values/t-statistics from site-by site statistical testing.`

`In the example we used site-by-site testing. To account for repeated measures, you can use either Generalized Estimation Equation (GEE) method or Linear Mixed-effect Model (LMM)`

>Site-by-site pre-ranking using LMM:

    # install.packages("lme4")
    require(lme4)

    ### Extract outcome, biomarkers(miRNAs), and confounder variables
    y.vect<-DATA$FEV1      ### Extract dependent variable
    id.vect<-DATA$SID      ### Extract subjuect id variable to indicate repeated measures
    M<-as.matrix(DATA[,3:168])        ### Extract microRNA data matrix (row=samples, column=miRNA probes)
    COV<-as.matrix(DATA[,170:179])    ### Extract covariate data matrix
    mirnames=colnames(M)              ### Extract miRNA names
    conf.names=colnames(COV)          ### Extract confounder names

    ps_lmm<-matrix(ncol=3,nrow=ncol(M))
    for(i in 1:ncol(M)){
      g1<-lmer(y.vect~M[,i]+COV+(1|id.vect))      # adjusted for the 10 confounders
      ps_lmm[i,2]<-summary(g1)$coefficients[2,1]  # point estimate
      ps_lmm[i,3]<-summary(g1)$coefficients[2,3]  # t value
    }

    ps_lmm[,1]<-seq(from=1,to=ncol(M))  # recode the original order of miRNA
    rownames(ps_lmm)<-colnames(M)
    ps_lmm<-ps_lmm[order(-abs(ps_lmm[,3])), ]         # order by t values
    colnames(ps_lmm)<-c("ID","estimate","t-value")
    pvalue<-2*(1-pnorm(abs(ps_lmm[,3])))   # lmer function does no offer p-values but we could roughly calculate ones
    ps_lmm<-data.frame(cbind(ps_lmm,pvalue))

    ps_lmm$BH.FDR=p.adjust(ps_lmm$pvalue,"fdr")     # calculate Benjamini and Hochberg FDR
    ps_lmm$Bonferroni=p.adjust(ps_lmm$pvalue,"bonferroni")       # calculate Bonferroni adjusted p-value

    head(ps_lmm)
    write.csv(ps_lmm,"PS_LMM.csv")


>Site-by-site pre-ranking using GEE:

    # install.packages("geepack")
    require(geepack)

    ps_gee<-matrix(ncol=3,nrow=ncol(M))
    for(i in 1:ncol(M)){
      g1<-geeglm(y.vect~M[,i]+COV,id=id.vect)
      ps_gee[i,2]<-summary(g1)$coefficients[2,1]    # point estimate
      ps_gee[i,3]<-summary(g1)$coefficients[2,4]    # p values
    }
    ps_gee[,1]<-seq(from=1,to=ncol(M),by=1)  # recode the original order of the miRNA
    rownames(ps_gee)<-colnames(M)
    ps_gee<-data.frame(ps_gee[order(ps_gee[,3]), ])    # order by p values
    colnames(ps_gee)<-c("ID","estimate","pvalue")

    ps_gee$BH.FDR=p.adjust(ps_gee$pvalue,"fdr")       # calculate Benjamini and Hochberg FDR
    ps_gee$Bonferroni=p.adjust(ps_gee$pvalue,"bonferroni")       # calculate Bonferroni adjusted p-value

    head(ps_gee)
    write.csv(ps_gee,"PS_GEE.csv")


###3. Run PGS

>Prepare the dependent variable, independent variables (genomic data + phenotype data), and ID variable.

    y.vect<-DATA$FEV1              # Extract dependent variable
    id.vect<-DATA$SID              # Extract subjuect id variable to indicate repeated measures
    M<-as.matrix(DATA[,3:168])     # Extract genomic data matrix (row=samples, column=miRNA probes)
    COV<-as.matrix(DATA[,170:179]) # Extract covariate data matrix

>Please note that every sample/participant must have nonmissing and same times of repeated measurement.

    n=120   # Sample Size
    m=2     # Repeated measurement times

    PS_LMM<-read.csv("PS_LMM.csv")   # Import LMM prescreening results (LMM-based PGS)
    PS_GEE<-read.csv("PS_GEE.csv")   # Import GEE prescreening results (GEE-based PGS)

>For illustration, we use LMM pre-ranking results. You can also try GEE.

    PS = PS_LMM
    (Pm.vect<-c(seq(30,160,10),166))      # Initiate Pm sequence: Number of top ranking biomarkers
    (lam.vect<-seq(0.02, 0.5, 0.02))      # Initiate lambda sequence: Penalty parameter of PGEE

>If your computer have multiple core, it is recommended to enable parallel option. This step takes a while to finish.

    PGSfit = PGS(y.vect, id.vect, M, COV, PS, Pm.vect, lam.vect, n, m, seed=1, parallel = TRUE)

>Display the estimation results.

    PGSfit$coefficients

###4. Plot the cross-validation error grid

    plotGrid(PGSfit)

>You should be be able to see a plot like this:

![](https://github.com/YinanZheng/PGS/blob/master/image/Example1%20Plot.png)
