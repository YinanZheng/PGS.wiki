PGS <- function (y.vect, 
id.vect, 
M, 
COV, PS, Pm.vect, lam.vect, n, 
    m, rho = 0.3, fold = 10, sigcut = 10^-3, eps = 10^-10, eps.stop = 0, 
    max.step = 50, corr_str = "ar1", parallel = TRUE, seed = NULL) 