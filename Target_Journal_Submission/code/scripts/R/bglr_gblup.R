# Fully Bayesian GBLUP with BGLR (Perez and de los Campos 2014), RKHS model with K = G.
# Called by kincp.models.bayes.bglr_variance_draws(); arguments:
#   1: input directory with eig_vectors.bin, eig_values.bin, y.bin (float64, column-major) and dims.txt
#   2: nIter  3: burnIn  4: thin  5: seed
# Writes draws.csv with columns varE, varU (one row per saved post-burn-in iteration).
suppressMessages(library(BGLR))
a <- commandArgs(trailingOnly = TRUE)
dir <- a[1]; nIter <- as.integer(a[2]); burnIn <- as.integer(a[3]); thin <- as.integer(a[4]); seed <- as.integer(a[5])
dims <- scan(file.path(dir, "dims.txt"), quiet = TRUE)
n <- dims[1]; r <- dims[2]
V <- matrix(readBin(file.path(dir, "eig_vectors.bin"), "double", n * r), n, r)
d <- readBin(file.path(dir, "eig_values.bin"), "double", r)
y <- readBin(file.path(dir, "y.bin"), "double", n)
set.seed(seed)
old <- setwd(dir)
fm <- BGLR(y = y, ETA = list(list(V = V, d = d, model = "RKHS")), nIter = nIter, burnIn = burnIn,
           thin = thin, saveAt = "bglr_", verbose = FALSE)
varE <- scan("bglr_varE.dat", quiet = TRUE)
varU <- scan("bglr_ETA_1_varU.dat", quiet = TRUE)
keep <- seq_along(varE) > burnIn / thin
write.csv(data.frame(varE = varE[keep], varU = varU[keep]), "draws.csv", row.names = FALSE)
cat(sprintf("%.6f %.6f\n", fm$varE, fm$ETA[[1]]$varU), file = "posterior_means.txt")
setwd(old)
