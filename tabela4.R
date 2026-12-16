###############################################################################
## tabela4.R  Table 4 of the paper: comparison of longitudinal trajectories
## in the joint model (Model 2, MCEM fit), Taiwan elderly data.
##
## For each candidate trajectory L1 to L6:
##   * MCEM with 80 iterations, estimates averaged over the last 30;
##     coefficients without a random effect are common to all subjects;
##   * observed joint log-likelihood by importance sampling, 5000 draws per
##     subject, averaged over two seeds;
##   * AIC = -2 logLik + 2k and BIC = -2 logLik + k log(n), n = 739 subjects,
##     k = number of parameters in mu, Sigma, kappa and beta (the jumps of the
##     baseline hazard are not counted, as they are common to all models).
## Running time: about 6 minutes per model on a laptop.
## Run from this folder:  Rscript tabela4.R
###############################################################################
source("R/functions.R")
data  <- read_taiwan("data/taiwan_elderly.csv")
xvars <- c("age", "male", "HBP")
n     <- nrow(data$surv)
dir.create("output", showWarnings = FALSE)

labels <- c(L1 = "Linear | intercept", L2 = "Linear | intercept, s",
            L3 = "Quadratic | intercept, s", L4 = "Quadratic | intercept, s, s^2",
            L5 = "Piecewise linear | intercept, s", L6 = "Piecewise linear | intercept, s, (s-4)+")

tab <- do.call(rbind, lapply(names(MODELS), function(L) {
  set.seed(2026)
  start <- fit_two_stage(data, xvars, MODELS[[L]])
  fit   <- fit_mcem(data, xvars, start, n_iter = 80, n_avg = 30)
  l1 <- loglik_joint(fit, data, n_is = 5000, seed = 1)
  l2 <- loglik_joint(fit, data, n_is = 5000, seed = 2)
  ll <- mean(c(l1["logLik"], l2["logLik"]))
  q  <- length(fit$rand)
  k  <- length(fit$mu) + q * (q + 1) / 2 + 1 + length(xvars)
  out <- data.frame(model = L, trajectory = sub(" \\|.*", "", labels[L]),
                    random_effects = sub(".*\\| ", "", labels[L]), k = k,
                    logLik = ll, AIC = -2 * ll + 2 * k, BIC = -2 * ll + log(n) * k,
                    kappa = fit$kappa, mc_se_logLik = max(l1["mc_se"], l2["mc_se"]))
  print(out, digits = 6, row.names = FALSE)
  out
}))

write.csv(tab, "output/table4.csv", row.names = FALSE)
cat("\nTable 4\n"); print(tab[, 1:8], digits = 6, row.names = FALSE)
