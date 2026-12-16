###############################################################################
## tabela5.R  Table 5 of the paper: Cox model with time-independent covariates
## (Model 1) and joint model (Model 2) fitted by the two-stage approach and by
## MCEM, Taiwan elderly data. Longitudinal submodel: trajectory L5 of Table 4,
##   logit pi(psi_i; s) = psi_i0 + psi_i1 s + mu2 (s - 4)+.
##
##   * Model 1: partial likelihood standard errors.
##   * Two-stage: 200 nonparametric bootstrap replicates (subjects resampled),
##     both stages refitted in each replicate.
##   * MCEM: 100 iterations, average of the last 30 (seed 2025); 40 bootstrap
##     replicates, each started at the MCEM estimates and run for 30
##     iterations (average of the last 10). These replicates underestimate the
##     standard errors of the longitudinal parameters, which are not reported.
##   * p-values from the Wald statistic with the bootstrap standard error.
## Running time: two-stage bootstrap about 10 minutes; MCEM fit about 8 minutes;
## MCEM bootstrap about 1 hour with one core. Use N_CORES > 1 to run the
## bootstrap replicates in parallel (not available on Windows).
## Run from this folder:  Rscript tabela5.R
###############################################################################
source("R/functions.R")
library(parallel)
data  <- read_taiwan("data/taiwan_elderly.csv")
xvars <- c("age", "male", "HBP")
dir.create("output", showWarnings = FALSE)
N_BOOT_2S <- 200; N_BOOT_MCEM <- 40; N_CORES <- 1

## ---- Model 1: Cox model with age, sex and hypertension -------------------------
cox1 <- coxph(Surv(X, D) ~ age + male + HBP, data = data$surv, ties = "breslow")

## ---- Model 2, two-stage -----------------------------------------------------------
fit2s <- fit_two_stage(data, xvars, MODELS$L5)
lrt <- 2 * (fit2s$cox$loglik[2] - cox1$loglik[2])
cat("Likelihood ratio test, Model 2 (two-stage) vs Model 1: p =", 1 - pchisq(lrt, 1), "\n")
print(cox.zph(fit2s$cox))

## ---- Model 2, MCEM ------------------------------------------------------------------
set.seed(2025)
fitmc <- fit_mcem(data, xvars, fit2s, n_iter = 100, n_avg = 30)

## ---- bootstrap ------------------------------------------------------------------------
boot_2s <- function(b) {
  set.seed(3000 + b); db <- resample_subjects(data)
  tryCatch(param_vector(fit_two_stage(db, xvars, MODELS$L5)), error = function(e) NULL)
}
boot_mc <- function(b) {
  set.seed(3000 + b); db <- resample_subjects(data)
  tryCatch({
    st <- fit_two_stage(db, xvars, MODELS$L5)
    st$mu <- fitmc$mu; st$Sigma_r <- fitmc$Sigma_r; st$kappa <- fitmc$kappa; st$gam <- fitmc$gam
    param_vector(fit_mcem(db, xvars, st, n_iter = 30, n_avg = 10))
  }, error = function(e) NULL)
}
B2 <- do.call(rbind, mclapply(1:N_BOOT_2S, boot_2s, mc.cores = N_CORES))
BM <- do.call(rbind, mclapply(1:N_BOOT_MCEM, boot_mc, mc.cores = N_CORES))
cat("successful replicates: two-stage", nrow(B2), " MCEM", nrow(BM), "\n")

## ---- table --------------------------------------------------------------------------
p2 <- param_vector(fit2s); pm <- param_vector(fitmc)[names(p2)]
se2 <- apply(B2[, names(p2)], 2, sd); sem <- apply(BM[, names(p2)], 2, sd)
long_par <- grepl("^mu|^sigma", names(p2)); sem[long_par] <- NA
pval <- function(est, se) 2 * pnorm(-abs(est / se))
m1 <- setNames(rep(NA, length(p2)), names(p2)); m1se <- m1
m1[xvars] <- coef(cox1)[xvars]; m1se[xvars] <- sqrt(diag(vcov(cox1)))[xvars]
tab <- data.frame(parameter = names(p2),
                  model1_est = m1, model1_se = m1se, model1_p = pval(m1, m1se),
                  twostage_est = p2, twostage_se = se2,
                  twostage_p = ifelse(long_par & grepl("^sigma", names(p2)), NA, pval(p2, se2)),
                  mcem_est = pm, mcem_se = sem, mcem_p = pval(pm, sem))
tab <- tab[c(match(c(xvars, "kappa"), tab$parameter), which(long_par)), ]
write.csv(tab, "output/table5.csv", row.names = FALSE)
cat("\nTable 5\n"); print(tab, digits = 3, row.names = FALSE)
