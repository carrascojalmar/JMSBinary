###############################################################################
## functions.R
## Functions for the application (Taiwan elderly data) of
##   "Assessing goodness of fit in joint models for survival and longitudinal
##    binary data: a residual-based approach"
##   (Lucena, Fabio and Carrasco).
##
## Joint model:
##   longitudinal:  logit pi(psi_i; s) = b(s)' psi_i,
##                  random part psi_i,r ~ N_q(mu_r, Sigma_r), remaining
##                  coefficients common to all subjects (psi_i,f = mu_f);
##   survival:      lambda(t) = lambda0(t) exp{X_i' beta + kappa pi(psi_i; t)}.
## Estimation: two-stage (glmer + coxph in counting-process form) and joint
## likelihood by Monte Carlo EM (MCEM). Residuals of Section 3 of the paper.
##
## Required packages: lme4, survival, mvtnorm.
## Notation in the code: gam = beta (coefficients of the fixed covariates),
##                       kappa = association parameter.
###############################################################################

suppressPackageStartupMessages({
  library(lme4)
  library(survival)
  library(mvtnorm)
})

## ---------------------------------------------------------------------------
## Data
## ---------------------------------------------------------------------------
## taiwan_elderly.csv: time (years since 1989), death (1 = died), male,
## HBP (hypertension), age75 (1 = aged 75 or older), y1989, ..., y2007
## (1 = high life satisfaction, NA = not observed).
read_taiwan <- function(file = "data/taiwan_elderly.csv") {
  d <- read.csv(file)
  visits <- c(0, 4, 7, 10, 14, 18)          # interview times, years since 1989
  n <- nrow(d)
  surv <- data.frame(id = 1:n, X = d$time, D = d$death,
                     age = d$age75, male = d$male, HBP = d$HBP)
  Y <- as.matrix(d[, grep("^y", names(d))])
  long <- do.call(rbind, lapply(1:n, function(i) {
    j <- which(!is.na(Y[i, ]))
    data.frame(id = i, s = visits[j], z = Y[i, j])
  }))
  list(surv = surv, long = long)
}

## ---------------------------------------------------------------------------
## Trajectory bases and candidate models (Table 4)
## ---------------------------------------------------------------------------
## lin: (1, s); quad: (1, s, s^2); pl: (1, s, (s - knot)+)
basis_traj <- function(s, type = c("pl", "lin", "quad"), knot = 4) {
  type <- match.arg(type)
  switch(type,
         lin  = cbind(b0 = 1, b1 = s),
         quad = cbind(b0 = 1, b1 = s, b2 = s^2),
         pl   = cbind(b0 = 1, b1 = s, b2 = pmax(s - knot, 0)))
}

## rand: columns of b(s) with a random effect; the others are common
MODELS <- list(
  L1 = list(type = "lin",  rand = 1),
  L2 = list(type = "lin",  rand = 1:2),
  L3 = list(type = "quad", rand = 1:2),
  L4 = list(type = "quad", rand = 1:3),
  L5 = list(type = "pl",   rand = 1:2),
  L6 = list(type = "pl",   rand = 1:3))

## pi(psi_i; t) for an n x p matrix Psi and a vector of times t: n x length(t)
pi_traj <- function(Psi, t, type, knot = 4) plogis(Psi %*% t(basis_traj(t, type, knot)))

event_times <- function(surv) sort(unique(surv$X[surv$D == 1]))

## Breslow estimator of the baseline hazard jumps at the event times
breslow_lambda0 <- function(surv, X, Psi, kappa, gam, tau, type, knot = 4) {
  R  <- outer(surv$X, tau, ">=")
  P  <- pi_traj(Psi, tau, type, knot)
  S0 <- colSums(R * exp(drop(X %*% gam)) * exp(kappa * P))
  d  <- as.numeric(table(factor(surv$X[surv$D == 1], levels = tau)))
  d / S0
}

## ---------------------------------------------------------------------------
## (1) Two-stage fit
##   stage 1: glmer with the random-effects structure of the model;
##   stage 2: Cox model with pi(psi_i; t) as a time-dependent covariate,
##            updated at every event time (counting-process form).
##   The result also serves as starting value for the MCEM.
## ---------------------------------------------------------------------------
fit_two_stage <- function(data, xvars, model, knot = 4) {
  surv <- data$surv; long <- data$long; n <- nrow(surv)
  B <- basis_traj(long$s, model$type, knot); p <- ncol(B)
  long$idf <- factor(long$id, levels = 1:n)
  nm <- c("1", "b1", "b2")[1:p]
  for (k in 2:p) long[[nm[k]]] <- B[, k]
  re <- if (length(model$rand) == 1) "1" else paste(nm[model$rand][-1], collapse = " + ")
  form <- as.formula(paste("z ~", paste(nm[-1], collapse = " + "), "+ (", re, "| idf)"))
  glmm <- glmer(form, family = binomial, data = long,
                control = glmerControl(optimizer = "bobyqa", check.nobs.vs.nRE = "ignore"))
  mu <- unname(fixef(glmm))
  Sr <- as.matrix(VarCorr(glmm)$idf); attributes(Sr)[c("stddev", "correlation")] <- NULL
  Psi <- matrix(mu, n, p, byrow = TRUE)
  rr <- as.matrix(ranef(glmm)$idf); ii <- as.integer(rownames(rr))
  Psi[ii, model$rand] <- Psi[ii, model$rand] + rr
  tau <- event_times(surv)
  cp <- survSplit(as.formula(paste("Surv(X, D) ~ id +", paste(xvars, collapse = "+"))),
                  data = surv, cut = tau, start = "t0", end = "t1", event = "D")
  cp$pi <- plogis(rowSums(Psi[cp$id, , drop = FALSE] * basis_traj(cp$t1, model$type, knot)))
  cox <- coxph(as.formula(paste("Surv(t0, t1, D) ~", paste(c(xvars, "pi"), collapse = "+"))),
               data = cp, ties = "breslow", control = coxph.control(timefix = FALSE))
  gam <- unname(coef(cox)[xvars]); kappa <- unname(coef(cox)["pi"])
  X <- as.matrix(surv[, xvars])
  list(method = "two-stage", type = model$type, knot = knot, rand = model$rand, xvars = xvars,
       mu = mu, Sigma_r = Sr, kappa = kappa, gam = gam, Psi = Psi, tau = tau,
       lambda0 = breslow_lambda0(surv, X, Psi, kappa, gam, tau, model$type, knot),
       glmm = glmm, cox = cox, singular = isSingular(glmm))
}

## ---------------------------------------------------------------------------
## (2) Joint likelihood by Monte Carlo EM
##   E-step: random-walk Metropolis-Hastings from f(psi_r | Z_i), proposal
##           N(current, c Sigma_r), c = 2.38^2 / q, with importance weights
##           f(t_i, delta_i | psi_i).
##   M-step: mu_r and Sigma_r in closed form; (kappa, beta) by Newton-Raphson
##           with the baseline hazard profiled out (Breslow); the common
##           coefficients mu_f by one Newton step per iteration (generalized EM).
##   Final estimate: average of the last n_avg of n_iter iterations.
## ---------------------------------------------------------------------------
fit_mcem <- function(data, xvars, start, n_iter = 80, n_avg = 30, M = 100, B = 50,
                     verbose = FALSE) {
  type <- start$type; knot <- start$knot; rnd <- start$rand
  surv <- data$surv; long <- data$long; n <- nrow(surv)
  X <- as.matrix(surv[, xvars]); px <- ncol(X)
  mu <- start$mu; p <- length(mu); q <- length(rnd); fx <- setdiff(1:p, rnd)
  Sr <- as.matrix(start$Sigma_r)
  ev0 <- eigen(Sr, symmetric = TRUE)$values           # inflate a singular start
  if (min(ev0) < 1e-3 * max(ev0)) Sr <- Sr + diag(pmax(1e-2, 0.05 * diag(Sr)), q)
  kappa <- start$kappa; gam <- start$gam; lambda0 <- start$lambda0
  tau <- event_times(surv); K <- length(tau)
  R <- outer(surv$X, tau, ">=")
  d <- as.numeric(table(factor(surv$X[surv$D == 1], levels = tau)))
  ev <- surv$D == 1
  Bl <- basis_traj(long$s, type, knot); sub <- long$id; zl <- long$z
  Bt <- basis_traj(tau, type, knot); Bx <- basis_traj(surv$X, type, knot)
  complete <- function(Prand) { P <- matrix(mu, nrow(Prand), p, byrow = TRUE); P[, rnd] <- Prand; P }
  loglong <- function(Psi) {
    lp <- rowSums(Psi[sub, , drop = FALSE] * Bl); v <- numeric(n)
    r <- rowsum(ifelse(zl == 1, plogis(lp, log.p = TRUE), plogis(-lp, log.p = TRUE)), sub)
    v[as.integer(rownames(r))] <- r; v
  }
  cur <- start$Psi[, rnd, drop = FALSE]
  hist <- matrix(NA, n_iter, p + q * (q + 1) / 2 + 1 + px)
  for (it in 1:n_iter) {
    ## ---- E-step ----
    Sprop <- (2.38^2 / q) * Sr
    lp_cur <- loglong(complete(cur)) + dmvnorm(cur, mu[rnd], Sr, log = TRUE)
    TH <- array(NA, c(n, q, M)); acc <- 0
    for (b in 1:(B + M)) {
      prop <- cur + rmvnorm(n, rep(0, q), Sprop)
      lp_prop <- loglong(complete(prop)) + dmvnorm(prop, mu[rnd], Sr, log = TRUE)
      a <- log(runif(n)) < lp_prop - lp_cur; a[is.na(a)] <- FALSE
      cur[a, ] <- prop[a, ]; lp_cur[a] <- lp_prop[a]; acc <- acc + mean(a)
      if (b > B) TH[, , b - B] <- cur
    }
    THc <- lapply(1:M, function(m) complete(matrix(TH[, , m], n, q)))
    Pm  <- lapply(1:M, function(m) R * plogis(THc[[m]] %*% t(Bt)))
    Pev <- sapply(1:M, function(m) plogis(rowSums(THc[[m]] * Bx)))
    eg  <- exp(drop(X %*% gam))
    lw  <- sapply(1:M, function(m) ev * kappa * Pev[, m] - eg * drop((R * exp(kappa * Pm[[m]])) %*% lambda0))
    lw <- lw - apply(lw, 1, max); w <- exp(lw); w <- w / rowSums(w)
    ## ---- M-step: mu_r, Sigma_r ----
    Er <- matrix(sapply(1:q, function(k) rowSums(w * matrix(TH[, k, ], n, M))), n, q)
    mu[rnd] <- colMeans(Er)
    Sr <- matrix(0, q, q)
    for (m in 1:M) { C <- sweep(matrix(TH[, , m], n, q), 2, mu[rnd]); Sr <- Sr + crossprod(C * sqrt(w[, m])) }
    Sr <- Sr / n
    ## ---- M-step: (kappa, beta) by Newton-Raphson, lambda0 profiled ----
    A <- rowSums(w * Pev)
    for (nr in 1:25) {
      E0 <- E1 <- E2 <- matrix(0, n, K)
      for (m in 1:M) { ex <- R * exp(kappa * Pm[[m]]) * w[, m]; E0 <- E0 + ex; E1 <- E1 + ex * Pm[[m]]; E2 <- E2 + ex * Pm[[m]]^2 }
      eg <- exp(drop(X %*% gam))
      S0 <- colSums(eg * E0); S1k <- colSums(eg * E1); S1g <- crossprod(X * eg, E0)
      S2kk <- colSums(eg * E2); S2kg <- crossprod(X * eg, E1)
      U <- c(sum(ev * A) - sum(d * S1k / S0), colSums(X[ev, , drop = FALSE]) - drop(S1g %*% (d / S0)))
      I <- matrix(0, 1 + px, 1 + px)
      I[1, 1] <- sum(d * (S2kk / S0 - (S1k / S0)^2))
      I[1, -1] <- I[-1, 1] <- drop((S2kg - S1g * rep(S1k / S0, each = px)) %*% (d / S0))
      for (j in 1:px) for (l in j:px) {
        S2 <- colSums(X[, j] * X[, l] * eg * E0)
        I[1 + j, 1 + l] <- I[1 + l, 1 + j] <- sum(d * (S2 / S0 - S1g[j, ] * S1g[l, ] / S0^2))
      }
      step <- solve(I, U); kappa <- kappa + step[1]; gam <- gam + step[-1]
      if (max(abs(step)) < 1e-6) break
    }
    E0 <- matrix(0, n, K); for (m in 1:M) E0 <- E0 + R * exp(kappa * Pm[[m]]) * w[, m]
    eg <- exp(drop(X %*% gam)); lambda0 <- d / colSums(eg * E0)
    ## ---- M-step: common coefficients mu_f, one Newton step ----
    if (length(fx)) {
      g <- rep(0, length(fx)); H <- matrix(0, length(fx), length(fx))
      bl <- Bl[, fx, drop = FALSE]; bt <- Bt[, fx, drop = FALSE]; bx <- Bx[, fx, drop = FALSE]
      L0 <- matrix(lambda0, n, K, byrow = TRUE)
      for (m in 1:M) {
        wm <- w[, m]; Ps <- THc[[m]]
        pl <- plogis(rowSums(Ps[sub, , drop = FALSE] * Bl)); wl <- wm[sub]
        g <- g + colSums(wl * (zl - pl) * bl); H <- H - crossprod(bl * sqrt(wl * pl * (1 - pl)))
        pe <- Pev[, m]; ae <- ev * wm * kappa
        g <- g + colSums(ae * pe * (1 - pe) * bx)
        H <- H + crossprod(bx * (ae * pe * (1 - pe) * (1 - 2 * pe)), bx)
        Pk <- Pm[[m]]; Wk <- R * L0 * exp(kappa * Pk) * (eg * wm) * kappa
        G1 <- Wk * Pk * (1 - Pk); G2 <- Wk * (kappa * (Pk * (1 - Pk))^2 + Pk * (1 - Pk) * (1 - 2 * Pk))
        g <- g - colSums(G1 %*% bt)
        for (a in seq_along(fx)) for (b2 in seq_along(fx)) H[a, b2] <- H[a, b2] - sum(G2 %*% (bt[, a] * bt[, b2]))
      }
      mu[fx] <- mu[fx] - drop(solve(H, g))
    }
    hist[it, ] <- c(mu, Sr[upper.tri(Sr, diag = TRUE)], kappa, gam)
    if (verbose && it %% 10 == 0)
      cat(sprintf("iteration %d  acceptance %.2f  kappa %.3f\n", it, acc / (B + M), kappa))
  }
  par <- colMeans(hist[(n_iter - n_avg + 1):n_iter, , drop = FALSE])
  mu <- par[1:p]; Sr <- matrix(0, q, q); Sr[upper.tri(Sr, diag = TRUE)] <- par[p + 1:(q * (q + 1) / 2)]
  Sr[lower.tri(Sr)] <- t(Sr)[lower.tri(Sr)]
  kappa <- par[p + q * (q + 1) / 2 + 1]; gam <- par[p + q * (q + 1) / 2 + 1 + 1:px]
  ## posterior moments of psi_r from the last E-step (used by loglik_joint)
  postm <- Er; postV <- array(0, c(q, q, n))
  for (m in 1:M) { C <- matrix(TH[, , m], n, q) - Er
    for (i in 1:n) postV[, , i] <- postV[, , i] + w[i, m] * tcrossprod(C[i, ]) }
  Psi <- matrix(mu, n, p, byrow = TRUE); Psi[, rnd] <- postm
  lambda0 <- breslow_lambda0(surv, X, Psi, kappa, gam, tau, type, knot)
  list(method = "MCEM", type = type, knot = knot, rand = rnd, xvars = xvars,
       mu = unname(mu), Sigma_r = Sr, kappa = unname(kappa), gam = unname(gam),
       Psi = Psi, tau = tau, lambda0 = lambda0, postm = postm, postV = postV, history = hist)
}

## vector of estimates: mu, Sigma_r (upper triangle), kappa, beta
param_vector <- function(fit) {
  q <- length(fit$rand)
  setNames(c(fit$mu, fit$Sigma_r[upper.tri(fit$Sigma_r, diag = TRUE)], fit$kappa, fit$gam),
           c(paste0("mu", seq_along(fit$mu) - 1),
             paste0("sigma", outer(fit$rand - 1, fit$rand - 1, paste0)[upper.tri(diag(q), diag = TRUE)]),
             "kappa", fit$xvars))
}

## ---------------------------------------------------------------------------
## Observed joint log-likelihood by importance sampling (for AIC and BIC)
##   L_i = E_g[ f(Z_i | psi) f(t_i, delta_i | psi) phi(psi_r) / g(psi_r) ],
##   g = multivariate t (4 df) centred at the posterior mean of psi_r,
##   scale 1.5 x posterior covariance.
## ---------------------------------------------------------------------------
loglik_joint <- function(fit, data, n_is = 5000, seed = 1) {
  set.seed(seed)
  surv <- data$surv; long <- data$long; n <- nrow(surv)
  X <- as.matrix(surv[, fit$xvars]); eg <- drop(X %*% fit$gam)
  tau <- fit$tau; lam <- fit$lambda0; rnd <- fit$rand; q <- length(rnd); p <- length(fit$mu)
  Bt <- basis_traj(tau, fit$type, fit$knot); df <- 4
  li <- se2 <- numeric(n); sp <- split(long, long$id)
  for (i in 1:n) {
    V <- 1.5 * fit$postV[, , i] + diag(1e-4, q)
    Z <- rmvt(n_is, sigma = V, df = df) + matrix(fit$postm[i, ], n_is, q, byrow = TRUE)
    lg <- dmvt(Z, delta = fit$postm[i, ], sigma = V, df = df, log = TRUE)
    Ps <- matrix(fit$mu, n_is, p, byrow = TRUE); Ps[, rnd] <- Z
    lprior <- dmvnorm(Z, fit$mu[rnd], fit$Sigma_r, log = TRUE)
    l <- sp[[as.character(i)]]; ll <- 0
    if (!is.null(l)) {
      lp <- Ps %*% t(basis_traj(l$s, fit$type, fit$knot))
      ll <- rowSums(sweep(plogis(lp, log.p = TRUE), 2, l$z, "*") +
                    sweep(plogis(-lp, log.p = TRUE), 2, 1 - l$z, "*"))
    }
    k <- which(tau <= surv$X[i])
    P <- plogis(Ps %*% t(Bt[k, , drop = FALSE]))
    ls <- -drop(exp(fit$kappa * P) %*% lam[k]) * exp(eg[i])
    if (surv$D[i] == 1) {
      kk <- which(tau == surv$X[i])
      ls <- ls + log(lam[kk]) + eg[i] + fit$kappa * plogis(drop(Ps %*% Bt[kk, ]))
    }
    lw <- ll + ls + lprior - lg; mx <- max(lw); wv <- exp(lw - mx)
    li[i] <- mx + log(mean(wv)); se2[i] <- var(wv) / (n_is * mean(wv)^2)
  }
  c(logLik = sum(li), mc_se = sqrt(sum(se2)))
}

## ---------------------------------------------------------------------------
## Nonparametric bootstrap: resample subjects with their longitudinal data
## ---------------------------------------------------------------------------
resample_subjects <- function(data) {
  n <- nrow(data$surv); s <- sample(n, n, replace = TRUE)
  surv <- data$surv[s, ]; surv$id <- 1:n
  sp <- split(data$long, data$long$id)
  long <- do.call(rbind, lapply(1:n, function(j) {
    l <- sp[[as.character(s[j])]]; if (is.null(l)) return(NULL); l$id <- j; l }))
  list(surv = surv, long = long)
}

## ---------------------------------------------------------------------------
## Residuals (Section 3 of the paper)
##   Upsilon_i = sum_{tau_k <= t_i} lambda0(tau_k) exp{X_i' beta + kappa pi_i(tau_k)}
##   martingale  = delta - Upsilon;   deviance as in Therneau et al. (1990);
##   randomized quantile = Phi^{-1}(1 - exp(-Upsilon)) for failures and
##                         Phi^{-1}(1 - U exp(-Upsilon)) for censored subjects;
##   NMSP with Delta = 1; NRSP = Phi^{-1}(U exp(-Upsilon)) for censored
##   subjects (with the same U, NRSP = - randomized quantile).
## ---------------------------------------------------------------------------
residuals_joint <- function(fit, data, U = NULL, Delta = 1) {
  surv <- data$surv; n <- nrow(surv); tau <- fit$tau
  X <- as.matrix(surv[, fit$xvars])
  P <- pi_traj(fit$Psi, tau, fit$type, fit$knot)
  inc <- outer(surv$X, tau, ">=")
  Ups <- rowSums(inc * exp(drop(X %*% fit$gam)) * exp(fit$kappa * P) *
                   matrix(fit$lambda0, n, length(tau), byrow = TRUE))
  D <- surv$D; S <- exp(-Ups)
  if (is.null(U)) U <- runif(n)
  mart <- D - Ups
  dev  <- sign(mart) * sqrt(-2 * (mart + ifelse(D == 1, log(pmax(D - mart, 1e-300)), 0)))
  data.frame(id = surv$id, D = D, cox_snell = Ups, martingale = mart, deviance = dev,
             quantile = qnorm(ifelse(D == 1, 1 - S, 1 - U * S)),
             NMSP = qnorm(ifelse(D == 1, S, exp(-Delta) * S)),
             NRSP = qnorm(ifelse(D == 1, S, U * S)))
}

## exact pointwise 95% bands for the order statistics of a N(0,1) sample
normal_bands <- function(n, level = 0.95) {
  i <- 1:n; a <- (1 - level) / 2
  data.frame(q = qnorm((i - 0.375) / (n + 0.25)),
             lo = qnorm(qbeta(a, i, n - i + 1)), hi = qnorm(qbeta(1 - a, i, n - i + 1)))
}
