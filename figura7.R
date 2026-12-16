###############################################################################
## figura7.R  Figure 7 of the paper: randomized quantile residuals of Model 2
## (joint model with trajectory L5, two-stage fit) against the subject index,
## Taiwan elderly data. Filled circles: deaths; open circles: censored.
## The uniform draws of the censored subjects use the seed 81.
## Run from this folder:  Rscript figura7.R
###############################################################################
source("R/functions.R")
data  <- read_taiwan("data/taiwan_elderly.csv")
xvars <- c("age", "male", "HBP")
dir.create("output", showWarnings = FALSE)

fit <- fit_two_stage(data, xvars, MODELS$L5)
n <- nrow(data$surv)
set.seed(81); U <- runif(n)
r <- residuals_joint(fit, data, U = U)
cat("Shapiro-Wilk test, randomized quantile residuals: p =", shapiro.test(r$quantile)$p.value, "\n")
print(r[abs(r$quantile) > 3, c("id", "D", "quantile")])

pdf("output/figure7.pdf", width = 6, height = 3.6)
par(mar = c(4, 4, 1, 1))
plot(r$quantile, pch = ifelse(data$surv$D == 1, 20, 1), cex = 0.55,
     xlab = "Index", ylab = "Randomized quantile residual", ylim = c(-4, 4))
abline(h = c(-3, 3), lty = 2)
lab <- which(abs(r$quantile) > 3)
text(lab, r$quantile[lab], paste0("#", lab), pos = 4, cex = 0.8)
legend("bottomright", c("death", "censored"), pch = c(20, 1), bty = "n", cex = 0.8, horiz = TRUE)
dev.off()
write.csv(r, "output/residuals_two_stage.csv", row.names = FALSE)
