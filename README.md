# Application code: Taiwan elderly data

R code and data to reproduce the application (Section 5) of

> Lucena, S. L., Fabio, L. C. and Carrasco, J. M. F. *Assessing goodness of fit in joint models for survival and longitudinal binary data: a residual-based approach.*

## Contents

| File | Description |
|---|---|
| `data/taiwan_elderly.csv` | Data on 739 elderly residents of northern Taiwan, analysed by Hwang et al. (2019) |
| `R/functions.R` | All functions: data reading, two-stage fit, MCEM fit, joint log-likelihood by importance sampling, bootstrap and residuals |
| `tabela4.R` | Table 4: AIC and BIC of the joint model for the candidate trajectories L1 to L6 |
| `tabela5.R` | Table 5: estimates and bootstrap standard errors of Model 1 and of Model 2 (two-stage and MCEM) |
| `figura7.R` | Figure 7: randomized quantile residuals against the subject index |
| `output/` | Tables (`.csv`) and figure (`.pdf`) written by the scripts |

## Data

One row per subject. Columns:

| Column | Description |
|---|---|
| `time` | follow-up time in years since 1989 |
| `death` | 1 = died during follow-up, 0 = censored |
| `male` | 1 = male |
| `HBP` | 1 = hypertension |
| `age75` | 1 = aged 75 years or older in 1989 |
| `y1989`, ..., `y2007` | life satisfaction at the interviews of 1989, 1993, 1996, 1999, 2003 and 2007 (1 = high, 0 = low, `NA` = not observed) |

The interviews are placed at times 0, 4, 7, 10, 14 and 18 years since 1989.

Source: Hwang, Y.-T., Huang, C.-H., Wang, C.-C., Lin, T.-Y. and Tseng, Y.-K. (2019). Joint modelling of longitudinal binary data and survival data. *Journal of Applied Statistics*, 46(13), 2357-2371. doi:10.1080/02664763.2019.1590540

## Usage

Requires R (4.3 or later) and the packages `lme4`, `survival` and `mvtnorm`:

```r
install.packages(c("lme4", "survival", "mvtnorm"))
```

Run the scripts from this folder:

```sh
Rscript figura7.R   # about 1 minute
Rscript tabela4.R   # about 35 minutes (6 MCEM fits)
Rscript tabela5.R   # about 1.5 hours with one core
```

In `tabela5.R`, set `N_CORES` to the number of available cores to run the bootstrap replicates in parallel (Linux and macOS). The seeds fixed in the scripts reproduce the values reported in the paper.

## Model

Longitudinal submodel: logit pi(psi_i; s) = b(s)' psi_i, where some coefficients have a random effect and the others are common to all subjects. Survival submodel: lambda(t) = lambda0(t) exp{X_i' beta + kappa pi(psi_i; t)}, with X_i = (age75, male, HBP). In the code, `gam` denotes beta.
