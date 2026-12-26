# Bayesian Inference for Large Sparse Spectral Density Matrices

**Shibin Zhang and Shuai Zhang**

This example implements the Bayesian large sparse spectral (LSS) estimator for a multivariate stationary time series. It estimates a complex Hermitian spectral density matrix at each requested frequency. You can simulate a series with a known spectrum or supply your own data.

## Quick start

Download and extract the code. Keep the six files together and set the R working directory to the folder containing `main.R`. Install any missing packages once.

```r
install.packages(c("MASS", "GIGrvg"))
```

In R or RStudio, run

```r
source("main.R")
out <- run_example("quick")
out$errors
fit <- out$fits[[1]]
fit$m                           # selected smoothing parameter
round(fit$S_hat[1:3, 1:3], 4)   # leading block of the posterior mean
round(spec.ma(fit$omega, out$p)[1:3, 1:3], 4)  # corresponding truth
```

The short chain checks installation and illustrates the output. Its estimates are unsuitable for inference. Sourcing the script defines the functions and loads the dependencies. It does not clear the workspace or launch a simulation.

Alternatively, run either command in a terminal from the same folder.

```sh
Rscript main.R quick
Rscript main.R paper
```

The terminal commands print the errors and write `lss_quick.rds` or `lss_paper.rds` in the working directory. Repeating a command replaces its output file. Use `out <- readRDS("lss_quick.rds")` to reopen a result. With no argument the script runs the quick example.

## Simulation settings

Both examples use one realization of the sparse VMA(2) model in Section 6.1 (the dynamic factor model with zero loadings, r = 0). The default seed is 1.

| Setting | quick | paper |
|---|---:|---:|
| Observations | 200 | 200 |
| Series | 6 | 36 |
| Angular frequencies | π/4 | 0, π/4, π/2, 3π/4 |
| States per frequency | 100 | 5,000 |
| Burn-in | 40 | 2,000 |
| Retained draws | 60 | 3,000 |

For one replication with the manuscript settings, use `out <- run_example("paper", seed = 1L)`. This can take substantial time. Change the seed for another realization. The example runs LSS sequentially and does not reproduce the full 50-replication comparison or fit the competing methods. The supplied VMA generator requires a dimension divisible by six.

## How the estimator works

1. Compute the discrete Fourier transform once for the whole series.
2. At each target, use the nearest Fourier bin and select the Bartlett smoothing parameter by local leave-one-ordinate-out cross-validation. The candidate range runs from max(2, floor(0.5 n^(1/3))) to min(floor(n/2), floor(5 n^(1/3))). The validation neighborhood extends floor(sqrt(n)/2) bins on either side. For n = 200 this gives m = 2 through 29 and seven bins on either side.
3. Compute the smoothed periodogram estimate (SPE) and hold the selected m fixed during sampling.
4. Start at the identity matrix (state 1). Initialize the local scales and auxiliary variables, then alternate the constrained block Gibbs update for the spectral matrix with auxiliary-variable updates for its real and imaginary shrinkage scales.
5. Average the retained spectral matrices. Only the draws for entry (1, 2) are saved individually to limit memory use.

The hyperparameters are defined at the start of `fit_lss()`. The supplied `bG.R` tries up to 51 proposals per constrained substep, retaining the current component if all fail. It also adjusts small eigenvalues and clips the GIG input called `psi` in the code to [0.001, 1000]. These numerical choices can affect the draws.

## Reading the output

`out$fits[[i]]` corresponds to the i-th requested frequency, in input order.

| Field | Meaning |
|---|---|
| `lambda`, `omega` | Requested and fitted angular frequencies in radians per sample |
| `m` | Selected smoothing parameter |
| `spe` | Smoothed periodogram matrix used in the quasi-likelihood |
| `S_hat` | Posterior mean spectral density matrix |
| `trace12` | Retained complex draws of entry (1, 2) |

`out$x` contains the simulated data. The result also records the seed, dimensions, chain settings and R session information.

For the simulated data, let D be the posterior mean minus the true spectrum at the fitted frequency. The error columns follow the original simulation script.

- `overall` is the Frobenius norm of D.
- `diagonal` is the Euclidean norm of the diagonal of D.
- `off_lower` is the Euclidean norm of the strictly lower triangle, counting each pair once. The full off-diagonal Frobenius norm is `sqrt(2) * off_lower` for a Hermitian D.

For example, inspect a cross-spectrum and summarize its real part after a sufficiently long run.

```r
z <- out$fits[[1]]$trace12
plot(Re(z), type = "l", xlab = "Retained draw", ylab = "Real part of S[1,2]")
quantile(Re(z), c(0.025, 0.975))
```

These quantiles describe one component at one frequency. For substantive inference, assess mixing across independently initialized chains and retain draws of any additional quantities of interest.

## Using your own data

Supply a finite real numeric matrix with **series in rows and equally spaced time points in columns**. Use a stationary segment, handle missing values beforehand and center each series as appropriate. The sampler expects at least three series and five observations. Those are input checks only.

For a CSV containing only numeric series, one observation per row and column names in the first row, use

```r
source("main.R")
X <- t(as.matrix(read.csv("series.csv")))
X <- sweep(X, 1, rowMeans(X), "-")
set.seed(42)
fits <- fit_lss(X, lambdas = c(pi/4, pi/2), n.it = 5000, burnin = 2000)
fits[[1]]$omega
fits[[1]]$S_hat
saveRDS(fits, "my_fits.rds")
```

Remove timestamp and identifier columns before conversion. For a frequency f in Hz and sampling rate fs in Hz, use `2*pi*f/fs` with 0 ≤ f ≤ fs/2. For example, 10 Hz at 256 Hz corresponds to `2*pi*10/256`. The returned spectrum uses the angular-frequency normalization of the paper. No automatic scaling or standardization is applied.

## Files

| File | Purpose |
|---|---|
| `main.R` | Simulation example and reusable fitting function |
| `basicfunc.R` | DFT, Bartlett weights, SPE and cross-validation |
| `bG.R` | Constrained block Gibbs updates |
| `avG.R` | Local shrinkage and auxiliary-variable updates |
| `models.R` | Data generators and analytical spectra |
| `README.md` | Installation, examples and output definitions |

If you use this implementation, please cite Shibin Zhang and Shuai Zhang, *Bayesian Inference for Large Sparse Spectral Density Matrices*.
