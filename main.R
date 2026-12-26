# Bayesian Inference for Large Sparse Spectral Density Matrices
# Run from this directory: Rscript main.R quick  or  Rscript main.R paper
# In R, source("main.R") defines the functions without starting a simulation.
for (pkg in c("MASS", "GIGrvg")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Install the missing package with install.packages('", pkg, "')")
}
library(MASS)  # models.R calls mvrnorm()
for (file in c("basicfunc.R", "bG.R", "avG.R", "models.R")) {
  if (!file.exists(file)) stop("Cannot find ", file, ". Run from the code directory.")
  source(file, local = TRUE)
}

# Fit one chain per frequency. Rows of x are series and columns are times.
fit_lss <- function(x, lambdas = pi / 4, n.it = 5000L, burnin = 2000L) {
  stopifnot(is.matrix(x), is.numeric(x), all(is.finite(x)),
            nrow(x) >= 3L, ncol(x) >= 5L,
            is.numeric(lambdas), length(lambdas) > 0L,
            all(is.finite(lambdas)), all(lambdas >= 0 & lambdas <= pi),
            length(n.it) == 1L, length(burnin) == 1L,
            is.finite(n.it), is.finite(burnin), n.it == floor(n.it),
            burnin == floor(burnin), n.it > burnin, burnin >= 1L)
  p <- nrow(x)
  n <- ncol(x)
  # Hyperparameters and sparsity constraint used in the simulation.
  alpha <- 1
  zeta <- 1e4
  varsigma2 <- 100 * n^(-2/3) * p^(-4)
  deltan <- 0.01 * n^(-1/3) * sqrt(log(p))
  Bn <- 10.5 * p
  yn <- dft.f(x, n, p)  # reuse the DFT for every target

  fit_one <- function(lambda) {
    # 1. Select m by local leave-one-ordinate-out CV and keep it fixed.
    bin <- center.ind(lambda, n)
    m <- m.opt(lambda, yn, n, p, ll = 0.5, uu = 5)
    spe <- spe.f(weights.f(m, n), bin, yn, n, p)
    message(sprintf("Target %.4f rad/sample, Fourier bin %d, m = %d", lambda, bin, m))

    # 2. Initialize the matrix, sparsity cost, local scales and auxiliaries.
    S <- diag(p)
    Jn <- pair_cost(S[upper.tri(S)], deltan)
    Delta2 <- matrix(rexp(p^2), p, p)
    diag(Delta2) <- 0
    Xi <- rAV(Delta2, p)
    Tau2 <- matrix(rexp(p^2), p, p)
    diag(Tau2) <- 0
    Eta <- rAV(Tau2, p)

    # 3. State 1 is the initialization. Accumulate only post-burn-in draws.
    total <- matrix(0, p, p)
    trace12 <- complex(n.it - burnin)
    for (j in 2:n.it) {
      step <- rbG.S(m, spe, S, Jn, Delta2, Tau2, varsigma2,
                    alpha, n, p, zeta, deltan, Bn)
      S <- step$S.v
      Jn <- step$Jn.v
      Delta2 <- rDelta2(S, varsigma2, Xi, p)
      Xi <- rAV(Delta2, p)
      Tau2 <- rTau2(S, varsigma2, Eta, p)
      Eta <- rAV(Tau2, p)
      if (j > burnin) {
        total <- total + S
        trace12[j - burnin] <- S[1, 2]
      }
    }
    list(lambda = lambda, omega = 2 * pi * bin / n, m = m, spe = spe,
         S_hat = total / (n.it - burnin), trace12 = trace12)
  }
  lapply(lambdas, fit_one)
}

# One simulated realization of the sparse VMA(2) model (r = 0).
run_example <- function(mode = c("quick", "paper"), seed = 1L) {
  mode <- match.arg(mode)
  quick <- mode == "quick"
  n <- 200L
  p <- if (quick) 6L else 36L
  lambdas <- if (quick) pi / 4 else (0:3) * pi / 4
  n.it <- if (quick) 100L else 5000L
  burnin <- if (quick) 40L else 2000L
  if (quick) message("Short installation check only. Do not use for inference.")
  set.seed(seed)
  x <- rma(n, p)
  fits <- fit_lss(x, lambdas, n.it, burnin)

  # 4. Compare posterior means with the known spectra on the fitted grid.
  norm2 <- function(z) sqrt(sum(Mod(z)^2))
  errors <- do.call(rbind, lapply(fits, function(f) {
    D <- f$S_hat - spec.ma(f$omega, p)
    data.frame(lambda = f$lambda, omega = f$omega, m = f$m,
               overall = norm2(D), diagonal = norm2(diag(D)),
               off_lower = norm2(D[lower.tri(D)]))
  }))
  list(mode = mode, seed = seed, n = n, p = p, n.it = n.it,
       burnin = burnin, x = x, fits = fits, errors = errors,
       session = sessionInfo())
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  mode <- if (length(args)) args[1L] else "quick"
  if (length(args) > 1L || !mode %in% c("quick", "paper"))
    stop("Usage: Rscript main.R [quick|paper]")
  result <- run_example(mode)
  print(result$errors, row.names = FALSE)
  path <- paste0("lss_", mode, ".rds")
  saveRDS(result, path)
  message("Saved ", path)
}
