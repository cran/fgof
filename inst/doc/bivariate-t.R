## -----------------------------------------------------------------------------
library(fgof)

set.seed(123)
df <- 5
location <- c(0, 1)
dispersion <- matrix(c(1, 0.6, 0.6, 2), nrow = 2)
x <- mvtnorm::rmvt(100, sigma = dispersion, df = df,
                  delta = location, type = "shifted")


## -----------------------------------------------------------------------------
cdf_gradient <- function(theta, points) {
  fgof:::gradCdfT(theta, points, df = df)
}

score <- function(theta, points) {
  fgof:::gradLogPdfT(theta, points, df = df)
}


## -----------------------------------------------------------------------------
start <- list(param = c(mean(x[, 1]), mean(x[, 2]), 1, 1, 0))

set.seed(456)
fit <- gof.test(
  x, "mymvt", nsim = 199, start = start, simulation = "mult",
  derCdfWrtPar = cdf_gradient, derLogPdfWrtPar = score,
  distr.args = list(df = df, dispstr = "un"),
  optim.args = list(lower = c(-Inf, -Inf, 1e-4, 1e-4, -0.999),
                    upper = c(Inf, Inf, Inf, Inf, 0.999))
)

setNames(fit$estimate, c("mu1", "mu2", "v1", "v2", "rho"))
rbind(statistic = fit$statistic, p.value = fit$p.value)


## -----------------------------------------------------------------------------
cdf_gradient_num <- function(theta, points) {
  numDeriv::jacobian(function(par) {
    fgof:::pmymvt(points, par, dispstr = "un", df = df)
  }, theta)
}

score_num <- function(theta, points) {
  numDeriv::jacobian(function(par) {
    fgof:::dmymvt(points, par, dispstr = "un", df = df, log = TRUE)
  }, theta)
}

theta <- fit$estimate
c(cdf = max(abs(cdf_gradient_num(theta, x) - cdf_gradient(theta, x))),
  score = max(abs(score_num(theta, x) - score(theta, x))))


## -----------------------------------------------------------------------------
set.seed(456)
fit_num <- gof.test(
  x, "mymvt", nsim = 199, start = start, simulation = "mult",
  derCdfWrtPar = cdf_gradient_num, derLogPdfWrtPar = score_num,
  distr.args = list(df = df, dispstr = "un"),
  optim.args = list(lower = c(-Inf, -Inf, 1e-4, 1e-4, -0.999),
                    upper = c(Inf, Inf, Inf, Inf, 0.999))
)

rbind(analytical = fit$p.value, numerical = fit_num$p.value)
max(abs(fit$stat.sim - fit_num$stat.sim))

