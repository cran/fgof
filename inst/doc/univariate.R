## -----------------------------------------------------------------------------
library(fgof)

set.seed(123)
x <- rlnorm(100, meanlog = 1, sdlog = 0.5)
start <- list(meanlog = mean(log(x)), sdlog = sd(log(x)))


## -----------------------------------------------------------------------------
set.seed(456)
fit_mult <- gof.test(x, "lnorm", nsim = 199, start = start)
fit_mult$estimate
rbind(statistic = fit_mult$statistic, p.value = fit_mult$p.value)


## -----------------------------------------------------------------------------
parameters <- c("meanlog", "sdlog")
cdf_with_gradient <- stats::deriv(
  ~ pnorm((log(x) - meanlog) / sdlog),
  parameters, function.arg = c("x", parameters)
)
log_density_with_gradient <- stats::deriv(
  ~ -((log(x) - meanlog) / sdlog)^2 / 2 - log(sdlog) - log(x) -
    log(2 * pi) / 2,
  parameters, function.arg = c("x", parameters)
)

cdf_gradient <- function(theta, x) {
  attr(cdf_with_gradient(as.numeric(x), theta[1], theta[2]), "gradient")
}

score <- function(theta, x) {
  attr(log_density_with_gradient(as.numeric(x), theta[1], theta[2]), "gradient")
}

set.seed(456)
fit_analytic <- gof.test(
  x, "lnorm", nsim = 199, start = start,
  derCdfWrtPar = cdf_gradient, derLogPdfWrtPar = score
)

rbind(numerical = fit_mult$p.value, analytical = fit_analytic$p.value)
max(abs(fit_mult$stat.sim - fit_analytic$stat.sim))


## ----eval=requireNamespace("RTMB", quietly = TRUE)----------------------------
cdf_gradient_rtmb <- function(theta, points) {
  log_points <- log(as.numeric(points))
  tape <- RTMB::MakeTape(function(par) {
    RTMB::pnorm((log_points - par[1]) / par[2])
  }, theta)
  tape$jacobian(theta)
}

score_rtmb <- function(theta, points) {
  log_points <- log(as.numeric(points))
  tape <- RTMB::MakeTape(function(par) {
    z <- (log_points - par[1]) / par[2]
    -z^2 / 2 - log(par[2]) - log_points - log(2 * pi) / 2
  }, theta)
  tape$jacobian(theta)
}

set.seed(456)
fit_rtmb <- gof.test(
  x, "lnorm", nsim = 199, start = start,
  derCdfWrtPar = cdf_gradient_rtmb, derLogPdfWrtPar = score_rtmb
)

rbind(deriv = fit_analytic$p.value, RTMB = fit_rtmb$p.value)
max(abs(fit_analytic$stat.sim - fit_rtmb$stat.sim))


## -----------------------------------------------------------------------------
set.seed(789)
fit_pb <- gof.test(x, "lnorm", nsim = 199, start = start,
                   simulation = "pb")
fit_pb$p.value

