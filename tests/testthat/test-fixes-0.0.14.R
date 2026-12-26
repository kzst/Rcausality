# Version 0.0.14: the Bayes factor of the first significant order, the censored Bayes factor of the side conditions,
# and the label of the Bayesian quantity

test_that("lag = 'first': the orders share one sample and one null model, and the Bayes factor is their average", {
  set.seed(3); n <- 120; x <- as.numeric(arima.sim(list(ar = 0.5), n)); e <- rnorm(n); y <- numeric(n)
  for (t in 3:n) y[t] <- 0.3 * y[t - 1] + 0.25 * x[t - 2] + e[t]
  d <- data.frame(x = x, y = y)
  # the Bayes factor of order 2 on the time points 5..n against the null model with the 4 own lags (g prior, g = N)
  Q <- 4L; N <- n - Q; yd <- y[(Q + 1):n]
  lagm <- function(v, k) sapply(seq_len(k), function(j) v[(Q + 1 - j):(n - j)])
  r2 <- function(X) summary(stats::lm(yd ~ X))$r.squared
  bf2 <- exp(Rcausality:::.log_bf_nested(N, 4, 6, r2(lagm(y, 4)), r2(cbind(lagm(y, 4), lagm(x, 2))), "g", list(g_scale = 1, a = 3)))
  bfc <- Rcausality:::.scan_bf_common(y, x, NULL, L = 4, own = 1, prior = "g", prior_par = list(g_scale = 1, a = 3))
  expect_equal(bfc[2], bf2, tolerance = 1e-8)
  r <- rcausality(d, lag = "first", max_lag = 4, seed = 1)
  q <- min(Rcausality:::.own_order(y, 4), 4L)
  bfc <- Rcausality:::.scan_bf_common(y, x, NULL, L = 4, own = q, prior = "g", prior_par = list(g_scale = 1, a = 3))
  expect_equal(r$pairs$bf10[r$pairs$cause == "x"], mean(bfc), tolerance = 1e-8)
  # the samplers' priors have closed-form marginal likelihoods as well: the reported Bayes factor is the same average
  for (pr in c("normal", "spike_slab", "minnesota")) {
    ctl <- bayes_control(prior = pr, n_iter = 200, burnin = 50, chains = 2)
    rs <- rcausality(d, lag = "first", max_lag = 4, bayes = TRUE, prior = pr, control = ctl, seed = 1)
    b <- Rcausality:::.scan_bf_common(y, x, NULL, L = 4, own = q, prior = pr, control = ctl)
    expect_equal(rs$pairs$bf10[rs$pairs$cause == "x"], mean(b), tolerance = 1e-8)
    expect_match(rs$settings$bf_quantity, "one of the scanned orders")
  }
})

test_that("Toda-Yamamoto with lag = 'first' keeps the augmenting lags in the common null model", {
  set.seed(4); n <- 150; x <- cumsum(rnorm(n)); y <- numeric(n); e <- rnorm(n)
  for (t in 2:n) y[t] <- 0.5 * y[t - 1] + 0.4 * x[t - 1] + e[t]
  r <- rcausality(data.frame(x = x, y = y), method = "toda_yamamoto", lag = "first", max_lag = 3, bayes = TRUE, prior = "g", seed = 1)
  bfc <- Rcausality:::.scan_bf_common(y, x, NULL, L = 3, own = 0, d_max = 1, prior = "g", prior_par = Rcausality:::.prior_par(bayes_control()))
  expect_true(all(is.finite(bfc)))
  expect_gt(r$pairs$bf10[r$pairs$cause == "x"], 3)
})

test_that("a statistic on the side of a side condition gets the Bayes factor of the censored statistic", {
  set.seed(1); null <- stats::rnorm(300, -0.05, 0.02)
  for (T in c(-0.04, 0)) {
    b <- surrogate_bf(T, null, censor = 0, seed = 1)
    expect_true(b$censored); expect_lte(b$bf10, 1)
  }
  expect_gt(surrogate_bf(0, null, seed = 1)$bf10, 3)        # (without censoring a zero gain would count as evidence)
  b <- surrogate_bf(0.02, null, censor = 0, seed = 1)        # beyond the condition: no censoring
  expect_false(b$censored); expect_equal(b$bf10, surrogate_bf(0.02, null, seed = 1)$bf10)
  b <- surrogate_bf(0.5, list(mean = 0, sd = 1), alternative = "less", censor = 0.2)
  expect_true(b$censored); expect_lt(b$bf10, 1)
  # the closed form for the normal null and the half-normal prior: P1 / P0 = E[Phi(c - delta)] / Phi(c)
  b <- surrogate_bf(-1, list(mean = 0, sd = 1), effect_prior = "half_normal", censor = 0, n_draws = 2e5, seed = 2)
  p1 <- stats::integrate(function(dl) stats::pnorm(-dl) * 2 * stats::dnorm(dl), 0, Inf)$value
  expect_equal(b$bf10, p1 / 0.5, tolerance = 0.01)
})

test_that("the results say which Bayesian quantity they hold", {
  d <- sim_var(150, "x_to_y", seed = 2)
  r <- rcausality(d, bayes = TRUE, prior = "g", seed = 1)
  expect_match(r$settings$bf_quantity, "^Bayes factor of the regression data")
  expect_output(print(r), "Bayesian quantity")
  expect_identical(Rcausality:::.bf_quantity("markov", short = TRUE), "evidence score")
  expect_identical(Rcausality:::.bf_quantity("dfe", short = TRUE), "evidence score")
  expect_identical(Rcausality:::.bf_quantity("cmi", short = TRUE), "Bayes factor of the statistic")
})

test_that("the hyper-g Bayes factor cannot fall below (a - 2) / (p + a - 2)", {
  for (a in c(3, 4)) for (p in 1:3)
    expect_equal(exp(Rcausality:::.log_bf_nested(500, 3, 3 + p, 0.3, 0.3, "hyper_g", list(g_scale = 1, a = a))), (a - 2) / (p + a - 2),
                 tolerance = 1e-6)
})

test_that("df and rf_granger: a statistic that is not positive never has a Bayes factor above 1", {
  skip_on_cran()
  set.seed(5); n <- 300
  d <- data.frame(x = as.numeric(arima.sim(list(ar = 0.9), n)), y = as.numeric(arima.sim(list(ar = 0.9), n)))
  for (m in c("df", "rf_granger")) {
    r <- suppressWarnings(suppressMessages(rcausality(d, method = m, bayes = TRUE, n_perm = 99, seed = 1, max_lag = 2, cores = 1)))
    np <- r$pairs$statistic <= 0
    expect_true(all(r$pairs$bf10[np] <= 1))
    expect_true(all(grepl("censored", r$bayes$model[np])))
  }
})
