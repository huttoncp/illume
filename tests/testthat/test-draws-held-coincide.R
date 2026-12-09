## Draws from a fit whose site variance and AR(1) variance are both at their
## boundary. The AR block is held whole once its SD is at zero, and a flat
## direction that lay in that block but for a rounding-sized part on the site
## variance (about 1e-12) then pointed the same way as the site's own held
## direction once both were restricted to the free coordinates: A S A' was
## singular and ilm_draws() stopped with "Lapack routine dgesv: system is
## exactly singular". Five of 60 seeds of this design did. The conditioning
## needs only the span of the held directions, which now replaces them when
## they have lost rank. The design is the one the fault was reported on.

hc_fit <- function(seed) {
  set.seed(seed)
  d <- data.frame(site = factor(rep(letters[1:6], each = 12)), t = rep(1:12, 6))
  d$x <- stats::rnorm(nrow(d))
  d$size <- rep(stats::runif(6, 1, 5), each = 12)
  d$yg <- 1 + 0.2 * d$t + stats::rnorm(6)[d$site] + stats::rnorm(nrow(d))
  d$y <- stats::rpois(nrow(d), exp(0.5 + 0.1 * d$x + 0.05 * d$t))
  suppressMessages(suppressWarnings(
    ilm_model(y ~ x + size + (1 | site), data = d, family = "poisson",
              ar = ilm_ar1(~ t | site), verbose = FALSE)))
}

test_that("held directions that coincide once restricted still give draws", {
  for (seed in c(11, 41)) {
    f <- hc_fit(seed)
    expect_setequal(f$hessian_held, c("site", "ar"))
    dr <- NULL
    expect_no_error(dr <- ilm_draws(f, nsim = 200, seed = 1, natural = FALSE))
    ## the AR block (two coordinates) and the site direction are held
    expect_identical(dr$held$n, 3L)
    held <- dr$draws[rownames(dr$draws) %in% c("theta", "lchol_ar", "rho_raw"), ]
    expect_true(all(apply(held, 1, stats::sd) == 0), label = paste("seed", seed))
    ## the fixed effects are drawn, and from the covariance vcov() reports
    rn <- names(illume:::ilm_full_par(f))
    J <- illume:::ilm_joint_cov(f, which(rn == "beta"))
    V <- as.matrix(stats::vcov(f))
    expect_equal(unname(J), unname(V), tolerance = 1e-10, label = paste("seed", seed))
    b <- dr$draws[rownames(dr$draws) == "beta", ]
    expect_true(all(apply(b, 1, stats::sd) > 0))
  }
})

test_that("the held directions' rank is counted against their rows", {
  span <- illume:::ilm_held_span
  ## full row rank: returned as it is
  A <- rbind(c(1, 0, 0, 0), c(0, 1, 1, 0))
  expect_identical(span(A), list(A = A, lost = 0L))
  ## two rows that are one direction: one row lost, the direction kept
  s <- span(rbind(c(1, 2, 0, 0), c(2, 4, 0, 0)))
  expect_identical(s$lost, 1L)
  expect_equal(abs(drop(s$A)), c(1, 2, 0, 0) / sqrt(5), tolerance = 1e-12)
  ## more rows than columns: svd() gives two values, both clear of zero, but
  ## three rows in two columns have rank two, and their span is the plane
  s <- span(rbind(c(1, 0), c(0, 1), c(1, 1)))
  expect_identical(s$lost, 1L)
  expect_equal(crossprod(s$A), diag(2), tolerance = 1e-12)
  ## nothing left to condition on
  s <- span(matrix(0, 2, 3))
  expect_identical(s$lost, 2L)
  expect_null(s$A)
})

test_that("the natural-scale draws and the other givens work on that fit", {
  f <- hc_fit(11)
  expect_no_error(ilm_draws(f, nsim = 50, seed = 3, given = "none", natural = TRUE))
  expect_no_error(ilm_draws(f, nsim = 50, seed = 3, given = "theta"))
  expect_no_error(ilm_draws(f, nsim = 50, seed = 3, given = "parameters"))
})
