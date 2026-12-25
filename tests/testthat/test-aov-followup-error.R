## The error of the follow-ups in ilm_aov_ez(): each comparison's own, from
## the participants' scores for it, pooled across the between-participants
## groups on N - g df; or the companion model's, with ws_error = "pooled".
##
## The expected values are computed by hand from the wide matrix of scores,
## with base R and nothing of this package.

## a design with `ng` groups (between), `k` times (within), `n_per` people per
## group, a person effect and correlated, unequal-variance occasions so that
## sphericity does not hold
fe_data <- function(ng = 2, k = 3, n_per = 12, seed = 1, n_vec = NULL,
                    ordered_time = FALSE) {
  set.seed(seed)
  n_vec <- if (is.null(n_vec)) rep(n_per, ng) else n_vec
  N <- sum(n_vec)
  grp <- factor(paste0("g", rep(seq_len(ng), n_vec)))
  S <- diag(sqrt(seq(1, 2, length.out = k)))
  R <- outer(seq_len(k), seq_len(k), function(i, j) 0.3^abs(i - j))
  E <- matrix(rnorm(N * k), N) %*% chol(S %*% R %*% S)
  mu <- outer(as.integer(grp), seq_len(k), function(g, t) 0.5 * g * t^1.2)
  Y <- mu + E
  d <- data.frame(id = factor(rep(seq_len(N), times = k)),
                  time = rep(paste0("t", seq_len(k)), each = N),
                  grp = rep(grp, times = k), y = c(Y))
  d$time <- if (ordered_time) ordered(d$time) else factor(d$time)
  list(d = d, Y = Y, grp = grp, N = N, k = k)
}
fe_run <- function(d, between, within, ..., posthoc = "auto")
  suppressMessages(ilm_aov_ez("id", "y", d, between = between, within = within,
                              posthoc = posthoc, verbose = FALSE, ...))
## the t test on one score per person, the variance pooled across the groups,
## weights `lam` on the groups' mean scores: estimate, se, df, p
fe_t <- function(s, grp, lam) {
  g <- nlevels(grp); N <- length(s)
  nb <- as.numeric(table(grp)); mb <- tapply(s, grp, mean)
  s2 <- sum((s - mb[as.integer(grp)])^2) / (N - g)
  est <- sum(lam * mb); se <- sqrt(s2 * sum(lam^2 / nb)); df <- N - g
  c(estimate = est, se = se, df = df, p = 2 * stats::pt(-abs(est / se), df))
}
fe_cmp <- function(blk_row, ref, info = "")
  expect_equal(c(estimate = blk_row$estimate, se = blk_row$se, df = blk_row$df,
                 p = blk_row$p_value), ref, tolerance = 1e-8, info = info)

test_that("within-participant follow-ups are t tests on each person's contrast scores, pooled across groups", {
  x <- fe_data(ng = 2, k = 3, n_per = 14, seed = 3)
  a <- fe_run(x$d, "grp", "time", posthoc = "grp:time",
              ordinal_contrasts = "poly")
  ## time is not ordered in this data: pairs; use ordered data below for trends
  ph <- a$posthoc[["grp:time"]][["time within each grp"]]
  ## set 1: the pairwise comparisons of the times within a group
  for (g in c("g1", "g2")) {
    blk <- ph[[paste0("grp = ", g)]]
    expect_identical(blk$contrast, c("t2 - t1", "t3 - t1", "t3 - t2"))
    lam <- as.numeric(levels(x$grp) == g)
    pr <- list(c(1, 2), c(1, 3), c(2, 3))
    for (i in 1:3) {
      s <- x$Y[, pr[[i]][2]] - x$Y[, pr[[i]][1]]
      fe_cmp(blk[i, ], fe_t(s, x$grp, lam), paste(g, blk$contrast[i]))
    }
    ## each has its own error, so Holm, within the block
    expect_true(all(blk$adjust == "holm"))
    expect_equal(blk$p_adj, stats::p.adjust(blk$p_value, "holm"), tolerance = 1e-12)
  }
})

test_that("trends and the differences between groups in them: the hand t test on trend scores, set 1 and set 2", {
  x <- fe_data(ng = 2, k = 3, n_per = 14, seed = 4, ordered_time = TRUE)
  a <- fe_run(x$d, "grp", "time", posthoc = "grp:time")
  ph <- a$posthoc[["grp:time"]]
  wl <- c(-1, 0, 1) / 2; wq <- c(1, -2, 1) / sqrt(6)
  sl <- drop(x$Y %*% wl); sq <- drop(x$Y %*% wq)
  ## set 1: each group's trends
  for (g in c("g1", "g2")) {
    blk <- ph[["time trends within each grp"]][[paste0("grp = ", g)]]
    lam <- as.numeric(levels(x$grp) == g)
    fe_cmp(blk[1, ], fe_t(sl, x$grp, lam), paste(g, "linear"))
    fe_cmp(blk[2, ], fe_t(sq, x$grp, lam), paste(g, "quadratic"))
    expect_equal(blk$p_adj, stats::p.adjust(blk$p_value, "holm"), tolerance = 1e-12)
  }
  ## set 2: the difference between the groups in each trend
  d2 <- ph[["grp differences in the time trends"]]
  fe_cmp(d2$linear, fe_t(sl, x$grp, c(-1, 1)), "difference, linear")
  fe_cmp(d2$quadratic, fe_t(sq, x$grp, c(-1, 1)), "difference, quadratic")
  ## the per-step linear trend is half the difference of the ends
  expect_equal(unname(fe_t(sl, x$grp, c(0, 1))["estimate"]),
               mean(x$Y[x$grp == "g2", 3] - x$Y[x$grp == "g2", 1]) / 2,
               tolerance = 1e-10)
})

test_that("with two levels of each, the t squared of the trend difference is the table's F, exactly", {
  x <- fe_data(ng = 2, k = 2, n_per = 16, seed = 5, ordered_time = TRUE)
  a <- fe_run(x$d, "grp", "time", posthoc = "grp:time")
  df <- a$posthoc[["grp:time"]][["grp differences in the time trends"]]$linear
  expect_true(isTRUE(attr(df, "interaction")))
  Fint <- a$anova$F_value[a$anova$effect == "grp:time"]
  expect_equal((df$estimate / df$se)^2, Fint, tolerance = 1e-10)
  expect_equal(df$df, a$anova$den_df[a$anova$effect == "grp:time"])
})

test_that("a comparison of groups at one level of a within factor uses that level's scores, pooled across groups, and Tukey", {
  x <- fe_data(ng = 3, k = 3, n_per = 10, seed = 6)
  a <- fe_run(x$d, "grp", "time", posthoc = "grp:time")
  at <- a$posthoc[["grp:time"]][["grp within each time"]]
  for (j in 1:3) {
    blk <- at[[paste0("time = t", j)]]
    expect_identical(blk$contrast, c("g2 - g1", "g3 - g1", "g3 - g2"))
    s <- x$Y[, j]
    fe_cmp(blk[1, ], fe_t(s, x$grp, c(-1, 1, 0)), paste("t", j, "g2-g1"))
    fe_cmp(blk[3, ], fe_t(s, x$grp, c(0, -1, 1)), paste("t", j, "g3-g2"))
    ## the three share one error, so the studentized maximum (Tukey)
    expect_true(all(blk$adjust == "max_t"))
    expect_identical(attr(blk, "interval"), "joint")
  }
})

test_that("a between-participants main effect is compared on the person means, df N - g", {
  x <- fe_data(ng = 3, k = 3, n_per = 10, seed = 7)
  a <- fe_run(x$d, "grp", "time", posthoc = "grp")
  blk <- a$posthoc$grp
  s <- rowMeans(x$Y)
  fe_cmp(blk[1, ], fe_t(s, x$grp, c(-1, 1, 0)), "g2 - g1")
  fe_cmp(blk[2, ], fe_t(s, x$grp, c(-1, 0, 1)), "g3 - g1")
  expect_true(all(blk$adjust == "max_t"))
})

test_that("unequal groups: the groups' means are averaged with equal shares, and the error uses each group's n", {
  x <- fe_data(ng = 2, k = 3, n_vec = c(9, 17), seed = 8)
  a <- fe_run(x$d, "grp", "time", posthoc = "time")
  blk <- a$posthoc$time
  expect_identical(blk$contrast, c("t2 - t1", "t3 - t1", "t3 - t2"))
  s <- x$Y[, 3] - x$Y[, 1]
  fe_cmp(blk[2, ], fe_t(s, x$grp, c(0.5, 0.5)), "t3 - t1, equal shares of the groups")
  ## not the participant-weighted mean
  expect_false(isTRUE(all.equal(blk$estimate[2], mean(s), tolerance = 1e-6)))
})

test_that("a design with no between factor gives paired t tests, df N - 1", {
  x <- fe_data(ng = 1, k = 3, n_per = 20, seed = 9)
  a <- fe_run(x$d, NULL, "time", posthoc = "time")
  blk <- a$posthoc$time
  for (i in 1:3) {
    pr <- list(c(1, 2), c(1, 3), c(2, 3))[[i]]
    tt <- stats::t.test(x$Y[, pr[2]], x$Y[, pr[1]], paired = TRUE)
    expect_equal(blk$estimate[i], unname(tt$estimate), tolerance = 1e-10)
    expect_equal(blk$se[i], unname(tt$estimate / tt$statistic), tolerance = 1e-10)
    expect_equal(blk$df[i], unname(tt$parameter))
    expect_equal(blk$p_value[i], tt$p.value, tolerance = 1e-10)
  }
  expect_true(all(blk$adjust == "holm"))
})

test_that("ws_error = \"pooled\" gives the mixed model's single error: Tukey for every pairwise block, same estimates", {
  x <- fe_data(ng = 2, k = 3, n_per = 14, seed = 10)
  a <- fe_run(x$d, "grp", "time", posthoc = "grp:time")
  p <- fe_run(x$d, "grp", "time", posthoc = "grp:time", ws_error = "pooled")
  ba <- a$posthoc[["grp:time"]][["time within each grp"]][["grp = g1"]]
  bp <- p$posthoc[["grp:time"]][["time within each grp"]][["grp = g1"]]
  expect_equal(ba$estimate, bp$estimate, tolerance = 1e-8)
  expect_false(isTRUE(all.equal(ba$se, bp$se, tolerance = 1e-3)))
  expect_true(all(bp$adjust == "max_t"))
  expect_true(all(ba$adjust == "holm"))
  ## the pooled error is the mixed model's: all three have one se
  expect_equal(bp$se, rep(bp$se[1], 3), tolerance = 1e-8)
  expect_match(p$notes, "These come from the mixed model, so they use all the data and a single pooled error",
               fixed = TRUE, all = FALSE)
  expect_match(a$notes, "participants' own scores", fixed = TRUE, all = FALSE)
  expect_equal(p$ws_error, "pooled")
})

test_that("engine = \"mixed\" and a covariate use the mixed model, and say so", {
  x <- fe_data(ng = 2, k = 3, n_per = 14, seed = 11)
  m <- fe_run(x$d, "grp", "time", posthoc = "grp:time", engine = "mixed",
              ws_error = "contrast")
  p <- fe_run(x$d, "grp", "time", posthoc = "grp:time", ws_error = "pooled")
  expect_match(m$notes, "`ws_error` does not apply with engine = \"mixed\"",
               fixed = TRUE, all = FALSE)
  expect_equal(m$posthoc[["grp:time"]][[1]][[1]]$se, p$posthoc[["grp:time"]][[1]][[1]]$se,
               tolerance = 1e-10)
  ## no note when it was not set
  m0 <- fe_run(x$d, "grp", "time", posthoc = "grp:time", engine = "mixed")
  expect_no_match(m0$notes, "does not apply with engine", all = FALSE)
  ## a covariate: the follow-ups come from the model, with a note
  set.seed(2); d <- x$d
  d$age <- rnorm(nlevels(d$id), 40, 5)[as.integer(d$id)]
  c1 <- fe_run(d, "grp", "time", covariate = "age", posthoc = "grp:time")
  expect_match(c1$notes, "does not adjust for it, so the follow-ups come from the mixed",
               fixed = TRUE, all = FALSE)
  c2 <- fe_run(d, "grp", "time", covariate = "age", posthoc = "grp:time",
               ws_error = "pooled")
  expect_equal(c1$posthoc[["grp:time"]][[1]][[1]]$se,
               c2$posthoc[["grp:time"]][[1]][[1]]$se, tolerance = 1e-10)
})

test_that("ws_error is checked, and the scores' df is N - g in the print", {
  x <- fe_data(seed = 12)
  expect_error(fe_run(x$d, "grp", "time", ws_error = "separate"), "should be one of")
  a <- fe_run(x$d, "grp", "time", posthoc = "grp:time")
  out <- capture.output(print(a))
  expect_true(any(grepl("t tests on N - g df", out, fixed = TRUE)))
})
