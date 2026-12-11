## Follow-ups for ordered factors in ilm_aov_ez(): trends, the differences
## between groups in them, trend-by-trend products, their scale, poly_max, what
## is shown by default, and ilm_trends() on an ordered factor.
##
## The hand computations are done from the cell means, in the test.

## a group (between, unordered) by time (within, ordered, k levels) design
fo_mixed <- function(n = 30, k = 3, seed = 1,
                     slope = c(g1 = 0.2, g2 = 1.1), curve = 0.4) {
  set.seed(seed)
  d <- expand.grid(id = factor(seq_len(n)),
                   time = ordered(paste0("t", seq_len(k))))
  d$grp <- factor(rep(c("g1", "g2"), each = n / 2))[as.integer(d$id)]
  u <- rnorm(n)
  tt <- as.integer(d$time)
  d$y <- 5 + slope[as.character(d$grp)] * tt +
    curve * (d$grp == "g2") * (tt - 2)^2 + u[as.integer(d$id)] + rnorm(nrow(d))
  d
}
fo_run <- function(d, between, within = NULL, ..., posthoc = "auto")
  suppressMessages(ilm_aov_ez("id", "y", d, between = between, within = within,
                              posthoc = posthoc, verbose = FALSE, ...))
## the cell means of y by two factors
fo_mu <- function(d, a, b) tapply(d$y, d[c(a, b)], mean)
fo_lin3 <- c(-1, 0, 1) / 2               # per step, three equally spaced levels
fo_quad3 <- c(1, -2, 1) / sqrt(6)        # orthonormal, three levels

test_that("group by time: trends per group and their differences by default, per step and orthonormal", {
  d <- fo_mixed()
  a <- fo_run(d, "grp", "time")
  ph <- a$posthoc[["grp:time"]]
  expect_s3_class(ph, "ilm_simple_effects")
  expect_identical(names(ph), c("grp within each time", "time trends within each grp",
                                "grp differences in the time trends"))
  ## time is within subjects: its trends and the group differences in them are
  ## shown, the groups' comparisons at each time are stored
  expect_identical(unname(vapply(ph, function(z) attr(z, "default"), TRUE)),
                   c(FALSE, TRUE, TRUE))
  mu <- fo_mu(d, "grp", "time")
  tr <- ph[["time trends within each grp"]]
  expect_identical(names(tr), c("grp = g1", "grp = g2"))
  expect_identical(tr[[1]]$contrast, c("linear", "quadratic"))
  for (g in c("g1", "g2")) {
    b <- tr[[paste0("grp = ", g)]]
    ## the linear trend as the change per step, the quadratic orthonormal
    expect_equal(b$estimate[1], sum(fo_lin3 * mu[g, ]), tolerance = 1e-8)
    expect_equal(b$estimate[2], sum(fo_quad3 * mu[g, ]), tolerance = 1e-8)
  }
  df <- ph[["grp differences in the time trends"]]
  expect_identical(names(df), c("linear", "quadratic"))
  expect_equal(df$linear$estimate, sum(fo_lin3 * mu["g2", ]) - sum(fo_lin3 * mu["g1", ]),
               tolerance = 1e-8)
  expect_identical(df$linear$contrast, "g2 - g1")
  ## the groups at each time are the ordinary pairwise comparisons
  at <- ph[["grp within each time"]]
  expect_equal(at[["time = t3"]]$estimate, unname(mu["g2", "t3"] - mu["g1", "t3"]),
               tolerance = 1e-8)
  ## no note line about higher trends at the default poly_max = 2 of 3 levels
  expect_no_match(a$notes, "estimated the", all = FALSE)
  ## the scale is said once
  expect_match(a$notes, "change per step between equally spaced levels",
               fixed = TRUE, all = FALSE)
})

test_that("two levels give the difference of the means, three give half the difference of the ends", {
  d2 <- fo_mixed(k = 2)
  a2 <- fo_run(d2, "grp", "time", posthoc = "grp:time")
  mu2 <- fo_mu(d2, "grp", "time")
  b2 <- a2$posthoc[["grp:time"]][["time trends within each grp"]][["grp = g2"]]
  expect_equal(b2$estimate, unname(mu2["g2", "t2"] - mu2["g2", "t1"]), tolerance = 1e-10)
  d3 <- fo_mixed(k = 3)
  a3 <- fo_run(d3, "grp", "time", posthoc = "grp:time")
  mu3 <- fo_mu(d3, "grp", "time")
  b3 <- a3$posthoc[["grp:time"]][["time trends within each grp"]][["grp = g2"]]
  expect_equal(b3$estimate[1], unname(mu3["g2", "t3"] - mu3["g2", "t1"]) / 2,
               tolerance = 1e-10)
})

test_that("with two levels of each, the trend difference is the interaction, shown without a p-value", {
  d <- fo_mixed(k = 2, slope = c(g1 = 0.1, g2 = 1.8), curve = 0)
  a <- fo_run(d, "grp", "time", posthoc = "grp:time")
  ph <- a$posthoc[["grp:time"]]
  df <- ph[["grp differences in the time trends"]]
  expect_true(isTRUE(attr(df$linear, "interaction")))
  ## its t squared is the interaction's F in the table, on the same error
  Fint <- a$anova$F_value[a$anova$effect == "grp:time"]
  expect_equal((df$linear$estimate / df$linear$se)^2, Fint, tolerance = 1e-4)
  out <- capture.output(print(a))
  expect_true(any(grepl("This is the interaction itself", out, fixed = TRUE)))
  ## no adjusted p-value in that block: the line after its header has no p_adj
  i <- grep("grp differences in the time trends", out, fixed = TRUE)
  expect_false(any(grepl("p_adj", out[i:(i + 6L)], fixed = TRUE)))
})

test_that("poly_max caps the trend order, is checked, and the note appears exactly when trends are left out", {
  d <- fo_mixed(k = 4, n = 40, seed = 2)
  ntr <- function(pm) {
    a <- fo_run(d, "grp", "time", posthoc = "grp:time", poly_max = pm)
    list(n = nrow(a$posthoc[["grp:time"]][["time trends within each grp"]][[1]]),
         note = any(grepl("estimated the", a$notes, fixed = TRUE)),
         notes = a$notes)
  }
  expect_identical(ntr(Inf)$n, 3L); expect_false(ntr(Inf)$note)
  expect_identical(ntr(5)$n, 3L);   expect_false(ntr(5)$note)
  expect_identical(ntr(2)$n, 2L);   expect_true(ntr(2)$note)
  r1 <- ntr(1)
  expect_identical(r1$n, 1L); expect_true(r1$note)
  expect_match(r1$notes, "`time` has 4 levels, so 3 trends; poly_max = 1 estimated the linear only",
               fixed = TRUE, all = FALSE)
  for (bad in list(0, -1, 1.5, NA_real_, "all", c(1, 2)))
    expect_error(fo_run(d, "grp", "time", poly_max = bad),
                 "`poly_max` must be `Inf` or a whole number of 1 or more")
  ## the trend differences are capped too
  a1 <- fo_run(d, "grp", "time", posthoc = "grp:time", poly_max = 1)
  expect_identical(names(a1$posthoc[["grp:time"]][["grp differences in the time trends"]]),
                   "linear")
})

test_that("group (3, within) by education (4, ordered, between): trends and the groups at each level by default", {
  set.seed(4)
  d <- expand.grid(id = factor(seq_len(40)), grp = factor(c("a", "b", "c")))
  d$edu <- ordered(rep(paste0("e", 1:4), each = 10))[as.integer(d$id)]
  u <- rnorm(40)
  d$y <- 3 + 0.5 * as.integer(d$edu) + 0.6 * (d$grp == "c") * as.integer(d$edu) +
    u[as.integer(d$id)] + rnorm(nrow(d))
  a <- fo_run(d, "edu", "grp", posthoc = "edu:grp")
  ph <- a$posthoc[["edu:grp"]]
  expect_identical(names(ph), c("edu trends within each grp",
                                "grp within each edu",
                                "grp differences in the edu trends"))
  ## edu is between subjects: its trends and the groups at each level are
  ## shown; the differences between groups in the trends are stored
  expect_identical(unname(vapply(ph, function(z) attr(z, "default"), TRUE)),
                   c(TRUE, TRUE, FALSE))
  shown <- capture.output(print(a))
  every <- capture.output(print(a, sets = "all"))
  expect_false(any(grepl("grp differences in the edu trends", shown, fixed = TRUE)))
  expect_true(any(grepl("grp differences in the edu trends", every, fixed = TRUE)))
  expect_true(any(grepl("1 more set is stored and not shown", shown, fixed = TRUE)))
  ## summary() takes sets too
  expect_true(any(grepl("grp differences in the edu trends",
                        capture.output(print(summary(a, sets = "all"))), fixed = TRUE)))
  ## three trends of four levels would be capped at 2; the difference set has
  ## 3 groups, so 3 comparisons within each trend
  expect_identical(nrow(ph[["grp differences in the edu trends"]][["linear"]]), 3L)
})

test_that("two ordered factors: trends both ways, products stored and shown on request, pairs gives the unordered result", {
  set.seed(6)
  d <- expand.grid(rep = 1:10, A = ordered(paste0("a", 1:3)), B = ordered(paste0("b", 1:3)))
  d$id <- factor(seq_len(nrow(d)))
  d$y <- 1 + 0.4 * as.integer(d$A) + 0.3 * as.integer(d$B) +
    0.5 * (as.integer(d$A) - 2) * (as.integer(d$B) - 2) + rnorm(nrow(d))
  a <- fo_run(d, c("A", "B"), posthoc = "A:B")
  ph <- a$posthoc[["A:B"]]
  expect_identical(names(ph), c("A trends within each B", "B trends within each A",
                                "A x B trends"))
  expect_identical(unname(vapply(ph, function(z) attr(z, "default"), TRUE)),
                   c(TRUE, TRUE, FALSE))
  mu <- fo_mu(d, "A", "B")
  ## linear x linear, per step in both: the mean of the corner contrasts
  ll <- ph[["A x B trends"]][["overall"]]
  expect_identical(ll$contrast[1], "linear x linear")
  w <- fo_lin3
  expect_equal(ll$estimate[1], sum(outer(w, w) * mu), tolerance = 1e-8)
  expect_equal(ll$estimate[ll$contrast == "quadratic x linear"],
               sum(outer(fo_quad3, fo_lin3) * mu), tolerance = 1e-8)
  expect_identical(nrow(ll), 4L)
  every <- capture.output(print(a, sets = "all"))
  expect_true(any(grepl("A x B trends", every, fixed = TRUE)))
  expect_false(any(grepl("A x B trends", capture.output(print(a)), fixed = TRUE)))
  ## the switch to pairs treats them as unordered
  p <- fo_run(d, c("A", "B"), posthoc = "A:B", ordinal_contrasts = "pairs")
  du <- d; du$A <- factor(du$A, ordered = FALSE); du$B <- factor(du$B, ordered = FALSE)
  u <- fo_run(du, c("A", "B"), posthoc = "A:B")
  expect_identical(names(p$posthoc[["A:B"]]), names(u$posthoc[["A:B"]]))
  expect_equal(unlist(lapply(unlist(p$posthoc[["A:B"]], recursive = FALSE),
                             function(z) z$estimate)),
               unlist(lapply(unlist(u$posthoc[["A:B"]], recursive = FALSE),
                             function(z) z$estimate)), tolerance = 1e-8)
  expect_no_match(p$notes, "change per step", all = FALSE)
})

test_that("a three-way term applies the display rule to each ordered and unordered pair", {
  set.seed(8)
  ## O within, U and V between: the pairs hide the unordered factors' own sets
  d <- expand.grid(id = factor(1:32), O = ordered(paste0("o", 1:3)))
  grp <- expand.grid(U = factor(c("u1", "u2")), V = factor(c("v1", "v2")))
  g <- grp[rep(seq_len(4), each = 8), ]
  d$U <- g$U[as.integer(d$id)]; d$V <- g$V[as.integer(d$id)]
  d$y <- 2 + 0.5 * as.integer(d$O) + rnorm(32)[as.integer(d$id)] + rnorm(nrow(d))
  a <- fo_run(d, c("U", "V"), "O", posthoc = "U:V:O")
  ph <- a$posthoc[["U:V:O"]]
  shown <- vapply(ph, function(z) attr(z, "default"), TRUE)
  expect_identical(names(shown)[shown],
                   c("O trends within each U:V",
                     "U differences in the O trends within each V",
                     "V differences in the O trends within each U"))
  expect_true(all(c("U within each V:O", "V within each U:O") %in% names(shown)[!shown]))
  ## O between instead: the unordered factors' own sets are shown, the trend
  ## differences hidden
  d2 <- expand.grid(rep = 1:6, O = ordered(paste0("o", 1:3)),
                    U = factor(c("u1", "u2")), V = factor(c("v1", "v2")))
  d2$id <- factor(seq_len(nrow(d2)))
  d2$y <- 2 + 0.5 * as.integer(d2$O) + rnorm(nrow(d2))
  b <- fo_run(d2, c("O", "U", "V"), posthoc = "O:U:V")
  shown2 <- vapply(b$posthoc[["O:U:V"]], function(z) attr(z, "default"), TRUE)
  expect_identical(names(shown2)[shown2],
                   c("O trends within each U:V", "U within each O:V",
                     "V within each O:U"))
})

test_that("a main effect of an ordered factor gets its trends, adjusted by Holm", {
  d <- fo_mixed(k = 4, n = 40, seed = 3, slope = c(g1 = 0.9, g2 = 0.9), curve = 0)
  a <- fo_run(d, "grp", "time")
  expect_identical(names(a$posthoc), "time")
  tm <- a$posthoc$time
  expect_s3_class(tm, "ilm_contrast")
  expect_identical(tm$contrast, c("linear", "quadratic"))
  expect_true(all(tm$adjust == "holm"))
  expect_equal(tm$p_adj, stats::p.adjust(tm$p_value, "holm"), tolerance = 1e-12)
  expect_identical(attr(tm, "interval"), "bonferroni")
  ## per step: four equally spaced levels, the slope of the means on 1..4
  mt <- tapply(d$y, d$time, mean)
  expect_equal(tm$estimate[1], unname(stats::coef(stats::lm(mt ~ c(1, 2, 3, 4)))[2]),
               tolerance = 1e-8)
  ## ordinal_contrasts = "pairs" gives the pairwise comparisons instead
  p <- fo_run(d, "grp", "time", ordinal_contrasts = "pairs")
  expect_identical(nrow(p$posthoc$time), 6L)
})

test_that("trends of an ordered factor are adjusted by Holm within each block, Bonferroni intervals", {
  d <- fo_mixed(k = 4, n = 40, seed = 5)
  a <- fo_run(d, "grp", "time", posthoc = "grp:time", poly_max = Inf)
  b <- a$posthoc[["grp:time"]][["time trends within each grp"]][["grp = g2"]]
  expect_identical(nrow(b), 3L)
  expect_equal(b$p_adj, stats::p.adjust(b$p_value, "holm"), tolerance = 1e-12)
  expect_true(all(b$adjust == "holm"))
  expect_equal(b$lower, b$estimate - stats::qt(1 - 0.05 / 6, b$df) * b$se,
               tolerance = 1e-10)
  ## adjust = "none" changes it, and the difference sets follow
  n <- fo_run(d, "grp", "time", posthoc = "grp:time", adjust = "none")
  nb <- n$posthoc[["grp:time"]][["time trends within each grp"]][["grp = g2"]]
  expect_equal(nb$p_adj, nb$p_value, tolerance = 1e-14)
})

test_that("custom contrasts on an ordered factor are not used, and a note says so", {
  d <- fo_mixed(k = 3, seed = 7)
  base <- fo_run(d, "grp", "time", posthoc = "grp:time")
  expect_no_match(base$notes, "carries contrasts of its own", all = FALSE)
  ## the default polynomial contrasts, stated, are not custom
  dp <- d; stats::contrasts(dp$time) <- stats::contr.poly(3)
  expect_no_match(fo_run(dp, "grp", "time", posthoc = "grp:time")$notes,
                  "carries contrasts of its own", all = FALSE)
  dc <- d; stats::contrasts(dc$time) <- stats::contr.treatment(3)
  cc <- fo_run(dc, "grp", "time", posthoc = "grp:time")
  expect_match(cc$notes, "`time` carries contrasts of its own", fixed = TRUE, all = FALSE)
  expect_match(cc$notes, "ilm_emmeans() and ilm_contrast()", fixed = TRUE, all = FALSE)
  ## the trends are the same either way
  expect_equal(cc$posthoc[["grp:time"]][["time trends within each grp"]][[1]]$estimate,
               base$posthoc[["grp:time"]][["time trends within each grp"]][[1]]$estimate,
               tolerance = 1e-6)
})

test_that("ilm_trends() on an ordered factor: one ilm_emm per trend order, and ilm_contrast() of one agrees with posthoc", {
  d <- fo_mixed(seed = 9)
  a <- fo_run(d, "grp", "time", posthoc = "grp:time")
  ap <- fo_run(d, "grp", "time", posthoc = "grp:time", ws_error = "pooled")
  php <- ap$posthoc[["grp:time"]]
  tr <- ilm_trends(a, "grp", var = "time")
  expect_s3_class(tr, "ilm_trend_list")
  expect_type(tr, "list")
  expect_identical(names(tr), c("linear", "quadratic"))
  for (nm in names(tr)) {
    expect_s3_class(tr[[nm]], "ilm_emm")
    ## one row for each level of specs
    expect_identical(nrow(tr[[nm]]), 2L)
    expect_setequal(tr[[nm]]$grp, c("g1", "g2"))
  }
  ## each row is that group's trend: the cells' means say what it is
  mu <- fo_mu(d, "grp", "time")
  for (g in c("g1", "g2")) {
    i <- match(g, tr$linear$grp)
    expect_equal(tr$linear$estimate[i], sum(fo_lin3 * mu[g, ]), tolerance = 1e-8)
    expect_equal(tr$quadratic$estimate[i], sum(fo_quad3 * mu[g, ]), tolerance = 1e-8)
  }
  ## and the follow-ups' own trends, with the standard errors the model gives
  ## when the pooled error is asked for
  blk <- php[["time trends within each grp"]]
  for (g in c("g1", "g2")) {
    k <- paste0("grp = ", g); i <- match(g, tr$linear$grp)
    expect_equal(tr$linear$estimate[i], blk[[k]]$estimate[1], tolerance = 1e-10)
    expect_equal(tr$linear$se[i], blk[[k]]$se[1], tolerance = 1e-8)
    expect_equal(tr$quadratic$se[i], blk[[k]]$se[2], tolerance = 1e-8)
  }
  ## ilm_contrast() on one table gives that trend's differences between groups,
  ## which are posthoc's second set
  set2 <- php[["grp differences in the time trends"]]
  dl <- ilm_contrast(tr$linear); dq <- ilm_contrast(tr$quadratic)
  expect_identical(nrow(dl), 1L)
  expect_equal(abs(dl$estimate), abs(set2$linear$estimate), tolerance = 1e-10)
  expect_equal(abs(dq$estimate), abs(set2$quadratic$estimate), tolerance = 1e-10)
  expect_equal(dl$se, set2$linear$se, tolerance = 1e-8)
  expect_equal(dq$se, set2$quadratic$se, tolerance = 1e-8)
  ## the estimates are the same under the default error too
  set2d <- a$posthoc[["grp:time"]][["grp differences in the time trends"]]
  expect_equal(abs(dl$estimate), abs(set2d$linear$estimate), tolerance = 1e-8)
  ## the same from the fit
  tr2 <- ilm_trends(a$fit, "grp", var = "time")
  expect_equal(tr2$linear$estimate, tr$linear$estimate, tolerance = 1e-12)
  ## poly_max applies, and is checked
  t1 <- ilm_trends(a, "grp", var = "time", poly_max = 1)
  expect_identical(names(t1), "linear")
  expect_error(ilm_trends(a, "grp", var = "time", poly_max = 0), "`poly_max` must be")
  ## a factor that is not ordered keeps its message
  dd <- d; dd$time <- factor(dd$time, ordered = FALSE)
  fit <- suppressMessages(ilm_model(y ~ grp * time + (1 | id), data = dd,
                                    family = "gaussian", verbose = FALSE))
  expect_error(ilm_trends(fit, "grp", var = "time"), "only defined for a continuous")
  ## the print says what a trend is and what to do with it
  out <- capture.output(print(tr))
  expect_true(any(grepl("pass it to ilm_contrast()", out, fixed = TRUE)))
  expect_true(any(grepl("change per step between equally spaced levels", out,
                        fixed = TRUE)))
})

test_that("ilm_trends() on an ordered factor over two factors and over one", {
  set.seed(12); n <- 24
  d <- expand.grid(id = factor(seq_len(n)), time = ordered(paste0("t", 1:3)))
  d$a <- factor(rep(c("a1", "a2"), each = n / 2))[as.integer(d$id)]
  d$b <- factor(rep(c("b1", "b2"), times = n / 2))[as.integer(d$id)]
  d$y <- 1 + 0.5 * as.integer(d$time) + 0.4 * (d$a == "a2") * as.integer(d$time) +
    rnorm(n)[as.integer(d$id)] + rnorm(nrow(d))
  fit <- suppressMessages(ilm_model(y ~ a * b * time + (1 | id), data = d,
                                    family = "gaussian", verbose = FALSE))
  two <- ilm_trends(fit, c("a", "b"), var = "time")
  expect_identical(nrow(two$linear), 4L)             # a combination for each row
  expect_identical(sort(names(two$linear)[1:2]), c("a", "b"))
  ## ilm_contrast() compares the four combinations, within the one trend
  expect_identical(nrow(ilm_contrast(two$linear)), 6L)
  one <- ilm_trends(fit, "a", var = "time")
  ## averaging over b equally: the mean of the two b rows of the two-factor table
  m2 <- tapply(two$linear$estimate, two$linear$a, mean)
  expect_equal(as.numeric(one$linear$estimate[match(c("a1", "a2"), one$linear$a)]),
               as.numeric(m2[c("a1", "a2")]), tolerance = 1e-8)
  ## a trend of the whole: the grid has no factor to hold, so none to name
  expect_error(ilm_trends(fit, "time", var = "time"), "also in `specs`")
})

test_that("ilm_contrast() poly: default output unchanged, per_step and poly_max available", {
  set.seed(1)
  d <- data.frame(g = factor(rep(letters[1:4], each = 25)))
  d$y <- 0.4 * as.integer(d$g) + rnorm(nrow(d))
  f <- suppressMessages(ilm_model(y ~ g, data = d, family = "gaussian",
                                  verbose = FALSE))
  em <- ilm_emmeans(f, "g")
  mu <- tapply(d$y, d$g, mean)
  P <- stats::contr.poly(4)
  def <- ilm_contrast(em, method = "poly")
  ## today's: every trend, the orthonormal columns, R's labels, nothing added
  expect_identical(def$contrast, c(".L", ".Q", ".C"))
  ## (a gaussian ilm_model() without random effects is fitted by the
  ## optimizer, so its means match the cell means to about 1e-7)
  expect_equal(def$estimate, as.numeric(crossprod(P, mu)), tolerance = 1e-5)
  expect_null(attr(def, "trend_scale")); expect_null(attr(def, "poly_omitted"))
  out <- capture.output(print(def))
  expect_false(any(grepl("per step|poly_max", out)))
  ps <- ilm_contrast(em, method = "poly", trend_scale = "per_step")
  expect_equal(ps$estimate[1], unname(stats::coef(stats::lm(mu ~ c(1, 2, 3, 4)))[2]),
               tolerance = 1e-5)
  expect_equal(ps$estimate[-1], def$estimate[-1], tolerance = 1e-12)
  pm <- ilm_contrast(em, method = "poly", poly_max = 2)
  expect_identical(pm$contrast, c(".L", ".Q"))
  expect_true(any(grepl("were not estimated", capture.output(print(pm)), fixed = TRUE)))
  expect_error(ilm_contrast(em, poly_max = 2), "for method = \"poly\"")
  expect_error(ilm_contrast(em, method = "poly", poly_max = 0), "`poly_max` must be")
})
