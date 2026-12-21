## Follow-ups for every significant interaction in ilm_aov_ez(): which terms
## get one, the comparisons a term gets, the adjustment, the note when one
## cannot be made, and passing the result on to ilm_emmeans() and ilm_trends().
##
## Where another package checks a result, the test names it. emmeans is called
## through its exported functions only.

## a balanced between-participants design, one row per person: `levs` is the
## number of levels of each factor (named A, B, ...), `f` the mean from the
## cells
fu_between <- function(levs = c(2, 2), n_per = 20, seed = 1, f = function(d) 0) {
  set.seed(seed)
  cells <- do.call(expand.grid, lapply(levs, function(k)
    factor(paste0("L", seq_len(k)))))
  names(cells) <- LETTERS[seq_along(levs)]
  d <- cells[rep(seq_len(nrow(cells)), each = n_per), , drop = FALSE]
  d$id <- factor(seq_len(nrow(d)))
  d$y <- f(d) + rnorm(nrow(d))
  rownames(d) <- NULL
  d
}
## +1 / -1 for the second / first level of a two-level factor
fu_s <- function(x) ifelse(as.integer(x) == 2L, 1, -1)

## emmeans' pairwise comparisons, the second level minus the first, unadjusted
fu_pairs <- function(emm)
  as.data.frame(graphics::pairs(emm, reverse = TRUE, adjust = "none"))

fu_run <- function(d, between, ..., within = NULL, posthoc = "auto")
  suppressMessages(ilm_aov_ez("id", "y", d, between = between, within = within,
                              posthoc = posthoc, verbose = FALSE, ...))

test_that("a significant 2 x 2 interaction gets each factor's comparison at each level of the other", {
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B))
  a <- fu_run(d, c("A", "B"))
  expect_lt(a$anova$p_value[a$anova$effect == "A:B"], 0.05)
  ## a two-level main effect is not followed up: its F is the comparison
  expect_identical(names(a$posthoc), "A:B")
  ph <- a$posthoc[["A:B"]]
  expect_s3_class(ph, "ilm_simple_effects")
  expect_identical(names(ph), c("A within each B", "B within each A"))
  expect_identical(names(ph[[1]]), c("B = L1", "B = L2"))
  ## one comparison per block, so nothing is adjusted
  expect_true(all(vapply(unlist(ph, recursive = FALSE), nrow, 1L) == 1L))
  ## the estimates are the cells' mean differences
  mu <- tapply(d$y, d[c("A", "B")], mean)
  expect_equal(ph[["A within each B"]][["B = L2"]]$estimate,
               unname(mu["L2", "L2"] - mu["L1", "L2"]), tolerance = 1e-8)
  expect_equal(ph[["B within each A"]][["A = L1"]]$estimate,
               unname(mu["L1", "L2"] - mu["L1", "L1"]), tolerance = 1e-8)
  ## and the standard error is the table's own mean square error, for a
  ## difference of two cells of 20
  expect_equal(ph[[1]][[1]]$se, sqrt(a$anova$MSE[1] * 2 / 20), tolerance = 1e-3)
})

test_that("an interaction that is not significant gets no follow-up, and a named one does", {
  d <- fu_between(f = function(d) 0.9 * fu_s(d$A), seed = 4)
  a <- fu_run(d, c("A", "B"))
  expect_gt(a$anova$p_value[a$anova$effect == "A:B"], 0.05)
  expect_length(a$posthoc, 0L)
  ## named, it runs whatever its p, and in either order of the factors
  b <- fu_run(d, c("A", "B"), posthoc = "B:A")
  expect_identical(names(b$posthoc), "A:B")
  expect_s3_class(b$posthoc[["A:B"]], "ilm_simple_effects")
  ## posthoc = FALSE never follows up
  expect_length(fu_run(d, c("A", "B"), posthoc = FALSE)$posthoc, 0L)
})

test_that("posthoc = TRUE is the same as \"auto\"", {
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B))
  a <- fu_run(d, c("A", "B"))
  b <- fu_run(d, c("A", "B"), posthoc = TRUE)
  expect_identical(names(a$posthoc), "A:B")
  expect_identical(names(b$posthoc), names(a$posthoc))
  expect_identical(b$notes, a$notes)
  expect_equal(b$posthoc[["A:B"]][[1]][[1]]$estimate,
               a$posthoc[["A:B"]][[1]][[1]]$estimate)
  ## and where "auto" leaves a term out, TRUE does too
  d0 <- fu_between(f = function(d) 0.9 * fu_s(d$A), seed = 4)
  expect_length(fu_run(d0, c("A", "B"), posthoc = TRUE)$posthoc, 0L)
})

test_that("a name that is not a term is refused with the list of terms, before the fit", {
  d <- fu_between()
  expect_error(fu_run(d, c("A", "B"), posthoc = "A:C"),
               "`A:C`, which is not a term of this design. Its terms are: A, B, A:B",
               fixed = TRUE)
  expect_error(fu_run(d, c("A", "B"), posthoc = c("A", "Q", "Z")),
               "`Q`, `Z`, which are not terms", fixed = TRUE)
})

test_that("alpha, max_x_order and posthoc are checked", {
  d <- fu_between()
  for (bad in list(0, 1, 2, -0.1, NA_real_, "0.05", c(0.05, 0.01)))
    expect_error(fu_run(d, c("A", "B"), alpha = bad),
                 "`alpha` must be a single number between 0 and 1")
  for (bad in list(1, 0, -3, 2.5, NA_real_, "Inf", c(2, 3), TRUE))
    expect_error(fu_run(d, c("A", "B"), max_x_order = bad),
                 "`max_x_order` must be `Inf` or a whole number of 2 or more")
  for (bad in list(NULL, 1, NA, c(TRUE, TRUE), c("A", NA)))
    expect_error(fu_run(d, c("A", "B"), posthoc = bad), "`posthoc` must be")
  ## the good values pass
  for (ok in list(Inf, 2, 3, 10))
    expect_s3_class(fu_run(d, c("A", "B"), max_x_order = ok, posthoc = FALSE),
                    "ilm_aov_ez")
  expect_s3_class(fu_run(d, c("A", "B"), alpha = 0.2, posthoc = FALSE), "ilm_aov_ez")
})

test_that("a 2 x 2 x 2 term gives each factor within every combination of the other two", {
  d <- fu_between(c(2, 2, 2), n_per = 14, seed = 3,
                  f = function(d) 1.4 * fu_s(d$A) * fu_s(d$B) * fu_s(d$C))
  a <- fu_run(d, c("A", "B", "C"))
  expect_lt(a$anova$p_value[a$anova$effect == "A:B:C"], 0.05)
  ph <- a$posthoc[["A:B:C"]]
  expect_identical(names(ph), c("A within each B:C", "B within each A:C",
                                "C within each A:B"))
  ## three sets of four blocks, one comparison each
  expect_true(all(lengths(ph) == 4L))
  expect_true(all(vapply(unlist(ph, recursive = FALSE), nrow, 1L) == 1L))
  expect_identical(names(ph[[1]]),
                   c("B = L1, C = L1", "B = L2, C = L1", "B = L1, C = L2",
                     "B = L2, C = L2"))
  mu <- tapply(d$y, d[c("A", "B", "C")], mean)
  expect_equal(ph[["C within each A:B"]][["A = L2, B = L1"]]$estimate,
               unname(mu["L2", "L1", "L2"] - mu["L2", "L1", "L1"]),
               tolerance = 1e-8)
})

test_that("follow-ups agree with emmeans on a 2 x 2 and a 2 x 2 x 2 between design", {
  skip_if_not_installed("emmeans")
  ## Checked against emmeans: emmeans() and pairs(), the lm() they are given
  ## having the same pooled error as the companion model here, where each
  ## person is one row.
  cmp <- function(ours, theirs) {
    expect_equal(ours$estimate, theirs$estimate, tolerance = 1e-6)
    expect_equal(ours$se, theirs$SE, tolerance = 1e-3)
  }
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B), seed = 8)
  a <- fu_run(d, c("A", "B"))
  m <- stats::lm(y ~ A * B, d)
  e <- fu_pairs(emmeans::emmeans(m, ~ A | B))
  for (L in c("L1", "L2"))
    cmp(a$posthoc[["A:B"]][["A within each B"]][[paste0("B = ", L)]],
        e[e$B == L, ])
  e2 <- fu_pairs(emmeans::emmeans(m, ~ B | A))
  for (L in c("L1", "L2"))
    cmp(a$posthoc[["A:B"]][["B within each A"]][[paste0("A = ", L)]],
        e2[e2$A == L, ])

  d3 <- fu_between(c(2, 2, 2), n_per = 14, seed = 3,
                   f = function(d) 1.4 * fu_s(d$A) * fu_s(d$B) * fu_s(d$C))
  a3 <- fu_run(d3, c("A", "B", "C"))
  m3 <- stats::lm(y ~ A * B * C, d3)
  e3 <- fu_pairs(emmeans::emmeans(m3, ~ A | B * C))
  for (b in c("L1", "L2")) for (cc in c("L1", "L2"))
    cmp(a3$posthoc[["A:B:C"]][["A within each B:C"]][[
          paste0("B = ", b, ", C = ", cc)]],
        e3[e3$B == b & e3$C == cc, ])
})

test_that("follow-ups agree with emmeans on a 2 x 3 mixed design", {
  skip_if_not_installed("emmeans")
  skip_if_not_installed("lmerTest")
  set.seed(5); n <- 24
  d <- expand.grid(id = factor(seq_len(n)), T = factor(paste0("t", 1:3)))
  d$G <- factor(rep(c("g1", "g2"), each = n / 2))[as.integer(d$id)]
  u <- rnorm(n)
  d$y <- 5 + 0.8 * (d$T == "t2") + 1.8 * (d$T == "t3") * (d$G == "g2") +
    u[as.integer(d$id)] + rnorm(nrow(d))
  ## the pooled error is the mixed model's, which is what emmeans reports for
  ## the lmerTest fit below; the participants' own scores give another
  a <- fu_run(d, "G", within = "T", ws_error = "pooled")
  expect_lt(a$anova$p_value[a$anova$effect == "G:T"], 0.05)
  ph <- a$posthoc[["G:T"]]
  expect_identical(names(ph), c("G within each T", "T within each G"))
  ## Checked against emmeans (emmeans(), pairs()) on a lmerTest::lmer() fit
  ## of the same model, Satterthwaite's df
  m <- lmerTest::lmer(y ~ G * T + (1 | id), d)
  e <- fu_pairs(emmeans::emmeans(m, ~ G | T, lmer.df = "satterthwaite"))
  for (L in paste0("t", 1:3)) {
    o <- ph[["G within each T"]][[paste0("T = ", L)]]
    th <- e[e$T == L, ]
    expect_equal(o$estimate, th$estimate, tolerance = 1e-6)
    expect_equal(o$se, th$SE, tolerance = 1e-3)
  }
  e2 <- fu_pairs(emmeans::emmeans(m, ~ T | G, lmer.df = "satterthwaite"))
  for (L in c("g1", "g2")) {
    o <- ph[["T within each G"]][[paste0("G = ", L)]]
    th <- e2[e2$G == L, ]
    expect_identical(o$contrast, sub("^\\(|\\)$", "", th$contrast))
    expect_equal(o$estimate, th$estimate, tolerance = 1e-6)
    expect_equal(o$se, th$SE, tolerance = 1e-3)
  }
})

test_that("a significant term that a followed-up higher term contains is noted, not followed up", {
  d <- fu_between(c(2, 2, 2), n_per = 14, seed = 6,
                  f = function(d) 1.4 * fu_s(d$A) * fu_s(d$B) * fu_s(d$C) +
                    1.1 * fu_s(d$A) * fu_s(d$B))
  a <- fu_run(d, c("A", "B", "C"))
  p <- stats::setNames(a$anova$p_value, a$anova$effect)
  expect_lt(p[["A:B:C"]], 0.05); expect_lt(p[["A:B"]], 0.05)
  ## only the highest term is followed up, and the lower is named
  expect_identical(names(a$posthoc), "A:B:C")
  expect_match(a$notes, "A:B is significant too, but A:B:C, which contains it, is followed up",
               fixed = TRUE, all = FALSE)
  expect_match(a$notes, "Name it in `posthoc`", fixed = TRUE, all = FALSE)
  ## naming the lower term follows it up, alone
  b <- fu_run(d, c("A", "B", "C"), posthoc = "A:B")
  expect_identical(names(b$posthoc), "A:B")
  expect_no_match(b$notes, "is significant too", all = FALSE)
  ## both can be named
  expect_identical(names(fu_run(d, c("A", "B", "C"),
                                posthoc = c("A:B", "A:B:C"))$posthoc),
                   c("A:B", "A:B:C"))
})

test_that("a main effect and a significant interaction containing it: the interaction only", {
  d <- fu_between(c(2, 3), n_per = 20, seed = 2,
                  f = function(d) 1.0 * (d$B == "L3") +
                    1.4 * (d$A == "L2") * (d$B == "L3"))
  a <- fu_run(d, c("A", "B"))
  p <- stats::setNames(a$anova$p_value, a$anova$effect)
  expect_lt(p[["B"]], 0.05); expect_lt(p[["A:B"]], 0.05)
  expect_identical(names(a$posthoc), "A:B")
  expect_match(a$notes, "B is significant too, but A:B, which contains it, is followed up",
               fixed = TRUE, all = FALSE)
  ## the user who wants B names it, and gets its pairwise comparisons
  b <- fu_run(d, c("A", "B"), posthoc = "B")
  expect_identical(names(b$posthoc), "B")
  expect_s3_class(b$posthoc$B, "ilm_contrast")
  expect_identical(nrow(b$posthoc$B), 3L)
  ## without the interaction significant, the 3-level main effect alone is
  ## followed up, as before
  d0 <- fu_between(c(2, 3), n_per = 20, seed = 2,
                   f = function(d) 1.6 * (d$B == "L3"))
  a0 <- fu_run(d0, c("A", "B"))
  expect_identical(names(a0$posthoc), "B")
})

test_that("max_x_order caps what auto follows up, and the lower terms take its place", {
  d <- fu_between(c(2, 2, 2), n_per = 14, seed = 6,
                  f = function(d) 1.4 * fu_s(d$A) * fu_s(d$B) * fu_s(d$C) +
                    1.1 * fu_s(d$A) * fu_s(d$B))
  a <- fu_run(d, c("A", "B", "C"), max_x_order = 2)
  ## no three-way term; the two-way term it contains is followed up in its place
  expect_false("A:B:C" %in% names(a$posthoc))
  expect_true("A:B" %in% names(a$posthoc))
  expect_no_match(a$notes, "is significant too", all = FALSE)
  ## a three-way term named in posthoc is not capped
  b <- fu_run(d, c("A", "B", "C"), max_x_order = 2, posthoc = "A:B:C")
  expect_identical(names(b$posthoc), "A:B:C")
})

test_that("a four-way term is followed up in every direction", {
  d <- fu_between(c(2, 2, 2, 2), n_per = 8, seed = 9,
                  f = function(d) 1.6 * fu_s(d$A) * fu_s(d$B) * fu_s(d$C) *
                    fu_s(d$D))
  a <- fu_run(d, c("A", "B", "C", "D"))
  expect_lt(a$anova$p_value[a$anova$effect == "A:B:C:D"], 0.05)
  ph <- a$posthoc[["A:B:C:D"]]
  expect_length(ph, 4L)
  expect_true(all(lengths(ph) == 8L))
  expect_identical(names(ph)[1], "A within each B:C:D")
})

test_that("the adjustment is applied to each block alone, and is the one asked for", {
  d <- fu_between(c(3, 2), n_per = 24, seed = 12,
                  f = function(d) 1.0 * (d$A == "L3") * fu_s(d$B) +
                    0.7 * (d$A == "L2"))
  for (adj in c("holm", "bonferroni", "BH", "none")) {
    a <- fu_run(d, c("A", "B"), posthoc = c("A", "A:B"), adjust = adj)
    blocks <- c(list(a$posthoc$A),
                unlist(a$posthoc[["A:B"]], recursive = FALSE))
    for (b in blocks) {
      expect_equal(b$p_adj, stats::p.adjust(b$p_value, adj), tolerance = 1e-10,
                   info = adj)
      ## a block of one comparison has nothing to adjust
      expect_true(all(b$adjust == if (nrow(b) == 1L) "none" else adj),
                  info = adj)
    }
  }
  ## the default is the studentized maximum, which is Tukey's on pairs
  a <- fu_run(d, c("A", "B"), posthoc = "A")
  expect_true(all(a$posthoc$A$adjust == "max_t"))
  expect_identical(attr(a$posthoc$A, "interval"), "joint")
})

test_that("Holm rows carry Bonferroni intervals, BH rows unadjusted ones, each labelled", {
  d <- fu_between(c(4, 2), n_per = 20, seed = 13,
                  f = function(d) 0.9 * as.integer(d$A))
  a <- fu_run(d, c("A", "B"), posthoc = "A", adjust = "holm")
  h <- a$posthoc$A
  m <- nrow(h)
  expect_identical(m, 6L)
  crit <- stats::qt(1 - 0.05 / (2 * m), h$df)
  expect_equal(h$lower, h$estimate - crit * h$se, tolerance = 1e-10)
  expect_identical(attr(h, "interval"), "bonferroni")
  ## an interval that excludes 0 is always a Holm rejection
  expect_true(all((h$lower > 0 | h$upper < 0) <= (h$p_adj < 0.05)))
  expect_output(print(h), "intervals are Bonferroni's", fixed = TRUE)
  b <- fu_run(d, c("A", "B"), posthoc = "A", adjust = "BH")$posthoc$A
  crit1 <- stats::qt(0.975, b$df)
  expect_equal(b$lower, b$estimate - crit1 * b$se, tolerance = 1e-10)
  expect_identical(attr(b, "interval"), "unadjusted")
  expect_output(print(b), "intervals are NOT adjusted", ignore.case = TRUE)
  ## the page of help and the narration say what each rule is
  expect_match(a$notes, "Holm's method, and the intervals are Bonferroni's",
               fixed = TRUE, all = FALSE)
})

test_that("ilm_contrast() takes Holm and BH, by p.adjust within the call", {
  set.seed(3)
  d <- data.frame(g = factor(rep(letters[1:4], each = 30)))
  d$y <- 0.3 * as.integer(d$g) + rnorm(nrow(d))
  f <- suppressMessages(ilm_model(y ~ g, data = d, family = "gaussian",
                                  verbose = FALSE))
  em <- ilm_emmeans(f, "g")
  for (adj in c("holm", "BH")) {
    ct <- ilm_contrast(em, adjust = adj)
    expect_equal(ct$p_adj, stats::p.adjust(ct$p_value, adj), tolerance = 1e-12)
    expect_true(all(ct$adjust == adj))
  }
  ## what was there is unchanged: the studentized maximum is still the default
  expect_true(all(ilm_contrast(em)$adjust == "max_t"))
  expect_error(ilm_contrast(em, adjust = "sidak"), "should be one of")
})

test_that("a follow-up that cannot be made is a warning and a note naming the term and the error", {
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B))
  ## from the participants' scores, the default
  testthat::local_mocked_bindings(
    ilm_aov_score_contrasts = function(...) stop("the scores could not be formed"),
    .package = "illume")
  expect_warning(a <- fu_run(d, c("A", "B")),
                 "the follow-up for `A:B` failed")
  expect_warning(fu_run(d, c("A", "B")), "the scores could not be formed")
  ## the table is not affected, and the follow-up is absent, not empty
  expect_s3_class(a, "ilm_aov_ez")
  expect_false("A:B" %in% names(a$posthoc))
  note <- grep("follow-up for `A:B` failed", a$notes, value = TRUE)
  expect_length(note, 1L)
  expect_match(note, "the scores could not be formed", fixed = TRUE)
  out <- capture.output(print(a))
  expect_true(any(grepl("follow-up for `A:B` failed", out, fixed = TRUE)))
})

test_that("a follow-up from the mixed model that cannot be made is reported the same way", {
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B))
  testthat::local_mocked_bindings(
    ilm_emmeans = function(...) stop("the means could not be formed"),
    .package = "illume")
  expect_warning(a <- fu_run(d, c("A", "B"), ws_error = "pooled"),
                 "the means could not be formed")
  expect_false("A:B" %in% names(a$posthoc))
  expect_match(a$notes, "follow-up for `A:B` failed", fixed = TRUE, all = FALSE)
})

test_that("ilm_emmeans() and ilm_trends() take an ilm_aov_ez() result and agree with its follow-ups", {
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B), seed = 5)
  a <- fu_run(d, c("A", "B"))
  em <- ilm_emmeans(a, "A", at = list(B = factor("L2", levels = c("L1", "L2"))))
  expect_s3_class(em, "ilm_emm")
  same <- ilm_emmeans(a$fit, "A", at = list(B = factor("L2", levels = c("L1", "L2"))))
  expect_identical(as.data.frame(em), as.data.frame(same))
  ## and chained into ilm_contrast() it gives the follow-up's own numbers
  ct <- ilm_contrast(em)
  blk <- a$posthoc[["A:B"]][["A within each B"]][["B = L2"]]
  expect_equal(ct$estimate, blk$estimate, tolerance = 1e-12)
  ## the model's error comes from an optimiser and the follow-up's from the
  ## scores, so their standard errors agree to the optimiser's tolerance
  expect_equal(ct$se, blk$se, tolerance = 1e-6)
  ## a covariate gives ilm_trends() something to take a slope of
  set.seed(7); n <- 60
  dc <- data.frame(id = factor(seq_len(n)), g = factor(rep(c("c", "t"), n / 2)),
                   age = rnorm(n, 40, 8))
  dc$y <- 2 + 0.05 * dc$age + 0.08 * dc$age * (dc$g == "t") + rnorm(n)
  ac <- suppressMessages(ilm_aov_ez("id", "y", dc, between = "g",
                                    covariate = "age", verbose = FALSE))
  expect_equal(as.data.frame(ilm_trends(ac, "g", var = "age")),
               as.data.frame(ilm_trends(ac$fit, "g", var = "age")))
  ## a result with no companion model says why
  none <- structure(list(fit = NULL), class = "ilm_aov_ez")
  expect_error(ilm_emmeans(none, "A"), "no companion model")
  expect_error(ilm_trends(none, "g", var = "age"), "no companion model")
})

test_that("summary() shows what print() shows and more, and the notes print one line each", {
  d <- fu_between(f = function(d) 1.2 * fu_s(d$A) * fu_s(d$B), seed = 5)
  a <- fu_run(d, c("A", "B"))
  p <- capture.output(print(a))
  s <- capture.output(print(summary(a)))
  ## partial eta squared is in summary(), beside ges, and not in print()
  expect_true(any(grepl("pes", s, fixed = TRUE)))
  expect_true(any(grepl("ges", s, fixed = TRUE)))
  expect_false(any(grepl("pes", p, fixed = TRUE)))
  ## the correction column of the sphericity story is there even if none applied
  expect_true(any(grepl("corr", s, fixed = TRUE)))
  ## everything print() shows is in summary()
  expect_true(all(p[nzchar(p)][1:3] %in% s))
  ## a note wraps onto lines of its own
  i <- grep("^Notes:", p)
  nl <- p[(i + 1L):length(p)]
  expect_gt(length(nl), 2L)
  expect_true(all(nchar(nl) <= 78L))
  expect_true(all(startsWith(nl[-1L][!startsWith(nl[-1L], "  * ")], "    ")))
})
