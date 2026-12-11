## ---------------------------------------------------------------------------
## Follow-ups for the terms of an ilm_aov_ez() table: which terms get one, the
## comparisons each term gets, and what is said when one cannot be made.
##
## The comparisons come from the companion mixed model, through
## ilm_emmeans() and ilm_contrast(). See ilm_aov_ez.R for the entry point and
## ilm_aov_internals.R for the classical table.
##
## Words used below. A *block* is one combination of the levels of the
## factors held still. A factor is *ordered* when R marks it so and
## `ordinal_contrasts = "poly"`; its follow-ups are then trends (orthogonal
## polynomial contrasts of its means across its levels) and not pairwise
## comparisons.
## ---------------------------------------------------------------------------

#' Check the arguments that steer the follow-ups
#'
#' Called before anything is computed, like the rest of the specification.
#'
#' @param posthoc,alpha,max_x_order,poly_max As in [ilm_aov_ez()].
#' @keywords internal
#' @noRd
ilm_aov_check_args <- function(posthoc, alpha, max_x_order, poly_max) {
  if (!(is.numeric(alpha) && length(alpha) == 1L && !is.na(alpha) &&
        alpha > 0 && alpha < 1))
    stop("`alpha` must be a single number between 0 and 1, not ",
         paste(deparse(alpha), collapse = ""), call. = FALSE)
  if (!(is.numeric(max_x_order) && length(max_x_order) == 1L &&
        !is.na(max_x_order) &&
        ((is.infinite(max_x_order) && max_x_order > 0) ||
         (max_x_order == floor(max_x_order) && max_x_order >= 2))))
    stop("`max_x_order` must be `Inf` or a whole number of 2 or more, not ",
         paste(deparse(max_x_order), collapse = ""), call. = FALSE)
  if (!(isFALSE(posthoc) || (is.character(posthoc) && !anyNA(posthoc))))
    stop("`posthoc` must be \"auto\", FALSE, or the names of terms, not ",
         paste(deparse(posthoc), collapse = ""), call. = FALSE)
  ilm_check_poly_max(poly_max)
  invisible(NULL)
}

## A term's factors in a fixed order, so "time:grp" and "grp:time" are one term
#' @keywords internal
#' @noRd
ilm_aov_term_key <- function(e)
  vapply(strsplit(e, ":", fixed = TRUE),
         function(p) paste(sort(p), collapse = ":"), "")

## The terms a user named, matched to the table's effects whatever the order of
## the factors, and refused with the list of terms when one is not a term.
#' @keywords internal
#' @noRd
ilm_aov_named_terms <- function(named, effects) {
  named <- trimws(named)
  hit <- match(ilm_aov_term_key(named), ilm_aov_term_key(effects))
  if (anyNA(hit))
    stop("`posthoc` names ", paste0("`", named[is.na(hit)], "`", collapse = ", "),
         ", which ", if (sum(is.na(hit)) == 1L) "is not a term" else
         "are not terms", " of this design. Its terms are: ",
         paste(effects, collapse = ", "), ".", call. = FALSE)
  unique(effects[hit])
}

#' Which terms get a follow-up
#'
#' `"auto"` follows up every term whose p-value is below `alpha`, up to
#' `max_x_order` factors, with three exceptions:
#'
#' * a main effect of a two-level factor, whose F test is the comparison;
#' * a term that contains no factor, a covariate's own effect;
#' * a term that a significant, followed-up term of more factors contains: the
#'   higher one is followed up and the lower is noted. A term with a covariate
#'   in it is a slope question of its own and neither drops nor is dropped.
#'
#' A term named by the user runs whatever its p-value and order.
#'
#' @param tab The ANOVA table.
#' @param posthoc `"auto"`, `FALSE` or term names.
#' @param alpha,max_x_order As in [ilm_aov_ez()].
#' @param covariate Covariate names.
#' @param nlev Number of levels of each factor, named.
#' @return A list: `run`, the table's effect labels to follow up in table
#'   order, and `notes`.
#' @keywords internal
#' @noRd
ilm_aov_select <- function(tab, posthoc, alpha, max_x_order, covariate, nlev) {
  none <- list(run = character(0), notes = character(0))
  if (isFALSE(posthoc) || !length(posthoc)) return(none)
  if (!identical(posthoc, "auto"))
    return(list(run = ilm_aov_named_terms(posthoc, tab$effect),
                notes = character(0)))
  parts <- strsplit(tab$effect, ":", fixed = TRUE)
  has_cov <- vapply(parts, function(p) any(p %in% covariate), TRUE)
  nfac <- vapply(parts, function(p) sum(!p %in% covariate), 1L)
  ## a two-level factor's omnibus test IS the comparison, and repeating it
  ## adds nothing; an interaction always has something to take apart, however
  ## few levels its factors have
  something <- vapply(seq_along(parts), function(i)
    has_cov[i] || nfac[i] >= 2L ||
      isTRUE(any(nlev[parts[[i]]] >= 3, na.rm = TRUE)), TRUE)
  ok <- !is.na(tab$p_value) & tab$p_value < alpha & nfac >= 1L &
    lengths(parts) <= max_x_order & something
  cand <- which(ok & !has_cov)
  drop <- integer(0); notes <- character(0)
  for (i in cand) {
    over <- cand[vapply(cand, function(j)
      length(parts[[j]]) > length(parts[[i]]) &&
        all(parts[[i]] %in% parts[[j]]), TRUE)]
    if (length(over)) {
      drop <- c(drop, i)
      ## (Draft wording, for Craig.)
      notes <- c(notes, paste0(
        tab$effect[i], " is significant too, but ",
        paste(tab$effect[over], collapse = " and "),
        if (length(over) == 1L) ", which contains it, is" else
          ", which contain it, are",
        " followed up, so ", tab$effect[i], " is not followed up on its own. ",
        "Name it in `posthoc` to follow it up."))
    }
  }
  list(run = tab$effect[setdiff(which(ok), drop)], notes = notes)
}

## The levels of one of the design's factors
#' @keywords internal
#' @noRd
ilm_aov_levels <- function(m, v) {
  z <- if (v %in% names(m$bdat)) m$bdat[[v]] else m$idata[[v]]
  levels(droplevels(factor(z)))
}

## ---- trends ----------------------------------------------------------------

## What the r-th trend is called
#' @keywords internal
#' @noRd
ilm_aov_trend_word <- function(r)
  vapply(r, function(i) if (i <= 3L) c("linear", "quadratic", "cubic")[i] else
    paste("order", i), "")

## The trends of one ordered factor's levels: one row per order up to
## `poly_max`, the linear row as the change per step
#' @keywords internal
#' @noRd
ilm_aov_trend_weights <- function(k, poly_max)
  ilm_contrast_matrix(as.character(seq_len(k)), "poly", NULL, poly_max,
                      "per_step")

#' Compute a set of blocks
#'
#' `make(held)` returns an `ilm_contrast`, or a named list of them, for the
#' block that holds the factors in `others` at the levels `held` (a named
#' character vector). Each result is stored under the block's label, with the
#' list's own name added after a comma. A block that fails is recorded by
#' `try1` and left out.
#'
#' @param others Names of the factors held still; none gives one block, "overall".
#' @param lev_of Function giving a factor's levels.
#' @param make Function of the block's `held`.
#' @param try1 Records a failure instead of stopping.
#' @param term,what The term's label and the comparison's name, for the record.
#' @return A named list of `ilm_contrast` results.
#' @keywords internal
#' @noRd
ilm_aov_blocks <- function(others, lev_of, make, try1, term, what) {
  ## each block's print leaves what its adjustment and scale mean to the set's
  take <- function(blocks, lab, r) {
    if (is.null(r)) return(blocks)
    if (inherits(r, "ilm_contrast")) {
      attr(r, "terse") <- TRUE
      blocks[[lab]] <- r
      return(blocks)
    }
    for (nm in names(r)) {
      attr(r[[nm]], "terse") <- TRUE
      blocks[[if (is.null(lab)) nm else paste(lab, nm, sep = ", ")]] <- r[[nm]]
    }
    blocks
  }
  blocks <- list()
  if (!length(others)) {
    r <- try1(term, what, make(NULL))
    return(take(blocks, if (inherits(r, "ilm_contrast")) "overall" else NULL, r))
  }
  grid <- expand.grid(stats::setNames(lapply(others, lev_of), others),
                      stringsAsFactors = FALSE)
  for (i in seq_len(nrow(grid))) {
    held <- stats::setNames(vapply(others, function(v)
      as.character(grid[[v]][i]), ""), others)
    lab <- paste0(others, " = ", held, collapse = ", ")
    blocks <- take(blocks, lab, try1(term, paste0(what, ", ", lab), make(held)))
  }
  blocks
}

## The comparisons of a factor's levels two at a time, as contrasts: the
## second level of a pair minus the first, with the factors in `held_W` held
#' @keywords internal
#' @noRd
ilm_aov_pairs_W <- function(f, lev, held_W) {
  pr <- utils::combn(length(lev), 2L)
  list(Ws = lapply(seq_len(ncol(pr)), function(p) {
         w <- numeric(length(lev)); w[pr[1L, p]] <- -1; w[pr[2L, p]] <- 1
         c(stats::setNames(list(w), f), held_W)
       }),
       labels = paste(lev[pr[2L, ]], "-", lev[pr[1L, ]]))
}

## One factor compared across its levels: pairwise, or by its trends, with the
## factors in `held_W` held still
#' @keywords internal
#' @noRd
ilm_aov_focal <- function(ev, f, lev, is_ord, poly_max, held_W) {
  if (!is_ord) {
    p <- ilm_aov_pairs_W(f, lev, held_W)
    return(ev(p$Ws, p$labels, "pair"))
  }
  tr <- ilm_aov_trend_weights(length(lev), poly_max)
  ct <- ev(lapply(seq_len(nrow(tr)), function(r)
             c(stats::setNames(list(tr[r, ]), f), held_W)),
           ilm_aov_trend_word(seq_len(nrow(tr))), "trend")
  attr(ct, "trend_scale") <- "per_step"
  k <- length(lev)
  if (k - 1L > nrow(tr)) {
    attr(ct, "poly_omitted") <- k - 1L - nrow(tr)
    attr(ct, "poly_levels") <- k
  }
  ct
}

#' Follow-ups for the terms that earned them
#'
#' An omnibus F says the means are not all equal and nothing about which
#' differ, so the comparison is where the finding is.
#'
#' @param fit The companion mixed model, or `NULL`.
#' @param sel The terms to follow up, from [ilm_aov_select()].
#' @param m The marshalled data.
#' @param between,within,covariate Names.
#' @param adjust,poly_max,ordinal_contrasts As in [ilm_aov_ez()].
#' @param scores Take each comparison's error from the participants' own
#'   scores, not from the companion model.
#' @return A list: `out`, a named list with one entry per term, `failed`, one
#'   entry per comparison that could not be made, with its term, where it
#'   was, and the error, and `notes`, what to say about the trends.
#' @keywords internal
#' @noRd
ilm_aov_posthoc <- function(fit, sel, m, between, within, covariate, adjust,
                            poly_max = 2, ordinal_contrasts = "poly",
                            scores = FALSE) {
  out <- list(); failed <- list(); notes <- character(0)
  if ((is.null(fit) && !scores) || !length(sel$run))
    return(list(out = out, failed = failed, notes = notes))
  facs <- c(between, within)
  lev_of <- function(v) ilm_aov_levels(m, v)
  ord <- if (identical(ordinal_contrasts, "poly"))
    names(m$ordered)[m$ordered] else character(0)
  try1 <- function(term, where, expr)
    tryCatch(expr, error = function(err) {
      failed[[length(failed) + 1L]] <<- list(term = term, where = where,
                                             msg = conditionMessage(err))
      NULL
    })
  ## the comparisons are made by one of two ends: the cells' means from the
  ## companion model, with its pooled error, or the participants' own scores
  em_all <- NULL
  ev <- function(Ws, labels, kind) {
    if (scores)
      return(ilm_aov_score_contrasts(m, between, within, Ws, labels, adjust, kind))
    if (is.null(em_all)) em_all <<- ilm_emmeans(fit, facs)
    ilm_aov_eval_model(em_all, lev_of, facs, Ws, labels, adjust, kind)
  }
  for (e in sel$run) {
    parts <- strsplit(e, ":", fixed = TRUE)[[1]]
    cv <- parts[parts %in% covariate]
    fp <- parts[parts %in% facs]

    ## ---- a factor by covariate interaction: whose slope, and is it zero? ---
    if (length(cv) == 1L && length(fp) >= 1L && !is.null(fit)) {
      r <- try1(e, "the slopes", {
        tr <- ilm_trends(fit, fp, var = cv)
        list(trends = tr,
             contrasts = ilm_contrast(tr, adjust = ilm_aov_adj(adjust, "pair")))
      })
      if (!is.null(r)) { out[[e]] <- r; next }
    }
    if (!length(fp)) next

    if (length(fp) == 1L) {
      ## ---- a main effect: its trends if ordered, else its pairs ------------
      lev <- lev_of(fp)
      r <- if (fp %in% ord && length(lev) >= 3L)
        try1(e, "the trends", ilm_aov_focal(ev, fp, lev, TRUE, poly_max, list()))
      else
        try1(e, "the pairwise comparisons",
             ilm_aov_focal(ev, fp, lev, FALSE, poly_max, list()))
    } else {
      ## ---- an interaction of factors: simple effects, not every cell pair --
      ## Comparing all nine cells of a 3x3 gives thirty-six differences, most
      ## of which cross both factors at once and answer nothing anybody asked.
      ## What takes an interaction apart is the simple effect: hold the other
      ## factors at one combination of levels, compare the levels of one, and
      ## do that for each factor in turn.
      r <- ilm_aov_simple(ev, fp, lev_of, within, ord, poly_max, try1, e)
    }
    if (!is.null(r)) out[[e]] <- r
  }

  ## what to say about the trends that were computed
  ## (a term with a covariate in it holds slopes in a plain list: no trends)
  trended <- names(out)[vapply(out, function(z)
    !identical(class(z), "list"), TRUE)]
  used <- intersect(unique(unlist(lapply(trended, function(e)
    strsplit(e, ":", fixed = TRUE)[[1]]))), ord)
  used <- used[vapply(used, function(f) length(lev_of(f)) >= 2L, TRUE)]
  if (length(used)) {
    ## (Draft wording, for Craig.)
    notes <- c(notes, paste(
      "Trends: the linear trend is the change per step between equally spaced",
      "levels, and the higher orders are on the orthonormal scale, which has",
      "no natural unit. The levels of an ordered factor are taken as equally",
      "spaced."))
    for (f in used) {
      k <- length(lev_of(f))
      if (k - 1L > poly_max)
        notes <- c(notes, paste0(
          "`", f, "` has ", k, " levels, so ", k - 1L, " trends; poly_max = ",
          poly_max, " estimated the ",
          paste(ilm_aov_trend_word(seq_len(poly_max)), collapse = " and "),
          " only. poly_max = Inf estimates them all."))
      if (isTRUE(m$custom_contrasts[[f]]))
        notes <- c(notes, paste0(
          "`", f, "` carries contrasts of its own. Follow-ups use polynomial ",
          "trends whatever contrasts a factor carries; for others use ",
          "ilm_emmeans() and ilm_contrast()."))
    }
  }
  list(out = out, failed = failed, notes = notes)
}

#' Simple effects: what an interaction is made of
#'
#' Each factor of the term in turn is the focal one. The others are held at
#' each combination of their levels, which is a block, and the focal factor's
#' levels are compared within it: pairwise if it is unordered, by its trends if
#' it is ordered. Every block is a family of its own for the adjustment:
#' holding `b` at one level and comparing the levels of `a` is one family, and
#' the next level of `b` is another. It is worth having in every direction,
#' because "the arms differ at week 6" and "the drug arm changes over time" are
#' different findings and a study can have either without the other. A
#' three-way term gives each factor within every combination of the other two,
#' and so on.
#'
#' An ordered factor with an unordered one gives two sets more: the unordered
#' factor's pairwise differences in each of the ordered factor's trends (does
#' the trend differ between groups?), and, for two ordered factors, the
#' trend-by-trend products. All are stored. What is shown by default is
#' decided by whether the ordered factor is within or between subjects: a
#' within-subject factor's own trends and the differences between groups in
#' them; a between-subject factor's own trends and the unordered factor's
#' comparisons at each of its levels. For a term of more factors the rule is
#' applied to each pair of (ordered, unordered) factors in it, and a set is
#' shown unless every pair it involves hides it. The products are shown on
#' request only.
#'
#' @param ev Function of the contrasts, their labels and their kind that
#'   evaluates them: see [ilm_aov_posthoc()].
#' @param fp The term's factor names (two or more).
#' @param lev_of Function giving a factor's levels.
#' @param within Names of the within-subject factors.
#' @param ord The factors followed up by trends.
#' @param poly_max The highest trend order.
#' @param try1 Records a comparison that fails instead of stopping.
#' @param term The term's label, for that record.
#' @return A list with one entry per set, each a named list of
#'   [ilm_contrast()] results, one per block, of class `"ilm_simple_effects"`;
#'   `NULL` when nothing could be made.
#' @keywords internal
#' @noRd
ilm_aov_simple <- function(ev, fp, lev_of, within, ord, poly_max, try1, term) {
  ord <- intersect(fp, ord)
  unord <- setdiff(fp, ord)
  res <- list()
  entry <- function(blocks, set, shown)
    structure(blocks, set = set, default = shown)

  ## ---- each factor within every combination of the others -------------------
  ## An unordered factor's set is shown unless every ordered factor in the term
  ## is within subjects (the trend differences stand in for it then).
  unord_shown <- !length(ord) || any(!ord %in% within)
  for (f in fp) {
    lf <- lev_of(f)
    if (length(lf) < 2L) next
    others <- setdiff(fp, f)
    is_ord <- f %in% ord
    make <- function(held)
      ilm_aov_focal(ev, f, lf, is_ord, poly_max, ilm_aov_held_W(held, lev_of))
    blocks <- ilm_aov_blocks(others, lev_of, make, try1, term,
                             paste(f, if (is_ord) "trends" else "pairs"))
    if (length(blocks))
      res[[paste0(f, if (is_ord) " trends" else "", " within each ",
                  paste(others, collapse = ":"))]] <-
        entry(blocks, "focal", is_ord || unord_shown)
  }

  ## ---- an ordered factor's trends, differenced across an unordered one ------
  for (f in ord) for (g in unord) {
    lf <- lev_of(f); lg <- lev_of(g)
    if (length(lf) < 2L || length(lg) < 2L) next
    rest <- setdiff(fp, c(f, g))
    tr <- ilm_aov_trend_weights(length(lf), poly_max)
    pr <- utils::combn(length(lg), 2L)
    ## with two levels of each and nothing else held, this is the interaction
    only_interaction <- length(lf) == 2L && length(lg) == 2L && !length(rest)
    make <- function(held) {
      hw <- ilm_aov_held_W(held, lev_of)
      lapply(stats::setNames(seq_len(nrow(tr)),
                             ilm_aov_trend_word(seq_len(nrow(tr)))),
             function(r) {
        Ws <- lapply(seq_len(ncol(pr)), function(p) {
          wg <- numeric(length(lg)); wg[pr[1L, p]] <- -1; wg[pr[2L, p]] <- 1
          c(stats::setNames(list(tr[r, ]), f), stats::setNames(list(wg), g), hw)
        })
        ct <- ev(Ws, paste(lg[pr[2L, ]], "-", lg[pr[1L, ]]), "trend")
        if (only_interaction) attr(ct, "interaction") <- TRUE
        ct
      })
    }
    blocks <- ilm_aov_blocks(rest, lev_of, make, try1, term,
                             paste(g, "differences in the", f, "trends"))
    if (length(blocks))
      res[[paste0(g, " differences in the ", f, " trends",
                  if (length(rest)) paste0(" within each ",
                                           paste(rest, collapse = ":")) else "")]] <-
        entry(blocks, "difference", f %in% within)
  }

  ## ---- two ordered factors: trend by trend ---------------------------------
  if (length(ord) >= 2L) for (pair in utils::combn(ord, 2L, simplify = FALSE)) {
    f1 <- pair[1L]; f2 <- pair[2L]
    l1 <- lev_of(f1); l2 <- lev_of(f2)
    if (length(l1) < 2L || length(l2) < 2L) next
    rest <- setdiff(fp, pair)
    t1 <- ilm_aov_trend_weights(length(l1), poly_max)
    t2 <- ilm_aov_trend_weights(length(l2), poly_max)
    make <- function(held) {
      hw <- ilm_aov_held_W(held, lev_of)
      ij <- expand.grid(r1 = seq_len(nrow(t1)), r2 = seq_len(nrow(t2)))
      Ws <- lapply(seq_len(nrow(ij)), function(p)
        c(stats::setNames(list(t1[ij$r1[p], ]), f1),
          stats::setNames(list(t2[ij$r2[p], ]), f2), hw))
      ev(Ws, paste(ilm_aov_trend_word(ij$r1), "x", ilm_aov_trend_word(ij$r2)),
         "trend")
    }
    blocks <- ilm_aov_blocks(rest, lev_of, make, try1, term,
                             paste(f1, "x", f2, "trends"))
    if (length(blocks))
      res[[paste0(f1, " x ", f2, " trends",
                  if (length(rest)) paste0(" within each ",
                                           paste(rest, collapse = ":")) else "")]] <-
        entry(blocks, "product", FALSE)
  }
  if (length(res)) structure(res, class = "ilm_simple_effects") else NULL
}

#' @export
print.ilm_simple_effects <- function(x, sets = c("default", "all"), ...) {
  sets <- match.arg(sets)
  hidden <- 0L
  for (dir in names(x)) {
    if (sets == "default" && identical(attr(x[[dir]], "default"), FALSE)) {
      hidden <- hidden + 1L
      next
    }
    cat("  ~ ", dir, " ~\n", sep = "")
    for (at in names(x[[dir]])) {
      cat("    [", at, "]\n", sep = "")
      print(x[[dir]][[at]])
      cat("\n")
    }
    ## what the adjustment and the scale mean, once for the set
    for (s in unique(unlist(lapply(x[[dir]], ilm_contrast_notes, brief = TRUE))))
      cat(s, "\n\n", sep = "")
  }
  ## (Draft wording, for Craig.)
  if (hidden)
    cat("  ", hidden, if (hidden == 1L) " more set is" else " more sets are",
        " stored and not shown; `sets = \"all\"` shows ",
        if (hidden == 1L) "it" else "them", ".\n", sep = "")
  invisible(x)
}

## What the follow-ups' p-values were adjusted by, in a sentence for the notes.
## (Draft wording, for Craig.)
#' @keywords internal
#' @noRd
ilm_aov_adjust_words <- function(adjust, scores = FALSE) {
  switch(adjust,
    default = if (scores)
      paste("Within each block of comparisons, pairwise comparisons between",
            "participants share one error and are adjusted by the single-step",
            "studentized maximum, which is Tukey's method; comparisons within",
            "participants, trends, and the differences and products of trends",
            "each have an error of their own and are adjusted by Holm's",
            "method, with Bonferroni intervals. A block of one comparison is",
            "not adjusted.")
    else
      paste("Within each block of comparisons the p-values and intervals are",
            "adjusted by the single-step studentized maximum, which is",
            "Tukey's method on pairwise comparisons; trends, and the",
            "differences and products of trends, are adjusted by Holm's",
            "method, with Bonferroni intervals; a block of one comparison is",
            "not adjusted."),
    holm = paste("Within each block of comparisons the p-values are adjusted",
                 "by Holm's method, and the intervals are Bonferroni's."),
    bonferroni = paste("Within each block of comparisons the p-values and",
                       "intervals are adjusted by Bonferroni's method."),
    BH = paste("Within each block of comparisons the p-values are adjusted",
               "to control the false discovery rate (Benjamini and",
               "Hochberg); the intervals are not adjusted."),
    none = "The follow-up p-values and intervals are not adjusted.")
}

## Where the follow-ups' error came from, in a sentence for the notes.
## (Draft wording, for Craig.)
#' @keywords internal
#' @noRd
ilm_aov_error_words <- function(scores, why = NULL) {
  if (scores)
    paste("Each comparison's error comes from the participants' own scores",
          "for it, with their variance pooled across the between-participants",
          "groups, on N - g df; it assumes nothing about the covariance of",
          "the within-participants cells. ws_error = \"pooled\" uses the",
          "mixed model's single pooled error instead.")
  else
    paste0("These come from the mixed model, so they use all the data and a ",
           "single pooled error; they are not the classical stratum-specific ",
           "error terms.", if (!is.null(why)) paste0(" ", why))
}

#' The trends of an ordered factor, within each block of `specs`
#'
#' What [ilm_trends()] gives for an ordered `var`: one table of trends for each
#' trend order, each an `ilm_emm` with a row for every combination of the
#' levels of `specs`, so that [ilm_contrast()] on one of them compares the
#' groups in that trend. A trend is the contrast of `var`'s marginal means
#' across its levels, in the scale the follow-ups of [ilm_aov_ez()] use: the
#' linear trend as the change per step, higher orders orthonormal. Each row is
#' a linear combination of the model's coefficients, so its standard error,
#' df and p-value are the model's, as for the slopes of [ilm_trends()].
#'
#' @param object A fitted [ilm_model()].
#' @param specs Names of factors the trends are taken within.
#' @param var The ordered factor.
#' @param at,weights,level,df As in [ilm_emmeans()].
#' @param poly_max The highest trend order.
#' @param mf The model frame.
#' @return A named list of class `"ilm_trend_list"`, `linear`, `quadratic`, ...
#'   up to `poly_max` (and k - 1 for k levels), each an `ilm_emm`.
#' @keywords internal
#' @noRd
ilm_trends_ordered <- function(object, specs, var, at, weights, level, df,
                               poly_max, mf) {
  ilm_check_poly_max(poly_max)
  miss <- setdiff(specs, names(mf))
  if (length(miss))
    stop("variable(s) not in the model: ", paste(miss, collapse = ", "),
         call. = FALSE)
  if (var %in% specs)
    stop("`var` (", var, ") is also in `specs`. Its trends are computed ",
         "WITHIN the levels of `specs`.", call. = FALSE)
  num <- specs[!vapply(specs, function(v) is.factor(mf[[v]]) ||
                         is.character(mf[[v]]), TRUE)]
  if (length(num))
    stop("`specs` must be factors for the trends of an ordered factor, and ",
         paste0("`", num, "`", collapse = ", "), " is not", call. = FALSE)
  if (is.null(object$family) || identical(object$family$name, "multinomial") ||
      isTRUE(object$ordinal))
    stop("the trends of an ordered factor are for a model with one linear ",
         "predictor; this fit has more than one", call. = FALSE)
  lev_of <- function(v) levels(droplevels(factor(mf[[v]])))
  lv <- lev_of(var); k <- length(lv)
  if (k < 2L)
    stop("`var` (", var, ") has fewer than two levels, so it has no trend",
         call. = FALSE)
  ## the marginal means of `var` in every combination of the levels of `specs`
  em <- ilm_emmeans(object, c(var, specs), at = at, weights = weights,
                    level = level, df = df)
  d <- as.data.frame(em); L <- attr(em, "L")
  key <- if (length(specs))
    do.call(paste, c(unname(as.list(d[specs])), sep = "\r")) else
      rep("", nrow(d))
  blocks <- unique(key)
  vi <- match(as.character(d[[var]]), lv)
  b <- stats::coef(object)
  V <- suppressWarnings(as.matrix(stats::vcov(object)))
  tr <- ilm_aov_trend_weights(k, poly_max)
  spec_df <- if (length(specs)) d[match(blocks, key), specs, drop = FALSE] else
    data.frame(.all = "", stringsAsFactors = FALSE)
  q <- 1 - (1 - level) / 2
  one <- function(r) {
    ## a trend of the means is a combination of the means' rows
    Ln <- t(vapply(blocks, function(bk) {
      idx <- which(key == bk)
      colSums(tr[r, vi[idx]] * L[idx, , drop = FALSE])
    }, numeric(ncol(L))))
    est <- as.numeric(Ln %*% b)
    Vem <- Ln %*% V %*% t(Ln)
    ddf <- ilm_trend_df(object, Ln, df, what = "trend")
    ## Kenward-Roger's t is the estimate over its ADJUSTED standard error
    if (!is.null(attr(ddf, "V"))) Vem <- Ln %*% attr(ddf, "V") %*% t(Ln)
    se <- sqrt(pmax(diag(Vem), 0))
    stat <- est / se
    crit <- stats::qt(q, as.numeric(ddf))
    out <- spec_df
    rownames(out) <- NULL
    out$estimate <- est; out$se <- se; out$df <- as.numeric(ddf)
    out$statistic <- stat
    out$p.value <- 2 * stats::pt(-abs(stat), as.numeric(ddf))
    out$lower <- est - crit * se; out$upper <- est + crit * se
    structure(out, class = c("ilm_trend_emm", "ilm_emm", "data.frame"),
              L = Ln, V = Vem, specs = specs, weights = weights, type = "link",
              level = level, family = "gaussian", object = object, var = var,
              trend = ilm_aov_trend_word(r), df_method = attr(ddf, "method"),
              df_fallback = attr(ddf, "fallback"))
  }
  res <- stats::setNames(lapply(seq_len(nrow(tr)), one),
                         ilm_aov_trend_word(seq_len(nrow(tr))))
  structure(res, class = "ilm_trend_list", var = var, specs = specs,
            levels = k, omitted = max(0L, k - 1L - nrow(tr)))
}

#' @export
print.ilm_trend_emm <- function(x, digits = 4, ...) {
  v <- attr(x, "var"); sp <- attr(x, "specs")
  cat("Estimated marginal ", attr(x, "trend"), " trend of `", v, "`", sep = "")
  if (length(sp)) cat(" within ", paste(sp, collapse = " x "), sep = "")
  cat("\n")
  cat(ilm_wrap(paste0("averaged with ", attr(x, "weights"), " weights; ",
                      ilm_df_words(attr(x, "df_method"), attr(x, "df_fallback"),
                                   what = "trend")),
               indent = "  "), "\n", sep = "")
  d <- as.data.frame(x)
  num <- vapply(d, is.numeric, TRUE)
  d[num] <- lapply(d[num], function(z) round(z, digits))
  print(d, row.names = FALSE)
  ## (Draft wording, for Craig.)
  cat("\n  p-values above test each trend against ZERO. To test whether the\n",
      "  groups DIFFER in this trend, pass it to ilm_contrast().\n", sep = "")
  invisible(x)
}

#' @export
print.ilm_trend_list <- function(x, ...) {
  for (nm in names(x)) {
    print(x[[nm]])
    cat("\n")
  }
  ## (Draft wording, for Craig.) The scale, once for the list.
  cat("  The linear trend is the change per step between equally spaced levels;\n",
      "  higher orders are on the orthonormal scale, which has no natural unit.\n",
      "  The levels are taken as equally spaced.\n", sep = "")
  if (attr(x, "omitted") > 0L)
    cat("  The factor has ", attr(x, "levels"), " levels, so ",
        attr(x, "levels") - 1L, " trends; the highest ", attr(x, "omitted"),
        " were not estimated (poly_max). poly_max = Inf estimates them all.\n",
        sep = "")
  invisible(x)
}

## The companion model of an ilm_aov_ez() result, for the functions that take
## a model, so that the two can be chained.
#' @keywords internal
#' @noRd
ilm_aov_as_fit <- function(object, what) {
  if (!inherits(object, "ilm_aov_ez")) return(object)
  if (is.null(object$fit))
    stop("this ilm_aov_ez() result has no companion model to take ", what,
         " from, because the model did not fit; see its `$notes`",
         call. = FALSE)
  object$fit
}
