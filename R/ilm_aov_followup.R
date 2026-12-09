## ---------------------------------------------------------------------------
## Follow-ups for the terms of an ilm_aov_ez() table: which terms get one, the
## comparisons each term gets, and what is said when one cannot be made.
##
## The comparisons come from the companion mixed model, through
## ilm_emmeans() and ilm_contrast(). See ilm_aov_ez.R for the entry point and
## ilm_aov_internals.R for the classical table.
## ---------------------------------------------------------------------------

#' Check the arguments that steer the follow-ups
#'
#' Called before anything is computed, like the rest of the specification.
#'
#' @param posthoc,alpha,max_x_order As in [ilm_aov_ez()].
#' @keywords internal
#' @noRd
ilm_aov_check_args <- function(posthoc, alpha, max_x_order) {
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

#' Follow-ups for the terms that earned them
#'
#' An omnibus F says the means are not all equal and nothing about which
#' differ, so the comparison is where the finding is.
#'
#' @param fit The companion mixed model, or `NULL`.
#' @param sel The terms to follow up, from [ilm_aov_select()].
#' @param m The marshalled data.
#' @param between,within,covariate Names.
#' @param adjust As in [ilm_aov_ez()].
#' @return A list: `out`, a named list with one entry per term, and `failed`,
#'   one entry per comparison that could not be made, with its term, where it
#'   was, and the error.
#' @keywords internal
#' @noRd
ilm_aov_posthoc <- function(fit, sel, m, between, within, covariate, adjust) {
  out <- list(); failed <- list()
  if (is.null(fit) || !length(sel$run)) return(list(out = out, failed = failed))
  facs <- c(between, within)
  adj <- if (identical(adjust, "default")) "max_t" else adjust
  try1 <- function(term, where, expr)
    tryCatch(expr, error = function(err) {
      failed[[length(failed) + 1L]] <<- list(term = term, where = where,
                                             msg = conditionMessage(err))
      NULL
    })
  for (e in sel$run) {
    parts <- strsplit(e, ":", fixed = TRUE)[[1]]
    cv <- parts[parts %in% covariate]
    fp <- parts[parts %in% facs]

    ## ---- a factor by covariate interaction: whose slope, and is it zero? ---
    if (length(cv) == 1L && length(fp) >= 1L) {
      r <- try1(e, "the slopes", {
        tr <- ilm_trends(fit, fp, var = cv)
        list(trends = tr, contrasts = ilm_contrast(tr, adjust = adj))
      })
      if (!is.null(r)) { out[[e]] <- r; next }
    }
    if (!length(fp)) next

    ## ---- an interaction of factors: simple effects, not every cell pair ----
    ## Comparing all nine cells of a 3x3 gives thirty-six differences, most of
    ## which cross both factors at once and answer nothing anybody asked. What
    ## takes an interaction apart is the simple effect: hold the other factors
    ## at one combination of levels, compare the levels of one, and do that
    ## for each factor in turn.
    r <- if (length(fp) >= 2L) ilm_aov_simple(fit, fp, m, adj, try1, e) else
      try1(e, "the pairwise comparisons",
           ilm_contrast(ilm_emmeans(fit, fp), adjust = adj))
    if (!is.null(r)) out[[e]] <- r
  }
  list(out = out, failed = failed)
}

#' Simple effects: what an interaction is made of
#'
#' Each factor of the term in turn is the focal one. The others are held at
#' each combination of their levels, which is a block, and the focal factor's
#' levels are compared within it. Every block is a family of its own for the
#' adjustment: holding `b` at one level and comparing the levels of `a` is one
#' family, and the next level of `b` is another. It is worth having in every
#' direction, because "the arms differ at week 6" and "the drug arm changes
#' over time" are different findings and a study can have either without the
#' other. A three-way term gives each factor within every combination of the
#' other two, and so on.
#'
#' @param fit The companion mixed model.
#' @param fp The term's factor names.
#' @param m The marshalled data, for the levels.
#' @param adjust An `ilm_contrast()` adjustment.
#' @param try1 Records a comparison that fails instead of stopping.
#' @param term The term's label, for that record.
#' @return A list with one entry per focal factor, each a named list of
#'   [ilm_contrast()] results, one per block, of class `"ilm_simple_effects"`;
#'   `NULL` when nothing could be made.
#' @keywords internal
#' @noRd
ilm_aov_simple <- function(fit, fp, m, adjust, try1, term) {
  res <- list()
  for (f in fp) {
    if (length(ilm_aov_levels(m, f)) < 2L) next
    others <- setdiff(fp, f)
    grid <- expand.grid(stats::setNames(lapply(others, function(v)
      ilm_aov_levels(m, v)), others), stringsAsFactors = FALSE)
    blocks <- list()
    for (i in seq_len(nrow(grid))) {
      at <- stats::setNames(lapply(others, function(v)
        factor(grid[[v]][i], levels = ilm_aov_levels(m, v))), others)
      lab <- paste0(others, " = ", vapply(others, function(v)
        as.character(grid[[v]][i]), ""), collapse = ", ")
      r <- try1(term, paste0(f, " within ", lab),
                ilm_contrast(ilm_emmeans(fit, f, at = at), adjust = adjust))
      if (!is.null(r)) blocks[[lab]] <- r
    }
    if (length(blocks))
      res[[paste0(f, " within each ", paste(others, collapse = ":"))]] <- blocks
  }
  if (length(res)) structure(res, class = "ilm_simple_effects") else NULL
}

#' @export
print.ilm_simple_effects <- function(x, ...) {
  for (dir in names(x)) {
    cat("  ~ ", dir, " ~\n", sep = "")
    for (at in names(x[[dir]])) {
      cat("    [", at, "]\n", sep = "")
      print(x[[dir]][[at]])
      cat("\n")
    }
  }
  invisible(x)
}

## What the follow-ups' p-values were adjusted by, in a sentence for the notes.
## (Draft wording, for Craig.)
#' @keywords internal
#' @noRd
ilm_aov_adjust_words <- function(adjust) {
  switch(adjust,
    default = paste("Within each block of comparisons the p-values and",
                    "intervals are adjusted by the single-step studentized",
                    "maximum, which is Tukey's method on pairwise comparisons;",
                    "a block of one comparison is not adjusted."),
    holm = paste("Within each block of comparisons the p-values are adjusted",
                 "by Holm's method, and the intervals are Bonferroni's."),
    bonferroni = paste("Within each block of comparisons the p-values and",
                       "intervals are adjusted by Bonferroni's method."),
    BH = paste("Within each block of comparisons the p-values are adjusted",
               "to control the false discovery rate (Benjamini and",
               "Hochberg); the intervals are not adjusted."),
    none = "The follow-up p-values and intervals are not adjusted.")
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
