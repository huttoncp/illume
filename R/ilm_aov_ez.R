## ---------------------------------------------------------------------------
## The user-facing entry point, the table assembly, and the follow-ups.
## See ilm_aov_internals.R for the marshalling and the sums of squares.
## ---------------------------------------------------------------------------

#' Factorial and repeated-measures ANOVA
#'
#' Specify the design by naming columns -- the participant, the outcome, which
#' factors vary between participants and which vary within them -- rather than
#' by writing a formula with an error term in it. Reports F on a denominator
#' degrees of freedom, mean squared error, generalized eta squared, and a
#' sphericity correction where one is needed.
#'
#' @section What it reports, and why not just a mixed model:
#' On a balanced complete design a mixed model and a classical
#' repeated-measures ANOVA answer the same question. They report it
#' differently, and one of them reports things the other cannot:
#' [ilm_model()] gives a Wald chi-square, because once random effects are
#' integrated out there is no exact residual degrees of freedom to divide by.
#' An F, a mean squared error, a generalized eta squared and a
#' Greenhouse-Geisser correction do not fall out of that fit. So the omnibus
#' table here is computed classically, and a mixed model is fitted alongside
#' for the things the classical route cannot do -- marginal means, contrasts,
#' simple slopes, diagnostics, and an analysis that keeps participants with
#' incomplete data rather than dropping them.
#'
#' @section When the classical answer is the wrong one:
#' Three situations make it the wrong tool, and each is checked and reported
#' with the alternative named rather than left to be noticed:
#'
#' * **Sphericity fails.** The within-participant variances and covariances
#'   are not what the F test assumes. Greenhouse-Geisser and Huynh-Feldt
#'   corrections are reported, and so is the other option: an unstructured
#'   mixed model does not assume sphericity, so it needs no correction at all.
#' * **Participants have missing cells.** Classical repeated measures has to
#'   drop them completely, because a participant missing one occasion
#'   contributes to no within-participant contrast. How many were dropped is
#'   reported. A mixed model uses them.
#' * **A covariate varies within participant.** Refused, because a single
#'   coefficient for a time-varying covariate blends two effects that can
#'   point in opposite directions -- how participants who score higher on
#'   average differ, and what happens when a participant scores higher than
#'   usual.
#'
#' @section Generalized eta squared:
#' `ges` is comparable across designs in a way that partial eta squared is
#' not, which is why it is the default here and in `afex`. Its denominator
#' includes the sums of squares of any **measured** rather than manipulated
#' variable. Covariates are measured by definition, so they are added to
#' `observed` automatically; name any measured factors there too.
#'
#' @param id Column identifying the participant.
#' @param dv Column holding the numeric outcome.
#' @param data A long data frame: one row per participant per occasion.
#' @param between Factors that vary BETWEEN participants, as a character
#'   vector.
#' @param within Factors that vary WITHIN participants.
#' @param covariate Numeric covariates. Must be constant within participant.
#' @param observed Variables measured rather than manipulated, affecting the
#'   `ges` denominator. Covariates are included automatically.
#' @param engine `"aov"` (the default) computes the omnibus table classically
#'   and fits a mixed model alongside. `"mixed"` makes the mixed model the
#'   primary analysis, translating this specification into the corresponding
#'   [ilm_model()] formula.
#' @param reml Passed to [ilm_model()] for the companion fit. `TRUE` here,
#'   because the design fixed the fixed effects before any data were seen.
#' @param fun_aggregate Applied when a participant has several rows per cell.
#'   Defaults to the mean, with a message saying it happened.
#' @param posthoc Follow a significant effect with comparisons. `"auto"` does
#'   it for each term whose p-value is below `alpha`, except a main effect of a
#'   two-level factor (its F test is the comparison), and except a term that a
#'   followed-up term of more factors contains: with A, A:B and A:B:C all
#'   significant, only A:B:C is followed up, and a note names the others.
#'   `FALSE` never does. A character vector names terms, as `"A:B"` with the
#'   factors' names in any order; a named term is followed up whatever its
#'   p-value and order, and a name that is not a term is refused with the list
#'   of terms. (Draft wording, for Craig.)
#'
#'   A term's follow-ups are its simple effects: each factor of the term in
#'   turn, compared within every combination of the levels of the others, so
#'   that a 2 x 2 interaction gets each factor's comparison at each level of
#'   the other, in both directions. A main effect gets its pairwise
#'   comparisons. A term with a covariate gets the covariate's slope at each
#'   level of the factor, and the differences between them.
#' @param alpha Threshold, a number between 0 and 1, for deciding what
#'   `posthoc` follows up, and for flagging sphericity.
#' @param max_x_order The largest number of factors in a term that
#'   `posthoc = "auto"` follows up: `Inf` (the default, no cap) or a whole
#'   number of 2 or more. A term named in `posthoc` is not capped. When a term
#'   is over the cap, the lower-order terms it contains are followed up in its
#'   place.
#' @param poly_max The highest trend order the follow-ups of an ordered factor
#'   estimate: `Inf` (all k - 1 trends of k levels) or a whole number of 1 or
#'   more. The default is 2, the linear and quadratic trends. When it leaves
#'   higher trends out, a note says so. (Draft wording, for Craig.)
#' @param ordinal_contrasts `"poly"` (the default) follows up a factor that R
#'   marks as ordered by its trends, the orthogonal polynomial contrasts of
#'   its means across its levels, whatever contrasts the factor carries (a
#'   note says so when it carries others; [ilm_emmeans()] and [ilm_contrast()]
#'   take any). The linear trend is the change per step between equally
#'   spaced levels; higher trends are on the orthonormal scale, which has no
#'   natural unit; the levels are taken as equally spaced. An ordered factor
#'   crossed with an unordered one gets its trends within each level of the
#'   unordered factor, the unordered factor's pairwise differences in each of
#'   those trends, and the unordered factor's pairwise comparisons within each
#'   level of the ordered one; two ordered factors get their trend-by-trend
#'   products as well. All are stored. The print shows the first two sets when
#'   the ordered factor is within subjects and the first and third when it is
#'   between, and `sets = "all"` shows every set. `"pairs"` treats ordered
#'   factors as unordered. (Draft wording, for Craig.)
#' @param ws_error The error of the follow-up comparisons. `"contrast"` (the
#'   default) takes each comparison's error from the participants' own scores
#'   for it -- a person's trend score, difference score or mean -- with the
#'   variance pooled across the between-participants groups, on N - g df
#'   (N participants, g groups). It assumes nothing about the covariance of the
#'   within-participants cells, so it needs no sphericity correction.
#'   `"pooled"` uses the companion mixed model's single pooled error instead
#'   (compound symmetry, Satterthwaite's df). With `engine = "mixed"`, or with
#'   a covariate in the design, which a participant's score does not adjust
#'   for, the follow-ups come from the mixed model, and a note says so. The
#'   follow-ups' estimates are the same either way; their standard errors,
#'   df and p-values are not. (Draft wording, for Craig.)
#' @param adjust How the follow-up p-values are adjusted, within each block of
#'   comparisons (one combination of the levels of the factors held still):
#'   `"default"` (the single-step studentized maximum, which is Tukey's method
#'   on pairwise comparisons that share one error, and Holm's method for
#'   trends, for the differences and products of trends, and for pairwise
#'   comparisons that each have an error of their own, as those within
#'   participants do under `ws_error = "contrast"`), `"holm"`, `"bonferroni"`, `"BH"` or
#'   `"none"`; as in [ilm_contrast()]. Intervals follow the adjustment where
#'   it has one: Holm's p-values come with Bonferroni's intervals, and
#'   Benjamini and Hochberg's with unadjusted ones, as each print says.
#' @param correction Sphericity correction applied to the reported p-value:
#'   `"auto"` (Greenhouse-Geisser when Mauchly's test rejects), `"GG"`,
#'   `"HF"`, or `"none"`.
#' @param verbose Narrate the checks.
#' @param x,object An `ilm_aov_ez()` result, for `print()` and `summary()`.
#'   (Draft wording, for Craig:) `print()` shows the table, the sphericity
#'   tests that could be made, the follow-up comparisons and the notes;
#'   `summary()` shows the same with the sphericity table in full, with the
#'   correction each effect's reported p-value used. It also shows each
#'   effect's sums of squares and partial eta squared, which is a proposal
#'   not yet ruled on.
#' @param digits Digits shown by `print()` and `summary()`.
#' @param sets `"default"` (the sets of follow-up comparisons a term's factors
#'   call for, as `ordinal_contrasts` describes) or `"all"` (every set that was
#'   stored), for `print()` and `summary()`.
#' @param ... Not used.
#' @return An object of class `"ilm_aov_ez"`: `anova` (the table),
#'   `sphericity`, `fit` (the companion [ilm_model()]), `posthoc`, `notes`,
#'   and the design. [ilm_emmeans()] and [ilm_trends()] accept it and use
#'   `fit`.
#' @seealso [ilm_model()] for the general engine, [ilm_emmeans()] and
#'   [ilm_contrast()] for follow-ups, [ilm_trends()] when the interaction is
#'   with a continuous predictor.
#' @examples
#' set.seed(1)
#' n <- 24
#' d <- expand.grid(id = factor(seq_len(n)), time = factor(1:3))
#' d$grp <- factor(rep(c("ctl", "trt"), each = n / 2))[as.integer(d$id)]
#' d$score <- 10 + 2 * (d$grp == "trt") * as.integer(d$time) +
#'   rnorm(nrow(d)) + rep(rnorm(n), 3)
#' a <- ilm_aov_ez("id", "score", d, between = "grp", within = "time",
#'                 verbose = FALSE)
#' a
#' @section Copyright:
#' The sphericity statistics adapt code from the car package (Fox,
#' Weisberg and Price; GPL (>= 2)) and from R's `stats::mauchly.test()`;
#' generalized eta squared follows the afex package (Singmann, Bolker,
#' Westfall, Aust and Ben-Shachar; GPL (>= 2)).
#' @export
ilm_aov_ez <- function(id, dv, data, between = NULL, within = NULL,
                       covariate = NULL, observed = NULL,
                       engine = c("aov", "mixed"), reml = TRUE,
                       fun_aggregate = NULL, posthoc = "auto", alpha = 0.05,
                       correction = c("auto", "GG", "HF", "none"),
                       max_x_order = Inf, poly_max = 2,
                       ordinal_contrasts = c("poly", "pairs"),
                       ws_error = c("contrast", "pooled"),
                       adjust = c("default", "holm", "bonferroni", "BH", "none"),
                       verbose = TRUE) {
  ws_given <- !missing(ws_error)
  engine <- match.arg(engine); correction <- match.arg(correction)
  adjust <- match.arg(adjust); ordinal_contrasts <- match.arg(ordinal_contrasts)
  ws_error <- match.arg(ws_error)
  ilm_aov_check_args(posthoc, alpha, max_x_order, poly_max)
  ## the data as the caller wrote it, so a call named in the narration runs
  ## as written
  data_name <- deparse1(substitute(data))
  if (!is.data.frame(data))
    stop("`data` must be a data frame; it is ", class(data)[1], call. = FALSE)
  id <- as.character(id)[1]; dv <- as.character(dv)[1]
  between <- as.character(between); within <- as.character(within)
  covariate <- as.character(covariate); observed <- as.character(observed)
  if (!length(between) && !length(within))
    stop("name at least one `between` or `within` factor; with neither there ",
         "is no effect to test", call. = FALSE)
  dup <- intersect(between, within)
  if (length(dup))
    stop("`", paste(dup, collapse = "`, `"), "` is named as both between- and ",
         "within-participant. A factor varies one way or the other: it is ",
         "`within` if each participant is observed at more than one of its ",
         "levels.", call. = FALSE)
  ## a covariate is measured, not manipulated, so it belongs in the ges
  ## denominator whether or not anyone remembered to say so
  observed <- unique(c(observed, covariate))

  m <- ilm_aov_marshal(data, id, dv, between, within, covariate, fun_aggregate)
  notes <- character(0)
  say <- function(...) {
    txt <- paste0(...)
    notes <<- c(notes, txt)
    if (verbose) message("  ", txt)
    invisible(NULL)
  }
  if (verbose)
    message("ilm_aov_ez: ", m$nsub, " participants, ", length(m$cells),
            " within-participant cell(s)")
  if (m$n_na) say(m$n_na, " row(s) dropped for missing values.")
  if (m$aggregated)
    say("More than one row per participant per cell: averaged within cells. ",
        "If those repeats are meaningful they are a `within` factor, or use ",
        "engine = \"mixed\", which can model them.")
  if (m$dropped)
    say(m$dropped, " participant(s) dropped for incomplete cells -- classical ",
        "repeated measures cannot use a participant missing an occasion. ",
        "engine = \"mixed\" keeps them.")
  if (m$nsub < 3L)
    stop("only ", m$nsub, " participant(s) have complete data; there is ",
         "nothing to test.", call. = FALSE)

  ## ---- the between-participants design -----------------------------------
  ## contr.sum throughout, which is what makes these Type III sums of squares
  ## the average over the other factor rather than its effect at whichever
  ## level happens to be first. afex does the same and says so.
  ## Names are quoted on their way into the formula, so a column called
  ## `dose group` is one variable and not two symbols; the effect labels are
  ## turned back into plain names below, where they are matched and printed.
  bterms <- c(between, covariate)
  bform <- if (length(bterms)) {
    parts <- c(if (length(between)) paste(ilm_bq(between), collapse = " * "),
               ilm_bq(covariate))
    stats::as.formula(paste("~", paste(parts, collapse = " + ")))
  } else ~ 1
  ctr <- if (length(between))
    stats::setNames(rep(list("contr.sum"), length(between)), between) else NULL
  X <- stats::model.matrix(bform, m$bdat, contrasts.arg = ctr)
  basg <- attr(X, "assign")
  blabs <- c("(Intercept)", attr(stats::terms(bform), "term.labels"))

  Ps <- ilm_aov_within_P(m$idata, within)
  wlabs <- names(Ps)

  ## ---- every effect: each between term crossed with each within term ------
  rows <- list(); sph <- list(); ss_intercept <- NULL
  for (wi in seq_along(wlabs)) for (bi in seq_along(blabs)) {
    wl <- wlabs[wi]; bl <- blabs[bi]
    if (wl == "(Intercept)" && bl == "(Intercept)") {
      ## The grand mean is never reported -- nobody wants a test that the
      ## outcome differs from zero -- but its ERROR is the between-participant
      ## stratum, and generalized eta squared needs every stratum's error in
      ## its denominator. In a design with a between-participants factor that
      ## stratum arrives anyway through that factor's row; in a purely
      ## within-participants design it would otherwise be missing, and every
      ## ges would come out more than twice too large.
      si <- ilm_aov_ss(m$Y, X, which(basg == 0L), Ps[[wi]])
      if (!is.null(si)) ss_intercept <- si$SSE
      next
    }
    lab <- if (wl == "(Intercept)") bl else
           if (bl == "(Intercept)") wl else paste0(bl, ":", wl)
    lab <- paste(ilm_unbq(strsplit(lab, ":", fixed = TRUE)[[1L]]),
                 collapse = ":")
    idx <- which(basg == bi - 1L)
    if (!length(idx)) next
    s <- ilm_aov_ss(m$Y, X, idx, Ps[[wi]])
    if (is.null(s)) next
    sp <- ilm_aov_sphericity(s$E, s$P, s$df_e_b)
    sph[[lab]] <- sp
    rows[[lab]] <- data.frame(
      effect = lab, num_df = s$df_h, den_df = s$df_e,
      MSE = s$SSE / s$df_e, SS = s$SS, SSE = s$SSE,
      F_value = (s$SS / s$df_h) / (s$SSE / s$df_e),
      gg = sp$gg, hf = sp$hf, stringsAsFactors = FALSE)
  }
  if (!length(rows))
    stop("no testable effect was produced from this specification",
         call. = FALSE)
  tab <- do.call(rbind, rows); rownames(tab) <- NULL

  ## ---- generalized eta squared -------------------------------------------
  ## Copyright notice: this block follows afex's generalized eta squared
  ## (afex, GPL (>= 2); copyright Henrik Singmann, Ben Bolker, Jake Westfall,
  ## Frederik Aust and Mattan S. Ben-Shachar).
  ## SS / (SS + sum of the DISTINCT error sums of squares + the SS of any
  ## measured variable, less its own when it is the effect being sized).
  ## Olejnik and Algina (2003); the form is afex's.
  ## compared as names, not as a regular expression: a factor called
  ## `time (h)` is not a pattern, and matching it as one finds nothing
  obs <- vapply(tab$effect, function(e)
    any(observed %in% strsplit(e, ":", fixed = TRUE)[[1L]]), TRUE)
  obs_all <- sum(tab$SS * obs)
  err_pool <- sum(unique(c(tab$SSE, ss_intercept)))
  tab$ges <- tab$SS / (tab$SS + err_pool + obs_all - tab$SS * obs)
  tab$pes <- tab$SS / (tab$SS + tab$SSE)

  ## ---- sphericity correction ---------------------------------------------
  tab$correction <- "none"
  tab$p_value <- stats::pf(tab$F_value, tab$num_df, tab$den_df,
                           lower.tail = FALSE)
  for (i in seq_len(nrow(tab))) {
    sp <- sph[[tab$effect[i]]]
    if (is.na(sp$gg)) next
    use <- switch(correction,
      none = "none",
      GG = "GG", HF = "HF",
      auto = if (!is.na(sp$p_mauchly) && sp$p_mauchly < alpha) "GG" else "none")
    if (use == "none") next
    eps <- if (use == "GG") sp$gg else sp$hf
    eps <- max(min(eps, 1), 1e-6)
    tab$correction[i] <- use
    tab$num_df[i] <- tab$num_df[i] * eps
    tab$den_df[i] <- tab$den_df[i] * eps
    tab$p_value[i] <- stats::pf(tab$F_value[i], tab$num_df[i], tab$den_df[i],
                                lower.tail = FALSE)
  }

  ## ---- which terms get a follow-up -----------------------------------------
  ## Decided here, before the companion model is fitted, so that a name that
  ## is not a term is refused at once and not after the fit.
  nlev <- vapply(c(between, within), function(v)
    length(ilm_aov_levels(m, v)), 1L)
  sel <- ilm_aov_select(tab, posthoc, alpha, max_x_order, covariate, nlev)

  ## ---- the companion mixed model ------------------------------------------
  fit <- NULL; fit_err <- NULL
  fo <- ilm_aov_formula(dv, between, within, covariate, id)
  fit <- tryCatch(suppressWarnings(
           ilm_model(fo, data = data, family = "gaussian", reml = reml,
                     verbose = FALSE)),
         error = function(e) { fit_err <<- conditionMessage(e); NULL })
  if (is.null(fit))
    say("the companion mixed model did not fit (", fit_err, "), so marginal ",
        "means and contrasts are unavailable.")

  ## ---- sphericity narration ------------------------------------------------
  bad <- names(sph)[vapply(sph, function(z)
    !is.na(z$p_mauchly) && z$p_mauchly < alpha, TRUE)]
  if (length(bad))
    say("sphericity rejected for ", paste(bad, collapse = ", "),
        ". The reported p-value uses ",
        if (correction == "none") "NO correction, which is anti-conservative here"
        else paste0("a ", if (correction == "auto") "Greenhouse-Geisser" else
                    correction, " correction"),
        ". A correction adjusts a test whose assumption has failed; the ",
        "alternative is a model that never made it: ",
        ilm_aov_free_call(dv, between, within, covariate, id, data_name),
        " leaves the covariance between the within-participant cells free. ",
        "Its residual SD cannot be told apart from that covariance's diagonal, ",
        "so the fit holds that one direction and says so; the fixed effects ",
        "are usable. With few participants it costs parameters the data may ",
        "not carry.")

  ## The follow-ups' error is each comparison's own, from the participants'
  ## scores for it, unless the pooled error is asked for, the mixed model is
  ## the primary analysis, or a covariate is in the design, which a score does
  ## not adjust for.
  scores <- identical(engine, "aov") && identical(ws_error, "contrast") &&
    !length(covariate)
  ph <- ilm_aov_posthoc(fit, sel, m, between, within, covariate, adjust,
                        poly_max, ordinal_contrasts, scores)
  ## (Draft wording, for Craig.)
  if (identical(engine, "mixed") && ws_given)
    say("`ws_error` does not apply with engine = \"mixed\": the follow-ups ",
        "come from the mixed model, with its error.")
  if (!is.null(fit) || scores) for (n in c(sel$notes, ph$notes)) say(n)
  if (length(ph$out))
    say("follow-up comparisons computed for: ", paste(names(ph$out), collapse = ", "),
        ". ",
        ilm_aov_error_words(scores, if (length(covariate) && identical(engine, "aov") &&
                                        identical(ws_error, "contrast"))
          paste("A covariate is in the design and a participant's own score",
                "does not adjust for it, so the follow-ups come from the mixed",
                "model.")),
        " ", ilm_aov_adjust_words(adjust, scores))
  ## A comparison that could not be made is said so at the call and in the
  ## notes, naming the term and the error, rather than dropped without a word.
  ## (Draft wording, for Craig.)
  for (e in unique(vapply(ph$failed, `[[`, "", "term"))) {
    f <- Filter(function(z) identical(z$term, e), ph$failed)
    txt <- paste0("the follow-up for `", e, "` failed: ",
                  paste0(vapply(f, function(z) paste0(z$where, ": ", z$msg), ""),
                         collapse = "; "),
                  ". The ANOVA table is not affected.")
    notes <- c(notes, txt)
    warning("ilm_aov_ez(): ", txt, call. = FALSE)
  }

  structure(list(anova = tab, sphericity = sph, fit = fit, posthoc = ph$out,
                 notes = notes, formula = fo, engine = engine,
                 design = list(id = id, dv = dv, between = between,
                               within = within, covariate = covariate,
                               observed = observed),
                 nsub = m$nsub, dropped = m$dropped, alpha = alpha,
                 correction = correction, adjust = adjust,
                 max_x_order = max_x_order, poly_max = poly_max,
                 ordinal_contrasts = ordinal_contrasts, ws_error = ws_error),
            class = "ilm_aov_ez")
}

#' The ilm_model() formula this specification describes
#'
#' The translation people otherwise do by hand and get wrong: between and
#' within factors are crossed, covariates are added, and the participant is a
#' random intercept.
#'
#' @param dv,between,within,covariate,id Column names.
#' @return A formula.
#' @keywords internal
#' @noRd
ilm_aov_formula <- function(dv, between, within, covariate, id) {
  fx <- ilm_bq(c(between, within))
  rhs <- if (length(fx)) paste(fx, collapse = " * ") else "1"
  if (length(covariate))
    rhs <- paste(rhs, "+", paste(ilm_bq(covariate), collapse = " + "))
  rhs <- paste0(rhs, " + (1 | ", ilm_bq(id), ")")
  stats::as.formula(paste(ilm_bq(dv), "~", rhs))
}

## The call that leaves the within-participant covariance free, for this
## design's own columns: a random effect per within cell, correlated, in place
## of the one random intercept -- an unstructured covariance, which is what
## "never assumed sphericity" means. It is the call the sphericity note names,
## so a user can run it as written.
#' @keywords internal
#' @noRd
ilm_aov_free_call <- function(dv, between, within, covariate, id, data_name = "data") {
  fx <- ilm_bq(c(between, within))
  rhs <- if (length(fx)) paste(fx, collapse = " * ") else "1"
  if (length(covariate))
    rhs <- paste(rhs, "+", paste(ilm_bq(covariate), collapse = " + "))
  cells <- paste(ilm_bq(within), collapse = ":")
  paste0("ilm_model(", ilm_bq(dv), " ~ ", rhs, " + (0 + ", cells, " | ",
         ilm_bq(id), "), data = ", data_name, ", family = \"gaussian\")")
}

#' @rdname ilm_aov_ez
#' @export
print.ilm_aov_ez <- function(x, digits = 3, sets = c("default", "all"), ...) {
  ilm_aov_print(x, digits, full = FALSE, sets = match.arg(sets))
  invisible(x)
}

#' @rdname ilm_aov_ez
#' @export
summary.ilm_aov_ez <- function(object, digits = 3, sets = c("default", "all"),
                               ...)
  structure(list(x = object, digits = digits, sets = match.arg(sets)),
            class = "summary.ilm_aov_ez")

#' @export
print.summary.ilm_aov_ez <- function(x, ...) {
  ilm_aov_print(x$x, x$digits, full = TRUE, sets = x$sets)
  invisible(x)
}

## What summary() adds to the table beyond print(): the correction each
## effect's reported p-value used (always, not only when one was applied), and
## the sums of squares and partial eta squared.
## PROPOSED, not yet approved: the sums of squares and partial eta squared. To
## drop them, delete this function and its one call in ilm_aov_print(), the
## sentence about them in the help of `x, object`, and the `pes` lines of the
## summary test.
#' @keywords internal
#' @noRd
ilm_aov_summary_extra <- function(out, t2, digits) {
  out$corr <- t2$correction
  out$SS <- round(t2$SS, digits); out$SSE <- round(t2$SSE, digits)
  out$pes <- round(t2$pes, 3)
  out
}

#' @keywords internal
#' @noRd
ilm_aov_print <- function(x, digits, full, sets = "default") {
  d <- x$design
  cat("Analysis of Variance\n")
  cat("  ", d$dv, " ~ ", sep = "")
  bits <- c(if (length(d$between)) paste0(paste(d$between, collapse = " * "),
                                          " (between)"),
            if (length(d$within)) paste0(paste(d$within, collapse = " * "),
                                         " (within)"),
            if (length(d$covariate)) paste0(paste(d$covariate, collapse = " + "),
                                            " (covariate)"))
  cat(paste(bits, collapse = " + "), "\n", sep = "")
  cat("  ", x$nsub, " participants",
      if (x$dropped) paste0(" (", x$dropped, " dropped for incomplete cells)")
      else "", "\n\n", sep = "")

  t2 <- x$anova
  sig <- stats::symnum(t2$p_value, corr = FALSE, na = FALSE,
                       cutpoints = c(0, 0.001, 0.01, 0.05, 0.1, 1),
                       symbols = c("***", "**", "*", ".", " "))
  out <- data.frame(
    Effect = t2$effect,
    df = paste0(format(round(t2$num_df, 2), trim = TRUE), ", ",
                format(round(t2$den_df, 2), trim = TRUE)),
    MSE = round(t2$MSE, digits),
    F = round(t2$F_value, digits),
    ges = round(t2$ges, 3),
    p = format.pval(t2$p_value, digits = 3, eps = 1e-4),
    ` ` = as.character(sig), check.names = FALSE, stringsAsFactors = FALSE)
  if (any(t2$correction != "none"))
    out$corr <- t2$correction
  if (full) out <- ilm_aov_summary_extra(out, t2, digits)
  print(out, row.names = FALSE)
  cat("---\nSignif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")

  sp <- x$sphericity
  keep <- if (full) names(sp) else
    names(sp)[vapply(sp, function(z) !is.na(z$W), TRUE)]
  if (length(keep)) {
    cat("\nSphericity (Mauchly):\n")
    ms <- data.frame(Effect = keep,
                     W = round(vapply(sp[keep], `[[`, 1, "W"), 3),
                     p = format.pval(vapply(sp[keep], `[[`, 1, "p_mauchly"),
                                     digits = 3, eps = 1e-4),
                     GG = round(vapply(sp[keep], `[[`, 1, "gg"), 3),
                     HF = round(vapply(sp[keep], `[[`, 1, "hf"), 3),
                     stringsAsFactors = FALSE)
    print(ms, row.names = FALSE)
  }
  if (length(x$posthoc)) {
    cat("\nFollow-up comparisons:\n")      # (Draft wording, for Craig.)
    for (nm in names(x$posthoc)) {
      cat("\n-- ", nm, " --\n", sep = "")
      if (inherits(x$posthoc[[nm]], "ilm_simple_effects"))
        print(x$posthoc[[nm]], sets = sets)
      else print(x$posthoc[[nm]])
    }
  }
  if (length(x$notes)) {
    cat("\nNotes:\n")
    ## one wrapped line per line: the pieces used to be glued into one
    for (n in x$notes)
      cat(strwrap(n, width = 76, initial = "  * ", prefix = "    "), sep = "\n")
  }
  invisible(x)
}
