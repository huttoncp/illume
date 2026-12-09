## ---------------------------------------------------------------------------
## The error of a follow-up, from the participants' own scores.
##
## Every follow-up comparison of ilm_aov_ez() is a contrast of the cell means
## that separates into a part across the between-participants cells (lambda)
## and a part across the within-participants cells (d), because it is built
## factor by factor: each factor of the design contributes a weight for each
## of its levels, the factors held still an indicator, the factors left out an
## equal share, and the factor compared its comparison. A participant's own
## SCORE for the contrast is d . y, from the participants-by-cells matrix the
## table was computed from. The contrast is then a weighted sum of the
## between-cells' mean scores, and its error is the scores' variance pooled
## across those cells, on N - g degrees of freedom (N participants, g
## between-participants cells). No assumption about the covariance of the
## within-participants cells is made, which is the point: sphericity is not
## needed for one contrast's score.
##
## With a within factor of two levels and one between factor of two, this is
## the usual t test on the difference scores, and its square is the table's F
## for the interaction.
##
## A contrast is a named list: factor name -> its weights over its levels, in
## the levels' order from ilm_aov_levels(). A factor that is absent gets equal
## shares.
## ---------------------------------------------------------------------------

## the weights a contrast gives one factor: its own, or equal shares
#' @keywords internal
#' @noRd
ilm_aov_wvec <- function(W, v, k) {
  w <- W[[v]]
  if (is.null(w)) rep(1 / k, k) else w
}

## indicator weights for the factors held at one level each
#' @keywords internal
#' @noRd
ilm_aov_held_W <- function(held, lev_of) {
  if (!length(held)) return(list())
  stats::setNames(lapply(names(held), function(v)
    as.numeric(lev_of(v) == held[[v]])), names(held))
}

## The adjustment a set of follow-ups gets. "default" is the studentized
## maximum (Tukey's method) for pairwise comparisons that share one error, and
## Holm's method for the rest: trends, their differences and products, and
## pairwise comparisons that each have an error of their own.
#' @keywords internal
#' @noRd
ilm_aov_adj <- function(adjust, kind, same_error = TRUE) {
  if (!identical(adjust, "default")) return(adjust)
  if (identical(kind, "pair") && same_error) "max_t" else "holm"
}

#' Contrasts of the cell means, from the model
#'
#' The contrasts are evaluated on the grid of all the design's cells that
#' [ilm_emmeans()] gives, with the covariance of the companion mixed model: one
#' pooled error, and Satterthwaite's df.
#'
#' @param em [ilm_emmeans()] of the factors the contrasts are over.
#' @param lev_of Function giving a factor's levels.
#' @param facs Those factors' names.
#' @param Ws,labels The contrasts, and their names.
#' @param adjust,kind As in [ilm_aov_adj()].
#' @return An [ilm_contrast()] result.
#' @keywords internal
#' @noRd
ilm_aov_eval_model <- function(em, lev_of, facs, Ws, labels, adjust, kind) {
  df <- as.data.frame(em)
  C <- t(vapply(Ws, function(W) {
    w <- rep(1, nrow(df))
    for (v in facs) {
      lev <- lev_of(v)
      w <- w * ilm_aov_wvec(W, v, length(lev))[match(as.character(df[[v]]), lev)]
    }
    w
  }, numeric(nrow(df))))
  rownames(C) <- labels
  ilm_contrast_core(em, C, ilm_aov_adj(adjust, kind, TRUE),
                    level = attr(em, "level"))
}

#' Contrasts of the cell means, from the participants' own scores
#'
#' @param m The marshalled data: `Y` (participants by within cells), `bdat`
#'   and `idata`.
#' @param between,within Factor names.
#' @param Ws,labels The contrasts, and their names.
#' @param adjust,kind As in [ilm_aov_adj()].
#' @param level,nsim,seed For the intervals of the studentized maximum.
#' @return An [ilm_contrast()] result, with `df_method` `"scores"`.
#' @keywords internal
#' @noRd
ilm_aov_score_contrasts <- function(m, between, within, Ws, labels, adjust,
                                    kind, level = 0.95, nsim = 20000L,
                                    seed = 1L) {
  N <- nrow(m$Y); K <- length(Ws)
  grp <- if (length(between))
    interaction(m$bdat[between], drop = TRUE, sep = "\r") else
    factor(rep("all", N))
  gl <- levels(grp); g <- length(gl)
  n_all <- prod(vapply(between, function(v) length(ilm_aov_levels(m, v)), 1L))
  if (g < n_all)
    stop("a combination of the between-participants factors has no participants, ",
         "so its mean score cannot be estimated", call. = FALSE)
  if (N - g < 1L)
    stop("there are as many between-participants groups (", g, ") as participants (",
         N, "), so a score's error cannot be estimated", call. = FALSE)
  nb <- as.numeric(table(grp)[gl])
  first <- match(gl, as.character(grp))

  ## lambda: each contrast's weight on each between cell
  Lam <- vapply(Ws, function(W) {
    w <- rep(1, g)
    for (v in between) {
      lev <- ilm_aov_levels(m, v)
      w <- w * ilm_aov_wvec(W, v, length(lev))[
        match(as.character(m$bdat[[v]])[first], lev)]
    }
    w
  }, numeric(g))
  Lam <- matrix(Lam, g, K)

  ## d: each contrast's weight on each within cell, in the columns' order
  nc <- ncol(m$Y)
  D <- vapply(Ws, function(W) {
    w <- rep(1, nc)
    for (v in within) {
      lev <- ilm_aov_levels(m, v)
      w <- w * ilm_aov_wvec(W, v, length(lev))[match(as.character(m$idata[[v]]), lev)]
    }
    w
  }, numeric(nc))
  D <- matrix(D, nc, K)

  S <- m$Y %*% D                                    # participants' own scores
  Sb <- rowsum(S, grp)[gl, , drop = FALSE] / nb     # the between cells' means
  R <- S - Sb[as.integer(grp), , drop = FALSE]
  Sig <- crossprod(R) / (N - g)                     # pooled across the cells
  est <- colSums(Lam * Sb)
  Vc <- Sig * crossprod(Lam / sqrt(nb))
  same_d <- K == 1L || all(apply(D, 2L, function(z)
    isTRUE(all.equal(z, D[, 1L], tolerance = 1e-12))))
  ilm_contrast_finish(labels, est, Vc, rep(N - g, K),
                      ilm_aov_adj(adjust, kind, same_d), level, nsim, seed,
                      type = "link", family = "gaussian", weights = "equal",
                      df_method = "scores")
}
