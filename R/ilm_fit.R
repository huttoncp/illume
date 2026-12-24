## illume::ilm_model() -- multinomial linear mixed model, matrix-normal core.
## Prototype.  Arbitrary J; crossed random intercepts AND random slopes, each
## with a per-term category covariance structure ("us", "diag", "rr");
## optional AR(1).

#' Number of free parameters in a covariance structure
#'
#' An unstructured (symmetric) C-by-C covariance matrix has C(C+1)/2 distinct
#' entries, because the upper and lower triangles mirror each other. `ilm_nrr()`
#' gives the count for a reduced-rank structure instead.
#'
#' @param C Integer. Number of category dimensions (`J - 1` for `J` categories).
#' @param r Integer. Rank of the reduced-rank structure, smaller than C.
#' @return Integer parameter count.
#' @keywords internal
#' @noRd
ilm_ncov <- function(C) as.integer(C * (C + 1L) / 2L)              # unstructured

#' Number of free parameters in a covariance structure
#'
#' An unstructured (symmetric) C-by-C covariance matrix has C(C+1)/2 distinct
#' entries, because the upper and lower triangles mirror each other. `ilm_nrr()`
#' gives the count for a reduced-rank structure instead.
#'
#' @param C Integer. Number of category dimensions (`J - 1` for `J` categories).
#' @param r Integer. Rank of the reduced-rank structure, smaller than C.
#' @return Integer parameter count.
#' @keywords internal
#' @noRd
ilm_nrr  <- function(C, r) as.integer(C * r - r * (r - 1L) / 2L)   # reduced rank

#' Build a covariance factor from unconstrained parameters
#'
#' Optimisers work best when parameters can take any real value, but a
#' covariance matrix must be positive definite. The standard solution is to
#' estimate the **Cholesky factor** `L` (a lower-triangular matrix) and form
#' `Sigma = L L'`, which is positive definite for any `L` with a positive
#' diagonal. Taking `exp()` of the diagonal guarantees that positivity, so the
#' optimiser sees an unconstrained problem.
#'
#' `ilm_mkL()` builds a full unstructured factor, `ilm_mkD()` a diagonal one (no
#' correlation between categories), and `ilm_mkLam()` a C-by-r loadings matrix for a
#' reduced-rank structure in which `Sigma = Lambda Lambda'`.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param r Integer. Rank; `ilm_mkLam()` only.
#' @return A matrix, automatic-differentiation aware for use inside the
#'   likelihood.
#' @references
#' Pinheiro, J. C., & Bates, D. M. (1996). Unconstrained parametrizations for
#' variance-covariance matrices. *Statistics and Computing*, 6, 289--296.
#' @keywords internal
#' @noRd
ilm_mkL <- function(v, C) {                       # unconstrained -> lower Cholesky
  Lv <- AD(numeric(C * C)); k <- 1L
  for (j in 1:C) for (i in j:C) {
    Lv[(j - 1L) * C + i] <- if (i == j) exp(v[k]) else v[k]; k <- k + 1L
  }
  matrix(Lv, C, C)
}

#' Build a covariance factor from unconstrained parameters
#'
#' Optimisers work best when parameters can take any real value, but a
#' covariance matrix must be positive definite. The standard solution is to
#' estimate the **Cholesky factor** `L` (a lower-triangular matrix) and form
#' `Sigma = L L'`, which is positive definite for any `L` with a positive
#' diagonal. Taking `exp()` of the diagonal guarantees that positivity, so the
#' optimiser sees an unconstrained problem.
#'
#' `ilm_mkL()` builds a full unstructured factor, `ilm_mkD()` a diagonal one (no
#' correlation between categories), and `ilm_mkLam()` a C-by-r loadings matrix for a
#' reduced-rank structure in which `Sigma = Lambda Lambda'`.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param r Integer. Rank; `ilm_mkLam()` only.
#' @return A matrix, automatic-differentiation aware for use inside the
#'   likelihood.
#' @references
#' Pinheiro, J. C., & Bates, D. M. (1996). Unconstrained parametrizations for
#' variance-covariance matrices. *Statistics and Computing*, 6, 289--296.
#' @keywords internal
#' @noRd
ilm_mkD <- function(v, C) {                       # diagonal "Cholesky"
  Lv <- AD(numeric(C * C))
  for (i in 1:C) Lv[(i - 1L) * C + i] <- exp(v[i])
  matrix(Lv, C, C)
}

#' Build a covariance factor from unconstrained parameters
#'
#' Optimisers work best when parameters can take any real value, but a
#' covariance matrix must be positive definite. The standard solution is to
#' estimate the **Cholesky factor** `L` (a lower-triangular matrix) and form
#' `Sigma = L L'`, which is positive definite for any `L` with a positive
#' diagonal. Taking `exp()` of the diagonal guarantees that positivity, so the
#' optimiser sees an unconstrained problem.
#'
#' `ilm_mkL()` builds a full unstructured factor, `ilm_mkD()` a diagonal one (no
#' correlation between categories), and `ilm_mkLam()` a C-by-r loadings matrix for a
#' reduced-rank structure in which `Sigma = Lambda Lambda'`.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param r Integer. Rank; `ilm_mkLam()` only.
#' @return A matrix, automatic-differentiation aware for use inside the
#'   likelihood.
#' @references
#' Pinheiro, J. C., & Bates, D. M. (1996). Unconstrained parametrizations for
#' variance-covariance matrices. *Statistics and Computing*, 6, 289--296.
#' @keywords internal
#' @noRd
ilm_mkLam <- function(v, C, r) {                  # C x r loadings, lower-trapezoidal
  Lv <- AD(numeric(C * r)); k <- 1L
  for (j in 1:r) for (i in j:C) {
    Lv[(j - 1L) * C + i] <- if (i == j) exp(v[k]) else v[k]; k <- k + 1L
  }
  matrix(Lv, C, r)
}

#' Within-group covariance factor, with its scale fixed
#'
#' For a random-slope term the full random-effect covariance is a **Kronecker
#' product**, `Sigma_cat` times `Sigma_d`: one part describes how effects vary
#' across outcome categories, the other how they vary across the within-group
#' dimensions (intercept, slope, and so on).
#'
#' A Kronecker product carries a scale indeterminacy: multiplying one factor by
#' a constant and dividing the other by the same constant leaves the model
#' unchanged. Left alone this appears as a parameter correlation of exactly 1
#' and the fit cannot separate the two pieces. Fixing `Sigma_d[1,1] = 1` removes
#' it. `Sigma_cat` then carries the scale and is interpretable as the covariance
#' of the *intercept* effects across categories, while `Sigma_d[i,i]` for
#' `i > 1` is that dimension's variance **relative to** the intercept.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param d Integer. Number of within-group dimensions; 2 for intercept plus
#'   slope.
#' @param d_cor Logical. `TRUE` estimates an intercept-slope correlation;
#'   `FALSE` forces them uncorrelated, equivalent to lme4's
#'   `(1 | g) + (0 + time | g)`. Use `FALSE` when the correlation runs to the
#'   -1 or +1 boundary.
#' @return A d-by-d lower-triangular matrix with entry `[1,1]` fixed at 1.
#' @references
#' Dawid, A. P. (1981). Some matrix-variate distribution theory: notational
#' considerations and a Bayesian application. *Biometrika*, 68(1), 265--274.
#' @keywords internal
#' @noRd
ilm_mkLd <- function(v, d, d_cor = TRUE) {
  Lv <- AD(numeric(d * d)); Lv[1] <- 1; k <- 1L
  if (!d_cor) {
    for (i in 2:d) { Lv[(i - 1L) * d + i] <- exp(v[k]); k <- k + 1L }
  } else {
    for (j in 1:d) for (i in j:d) {
      if (i == 1L && j == 1L) next
      Lv[(j - 1L) * d + i] <- if (i == j) exp(v[k]) else v[k]; k <- k + 1L
    }
  }
  matrix(Lv, d, d)
}

#' Parameter count for a within-group covariance
#'
#' One fewer than the unconstrained count, because `Sigma_d[1,1]` is held at 1
#' to resolve the Kronecker scale indeterminacy described in [ilm_mkLd()].
#'
#' @param d Integer. Number of within-group dimensions.
#' @param d_cor Logical. Whether an intercept-slope correlation is estimated.
#' @return Integer parameter count.
#' @keywords internal
#' @noRd
ilm_npar_d <- function(d, d_cor = TRUE)
  if (d > 1L) { if (d_cor) ilm_ncov(d) - 1L else d - 1L } else 0L

#' Plain-numeric versions of the covariance factor builders
#'
#' Behave identically to [ilm_mkL()] and its relatives but operate on ordinary
#' numbers rather than automatic-differentiation types. Used after fitting, to
#' rebuild covariance matrices from the estimated parameters.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_mkLd_num()` only.
#' @return A numeric matrix.
#' @keywords internal
#' @noRd
ilm_mkL_num <- function(v, C) {
  L <- base::matrix(0, C, C); k <- 1L
  for (j in 1:C) for (i in j:C) { L[i, j] <- if (i == j) exp(v[k]) else v[k]; k <- k + 1L }
  L
}

#' Plain-numeric versions of the covariance factor builders
#'
#' Behave identically to [ilm_mkL()] and its relatives but operate on ordinary
#' numbers rather than automatic-differentiation types. Used after fitting, to
#' rebuild covariance matrices from the estimated parameters.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_mkLd_num()` only.
#' @return A numeric matrix.
#' @keywords internal
#' @noRd
ilm_mkLd_num <- function(v, d, d_cor = TRUE) {
  L <- base::matrix(0, d, d); L[1, 1] <- 1; k <- 1L
  if (!d_cor) { for (i in 2:d) { L[i, i] <- exp(v[k]); k <- k + 1L }; return(L) }
  for (j in 1:d) for (i in j:d) {
    if (i == 1L && j == 1L) next
    L[i, j] <- if (i == j) exp(v[k]) else v[k]; k <- k + 1L
  }
  L
}

#' Plain-numeric versions of the covariance factor builders
#'
#' Behave identically to [ilm_mkL()] and its relatives but operate on ordinary
#' numbers rather than automatic-differentiation types. Used after fitting, to
#' rebuild covariance matrices from the estimated parameters.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_mkLd_num()` only.
#' @return A numeric matrix.
#' @keywords internal
#' @noRd
ilm_mkD_num   <- function(v, C) base::diag(exp(v), C, C)

#' Plain-numeric versions of the covariance factor builders
#'
#' Behave identically to [ilm_mkL()] and its relatives but operate on ordinary
#' numbers rather than automatic-differentiation types. Used after fitting, to
#' rebuild covariance matrices from the estimated parameters.
#'
#' @param v Numeric vector of unconstrained parameters.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_mkLd_num()` only.
#' @return A numeric matrix.
#' @keywords internal
#' @noRd
ilm_mkLam_num <- function(v, C, r) {
  L <- base::matrix(0, C, r); k <- 1L
  for (j in 1:r) for (i in j:C) { L[i, j] <- if (i == j) exp(v[k]) else v[k]; k <- k + 1L }
  L
}

#' Parameter names, in the order the optimiser stores them
#'
#' Downstream packages (`car`, `marginaleffects`, `emmeans`) all require that
#' `names(coef())` line up exactly with `colnames(vcov())`, so these names are
#' generated once and reused everywhere.
#'
#' Their fill order **must** mirror the matching matrix builders ([ilm_mkL()],
#' [ilm_mkD()], [ilm_mkLam()], [ilm_mkLd()]). Were the two ever to drift apart, every
#' parameter would be silently mislabelled, which is worse than having no names
#' at all. [ilm_fit()] therefore checks that the number of names matches the
#' number of parameters and stops immediately if it does not.
#'
#' @param pre Character. Term name used as a prefix, for example `"subj"`.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_nm_ld()` only.
#' @return A character vector of parameter names.
#' @keywords internal
#' @noRd
ilm_nm_tri  <- function(pre, C) { o <- character(0)
  for (j in 1:C) for (i in j:C) o <- c(o, sprintf("%s:L[%d,%d]", pre, i, j)); o }

#' Parameter names, in the order the optimiser stores them
#'
#' Downstream packages (`car`, `marginaleffects`, `emmeans`) all require that
#' `names(coef())` line up exactly with `colnames(vcov())`, so these names are
#' generated once and reused everywhere.
#'
#' Their fill order **must** mirror the matching matrix builders ([ilm_mkL()],
#' [ilm_mkD()], [ilm_mkLam()], [ilm_mkLd()]). Were the two ever to drift apart, every
#' parameter would be silently mislabelled, which is worse than having no names
#' at all. [ilm_fit()] therefore checks that the number of names matches the
#' number of parameters and stops immediately if it does not.
#'
#' @param pre Character. Term name used as a prefix, for example `"subj"`.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_nm_ld()` only.
#' @return A character vector of parameter names.
#' @keywords internal
#' @noRd
ilm_nm_diag <- function(pre, C) sprintf("%s:logsd[%d]", pre, seq_len(C))

#' Parameter names, in the order the optimiser stores them
#'
#' Downstream packages (`car`, `marginaleffects`, `emmeans`) all require that
#' `names(coef())` line up exactly with `colnames(vcov())`, so these names are
#' generated once and reused everywhere.
#'
#' Their fill order **must** mirror the matching matrix builders ([ilm_mkL()],
#' [ilm_mkD()], [ilm_mkLam()], [ilm_mkLd()]). Were the two ever to drift apart, every
#' parameter would be silently mislabelled, which is worse than having no names
#' at all. [ilm_fit()] therefore checks that the number of names matches the
#' number of parameters and stops immediately if it does not.
#'
#' @param pre Character. Term name used as a prefix, for example `"subj"`.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_nm_ld()` only.
#' @return A character vector of parameter names.
#' @keywords internal
#' @noRd
ilm_nm_lam  <- function(pre, C, r) { o <- character(0)
  for (j in 1:r) for (i in j:C) o <- c(o, sprintf("%s:Lambda[%d,%d]", pre, i, j)); o }

#' Parameter names, in the order the optimiser stores them
#'
#' Downstream packages (`car`, `marginaleffects`, `emmeans`) all require that
#' `names(coef())` line up exactly with `colnames(vcov())`, so these names are
#' generated once and reused everywhere.
#'
#' Their fill order **must** mirror the matching matrix builders ([ilm_mkL()],
#' [ilm_mkD()], [ilm_mkLam()], [ilm_mkLd()]). Were the two ever to drift apart, every
#' parameter would be silently mislabelled, which is worse than having no names
#' at all. [ilm_fit()] therefore checks that the number of names matches the
#' number of parameters and stops immediately if it does not.
#'
#' @param pre Character. Term name used as a prefix, for example `"subj"`.
#' @param C Integer. Number of category dimensions.
#' @param d Integer. Number of within-group dimensions.
#' @param r Integer. Rank.
#' @param d_cor Logical; `ilm_nm_ld()` only.
#' @return A character vector of parameter names.
#' @keywords internal
#' @noRd
ilm_nm_ld   <- function(pre, d, d_cor) { o <- character(0)
  if (!d_cor) for (i in 2:d) o <- c(o, sprintf("%s:Ld[%d,%d]", pre, i, i))
  else for (j in 1:d) for (i in j:d) {
    if (i == 1L && j == 1L) next
    o <- c(o, sprintf("%s:Ld[%d,%d]", pre, i, j)) }
  o }

#' Properties of a category covariance structure
#'
#' Report how many parameters a structure costs (`ilm_str_npar()`), how many latent
#' values it needs per group (`ilm_str_width()`), and a short printing label
#' (`ilm_str_label()`).
#'
#' The width matters as much as the parameter count. A `diag` structure and an
#' `rr(1)` structure can cost the same number of parameters, but `rr(1)` needs
#' only one latent value per group where `diag` needs `C`. Fewer latent values
#' means more data informing each one, which is what governs whether the Laplace
#' approximation is accurate.
#'
#' @param s A structure specification:
#'   `list(type = "us" | "diag" | "rr", rank = <integer, rr only>)`.
#' @param C Integer. Number of category dimensions.
#' @return An integer, or a character label for `ilm_str_label()`.
#' @keywords internal
#' @noRd
ilm_str_npar  <- function(s, C) switch(s$type, us = ilm_ncov(C), diag = as.integer(C), rr = ilm_nrr(C, s$rank))

#' Properties of a category covariance structure
#'
#' Report how many parameters a structure costs (`ilm_str_npar()`), how many latent
#' values it needs per group (`ilm_str_width()`), and a short printing label
#' (`ilm_str_label()`).
#'
#' The width matters as much as the parameter count. A `diag` structure and an
#' `rr(1)` structure can cost the same number of parameters, but `rr(1)` needs
#' only one latent value per group where `diag` needs `C`. Fewer latent values
#' means more data informing each one, which is what governs whether the Laplace
#' approximation is accurate.
#'
#' @param s A structure specification:
#'   `list(type = "us" | "diag" | "rr", rank = <integer, rr only>)`.
#' @param C Integer. Number of category dimensions.
#' @return An integer, or a character label for `ilm_str_label()`.
#' @keywords internal
#' @noRd
ilm_str_width <- function(s, C) switch(s$type, us = C, diag = C, rr = s$rank)

#' Properties of a category covariance structure
#'
#' Report how many parameters a structure costs (`ilm_str_npar()`), how many latent
#' values it needs per group (`ilm_str_width()`), and a short printing label
#' (`ilm_str_label()`).
#'
#' The width matters as much as the parameter count. A `diag` structure and an
#' `rr(1)` structure can cost the same number of parameters, but `rr(1)` needs
#' only one latent value per group where `diag` needs `C`. Fewer latent values
#' means more data informing each one, which is what governs whether the Laplace
#' approximation is accurate.
#'
#' @param s A structure specification:
#'   `list(type = "us" | "diag" | "rr", rank = <integer, rr only>)`.
#' @param C Integer. Number of category dimensions.
#' @return An integer, or a character label for `ilm_str_label()`.
#' @keywords internal
#' @noRd
ilm_str_label <- function(s) if (s$type == "rr") sprintf("rr(%d)", s$rank) else s$type

#' Suggest a reduced rank the data can support
#'
#' Given a grouping factor with `nl` levels, returns the largest rank whose
#' parameter count sits comfortably within the available information. This turns
#' a failing check into a specific, actionable suggestion -- "use `rr(3)`" --
#' rather than vague advice to simplify.
#'
#' The target is `nl/6` parameters rather than `nl/3`. The latter is roughly
#' where fits were observed to break down, so aiming at half of it leaves the
#' recommendation in safe territory instead of at the cliff edge.
#'
#' @param C Integer. Number of category dimensions.
#' @param nl Integer. Number of levels of the grouping factor.
#' @return Integer rank, or `0` if even rank 1 is more than the data support.
#' @keywords internal
#' @noRd
ilm_rec_rank <- function(C, nl) {
  r <- 0L
  for (rr in seq_len(max(1L, C - 1L))) if (ilm_nrr(C, rr) <= nl / 6) r <- rr
  r
}

#' Normalise the random-effects specification
#'
#' Accepts the three ways a random term may be supplied and converts them to one
#' internal form: a bare grouping vector (random intercept), a
#' `list(group =, Z =)` (random slopes), or a `list(basis =)` (a penalised
#' smooth, after reparameterisation by `ilm_smooth()`).
#'
#' @param re_list Named list of random-effect specifications.
#' @param N Integer. Number of rows of data.
#' @return A named list holding, for each term, `kind` (`"group"` or `"basis"`),
#'   `group`, `Z`, `basis`, `d` (within-group dimensions), `nl` (number of
#'   levels, or of basis functions), and for a grouping term its `levels` --
#'   the labels behind the integer codes -- and `factor`, the grouping
#'   variable's name when the formula front end supplied it.
#' @keywords internal
#' @noRd
ilm_norm_re <- function(re_list, N) lapply(re_list, function(e) {
  if (is.list(e) && !is.null(e$basis)) {          # spline / basis term
    Bs <- as.matrix(e$basis)
    list(kind = "basis", basis = Bs, group = NULL, Z = NULL, d = 1L, nl = ncol(Bs))
  } else if (is.list(e)) {                        # random slopes
    Z <- as.matrix(e$Z); g <- factor(e$group)
    list(kind = "group", basis = NULL, group = as.integer(g), Z = Z,
         d = ncol(Z), nl = nlevels(g), levels = levels(g), factor = e$factor)
  } else {                                        # random intercept
    g <- factor(e)
    list(kind = "group", basis = NULL, group = as.integer(g),
         Z = matrix(1, N, 1), d = 1L, nl = nlevels(g), levels = levels(g))
  }
})

#' Convert an mgcv smooth into fixed and random parts
#'
#' A penalised spline can be rewritten as a small set of **fixed** columns -- the
#' unpenalised "null space", typically a linear trend -- plus a set of **random**
#' columns whose coefficients are independent and normally distributed. This is
#' the classical mixed-model representation of a smoother, and it is what allows
#' a spline to be fitted by exactly the same machinery as a random intercept: no
#' new covariance code is required, only a design matrix.
#'
#' `mgcv::smooth2random(type = 2)` performs the reparameterisation.
#'
#' @param spec A smooth specification, for example the result of
#'   `mgcv::s(x, k = 10)` or `mgcv::t2(x, z)`. Note that `mgcv::te()` is
#'   rejected by `smooth2random()`; use `t2()` for tensor products.
#' @param data A data frame containing the smooth's variables.
#' @return A list with `Xf` (fixed null-space columns), `rand` (a list of random
#'   basis blocks, more than one for a tensor product), `sm` (the original
#'   smooth object) and `re` (the full reparameterisation, retained because
#'   [predict.ilm_model()] needs it to rebuild the basis at new covariate values).
#' @references
#' Wood, S. N. (2017). *Generalized Additive Models: An Introduction with R*,
#' 2nd ed. Chapman & Hall/CRC. The standard reference on the mixed-model
#' representation of penalised smoothers.
#'
#' Wood, S. N. (2003). Thin plate regression splines. *Journal of the Royal
#' Statistical Society, Series B*, 65(1), 95--114.
#' @keywords internal
#' @noRd
ilm_smooth <- function(spec, data) {
  ## A variable whose name needs backticks is given a syntactic stand-in for
  ## mgcv, which cannot take one (see ilm_add_standins()). The label keeps the
  ## name as written, and `name_map` goes with the smooth so that prediction
  ## can put the same stand-ins onto new data.
  vars <- ilm_spec_vars(spec)
  bad <- vars[ilm_bq(vars) != vars]
  map <- NULL
  if (length(bad)) {
    stand <- paste0(".ilm_sm", seq_along(bad), ".")
    map <- stats::setNames(bad, stand)
    spec <- ilm_swap_spec(spec, bad, stand, label = FALSE)
    data <- ilm_add_standins(data, map)
  }
  sml <- mgcv::smoothCon(spec, data = data, absorb.cons = TRUE,
                         scale.penalty = TRUE)
  ## A factor `by` makes one smooth per level -- per level after the first,
  ## for an ordered factor -- and only the first was ever kept: every other
  ## level got no curve at all, and the fit said nothing. Refused until each
  ## smooth is its own term.
  if (length(sml) > 1L) {
    by <- spec$by
    if (!is.null(map) && by %in% names(map)) by <- map[[by]]
    labs <- vapply(sml, function(s) s$label, "")
    if (!is.null(map))
      for (i in seq_along(map)) labs <- gsub(names(map)[i], map[[i]], labs,
                                             fixed = TRUE)
    stop(sub("\\)$", "", spec$label), ", by = ", by, ") makes ", length(sml),
         " smooths, one for each level of the factor `", by, "` (",
         paste(labs, collapse = ", "), "), and illume fits one smooth per ",
         "term so far. It is refused rather than fitted wrongly: before this ",
         "check, every smooth after the first was dropped without a word. ",
         "Until each level has its own smooth here, fit this model with ",
         "mgcv::gam().", call. = FALSE)
  }
  ## A factor-smooth interaction with a numeric `by`: the random blocks
  ## smooth2random() returns for it do not carry the `by` values -- measured,
  ## they are the basis without them (10 Nov 2026, mgcv 1.9.1) -- so the fit
  ## was the model with no `by` at all, under a name that said it had one.
  ## Refused until it is handled.
  if (inherits(spec, "fs.smooth.spec") && !identical(spec$by, "NA")) {
    by <- spec$by
    if (!is.null(map) && by %in% names(map)) by <- map[[by]]
    stop(sub("\\)$", "", spec$label), ", bs = \"fs\", by = ", by, "): ",
         "illume does not handle a `by` variable on a factor-smooth ",
         "interaction (bs = \"fs\"). It is refused rather than fitted wrongly: ",
         "before this check, `", by, "` was dropped without a word and the ",
         "model fitted was the one without it. Fit this model with ",
         "mgcv::gam(), or drop `by`.", call. = FALSE)
  }
  sm <- sml[[1L]]
  re <- mgcv::smooth2random(sm, "", type = 2)
  list(Xf = re$Xf, rand = re$rand, sm = sm, re = re, name_map = map)
}

## A smooth's name, as mgcv names the smooth it builds: the term as written,
## "s(x)" or "t2(x,z)", with ":z" after it for a numeric `by` -- the name the
## term, its unpenalised columns ("s(x):z.f1") and its variance go by. The
## name as written alone cannot tell s(x) from s(x, by = z).
#' @keywords internal
#' @noRd
ilm_smooth_label <- function(sp) {
  by <- sp$by
  if (is.null(by) || identical(by, "NA")) sp$label else paste0(sp$label, ":", by)
}

#' Build the table of model checks
#'
#' Each check records a status, what was measured, why it matters, and what to do
#' about it. Statuses are `"OK"`, `"WARN"`, `"FAIL"`, `"BOUNDARY"` (a parameter
#' pinned at zero, where the usual symmetric tests do not apply) and
#' `"INCONCLUSIVE"` (not enough information to judge). The last is deliberate:
#' reporting "assumption satisfied" when the honest answer is "cannot tell" is
#' worse than saying nothing.
#'
#' @param ck An existing checks data frame.
#' @param check Character. Name of the check.
#' @param status Character. One of the statuses above.
#' @param detail Character. What was measured.
#' @param cause Character. Why it matters.
#' @param suggestion Character. What to do about it.
#' @return A checks data frame.
#' @keywords internal
#' @noRd
ilm_new_checks <- function() data.frame(check=character(), status=character(),
                                    detail=character(), cause=character(),
                                    suggestion=character(), stringsAsFactors=FALSE)

## The warning a thin latent budget used to get from its constructor, which
## could not know the family: said here, where the family is known, in the
## words of the obs_per_ar_latent check the fit records -- so the console and
## fit$checks say the same thing. Only below the constructor's old line of 1.5
## observations per latent value, never for a gaussian response (the Laplace
## approximation is exact there), and not when the structure was built with
## verbose = FALSE.
#' @keywords internal
#' @noRd
ilm_ar_budget_warn <- function(pre, ar, fam) {
  ## AR(1) and CAR(1), which their constructors warned for; a random walk's
  ## one latent per observation is the ordinary local-level model, and it
  ## never was
  if (is.null(ar) || !isTRUE(ar$warn_budget) || !ar$type %in% c("ar1", "car1") ||
      identical(fam$name, "gaussian"))
    return(invisible())
  row <- pre[pre$check == "obs_per_ar_latent", , drop = FALSE]
  if (!nrow(row) || row$status == "OK" || !is.finite(ar$obs_per_latent) ||
      ar$obs_per_latent >= 1.5) return(invisible())
  warning("obs_per_ar_latent ", row$status, ": ", row$detail, ". ", row$cause,
          if (nzchar(row$suggestion)) paste0(". Remedy: ", row$suggestion) else "",
          ".", call. = FALSE)
  invisible()
}

#' Build the table of model checks
#'
#' Each check records a status, what was measured, why it matters, and what to do
#' about it. Statuses are `"OK"`, `"WARN"`, `"FAIL"`, `"BOUNDARY"` (a parameter
#' pinned at zero, where the usual symmetric tests do not apply) and
#' `"INCONCLUSIVE"` (not enough information to judge). The last is deliberate:
#' reporting "assumption satisfied" when the honest answer is "cannot tell" is
#' worse than saying nothing.
#'
#' @param ck An existing checks data frame.
#' @param check Character. Name of the check.
#' @param status Character. One of the statuses above.
#' @param detail Character. What was measured.
#' @param cause Character. Why it matters.
#' @param suggestion Character. What to do about it.
#' @return A checks data frame.
#' @keywords internal
#' @noRd
ilm_add_check <- function(ck, check, status, detail, cause = "", suggestion = "")
  rbind(ck, data.frame(check=check, status=status, detail=detail, cause=cause,
                       suggestion=suggestion, stringsAsFactors=FALSE))

#' Checks that can be made before fitting
#'
#' These examine the data and the requested structure only, so they cost nothing
#' and can warn you before a long fit begins. They cover sparse outcome
#' categories, whether each grouping factor has enough levels to support its
#' covariance structure, observations per group, the type of any weights
#' supplied, and the latent budget.
#'
#' @section The latent budget:
#' The most useful check of the set. A mixed model introduces one unobserved
#' ("latent") value per random effect per group. The Laplace approximation is
#' accurate when each latent value is informed by a reasonable amount of data and
#' degrades when it is not.
#'
#' Crucially this is a **global** constraint. A term can pass its own
#' level-count check comfortably and still break the fit, because the model as a
#' whole has more latent values than the data can support. Per-term checks cannot
#' see that; this one can.
#'
#' Thresholds were calibrated by simulation rather than assumed. Fits stayed well
#' behaved at roughly three or more observations per latent value and collapsed
#' below that.
#'
#' @param y Integer vector of category codes.
#' @param J Integer. Number of outcome categories.
#' @param re Normalised random-effects list from [ilm_norm_re()].
#' @param re_struct Named list of covariance structures.
#' @param ar Optional AR(1) specification.
#' @param weights Optional numeric vector of observation weights. When supplied,
#'   information is measured by `sum(weights)` rather than the row count.
#' @return A data frame of checks.
#' @references
#' Joe, H. (2008). Accuracy of Laplace approximation for discrete response mixed
#' models. *Computational Statistics & Data Analysis*, 52(12), 5066--5074.
#' @keywords internal
#' @noRd
ilm_precheck <- function(y, J, re, re_struct, ar = NULL, weights = NULL,
                     family = NULL) {
  ## The category dimensions the fit itself will have. J - 1 is the
  ## multinomial's; an ordered response also has J categories but ONE linear
  ## predictor, and taking J - 1 for it sized a four-category fit's
  ## covariance and latent budget three times over.
  C <- if (is.list(family) && is.function(family$C_of)) family$C_of(J)
       else J - 1L
  ## With weights, information is carried by sum(w), not the row count: a
  ## thousand rows each worth one trial and ten rows each worth a hundred are
  ## not the same amount of data, and the latent budget must use the latter.
  if (is.null(weights)) weights <- rep(1, length(y))
  N <- sum(weights); ck <- ilm_new_checks()
  ## sparse-category checking only makes sense for the multinomial
  if (is.null(family) || identical(family$name, "multinomial")) {
  tabc <- vapply(seq_len(J), function(j) sum(weights[y == j]), 0); mn <- min(tabc)
  ck <- ilm_add_check(ck, "category_counts",
    if (mn < 10) "FAIL" else if (mn < 30) "WARN" else "OK",
    sprintf("smallest category n = %g of %g total (J = %d)", mn, N, J),
    if (mn < 30) "sparse outcome category" else "",
    if (mn < 30) "collapse rare categories, or expect unstable category-specific effects" else "")
  }

  ## Frequency weights ONLY.  Measured, with a NON-informative 10% sample and
  ## w = 10 (where weighting should be a harmless no-op):
  ##   fixed effects inflated 20-130% away from truth (0.9 -> 1.07, 0.2 -> 0.47)
  ##   standard errors understated ~3.5x (ratio 0.28 vs expected 1/sqrt(10)=0.32)
  ## The estimate damage is specific to MIXED models: the weight multiplies the
  ## conditional likelihood INSIDE the Laplace integral, so each cluster looks to
  ## carry w times its real information and the random effects are under-shrunk.
  ## Correct survey handling needs scaled level-specific weights (Pfeffermann et
  ## al. 1998; Rabe-Hesketh & Skrondal 2006) plus a sandwich variance.  Neither
  ## is implemented, so this refuses to stay quiet about it.
  noninteger <- any(abs(weights - round(weights)) > 1e-8)
  ## For a binomial response the weights ARE trial counts, so a constant 60
  ## trials a row is ordinary rather than suspicious; neither rule below
  ## applies to it.
  binom <- identical(family$name, "binomial")
  flat <- !binom && length(weights) > 1L && all(weights == weights[1]) &&
    weights[1] > 1
  ## Sampling weights are often rounded, so being whole numbers proves nothing.
  ## What does give them away is the total: replicate counts sum to the number
  ## of observations they stand for, while sampling weights sum to a
  ## POPULATION. Grouped binomial data is the one legitimate case where the
  ## weights are genuinely large -- they are trial counts -- so it is excluded
  ## rather than warned about every time.
  inflated <- !noninteger && !all(weights == 1) &&
    sum(weights) > 10 * length(weights) && !binom
  wst <- if (noninteger) "FAIL" else if (flat || inflated) "WARN" else "OK"
  mixed <- length(re) > 0L
  ck <- ilm_add_check(ck, "weights_type", wst,
    sprintf("%s weights; range %g to %g, total %g",
            if (all(weights == 1)) "none (all 1)" else if (noninteger) "non-integer" else "integer",
            min(weights), max(weights), sum(weights)),
    if (wst != "OK") paste0(
      if (noninteger) "non-integer weights cannot be replicate counts, so these look like sampling weights"
      else if (inflated) sprintf("the weights total %.0f across %d rows, which is a population rather than a count of replicates, so these look like sampling weights",
                                 sum(weights), length(weights))
      else "every row carries the same weight > 1, which is a scaling rather than replicate counts",
      "; ilm_model() treats weights as FREQUENCIES. The standard errors are then too small by at least sqrt(n / sum(w)), because the likelihood believes it saw sum(w) observations",
      if (mixed)
        ", and in a model with random effects the COEFFICIENTS move too: the weight multiplies the conditional likelihood inside the Laplace integral, so each cluster appears to carry w times its real information and the random effects are under-shrunk"
      else ". The COEFFICIENTS are fine in a fixed-effects fit -- a weighted likelihood is design-consistent for the population parameter -- which is what makes this easy to miss") else "",
    if (wst != "OK") paste0(
      "aggregate genuine replicate counts instead; for a complex sample pass design = ilm_design(weights = , ids = , strata = ) and read the standard errors from ilm_svy_coef()",
      if (mixed) ", which refuses a model with random effects for the reason above" else "") else "")

  lat <- integer(0)
  for (nm in names(re)) {
    e <- re[[nm]]; s <- re_struct[[nm]]; nl <- e$nl
    np <- ilm_str_npar(s, C) + ilm_npar_d(e$d, isTRUE(s$d_cor))
    w  <- ilm_str_width(s, C); lat[nm] <- nl * e$d * w
    ratio <- nl / np
    ## Thresholds calibrated on the J sweep: 4.0 levels/parameter still fit, 2.7
    ## collapsed to a rank-deficient covariance.  They apply to GROUPING factors,
    ## where each level is an independent replicate.  Basis functions are not
    ## replicates -- the 2-D t2() test fit cleanly at 3.0 per parameter -- so the
    ## rule is not applied there until it has its own calibration.
    st <- if (e$kind == "basis") "OK"
          else if (ratio < 3) "FAIL" else if (ratio < 6) "WARN" else "OK"
    sug <- ""
    if (st != "OK") {
      ## A rank is over the CATEGORY dimensions, so with one of them (every
      ## family but the multinomial) rr(1) is the structure already fitted,
      ## and suggesting it offered "1 parameters instead of 1". What can come
      ## down there is the random slope, or its correlation with the intercept.
      if (C >= 2L && s$type %in% c("us", "diag")) {
        r <- ilm_rec_rank(C, nl)
        ## Prefer rr over diag: at equal parameter count rr also cuts the latent
        ## width from C to r, which ran ~2.6x faster over 3 seeds in
        ## test_diag_vs_rr.R.  Both converged there, so this is a cost argument,
        ## not a demonstrated stability one.
        sug <- if (r >= 1)
          sprintf("use rr(%d) for this term: %d parameters instead of %d, and latent width %d instead of %d",
                  r, ilm_nrr(C, r), ilm_str_npar(s, C), r, C)
        else sprintf("use rr(1): %d parameters, latent width 1 (diag costs the same but leaves the width at %d)", C, C)
      } else if (C >= 2L && isTRUE(s$rank > 1L)) {
        sug <- sprintf("lower the rank below %d for this term, or drop this grouping factor", s$rank)
      } else sug <- paste0(
        if (C >= 2L) "the rank is already 1; " else "",
        if (e$d > 1L) paste0(if (isTRUE(s$d_cor)) "drop the intercept-slope correlation (d_cor = FALSE) or " else "",
                             "remove the random slope; or ") else "",
        "pool levels of this grouping factor, or drop it")
    }
    unit <- if (e$kind == "basis") "basis functions" else "levels"
    ck <- ilm_add_check(ck, paste0("re_levels[", nm, "]"), st,
      sprintf("%d %s for %d covariance parameters (%.1f per parameter); %s, C = %d%s",
              nl, unit, np, ratio, ilm_str_label(s), C,
              if (e$d > 1L) sprintf(", %d random-effect dimensions", e$d) else ""),
      if (st != "OK") sprintf("too few %s for this category covariance structure; below about 3 per parameter it fails outright", unit) else "",
      sug)
    if (e$kind != "basis") {          # a basis term has no grouping levels
      ope <- N / nl
      ck <- ilm_add_check(ck, paste0("obs_per_level[", nm, "]"),
        if (ope < 2) "FAIL" else if (ope < 5) "WARN" else "OK",
        sprintf("%.1f observations per level", ope),
        if (ope < 5) "little information per group" else "",
        if (ope < 5) "drop this grouping factor or pool levels" else "")
    }
  }
  if (!is.null(ar)) lat["ar"] <- ilm_ar_nlat(ar) * C

  ## ---- GLOBAL latent budget -------------------------------------------------
  ## The binding constraint is total observations per latent VALUE, not any
  ## per-term level ratio.  Two independent experiments agree on the threshold:
  ##   AR experiment  -- 1 obs/latent failed, 4 recovered cleanly
  ##   J sweep        -- 3.13 obs/latent fit, 2.88 collapsed
  ## A term can pass its own level check and still break the fit this way.
  ## Nothing is integrated out in a fixed-effects-only model, so the latent
  ## budget does not apply and reporting it would be meaningless.
  tot <- sum(lat)
  if (tot == 0L) return(ck)
  ratio <- N / tot

  ## THE BUDGET DOES NOT APPLY TO A GAUSSIAN MODEL.
  ##
  ## Everything above measures how much the Laplace approximation is being
  ## asked to do. With a gaussian response and gaussian latents the model is
  ## linear-Gaussian, the integral over the latents is a gaussian integral, and
  ## the Laplace "approximation" evaluates it EXACTLY -- there is no
  ## approximation error to run out of observations for. Measured: illume's
  ## log-likelihood agrees with lme4 and nlme, which compute that integral in
  ## closed form, to four decimal places.
  ##
  ## This matters because CAR(1) puts one latent value under every observation
  ## by construction, so the thresholds below -- calibrated on MULTINOMIAL
  ## experiments, where one categorical observation says very little about its
  ## own latent -- would FAIL every correctly specified continuous-time model.
  ## Over 400 replicates at exactly 1.00 observations per latent, Wald coverage
  ## for a fixed effect came back 0.955, 0.937 and 0.949 against a nominal
  ## 0.95, with standard-error ratios of 0.98, 0.98 and 0.97.
  ##
  ## What can still go wrong for a gaussian model is identifiability rather
  ## than approximation -- a latent process and the residual describing the
  ## same variation -- and that surfaces as a non-positive-definite Hessian,
  ## which has its own check after the fit.
  gaus <- !is.null(family) &&
    identical(if (is.list(family)) family$name else family, "gaussian")
  st <- if (gaus) "OK" else
        if (ratio < 3) "FAIL" else if (ratio < 5) "WARN" else "OK"
  ## PROVISIONAL FOR ONE LINEAR PREDICTOR. These row thresholds were
  ## calibrated on multinomial data, where one categorical observation says
  ## little about its latent value. A count says more: 40 of 40 Poisson AR(1)
  ## fits at one observation per cell had positive definite Hessians and an
  ## unattenuated rho, and forecast coverage was nominal, yet every one was
  ## FAILED here. Until the thresholds are recalibrated on the information
  ## each latent value carries (studies/scripts/latent_budget.R), a family
  ## with one linear predictor is warned, not failed.
  prov <- !gaus && C == 1L
  if (prov && st == "FAIL") st <- "WARN"
  sug <- ""
  if (st != "OK") {
    big <- names(lat)[which.max(lat)]
    target <- N / 5                                  # latent budget for the OK band
    if (big %in% names(re)) {
      e <- re[[big]]; s <- re_struct[[big]]; w <- ilm_str_width(s, C)
      keep <- max(1L, as.integer(floor((lat[big] - (tot - target)) / (e$nl * e$d))))
      lead <- sprintf("total latent budget for %g observations is about %d; term '%s' contributes %d (%s, width %d)",
                      N, as.integer(target), big, lat[big], ilm_str_label(s), w)
      ## a lower rank helps only if it is lower than the width already
      ## fitted; at width 1 -- every family but the multinomial -- rr(1)
      ## is the term as it stands
      sug <- if (keep < w)
        sprintf("%s. rr(%d) would cut it to %d", lead, keep, as.integer(e$nl * e$d * keep))
      else if (identical(e$kind, "basis"))
        paste0(lead, ". Lower the basis dimension k of this smooth")
      else paste0(lead, if (e$d > 1L) ". Remove its random slopes, or drop the term"
                        else ". Drop the term, or pool its levels")
    } else sug <- sprintf("total latent budget for %g observations is about %d; the AR term contributes %d -- coarsen its time grid",
                          N, as.integer(target), lat[["ar"]])
  }
  ck <- ilm_add_check(ck, "latent_budget", st,
    sprintf("%.2f observations per latent value (%g observations, %d latent values: %s)%s",
            ratio, N, tot, paste(sprintf("%s %d", names(lat), lat), collapse = ", "),
            if (gaus) "; not a constraint for a gaussian response, where the Laplace approximation is exact" else ""),
    if (st != "OK") paste0("too few observations per latent value; the Laplace approximation attenuates the variance components and the covariance estimates go rank deficient, even when every individual term passes its own level check",
                           if (prov) ". For a family with one linear predictor this line is provisional -- it was set on categorical data, where one observation says less about its latent value -- so it warns rather than fails" else "") else "",
    sug)

  if (!is.null(ar)) {
    nlat <- ilm_ar_nlat(ar); r2 <- N / nlat
    lab <- switch(ar$type, car1 = "CAR(1)", rw1 = "random-walk", "AR")
    ## For a gaussian response this ratio is reported but not failed on, for
    ## the reason given above: one latent per observation is what continuous
    ## time produces, and coverage there is nominal.
    thin <- !gaus && r2 < 4
    ## provisional for one linear predictor, as the budget above is
    ck <- ilm_add_check(ck, "obs_per_ar_latent",
      if (gaus) "OK" else if (r2 < 2 && !prov) "FAIL" else if (r2 < 4) "WARN" else "OK",
      sprintf("%.2f observations per %s latent time point (%d time points)%s",
              r2, lab, as.integer(nlat),
              if (gaus && r2 < 1.5) paste0("; the Laplace approximation is exact for a gaussian ",
                                            "response, but with so few observations per latent value ",
                                            "the residual SD and the latent SD are weakly separable, and ",
                                            "the hold pass holds whichever the likelihood cannot place ",
                                            "(see the hessian check)")
              else if (gaus && r2 < 4) "; expected for continuous time and not a problem for a gaussian response"
              else ""),
      if (thin) paste0("the latent process carries about ", if (prov) "one" else "one categorical",
                       " observation per latent value; Laplace attenuates the variance components",
                       if (identical(ar$type, "rw1")) "" else " and rho is driven toward the boundary",
                       if (prov) ". For a family with one linear predictor this line is provisional -- it was set on categorical data -- so it warns rather than fails" else "") else "",
      if (thin) {
        switch(ar$type,
               car1 = "coarsen the time passed to ilm_car1() so observations share a latent value",
               rw1 = "coarsen the time passed to ilm_rw1() so observations share a latent value",
               "coarsen the AR time grid so observations share a latent value")
      } else "")
  }
  ck
}

#' Checks that require a fitted model
#'
#' Covers optimiser convergence, the gradient at the solution, whether the
#' Hessian is positive definite, collapsed variances, rank deficiency of each
#' category covariance, the within-group intercept-slope covariance, an AR
#' parameter at its boundary, and near-aliased parameter pairs.
#'
#' Two of these are subtler than they appear. A category covariance can be
#' numerically **singular while every pairwise correlation remains modest**, so
#' rank is assessed through eigenvalues rather than correlations. And a
#' reduced-rank term is *supposed* to be singular, so there the test is applied
#' within the term's own declared subspace instead, which avoids a guaranteed
#' false alarm.
#'
#' Checks also cross-reference one another: a rank-deficient covariance reports a
#' different likely cause depending on whether a pre-fit check had already
#' flagged that same term.
#'
#' @param opt Optimiser output from [stats::nlminb()].
#' @param obj The `RTMB` objective object.
#' @param sdr Output of `TMB::sdreport()`.
#' @param C Integer. Number of category dimensions.
#' @param has_ar Logical. Whether an AR(1), CAR(1) or random-walk term was
#'   fitted.
#' @param gap For CAR(1), the gaps between consecutive observations, so the
#'   boundary check can judge the correlation across a typical gap rather than
#'   across one time unit.
#' @param ar_type The term's type. A random walk has no correlation to check.
#' @param disp For a dispersion held at its limit, its `family` and `value`.
#' @param pre The pre-fit checks, used for cross-referencing.
#' @param Sig Named list of fitted category covariance matrices.
#' @param Sigd Named list of fitted within-group covariance matrices.
#' @param re_struct Named list of covariance structures.
#' @param kinds Named list marking each term `"group"` or `"basis"`.
#' @param pnames Character vector of parameter names.
#' @param avoided Logical. Whether the fit used `boundary = "avoid"`, in which
#'   case the remedies do not offer it again.
#' @return A data frame of checks.
#' @keywords internal
#' @noRd
ilm_postcheck <- function(opt, obj, sdr, C, has_ar, pre, Sig, Sigd, re_struct, kinds = NULL,
                      pnames = NULL, gap = NULL, hess = NULL,
                      boundary = character(0), avoided = FALSE,
                      ar_type = NULL, disp = NULL, fam_name = NULL,
                      ysd = NA_real_, restarts = NULL, Vb = NULL) {
  how <- if (is.null(hess)) "tmb" else hess$how
  ## The remedy a boundary check names. Under the default the penalised
  ## alternative is named with what it costs; a fit that already used it
  ## has only the structural remedies left.
  alt <- if (isTRUE(avoided)) "" else paste0(
    "; or refit with boundary = \"avoid\", which keeps it off the boundary ",
    "with a small penalty -- it is then assumed nonzero rather than ",
    "estimated at zero, so do not test whether it is zero, and it comes out ",
    "larger, with the fixed effects of a binary or categorical outcome a ",
    "little further from zero")
  held <- if (is.null(hess)) character(0) else hess$held
  kind_of <- function(nm) if (!is.null(kinds) && nm %in% names(kinds)) kinds[[nm]] else "group"
  ck <- ilm_new_checks()
  ## The gradient along a held direction is reported, not judged. A term held
  ## at its boundary estimate sits where the likelihood is flat, or running off
  ## to a limit -- a negative binomial's k chasing infinity has a gradient that
  ## decays without reaching zero -- and its estimate is not interpreted: in a
  ## 38,400-row fit whose k was held at 3.7e8, the largest gradient (1.4e-2)
  ## was along k alone. So the held directions (hess$dirs, in the
  ## coordinates of opt$par, orthonormal) are projected out, and the rest of
  ## the gradient says whether the fit is at a stationary point.
  gs <- ilm_grad_judged(tryCatch(as.numeric(obj$gr(opt$par)), error = function(e) NA_real_),
                        if (length(held)) hess$dirs else NULL)
  g <- gs$judged; g_held <- gs$held
  ## a gradient that is not finite is as far from a stationary point as any
  if (!is.finite(g)) g <- Inf
  ## nlminb's code 8, "false convergence", means it could not verify a descent
  ## direction from where it stopped -- not that it is far from a solution. The
  ## first-order condition is the gradient, and where that is small the
  ## stopping code is a heuristic disagreeing with the arithmetic. Measured on
  ## 60 flexible parametric survival fits, the 21 reporting code 8 had a
  ## maximum gradient of 3.7e-03 against 3.1e-03 for those reporting success,
  ## and recovered the same coefficients to within Monte Carlo error: -0.542,
  ## 0.273, 0.699 against -0.539, 0.251, 0.696, for a truth of -0.541, 0.258,
  ## 0.690. Grading those FAIL discards a third of perfectly good fits.
  ## Restarts from the solution that come back to the same optimum answer the
  ## code: the fit is finished, and the code says the likelihood is flat
  ## there. They begin at the solution, so they say nothing about optima
  ## elsewhere, and the line says so. Reported on one data set in two row orders, nlminb gave code 8 in
  ## one and success in the other at the same optimum -- the code follows the
  ## path, not the answer.
  rs_same <- !is.null(restarts) && isTRUE(restarts$same) && g <= 1e-2
  ## Where the gradient stopped being finite, the optimiser was cut off, not
  ## done, however small the gradient is where it stopped (see ilm_nlminb).
  ## Where that happened from every start, restarting is advice the fit has
  ## already taken, so the suggestion is the rest of it.
  nonfin <- isTRUE(opt$nonfinite)
  allst <- nonfin && isTRUE(opt$all_starts)
  sugg_restart <- if (allst) "simplify the random structure, or check the response's scale"
                  else "restart from the current estimates, or simplify the random structure"
  ck <- ilm_add_check(ck, "optimizer",
    if (nonfin) "FAIL" else if (opt$convergence == 0 || rs_same) "OK"
    else if (g <= 1e-2) "WARN" else "FAIL",
    if (nonfin) sprintf("nlminb code %d: %s", opt$convergence, opt$message)
    else paste0(sprintf("nlminb code %d (%s)", opt$convergence, opt$message),
           if (rs_same && opt$convergence != 0)
             sprintf(paste0("; restarted %d time%s from its own solution, the optimiser ",
                            "stayed there, so the code reflects a flat likelihood, not an ",
                            "unfinished fit. These restarts confirm where the fit stopped; ",
                            "they do not search for other optima ",
                            "(see the gradient and latent_budget checks)"),
                     restarts$n, if (restarts$n == 1L) "" else "s") else "",
           if (!is.null(restarts) && restarts$failed > 0L)
             "; a restart from the solution met a non-finite gradient and was set aside"
           else ""),
    if (nonfin)
      paste0("the objective's arithmetic broke down where the optimiser went",
             if (allst) " from every start" else "", ", so it stopped short of an optimum")
    else if (opt$convergence != 0 && !rs_same)
      paste0("optimizer stopped without meeting its tolerance",
             if (g <= 1e-2)
               "; the gradient is small, so this is its stopping rule rather than the fit"
             else "") else "",
    if (nonfin) sugg_restart else "")
  ck <- ilm_add_check(ck, "gradient",
    if (g > 1e-2) "FAIL" else if (g > 1e-3) "WARN" else "OK",
    paste0(sprintf("max |gradient| = %.2e", g),
           if (is.finite(g_held))
             sprintf("; along the held %s: %.2e, not judged (held at its estimate)",
                     paste(held, collapse = ", "), g_held) else ""),
    if (g > 1e-3) "not at a stationary point" else "",
    if (g > 1e-3) sugg_restart else "")
  pd <- isTRUE(sdr$pdHess)
  ## a held term's rows are NA by design, so only the rest is judged
  cfd <- diag(sdr$cov.fixed)
  judged <- if (length(held)) is.finite(cfd) else rep(TRUE, length(cfd))
  anyNaN <- any(!is.finite(cfd[judged])) || any(cfd[judged] <= 0)
  lb <- pre$status[pre$check == "latent_budget"]
  held_cov <- setdiff(held, "dispersion")
  if (identical(how, "reduced")) {
    ## every outer parameter held at its boundary (see ilm_hess_recover()):
    ## never a clean pass, since group-level results assume no variation
    hq <- paste(sQuote(held, FALSE), collapse = ", ")
    ck <- ilm_add_check(ck, "hessian", "WARN",
      sprintf("every variance parameter is at its boundary (%s): all are held, and the fit reduces to the plain model without its random terms", hq),
      paste0("the model's variances are the only parameters the optimiser ",
             "estimates here -- under REML the fixed effects are integrated out -- ",
             "and every one of them is at zero or its limit, so the data show no ",
             "variation between groups beyond the fixed effects"),
      paste0("the fixed effects and their standard errors are the plain ",
             "model's and are usable. Group-level predictions and their intervals ",
             "are conditional on those variances being zero and leave out their ",
             "uncertainty, so do not read them as group estimates; ",
             "ilm_remedies() lists what keeps a variance off zero. Refitting with ",
             "reml = FALSE holds the terms the usual way"))
  } else if (identical(how, "boundary") && !anyNaN && !length(held_cov)) {
    ## only the dispersion is held; its own check below says why
    ck <- ilm_add_check(ck, "hessian", "BOUNDARY",
      "flat along the dispersion, which is at its limit; that direction is held at its estimate",
      "the dispersion has run to its limit, where the likelihood is flat in it",
      "the fixed effects, their standard errors and tests ARE usable; see the dispersion_limit check")
  } else if (identical(how, "boundary") && !anyNaN) {
    hq <- paste(sQuote(held_cov, FALSE), collapse = ", ")
    ck <- ilm_add_check(ck, "hessian", "BOUNDARY",
      sprintf("flat along the covariance of %s, where it reaches its boundary; that direction is held at its estimate", hq),
      paste0("the covariance of ", hq, " sits at the edge of its range -- a ",
             "variance of zero, or a correlation of +/-1 -- so the likelihood ",
             "is flat in the direction that reaches it, which has no standard error"),
      paste0("the fixed effects, their standard errors and tests ARE usable: ",
             "only the direction the data cannot resolve is held, and ",
             "everything else is estimated, which gives the standard errors of ",
             "the model the boundary reduces this one to -- a covariance of ",
             "lower rank, or the term dropped. The covariance itself is not to ",
             "be read. If the term is not needed, drop it: at a variance of ",
             "zero the fixed effects do not change"))
  } else
  ck <- ilm_add_check(ck, "hessian",
    if (!pd || anyNaN) "FAIL" else "OK",
    sprintf("positive definite: %s%s; non-finite or non-positive variances: %s",
            pd, if (identical(how, "recomputed") && pd)
              " (recomputed: the first, coarser Hessian was not)" else "",
            anyNaN),
    if (!pd || anyNaN) paste0("likelihood is flat in at least one direction (a ridge)",
      if (length(lb) && lb %in% c("WARN", "FAIL")) "; the latent budget check also failed, which is the likely driver" else "") else "",
    if (!pd || anyNaN) "simplify the covariance structure; standard errors are unusable until this is resolved" else "")
  if (!is.null(disp)) {
    w <- ilm_disp_limit_words(disp$family, disp$value, disp$ysd)
    ## "held" only where the fit holds it: what this check says and what the
    ## hessian check and the draws do must agree
    if (!"dispersion" %in% held)
      w$detail <- sub("where it is held at its estimate",
                      "but NOT held: no covariance holding it could be formed (see the hessian check)",
                      w$detail, fixed = TRUE)
    ck <- ilm_add_check(ck, "dispersion_limit", "BOUNDARY", w$detail, w$why,
                        w$remedy)
  }
  ## A fixed-effects-only model reports nothing, and asking for an empty
  ## summary warns; treat it as no reported quantities rather than an error.
  rp <- tryCatch(suppressWarnings(summary(sdr, "report")),
                 error = function(e) matrix(numeric(0), 0, 4))
  est <- if (nrow(rp)) rp[, 1] else numeric(0)
  nmv <- if (nrow(rp)) rownames(rp) else character(0)
  ## Grouping terms only.  For a basis (spline) term a component shrinking to
  ## zero is how penalisation WORKS -- it is reported by smooth_shrinkage below.
  ## A term the fit HOLDS at its boundary is at zero, wherever on the flat
  ## ridge the optimiser stopped: an SD held at 1.04e-03 used to read OK here
  ## while the hessian check said it was held. Held counts as zero below the
  ## line the hold rule itself uses -- a term held for a correlation at its
  ## edge, with its SDs identified, is not.
  gnm <- Filter(function(nm) kind_of(nm) != "basis", names(Sig))
  if (length(gnm)) {
    sdmin <- vapply(gnm, function(nm)
      min(sqrt(pmax(diag(as.matrix(Sig[[nm]])), 0))), 0)
    rel <- identical(fam_name, "gaussian") && is.finite(ysd)
    line <- vapply(gnm, function(nm)
      if (identical(nm, "ar")) (if (rel) ilm_ar_sd_limit * ysd else 1e-3)
      else if (rel) ilm_re_sd_limit * ysd else ilm_re_sd_limit, 0)
    held0 <- gnm %in% held & sdmin < line & sdmin >= 1e-3
    bad <- sdmin < 1e-3 | held0
    ck <- ilm_add_check(ck, "variance_boundary", if (any(bad)) "WARN" else "OK",
      paste0(sprintf("smallest random-effect SD across grouping terms = %.2e", min(sdmin)),
             if (any(held0)) paste0("; held at zero: ", paste(sprintf(
               "%s (the optimiser stopped at %.2e)", gnm[held0], sdmin[held0]),
               collapse = ", ")) else ""),
      if (any(bad)) "a random-effect variance has collapsed to zero" else "",
      if (any(bad)) paste0("drop that term if the design does not call for ",
                           "it; if it does -- repeated measures, say -- keep ",
                           "it", alt) else "")
  }
  ## Penalised-out smooth components: informative, not a failure -- unless the
  ## whole smooth vanishes, which means the term has no effect at all.
  for (nm in names(Sig)) {
    if (kind_of(nm) != "basis") next
    sv <- sqrt(diag(Sig[[nm]])); z <- sv < 1e-3
    ck <- ilm_add_check(ck, paste0("smooth_shrinkage[", nm, "]"),
      if (all(z)) "FAIL" else "OK",
      sprintf("%d of %d category components penalised to zero (SDs: %s)",
              sum(z), length(sv), paste(sprintf("%.3g", sv), collapse = ", ")),
      if (all(z)) "the smooth's penalised part was shrunk to zero: these data show no curvature in this term beyond its unpenalised part" else "",
      ## Not "drop the term": the unpenalised part -- for s(x), a straight
      ## line in x -- sits in the fixed effects and is still fitted. Swapping
      ## s(x) for x gives the same likelihood with one parameter fewer;
      ## dropping s(x) would take the line out too.
      if (all(z)) sprintf("replace '%s' with its unpenalised part, which is all the fit kept -- for a smooth of one variable, that variable as a straight line (ilm_remedies() writes the formula)", nm) else "")
  }
  ## Eigenvalue rank check.  For C > 2 a category covariance can be numerically
  ## singular while every pairwise correlation stays modest.  A reduced-rank term
  ## is SUPPOSED to be singular, so there we test conditioning within its own
  ## r-dimensional subspace instead.
  for (nm in names(Sig)) {
    if (kind_of(nm) == "basis") next      # rank deficiency here is penalisation
    s <- if (nm %in% names(re_struct)) re_struct[[nm]] else list(type = "us")
    ev <- sort(eigen(Sig[[nm]], only.values = TRUE, symmetric = TRUE)$values, decreasing = TRUE)
    keep <- if (s$type == "rr") seq_len(s$rank) else seq_along(ev)
    rt <- min(ev[keep]) / max(ev[keep])
    lv <- pre$status[pre$check == paste0("re_levels[", nm, "]")]
    ck <- ilm_add_check(ck, paste0("sigma_rank[", nm, "]"),
      if (rt < 1e-6) "FAIL" else if (rt < 1e-3) "WARN" else "OK",
      if (s$type == "rr") sprintf("eigenvalue ratio within the rank-%d subspace = %.1e", s$rank, rt)
      else sprintf("eigenvalue ratio min/max = %.1e", rt),
      if (rt < 1e-3) paste0(
        "estimated category covariance is numerically rank deficient (fewer effective dimensions than it was given)",
        if (length(lv) && lv %in% c("WARN", "FAIL"))
          "; the pre-fit level count for this term was already flagged"
        else if (length(lb) && lb %in% c("WARN", "FAIL"))
          "; this term's own level count was adequate, so the global latent budget is the likely cause" else "") else "",
      if (rt < 1e-3) {
        if (s$type == "rr") sprintf("lower the rank below %d for this term", s$rank)
        else paste0("use a reduced-rank (rr) category covariance for this term",
                    alt)
      } else "")
  }
  ## Within-group (intercept/slope) covariance.  Distinct from sigma_rank, which
  ## looks at the CATEGORY dimension; this one catches an intercept-slope
  ## correlation running to +/-1, which makes Sigma_d singular.
  ## Sigma_d can be singular for two DIFFERENT reasons, which need different
  ## remedies: a slope variance collapsing to zero, or a correlation at +/-1.
  ## Report them separately -- an eigenvalue ratio alone cannot tell them apart.
  for (nm in names(Sigd)) {
    Sd <- Sigd[[nm]]; sv <- sqrt(diag(Sd)); rel <- sv[-1] / sv[1]
    Rd <- Sd / outer(sv, sv); mxc <- max(abs(Rd[upper.tri(Rd)]))
    if (any(rel < 1e-3)) {
      st <- "FAIL"
      dt <- sprintf("smallest slope SD, relative to the intercept, = %.2e (correlation %.3f)", min(rel), mxc)
      wy <- "a random-slope variance has collapsed to zero: these data do not support an independent slope for this term"
      tr <- paste0(sprintf("remove the random slope from term '%s', keeping its random intercept", nm),
                   alt)
    } else if (mxc > 0.99) {
      st <- if (mxc > 0.999) "FAIL" else "WARN"
      dt <- sprintf("largest |intercept-slope correlation| = %.4f", mxc)
      wy <- "intercept and slope are (near) perfectly correlated, so Sigma_d is singular and the slope adds no independent dimension"
      tr <- paste0(sprintf("set d_cor = FALSE for term '%s' to drop the intercept-slope correlation, or remove the random slope", nm),
                   alt)
    } else {
      st <- "OK"
      dt <- sprintf("slope/intercept SD ratio %.3f, |correlation| %.3f", min(rel), mxc)
      wy <- ""; tr <- ""
    }
    ck <- ilm_add_check(ck, paste0("sigma_within[", nm, "]"), st, dt, wy, tr)
  }
  ## a random walk has no correlation parameter: its one boundary, a variance
  ## of zero, is the covariance check's
  if (has_ar && !identical(ar_type, "rw1")) {
    rho <- est[nmv == "rho"]
    lat <- pre$status[pre$check == "obs_per_ar_latent"]
    ## Judge the correlation across a TYPICAL gap, not across one time unit.
    ## Under CAR(1) rho is per unit of time, so with fine units (days, seconds)
    ## it sits at 0.999-something for a process that is nowhere near a random
    ## walk over the window actually observed.
    car <- !is.null(gap) && length(gap)
    eff <- if (length(rho) && car) rho^stats::median(gap) else rho
    lbl <- if (car) sprintf("rho = %.4f per time unit, %.4f across the median gap of %s",
                            if (length(rho)) rho else NA_real_,
                            if (length(eff)) eff else NA_real_,
                            signif(stats::median(gap), 3))
           else sprintf("rho = %.4f", if (length(rho)) rho else NA_real_)
    ck <- ilm_add_check(ck, "rho_boundary",
      if (length(eff) && abs(eff) > 0.99) "FAIL" else if (length(eff) && abs(eff) > 0.95) "WARN" else "OK",
      lbl,
      if (length(eff) && abs(eff) > 0.95)
        paste0("the process is near a random walk",
               if (length(lat) && lat %in% c("WARN", "FAIL"))
                 "; the obs-per-AR-latent check also failed, which is the likely driver" else "") else "",
      if (length(eff) && abs(eff) > 0.95)
        paste0("coarsen the ", if (car) "CAR(1)" else "AR", " time grid or drop the term") else "")
  }
  cf <- sdr$cov.fixed
  pnm <- if (!is.null(pnames) && !is.null(cf) && length(pnames) == ncol(cf)) pnames
         else make.unique(names(obj$par))
  ## Under REML the coefficients are integrated out, so cov.fixed holds only
  ## the variance parameters, and this check read OK without ever looking at
  ## the coefficients -- "0.000 (theta <-> theta)" on a fit with one variance.
  ## Their covariance `Vb` (from the joint precision) is put beside the
  ## variances', the two blocks taken as uncorrelated: under REML the
  ## coefficients are estimated given the variances.
  if (!is.null(Vb) && !is.null(cf)) {
    nb <- nrow(Vb)
    ok_names <- !is.null(pnames) && length(pnames) == nb + ncol(cf)
    pnm <- if (ok_names) pnames[-seq_len(nb)] else make.unique(names(obj$par))
    bnm <- if (ok_names) pnames[seq_len(nb)] else paste0("beta", seq_len(nb))
  }
  ## a term held at its boundary has no covariance to correlate; judge the rest
  if (!is.null(cf) && length(held)) {
    ok <- is.finite(diag(cf))
    cf <- cf[ok, ok, drop = FALSE]; pnm <- pnm[ok]
  }
  if (!is.null(Vb) && !is.null(cf)) {
    k1 <- nb; k2 <- ncol(cf)
    cc <- matrix(0, k1 + k2, k1 + k2)
    cc[seq_len(k1), seq_len(k1)] <- as.matrix(Vb)
    if (k2) cc[k1 + seq_len(k2), k1 + seq_len(k2)] <- cf
    cf <- cc; pnm <- c(bnm, pnm)
  }
  ## the blocks are set apart by construction under REML, so the line says
  ## what it does not see: a coefficient nearly confounded with a variance
  ## (a between-group covariate with few groups) shows under ML only
  not_seen <- if (!is.null(Vb)) paste0("; under REML, correlations between ",
    "coefficients and variance parameters are not assessed") else ""
  if (!is.null(cf) && ncol(cf) == 1L && all(is.finite(cf)) && all(diag(cf) > 0)) {
    ck <- ilm_add_check(ck, "parameter_aliasing", "OK",
      paste0(sprintf("one parameter only (%s): nothing to correlate", pnm[1]), not_seen), "", "")
  } else if (!is.null(cf) && length(cf) && all(is.finite(cf)) && all(diag(cf) > 0)) {
    cm <- cov2cor(cf); cm[!upper.tri(cm)] <- 0
    ## the pair from the upper triangle only: where every correlation is 0 (two
    ## uncorrelated blocks), matching the zeroed diagonal named a parameter
    ## against itself
    mx <- max(abs(cm[upper.tri(cm)]))
    ij <- which(upper.tri(cm) & abs(cm) == mx, arr.ind = TRUE)[1, ]
    pair <- sprintf("%s <-> %s", pnm[ij[1]], pnm[ij[2]])
    ck <- ilm_add_check(ck, "parameter_aliasing",
      if (mx > 0.995) "FAIL" else if (mx > 0.95) "WARN" else "OK",
      paste0(sprintf("largest |parameter correlation| = %.3f (%s)", mx, pair), not_seen),
      if (mx > 0.95) sprintf("these data cannot separate %s from %s", pnm[ij[1]], pnm[ij[2]]) else "",
      if (mx > 0.95) "remove one of the two competing terms from the model" else "")
  } else {
    ck <- ilm_add_check(ck, "parameter_aliasing", "INCONCLUSIVE",
      "covariance of fixed parameters unavailable", "Hessian not usable", "")
  }
  ## A covariance at its boundary -- whether it had to be held for the Hessian
  ## or the Hessian was positive definite anyway -- is not a failure of the
  ## fit when the fixed effects are usable. The checks that say WHY it is
  ## there keep their explanation and remedy, but report BOUNDARY rather than
  ## FAIL, so the verdict agrees with the standard errors above it. Measured:
  ## a site covariance fitted at a correlation of -1, with a positive definite
  ## Hessian and standard errors within 4% of the model without the term,
  ## used to be graded FAIL, with "the standard errors are not usable".
  at <- union(held, boundary)
  if (!identical(how, "none") && length(at)) {
    tags <- c(sprintf("sigma_rank[%s]", at), sprintf("sigma_within[%s]", at),
              sprintf("smooth_shrinkage[%s]", at),
              if ("ar" %in% at) "rho_boundary")
    hit <- ck$check %in% tags & ck$status == "FAIL"
    ck$status[hit] <- "BOUNDARY"
  }
  ck
}

## ---- when the Hessian says no -------------------------------------------------
##
## TMB's sdreport() judges the Hessian of the Laplace objective by differencing
## its gradient ONCE, with a fixed step of 1e-3. That is coarse wherever the
## curvature is small -- near a variance boundary above all -- and it calls
## Hessians indefinite that are not. glmmTMB recomputes the Hessian more
## accurately before giving up (numDeriv::jacobian() in its finalizeTMB()),
## which is much of why it reports fewer failures on the same data. This is the
## same idea without the dependency: central differences of the EXACT gradient
## RTMB already provides, with one Richardson step.
##
## When a variance component really does sit at the edge of its range -- an SD
## of zero, a correlation of +/-1, an AR(1) correlation at its limit -- the
## likelihood is flat in that direction and no Hessian over EVERY parameter is
## positive definite, however accurately it is computed. The fixed effects are
## still identified, though, and their covariance holding the flat direction
## at its estimate is well defined: the Hessian with that direction removed.
## At a variance of zero it is the covariance of the model without the term,
## and at a correlation of +/-1 that of the model with a covariance of lower
## rank -- which is the model the data are describing (see ilm_hess_recover()).
##
## Only covariance parameters are ever held -- the flat directions of the
## terms at the boundary, and failing that whole terms, the ones at the
## boundary first, as lme4 falls back to for a GLMM whose full Hessian fails
## -- and a dispersion at its unbounded limit (ilm_disp_limit). If what is
## left is still singular -- separation, aliased columns -- nothing is held,
## and the fit stays a failure. glmmTMB accepts
## any Hessian whose smallest eigenvalue beats machine epsilon, which lets a
## boundary variance through with a standard error in the billions; a
## boundary is treated as one here instead.

## Positive definite on a scale-free test (the reasons for it are given where
## ilm_hess_recover() uses it).
#' @keywords internal
#' @noRd
ilm_pd <- function(M) {
  dg <- diag(M)
  if (!length(dg) || any(!is.finite(dg)) || any(dg <= 0)) return(FALSE)
  S <- M / sqrt(outer(dg, dg))
  ev <- tryCatch(eigen(S, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  all(is.finite(ev)) && min(ev) > 1e-6 &&
    !inherits(try(chol(M), silent = TRUE), "try-error")
}

## Hessian of `fn` from its exact gradient: central differences at steps s and
## s/2, combined so the leading error term cancels.
#' @keywords internal
#' @noRd
ilm_hessian <- function(gr, par, h = 1e-4) {
  n <- length(par); H <- matrix(NA_real_, n, n)
  for (i in seq_len(n)) {
    s <- h * max(abs(par[i]), 1)
    e <- numeric(n); e[i] <- 1
    d1 <- (gr(par + s * e) - gr(par - s * e)) / (2 * s)
    d2 <- (gr(par + s / 2 * e) - gr(par - s / 2 * e)) / s
    H[, i] <- (4 * d2 - d1) / 3
  }
  (H + t(H)) / 2
}

## The covariance parameters, by term, as positions in the optimised vector;
## which of those terms sit at the boundary; and which positions may never be
## held -- the fixed effects, the dispersion, thresholds and zero part, which
## are the model a user reads rather than its variance structure. The one
## exception is a dispersion at its unbounded limit, which is flagged and held
## as a covariance at its boundary is.
#' @keywords internal
#' @noRd
ilm_cov_blocks <- function(re, Sig, Sigd, ty, rk, dk, toff, ar, pe, pn,
                           fam = NULL, ysd = NA_real_) {
  it <- which(pn == "theta")
  blocks <- list(); flagged <- character(0); maybe <- character(0)
  mpush <- list()
  for (k in seq_along(re)) {
    nm <- names(re)[k]
    blocks[[nm]] <- it[(toff[k] + 1L):toff[k + 1L]]
    S <- Sig[[nm]]; sdv <- sqrt(pmax(diag(S), 0))
    ev <- sort(eigen(S, symmetric = TRUE, only.values = TRUE)$values,
               decreasing = TRUE)
    kk <- if (ty[k] == "rr") seq_len(rk[k]) else seq_along(ev)
    bad <- any(sdv < 1e-3) ||
      min(ev[kk]) < 1e-6 * max(ev[1], .Machine$double.eps)
    if (!bad && dk[k] > 1L && !is.null(Sigd[[nm]])) {
      Sd <- Sigd[[nm]]; sv <- sqrt(diag(Sd)); R <- Sd / outer(sv, sv)
      bad <- any(sv[-1] / sv[1] < 1e-3) || max(abs(R[upper.tri(R)])) > 0.999
    }
    if (bad) flagged <- c(flagged, nm)
    ## a single SD under the wider line is a candidate, held only where the
    ## likelihood is flat below it (ilm_re_flat)
    ## -- measured against the response's SD for a gaussian response, whose
    ## units are the user's, and on the link scale otherwise
    else if (!identical(re[[k]]$kind, "basis") && length(sdv) == 1L &&
             dk[k] == 1L &&
             isTRUE(if (identical(fam$name, "gaussian") && is.finite(ysd))
                      sdv / ysd < ilm_re_sd_limit else sdv < ilm_re_sd_limit))
      maybe <- c(maybe, nm)
    ## a term of several dimensions with a Cholesky diagonal under the wider
    ## line is a candidate too, its push along that diagonal (ilm_re_flat)
    else if (!identical(re[[k]]$kind, "basis") && (length(sdv) > 1L || dk[k] > 1L)) {
      j <- ilm_cov_push(pe[blocks[[nm]]], blocks[[nm]], ty[k], nrow(S), dk[k],
                        S, Sigd[[nm]])
      if (!is.null(j)) { maybe <- c(maybe, nm); mpush[[nm]] <- j }
    }
  }
  if (!is.null(ar)) {
    blocks[["ar"]] <- which(pn %in% c("lchol_ar", "rho_raw"))
    Sa <- Sig[["ar"]]
    eva <- eigen(Sa, symmetric = TRUE, only.values = TRUE)$values
    flat <- min(eva) < 1e-6 * max(eva, .Machine$double.eps)
    if (identical(ar$type, "rw1")) {
      ## A random walk's variance is per unit of time, so with fine units
      ## (seconds, days) a healthy walk has a tiny one. Judge the SD of a
      ## typical step instead, which is on the scale of the linear predictor.
      step_sd <- sqrt(pmax(diag(Sa), 0) * stats::median(ar$gap))
      if (any(step_sd < 1e-3) || flat) flagged <- c(flagged, "ar")
    } else {
      rr <- pe[pn == "rho_raw"]
      car <- identical(ar$type, "car1")
      rho <- if (car) exp(-1 / exp(rr)) else tanh(rr)
      eff <- if (car) rho^stats::median(ar$gap) else rho
      if (abs(eff) > 0.99 || any(sqrt(pmax(diag(Sa), 0)) < 1e-3) || flat)
        flagged <- c(flagged, "ar")
      ## a gaussian AR(1)'s single SD under the wider line is a candidate,
      ## held only where the likelihood is flat below it (ilm_re_flat)
      else if (identical(ar$type, "ar1") && identical(fam$name, "gaussian") &&
               nrow(Sa) == 1L && is.finite(ysd) &&
               isTRUE(sqrt(max(Sa[1, 1], 0)) / ysd < ilm_ar_sd_limit))
        maybe <- c(maybe, "ar")
    }
  }
  ## A dispersion at its unbounded limit is the same kind of edge: the
  ## negative binomial's k, or the beta's phi, run off to infinity, and the
  ## likelihood is flat in it (see ilm_disp_limit)
  keep <- which(!pn %in% c("theta", "lchol_ar", "rho_raw"))
  id <- which(pn == "logdisp")
  side <- if (is.null(fam$disp_limit)) 0L else fam$disp_limit
  past <- if (side > 0) exp(-pe[id] / 2) < ilm_disp_limit
          else if (side < 0) isTRUE(exp(pe[id]) / ysd < ilm_sigma_limit)
          else FALSE
  if (side != 0L && length(id) == 1L && isTRUE(past)) {
    blocks[["dispersion"]] <- id
    flagged <- c(flagged, "dispersion")
    keep <- setdiff(keep, id)
  }
  list(blocks = blocks, flagged = flagged, keep = keep, maybe = maybe,
       force = character(0), mpush = mpush)
}

## WHERE A DISPERSION IS AT ITS LIMIT. A negative binomial is a Poisson whose
## mean carries gamma noise, of SD about 1 / sqrt(k) on the log scale, and a
## beta's noise on the logit scale shrinks as 1 / sqrt(phi). At the limit the
## fit IS the limit model -- for the negative binomial, the Poisson -- and the
## estimate is wherever the optimiser stopped chasing infinity, with a
## standard error to match. Two things say a fit is there: 1 / sqrt(k) or
## 1 / sqrt(phi) below ilm_disp_limit, and the likelihood flat beyond it
## (ilm_disp_flat). Measured on 600 simulated fits, 350 negative binomial
## and 250 beta, with correlations over time and random intercepts
## (studies/scripts/dispersion_limit.R):
##   - fits at the limit, by a Poisson refit as good and by the objective not
##     rising as log k is pushed further, had 1 / sqrt(k) below 1.9e-3 in
##     99% and every genuine fit was above 0.05, so the line sits at 1e-2,
##     in the middle of that gap on the log scale;
##   - the study also found 8 beta fits past the line that seemed to sit at a
##     CURVED optimum, phi of 1e8 to 1e15. That was the beta density's
##     rounding: at such a precision its lgamma terms cancelled to noise
##     (see ilm_ldbeta()). Rebuilt from the study's seeds, 10 fits under the
##     old density were past the line and rose by more than 1e-3 when log
##     phi was pushed 3 further (the original 8 were not reproduced
##     exactly). All 10 are at the limit with the exact density (as good
##     with log phi at 24, within 1e-3), and all are held. A curved
##     optimum past the line does exist -- a beta regression with no random
##     terms and a true phi of 1e7, say -- and the flatness test is what
##     keeps it out.
ilm_disp_limit <- 1e-2

## A GAUSSIAN RESIDUAL SD AT ZERO is the same edge at the other end: with one
## observation per cell of a correlation over time, the latent process can
## take up all the noise. It is held by the rule for a random effect's SD --
## below 1e-3, here of the response's SD so that the line does not depend on
## its units -- and the same flatness test, with log sigma pushed 3 LOWER
## (studies/scripts/dispersion_limit_gaussian.R).
##
## The line was 1e-3 of the response's SD, and the optimiser can stop well
## above it on the flat likelihood: at 0.023 to 0.05 of it in a panel of
## noise-free AR(1) series, with draws of sigma to 1e14 and beyond. Measured
## on 6,300 gaussian fits (studies/scripts/sigma_limit.R), and again on
## 6,300 fresh ones: no fit the flatness test calls flat had sigma above
## 0.107 of sd(y), and no line held a fit that was not at its boundary -- the
## pre-registered criterion chose the flatness test alone. The line is 0.2,
## Craig's ruling: a guard for ridge fits, where noise and a latent trade
## off, that the study did not cover.
ilm_sigma_limit <- 0.2

## A GAUSSIAN AR(1)'s SD SHORT OF ZERO, the mirror case: with weak
## correlation the residual takes up the latent's variance, and its SD stops
## short of zero on a flat likelihood. Held by the random-effect SD's rule --
## below ilm_ar_sd_limit of sd(y), and the objective moving by at most
## ilm_re_flat_tol with its log SD pushed 3 lower -- measured on the same
## fits: no false hold at any line, 1,358 held on fresh seeds at 0.1 or
## above against 1,268 at 1e-3. The line is 0.1, not 0.2: in a time series
## a trend or a season can dominate sd(y), so a fraction of it is looser than
## it looks (Craig). Gaussian responses and ar1 only; a CAR(1), a random
## walk or another family's AR keeps the rule above, since its scale is not
## sd(y)'s and it is not yet measured.
ilm_ar_sd_limit <- 0.1

## ...and the likelihood flat beyond it: pushing the log dispersion 3 further
## -- k or phi twenty times larger -- changes the objective, with the random
## effects re-optimised, by at most ilm_disp_flat_tol, a deviance of 0.002.
## At the limit it changed by 1.1e-5 at most for the negative binomial and
## 9e-4 for the beta, then computed with the rounding ilm_ldbeta() removes;
## with the exact density, a fit forced to stop at log phi from 16 to 25
## moves it by under 3e-4, and a genuinely curved beta optimum by about
## 2,400. The first version allowed 5e-3, which held 3 beta fits at 1.2e-3
## to 3.3e-3 (under the old density); the
## random-effect study (re_sd_limit.R) showed that looser tolerance holding
## terms the model could not drop, so both rules use 1e-3.
ilm_disp_flat_tol <- 1e-3

## A dispersion past the line stays flagged only where the likelihood is flat
## beyond it.
#' @keywords internal
#' @noRd
ilm_disp_flat <- function(obj, par, pn, cb, side = 1L) {
  if (!"dispersion" %in% cb$flagged) return(cb)
  id <- cb$blocks[["dispersion"]]
  p2 <- par; p2[id] <- p2[id] + 3 * sign(side)
  f0 <- tryCatch(obj$fn(par), error = function(e) NA_real_)
  f1 <- tryCatch(obj$fn(p2), error = function(e) NA_real_)
  ## the tape last evaluated at the pushed point; put it back at the optimum
  invisible(tryCatch(obj$fn(par), error = function(e) NULL))
  cb$push[["dispersion"]] <- f1 - f0
  if (isTRUE(f1 - f0 <= ilm_disp_flat_tol)) return(cb)
  cb$flagged <- setdiff(cb$flagged, "dispersion")
  cb$blocks[["dispersion"]] <- NULL
  cb$keep <- sort(c(cb$keep, id))
  cb
}

## A DISPERSION AT ITS LIMIT CAN LEAVE THE OPTIMISER SHORT. At a beta's phi of
## 1e10 and more the objective carries rounding noise that grows with phi --
## 1.7e-6 between points 1e-10 apart at phi 1.6e10 -- and nlminb, which cannot
## see gains below that noise, stops with "false convergence" wherever it is.
## Between neighbouring forced stops the gradient it left ran from 6e-5 to
## 1.8e-2, the curvature being up to 900, and at the worst of them the gradient
## check FAILed a fit whose estimates were within 2.2e-5 of the optimum. What
## was left to gain there, about 4e-7 by the quadratic, is below the objective's
## noise, so nlminb cannot take it; the gradient is thousands of times its own
## noise, so a Newton step, which needs only the gradient, can. So, where a
## dispersion is held and the other parameters' gradient is over the line, take
## one step from their Hessian, and keep it only if it is short, leaves a
## smaller gradient and does not raise the objective past the flatness
## tolerance. Returns the optimiser's result moved to that point, or NULL to
## leave the fit as it was. A fit whose gradient passes is given nothing but
## that one gradient evaluation. A stop at the iteration or evaluation limit is
## not one the noise made: the optimiser was cut off with more to do, the
## checks should go on saying so, and no step is taken.
ilm_polish_grad <- 1e-3  # the gradient check's line for OK
ilm_polish_step <- 1e-2  # the longest step that only finishes a stop

#' @keywords internal
#' @noRd
ilm_disp_polish <- function(obj, opt, pn, cb, side = 1L) {
  if (!"dispersion" %in% cb$flagged || isTRUE(opt$nonfinite) ||
      any(grepl("limit reached", opt$message, fixed = TRUE))) return(NULL)
  gr <- function(p) as.numeric(obj$gr(p))
  over <- function(g) !all(is.finite(g)) || max(abs(g), 0) > ilm_polish_grad
  g <- tryCatch(gr(opt$par), error = function(e) NA_real_)
  if (!over(g[pn != "logdisp"])) return(NULL)
  cb <- ilm_re_flat(obj, opt$par, ilm_disp_flat(obj, opt$par, pn, cb, side))
  if (!"dispersion" %in% cb$flagged) return(NULL)
  free <- setdiff(seq_along(opt$par),
                  unlist(cb$blocks[cb$flagged], use.names = FALSE))
  g0 <- g[free]
  if (!length(free) || !all(is.finite(g0)) || !over(g0)) return(NULL)
  at <- function(z) { p <- opt$par; p[free] <- z; p }
  H <- tryCatch(ilm_hessian(function(z) gr(at(z))[free], opt$par[free]),
                error = function(e) NULL)
  out <- NULL
  if (!is.null(H) && all(is.finite(H)) && ilm_pd(H)) {
    step <- -solve(H, g0)
    if (all(is.finite(step)) && max(abs(step)) <= ilm_polish_step) {
      p1 <- at(opt$par[free] + step)
      f1 <- tryCatch(as.numeric(obj$fn(p1)), error = function(e) NA_real_)
      g1 <- tryCatch(gr(p1)[free], error = function(e) NA_real_)
      if (is.finite(f1) && all(is.finite(g1)) && max(abs(g1)) < max(abs(g0)) &&
          f1 <= opt$objective + ilm_disp_flat_tol) {
        out <- opt
        out$par <- p1; out$objective <- f1
        out$message <- paste0(opt$message, "; finished by one Newton step, ",
                              "as the dispersion is at its limit")
      }
    }
  }
  ## the gradient calls moved the tape; put it at the point returned
  invisible(tryCatch(obj$fn(if (is.null(out)) opt$par else out$par),
                     error = function(e) NULL))
  out
}

## A RANDOM EFFECT'S SD SHORT OF ZERO. The optimiser can stop on a flat
## likelihood well above the 1e-3 line at which a variance is taken as zero:
## a random intercept beside an AR(1), whose correlation over time took up
## each series' level, stopped at an SD of 0.0204, with an SE of 535 on its
## log scale, TMB calling the Hessian positive definite, and draws of it
## running to +/-1800. A single SD under ilm_re_sd_limit is held when the
## objective moves by at most ilm_re_flat_tol with its log SD pushed 3
## lower -- the dispersion's two-part rule -- and then held whatever its
## curvature, as the dispersion is. Measured on 5,100 fits
## (studies/scripts/re_sd_limit.R): with the line at 0.1 and a tolerance of
## 1e-3, 63 fits the old rule missed are held, and in every one the model
## without the term fits as well; a looser 5e-3 would have held 46 terms
## whose removal cost more than that. Confirmed on fresh seeds. The
## tolerance is the dispersion rule's.
##
## For a gaussian response the line is 0.1 of sd(y), not 0.1 in the
## response's units: the flatness test does not move with the units, and an
## absolute line did. Rebuilt from the stored fits' seeds, the relative line
## held the same 656 (641 fresh) with no false hold, the flat SDs reaching
## 0.049 of sd(y) -- so in grams where the study had kilograms the absolute
## line would have missed every one. Other families keep 0.1 on the link
## scale, which has no units.
ilm_re_sd_limit <- 0.1
ilm_re_flat_tol <- ilm_disp_flat_tol

## A TERM OF SEVERAL DIMENSIONS SHORT OF ITS BOUNDARY. A covariance of two or
## more dimensions -- an intercept and a slope, or several categories -- was
## taken to be at its boundary only past fixed lines (ilm_cov_blocks()), and
## the likelihood can be flat well inside them, so where on that flat ridge
## the optimiser stopped decided whether the term was held. A binomial random
## intercept and slope whose correlation runs to 1 is held past a correlation
## of 0.999, yet the objective moves by under 1e-3 from a correlation of 0.994
## up: stopped there, it got TMB's Hessian with the flat direction in it, and
## on one CI platform no usable standard errors at all. Such a term is now a
## candidate when the smallest diagonal of a Cholesky factor of its
## covariance -- the part of a dimension that the ones before it do not
## explain -- is under ilm_re_chol_limit of that factor's largest SD, and it
## is held when pushing that diagonal's log 3 lower moves the objective by at
## most ilm_re_flat_tol: the single SD's rule, along the direction that leads
## to the boundary. Unlike a single SD it is not held whatever its curvature:
## only its flat directions are, as for a term past the fixed lines
## (ilm_hess_recover()). Measured on the boundary study's designs
## (studies/scripts/boundary_se.R), 5,100 fits: 64 terms the fixed lines
## missed are held, and in every one the model with that diagonal pinned at
## the boundary fits as well, within 1e-3; the 12 holds the fixed lines made
## where it does not are unchanged, and none is added. The newly held fits'
## standard errors moved by a median factor of 0.998 (0.90 to 1.03).
ilm_re_chol_limit <- 0.1

## The parameter whose push toward the boundary is the flatness test for a
## term of several dimensions: among its Cholesky factors' free log
## diagonals, the smallest relative to its factor's largest SD, if under
## ilm_re_chol_limit. NULL otherwise, and for a reduced-rank term, whose
## rank is the user's.
#' @keywords internal
#' @noRd
ilm_cov_push <- function(th, idx, tyk, C, dk, S, Sd) {
  if (identical(tyk, "rr")) return(NULL)
  pos <- integer(0); rel <- numeric(0)
  ## the category factor: ilm_mkL() fills a lower triangle column by column,
  ## its diagonal on the log scale; ilm_mkD() is all diagonal
  np <- if (identical(tyk, "diag")) C else ilm_ncov(C)
  if (C > 1L) {
    dg <- if (identical(tyk, "diag")) seq_len(C) else {
      k <- 0L; out <- integer(0)
      for (j in seq_len(C)) for (i in j:C) { k <- k + 1L; if (i == j) out <- c(out, k) }
      out
    }
    pos <- c(pos, dg)
    rel <- c(rel, exp(th[dg]) / sqrt(max(diag(S))))
  }
  ## the within-group factor: ilm_mkLd() fixes its [1, 1] at 1
  if (dk > 1L && !is.null(Sd)) {
    nd <- length(th) - np
    dcor <- nd == ilm_ncov(dk) - 1L
    dg <- if (!dcor) seq_len(dk - 1L) else {
      k <- 0L; out <- integer(0)
      for (j in seq_len(dk)) for (i in j:dk) {
        if (i == 1L && j == 1L) next
        k <- k + 1L; if (i == j) out <- c(out, k)
      }
      out
    }
    pos <- c(pos, np + dg)
    rel <- c(rel, exp(th[np + dg]) / sqrt(max(diag(Sd))))
  }
  ok <- is.finite(rel)
  if (!any(ok)) return(NULL)
  m <- which(ok)[which.min(rel[ok])]
  if (rel[m] < ilm_re_chol_limit) idx[pos[m]] else NULL
}

#' @keywords internal
#' @noRd
ilm_re_flat <- function(obj, par, cb) {
  if (!length(cb$maybe)) return(cb)
  f0 <- tryCatch(obj$fn(par), error = function(e) NA_real_)
  for (nm in cb$maybe) {
    id <- cb$blocks[[nm]]
    ## a term of several dimensions is pushed along its smallest Cholesky
    ## diagonal (ilm_cov_push()); an AR block is its log SD and its
    ## correlation, and only the SD is pushed
    multi <- !is.null(cb$mpush[[nm]])
    if (multi) id <- cb$mpush[[nm]]
    else if (identical(nm, "ar")) id <- id[names(par)[id] == "lchol_ar"]
    p2 <- par; p2[id] <- p2[id] - 3
    f1 <- tryCatch(obj$fn(p2), error = function(e) NA_real_)
    cb$push[[nm]] <- f1 - f0
    if (isTRUE(f1 - f0 <= ilm_re_flat_tol)) {
      cb$flagged <- c(cb$flagged, nm)
      ## held whatever its curvature only for a single SD: a term of several
      ## dimensions has only its flat directions held (ilm_hess_recover())
      if (!multi) cb$force <- c(cb$force, nm)
    }
  }
  ## A gaussian residual SD and an AR SD can both look flat when the noise
  ## and the latent are interchangeable, their sum determined; holding both
  ## would set the total to zero, which the data refute (in 221 such fits,
  ## pushing both together was never flat). Only the one whose own push
  ## moves the objective least is held.
  if ("ar" %in% cb$force && "dispersion" %in% cb$flagged &&
      is.finite(cb$push[["ar"]] %||% NA) && is.finite(cb$push[["dispersion"]] %||% NA)) {
    drop <- if (cb$push[["dispersion"]] <= cb$push[["ar"]]) "ar" else "dispersion"
    cb$flagged <- setdiff(cb$flagged, drop)
    cb$force <- setdiff(cb$force, drop)
    if (identical(drop, "dispersion")) {
      id <- cb$blocks[["dispersion"]]
      cb$blocks[["dispersion"]] <- NULL
      cb$keep <- sort(c(cb$keep, id))
    }
  }
  ## the tape last evaluated at a pushed point; put it back at the optimum
  invisible(tryCatch(obj$fn(par), error = function(e) NULL))
  cb
}

## What is said of a dispersion at its limit -- in the checks, the message at
## fitting, summary() and vcov() -- all from here.
#' @keywords internal
#' @noRd
ilm_disp_limit_words <- function(family, value = NA_real_, ysd = NA_real_) {
  fam <- if (identical(family, "nbinom")) "nb"
         else if (identical(family, "gaussian")) "gauss" else "beta"
  par <- switch(fam, nb = "k", gauss = "sigma", "phi")
  coarsen <- paste0("coarsen a correlation over time to a grid several ",
                    "observations share, or drop a random effect with one ",
                    "observation per level")
  sh <- switch(fam,
    nb = paste0("the negative binomial's k has run to its limit: the data ",
                "show no overdispersion beyond the model's other terms, so ",
                "the fit is the Poisson model, and family = \"poisson\" is ",
                "the simpler equivalent"),
    gauss = paste0("the residual SD has run to zero: the model's other terms ",
                   "leave no residual variation, usually because a ",
                   "correlation over time or a random effect has about one ",
                   "observation per cell or level and has taken up the noise"),
    paste0("the beta's precision phi has run to its limit: the model's ",
           "other terms carry all the variation in the data"))
  list(
    par = par,
    detail = if (fam == "gauss")
      sprintf("sigma = %.3g, %.1e of the response's SD: at its limit, where it is held at its estimate",
              value, value / ysd)
    else sprintf(
      "%s = %.3g, 1 / sqrt(%s) = %.1e: at its limit, where it is held at its estimate",
      par, value, par, 1 / sqrt(value)),
    why = switch(fam,
      nb = paste0("the negative binomial's k has run to infinity: the data ",
                  "show no overdispersion beyond what the model's other ",
                  "terms carry, so the fit is the Poisson model, and k has ",
                  "no standard error"),
      gauss = paste0("the residual SD has run to zero: the model's other ",
                     "terms leave no residual variation, so sigma has no ",
                     "standard error -- usually a correlation over time or a ",
                     "random effect with about one observation per cell or ",
                     "level, which has taken up the noise"),
      paste0("the beta's precision phi has run to infinity: the model's ",
             "other terms carry all the variation in the data, so phi has ",
             "no standard error -- usually a random effect or a correlation ",
             "over time with about one observation per level or cell")),
    remedy = switch(fam,
      nb = paste0("family = \"poisson\" is the simpler equivalent: the same ",
                  "fit, with the same fixed effects and standard errors, and ",
                  "one parameter fewer. The fixed effects here are usable as ",
                  "they are"),
      paste0(coarsen, ", so that the residual and the latent values are told ",
             "apart. The fixed effects here are usable as they are")),
    short = sh,
    Short = sub("^the", "The", sh))
}

## HOW FAR A CORRELATION MAY GO TOWARDS +/-1. An unstructured category
## covariance reaches a correlation of +/-1 by sending a log-Cholesky diagonal
## to minus infinity, and the random effects' density is evaluated through the
## inverse of that factor. The inner Hessian of the Laplace approximation then
## carries a rank-one part of size exp(-2c), which its Cholesky factorisation
## has to cancel back down to the data's O(1) curvature: past exp(-2c) of about
## 1 / machine epsilon the objective is noise, and the optimiser, walking a
## ridge the likelihood is flat on, can find a "maximum" there. On R release
## with RTMB 2.0 it did -- an objective 0.3 better than the true boundary
## maximum (the rank-one fit's logLik, -316.401), false convergence with a
## gradient of 1.08, and standard errors of 0 from a Hessian differenced out
## of the noise. Profiled along the ridge, where the true objective is flat:
## with three categories it moves by 2e-6 down to c = -12, 1e-4 at -15 and
## 10 at -20; with four, all three diagonals held together, by under 1e-4
## down to -11, then 2e-3 at -12 and 18 at -13. -10 is an SD of 4.5e-5 on the
## logit scale -- a zero for every purpose, and below the 1e-3 at which a term
## is called a boundary, so nothing downstream changes. A scalar variance is
## exact to -20, a diagonal structure has no correlation to take to +/-1, and
## a reduced-rank term is non-centred and never inverts its factor, so only
## these positions are floored: the diagonals of an unstructured category
## covariance (C >= 2) of a population term, and of the AR innovation
## covariance, which is built the same way. The multinomial is the only
## family with C >= 2, so the floor is always on the logit scale.
ilm_logsd_floor <- -10

#' @keywords internal
#' @noRd
ilm_floor_pos <- function(re, ty, toff, C, pn, ar = NULL) {
  if (C < 2L) return(integer(0))
  ## a lower-triangular fill by columns puts the diagonal at 1, C + 1, ...
  dg <- cumsum(c(1L, C - seq_len(C - 1L) + 1L))
  it <- which(pn == "theta"); pos <- integer(0)
  for (k in seq_along(re))
    if (ty[k] == "us" && !identical(re[[k]]$kind, "basis"))
      pos <- c(pos, it[toff[k] + dg])
  if (!is.null(ar)) pos <- c(pos, which(pn == "lchol_ar")[dg])
  pos
}

## A GRADIENT THAT IS NOT FINITE. Along a direction the likelihood is flat on,
## the optimiser can walk a parameter out to where the objective's arithmetic
## breaks down, and nlminb then stops with an error ("NA/NaN gradient
## evaluation"), so the user gets no fit at all. Seen on CI (macOS arm64,
## RTMB 2.0) for a beta whose phi ran to its limit beside an AR(1) latent.
## Instead, keep the best point at which the objective and its gradient were
## both finite, restart from it once, and if the arithmetic breaks again,
## return that point marked `nonfinite`: a fit whose optimizer check FAILs,
## not an error. The point is not moved, so nothing about the model changes.
#' @keywords internal
#' @noRd
ilm_nlminb <- function(start, obj, ctl) {
  best <- NULL; at <- list(p = NULL, v = NA_real_)
  fn <- function(p) { v <- obj$fn(p); at <<- list(p = p, v = v); v }
  gr <- function(p) {
    g <- obj$gr(p)
    v <- if (identical(p, at$p)) at$v else NA_real_
    if (all(is.finite(g)) && is.finite(v) && (is.null(best) || v <= best$objective))
      best <<- list(par = p, objective = v)
    g
  }
  run <- function(st) tryCatch(nlminb(st, fn, gr, control = ctl), error = function(e) e)
  o <- run(start)
  if (!inherits(o, "error")) return(o)
  if (is.null(best)) stop(o)
  why <- conditionMessage(o)
  o <- run(best$par)
  if (!inherits(o, "error")) return(o)
  par <- best$par; names(par) <- names(start)
  list(par = par, objective = best$objective, convergence = 1L,
       iterations = NA_integer_,
       evaluations = c("function" = NA_integer_, gradient = NA_integer_),
       message = paste0("the gradient was not finite at a point the optimiser ",
                        "tried (", why, "), so it stopped at the best point where ",
                        "it was finite"),
       nonfinite = TRUE)
}

## Refit with the floor as a lower bound -- only when the unconstrained fit went
## past it, so every fit that never got there is exactly what it was. The
## objective beyond the floor is not trusted, so the refit is kept even when
## it is "worse": that objective is the one that is real.
#' @keywords internal
#' @noRd
ilm_floor_refit <- function(obj, opt, pos, floor, ctl) {
  if (!length(pos) || all(opt$par[pos] >= floor)) return(opt)
  st <- opt$par; st[pos] <- pmax(st[pos], floor)
  lo <- rep(-Inf, length(st)); lo[pos] <- floor
  o2 <- tryCatch({
    o <- nlminb(st, obj$fn, obj$gr, lower = lo, control = ctl)
    nlminb(o$par, obj$fn, obj$gr, lower = lo, control = ctl)
  }, error = function(e) NULL)
  if (is.null(o2) || !is.finite(o2$objective)) return(opt)
  ## TMB remembers the lowest objective it has seen, and starts every inner
  ## optimisation from the random effects there -- which is now the spurious
  ## point past the floor. Forgetting it makes the next evaluation, at this
  ## estimate, the one remembered.
  if (exists("value.best", envir = obj$env, inherits = FALSE))
    assign("value.best", Inf, envir = obj$env)
  o2
}

## AN AR(1) CORRELATION HAS A FLOOR TOO, AND AN EDGE THAT IS NOT AN OPTIMUM.
## It is fitted as atanh(rho), which has no end. Past about |atanh(rho)| = 11
## the stationary terms' 1 - rho^2 loses its digits: the objective falls away,
## spuriously, and the gradient with it. Measured on a 12-point gaussian
## series from a simulation study, profiled along atanh(rho) with everything
## else re-optimised: the objective moves by under 1e-6 between 8 and 10, by
## 5e-6 at 12, 1e-4 at 14, 3e-3 at 15, and at 19 it is 0.24 against a true
## minimum of 0.49 at rho = -0.55 -- which is where the fit had gone, graded
## FAIL with a gradient of 11. Short of that, the objective flattens towards
## the edge, and there the gradient is small enough for the optimiser to stop
## at rho = -1 with everything graded well: at 0.666, not 0.490. So a fit that
## ends near the edge (|rho| above 0.99, where the rho_boundary check fails)
## is refitted with atanh(rho) bounded at 8 (rho within 2.3e-7 of +/-1),
## from where it stopped (brought back to the floor if it went past it) and
## from a correlation of 0; bounded, the optimiser reaches the true minimum
## from every start tried, 0 and +/-1 to -3 among them. The start from 0 is
## kept only if it is better. Where the AR SD has gone to zero the
## correlation is not identified, the objective is the same at every value,
## and one at exactly 0 has no curvature at all -- the joint draws' solve is
## then exactly singular -- so on a tie the fit stays where it was, or at the
## floor. A fit that went past the floor keeps the refit even when its
## objective is "worse": the one past the floor is not real. Every fit with
## |rho| at or below 0.99 is exactly what it was. A correlation whose true
## optimum is at the edge ends there, where the boundary checks and the hold
## treat it as a correlation at +/-1.
ilm_rho_floor <- 8
ilm_rho_edge <- atanh(0.99)

#' @keywords internal
#' @noRd
ilm_rho_refit <- function(obj, opt, k, fpos, ffl, ctl, bound = ilm_rho_floor,
                          edge = ilm_rho_edge) {
  if (!length(k) || all(abs(opt$par[k]) <= edge)) return(opt)
  ## the variance floor's bounds are kept, so neither refit undoes the other
  lo <- rep(-Inf, length(opt$par)); hi <- rep(Inf, length(opt$par))
  lo[fpos] <- ffl; lo[k] <- -bound; hi[k] <- bound
  fit_from <- function(st) tryCatch({
    st <- pmin(pmax(st, lo), hi)
    o <- nlminb(st, obj$fn, obj$gr, lower = lo, upper = hi, control = ctl)
    nlminb(o$par, obj$fn, obj$gr, lower = lo, upper = hi, control = ctl)
  }, error = function(e) NULL)
  ok <- function(o) !is.null(o) && is.finite(o$objective)
  past <- any(abs(opt$par[k]) > bound)
  inc <- if (past) fit_from(opt$par) else opt
  s0 <- opt$par; s0[k] <- 0
  o0 <- fit_from(s0)
  ## TMB remembers the lowest objective it has seen and starts its inner
  ## optimisations there; the searches above moved it
  if (exists("value.best", envir = obj$env, inherits = FALSE))
    assign("value.best", Inf, envir = obj$env)
  if (!ok(inc) && !ok(o0)) return(opt)
  if (!ok(inc) || (ok(o0) && o0$objective < inc$objective - 1e-6 * max(1, abs(inc$objective))))
    return(o0)
  inc
}

## The outcomes: "recomputed" (the accurate Hessian is positive definite and
## nothing is at a boundary, so the fit is fully usable), "boundary" (the
## terms in `held` have the directions in which their covariance cannot be
## resolved held at the estimate, and everything else is usable), or "none"
## (still a failure). A fit TMB was already happy with, with nothing at a
## boundary, is "tmb". The sdreport comes back redone from the Hessian that
## was accepted, so everything derived from it -- thresholds, rho, the joint
## precision REML and smooths need -- is consistent with it.
##
## AT A BOUNDARY, ONLY THE FLAT DIRECTIONS ARE HELD. A covariance at the edge
## of its range is flat in the direction that reaches the edge -- a variance
## going to zero, a correlation to +/-1 -- and curved in every other: at a
## correlation of 1 both standard deviations are still estimated, with real
## uncertainty. The maximum-likelihood fit there IS the reduced model -- a
## covariance of lower rank, or the term dropped -- and the reduced model's
## standard errors are the Hessian with only the flat directions removed:
## the eigenvectors of the boundary terms' block whose curvature is below
## ilm_flat_rel of the block's largest. That is what is done, whatever TMB
## made of its own Hessian. Measured on 4,000 simulated fits, 1,433 of them
## at a boundary (studies/scripts/boundary_se.R):
##   - it reproduced the reduced model, refitted, to a median ratio of 1.000;
##   - holding the whole term instead, as lme4 does, understated the standard
##     errors -- by up to 45% in the worst fit -- and covered least in every
##     regime at a boundary (0.938 against 0.947 when the truth was rank one);
##   - letting TMB's verdict decide, as this function used to, split the
##     boundary fits about evenly between those two, so the same data could
##     get standard errors 10% apart on two platforms; and where TMB called
##     its Hessian positive definite it held nothing at all, which passed
##     four fits with a quasi-separated category at standard errors of up to
##     2.9e6.
## Every boundary fit had a gap of at least 2.3 decades between its flat and
## its curved eigenvalues, and thresholds of 1e-3 and 1e-4 gave the same
## coverage.
ilm_flat_rel <- 1e-3

## A BLOCK FLAT IN EVERY DIRECTION has nothing curved to be flat against: a
## lone variance at zero, whose one direction is the one to the edge, or a
## random walk's variance collapsing. Judged against its own largest
## curvature it was never flat, so nothing was held -- a random intercept at
## a standard deviation of 6e-5 kept a standard error of 8714 on its log
## scale, and draws of it ran to infinity. So a block's largest curvature is
## taken as at least ilm_flat_floor: on the log-SD scale 0.1 is a standard
## error of 3.2, and a direction below 1e-3 of that -- a standard error of
## 100 -- is one no data has resolved. A block with a healthy curved
## direction, every one in the study above, is judged exactly as before.
ilm_flat_floor <- 0.1

#' @keywords internal
#' @noRd
ilm_hess_recover <- function(obj, opt, sdr, cb, joint) {
  flagged <- length(cb$flagged) > 0L
  if (isTRUE(sdr$pdHess) && !flagged)
    return(list(sdr = sdr, how = "tmb", held = character(0), flat = 0L))
  out <- list(sdr = sdr, how = "none", held = character(0), flat = 0L)
  if (!length(opt$par)) return(out)
  ## EVERY OUTER PARAMETER AT ITS BOUNDARY. Under REML the fixed effects are
  ## integrated out, so a count or yes/no model's only outer parameters are
  ## its variances. With every one of them flagged at its boundary, the routes
  ## below have nothing left to hold them around -- both need a kept
  ## parameter -- and the fit fell through unheld. Measured: a BYM fit whose
  ## Hessian then failed (no intervals at all); another whose Hessian TMB
  ## called positive definite, graded usable, with region intervals covering
  ## a third of the regions; and a binomial with a single (1 | area) at zero,
  ## graded clean in 4 fits of 4. The fit is the plain model without its
  ## random terms. So all of them are held, whatever their curvature, and the
  ## coefficients' covariance is the inner Hessian's, given them.
  allb <- flagged && all(seq_along(opt$par) %in%
                           unlist(cb$blocks[cb$flagged], use.names = FALSE))
  if (allb) {
    n <- length(opt$par)
    Hm <- diag(1e12, n)
    s2 <- tryCatch(suppressWarnings(
      sdreport(obj, par.fixed = opt$par, hessian.fixed = Hm,
               getJointPrecision = joint)), error = function(e) NULL)
    if (!is.null(s2)) {
      cf <- s2$cov.fixed; cf[] <- NA_real_
      s2$cov.fixed <- cf; s2$pdHess <- FALSE
      return(list(sdr = s2, how = "reduced", held = cb$flagged, flat = n,
                  H = Hm, dirs = diag(1, n)))
    }
  }
  ## A dispersion at its limit is held whatever its curvature -- and also
  ## where the fit stopped short of a stationary point, which the recomputed
  ## covariance below refuses. There the standard errors are TMB's own, from
  ## its Hessian at that point; holding the dispersion in THAT covariance
  ## keeps the draws consistent with them, and keeps "held at its estimate",
  ## which the checks say, true. The gradient and optimizer checks still say
  ## the fit did not converge. Unheld, a sigma of 1e-4 x sd(y) with an SE of
  ## 14 on its log scale drew values to e^42.
  hold_disp <- function(out) {
    dd <- cb$blocks[["dispersion"]]
    if (!"dispersion" %in% cb$flagged || !length(dd) || !isTRUE(sdr$pdHess))
      return(out)
    Ht <- tryCatch(solve(sdr$cov.fixed), error = function(e) NULL)
    if (is.null(Ht) || !all(is.finite(Ht))) return(out)
    n0 <- nrow(Ht)
    Hm <- Ht; Hm[dd, ] <- 0; Hm[, dd] <- 0
    Hm[cbind(dd, dd)] <- 1e12 * max(1, abs(diag(Ht)))
    s2 <- tryCatch(suppressWarnings(
      sdreport(obj, par.fixed = opt$par, hessian.fixed = Hm,
               getJointPrecision = joint)), error = function(e) NULL)
    if (is.null(s2)) return(out)
    cf <- s2$cov.fixed; cf[dd, ] <- NA_real_; cf[, dd] <- NA_real_
    s2$cov.fixed <- cf; s2$pdHess <- FALSE
    list(sdr = s2, how = "boundary", held = "dispersion", flat = length(dd),
         H = Hm, dirs = diag(1, n0)[, dd, drop = FALSE])
  }
  ## Only at a stationary point. A Hessian differenced where the gradient is
  ## not zero is not the curvature at a maximum, and its inverse is not a
  ## covariance: from a fit stopped at a gradient of 1.08 it gave standard
  ## errors of 0. The line is the gradient check's own FAIL line, so a fit it
  ## would call usable is never refused here.
  gs <- tryCatch(as.numeric(obj$gr(opt$par)), error = function(e) NULL)
  H <- tryCatch(ilm_hessian(function(p) as.numeric(obj$gr(p)), opt$par),
                error = function(e) NULL)
  ## those gradient calls moved the tape; put it back at the optimum
  invisible(tryCatch(obj$fn(opt$par), error = function(e) NULL))
  if (is.null(H) || !all(is.finite(H)) || is.null(gs) || !all(is.finite(gs)))
    return(hold_disp(out))
  g0 <- abs(gs); n <- nrow(H)
  ## Positive definite on a scale-free test, not merely chol()-able. Finite
  ## differences leave an exactly singular Hessian slightly positive, so an
  ## aliased pair of columns (x2 = 2 * x1) passed chol() and was "rescued";
  ## glmmTMB's threshold -- the smallest eigenvalue above machine epsilon --
  ## lets the same case through. Rescaled to a unit diagonal, differencing
  ## noise sits near 1e-8 and a genuine dependence at the aliasing check's
  ## own FAIL line (|correlation| 0.995) sits near 5e-3; 1e-6 separates them.
  pd <- ilm_pd
  redo <- function(Hm) tryCatch(suppressWarnings(
    sdreport(obj, par.fixed = opt$par, hessian.fixed = Hm,
             getJointPrecision = joint)), error = function(e) NULL)
  ## A parameter lying along a held direction has no standard error. And the
  ## model's own Hessian was not usable as it stood, which stays on the
  ## record; what IS usable is said by `how`.
  held_sdr <- function(s2, lead) {
    cf <- s2$cov.fixed; cf[lead, ] <- NA_real_; cf[, lead] <- NA_real_
    s2$cov.fixed <- cf; s2$pdHess <- FALSE
    s2
  }

  ## the flat directions of the boundary terms' block
  e <- NULL; flat <- logical(0); d <- integer(0)
  if (flagged) {
    ## a dispersion at its limit is held whatever its curvature: flagged, the
    ## fit is the limit model, and the optimiser stopped where the gradient
    ## got small, which can leave a curvature just above the flat line
    hold <- intersect(cb$flagged, c("dispersion", cb$force))
    dv <- unlist(cb$blocks[hold], use.names = FALSE)
    dr <- unlist(cb$blocks[setdiff(cb$flagged, hold)], use.names = FALSE)
    d <- c(dr, dv)
    if (length(d) && !any(cb$keep %in% d)) {
      vec <- matrix(0, length(d), length(d)); flat <- rep(FALSE, length(d))
      if (length(dr)) {
        er <- eigen(H[dr, dr, drop = FALSE], symmetric = TRUE)
        vec[seq_along(dr), seq_along(dr)] <- er$vectors
        flat[seq_along(dr)] <-
          er$values < ilm_flat_rel * max(er$values[1], ilm_flat_floor)
      }
      iv <- length(dr) + seq_along(dv)
      vec[cbind(iv, iv)] <- 1; flat[iv] <- TRUE
      e <- list(vectors = vec)
    }
  }
  if (!any(flat)) {
    ## Nothing at a boundary, or a boundary term curved in every direction:
    ## the accurate Hessian is the covariance, and never TMB's, whose verdict
    ## is the thing that is noise here. A boundary term with no direction flat
    ## enough to hold still has one nearly flat -- the study's one case had
    ## its smallest at 2.5e-3 of the largest -- and TMB's differencing at a
    ## step of 1e-3 put those standard errors 2 to 10% off the accurate ones.
    if (max(g0) <= 1e-2 && pd(H)) {
      s2 <- redo(H)
      if (!is.null(s2) && isTRUE(s2$pdHess))
        return(list(sdr = s2, how = "recomputed", held = character(0), flat = 0L,
                    H = H))
    }
  } else {
    ## An orthonormal basis: every other parameter as it is, then the block's
    ## curved directions, then its flat ones. Built in that basis with the
    ## flat directions cut loose from the rest, the Hessian's inverse is
    ## exactly the covariance with them held, for ANY curvature given to
    ## them -- so a moderate one keeps the matrix well conditioned, where a
    ## huge one along a rotated direction would cost the fixed effects digits.
    kp <- setdiff(seq_len(n), d); nk <- n - sum(flat)
    Q <- matrix(0, n, n)
    Q[cbind(kp, seq_along(kp))] <- 1
    Q[d, length(kp) + seq_len(sum(!flat))] <- e$vectors[, !flat, drop = FALSE]
    Q[d, nk + seq_len(sum(flat))] <- e$vectors[, flat, drop = FALSE]
    Qk <- Q[, seq_len(nk), drop = FALSE]
    Hk <- crossprod(Qk, H %*% Qk); Hk <- (Hk + t(Hk)) / 2
    if (max(abs(crossprod(Qk, gs))) <= 1e-2 && pd(Hk)) {
      B <- matrix(0, n, n)
      B[seq_len(nk), seq_len(nk)] <- Hk
      fl <- nk + seq_len(sum(flat))
      B[cbind(fl, fl)] <- max(1, abs(diag(H)))
      Hm <- Q %*% B %*% t(Q); Hm <- (Hm + t(Hm)) / 2
      s2 <- redo(Hm)
      ## `H` is the Hessian the covariance was taken from, and `dirs` the
      ## directions held in it, in the coordinates of opt$par: what a draw of
      ## the parameters has to hold as well (see ilm_draws())
      if (!is.null(s2))
        return(list(sdr = held_sdr(s2, rowSums(Q[, fl, drop = FALSE]^2) > 1e-2),
                    how = "boundary", held = cb$flagged, flat = sum(flat),
                    H = Hm, dirs = Q[, fl, drop = FALSE]))
    }
  }
  ## Otherwise whole terms are held, the ones at the boundary first: their
  ## rows and columns cut loose, with a curvature so large that no
  ## uncertainty is carried through from them. If that fails too, the fit
  ## has no usable standard errors -- whatever TMB said of its Hessian.
  for (on in unique(Filter(length, list(cb$flagged, names(cb$blocks))))) {
    dd <- unlist(cb$blocks[on], use.names = FALSE)
    if (!length(dd) || any(cb$keep %in% dd)) next
    kp <- setdiff(seq_len(n), dd)
    if (!length(kp) || max(g0[kp]) > 1e-2 || !pd(H[kp, kp, drop = FALSE])) next
    Hm <- H; Hm[dd, ] <- 0; Hm[, dd] <- 0
    Hm[cbind(dd, dd)] <- 1e12 * max(1, abs(diag(H)))
    s2 <- redo(Hm)
    if (is.null(s2)) next
    lead <- logical(n); lead[dd] <- TRUE
    return(list(sdr = held_sdr(s2, lead), how = "boundary", held = on,
                flat = length(dd), H = Hm,
                dirs = diag(1, n)[, dd, drop = FALSE]))
  }
  hold_disp(out)
}

## The gradient split into the part the gradient check judges and the part
## along held directions, which it reports: `dirs` holds the held directions
## as orthonormal columns in the coordinates of the parameter vector (NULL
## when nothing is held). Returns the largest absolute component of each; the
## held part is NA when nothing is held or the gradient is not finite.
#' @keywords internal
#' @noRd
ilm_grad_judged <- function(gv, dirs = NULL) {
  held <- NA_real_
  if (!is.null(dirs) && length(gv) == nrow(dirs) && all(is.finite(gv))) {
    ph <- drop(dirs %*% crossprod(dirs, gv))
    held <- max(abs(ph)); gv <- gv - ph
  }
  list(judged = max(abs(gv)), held = held)
}

## The coefficients' covariance under REML: the Schur complement of the
## random effects' block of the joint precision, (Hbb - Hbu Huu^-1 Hub)^-1.
## Solved on unit-diagonal copies of each matrix -- exact, not a
## regularisation. With the variances near zero, Huu's diagonal runs to
## 1 / sigma^2, about 1e20, beside the data's O(1) entries: badly scaled
## rather than singular, but a dense solve() on it stopped the whole fit
## ("system is computationally singular", reciprocal condition 1e-17) in 20
## of 4,000 REML fits of low-count areal models. With D = diag(1 / sqrt(diag
## Huu)), Huu^-1 Hub = D (D Huu D)^-1 D Hub, and D Huu D has a unit diagonal.
#' @keywords internal
#' @noRd
ilm_schur_vb <- function(Hbb, Hbu = NULL, Huu = NULL) {
  unit_solve <- function(A, B = NULL) {
    d <- 1 / sqrt(pmax(diag(A), .Machine$double.xmin))
    As <- A * outer(d, d)
    if (is.null(B)) return(solve(As) * outer(d, d))
    d * solve(As, d * B)
  }
  S <- if (is.null(Hbu)) Hbb else Hbb - Hbu %*% unit_solve(Huu, t(Hbu))
  S <- (S + t(S)) / 2
  V <- unit_solve(S)
  dimnames(V) <- dimnames(Hbb)
  V
}

## Whether the FIXED effects of a fit carry usable standard errors: a positive
## definite Hessian, or a boundary term held at its estimate.
#' @keywords internal
#' @noRd
ilm_fixed_usable <- function(object)
  isTRUE(object$sdr$pdHess) || length(object$hessian_held) > 0L

#' Print a table of checks
#'
#' @param ck A checks data frame.
#' @param title Character heading.
#' @return `ck`, invisibly.
#' @keywords internal
#' @noRd
ilm_print_checks <- function(ck, title) {
  sym <- c(OK = "  ok  ", WARN = " WARN ", FAIL = " FAIL ", INCONCLUSIVE = "  ??  ",
           BOUNDARY = "BOUND ")
  cat("\n", title, "\n", strrep("-", 78), "\n", sep = "")
  for (i in seq_len(nrow(ck))) {
    cat(sprintf("[%s] %-24s %s\n", sym[ck$status[i]], ck$check[i], ck$detail[i]))
    if (nzchar(ck$cause[i]))      cat("        why: ", ck$cause[i], "\n", sep = "")
    if (nzchar(ck$suggestion[i])) cat("        try: ", ck$suggestion[i], "\n", sep = "")
  }
  invisible(ck)
}

#' Fit a model from a design matrix
#'
#' The computational engine. Most users should call [ilm_model()] with a formula
#' instead; this is the entry point when you already have a design matrix, and it
#' is what the formula interface calls internally.
#'
#' @section How the model is parameterised:
#' Every family but the multinomial has one linear predictor (`C = 1`). A
#' multinomial outcome with `J` categories has `C = J - 1` free linear
#' predictors, and its coefficients use **sum-to-zero** coding, so each one is
#' that category's deviation from the average across categories, not a
#' contrast against a baseline. This differs from [nnet::multinom()] and
#' `brms`.
#'
#' Random effects are held as a matrix rather than a long vector, with a
#' *matrix-normal* prior. Writing it this way means the covariance over groups
#' and the covariance over categories never have to be combined into one large
#' Kronecker product, which keeps both memory and computation manageable and
#' lets AR(1), spatial and i.i.d. structures share a single code path.
#'
#' @section Choosing a covariance structure:
#' Each random term gets its own structure through `re_struct`, a list with one
#' element per term, named as `re_list` names it; each element is itself a
#' list, for example `re_struct = list(site = list(type = "rr", rank = 1))`.
#' Its `type` sets the covariance across a multinomial outcome's `C` category
#' dimensions, and with one of them -- every other family -- there is nothing
#' for it to change:
#' \describe{
#'   \item{`"us"`}{unstructured: every variance and correlation free. Costs
#'     `C(C+1)/2` parameters, which grows quickly -- 45 at `J = 10`.}
#'   \item{`"diag"`}{diagonal: categories uncorrelated. Costs `C`.}
#'   \item{`"rr"` with `rank = r`}{reduced rank: `Sigma = Lambda Lambda'` with
#'     `Lambda` of size C-by-r. Costs fewer parameters **and** fewer latent
#'     values, which is usually the better trade when a term is stretched.}
#' }
#' Separately, `d_cor = FALSE` in an element drops the correlation between a
#' random intercept and its slopes, which applies in every family. If a
#' structure is too rich for the data the pre-fit checks will say so and name a
#' specific rank to try.
#'
#' @section Models with no random effects:
#' `re_list` may be empty. The latent parameter block is then omitted entirely
#' rather than declared with length zero, and for a gaussian response the fit
#' reports exact t and F inference instead of the large-sample approximations.
#' See [ilm_model()].
#'
#' @section Fitting method:
#' The random effects are integrated out by the **Laplace approximation**,
#' implemented through `RTMB`. Exact quadrature is not an option here: with
#' crossed random effects the integral does not factorise, so its dimension is
#' the total number of latent values, often in the thousands. Laplace is an
#' approximation, and its accuracy depends on having enough data per latent
#' value -- see the `latent_budget` entry in `fit$checks`, and
#' [ilm_consistency()] to test it directly on your own fit.
#'
#' @param X Numeric design matrix for the fixed effects, with `N` rows.
#' @param y The response, of length `N`: for a multinomial or ordinal model
#'   the observed category coded `1` to `J`, and for every other family the
#'   numeric response.
#' @param J Integer. Number of outcome categories, for the multinomial family
#'   only; `NULL` for every other family.
#' @param family Response distribution: a name, or the object returned by
#'   [ilm_family()]. See [ilm_family()] for what each one assumes. The default
#'   is `"gaussian"`, as it is for [stats::glm.fit()]; a nominal outcome needs
#'   `family = "multinomial"` and `J`. [ilm_model()] reads the family off the
#'   response instead.
#' @param re_list Named list of random terms. Each element is a grouping vector
#'   (random intercept), a `list(group =, Z =)` (random slopes), or a
#'   `list(basis =)` (a smooth, from `ilm_smooth()`). The default, an empty
#'   list, fits the fixed effects alone.
#' @param re_struct Optional named list of covariance structures, named by term
#'   as `re_list` is, each element a list: `type` (`"us"`, `"diag"`, or `"rr"`
#'   with `rank`) for the covariance across a multinomial outcome's categories,
#'   and `d_cor = FALSE` to drop an intercept-slope correlation in any family.
#'   A term it leaves out gets `"us"` with its correlations, so only the terms
#'   that differ need naming. See the section above and the examples.
#' @param ar Optional correlation over time, from [ilm_ar1()], [ilm_car1()] or
#'   [ilm_rw1()] given vectors -- a structure given by name, `~ time | group`,
#'   is built from the data by [ilm_model()] -- or the older bare AR(1) list,
#'   `list(idx =, n_group =, Tt =)`.
#' @param censor Optional censoring specification from [ilm_censor()], marking
#'   observations known only as an interval -- at or below a floor, at or above
#'   a ceiling. Supported for the gaussian family, where it gives a Tobit model.
#' @param rp Internal. The flexible parametric baseline: knots, the derivative
#'   design and which columns of `X` hold the spline. Built by [ilm_model()]
#'   from `rp_df`.
#' @param Zd Optional design matrix for the dispersion model, one row per
#'   observation. Its columns become a linear predictor for the logarithm of
#'   the dispersion, so its intercept replaces the single dispersion parameter.
#'   Built by [ilm_model()] from `dispformula`.
#' @param disp_mu Logical. Add a term in the logarithm of the fitted mean to
#'   that predictor, making the dispersion a power of the mean.
#' @param ylevels Optional character vector of category labels, used in output.
#' @param weights Optional numeric vector of **frequency** weights: the number of
#'   replicate observations each row stands for, exactly as in a binomial `glm()`
#'   fitted to grouped data. A weighted fit is then numerically identical to
#'   expanding each row, standard errors included.
#'
#'   Valid only when the pooled observations share every random effect in the
#'   model -- you may aggregate within subject and covariate pattern, but not
#'   across subjects. These are **not** sampling weights; see the
#'   `weights_type` check and the note below.
#' @param Zzi Optional design matrix for the zero part of a count model, one
#'   row per observation, modelling the logit of an excess-zero probability.
#'   Built by [ilm_model()] from `ziformula`.
#' @param zi_type `"inflated"` for a mixture, where a zero may have come either
#'   from the zero process or from the count itself, or `"hurdle"`, where every
#'   zero comes from the zero process and the positives come from a count that
#'   cannot be zero. Ignored when `Zzi` is `NULL`.
#' @param verbose Logical. Print the checks while fitting.
#' @param restarts Integer. Number of optimiser restarts from the fit's own
#'   solution. They refine it and confirm where it stopped (the `optimizer`
#'   check reads them), but begin nowhere else, so they do not search for
#'   other optima.
#' @param joint Logical. Also compute the joint precision over fixed and random
#'   parameters. Needed by [predict.ilm_model()] to propagate uncertainty in penalised
#'   smooth coefficients; [ilm_model()] switches it on automatically when the model
#'   contains smooths.
#' @param reml Logical. Integrate the fixed effects out along with the random
#'   ones, giving restricted maximum likelihood. Under a flat prior that
#'   integral IS the restricted likelihood, and for a linear-gaussian model the
#'   Laplace approximation to it is exact -- so for a gaussian response this is
#'   REML rather than an approximation to it. For any other family the Laplace
#'   approximation to the same integral is itself approximate: an
#'   approximately restricted likelihood, which reduces maximum likelihood's
#'   downward bias in the variance components but has none of REML's exact
#'   properties. The fit records which of the two it is in `reml_exact`. See
#'   [ilm_model()] for when to switch it on.
#' @param boundary `"hold"` (maximum likelihood; a covariance that reaches the
#'   edge of its range is held there) or `"avoid"` (the boundary-avoiding
#'   penalty of Chung et al. 2013, 2015). See [ilm_model()] for what each
#'   implies.
#' @param offset Optional numeric vector, one value per row of `X`, added to
#'   the linear predictor with its coefficient fixed at one -- log exposure
#'   for a rate. Through [ilm_model()] it is written in the formula,
#'   `offset(log(exposure))`, as in [stats::glm()]. Supported for the
#'   families with one linear predictor; not for multinomial, ordinal or
#'   flexible parametric survival models. It enters the conditional mean
#'   only, not a zero part or a dispersion model.
#'
#' @return An object of class `"ilm_model"`: a list whose most useful elements are
#'   `checks` (the diagnostic table), `Sigma` (fitted random-effect
#'   covariances, across the categories for a multinomial model),
#'   `beta` (fixed effects as a p-by-C matrix), `opt` (optimiser output), `sdr`
#'   (`TMB::sdreport()` output) and `ok` (whether every check passed).
#'
#' @section A warning about sampling weights:
#' Passing inverse-probability or survey weights here is not supported and will
#' mislead you. In a *mixed* model the weight multiplies the conditional
#' likelihood inside the Laplace integral, so each cluster appears to carry more
#' information than it does; both the standard errors and the coefficients are
#' affected. Proper handling needs scaled level-specific weights and a
#' design-based variance estimator, neither of which is implemented. The
#' `weights_type` check flags weights that look like sampling weights.
#'
#' @references
#' Kristensen, K., Nielsen, A., Berg, C. W., Skaug, H., & Bell, B. M. (2016).
#' TMB: Automatic differentiation and Laplace approximation.
#' *Journal of Statistical Software*, 70(5), 1--21.
#'
#' Agresti, A. (2013). *Categorical Data Analysis*, 3rd ed. Wiley.
#'
#' Pfeffermann, D., Skinner, C. J., Holmes, D. J., Goldstein, H., & Rasbash, J.
#' (1998). Weighting for unequal selection probabilities in multilevel models.
#' *Journal of the Royal Statistical Society, Series B*, 60(1), 23--40.
#'
#' Rabe-Hesketh, S., & Skrondal, A. (2006). Multilevel modelling of complex
#' survey data. *Journal of the Royal Statistical Society, Series A*, 169(4),
#' 805--827.
#'
#' @seealso [ilm_model()] for the formula interface, [summary.ilm_model()],
#'   [ilm_consistency()].
#' @examples
#' set.seed(1)
#' n <- 300
#' x <- rnorm(n)
#' site <- factor(sample(20, n, TRUE))
#' X <- cbind("(Intercept)" = 1, x = x)
#'
#' ## a gaussian response, the default family, with a random intercept per site
#' y <- 0.5 * x + rnorm(20)[site] + rnorm(n)
#' fit <- ilm_fit(X, y, re_list = list(site = site), verbose = FALSE)
#' coef(fit)
#'
#' \donttest{
#' ## a nominal outcome with four categories, coded 1 to 4, whose site
#' ## intercepts share one dimension across the three category dimensions
#' u <- rnorm(20)[site]
#' eta <- cbind(-u, u + 0.4 * x, 0.5 * u, -0.5 * u)
#' k <- apply(exp(eta) / rowSums(exp(eta)), 1, function(p) sample(4, 1, prob = p))
#' fit2 <- ilm_fit(X, k, J = 4, family = "multinomial",
#'                 re_list = list(site = site),
#'                 re_struct = list(site = list(type = "rr", rank = 1)),
#'                 verbose = FALSE)
#' fit2$Sigma
#' }
#' @export
ilm_fit <- function(X, y, J = NULL, re_list = list(), re_struct = NULL, ar = NULL,
                     ylevels = NULL, weights = NULL, family = "gaussian",
                     verbose = TRUE, restarts = 3L, joint = FALSE,
                     censor = NULL, Zd = NULL, disp_mu = FALSE,
                     rp = NULL, Zzi = NULL, zi_type = c("inflated", "hurdle"),
                     reml = FALSE, boundary = c("hold", "avoid"),
                     offset = NULL) {
  zi_type <- match.arg(zi_type)
  boundary <- match.arg(boundary)
  ## A category count with no family is a multinomial call written when that
  ## was the default. Fitting a gaussian model to its category codes would
  ## return numbers that look like an answer.
  if (missing(family) && !is.null(J) && J >= 3L)
    stop("`J` gives ", J, " categories but `family` is not given, and the ",
         "default is \"gaussian\". For a nominal outcome, say ",
         "family = \"multinomial\"; for an ordered one, family = \"ordinal\".",
         call. = FALSE)
  fam <- if (is.list(family)) family else ilm_family(family)
  ## Integrating the fixed effects out under a flat prior is available for any
  ## family: the fixed effects are simply added to the parameters the Laplace
  ## approximation integrates over. What differs is how much it delivers. For a linear
  ## model the integral is exact and the result is textbook REML, unbiased with
  ## the n - p divisor. For anything else the Laplace approximation to that
  ## integral is itself an approximation, so what comes out is an
  ## approximately-restricted likelihood: it still removes most of the
  ## downward bias in the variance components, and it is not entitled to REML's
  ## exact properties. Recorded on the fit as `reml_exact` so nothing has to
  ## infer which of the two it is holding.
  reml_exact <- isTRUE(reml) && identical(fam$name, "gaussian")
  ## Censoring: derive the codes from THIS response, so a simulated replicate
  ## is censored by the same rule the data were rather than inheriting the
  ## observed pattern. See ilm_censor().
  if (!is.null(censor)) {
    if (!isTRUE(fam$censorable))
      stop("the ", fam$name, " family has no censored form. Censoring needs a ",
           "continuous response whose distribution function can be evaluated; ",
           "available: gaussian, and the survival families weibull, lognormal, ",
           "loglogistic and rp.", call. = FALSE)
    if (length(censor) != nrow(X))
      stop("`censor` has ", length(censor), " values but the model matrix has ",
           nrow(X), " rows", call. = FALSE)
  }
  cens <- ilm_censor_for(censor, y)
  ## An ordered response has thresholds where every other family has an
  ## intercept, and a column of ones would be confounded with all of them at
  ## once rather than with any one of them.
  has_ord <- isTRUE(fam$ordinal)
  if (has_ord) {
    if (is.null(J) || J < 3L)
      stop("an ordinal family needs at least 3 ordered categories; with 2 the ",
           "thresholds collapse to a single intercept and the model is a ",
           "binomial one -- use family = \"binomial\".", call. = FALSE)
    if ("(Intercept)" %in% colnames(X))
      stop("internal: an ordinal design still carries an intercept column",
           call. = FALSE)
  }
  ## A dispersion model replaces the single dispersion parameter with a linear
  ## predictor for its logarithm. It needs a dispersion to model in the first
  ## place, which a poisson or binomial response does not have -- their spread
  ## is fixed by their mean, and the remedy for extra spread there is a
  ## different family, not a formula.
  if (!is.null(Zd) || isTRUE(disp_mu)) {
    if (fam$n_disp < 1L)
      stop("the ", fam$name, " family has no dispersion parameter to model: ",
           "its variance is determined by its mean. For counts that are more ",
           "spread out than poisson allows, use family = \"nbinom\"; for a ",
           "binary response, extra spread has to come from a random effect.",
           call. = FALSE)
    if (!is.null(Zd) && nrow(Zd) != nrow(X))
      stop("the dispersion design has ", nrow(Zd), " rows but the model ",
           "matrix has ", nrow(X), call. = FALSE)
  }
  ## A zero part needs a response for which a zero is a distinct event that the
  ## distribution already gives a probability to, so that "more zeros than
  ## this" is a statement with content. That is counts.
  has_zi <- !is.null(Zzi)
  if (has_zi) {
    if (!isTRUE(fam$zi_ok))
      stop("`ziformula` applies to counts (poisson, nbinom), not to the ",
           fam$name, " family: a zero there is an ordinary value of a ",
           "continuous response and carries no separate probability to ",
           "inflate.", call. = FALSE)
    if (nrow(Zzi) != nrow(X))
      stop("the zero-part design has ", nrow(Zzi), " rows but the model ",
           "matrix has ", nrow(X), call. = FALSE)
    ## A mixture adds the probability that the response distribution produced
    ## a zero by itself. A continuous one never does -- its density at zero is
    ## a density, not a probability -- so "inflated" has nothing to add and
    ## every zero necessarily came from the zero process. That is a hurdle,
    ## and asking for the other thing is asking for something that does not
    ## exist rather than for a worse approximation of it.
    if (isTRUE(fam$continuous) && !identical(zi_type, "hurdle"))
      stop("the ", fam$name, " family is continuous, so a zero-inflated ",
           "MIXTURE is not defined for it: there is no probability that the ",
           "response produced a zero on its own to mix with. Every zero comes ",
           "from the zero process, which is zi_type = \"hurdle\".",
           call. = FALSE)
  }
  ## An accelerated failure time model works on log(t), so a non-positive time
  ## is not a hard case, it is a contradiction. Say so rather than returning
  ## NaN from inside the optimiser.
  if (isTRUE(fam$positive)) {
    bad <- !is.na(y) & y <= 0
    if (any(bad))
      stop("the ", fam$name, " family models log(time), so every response must ",
           "be strictly positive; ", sum(bad), " value",
           if (sum(bad) > 1L) "s are" else " is", " zero or negative",
           if (any(y[bad] == 0, na.rm = TRUE))
             ". A recorded time of exactly 0 usually means an event before the first assessment: give it the smallest time the study could have measured, or left-censor it with ilm_censor()." else "",
           call. = FALSE)
  }
  ## Accept a spec from ilm_ar1()/ilm_car1(), or the bare list the fitter took
  ## before those existed.
  ar <- ilm_as_cor(ar)
  if (!is.null(ar) && length(ar$idx) != nrow(X))
    stop("the correlation structure covers ", length(ar$idx),
         " observations but the model matrix has ", nrow(X),
         " rows. Build it from the same rows the model is fitted to.",
         call. = FALSE)
  ## J is the number of outcome categories, and is meaningful only for the
  ## multinomial; every other family uses a single linear predictor.
  if (is.null(J)) J <- 2L
  C <- fam$C_of(J); N <- nrow(X); p <- ncol(X)
  ## An offset is a term of the linear predictor with its coefficient fixed at
  ## one -- log exposure for a rate. It shifts the one linear predictor a
  ## count, binary, continuous or survival model has; a multinomial or
  ## ordinal model has several, or thresholds, and an offset has no single
  ## place in them.
  if (!is.null(offset)) {
    offset <- as.numeric(offset)
    if (length(offset) != N || any(!is.finite(offset)))
      stop("`offset` must be one finite number per row of X: ", length(offset),
           " given for ", N, " rows", if (any(!is.finite(offset))) ", some not finite" else "",
           call. = FALSE)
    if (C > 1L || isTRUE(fam$ordinal) || !is.null(rp))
      stop("an offset is supported for families with one linear predictor; ",
           "this ", if (C > 1L) "multinomial" else if (!is.null(rp))
           "flexible parametric survival" else "ordinal", " model has ",
           if (!is.null(rp)) "a baseline spline in its" else "more than one",
           " linear predictor", call. = FALSE)
    if (all(offset == 0)) offset <- NULL
  }
  Tc <- if (fam$name == "multinomial") contr.sum(J) else matrix(1, 1, 1)
  re <- ilm_norm_re(re_list, N)
  ## A term the list leaves out gets the default, so a structure can be set
  ## for one term without spelling out every other -- which is how the
  ## argument reads, and what a remedy for one term needs. Indexing by the
  ## term names alone turned each term left out into an element named NA,
  ## and the fit stopped with an error about `re_struct$NA`. A name that is
  ## not a term stops here too: a misspelt structure quietly ignored would
  ## fit something other than what was asked for.
  if (is.null(re_struct)) re_struct <- list()
  unknown <- setdiff(names(re_struct), names(re))
  if (length(unknown) || (length(re_struct) && is.null(names(re_struct))))
    stop("`re_struct` must be a list named by random-effect term, and ",
         if (length(unknown)) paste0(paste(sprintf("'%s'", unknown), collapse = ", "),
                                     if (length(unknown) > 1L) " are not terms" else " is not a term",
                                     " of this model. ")
         else "its elements have no names. ",
         if (length(re)) paste0("The terms are: ", paste(sprintf("'%s'", names(re)), collapse = ", "), ".")
         else "This model has no random-effect terms.", call. = FALSE)
  re_struct <- lapply(stats::setNames(names(re), names(re)), function(nm)
    if (is.null(re_struct[[nm]])) list(type = "us") else re_struct[[nm]])
  for (nm in names(re_struct)) {
    if (is.null(re_struct[[nm]]$rank))  re_struct[[nm]]$rank  <- NA_integer_
    if (is.null(re_struct[[nm]]$d_cor)) re_struct[[nm]]$d_cor <- TRUE
    ## `type` defaults like everything else in an element: the covariance
    ## across categories means nothing outside a multinomial model, and
    ## list(subj = list(d_cor = FALSE)) -- all an uncorrelated random slope in
    ## any other family needs -- used to stop, asking for it
    if (is.null(re_struct[[nm]]$type)) re_struct[[nm]]$type <- "us"
    ty_nm <- re_struct[[nm]]$type
    if (!ty_nm %in% c("us", "diag", "rr"))
      stop(sprintf("re_struct$%s$type must be one of \"us\", \"diag\" or \"rr\"", nm),
           call. = FALSE)
    ## rank = 2 is a double, which is what anyone would actually type, but the
    ## width and parameter counts below are gathered with vapply(..., 1L) and
    ## fail on a double.  Coerce once, here, having checked it is sensible.
    r <- re_struct[[nm]]$rank
    if (ty_nm == "rr") {
      if (is.na(r))
        stop(sprintf("re_struct$%s: a \"rr\" structure needs a rank, e.g. list(type = \"rr\", rank = 2)", nm),
             call. = FALSE)
      if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || r != round(r) || r < 1)
        stop(sprintf("re_struct$%s$rank must be a single whole number >= 1", nm),
             call. = FALSE)
      if (r > C)
        stop(sprintf("re_struct$%s$rank is %d, but there are only %d category dimensions; use type = \"us\" for a full-rank covariance",
                     nm, as.integer(r), C), call. = FALSE)
      re_struct[[nm]]$rank <- as.integer(r)
    } else re_struct[[nm]]$rank <- NA_integer_
  }

  if (is.null(weights)) weights <- rep(1, N)
  if (length(weights) != N) stop("weights must have one entry per row of X")
  if (any(weights < 0)) stop("weights must be non-negative")
  pre <- ilm_precheck(y, J, re, re_struct, ar, weights, fam)
  ilm_ar_budget_warn(pre, ar, fam)
  if (verbose) ilm_print_checks(pre, "pre-fit data checks")
  if (any(pre$status == "FAIL") && verbose)
    cat("\n>> pre-fit checks FAILED; fitting anyway, but treat the result as unreliable.\n")

  ## For the multinomial the response becomes a COUNT matrix, with wrow scaling
  ## the log-normaliser.  Every other family takes the response as supplied.
  if (fam$name == "multinomial") {
    yobs <- matrix(0, N, J); yobs[cbind(seq_len(N), y)] <- weights
  } else {
    ilm_check_response(y, fam, has_zero_part = has_zi)
    yobs <- as.numeric(y)
  }
  ## For an ordered response the likelihood needs, per row, which threshold
  ## bounds it above and which below, and whether either of those is actually
  ## a limit rather than a cut. All of it comes from the response, so it is
  ## built once here rather than inside the tape.
  ord_idx <- if (has_ord) list(
    iu = pmin(as.integer(y), J - 1L), il = pmax(as.integer(y) - 1L, 1L),
    mu = as.numeric(as.integer(y) < J), ml = as.numeric(as.integer(y) > 1L))
    else NULL
  K   <- length(re)
  nlk <- vapply(re, `[[`, 1L, "nl"); dk <- vapply(re, `[[`, 1L, "d")
  wk  <- vapply(names(re), function(nm) ilm_str_width(re_struct[[nm]], C), 1L)
  npc <- vapply(names(re), function(nm) ilm_str_npar(re_struct[[nm]], C), 1L)
  dcor <- vapply(re_struct, function(s) isTRUE(s$d_cor), TRUE)
  npd  <- as.integer(mapply(ilm_npar_d, dk, dcor))
  ty  <- vapply(re_struct, `[[`, "", "type"); rk <- vapply(re_struct, `[[`, 1L, "rank")
  bl  <- as.integer(nlk * dk * wk); boff <- c(0L, cumsum(bl))
  tl  <- as.integer(npc + npd);     toff <- c(0L, cumsum(tl))

  ## names in obj$par order: beta (column-major over categories), theta, [ar]
  xn <- colnames(X); if (is.null(xn)) xn <- paste0("X", seq_len(p))
  if (is.null(ylevels))
    ylevels <- if (fam$name == "multinomial") paste0("cat", seq_len(J)) else ""
  ## a univariate family has one unnamed linear predictor, so its coefficient
  ## names are simply the predictor names
  cpre <- if (fam$name == "multinomial") paste0(ylevels[seq_len(C)], ":") else rep("", C)
  pnames <- c(
    unlist(lapply(seq_len(C), function(cc) paste0(cpre[cc], xn))),
    unlist(lapply(seq_len(K), function(k) {
      nm <- names(re)[k]
      a <- switch(ty[k], us = ilm_nm_tri(nm, C), diag = ilm_nm_diag(nm, C),
                  rr = ilm_nm_lam(nm, C, rk[k]))
      if (dk[k] > 1L) a <- c(a, ilm_nm_ld(nm, dk[k], dcor[k]))
      a
    })))
  has_dm <- !is.null(Zd) || isTRUE(disp_mu)
  if (fam$n_disp > 0L && !has_dm) pnames <- c(pnames, fam$disp_names)
  if (has_dm) {
    if (!is.null(Zd)) pnames <- c(pnames, paste0("disp:", colnames(Zd)))
    if (isTRUE(disp_mu)) pnames <- c(pnames, "disp:mu_power")
    ## a second dispersion parameter (nbinom has none, but keep the block
    ## general) is still a plain scalar
    if (fam$n_disp > 1L)
      pnames <- c(pnames, fam$disp_names[-1L])
  }
  if (has_ord) pnames <- c(pnames, paste0("zeta:", ilm_ord_cut_names(ylevels, J)))
  if (has_zi) pnames <- c(pnames, paste0("zi:", colnames(Zzi)))
  ## a random walk has a variance and no correlation
  if (!is.null(ar)) pnames <- c(pnames, ilm_nm_tri("ar", C),
                                if (!identical(ar$type, "rw1")) "ar:rho_raw")

  ## ---- the fit runs on standardised columns (ilm_rescale.R) ----------------
  ## Each non-constant column of the fixed design, the zero part's and the
  ## dispersion model's is divided by its SD (and centred, in that variant),
  ## and everything is converted back exactly before the fit is returned.
  ## A flexible baseline's columns are functions of the response and are
  ## left as they are, with the derivative design that matches them.
  rs_mode <- getOption("illume.rescale", "scale")
  sc_x <- sc_zi <- sc_d <- NULL
  X_user <- X; Zzi_user <- Zzi; Zd_user <- Zd
  if (!identical(rs_mode, "none")) {
    cen <- identical(rs_mode, "centre")
    sc_x <- ilm_col_scales(X, cen, skip = if (!is.null(rp)) rp$cols else integer(0))
    X <- ilm_apply_scales(X, sc_x)
    if (!is.null(Zzi)) { sc_zi <- ilm_col_scales(Zzi, cen); Zzi <- ilm_apply_scales(Zzi, sc_zi) }
    if (!is.null(Zd))  { sc_d  <- ilm_col_scales(Zd, cen);  Zd  <- ilm_apply_scales(Zd, sc_d) }
  }
  rescaled <- isTRUE(sc_x$any) || isTRUE(sc_zi$any) || isTRUE(sc_d$any)

  dl <- list(X = X, yobs = yobs, wrow = weights, Tct = t(Tc),
             offv = if (is.null(offset)) numeric(N) else offset,
             n_disp = fam$n_disp,
             ## the derivative of the linear predictor with respect to log
             ## time, which a flexible parametric density needs and nothing
             ## else does; zero columns everywhere but the spline
             Drp = if (is.null(rp)) matrix(0, nrow(X), 0L) else rp$D,
             has_rp = !is.null(rp),
             Zdisp = if (is.null(Zd)) matrix(0, nrow(X), 0L) else Zd,
             has_dm = has_dm, disp_mu = isTRUE(disp_mu),
             Zzi = if (is.null(Zzi)) matrix(0, nrow(X), 0L) else Zzi,
             has_ord = has_ord,
             ## rows of cumulative sums: row j adds the first j - 1 gaps, so
             ## the first threshold gets none and the ordering is structural
             ord_L = if (has_ord)
               outer(seq_len(J - 1L), seq_len(J - 2L), `>`) * 1 else
               matrix(0, 0, 0),
             ord_iu = if (has_ord) ord_idx$iu else integer(0),
             ord_il = if (has_ord) ord_idx$il else integer(0),
             ord_mu = if (has_ord) ord_idx$mu else numeric(0),
             ord_ml = if (has_ord) ord_idx$ml else numeric(0),
             has_zi = has_zi, zi_hurdle = identical(zi_type, "hurdle"),
             zi_cont = isTRUE(fam$continuous),
             ## split once, outside the likelihood: the zero rows and the
             ## positive rows take different terms, and indexing them keeps the
             ## hurdle's truncation factor from ever being evaluated on a row
             ## where it is undefined
             i_zero = if (has_zi) which(as.numeric(yobs) == 0) else integer(0),
             i_pos  = if (has_zi) which(as.numeric(yobs) >  0) else integer(0),
             yzero  = if (has_zi) rep(0, nrow(X)) else numeric(0),
             grp = lapply(re, `[[`, "group"), Zl = lapply(re, `[[`, "Z"),
             kind = vapply(re, `[[`, "", "kind"), bas = lapply(re, `[[`, "basis"),
             b_idx = lapply(seq_len(K), function(k) (boff[k] + 1L):boff[k + 1L]),
             t_idx = lapply(seq_len(K), function(k) (toff[k] + 1L):toff[k + 1L]),
             nlk = as.integer(nlk), dk = as.integer(dk), wk = as.integer(wk),
             npc = as.integer(npc), ty = as.character(ty), rk = as.integer(rk),
             dcor = as.logical(dcor), K = K, C = C, has_ar = !is.null(ar),
             is_car = isTRUE(ar$type == "car1"),
             is_rw = isTRUE(ar$type == "rw1"),
             ## the boundary-avoiding penalty, and which terms it applies to:
             ## populations only -- a smooth's penalty variance reaching zero
             ## is the smooth becoming linear, which is not a boundary to keep
             ## it from -- and not a reduced-rank term, whose covariance is
             ## singular by construction
             pen_re = if (identical(boundary, "avoid")) 1 else 0,
             pen_k = vapply(re, function(e) !identical(e$kind, "basis"), TRUE) &
               ty != "rr")
  if (!is.null(ar)) {
    if (ar$type %in% c("car1", "rw1")) {
      ## cells are ordered by group then time, so the preceding observation of
      ## a group is always the cell before it -- the same fact the evenly
      ## spaced case relies on, and why the index arithmetic is shared
      dl$ar_idx <- ar$idx; dl$idx1 <- ar$first
      dl$idx_t <- ar$rest; dl$idx_lag <- ar$prev
      dl$ar_gap <- as.numeric(ar$gap)
      dl$n_g <- ar$n_group; dl$Tt <- NA_integer_
    } else {
      i1 <- (seq_len(ar$n_group) - 1L) * ar$Tt + 1L
      dl$ar_idx <- ar$idx; dl$idx1 <- i1
      dl$idx_t <- setdiff(seq_len(ar$n_cell), i1); dl$idx_lag <- dl$idx_t - 1L
      dl$ar_gap <- numeric(0)
      dl$n_g <- ar$n_group; dl$Tt <- ar$Tt
    }
    dl$nre_ar <- length(dl$idx_t)
  }

  fam_nll <- fam$nll                    # captured in the closure, not via dl
  fam_logden <- fam$logden
  fam_linkinv <- fam$linkinv
  f <- function(pars) {
    getAll(pars, dl)
    nll <- 0; eta <- X %*% beta + offv; sdv <- AD(numeric(0))
    for (k in seq_len(K)) {
      d <- dk[k]; nl <- nlk[k]; w <- wk[k]
      blk <- matrix(bvec[b_idx[[k]]], nl * d, w)   # rows: dimension-major
      th  <- theta[t_idx[[k]]]
      rows <- function(i) blk[((i - 1L) * nl + 1L):(i * nl), , drop = FALSE]
      if (ty[k] == "rr") {                         # columns are already N(0,1)
        Lam <- ilm_mkLam(th[1:npc[k]], C, rk[k]); lcld <- 0
        M <- lapply(1:d, rows)
        S <- Lam %*% t(Lam)
      } else {
        L <- if (ty[k] == "diag") ilm_mkD(th[1:npc[k]], C) else ilm_mkL(th[1:npc[k]], C)
        Lci <- solve(t(L)); lcld <- sum(log(diag(L)))
        M <- lapply(1:d, function(i) rows(i) %*% Lci)
        S <- L %*% t(L)
      }
      ## quadratic form.  With row covariance I_nl (x) Sigma_d and column
      ## covariance Sigma_c, tr(Sc^-1 B' (I (x) Sd^-1) B) collapses to
      ## sum_ij Sd^-1[i,j] * sum(M_i * M_j) -- no Kronecker is ever formed.
      if (d == 1L) {
        nll <- nll + 0.5 * sum(M[[1]] * M[[1]])
      } else {
        Ld <- ilm_mkLd(th[(npc[k] + 1L):(npc[k] + ilm_npar_d(d, dcor[k]))], d, dcor[k])
        ## sum_ij Sd^-1[i,j] <M_i, M_j> = sum_k || sum_i A[k,i] M_i ||^2 with
        ## A = Ld^-1.  A triangular solve, so Sigma_d is never inverted -- which
        ## matters because the intercept-slope correlation can reach +/-1.
        A <- solve(Ld)
        for (kk in 1:d) {
          Nk <- A[kk, 1] * M[[1]]
          if (kk > 1L) for (i in 2:kk) Nk <- Nk + A[kk, i] * M[[i]]
          nll <- nll + 0.5 * sum(Nk * Nk)
        }
        nll <- nll + w * nl * sum(log(diag(Ld)))
      }
      nll <- nll + nl * d * lcld
      ## boundary = "avoid": half the log-determinant of the term's covariance,
      ## Sigma_cat (x) Sigma_d, added to the log-likelihood (Chung et al. 2013,
      ## 2015). In one dimension it is log(sigma), a gamma(2) prior on the SD --
      ## in the log-SD parameterisation a barrier, so no estimate can reach
      ## zero, and a correlation cannot reach +/-1 either, where the
      ## determinant vanishes. Its pull is O(1) against a likelihood that grows
      ## with the data, so it matters only where the data cannot resolve the
      ## covariance -- which is where the boundary is.
      if (pen_re > 0 && pen_k[k]) {
        lp <- d * lcld
        if (d > 1L) lp <- lp + w * sum(log(diag(Ld)))
        nll <- nll - pen_re * lp
      }
      if (kind[k] == "basis") {
        ctb <- bas[[k]] %*% rows(1L)             # dense basis, no grouping index
        if (ty[k] == "rr") ctb <- ctb %*% t(Lam)
        eta <- eta + ctb
      } else {
        Zk <- Zl[[k]]; gk <- grp[[k]]
        for (i in 1:d) {
          ctb <- rows(i)[gk, , drop = FALSE]
          if (ty[k] == "rr") ctb <- ctb %*% t(Lam)
          eta <- eta + Zk[, i] * ctb
        }
      }
      sdv <- c(sdv, sqrt(diag(S)))
    }
    if (has_ar && is_rw) {
      La <- ilm_mkL(lchol_ar, C)
      ## A random walk. Each group's first cell is held at zero -- mapped, not
      ## integrated, below -- so it has no density of its own, and every step
      ## after it is an independent change with covariance Sigma per unit of
      ## time: variance gap * Sigma across a gap. The log(gap) term is a
      ## constant, kept so the likelihood is the likelihood.
      rsd <- B_ar[idx_t, , drop = FALSE] - B_ar[idx_lag, , drop = FALSE]
      W <- (rsd / sqrt(ar_gap)) %*% solve(t(La))
      nll <- nll + 0.5 * sum(W * W) + nre_ar * sum(log(diag(La))) +
             (C / 2) * sum(log(ar_gap))
      eta <- eta + B_ar[ar_idx, , drop = FALSE]
      Sa <- La %*% t(La); sdv <- c(sdv, sqrt(diag(Sa)))
    } else if (has_ar) {
      La <- ilm_mkL(lchol_ar, C)
      ## the first observation of each group, marginally
      W1 <- B_ar[idx1, , drop = FALSE] %*% solve(t(La))
      nll <- nll + 0.5 * sum(W1 * W1) + n_g * sum(log(diag(La)))
      ## Every transition after that is Markov.  The only difference between
      ## the two structures is whether the correlation from one observation to
      ## the next is a single number or depends on the gap.
      if (is_car) {
        ## CAR(1): phi_k = rho ^ d_k, innovation variance 1 - phi_k^2.  Exact
        ## for the Ornstein-Uhlenbeck process, so an irregular gap costs
        ## nothing in accuracy.
        ##
        ## Parameterised on log(range) rather than on rho.  rho is the
        ## correlation one TIME UNIT apart, so with fine units (seconds, days)
        ## it sits at 0.9999-something and the gradient in it is negligible;
        ## the range is in the units of time and just shifts when they change.
        rng <- exp(rho_raw)
        phi <- exp(-ar_gap / rng)
        rho <- exp(-1 / rng)
        rsd <- B_ar[idx_t, , drop = FALSE] - phi * B_ar[idx_lag, , drop = FALSE]
        W <- (rsd / sqrt(1 - phi^2)) %*% solve(t(La))
        nll <- nll + 0.5 * sum(W * W) + nre_ar * sum(log(diag(La))) +
               (C / 2) * sum(log(1 - phi^2))
      } else {
        rho <- tanh(rho_raw)
        rsd <- B_ar[idx_t, , drop = FALSE] - rho * B_ar[idx_lag, , drop = FALSE]
        W <- (rsd %*% solve(t(La))) / sqrt(1 - rho^2)
        nll <- nll + 0.5 * sum(W * W) +
               nre_ar * (sum(log(diag(La))) + (C / 2) * log(1 - rho^2))
      }
      eta <- eta + B_ar[ar_idx, , drop = FALSE]
      Sa <- La %*% t(La); sdv <- c(sdv, sqrt(diag(Sa)))
      ADREPORT(rho)
    }
    ## The only family-specific line in the whole likelihood.  Everything above
    ## builds eta and accumulates the random-effect prior, and none of it
    ## depends on the response distribution.
    ## logdisp exists only when there is no dispersion model, or when the
    ## family has a second dispersion parameter the model does not cover
    dsp <- if (n_disp > 0L && !has_dm) logdisp else numeric(0)
    ## A dispersion model gives every row its own log dispersion. The reserved
    ## `mu` term makes it a power of the fitted mean, which is the remedy for
    ## the pattern ilm_check_variance() calls a trend; everything else in the
    ## dispersion design is ordinary data.
    lsig <- NULL
    if (has_dm) {
      lsig <- if (ncol(Zdisp) > 0L) as.vector(Zdisp %*% gamma) else 0 * eta[, 1]
      if (disp_mu) {
        mu1 <- fam_linkinv(eta[, 1])
        lsig <- lsig + mu_pow * log(abs(mu1) + 1e-8)
      }
      dsp <- if (n_disp > 1L) c(0, logdisp) else numeric(0)
    }
    etad <- if (has_rp) as.vector(Drp %*% beta[, 1]) else NULL
    ## The thresholds are a first value and a set of log increments, so they
    ## come out ordered whatever the optimiser does with them.
    zt <- NULL
    if (has_ord) {
      zt <- zeta_raw[1] + ord_L %*% exp(zeta_raw[-1])
      ADREPORT(zt)
    }
    if (has_zi) {
      ## Second linear predictor, for the logit of the excess-zero
      ## probability. Everything below is on the log scale through
      ## logspace_add and logspace_sub, which compute log(exp(a) + exp(b)) and
      ## log(exp(a) - exp(b)) without forming either exponential -- the
      ## mixture weights and the truncation factor both underflow otherwise.
      lpz <- as.vector(Zzi %*% gzi)
      l1p <- logspace_add(0 * lpz, lpz)        # log(1 + exp(lpz))
      lden  <- fam_logden(eta, yobs,  dsp, logsig = lsig)
      lden0 <- fam_logden(eta, yzero, dsp, logsig = lsig)
      if (zi_hurdle) {
        ## a zero is a zero and nothing else, and a positive value comes from a
        ## distribution that cannot produce one. For a CONTINUOUS response
        ## that second part needs no rescaling: the density already puts no
        ## mass at zero, so 1 - f(0) is 1 and dividing by it would be dividing
        ## by one minus a density, which is not a probability at all.
        nll <- nll - sum(wrow[i_zero] * (lpz[i_zero] - l1p[i_zero]))
        nll <- nll - sum(wrow[i_pos] *
          (lden[i_pos] - l1p[i_pos] -
             (if (zi_cont) 0 else
                logspace_sub(0 * lden0[i_pos], lden0[i_pos]))))
      } else {
        ## a zero has two possible origins and the likelihood adds them
        nll <- nll - sum(wrow[i_zero] *
          (logspace_add(lpz[i_zero], lden0[i_zero]) - l1p[i_zero]))
        nll <- nll - sum(wrow[i_pos] * (lden[i_pos] - l1p[i_pos]))
      }
    } else
    nll <- nll + fam_nll(eta,
                         if (has_ord) structure(yobs, ord_idx = list(
                           iu = ord_iu, il = ord_il,
                           mu = ord_mu, ml = ord_ml)) else yobs,
                         wrow, dsp, Tct = Tct, cens = cens,
                         logsig = lsig, etad = etad, zeta = zt)
    sd_ <- sdv; ADREPORT(sd_)
    if (n_disp > 0L && !has_dm) { disp_ <- exp(logdisp); ADREPORT(disp_) }
    nll
  }

  pars <- list(beta = matrix(0, p, C))
  ## With no random or smooth terms there is nothing to integrate out, so the
  ## latent parameter block is omitted entirely rather than declared with length
  ## zero -- MakeADFun cannot make an empty vector random.
  if (sum(tl) > 0L) pars$theta <- rep(0, sum(tl))
  if (sum(bl) > 0L) pars$bvec  <- rep(0, sum(bl))
  if (fam$n_disp > 0L) {
    ## with a dispersion model the intercept of that model IS the log
    ## dispersion, so only the extra parameters beyond the first are kept
    nd <- if (has_dm) fam$n_disp - 1L else fam$n_disp
    if (nd > 0L) pars$logdisp <- rep(0, nd)
  }
  ## A flexible baseline starts with the log cumulative hazard rising at rate
  ## one in log time, which is the exponential special case. From beta = 0 the
  ## derivative is zero everywhere, which is the boundary of the valid region
  ## and a poor place to differentiate.
  if (!is.null(rp)) pars$beta[rp$cols[1L], 1L] <- 1
  if (has_dm) {
    if (!is.null(Zd)) pars$gamma <- rep(0, ncol(Zd))
    if (isTRUE(disp_mu)) pars$mu_pow <- 0

    ## WARM START. A dispersion model is a refinement of the ordinary fit, so
    ## start it from there. It matters most for the `mu` term: from beta = 0
    ## the fitted mean is zero for every row, log|mu| is the log of the
    ## numerical floor, and the power multiplying it can go anywhere. Measured
    ## on data with a true power of 1.0, a cold start converged falsely with
    ## the power at -115818 and the slope collapsed to zero.
    base <- try(suppressWarnings(
      ilm_fit(X, y, J, re_list, re_struct, ar, ylevels = ylevels,
              weights = weights, family = fam, verbose = FALSE,
              restarts = 1L, censor = censor, boundary = boundary,
              offset = offset)),
      silent = TRUE)
    if (!inherits(base, "try-error")) {
      bp <- base$opt$par; bn <- names(bp)
      pars$beta <- matrix(bp[bn == "beta"], p, C)
      if (sum(tl) > 0L && sum(bn == "theta") == sum(tl))
        pars$theta <- unname(bp[bn == "theta"])
      br <- base$sdr$par.random
      if (!is.null(br) && sum(bl) > 0L && sum(names(br) == "bvec") == sum(bl))
        pars$bvec <- unname(br[names(br) == "bvec"])
      ## the intercept of the dispersion model is the log dispersion the
      ## ordinary fit found
      if (!is.null(Zd) && "(Intercept)" %in% colnames(Zd) &&
          any(bn == "logdisp"))
        pars$gamma[match("(Intercept)", colnames(Zd))] <-
          unname(bp[bn == "logdisp"])[1L]
    }
    ## A power of the mean is a power of |mu|, which has no useful derivative
    ## where mu passes through zero.
    if (isTRUE(disp_mu)) {
      mu0 <- fam$linkinv(as.vector(X %*% pars$beta[, 1]) +
                           if (is.null(offset)) 0 else offset)
      if (any(mu0 > 0) && any(mu0 < 0))
        warning("`dispformula = ~ mu` makes the spread a power of the fitted ",
                "mean, and the fitted mean changes sign across these data, so ",
                "the term is not well behaved near the crossing. Model the ",
                "spread on a covariate instead, or shift the response so the ",
                "mean stays on one side of zero.", call. = FALSE)
    }
  }
  if (has_ord) {
    ## Start the thresholds at the cuts of the OBSERVED category proportions,
    ## which is the exact answer for a model with no predictors, and so a good
    ## place to begin for one with them.
    tab <- tapply(weights, factor(y, levels = seq_len(J)), sum)
    tab[is.na(tab)] <- 0
    cp <- cumsum(tab / sum(tab))[-J]
    cp <- pmin(pmax(cp, 1 / (2 * N)), 1 - 1 / (2 * N))
    th <- fam$qfun(cp)
    d <- pmax(diff(th), 1e-3)
    pars$zeta_raw <- c(th[1], log(d))
  }
  if (has_zi) {
    pars$gzi <- rep(0, ncol(Zzi))
    ## Start the zero part where the data already say it is. For a hurdle with
    ## a constant probability the observed proportion of zeros IS the maximum
    ## likelihood estimate of that probability, so this starts at the answer.
    ## For a mixture it is an upper bound -- some of those zeros came from the
    ## count part -- so start at half of it rather than above the truth.
    if ("(Intercept)" %in% colnames(Zzi)) {
      p0 <- mean(as.numeric(yobs) == 0, na.rm = TRUE)
      if (!identical(zi_type, "hurdle")) p0 <- p0 / 2
      p0 <- min(max(p0, 0.01), 0.95)
      pars$gzi[match("(Intercept)", colnames(Zzi))] <- log(p0 / (1 - p0))
    }
    ## and start the count part from the ordinary fit, for the same reason the
    ## dispersion model does: from beta = 0 every fitted mean is 1, and with a
    ## zero part free to explain the zeros the two can trade against each other
    ## into a flat region of the surface
    bz <- try(suppressWarnings(
      ilm_fit(X, y, J, re_list, re_struct, ar, ylevels = ylevels,
              weights = weights, family = fam, verbose = FALSE,
              restarts = 1L, censor = censor, Zd = Zd,
              disp_mu = disp_mu, boundary = boundary, offset = offset)),
    silent = TRUE)
    if (!inherits(bz, "try-error")) {
      bp <- bz$opt$par; bn <- names(bp)
      pars$beta <- matrix(bp[bn == "beta"], p, C)
      if (sum(tl) > 0L && sum(bn == "theta") == sum(tl))
        pars$theta <- unname(bp[bn == "theta"])
      if (!is.null(pars$logdisp) && sum(bn == "logdisp") == length(pars$logdisp))
        pars$logdisp <- unname(bp[bn == "logdisp"])
      if (!is.null(pars$gamma) && sum(bn == "gamma") == length(pars$gamma))
        pars$gamma <- unname(bp[bn == "gamma"])
      br <- bz$sdr$par.random
      if (!is.null(br) && sum(bl) > 0L && sum(names(br) == "bvec") == sum(bl))
        pars$bvec <- unname(br[names(br) == "bvec"])
    }
  }
  rnd <- if (sum(bl) > 0L) "bvec" else character(0)
  map <- list()
  if (!is.null(ar)) {
    pars$lchol_ar <- rep(0, ilm_ncov(C))
    if (identical(ar$type, "rw1")) {
      ## A variance per unit of time depends on the unit, so start where a
      ## TYPICAL STEP has variance one, whatever the unit -- with times in
      ## seconds, one per unit is a walk wandering by thousands per hour
      dg <- cumsum(c(1L, C - seq_len(C - 1L) + 1L))[seq_len(C)]
      pars$lchol_ar[dg] <- -0.5 * log(stats::median(ar$gap))
    } else {
      ## for CAR(1) rho_raw is log(range); starting at the median gap puts the
      ## correlation between consecutive observations near exp(-1)
      pars$rho_raw <- if (identical(ar$type, "car1"))
        log(stats::median(ar$gap)) else 0.5
    }
    pars$B_ar <- matrix(0, ar$n_cell, C); rnd <- c(rnd, "B_ar")
    ## A random walk's anchors are held at zero. Mapped out of the random
    ## block, the objective still sees them -- as the constant zero -- so the
    ## step arithmetic is the same at every cell, while the latent vector,
    ## the joint precision and par.random hold only the cells that are
    ## integrated, in cell order within each linear predictor.
    if (identical(ar$type, "rw1")) {
      code <- matrix(NA_integer_, ar$n_cell, C)
      code[ar$rest, ] <- seq_len(length(ar$rest) * C)
      map$B_ar <- factor(as.vector(code))
    }
  }
  t0 <- proc.time()[3]
  ## REML integrates the FIXED effects out along with the random ones. Under a
  ## flat prior that integral is the restricted likelihood, and for a
  ## linear-gaussian model the Laplace approximation to it is exact -- so
  ## adding "beta" to `random` is not an approximation to REML, it IS REML.
  ## Checked against lme4: variance components agree to 6e-08.
  rnd_fit <- if (reml) c(rnd, "beta") else rnd
  obj <- MakeADFun(f, pars, random = if (length(rnd_fit)) rnd_fit else NULL,
                   map = map, silent = TRUE)
  ## With nothing random and no dispersion parameter, REML leaves the outer
  ## optimiser nothing to estimate: the fixed effects have been integrated
  ## out, and there was nothing else. nlminb() then stopped with "'d' must
  ## be a nonempty numeric vector", which says nothing of why. Refused, with
  ## the reason, until such a model can be fitted by REML; not fitted by ML in
  ## its place, since a REML fit's criterion and an ML fit's are not the same
  ## kind of number.
  if (reml && !length(obj$par))
    stop("there is nothing for REML to estimate in this model: it has no ",
         "random effect and no dispersion parameter, so once REML integrates ",
         "the fixed effects out no parameter is left. Fit it with reml = FALSE, ",
         "which gives the same coefficients; its criterion is a likelihood, ",
         "not a restricted one, so compare it only with fits by maximum ",
         "likelihood.", call. = FALSE)
  ## guard: if a fill order in nm_* ever drifts from ilm_mkL/ilm_mkD/ilm_mkLam/ilm_mkLd, the
  ## names would silently mislabel every parameter.  Fail loudly instead.
  n_expected <- if (reml) length(pnames) - p * C else length(pnames)
  if (n_expected != length(obj$par))
    stop(sprintf("internal: %d parameter names for %d parameters",
                 n_expected, length(obj$par)))
  ctl <- list(iter.max = 3000, eval.max = 3000)
  ## Every optimisation goes through ilm_nlminb(), which keeps the best point
  ## where the objective and its gradient were finite. One that errors, that
  ## ilm_nlminb() had to cut short, or that stops where the objective or its
  ## gradient is not finite has broken down and has no answer to keep -- but
  ## the best cut-short point is remembered, in case every start breaks down.
  cut_short <- NULL
  nl <- function(st) {
    o <- tryCatch(ilm_nlminb(st, obj, ctl), error = function(e) e)
    if (inherits(o, "error")) return(o)
    if (isTRUE(o$nonfinite)) {
      if (is.null(cut_short) || o$objective < cut_short$objective) cut_short <<- o
      return(simpleError(o$message))
    }
    gr <- tryCatch(obj$gr(o$par), error = function(e) NA_real_)
    if (!is.finite(o$objective) || any(!is.finite(gr)))
      return(simpleError("NA/NaN gradient evaluation at the point the optimiser stopped"))
    o
  }
  opt <- nl(obj$par)
  ## A first optimisation that meets a non-finite gradient is tried again from
  ## other starts, the variance parameters a little lower and then higher:
  ## it is their log scale that runs off to where the Laplace arithmetic breaks
  all_broke <- FALSE
  if (inherits(opt, "error")) {
    first_err <- opt
    vp <- names(obj$par) %in% c("theta", "lchol_ar", "logdisp")
    for (shift in c(-1, 1)) {
      st <- obj$par; st[vp] <- st[vp] + shift
      opt <- nl(st)
      if (!inherits(opt, "error")) break
    }
    if (inherits(opt, "error")) {
      ## Every start broke down. The fit returns at the best point any of them
      ## reached where the objective and its gradient were finite, with its
      ## optimizer check failing, rather than stopping with an error; nlminb's
      ## own error is left only where no start ever saw such a point.
      if (is.null(cut_short)) stop(first_err)
      opt <- cut_short
      opt$all_starts <- TRUE
      opt$message <- sub("), so it stopped at the best point",
                         paste0(") from the default start and from two others with the ",
                                "variance parameters moved, so it stopped at the best point"),
                         opt$message, fixed = TRUE)
      all_broke <- TRUE
    }
  }
  if (all_broke) {
    invisible(tryCatch(obj$fn(opt$par), error = function(e) NULL))
    pl <- list(opt = opt, rs = list(n = 0L, same = NA, failed = 0L))
  } else {
  ## Restarts from the solution refine it. One that meets a non-finite
  ## gradient is set aside and the answer before it kept -- it used to stop
  ## the whole fit -- and restarts that return the same optimum are recorded,
  ## so that a stopping code nlminb reports there is read for what it is.
  polish <- function(o) {
    r <- list(n = 0L, same = NA, failed = 0L)
    for (k in seq_len(restarts)) {
      o2 <- nl(o$par)
      if (inherits(o2, "error")) {
        r$failed <- r$failed + 1L
        invisible(tryCatch(obj$fn(o$par), error = function(e) NULL))
        break
      }
      r$same <- abs(o2$objective - o$objective) <= 1e-6 * max(1, abs(o$objective)) &&
        max(abs(o2$par - o$par)) <= 1e-3
      r$n <- r$n + 1L
      o <- o2
    }
    list(opt = o, rs = r)
  }
  grad_of <- function(o) max(abs(tryCatch(obj$gr(o$par), error = function(e) Inf)))
  pl <- polish(opt)
  ## Still far from a stationary point after the restarts -- a path that ran
  ## into a region it could not leave -- so the two other starts get the same
  ## treatment, and the best objective whose gradient is finite is kept
  if (!is.finite(grad_of(pl$opt)) || grad_of(pl$opt) > 1e-2) {
    vp <- names(obj$par) %in% c("theta", "lchol_ar", "logdisp")
    for (shift in c(-1, 1)) {
      st <- obj$par; st[vp] <- st[vp] + shift
      o <- nl(st)
      if (inherits(o, "error")) next
      alt <- polish(o)
      if (is.finite(grad_of(alt$opt)) && alt$opt$objective < pl$opt$objective - 1e-8)
        pl <- alt
    }
    invisible(tryCatch(obj$fn(pl$opt$par), error = function(e) NULL))
  }
  }
  opt <- pl$opt; rs <- pl$rs
  obj_before_floor <- opt$objective
  ## a correlation taken towards +/-1 past where the Laplace arithmetic holds
  ## is brought back to the floor (see ilm_logsd_floor)
  fpos <- ilm_floor_pos(re, ty, toff, C, names(obj$par), ar)
  ## A random walk's covariance is per unit of time, and what the floor
  ## protects is the precision of a STEP, so the walk's floor sits where a
  ## typical step's log SD reaches it: the same place for days or seconds.
  ffl <- rep(ilm_logsd_floor, length(fpos))
  if (identical(ar$type, "rw1"))
    ffl[names(obj$par)[fpos] == "lchol_ar"] <-
      ilm_logsd_floor - 0.5 * log(stats::median(ar$gap))
  ## not when every start broke down: there is no optimum to correct, and a
  ## refit would replace the record of the breakdown
  if (!all_broke) {
    opt <- ilm_floor_refit(obj, opt, fpos, ffl, ctl)
    ## and an AR(1) correlation near its edge or past it (see ilm_rho_floor); CAR(1)'s
    ## parameter is log(range), whose arithmetic holds far beyond any range
    if (identical(ar$type, "ar1"))
      opt <- ilm_rho_refit(obj, opt, which(names(obj$par) == "rho_raw"), fpos, ffl, ctl)
  }
  ## a floor refit moves the optimum, and the restarts' record is of the one before
  if (!identical(opt$objective, obj_before_floor)) rs$same <- NA
  invisible(tryCatch(obj$fn(opt$par), error = function(e) NULL))

  ## the fitted covariance structures, which depend on the estimates alone
  pn <- names(obj$par)
  structs <- function(pe) {
    thv <- pe[pn == "theta"]
    Lams <- vector("list", K); names(Lams) <- names(re)
    Sig <- lapply(seq_len(K), function(k) {
      th <- thv[(toff[k] + 1L):toff[k + 1L]][1:npc[k]]
      if (ty[k] == "rr") { L <- ilm_mkLam_num(th, C, rk[k]); Lams[[k]] <<- L; L %*% t(L) }
      else { L <- if (ty[k] == "diag") ilm_mkD_num(th, C) else ilm_mkL_num(th, C); L %*% t(L) }
    })
    names(Sig) <- names(re)
    Sigd <- list()
    for (k in seq_len(K)) if (dk[k] > 1L) {
      th <- thv[(toff[k] + 1L):toff[k + 1L]][(npc[k] + 1L):(npc[k] + ilm_npar_d(dk[k], dcor[k]))]
      Ld <- ilm_mkLd_num(th, dk[k], dcor[k]); Sigd[[names(re)[k]]] <- Ld %*% t(Ld)
    }
    if (!is.null(ar)) { La <- ilm_mkL_num(pe[pn == "lchol_ar"], C); Sig[["ar"]] <- La %*% t(La) }
    list(Sig = Sig, Sigd = Sigd, Lams = Lams)
  }
  s <- structs(opt$par)
  ## the response's spread, for a gaussian SD's line; finite values only, so a
  ## censored row's open bound does not count
  ysd <- if (identical(fam$name, "gaussian")) {
    yy <- as.numeric(y); stats::sd(yy[is.finite(yy)])
  } else NA_real_
  cb <- ilm_cov_blocks(re, s$Sig, s$Sigd, ty, rk, dk, toff, ar, opt$par, pn,
                       fam, ysd)

  ## AT A BOUNDARY the optimiser chases a log standard deviation towards minus
  ## infinity along a ridge the likelihood is flat on, and nlminb stops with
  ## "false" or "singular convergence" however well everything else is
  ## determined. On the messy-data regime with a true SD of 0.05 that was 29
  ## fits in 400, whose intervals covered at 0.957 all the same. lme4 avoids
  ## it by constraining a variance at zero; the equivalent here is to hold
  ## the boundary term where it got to -- equal lower and upper bounds, so the
  ## parameter vector keeps its shape -- and let the rest finish converging.
  ## The likelihood is flat in the held direction, so nothing of substance
  ## moves, and nothing is kept unless the objective is at least as good.
  if (opt$convergence != 0L && length(cb$flagged)) {
    d <- unlist(cb$blocks[cb$flagged], use.names = FALSE)
    if (length(d) && !any(cb$keep %in% d)) {
      lo <- rep(-Inf, length(opt$par)); up <- rep(Inf, length(opt$par))
      lo[fpos] <- pmin(ffl, opt$par[fpos])
      lo[d] <- up[d] <- opt$par[d]
      o2 <- tryCatch(nlminb(opt$par, obj$fn, obj$gr, lower = lo, upper = up,
                            control = ctl), error = function(e) NULL)
      if (!is.null(o2) && is.finite(o2$objective) &&
          o2$objective <= opt$objective + 1e-8) {
        o2$message <- paste0(o2$message, "; the covariance of ",
                             paste(cb$flagged, collapse = ", "),
                             " held at its boundary estimate")
        opt <- o2
        s <- structs(opt$par)
        cb <- ilm_cov_blocks(re, s$Sig, s$Sigd, ty, rk, dk, toff, ar,
                             opt$par, pn, fam, ysd)
      }
      ## the tape last evaluated wherever nlminb stopped; put it at the optimum
      invisible(tryCatch(obj$fn(opt$par), error = function(e) NULL))
    }
  }
  ## a dispersion at its limit can leave the rest a short step from finished
  o3 <- ilm_disp_polish(obj, opt, pn, cb,
                        side = if (is.null(fam$disp_limit)) 1L else fam$disp_limit)
  if (!is.null(o3)) {
    opt <- o3
    s <- structs(opt$par)
    cb <- ilm_cov_blocks(re, s$Sig, s$Sigd, ty, rk, dk, toff, ar, opt$par, pn,
                         fam, ysd)
  }
  Sig <- s$Sig; Sigd <- s$Sigd; Lams <- s$Lams
  pe <- opt$par; thv <- pe[pn == "theta"]
  ## the penalty's value at the estimate, which the reported likelihood adds
  ## back: logLik() is the likelihood of the data at the penalised estimate,
  ## not the penalised objective the optimiser minimised
  re_penalty <- 0
  if (identical(boundary, "avoid"))
    for (k in which(dl$pen_k)) {
      re_penalty <- re_penalty + 0.5 * dk[k] *
        as.numeric(determinant(Sig[[k]], logarithm = TRUE)$modulus)
      if (dk[k] > 1L)
        re_penalty <- re_penalty + 0.5 * C *
          as.numeric(determinant(Sigd[[names(re)[k]]], logarithm = TRUE)$modulus)
    }

  ## joint = TRUE also returns the joint precision over (fixed, random), which
  ## is what lets predict() propagate uncertainty in the PENALISED SMOOTH
  ## coefficients instead of holding them at their conditional modes.
  ## Under REML it is not optional: beta now lives in the random block, so the
  ## only route to its covariance is through the joint precision.
  sdr <- suppressWarnings(sdreport(obj, par.fixed = opt$par,
                                   getJointPrecision = joint || reml))

  ## When the Hessian says no: recompute it more accurately, and hold a term
  ## that sits at its boundary rather than lose the fixed effects along with
  ## it (see ilm_hess_recover()). This has to come before the REML block
  ## below, which reads the joint precision out of sdr.
  cb <- ilm_disp_flat(obj, opt$par, pn, cb,
                      side = if (is.null(fam$disp_limit)) 1L else fam$disp_limit)
  cb <- ilm_re_flat(obj, opt$par, cb)
  hess <- ilm_hess_recover(obj, opt, sdr, cb, joint || reml)
  sdr <- hess$sdr

  ## Under REML beta is in the random block, so pull it and its covariance out
  ## of the joint precision. Nothing is reshaped yet: the checks below and the
  ## covariance derivations all run against obj, which still expects the native
  ## REML parameter vector.
  obj_ml <- NULL; reml_beta <- NULL; reml_Vb <- NULL
  if (reml) {
    jp <- sdr$jointPrecision
    rn <- rownames(jp)
    ibx <- which(rn == "beta")
    iux <- setdiff(which(rn %in% unique(rnd)), ibx)
    ## marginal covariance of beta: Schur-complement the other random effects
    ## out of the joint precision
    Hbb <- as.matrix(jp[ibx, ibx, drop = FALSE])
    reml_Vb <- if (length(iux))
      ilm_schur_vb(Hbb, as.matrix(jp[ibx, iux, drop = FALSE]),
                   as.matrix(jp[iux, iux, drop = FALSE]))
    else ilm_schur_vb(Hbb)
    srr <- summary(sdr, "random")
    reml_beta <- srr[rownames(srr) == "beta", 1]
    ## An ML-SHAPED objective, built once and never optimised. V_beta(theta) is
    ## a function of theta and the data and does not care how theta was
    ## estimated, so evaluating this at the REML estimates gives exactly the
    ## derivatives ilm_denom_df() needs. Costs one extra tape, about 20 ms.
    obj_ml <- MakeADFun(f, pars, random = if (length(rnd)) rnd else NULL,
                        map = map, silent = TRUE)
  }
  sec <- proc.time()[3] - t0

  post <- ilm_postcheck(opt, obj, sdr, C, !is.null(ar), pre, Sig, Sigd, re_struct,
                        gap = if (identical(ar$type, "car1")) ar$gap else NULL,
                    kinds = as.list(vapply(re, `[[`, "", "kind")), pnames = pnames,
                    hess = hess, boundary = cb$flagged,
                    avoided = identical(boundary, "avoid"),
                    ar_type = ar$type,
                    disp = if ("dispersion" %in% cb$flagged)
                      list(family = fam$name,
                           value = exp(opt$par[pn == "logdisp"]), ysd = ysd),
                    fam_name = fam$name, ysd = ysd, restarts = rs,
                    Vb = if (reml) reml_Vb else NULL)
  if (verbose) ilm_print_checks(post, "post-fit convergence checks")
  st <- c(pre$status, post$status)
  if (verbose) {
    cat("\nstructure: ", paste(sprintf("%s = %s%s (%d par, %d latent)", names(re),
        vapply(re_struct, ilm_str_label, ""),
        ifelse(dk > 1L, sprintf(" x %dd", dk), ""), tl, bl), collapse = " | "), "\n", sep = "")
    if (any(st == "FAIL"))
      cat(">> MODEL FIT UNRELIABLE:", sum(st == "FAIL"), "check(s) failed. See the 'why' lines above.\n")
    else if (any(st == "BOUNDARY"))
      cat(">> fixed effects usable. ",
          {
            at <- setdiff(union(hess$held, cb$flagged),
                          c(names(re)[vapply(re, `[[`, "", "kind") == "basis"],
                            "dispersion"))
            if (length(at))
              paste0("The covariance of ", paste(at, collapse = ", "),
                     " sits at a boundary, so that estimate should not be ",
                     "interpreted. ")
            else ""
          },
          if ("dispersion" %in% cb$flagged)
            paste0(ilm_disp_limit_words(fam$name)$Short, ". ")
          else "",
          "See the BOUNDARY lines above.\n", sep = "")
    else if (any(st == "WARN")) cat(">> fit completed with", sum(st == "WARN"), "warning(s).\n")
    else cat(">> all checks passed.\n")
    if (any(st %in% c("FAIL", "WARN", "BOUNDARY")))
      cat(">> ilm_remedies(fit) writes out a remedy for each, as the change to make.\n")
  }
  ## A gaussian model with nothing integrated out is an ordinary linear model,
  ## where exact t inference is available and strictly better than the
  ## large-sample normal approximation the Laplace machinery would otherwise
  ## give.  Recorded here; vcov(), ilm_coef_table() and ilm_anova() act on it.
  ## Exact t and F inference rests on the response being a gaussian linear
  ## model, where the residual sum of squares is chi-square and independent of
  ## the coefficients. A censored fit is not that model: its likelihood mixes
  ## densities with tail probabilities, the sampling distribution is only
  ## asymptotically normal, and the N/(N-p) correction below is derived for
  ## ordinary least squares and does not apply. Fall back to Wald, which is
  ## what survreg() and every other censored fitter reports.
  ## A dispersion model rules out exact inference for the same reason censoring
  ## does. Exact t and F rest on a constant variance, where the residual sum of
  ## squares is chi-square and independent of the coefficients. With the
  ## variance itself estimated from the data as a function of covariates, that
  ## independence goes and the t distribution is an approximation. gls()
  ## reports t here by convention; this package reserves t for the case where
  ## it is exact.
  exact_df <- fam$name == "gaussian" && sum(bl) == 0L && is.null(ar) &&
    (is.null(cens) || !any(cens != 0L)) && !has_dm

  ## ---- put a REML fit back into the shape the rest of the package expects --
  ## Everything downstream reads opt$par and sdr$cov.fixed and assumes beta sits
  ## at the front of both. Rebuilding that layout once, here, is far safer than
  ## teaching thirty-odd call sites about two parameter orderings -- but it has
  ## to happen AFTER the checks and the covariance derivations above, which run
  ## against obj and need the native REML vector. Reshaping earlier silently
  ## recycles a short logical index over a long vector and corrupts every
  ## variance component.
  if (reml) {
    nb <- length(reml_beta); nt <- length(opt$par)
    opt$par <- c(reml_beta, opt$par)
    ## TYPE labels, as MakeADFun produces them -- not pnames. Downstream code
    ## selects on `names(opt$par) == "theta"`, and coef() renames with pnames.
    names(opt$par) <- c(rep("beta", nb), names(obj$par))
    Vfull <- matrix(0, nb + nt, nb + nt)
    Vfull[seq_len(nb), seq_len(nb)] <- reml_Vb
    Vfull[nb + seq_len(nt), nb + seq_len(nt)] <- sdr$cov.fixed
    ## the off-diagonal stays zero on purpose: under REML the fixed effects and
    ## the variance components are independent, which is exactly what
    ## restricting the likelihood to contrasts orthogonal to X buys
    sdr$cov.fixed <- Vfull
  }
  ## The fixed effects, from where they actually are. `pe` is the native
  ## parameter vector, which under REML does not hold beta -- it sits in the
  ## random block and was pulled out above -- so `pe[pn == "beta"]` was empty
  ## and matrix() filled the stored beta with NA. predict() reads it, and every
  ## REML fit predicted NA: ilm_ame(), ilm_scenario() and the effects in
  ## ilm_interpret() with it, including every ilm_dag_model(), which fits by
  ## REML.
  ## ---- back to the user's columns (ilm_rescale.R) ---------------------------
  ## eta is the same in both coordinates, so only the coefficient blocks move,
  ## by an exact linear map; the random effects, the variance parameters and
  ## every reported quantity built from them are untouched. A tape on the
  ## user's columns replaces the fitting one, so that everything downstream
  ## evaluates the objective at the parameters it is handed.
  if (rescaled) {
    maps <- list()
    if (isTRUE(sc_x$any))  maps$beta  <- ilm_scale_map(sc_x)
    if (isTRUE(sc_zi$any)) maps$gzi   <- ilm_scale_map(sc_zi)
    if (isTRUE(sc_d$any))  maps$gamma <- ilm_scale_map(sc_d)
    ## Each map touches only the rows and columns of the coefficient blocks.
    ## A covariance with a term held at its boundary carries NA in that
    ## term's rows, and a whole-matrix product spreads it everywhere (0 * NA
    ## is NA): the variance components' covariance came back all NA, and
    ## Satterthwaite fell back to z.
    blk <- function(nms) which(nms %in% names(maps))
    mapv <- function(v) {
      if (is.null(v) || !length(v)) return(v)
      I <- blk(names(v)); if (!length(I)) return(v)
      M <- ilm_param_map(names(v), maps)
      v[I] <- drop(M$A[I, I, drop = FALSE] %*% v[I]); v
    }
    mapV <- function(V, nms) {
      if (is.null(V)) return(V)
      I <- blk(nms); if (!length(I)) return(V)
      A <- ilm_param_map(nms, maps)$A[I, I, drop = FALSE]
      out <- as.matrix(V)
      out[I, ] <- A %*% out[I, , drop = FALSE]
      out[, I] <- out[, I, drop = FALSE] %*% t(A)
      dimnames(out) <- dimnames(V); out
    }
    mapP <- function(P, nms) {
      if (is.null(P)) return(P)
      I <- blk(nms); if (!length(I)) return(P)
      B <- ilm_param_map(nms, maps)$Ainv[I, I, drop = FALSE]
      sp <- inherits(P, "sparseMatrix")
      out <- as.matrix(P)
      out[I, ] <- t(B) %*% out[I, , drop = FALSE]
      out[, I] <- out[, I, drop = FALSE] %*% B
      dimnames(out) <- dimnames(P)
      if (!sp) return(out)
      ## back to a general sparse matrix, without the methods package
      nz <- which(out != 0, arr.ind = TRUE)
      Matrix::sparseMatrix(i = nz[, 1], j = nz[, 2], x = out[nz], dims = dim(out),
                           dimnames = dimnames(out))
    }
    ## put the fitting tape at its optimum, and read its parameter list there
    invisible(tryCatch(obj$fn(if (reml) opt$par[names(opt$par) != "beta"] else opt$par),
                       error = function(e) NULL))
    pl <- obj$env$parList()
    opt$par <- mapv(opt$par)
    sdr$cov.fixed <- mapV(sdr$cov.fixed, names(opt$par))
    if (!is.null(sdr$par.fixed)) sdr$par.fixed <- mapv(sdr$par.fixed)
    if (!is.null(sdr$par.random)) sdr$par.random <- mapv(sdr$par.random)
    if (!is.null(sdr$jointPrecision))
      sdr$jointPrecision <- mapP(sdr$jointPrecision, rownames(sdr$jointPrecision))
    if (!is.null(hess$H)) {
      hess$H <- mapP(hess$H, pn)
      if (!is.null(hess$dirs)) {
        I <- blk(pn)
        if (length(I)) hess$dirs[I, ] <- ilm_param_map(pn, maps)$A[I, I, drop = FALSE] %*%
          hess$dirs[I, , drop = FALSE]
      }
    }
    pe <- mapv(stats::setNames(pe, pn))
    if (reml && !is.null(reml_beta) && !is.null(maps$beta)) {
      Ab <- maps$beta
      reml_beta <- as.vector(Ab %*% matrix(reml_beta, p, C))
      ## the change of variable scaled the restricted likelihood by |det A|
      opt$objective <- opt$objective + C * sum(log(sc_x$s))
    }
    ## the user's columns, and a tape on them at the same optimum
    for (b in names(maps)) if (!is.null(pl[[b]])) {
      v <- pl[[b]]
      pl[[b]] <- if (is.matrix(v)) maps[[b]] %*% v else as.vector(maps[[b]] %*% v)
    }
    X <- X_user; Zzi <- Zzi_user; Zd <- Zd_user
    dl$X <- X_user
    if (!is.null(Zzi_user)) dl$Zzi <- Zzi_user
    if (!is.null(Zd_user)) dl$Zdisp <- Zd_user
    obj <- MakeADFun(f, pl, random = if (length(rnd_fit)) rnd_fit else NULL,
                     map = map, silent = TRUE)
    invisible(tryCatch(obj$fn(obj$par), error = function(e) NULL))
    if (!is.null(obj_ml))
      obj_ml <- MakeADFun(f, pl, random = if (length(rnd)) rnd else NULL,
                          map = map, silent = TRUE)
  }
  beta_hat <- matrix(if (reml) reml_beta else pe[pn == "beta"], p, C)
  structure(list(obj = obj, opt = opt, sdr = sdr, checks = rbind(pre, post),
                 ## how many of those rows were checks of the DESIGN, made
                 ## before fitting: the same for every study of this design,
                 ## so a power simulation reports them rather than counting
                 ## each replicate that repeats them as a failed fit
                 n_precheck = nrow(pre),
                 ## how a boundary was treated, and the penalty's value at the
                 ## estimate when it was avoided (zero otherwise)
                 boundary = boundary, re_penalty = re_penalty,
                 ## the ML-shaped twin, present only under REML, used by
                 ## ilm_denom_df() to differentiate V_beta(theta)
                 obj_ml = obj_ml, reml = reml, reml_exact = reml_exact,
                 ## the column scales the fit ran on (ilm_rescale.R), for the
                 ## checks that read a coefficient's size in standard units
                 rescale = if (rescaled) list(x = sc_x, zi = sc_zi, d = sc_d,
                                              mode = rs_mode) else NULL,
                 ## how the standard errors were obtained: "tmb" (the first
                 ## Hessian was fine), "recomputed" (a more accurate one was),
                 ## "boundary" (the directions in which the covariance of the
                 ## terms in hessian_held cannot be resolved -- hessian_flat
                 ## of them -- are held at the estimate) or "none"; see
                 ## ilm_hess_recover()
                 hessian_how = hess$how, hessian_held = hess$held,
                 ## the fixed-parameter Hessian the covariance came from when
                 ## it was not TMB's own, and the directions a boundary held,
                 ## so the joint precision can be formed again and a draw
                 ## can hold what the standard errors held
                 hessian_fixed = hess$H, hessian_dirs = hess$dirs,
                 hessian_flat = hess$flat,
                 ## terms whose covariance sits at the edge of its range,
                 ## held or not; see ilm_cov_blocks()
                 boundary_terms = cb$flagged,
                 exact_df = exact_df, resid_df = if (exact_df) N - p else NA_integer_,
                 Sigma = Sig, Sigma_d = Sigd, re_struct = re_struct, sec = sec,
                 censor = censor, n_censored = if (is.null(cens)) 0L else sum(cens != 0L),
                 J = J, C = C, n_latent = sum(bl), n_covpar = sum(tl),
                 ## how many scalars TMB actually integrated out. logLik() needs
                 ## it to put back the (q/2)log(2*pi) the hand-written gaussian
                 ## priors below leave out of the joint density.
                 ## under REML beta is in the random block too, and it is not
                 ## one of the latent values logLik() is correcting for
                 n_integrated = length(obj$env$random) - if (reml) p * C else 0L,
                 ## index bookkeeping kept so set_coef() can rebuild every
                 ## derived quantity from a perturbed parameter vector
                 npc = as.integer(npc), npd = as.integer(npd), toff = toff,
                 ty = as.character(ty), rk = as.integer(rk), dcor = as.logical(dcor),
                 b_idx = dl$b_idx, nlk = as.integer(nlk), dk = as.integer(dk),
                 wk = as.integer(wk), re = re, X = X, y = y, ar = ar, Lambda = Lams,
                 weights = if (all(weights == 1)) NULL else weights,
                 offset = offset,
                 pnames = pnames, ylevels = ylevels, family = fam,
                 ## For an exact model the residual SD is reported on the
                 ## unbiased (n - p) scale, so it agrees with lm() and with
                 ## the rescaled standard errors.  Elsewhere it is the
                 ## maximum likelihood estimate.
                 dispersion = if (fam$n_disp > 0L && !has_dm) {
                   d <- exp(pe[pn == "logdisp"])
                   if (exact_df) d <- d * sqrt(N / (N - p))
                   stats::setNames(d, fam$disp_names)
                 } else if (has_dm) {
                   ## the dispersion is no longer one number; report the value
                   ## at the median row so anything expecting a scalar gets a
                   ## representative one, and carry the model beside it
                   stats::setNames(
                     stats::median(ilm_disp_rows(
                       Zd, unname(pe[pn == "gamma"]),
                       if (isTRUE(disp_mu)) unname(pe[pn == "mu_pow"]) else NA_real_,
                       fam, X, beta_hat, offset)),
                     fam$disp_names[1])
                 } else NULL,
                 disp_formula = if (has_dm) attr(Zd, "formula") else NULL,
                 disp_gamma = if (has_dm) unname(pe[pn == "gamma"]) else NULL,
                 disp_mu_pow = if (has_dm && isTRUE(disp_mu))
                   unname(pe[pn == "mu_pow"]) else NA_real_,
                 disp_coef = if (has_dm)
                   stats::setNames(pe[pn %in% c("gamma", "mu_pow")],
                                   pnames[substr(pnames, 1L, 5L) == "disp:"])
                   else NULL,
                 Zd = Zd, disp_mu = isTRUE(disp_mu), rp = rp,
                 ordinal = has_ord,
                 zeta = if (has_ord) {
                   zr <- unname(pe[pn == "zeta_raw"])
                   stats::setNames(zr[1] + c(0, cumsum(exp(zr[-1]))),
                                   ilm_ord_cut_names(ylevels, J))
                 } else NULL,
                 zeta_se = if (has_ord) {
                   ## the thresholds are a transform of the fitted parameters,
                   ## so their standard errors come from ADREPORT rather than
                   ## from the parameter covariance directly
                   sv <- summary(sdr, "report")
                   sv <- sv[rownames(sv) == "zt", , drop = FALSE]
                   stats::setNames(unname(sv[, 2]), ilm_ord_cut_names(ylevels, J))
                 } else NULL,
                 Zzi = Zzi, zi_type = if (has_zi) zi_type else NULL,
                 zi_formula = if (has_zi) attr(Zzi, "formula") else NULL,
                 zi_gamma = if (has_zi)
                   stats::setNames(unname(pe[pn == "gzi"]), colnames(Zzi))
                   else NULL,
                 zi_se = if (has_zi) {
                   ss <- sqrt(pmax(diag(as.matrix(sdr$cov.fixed)), 0))
                   stats::setNames(unname(ss[pn == "gzi"]), colnames(Zzi))
                 } else NULL,
                 jointPrecision = if (joint) sdr$jointPrecision else NULL,
                 beta = beta_hat,
                 ## rho is the correlation ONE TIME UNIT apart under both
                 ## structures, so the two are directly comparable. For CAR(1)
                 ## the fitted parameter is log(range), and rho = exp(-1/range).
                 ## a random walk has no correlation: Sigma$ar is its variance
                 ## per unit of time
                 rho = unname(if (is.null(ar) || identical(ar$type, "rw1")) NA_real_
                       else if (identical(ar$type, "car1"))
                         exp(-1 / exp(pe[pn == "rho_raw"]))
                       else tanh(pe[pn == "rho_raw"])),
                 ar_range = unname(if (!is.null(ar) && identical(ar$type, "car1"))
                   exp(pe[pn == "rho_raw"]) else NA_real_),
                 ok = !any(st == "FAIL")), class = "ilm_model")
}

## ---- the dispersion model --------------------------------------------------

## Per-row dispersion implied by a fitted dispersion model. Needed in two
## places that cannot share code -- inside the likelihood, where everything is
## an AD type, and afterwards on plain numbers -- so this is the plain-number
## one.
#' @keywords internal
#' @noRd
ilm_disp_rows <- function(Zd, gamma, mu_pow, fam, X, beta, offset = NULL) {
  ls <- rep(0, nrow(X))
  if (!is.null(Zd) && ncol(Zd) > 0L && length(gamma) == ncol(Zd))
    ls <- ls + as.vector(Zd %*% gamma)
  if (is.finite(mu_pow)) {
    mu <- fam$linkinv(as.vector(X %*% beta[, 1]) +
                        if (is.null(offset)) 0 else offset)
    ls <- ls + mu_pow * log(abs(mu) + 1e-8)
  }
  exp(ls)
}

## ---- refitting a fitted model ----------------------------------------------

## Every internal refit -- the likelihood-ratio tests, the parametric
## bootstrap, every simulation envelope -- has to rebuild the SAME model with a
## different response or a reduced design. Each new structural argument is
## another thing those sites can forget, and forgetting one is silent: the
## family default gave multinomial fits to gaussian data once, and omitting the
## censoring made a reduced likelihood that ignored it, which put the
## likelihood-ratio test's rejection rate at 100% under the null.
##
## So there is one place that knows what "the same model" means.
#' @keywords internal
#' @noRd
ilm_refit_like <- function(object, X = NULL, y = NULL, keep = NULL,
                           restarts = 1L, verbose = FALSE) {
  if (is.null(X)) X <- object$X
  if (is.null(y)) y <- object$y
  rp <- object$rp
  if (!is.null(rp) && !is.null(keep)) {
    ## the derivative design has one column per column of X, so it is subset
    ## the same way; the spline columns are always kept, because their
    ## term map is NA, and they move to wherever they now sit
    rp$D <- rp$D[, keep, drop = FALSE]
    rp$cols <- match(object$rp$cols, which(keep))
    if (anyNA(rp$cols))
      stop("internal: a baseline spline column was dropped from a refit",
           call. = FALSE)
  }
  ## A flexible baseline's columns are a spline in log(TIME) -- functions of
  ## the response, not of the covariates -- so a refit to a different
  ## response needs them rebuilt from it, at the same knots. Kept as they
  ## were, every refit to simulated times scored the baseline at the observed
  ## ones: the parametric bootstrap, the envelopes and the consistency check
  ## all refitted a model whose baseline did not belong to its data.
  if (!is.null(rp) && !identical(y, object$y)) {
    lt <- log(as.numeric(y))
    X[, rp$cols] <- ilm_rcs(lt, rp$knots)
    rp$D[, rp$cols] <- ilm_rcs(lt, rp$knots, deriv = TRUE)
  }
  Zd <- object$Zd
  ## `reml` too: a refit of a REML fit by maximum likelihood is a different
  ## estimator of the same model, so a Type III recode or a consistency check
  ## built on one quietly reported ML's variance components for a REML fit
  ilm_fit(X, y, object$J, ilm_re_list_of(object), object$re_struct, object$ar,
          ylevels = object$ylevels, weights = object$weights,
          family = object$family, verbose = verbose, restarts = restarts,
          censor = object$censor, Zd = Zd, disp_mu = isTRUE(object$disp_mu),
          rp = rp, Zzi = object$Zzi,
          zi_type = if (is.null(object$zi_type)) "inflated" else object$zi_type,
          reml = isTRUE(object$reml),
          boundary = if (is.null(object$boundary)) "hold" else object$boundary,
          offset = object$offset)
}

## Everything ilm_refit_like() reads, as plain R objects and nothing else --
## fit$obj holds external pointers into TMB and cannot travel to a parallel
## worker. Both parallel refit paths used to list these fields themselves,
## and both lists went out of date the same way: first without the censoring,
## later without the zero part. A zero-inflated model refitted without it is
## a different model, and the likelihood-ratio test between the two put a
## predictor with no effect at chi-square 68.8 where the right answer was
## 0.02. So the stub is built here, next to the one function that reads it.
#' @keywords internal
#' @noRd
ilm_refit_stub <- function(object)
  list(X = object$X, y = object$y, J = object$J, C = object$C,
       assign = object$assign, term_labels = object$term_labels,
       re = object$re, re_struct = object$re_struct, ar = object$ar,
       ylevels = object$ylevels, family = object$family,
       weights = object$weights, censor = object$censor, Zd = object$Zd,
       disp_mu = isTRUE(object$disp_mu), rp = object$rp, Zzi = object$Zzi,
       zi_type = object$zi_type, reml = isTRUE(object$reml),
       boundary = if (is.null(object$boundary)) "hold" else object$boundary,
       offset = object$offset)

#' Fitted dispersion, one value per observation
#'
#' The dispersion a model implies for each row. A constant repeated when the
#' model has a single dispersion parameter, and the fitted dispersion model
#' when it has one.
#'
#' Every piece of machinery that needs a standard deviation -- the residuals,
#' the simulators, the survival curves -- asks for it here rather than reading
#' `object$dispersion`, which is one number and stops being the whole story as
#' soon as a dispersion formula is in play.
#'
#' @param object A fitted `"ilm_model"` object.
#' @return A numeric vector with one entry per observation, or `NULL` when the
#'   family has no dispersion parameter.
#' @keywords internal
#' @noRd
ilm_disp_vec <- function(object) {
  if (is.null(object$dispersion)) return(NULL)
  if (is.null(object$Zd) && !isTRUE(object$disp_mu))
    return(rep(unname(object$dispersion[[1]]), nrow(object$X)))
  ilm_disp_rows(object$Zd, object$disp_gamma,
                if (is.null(object$disp_mu_pow)) NA_real_ else object$disp_mu_pow,
                object$family, object$X, object$beta, object$offset)
}
