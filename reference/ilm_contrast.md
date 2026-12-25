# Compare estimated marginal means

Differences between the means from
[`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md),
with intervals and a multiplicity adjustment.

## Usage

``` r
ilm_contrast(object, ...)

# Default S3 method
ilm_contrast(object, ...)

# S3 method for class 'ilm_emm'
ilm_contrast(
  object,
  method = c("pairwise", "trt.vs.ctrl", "poly"),
  ref = NULL,
  adjust = c("max_t", "bonferroni", "holm", "BH", "none"),
  level = 0.95,
  nsim = 20000L,
  seed = 1L,
  poly_max = Inf,
  trend_scale = c("orthonormal", "per_step"),
  ...
)
```

## Arguments

- object:

  An
  [`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md)
  result.

- ...:

  Arguments for methods. `ilm_contrast()` is a generic, so a package
  whose own objects hold estimates with a joint covariance can give them
  a method.

- method:

  `"pairwise"`, `"trt.vs.ctrl"` or `"poly"`. The last assumes the levels
  are ordered and equally spaced.

- ref:

  Reference level for `"trt.vs.ctrl"`.

- adjust:

  `"max_t"`, `"bonferroni"`, `"holm"`, `"BH"` or `"none"`.

- level:

  Confidence level for the family.

- nsim:

  Draws used to find the studentized-maximum critical value.

- seed:

  Random seed for that simulation.

- poly_max:

  For `method = "poly"`: the highest trend order to estimate, `Inf` (the
  default: all k - 1 trends of k levels) or a whole number of 1 or more.
  The print says when higher orders were left out.

- trend_scale:

  For `method = "poly"`: `"orthonormal"` (the default, the columns of
  [`stats::contr.poly()`](https://rdrr.io/r/stats/contrast.html)) or
  `"per_step"`. With `"per_step"` the linear trend is the change per
  step between equally spaced levels, the slope of the means on 1, 2,
  ..., k, so that two levels give the difference of the two means and
  three give half the difference of the ends. Trends of higher order
  stay orthonormal: they have no natural unit. Either way the levels are
  taken as equally spaced.

## Value

A data frame with `contrast`, `estimate`, `se`, `df`, `lower`, `upper`,
`p_value`, `p_adj` and `adjust`. The `df` are those of the method the
means or slopes were tested with: the contrasts of an
[`ilm_trends()`](https://huttoncp.github.io/illume/reference/ilm_trends.md)
result tested on Satterthwaite's or Kenward-Roger's df get their own df
by the same method; means from
[`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md)
give the exact residual df where nothing was integrated out and `Inf` (a
z test) otherwise. Under `"max_t"` the joint reference is a multivariate
t on the smallest of the contrasts' df, which keeps the joint coverage
for every row.

## The adjustment

Comparing every pair of five groups is ten tests, and ten intervals each
nominally 95% do not jointly cover at 95%. The default is the
single-step studentized maximum: the contrasts' joint covariance is
known exactly here, `C L V L' C'`, so the reference distribution is
simulated from it directly rather than bootstrapped. This is the same
construction
[`illumex::ilm_boot_diff()`](https://huttoncp.github.io/illumex/reference/ilm_boot_diff.html)
uses on raw data, where it reproduced
[`TukeyHSD()`](https://rdrr.io/r/stats/TukeyHSD.html) to 0.006 on the
design Tukey is exact for.

`"bonferroni"` is the conservative fallback and `"none"` is there for
comparisons chosen in advance. With a single contrast there is nothing
to adjust and the column reads `"none"` whatever was asked.

`"holm"` and `"BH"` (Benjamini and Hochberg's false discovery rate)
adjust the p-values by
[`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) within the
call. Neither has a joint interval of its own, so the intervals are
labelled: under `"holm"` they are Bonferroni's, so that an interval that
excludes 0 is always a comparison Holm's method also finds significant,
and under `"BH"` they are unadjusted. The print says which.

## See also

[`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md),
[`illumex::ilm_boot_diff()`](https://huttoncp.github.io/illumex/reference/ilm_boot_diff.html)
for the same comparison made without a model.

## Examples

``` r
set.seed(1); n <- 200
d <- data.frame(g = factor(sample(c("a", "b", "c"), n, TRUE)), x = rnorm(n))
d$y <- 1 + 0.5 * (d$g == "b") + 0.2 * d$x + rnorm(n)
fit <- ilm_model(y ~ g + x, data = d, family = "gaussian", verbose = FALSE)
ilm_contrast(ilm_emmeans(fit, "g"))
#> <ilm_contrast> 3 comparison(s), adjust = max_t 
#>   t tests on residual df
#> 
#>  contrast  estimate     se  df   lower  upper  p_adj
#>     b - a  0.009823 0.1764 196 -0.4069 0.4265 0.9984
#>     c - a -0.226155 0.1780 196 -0.6467 0.1943 0.4142
#>     c - b -0.235978 0.1768 196 -0.6538 0.1818 0.3800
#> 
#>   Intervals hold jointly at 95% across all 3 comparisons.
```
