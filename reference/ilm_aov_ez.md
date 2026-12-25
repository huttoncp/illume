# Factorial and repeated-measures ANOVA

Specify the design by naming columns – the participant, the outcome,
which factors vary between participants and which vary within them –
rather than by writing a formula with an error term in it. Reports F on
a denominator degrees of freedom, mean squared error, generalized eta
squared, and a sphericity correction where one is needed.

## Usage

``` r
ilm_aov_ez(
  id,
  dv,
  data,
  between = NULL,
  within = NULL,
  covariate = NULL,
  observed = NULL,
  engine = c("aov", "mixed"),
  reml = TRUE,
  fun_aggregate = NULL,
  posthoc = "auto",
  alpha = 0.05,
  correction = c("auto", "GG", "HF", "none"),
  max_x_order = Inf,
  poly_max = 2,
  ordinal_contrasts = c("poly", "pairs"),
  ws_error = c("contrast", "pooled"),
  adjust = c("default", "holm", "bonferroni", "BH", "none"),
  verbose = TRUE
)

# S3 method for class 'ilm_aov_ez'
print(x, digits = 3, sets = c("default", "all"), ...)

# S3 method for class 'ilm_aov_ez'
summary(object, digits = 3, sets = c("default", "all"), ...)
```

## Arguments

- id:

  Column identifying the participant.

- dv:

  Column holding the numeric outcome.

- data:

  A long data frame: one row per participant per occasion.

- between:

  Factors that vary BETWEEN participants, as a character vector.

- within:

  Factors that vary WITHIN participants.

- covariate:

  Numeric covariates. Must be constant within participant.

- observed:

  Variables measured rather than manipulated, affecting the `ges`
  denominator. Covariates are included automatically.

- engine:

  `"aov"` (the default) computes the omnibus table classically and fits
  a mixed model alongside. `"mixed"` makes the mixed model the primary
  analysis, translating this specification into the corresponding
  [`ilm_model()`](https://huttoncp.github.io/illume/reference/ilm_model.md)
  formula.

- reml:

  Passed to
  [`ilm_model()`](https://huttoncp.github.io/illume/reference/ilm_model.md)
  for the companion fit. `TRUE` here, because the design fixed the fixed
  effects before any data were seen.

- fun_aggregate:

  Applied when a participant has several rows per cell. Defaults to the
  mean, with a message saying it happened.

- posthoc:

  Follow a significant effect with comparisons. `"auto"` does it for
  each term whose p-value is below `alpha`, except a main effect of a
  two-level factor (its F test is the comparison), and except a term
  that a followed-up term of more factors contains: with A, A:B and
  A:B:C all significant, only A:B:C is followed up, and a note names the
  others. `TRUE` is the same as `"auto"`. `FALSE` never does. A
  character vector names terms, as `"A:B"` with the factors' names in
  any order; a named term is followed up whatever its p-value and order,
  and a name that is not a term is refused with the list of terms.

  A term's follow-ups are its simple effects: each factor of the term in
  turn, compared within every combination of the levels of the others,
  so that a 2 x 2 interaction gets each factor's comparison at each
  level of the other, in both directions. A main effect gets its
  pairwise comparisons. A term with a covariate gets the covariate's
  slope at each level of the factor, and the differences between them.

- alpha:

  Threshold, a number between 0 and 1, for deciding what `posthoc`
  follows up, and for flagging sphericity.

- correction:

  Sphericity correction applied to the reported p-value: `"auto"`
  (Greenhouse-Geisser when Mauchly's test rejects), `"GG"`, `"HF"`, or
  `"none"`.

- max_x_order:

  The largest number of factors in a term that `posthoc = "auto"`
  follows up: `Inf` (the default, no cap) or a whole number of 2 or
  more. A term named in `posthoc` is not capped. When a term is over the
  cap, the lower-order terms it contains are followed up in its place.

- poly_max:

  The highest trend order the follow-ups of an ordered factor estimate:
  `Inf` (all k - 1 trends of k levels) or a whole number of 1 or more.
  The default is 2, the linear and quadratic trends. When it leaves
  higher trends out, a note says so.

- ordinal_contrasts:

  `"poly"` (the default) follows up a factor that R marks as ordered by
  its trends, the orthogonal polynomial contrasts of its means across
  its levels, whatever contrasts the factor carries (a note says so when
  it carries others;
  [`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md)
  and
  [`ilm_contrast()`](https://huttoncp.github.io/illume/reference/ilm_contrast.md)
  take any). The linear trend is the change per step between equally
  spaced levels; higher trends are on the orthonormal scale, which has
  no natural unit; the levels are taken as equally spaced. An ordered
  factor crossed with an unordered one gets its trends within each level
  of the unordered factor, the unordered factor's pairwise differences
  in each of those trends, and the unordered factor's pairwise
  comparisons within each level of the ordered one; two ordered factors
  get their trend-by-trend products as well. All are stored. The print
  shows the first two sets when the ordered factor is within subjects
  and the first and third when it is between, and `sets = "all"` shows
  every set. `"pairs"` treats ordered factors as unordered.

- ws_error:

  The error of the follow-up comparisons. `"contrast"` (the default)
  takes each comparison's error from the participants' own scores for it
  – a person's trend score, difference score or mean – with the variance
  pooled across the between-participants groups, on N - g df (N
  participants, g groups). It assumes nothing about the covariance of
  the within-participants cells, so it needs no sphericity correction.
  `"pooled"` uses the companion mixed model's single pooled error
  instead (compound symmetry, Satterthwaite's df). With
  `engine = "mixed"`, or with a covariate in the design, which a
  participant's score does not adjust for, the follow-ups come from the
  mixed model, and a note says so. The follow-ups' estimates are the
  same either way; their standard errors, df and p-values are not.

- adjust:

  How the follow-up p-values are adjusted, within each block of
  comparisons (one combination of the levels of the factors held still):
  `"default"` (the single-step studentized maximum, which is Tukey's
  method on pairwise comparisons that share one error, and Holm's method
  for trends, for the differences and products of trends, and for
  pairwise comparisons that each have an error of their own, as those
  within participants do under `ws_error = "contrast"`), `"holm"`,
  `"bonferroni"`, `"BH"` or `"none"`; as in
  [`ilm_contrast()`](https://huttoncp.github.io/illume/reference/ilm_contrast.md).
  Intervals follow the adjustment where it has one: Holm's p-values come
  with Bonferroni's intervals, and Benjamini and Hochberg's with
  unadjusted ones, as each print says.

- verbose:

  Narrate the checks.

- x, object:

  An `ilm_aov_ez()` result, for
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).
  [`print()`](https://rdrr.io/r/base/print.html) shows the table, the
  sphericity tests that could be made, the follow-up comparisons and the
  notes; [`summary()`](https://rdrr.io/r/base/summary.html) shows the
  same with the sphericity table in full, with the correction each
  effect's reported p-value used. It also shows each effect's sums of
  squares and partial eta squared, beside the generalized eta squared.

- digits:

  Digits shown by [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

- sets:

  `"default"` (the sets of follow-up comparisons a term's factors call
  for, as `ordinal_contrasts` describes) or `"all"` (every set that was
  stored), for [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html).

- ...:

  Not used.

## Value

An object of class `"ilm_aov_ez"`: `anova` (the table), `sphericity`,
`fit` (the companion
[`ilm_model()`](https://huttoncp.github.io/illume/reference/ilm_model.md)),
`posthoc`, `notes`, and the design.
[`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md)
and
[`ilm_trends()`](https://huttoncp.github.io/illume/reference/ilm_trends.md)
accept it and use `fit`.

## What it reports, and why not just a mixed model

On a balanced complete design a mixed model and a classical
repeated-measures ANOVA answer the same question. They report it
differently, and one of them reports things the other cannot:
[`ilm_model()`](https://huttoncp.github.io/illume/reference/ilm_model.md)
gives a Wald chi-square, because once random effects are integrated out
there is no exact residual degrees of freedom to divide by. An F, a mean
squared error, a generalized eta squared and a Greenhouse-Geisser
correction do not fall out of that fit. So the omnibus table here is
computed classically, and a mixed model is fitted alongside for the
things the classical route cannot do – marginal means, contrasts, simple
slopes, diagnostics, and an analysis that keeps participants with
incomplete data rather than dropping them.

## When the classical answer is the wrong one

Three situations make it the wrong tool, and each is checked and
reported with the alternative named rather than left to be noticed:

- **Sphericity fails.** The within-participant variances and covariances
  are not what the F test assumes. Greenhouse-Geisser and Huynh-Feldt
  corrections are reported, and so is the other option: an unstructured
  mixed model does not assume sphericity, so it needs no correction at
  all.

- **Participants have missing cells.** Classical repeated measures has
  to drop them completely, because a participant missing one occasion
  contributes to no within-participant contrast. How many were dropped
  is reported. A mixed model uses them.

- **A covariate varies within participant.** Refused, because a single
  coefficient for a time-varying covariate blends two effects that can
  point in opposite directions – how participants who score higher on
  average differ, and what happens when a participant scores higher than
  usual.

## Generalized eta squared

`ges` is comparable across designs in a way that partial eta squared is
not, which is why it is the default here and in `afex`. Its denominator
includes the sums of squares of any **measured** rather than manipulated
variable. Covariates are measured by definition, so they are added to
`observed` automatically; name any measured factors there too.

## Copyright

The sphericity statistics adapt code from the car package (Fox, Weisberg
and Price; GPL (\>= 2)) and from R's
[`stats::mauchly.test()`](https://rdrr.io/r/stats/mauchly.test.html);
generalized eta squared follows the afex package (Singmann, Bolker,
Westfall, Aust and Ben-Shachar; GPL (\>= 2)).

## See also

[`ilm_model()`](https://huttoncp.github.io/illume/reference/ilm_model.md)
for the general engine,
[`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md)
and
[`ilm_contrast()`](https://huttoncp.github.io/illume/reference/ilm_contrast.md)
for follow-ups,
[`ilm_trends()`](https://huttoncp.github.io/illume/reference/ilm_trends.md)
when the interaction is with a continuous predictor.

## Examples

``` r
set.seed(1)
n <- 24
d <- expand.grid(id = factor(seq_len(n)), time = factor(1:3))
d$grp <- factor(rep(c("ctl", "trt"), each = n / 2))[as.integer(d$id)]
d$score <- 10 + 2 * (d$grp == "trt") * as.integer(d$time) +
  rnorm(nrow(d)) + rep(rnorm(n), 3)
a <- ilm_aov_ez("id", "score", d, between = "grp", within = "time",
                verbose = FALSE)
a
#> Analysis of Variance
#>   score ~ grp (between) + time (within)
#>   24 participants
#> 
#>    Effect    df   MSE       F   ges      p    
#>       grp 1, 22 2.743 159.353 0.813 <1e-04 ***
#>      time 2, 44 0.915  29.761 0.351 <1e-04 ***
#>  grp:time 2, 44 0.915  32.088 0.369 <1e-04 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> 
#> Sphericity (Mauchly):
#>    Effect     W     p    GG HF
#>      time 0.997 0.968 0.997  1
#>  grp:time 0.997 0.968 0.997  1
#> 
#> Follow-up comparisons:
#> 
#> -- grp:time --
#>   ~ grp within each time ~
#>     [time = 1]
#> <ilm_contrast> 1 comparison(s), adjust = none 
#>   t tests on N - g df; each comparison's error is the pooled variance of
#>   the participants' own scores for it
#> 
#>   contrast estimate     se df lower upper    p_adj
#>  trt - ctl     2.62 0.5393 22 1.501 3.738 7.45e-05
#> 
#>     [time = 2]
#> <ilm_contrast> 1 comparison(s), adjust = none 
#>   t tests on N - g df; each comparison's error is the pooled variance of
#>   the participants' own scores for it
#> 
#>   contrast estimate     se df lower upper     p_adj
#>  trt - ctl    5.133 0.3772 22 4.351 5.915 3.427e-12
#> 
#>     [time = 3]
#> <ilm_contrast> 1 comparison(s), adjust = none 
#>   t tests on N - g df; each comparison's error is the pooled variance of
#>   the participants' own scores for it
#> 
#>   contrast estimate     se df lower upper     p_adj
#>  trt - ctl     7.03 0.5736 22  5.84  8.22 2.648e-11
#> 
#>   ~ time within each grp ~
#>     [grp = ctl]
#> <ilm_contrast> 3 comparison(s), adjust = holm 
#>   t tests on N - g df; each comparison's error is the pooled variance of
#>   the participants' own scores for it
#> 
#>  contrast estimate     se df  lower  upper p_adj
#>     2 - 1 -0.37908 0.3969 22 -1.408 0.6494     1
#>     3 - 1 -0.08503 0.3797 22 -1.069 0.8988     1
#>     3 - 2  0.29406 0.3948 22 -0.729 1.3172     1
#> 
#>     [grp = trt]
#> <ilm_contrast> 3 comparison(s), adjust = holm 
#>   t tests on N - g df; each comparison's error is the pooled variance of
#>   the participants' own scores for it
#> 
#>  contrast estimate     se df lower upper     p_adj
#>     2 - 1    2.134 0.3969 22 1.106 3.163 2.814e-05
#>     3 - 1    4.325 0.3797 22 3.342 5.309 3.214e-10
#>     3 - 2    2.191 0.3948 22 1.168 3.214 2.814e-05
#> 
#>   p_adj is Holm's. The intervals are Bonferroni's, at 95% within each block;
#>   one that excludes 0 is always a comparison Holm's method also finds significant.
#> 
#> 
#> Notes:
#>   * time is significant too, but grp:time, which contains it, is followed
#>     up, so time is not followed up on its own. Name it in `posthoc` to
#>     follow it up.
#>   * follow-up comparisons computed for: grp:time. Each comparison's error
#>     comes from the participants' own scores for it, with their variance
#>     pooled across the between-participants groups, on N - g df; it assumes
#>     nothing about the covariance of the within-participants cells. ws_error
#>     = "pooled" uses the mixed model's single pooled error instead. Within
#>     each block of comparisons, pairwise comparisons between participants
#>     share one error and are adjusted by the single-step studentized
#>     maximum, which is Tukey's method; comparisons within participants,
#>     trends, and the differences and products of trends each have an error
#>     of their own and are adjusted by Holm's method, with Bonferroni
#>     intervals. A block of one comparison is not adjusted.
```
