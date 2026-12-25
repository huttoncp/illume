# ANOVA: factorial and repeated measures

If you have run an ANOVA in SPSS, or used `afex` in R, this will look
familiar. You describe the design by saying what each column *is* – who
the participant is, what was measured, what varied between people and
what varied within them – and you get back the table you were expecting,
with the sphericity correction and the effect size already in it.

``` r

library(illume)
```

## The design we will use

Thirty-six people, randomised to one of three doses, tested three times.
Dose varies **between** participants (each person has one dose). Session
varies **within** participants (each person is measured at all three).
`baseline` is a score taken once, before anything happened.

``` r

head(d, 4)
#>   id session    dose   recall baseline
#> 1  1     pre placebo 51.48496      113
#> 2  2     pre placebo 49.92847      111
#> 3  3     pre placebo 49.19631      126
#> 4  4     pre placebo 50.27987      102
```

One row per person per session. This is “long” format, and it is the
format you want – nothing needs reshaping into columns.

## The analysis

``` r

a <- ilm_aov_ez(id = "id", dv = "recall", data = d,
                between = "dose", within = "session")
a
```

    Analysis of Variance
      recall ~ dose (between) + session (within)
      36 participants

           Effect    df   MSE      F   ges       p
             dose 2, 33 6.227 10.591 0.298 0.00028 ***
          session 2, 66 1.604 62.484 0.392 < 1e-04 ***
     dose:session 4, 66 1.604 15.641 0.244 < 1e-04 ***
    ---
    Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1

    Sphericity (Mauchly):
           Effect     W     p    GG HF
          session 0.998 0.972 0.998  1
     dose:session 0.998 0.972 0.998  1

That is the whole thing. No `Error()` term, no
[`aov()`](https://rdrr.io/r/stats/aov.html), no reshaping.

### Reading it across

**`df`** is two numbers: how many ways the effect can vary, then how
much information is left to estimate the noise. `2, 33` for dose means
three dose groups (two differences between them) tested against 33
participants’ worth of residual.

Notice that `session` is tested on **66** and `dose` on **33**. They are
different because they are different comparisons. A within-participant
effect gets to use each person as their own control, so it has more
information behind it – which is exactly why repeated-measures designs
are efficient.

**`MSE`** is the noise those F tests are dividing by. It is smaller for
the within-participant effects (1.604 against 6.227) for the same
reason.

**`F`** is signal over noise. **`p`** is how often you would see an F
that large if nothing were going on.

**`ges`** is the effect size, and it is worth a section of its own.

## Why `ges` and not eta squared

You have probably met three effect sizes for ANOVA and been told to
report one:

- **eta squared** is this effect’s variance over *all* the variance. It
  shrinks whenever you add anything else to the design, so the same
  effect looks smaller in a bigger study.
- **partial eta squared** is this effect’s variance over itself plus its
  own error. It does not shrink – but it *inflates* in repeated-measures
  designs, because the between-participant variation has been removed
  from its denominator. A within-participant effect and a
  between-participant effect reported this way are not on the same
  scale, and neither is comparable to a between-participants study of
  the same thing.
- **generalized eta squared (`ges`)** puts the variability back into the
  denominator that a different design would have had. The result is
  comparable across designs, which is what you need if your number is
  going into a meta-analysis or a power calculation for someone else’s
  study.

`ges` is the default here for the same reason it is the default in
`afex`. Olejnik and Algina (2003) is the source; Bakeman (2005) is the
readable version.

One thing `ges` needs from you. Its denominator should include variables
that were **measured** rather than **manipulated** – age, baseline
score, anything you recorded but did not assign. Name those in
`observed`:

``` r

ilm_aov_ez("id", "recall", d, between = "dose", within = "session",
           observed = "dose")     # if dose had been self-selected, not assigned
```

Covariates are measured by definition, so they are added for you.

## Sphericity, and what to do about it

The F test for a within-participant effect assumes **sphericity**: that
the differences between every pair of sessions are equally variable.
With only two levels there is one difference and nothing to violate.
With three or more, it can fail – and when it does, the test says
“significant” more often than it should.

[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md)
runs Mauchly’s test and reports it, along with the two standard
corrections:

    Sphericity (Mauchly):
           Effect     W     p    GG HF
          session 0.998 0.972 0.998  1
     dose:session 0.998 0.972 0.998  1

`W` near 1 and a large `p` mean sphericity is fine here. `GG` and `HF`
are **epsilon** values: how far from spherical things are, where 1 is
perfectly spherical. They shrink the degrees of freedom, which makes the
test more conservative.

By default the correction is applied only when Mauchly’s test rejects.
You can force it:

``` r

ilm_aov_ez("id", "recall", d, between = "dose", within = "session",
           correction = "GG")     # or "HF", or "none"
```

### The thing nobody tells you about corrections

A correction is a patch on a test whose assumption has failed. There is
another option: use a model that never assumed sphericity in the first
place.

``` r

ilm_model(recall ~ dose * session + (0 + session | id), data = d,
          family = "gaussian")
```

`(0 + session | id)` gives each participant a correlated random effect
per session in place of one random intercept, which leaves the
covariance between sessions completely free, so there is nothing to
correct. The residual SD cannot be told apart from that covariance’s
diagonal, so the fit holds that one direction and says so; the fixed
effects are usable. If sphericity fails,
[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md)
says so and names this call for your design. It is not always the right
move – it costs parameters, and with few participants that matters – but
it is the honest alternative to adjusting a broken test.

## Following up a significant effect

An F test with three or more levels tells you the means are not all the
same. It does not tell you which ones differ, and that is usually the
finding.

[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md)
does this for you, for every significant effect where there is something
to compare. (A main effect of a two-level factor is skipped: its F test
*is* the comparison. An interaction of two-level factors is not, because
its follow-up is each factor’s comparison at each level of the other.)

For a **main effect**, it is the pairwise comparisons. For an
**interaction**, it is something more useful.

The examples in this section run on a small simulated study that is made
here, so every output below is the one you get when you run it.
Thirty-six people, twelve to each dose, are measured at three sessions,
and the high dose pulls ahead as the sessions go on.

``` r

set.seed(2024)
n <- 36
fu <- expand.grid(id = factor(seq_len(n)),
                  session = factor(c("pre", "mid", "post"),
                                   levels = c("pre", "mid", "post")))
fu$dose <- factor(rep(c("placebo", "low", "high"), each = n / 3),
                  levels = c("placebo", "low", "high"))[as.integer(fu$id)]
effect <- c(placebo = 0, low = 0.8, high = 2.6)
step <- c(pre = 0, mid = 1, post = 2)
fu$recall <- 50 + effect[as.character(fu$dose)] * step[as.character(fu$session)] +
  rnorm(n, sd = 2)[as.integer(fu$id)] + rnorm(nrow(fu), sd = 1.2)

a <- ilm_aov_ez("id", "recall", fu, between = "dose", within = "session",
                verbose = FALSE)
a$anova[c("effect", "num_df", "den_df", "F_value", "p_value")]
#>         effect num_df den_df   F_value      p_value
#> 1         dose      2     33  3.239235 5.194395e-02
#> 2      session      2     66 21.108906 8.186365e-08
#> 3 dose:session      4     66 14.273313 1.903575e-08
```

### Interactions get simple effects, not every cell

A 3 × 3 interaction has nine cells and thirty-six possible pairs. Most
of those pairs change both factors at once, and answer nothing you
asked.

What takes an interaction apart is the **simple effect**: hold one
factor still, compare the other. In both directions, because they are
different questions. The follow-ups of a term are stored under its name,
one set for each direction:

``` r

simple <- a$posthoc[["dose:session"]]
names(simple)
#> [1] "dose within each session" "session within each dose"
simple[["dose within each session"]][["session = mid"]]
#> <ilm_contrast> 3 comparison(s), adjust = max_t 
#>   t tests on N - g df; each comparison's error is the pooled variance of
#>   the participants' own scores for it
#> 
#>        contrast estimate   se df   lower upper   p_adj
#>   low - placebo  -0.1664 1.07 33 -2.7969 2.464 0.98735
#>  high - placebo   2.1199 1.07 33 -0.5105 4.750 0.13245
#>      high - low   2.2863 1.07 33 -0.3441 4.917 0.09705
```

Each session is a *block*, with its own family of comparisons, and the
same is true of each dose in the other direction. All three sessions at
a glance:

``` r

blocks <- simple[["dose within each session"]]
do.call(rbind, lapply(names(blocks), function(b)
  data.frame(block = b, as.data.frame(blocks[[b]])[c("contrast", "estimate", "se", "p_adj")])))
#>            block       contrast   estimate       se   p_adj
#> 1  session = pre  low - placebo -0.9705745 1.093794 0.65805
#> 2  session = pre high - placebo -0.6794288 1.093794 0.81585
#> 3  session = pre     high - low  0.2911457 1.093794 0.96200
#> 4  session = mid  low - placebo -0.1664206 1.069685 0.98735
#> 5  session = mid high - placebo  2.1199230 1.069685 0.13245
#> 6  session = mid     high - low  2.2863436 1.069685 0.09705
#> 7 session = post  low - placebo  0.4574423 1.029081 0.89885
#> 8 session = post high - placebo  4.6550976 1.029081 0.00010
#> 9 session = post     high - low  4.1976553 1.029081 0.00045
```

Read down the sessions and the finding writes itself: at **pre** the
groups are indistinguishable, which is what randomisation should give
you; by **mid** the high dose is ahead of the other two, though the
adjusted p-values are still above 0.05; by **post** it is clearly ahead
of both, and the low dose is still indistinguishable from placebo. That
is a dose-response emerging over time, and it is what the interaction
was pointing at.

The other direction – how each dose group changes across sessions – is
the set `simple[["session within each dose"]]`.

Each comparison takes its own error from the participants’ own scores
for it. A comparison within participants – a difference between two
sessions, a trend – is a t test on each person’s score for it, with the
variance pooled across the dose groups, so it does not assume the
sessions have equal variances and correlations, and its standard error
differs from one comparison to the next. A comparison between
participants is made the same way on each person’s mean, or on their
score at one session. Pairwise comparisons between participants share
one error and are adjusted by Tukey’s method; those within participants,
and trends, by Holm’s. `ws_error = "pooled"` uses the mixed model’s
single error instead, which gives every comparison the same standard
error.

### Two levels, three-way terms, and what `"auto"` leaves out

A 2 × 2 interaction is followed up the same way: each factor’s
comparison at each level of the other, in both directions. A three-way
term gets each factor within every combination of the other two, and a
four-way term the same with three held still. Each combination is a
*block*, and the adjustment for multiple comparisons is made within a
block.

When a term and a term that contains it are both significant – A and
A:B, or A:B and A:B:C – `"auto"` follows up the higher one only, and a
note says which it left out. Name the other one to get it as well. Here
session and the interaction are both significant, so the notes say that
session was left out, and naming it brings its comparisons back:

``` r

a$notes[grepl("is significant too", a$notes)]
#> [1] "session is significant too, but dose:session, which contains it, is followed up, so session is not followed up on its own. Name it in `posthoc` to follow it up."
named <- ilm_aov_ez("id", "recall", fu, between = "dose", within = "session",
                    posthoc = c("dose:session", "session"), verbose = FALSE)
names(named$posthoc)
#> [1] "dose:session" "session"
```

A name runs whether or not the term is significant, and the factors can
be named in either order. `max_x_order` caps the number of factors in
the terms `"auto"` follows up, `alpha` sets the threshold, and `adjust`
picks how each block is adjusted: the default, `"holm"`, `"bonferroni"`,
`"BH"` or `"none"`.

### An ordered factor is followed up by its trends

If a factor is **ordered** –
[`ordered()`](https://rdrr.io/r/base/factor.html) in R, as for sessions,
doses or education levels – the question is usually not which levels
differ but how the means change across them.
[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md)
then gives the **trends**: the linear and quadratic components of the
change, within each level of the other factors. The linear trend is the
change per step between levels, taken as equally spaced; the quadratic
is on the orthonormal scale, which has no natural unit. `poly_max` sets
the highest order (the default is 2) and `ordinal_contrasts = "pairs"`
goes back to pairwise comparisons.

With an unordered factor as well – the treatment groups, say – there are
three questions, and all three are stored: how the ordered factor
changes within each group (its trends), whether the groups differ in
those trends, and how the groups compare at each level of the ordered
factor. The print shows the first two when the ordered factor varies
within participants, as time does, and the first and third when it
varies between them, as education does. `print(a, sets = "all")` shows
all three.

``` r

fu$session <- ordered(fu$session, levels = c("pre", "mid", "post"))
ordered_a <- ilm_aov_ez("id", "recall", fu, between = "dose", within = "session",
                        posthoc = "dose:session", verbose = FALSE)
trends <- ordered_a$posthoc[["dose:session"]]
names(trends)
#> [1] "dose within each session"              
#> [2] "session trends within each dose"       
#> [3] "dose differences in the session trends"
trend_blocks <- trends[["session trends within each dose"]]
do.call(rbind, lapply(names(trend_blocks), function(b)
  data.frame(block = b, as.data.frame(trend_blocks[[b]])[c("contrast", "estimate", "se", "p_adj")])))
#>            block  contrast    estimate        se        p_adj
#> 1 dose = placebo    linear -0.16018350 0.2630314 1.000000e+00
#> 2 dose = placebo quadratic -0.04637989 0.3591529 1.000000e+00
#> 3     dose = low    linear  0.55382492 0.2630314 8.587320e-02
#> 4     dose = low quadratic -0.11998340 0.3591529 7.404380e-01
#> 5    dose = high    linear  2.50707970 0.2630314 1.061815e-10
#> 6    dose = high quadratic -0.15422981 0.3591529 6.704036e-01
```

The first set is the trends within each dose; the second, whether the
doses differ in them.
[`ilm_trends()`](https://huttoncp.github.io/illume/reference/ilm_trends.md)
gives the same trend estimates from the result of
[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md),
or from a model, for an ordered factor: one table for each trend order,
with a row for each dose. It uses the mixed model’s single error, so its
standard errors differ a little from the follow-ups’, which take each
trend’s error from the participants’ own scores. Pass one table to
[`ilm_contrast()`](https://huttoncp.github.io/illume/reference/ilm_contrast.md)
to compare the doses in that trend:

``` r

tr <- ilm_trends(ordered_a, "dose", var = "session")
tr$linear
#> Estimated marginal linear trend of `session` within dose
#>   averaged with equal weights; t tests on satterthwaite df
#>     dose estimate     se df statistic p.value   lower  upper
#>  placebo  -0.1602 0.2585 66   -0.6196  0.5377 -0.6764 0.3560
#>      low   0.5538 0.2585 66    2.1422  0.0359  0.0376 1.0700
#>     high   2.5071 0.2585 66    9.6972  0.0000  1.9909 3.0233
#> 
#>   p-values above test each trend against zero. To test whether the
#>   groups differ in this trend, pass it to ilm_contrast().
ilm_contrast(tr$linear)
#> <ilm_contrast> 3 comparison(s), adjust = max_t 
#>   t tests on satterthwaite df
#> 
#>        contrast estimate     se df   lower upper  p_adj
#>   low - placebo    0.714 0.3656 66 -0.1629 1.591 0.1328
#>  high - placebo    2.667 0.3656 66  1.7904 3.544 0.0000
#>      high - low    1.953 0.3656 66  1.0764 2.830 0.0000
#> 
#>   Intervals hold jointly at 95% across all 3 comparisons.
```

### “Significant in one group but not the other” is not an interaction

This is the most common mistake in this part of a paper. If the drug
group improves significantly and the placebo group does not, that is
**two separate tests**, and it does not establish that the groups differ
from each other. The difference between a significant result and a
non-significant one is not itself significant.

The test you need is the one comparing the groups – the
`~ dose within each session ~` half above, or the interaction F itself.
Both are printed, and they are printed together so that the comparison
is in front of you.

## When your predictor is continuous

Sometimes time is not three sessions but a number – week 0, 2, 6, 12 –
and you want to know whether the *slope* differs by group. ANOVA cannot
do that: it needs levels. This is what
[`ilm_trends()`](https://huttoncp.github.io/illume/reference/ilm_trends.md)
is for.

``` r

f <- ilm_model(recall ~ dose * week + (1 | id), data = d,
               family = "gaussian", reml = TRUE)
ilm_trends(f, "dose", var = "week")
```

    Estimated marginal slopes of `week` within dose
      averaged with equal weights; t tests on satterthwaite df
        dose estimate     se      df statistic p.value   lower  upper
     placebo   0.3398 0.2534 69.0000    1.3409  0.1844 -0.1658 0.8454
         low   1.4538 0.2534 69.0001    5.7366  0.0000  0.9482 1.9594
        high   3.2071 0.2534 69.0001   12.6547  0.0000  2.7015 3.7127

      p-values above test each slope against zero.

That answers “is anything happening in this arm?”. For “do the arms
differ from each other?”, which is the different question, pass it on:

``` r

ilm_contrast(ilm_trends(f, "dose", var = "week"))
```

           contrast estimate     se  lower upper  p_adj
      low - placebo    1.114 0.3584 0.2715 1.956 0.0045
     high - placebo    2.867 0.3584 2.0248 3.710 0.0000
         high - low    1.753 0.3584 0.9108 2.596 0.0000

Both are reported because both get asked, and they can disagree in
either direction.

## Covariates

A covariate is a numeric variable you want to adjust for. Add it by
name:

``` r

ilm_aov_ez("id", "recall", d, between = "dose", within = "session",
           covariate = "baseline")
```

               effect num_df den_df    F_value         ges      p_value
                 dose      2     32 11.1525017 0.307451575 2.113305e-04
             baseline      1     32  1.1591189 0.023070248 2.896984e-01
              session      2     64  1.2036463 0.012441974 3.067993e-01
         dose:session      4     64 15.0581990 0.239678082 1.000167e-08
     baseline:session      2     64  0.4850469 0.005077051 6.179131e-01

### Your covariate has to be one number per person

`baseline` was measured once, so each participant has one value. That is
what a classical ANCOVA can use.

If your covariate was measured *at every session* – daily stress, sleep
the night before, session-specific dose –
[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md)
will stop and tell you so. This is not fussiness. A time-varying
covariate carries two effects at once:

- how people who are **generally** more stressed differ from people who
  are not;
- what happens when a person is **more stressed than usual for them**.

Those can be different sizes, and they can point in opposite directions.
A single coefficient gives you a blend of the two that answers neither
question, and the classical ANOVA has nowhere to put the distinction.
The mixed model does, by splitting the covariate into a person-average
and a deviation from it.

## When people are missing a session

Classical repeated-measures ANOVA cannot use a participant who missed
one session. Not “handles it badly” – cannot use them at all, because
every within-participant comparison needs all their cells. They get
dropped.

[`ilm_aov_ez()`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md)
tells you when that happens:

    ilm_aov_ez: 35 participants, 3 within-participant cell(s)
      1 participant(s) dropped for incomplete cells -- classical repeated measures
      cannot use a participant missing an occasion. engine = "mixed" keeps them.

If you lost one person out of thirty-six, that is a footnote. If you
lost fifteen, the analysis is being done on a self-selected subset – the
people who came back – and that is a different study from the one you
ran. A mixed model uses everyone’s available data:

``` r

ilm_aov_ez("id", "recall", d, between = "dose", within = "session",
           engine = "mixed")
```

That translates your specification into the right model formula, which
you can see and check:

``` r

a$formula
#> recall ~ dose * session + (1 | id)
```

## Coming from afex or SPSS

| You know | Here |
|----|----|
| `aov_ez(id, dv, data, between, within)` | `ilm_aov_ez(id, dv, data, between, within)` |
| `anova_table = list(es = "ges")` | reported by default |
| `correction = "GG"` | `correction = "GG"` |
| `observed = "age"` | `observed = "age"`; covariates are automatic |
| `emmeans(fit, ~ a)` then [`pairs()`](https://rdrr.io/r/graphics/pairs.html) | done for you; or [`ilm_emmeans()`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md) + [`ilm_contrast()`](https://huttoncp.github.io/illume/reference/ilm_contrast.md) |
| `emtrends()` | [`ilm_trends()`](https://huttoncp.github.io/illume/reference/ilm_trends.md) |
| SPSS “Tests of Within-Subjects Effects” | the same table, with `ges` instead of partial eta squared |

The numbers agree with `afex` to machine precision – F to twelve decimal
places, `ges` to fourteen, and the Greenhouse-Geisser fractional degrees
of freedom to sixteen. If you have an existing analysis, you can check
it.

## What this does not do

It does not decide anything for you. It will tell you that sphericity
failed, that eleven participants were dropped, or that your covariate
varies within person – and in each case name what to do instead. Whether
the classical analysis is still the right one for your question is yours
to judge, and the notes at the bottom of the output are there so that it
is judged rather than missed.

## See also

[`?ilm_aov_ez`](https://huttoncp.github.io/illume/reference/ilm_aov_ez.md),
[`?ilm_trends`](https://huttoncp.github.io/illume/reference/ilm_trends.md),
[`?ilm_emmeans`](https://huttoncp.github.io/illume/reference/ilm_emmeans.md),
[`?ilm_contrast`](https://huttoncp.github.io/illume/reference/ilm_contrast.md),
[`vignette("regression-models")`](https://huttoncp.github.io/illume/articles/regression-models.md)
for the general modelling engine underneath, and
[`vignette("effect-size-and-power")`](https://huttoncp.github.io/illume/articles/effect-size-and-power.md)
for planning the next study.

Olejnik, S. and Algina, J. (2003). Generalized eta and omega squared
statistics. *Psychological Methods* 8, 434-447.

Bakeman, R. (2005). Recommended effect size statistics for repeated
measures designs. *Behavior Research Methods* 37, 379-384.
