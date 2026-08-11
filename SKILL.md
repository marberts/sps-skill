---
name: sps
description: Use for any task involving the R package "sps" (Sequential Poisson Sampling) -- drawing a stratified PPS sample with sps()/ps(); computing inclusion probabilities and take-all units; allocating sample size across strata with divisor/apportionment methods (Jefferson/D'Hondt, Huntington-Hill, and others); coordinating samples over time with permanent random numbers; topping up a sample or drawing one unit at a time; Pareto/successive order sampling; expected stratum coverage; and variance of a Horvitz-Thompson total -- analytic (Ohlsson) estimator by default, bootstrap replicate weights (sps_repweights()) only for domain/ratio estimates or other advanced needs. Trigger whenever the user mentions the "sps" R package, sequential Poisson sampling, PPS survey sampling in R, sampling businesses proportional to size/revenue, design/inclusion weights, take-all strata, or stratified sample allocation for a business survey.
---

# sps: Sequential Poisson Sampling

`sps` draws stratified probability-proportional-to-size (PPS) samples in R
using the **sequential Poisson** method (Ohlsson, 1998), a fast and flexible
way to sample units — most often businesses — proportional to some measure
of size (e.g., revenue), with a fixed sample size. It also implements
ordinary Poisson sampling and general order sampling (Rosén, 1997), and
supports estimating the variance of a Horvitz-Thompson total — with a
direct analytic estimator (Ohlsson, 1998) by default, or with generalized
bootstrap replicate weights (Beaumont and Patak, 2012) for domain/ratio
estimates or other more advanced needs. It targets
survey statisticians and methodologists at statistical agencies and other
organizations that draw PPS samples of establishments — sequential Poisson
sampling is commonly used to select the businesses that report prices for
a CPI/PPI survey, so this package pairs naturally with a downstream index
package (e.g., `piar`) that aggregates the prices those businesses report.

This file is self-contained for the standard workflow — no internet access
is needed to use it. The package has only eight exported functions
(covered in full below), so there's no separate reference file to consult.
If the package is installed, everything here also exists locally via R
itself: `?function_name`, `vignette("sps")`, `vignette("take-all")`, or
`browseVignettes("sps")` — see the last section.

## Installation

```r
install.packages("sps")
```

`sps()` and `inclusion_prob()` opportunistically use
`kit::topn()` for a speed boost when it's installed and the sample is
small relative to the population — not a hard dependency.

## Core workflow

Walk through these steps, in order, for a typical "draw me a sample of
businesses" request.

### 1. Allocate the sample size across strata — `prop_allocation()`

If the sample is stratified (e.g., by region or industry) and the total
sample size should be split proportional to size, do this first so the
per-stratum sample sizes are available to pass to `sps()`.

```r
prop_allocation(x, n, strata, initial = 0L,
                 divisor = divisor_method("Jefferson/D'Hondt"),
                 ties = c("largest", "first"))

divisor_method(name = c("Jefferson/D'Hondt", "Webster/Sainte-Lague",
                         "Imperiali", "Huntington-Hill", "Danish",
                         "Adams", "Dean"))
```

- `x`: positive, finite sizes for units in the population.
- `n`: total sample size (a single integer).
- `strata`: factor (or coercible) giving each unit's stratum.
- `initial`: minimum allocation per stratum. A single value is specially
  recycled so the result stays feasible: first reduced if recycling it
  would exceed `n`, then reduced further per stratum if it would exceed
  that stratum's number of available (non-zero-size) units.
- `divisor`: the highest-averages apportionment rule used to round the
  proportional shares to integers (Balinski and Young, 1982, Appendix A).
- `ties`: `"largest"` (default) breaks ties in favor of the stratum with
  the largest total size; `"first"` breaks ties by the order of
  `levels(strata)`.

`prop_allocation()` returns a named integer vector of sample sizes per
stratum that sums to `n`. If a stratum has fewer non-zero-size units than
its allocation, the allocation is capped at the number of available units
and the remainder is reallocated to other strata proportional to `x` —
the same behavior as `PROC SURVEYSELECT` with `ALLOC = PROPORTIONAL` in
SAS.

`divisor_method(name)` returns the divisor function `d()` by name, for
passing to `divisor = divisor_method(...)`:

| Method | `d(a)` |
|---|---|
| Jefferson/D'Hondt (default) | `a + 1` |
| Webster/Sainte-Laguë | `a + 0.5` |
| Imperiali | `a + 2` |
| Huntington-Hill | `sqrt(a * (a + 1))` |
| Danish | `a + 1/3` |
| Adams | `a` |
| Dean | `a * (a + 1) / (a + 0.5)` |

Huntington-Hill, Adams, and Dean all have `d(0) = 0`, so give every stratum
an `initial` allocation of at least 1 when using one of them — otherwise a
stratum can get stuck at zero.

```r
# 12 businesses (sizes 1-9 x3, plus three size-100 units) across 10 strata
x <- c(rep(1:9, each = 3), 100, 100, 100)
s <- rep(letters[1:10], each = 3)

prop_allocation(x, 15, s, initial = 1)
#> a b c d e f g h i j
#> 1 1 1 1 1 1 2 2 2 3
```

### 2. Draw the sample — `sps()` / `ps()`

```r
sps(x, n, strata = NULL, prn = NULL, alpha = 0.001, cutoff = Inf)
ps(x, n, strata = NULL, prn = NULL, alpha = 0.001, cutoff = Inf)
```

- `x`: positive, finite sizes for units in the population.
- `n`: sample size per stratum, ordered by `levels(strata)` (a single
  value is recycled). Non-integers are truncated toward 0.
- `strata`: factor (or coercible); default puts everything in one stratum.
- `prn`: permanent random numbers in (0, 1), one per unit. Omit this to
  let the function draw fresh randomness; supply it explicitly for
  reproducible or coordinated samples (see step 4 below).
- `alpha`: units with inclusion probability >= `1 - alpha` are treated as
  take-all (forced into the sample with probability 1). The small default
  (0.001) follows Ohlsson's recommendation to absorb units whose computed
  inclusion probability is numerically indistinguishable from 1; raising
  it deliberately pulls more borderline-large units into the take-all
  stratum, trading a bit of coverage for lower variance.
- `cutoff`: units with `x >= cutoff` are forced take-all regardless of
  their computed inclusion probability — a separate mechanism from
  `alpha`, useful when a threshold for full enumeration is set by policy
  rather than derived from the sample size.

Within each stratum, units are split into a take-none stratum (`x = 0`), a
take-some stratum (drawn at random), and a take-all stratum (always
included, using the iterative procedure in `vignette("take-all")`).
`sps()` then draws the take-some units by giving each one a value
`xi = u / pi` (`u` uniform on (0, 1), `pi` its inclusion probability) and
keeping the smallest `xi` values, which yields a **fixed** sample size at
the cost of being only approximately PPS. `ps()` (ordinary Poisson)
instead keeps every unit with `xi < 1`, which is exactly PPS but gives a
**random** sample size — use `sps()` when the survey needs a fixed number
of respondents (the usual case), `ps()` when exact PPS matters more than a
fixed `n`. Both are asymptotically equivalent for a Horvitz-Thompson
estimator.

Both return an `sps_sample` object: an integer vector of indices into `x`
for the sampled units, carrying a `weights` attribute (the design/inverse
probability weights) and a strata-membership attribute readable with
`levels()` (`"TA"` take-all, `"TS"` take-some). Use the `weights()` and
`levels()` accessors rather than reaching for the raw attributes.

```r
x <- c(1:10, 100)

samp <- sps(x, 5)
weights(samp)
#> [1] 3.437500 2.750000 1.964286 1.718750 1.000000
levels(samp)
#> [1] "TS" "TS" "TS" "TS" "TA"

# Stratified, using the allocation from step 1
strata <- rep(letters[1:4], each = 5)
allocation <- prop_allocation(1:20, 12, strata)
samp <- sps(1:20, allocation, strata)

# Horvitz-Thompson estimate of a total
y <- runif(20) * 1:20
sum(weights(samp) * y[samp])
```

**Gotcha:** arithmetic (`+`, `*`, ...) and replacement (`[<-`, `[[<-`,
reassigning `length()`) on an `sps_sample` object strip the `weights` and
strata attributes, since the result is no longer meaningfully "a sample."
Pull out `weights(samp)` / `levels(samp)` before doing further math on the
indices themselves.

### 3. Check inclusion probabilities and take-all thresholds

Useful for auditing a design before drawing it, or for understanding why a
particular unit ended up take-all.

```r
inclusion_prob(x, n, strata = NULL, alpha = 0.001, cutoff = Inf)
becomes_ta(x, alpha = 0.001, cutoff = Inf)
```

`inclusion_prob()` returns the vector of first-order inclusion
probabilities `pi` that `sps()`/`ps()` use internally (same arguments as
`sps()`, minus `prn`). `becomes_ta()` runs the same logic in reverse: for
each unit it returns the smallest sample size `n` at which that unit
enters the take-all stratum (`NA` for a unit that's always take-all
because `x >= cutoff`, or never sampled). Because a unit's inclusion
probability depends on how many other large units are also take-all, this
isn't just "sort and threshold" — see `vignette("take-all")` for the exact
recursive construction, which handles this correctly and efficiently.

```r
x <- c(1:10, 100)
inclusion_prob(x, 5)
#>  [1] 0.07272727 0.14545455 0.21818182 0.29090909 0.36363636 0.43636364
#>  [7] 0.50909091 0.58181818 0.65454545 0.72727273 1.00000000

becomes_ta(x)
#>  [1] 11 11 10 10  9  9  8  8  7  7  2

# Number of take-all units for a given sample size, without drawing it
sum(becomes_ta(x) <= 7, na.rm = TRUE)
#> [1] 3
```

## Coordinating, topping up, and iterating samples

Two properties make sequential Poisson sampling especially convenient for
running surveys over time, both built on **permanent random numbers**
(PRNs): a fixed, unit-level random number stored on the frame and reused
across sample draws (instead of letting `sps()` generate one internally
each time).

### Coordinating samples

Keeping `prn` fixed when redrawing a sample (e.g., next quarter, or for a
different survey off the same frame) maximizes overlap with the previous
sample — useful for a rotating panel. Deliberately rotating it —
substituting `(prn - z) %% 1` or `1 - ((prn - z) %% 1)` for some `z`
between 0 and 1 — instead *minimizes* overlap ("negative coordination"),
which spreads the reporting burden across more of the population instead
of repeatedly surveying the same businesses.

```r
frame$prn <- runif(nrow(frame))

sample <- with(frame, sps(revenue, allocation, region, prn))

# A second, negatively-coordinated sample for a different purpose
sample2 <- with(frame, sps(revenue, allocation, region, (prn - 0.5) %% 1))
```

Rotating `prn` roughly halves the expected overlap compared to drawing an
uncoordinated sample with fresh randomness each time.

### Topping up a sample

Because `sps()` ranks take-some units by `xi = u / pi` and just keeps
adding the next-smallest ones as `n` grows, increasing `n` for a stratum
(keeping `x`, `strata`, and `prn` fixed) returns a sample that's a
superset of the smaller one — so a sample can be extended mid-survey
without discarding already-collected data:

```r
sample <- sps(x, 6, prn = u)
all(sample %in% sps(x, 7, prn = u))
#> [1] TRUE
```

The one wrinkle: if growing the sample causes a unit to newly enter the
take-all stratum, it can "bump" a previously-included take-some unit,
temporarily breaking the superset property until `n` is increased enough
to bring that unit back in. Check `becomes_ta()` if this matters, or just
increase `n` further. **This monotonic-growth property is specific to
sequential Poisson sampling** — Pareto and successive sampling (built via
`order_sampling()`, below) do *not* have it, and growing those samples can
silently swap out previously-sampled units.

### Drawing one unit at a time — `sps_iterator()`

```r
sps_iterator(x, n = 0L, prn = NULL, alpha = 0.001, cutoff = Inf)
```

Returns a closure that yields the *next* unit(s) in the sample each time
it's called, without disturbing units already drawn — the incremental
version of the topping-up property above. Useful when units need to be
released for fieldwork as they're drawn rather than all at once. Calling
it repeatedly gives the same result as calling `sps()` directly with a
growing `n`; occasionally a call returns more than one new unit at once
(e.g., when a tie or a take-all threshold is crossed).

```r
prn <- runif(5)
s <- sps_iterator(1:5, prn = prn)
s()
#> [1] 4
s()
#> [1] 3
s()
#> [1] 5
# equivalent in one shot:
sps(1:5, 3, prn = prn)
#> [1] 3 4 5
```

## Estimating variance

Default to the analytic estimator below for the variance of a plain
Horvitz-Thompson total — it's cheaper, more precise, and doesn't need any
extra function calls. Reach for bootstrap replicate weights instead only
when something more advanced is actually needed: a domain or ratio
estimate, or propagating sampling variance through further calculations —
don't reach for the bootstrap by default.

### Analytic variance estimator (default) — Ohlsson (1998, eq. 2.13)

A direct variance estimator for the Horvitz-Thompson total of the
take-some units under sequential Poisson sampling. Rosén (1997, eq. 3.11)
generalizes it to other order sampling schemes.

```r
sps_var <- function(y, w) {
  tas <- w > 1  # take-some units have weight > 1; take-all units have weight == 1
  y <- y[tas]
  w <- w[tas]
  n <- length(y)
  total <- sum(y * w)
  n / (n - 1) * sum((1 - 1 / w) * (w * y - total / n)^2)
}
```

For `ps()` (ordinary Poisson) samples, the same idea applies with the
`n / (n - 1)` correction replaced by `n / (m - 1)`, where `m` is the
number of units actually drawn, and the total is instead estimated as
`n / m * sum(w * y)`.

### Bootstrap replicate weights (advanced) — `sps_repweights()`

Use this instead of the analytic estimator above only when the plain
analytic form isn't enough — e.g. the target is a domain or ratio
estimate rather than a simple total, or the sampling variance needs to
propagate through some further downstream calculation. It's more flexible
than the analytic estimator, at the cost of more computation, and isn't
the default choice for a plain total.

```r
sps_repweights(w, replicates = 1000L, tau = min_tau(1e-04), dist = NULL)
min_tau(tol)
```

- `w`: design weights for a (sequential) Poisson sample — i.e.,
  `weights(samp)`, always >= 1.
- `replicates`: number of bootstrap columns to generate (default 1000).
- `tau`: rescale factor (>= 1) applied to the bootstrap adjustments to
  keep replicate weights from going negative; the default picks the
  smallest value that works, up to a small tolerance. If `tau > 1`, scale
  the resulting variance estimate by `tau^2`.
- `dist`: a mean-0, SD-1 random-deviate generator such as `rnorm`. The
  default instead uses the pseudo-population method from Beaumont and
  Patak (2012, §4.1), which randomly rounds `w` to integers and draws a
  binomial adjustment — generally preferred, but a `dist` function is a
  useful alternative for comparison or for matching another
  implementation's convention.

Returns a matrix (`length(w)` rows x `replicates` columns) of replicate
weights, with `tau` attached as an attribute; multiply the total estimated
from each replicate's weights by `y`, then take the variance of those
`replicates` totals, scaled by `tau^2`, to get a variance estimate for the
Horvitz-Thompson total.

```r
x <- c(1:10, 100)
samp <- sps(x, 5)
repweights <- sps_repweights(weights(samp))

y <- runif(11)[samp]
ht <- sum(weights(samp) * y)
var_boot <- attr(repweights, "tau")^2 * mean((colSums(y * repweights) - ht)^2)
```

## Other order sampling schemes — `order_sampling()`

```r
order_sampling(dist)
```

Sequential Poisson sampling is one instance of the broader family of order
sampling schemes (Rosén, 1997).
`order_sampling(dist)` builds a new sampling function with the same
interface as `sps()`/`ps()` from any such `dist`:

| Scheme | `dist(x)` |
|---|---|
| Sequential Poisson (what `sps()` uses) | `x` |
| Successive sampling | `log(1 - x)` |
| Pareto sampling | `x / (1 - x)` |

```r
pareto <- order_sampling(\(x) x / (1 - x))
pareto_sample <- with(frame, pareto(revenue, allocation, region, prn))
```

Reach for this only when the survey design specifically calls for Pareto
or successive sampling instead of sequential Poisson — e.g. to compare
methods, or to match an existing design. Remember that unlike `sps()`,
samples drawn this way do **not** have the monotonic topping-up property
described above.

## Expected stratum coverage — `expected_coverage()`

```r
expected_coverage(x, n, strata, alpha = 0.001, cutoff = Inf)
```

Before drawing an *unstratified* PPS sample of size `n`, this estimates
how many distinct levels of some other categorical variable (`strata`
here just labels a grouping of interest, not necessarily the sampling
strata) would show up in the sample on average — e.g., "if I draw an
unstratified sample of 15 businesses, how many of the 10 industries will
typically be represented?" Since `sps()` and `ps()` have the same expected
sample size, this also approximates coverage for a sequential Poisson
design.

```r
x <- c(rep(1:9, each = 3), 100, 100, 100)
s <- rep(letters[1:10], each = 3)
expected_coverage(x, 15, s)
#> [1] 7.666667
```

The same function is handy for other coverage questions with the same
shape, such as the expected number of distinct enterprises covered when
sampling business establishments.

## Conventions and gotchas

- `sps()` gives a **fixed** sample size; `ps()` gives a **random** one
  (only fixed in expectation). Default to `sps()` unless the design
  specifically calls for ordinary Poisson sampling.
- `alpha` and `cutoff` both push units into the take-all stratum, but for
  different reasons: `alpha` is a numerical/design safety margin around
  `pi = 1` (leave it at the default in most cases), while `cutoff` is an
  explicit, size-based full-enumeration rule set independently of the
  sample size.
- Reproducibility and coordination require an explicit `prn` stored on the
  frame. Calling `set.seed()` before an `sps()`/`ps()` call *without*
  `prn` is not a reliable way to reproduce a sample across package
  versions or R sessions — always pass `prn` when the sample needs to be
  reproducible, extendable, or coordinated with another sample.
- Arithmetic and replacement on an `sps_sample` object drop its `weights`
  and strata attributes (see step 2) — extract `weights()`/`levels()`
  first if further manipulation is needed.
- The monotonic topping-up property (growing `n` only adds units, never
  swaps them) is specific to sequential Poisson sampling (`sps()`); it
  does not hold for `ps()`, Pareto sampling, or successive sampling.
- `becomes_ta()` returns `NA` for a unit that's always take-all (because
  `x >= cutoff`) or never included in any sample.
- Design weights `w` passed to `sps_repweights()` must be design weights
  from an actual (sequential) Poisson sample (`weights(samp)`), which are
  always >= 1 by construction — take-all units have weight exactly 1.

## References

- Ohlsson, E. (1998). Sequential Poisson Sampling. *Journal of Official
  Statistics*, 14(2): 149-162.
- Rosén, B. (1997). On sampling with probability proportional to size.
  *Journal of Statistical Planning and Inference*, 62(2): 159-191.
- Rosén, B. (2000). On inclusion probabilities for order πps sampling.
  *Journal of Statistical Planning and Inference*, 90(1): 117-143.
- Matei, A., and Tillé, Y. (2007). Computational aspects of order πps
  sampling schemes. *Computational Statistics & Data Analysis*, 51:
  3703-3717.
- Beaumont, J.-F. and Patak, Z. (2012). On the Generalized Bootstrap for
  Sample Surveys with Special Attention to Poisson Sampling.
  *International Statistical Review*, 80(1): 127-148.
- Balinski, M. L. and Young, H. P. (1982). *Fair Representation: Meeting
  the Ideal of One Man, One Vote*. Yale University Press.
- Tillé, Y. (2020). *Sampling and Estimation from Finite Populations*.
  Wiley. (Chapter 5 gives a textbook treatment of order sampling.)

## Related packages

The **sampling** package can draw sequential Poisson samples but doesn't
support stratification, take-all units, or permanent random numbers. The
**prnsamplr** package supports permanent random numbers for Pareto order
sampling, but not other order-sampling methods. `PracTools::strAlloc()`
and the **optimall** package offer other stratified allocation methods;
**bootstrapFP** (`method = "wGeneralised"`) and **svrep**
(`make_gen_boot_factors()`) offer related generalized-bootstrap variance
tools.

## When you need more than this file

If the package is installed, everything above (and the full derivation of
the take-all procedure) is available offline straight from R:
`?sps`, `?inclusion_prob`, `?prop_allocation`, `?sps_repweights`,
`?sps_iterator`, `?expected_coverage`, `vignette("sps")` (worked example:
drawing, coordinating, topping up, and estimating variance for a sample of
businesses), `vignette("take-all")` (the exact recursive construction
behind take-all stratification), or `browseVignettes("sps")`.
