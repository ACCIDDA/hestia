# Build Infection Process Model

Build Infection Process Model

## Usage

``` r
make_infection_model(
  ...,
  mult_ih_inf_probs = FALSE,
  mult_eh_inf_probs = FALSE,
  ih_prior = normal_prior(mean = -3, sd = 1.5),
  eh_prior = normal_prior(mean = -3, sd = 1.5)
)
```

## Arguments

- ...:

  a series of
  [progress](https://accidda.github.io/hestia/reference/progress.md) or
  [transmit](https://accidda.github.io/hestia/reference/transmit.md)
  function calls

- mult_ih_inf_probs:

  If FALSE then all intra-household infection probabilities are shared
  across infectious compartments. If TRUE, each infection compartment
  has a distinct probability.

- mult_eh_inf_probs:

  If FALSE then all extra-household infection probabilities are shared
  across infectious compartments. If TRUE, each infection compartment
  has a distinct probability.

- ih_prior:

  Normal prior on the logit of the intra-household infection
  probability, created with
  [normal_prior](https://accidda.github.io/hestia/reference/normal_prior.md).
  When covariates are used it is the prior on the intercept, the logit
  probability when all covariates are 0. When
  `mult_ih_inf_probs = TRUE`, the same prior applies to each infectious
  compartment's probability. Defaults to
  `normal_prior(mean = -3, sd = 1.5)`. A warning is given if the
  standard deviation is above 1.5, because the implied prior on the
  probability scale then puts substantial weight near 0 and 1.

- eh_prior:

  Normal prior on the logit of the extra-household infection
  probability, created with
  [normal_prior](https://accidda.github.io/hestia/reference/normal_prior.md),
  as for `ih_prior`. Defaults to `normal_prior(mean = -3, sd = 1.5)`.

## Value

A data frame with a row for each unique transition in the infection
process model and the following columns:

- "from", the name of the origin compartment

- "to", the name of the destination compartment

- "source", NA (so output columns match with `transmit`)

- "rate_name", name of transition rate parameter if fitting

- "rate_value", numeric value of transition rate if not fitting

- "split_name", name of split parameter if fitting

- "split_value", numeric value of split if not fitting

- "source", names of compartment(s) that are the source of new
  infections

- "mult_ih_inf_probs", a logical indicator for whether infectious
  compartments have separate (`TRUE`) or shared (`FALSE`)
  intra-household infection probabilities

- "mult_eh_inf_probs", the same for extra-household infection
  probabilities

- "ih_prior_mean", "ih_prior_sd", "eh_prior_mean" and "eh_prior_sd", the
  normal priors on the logit infection probabilities

## Examples

``` r
# Basic SIR model with recovery rate gamma to be fit
make_infection_model(transmit(from = "S", to = "I"),
                     progress(from = "I", to = "R", gamma = NA))
#>   from to split_name split_value source rate_name rate_value mult_ih_inf_probs
#> 1    S  I         NA          NA      I      <NA>         NA             FALSE
#> 2    I  R         NA          NA   NULL     gamma         NA             FALSE
#>   mult_eh_inf_probs ih_prior_mean ih_prior_sd eh_prior_mean eh_prior_sd
#> 1             FALSE            -3         1.5            -3         1.5
#> 2             FALSE            -3         1.5            -3         1.5

# The same model with a tighter prior on the intra-household infection
# probability
make_infection_model(transmit(from = "S", to = "I"),
                     progress(from = "I", to = "R", gamma = NA),
                     ih_prior = normal_prior(mean = -2, sd = 1))
#>   from to split_name split_value source rate_name rate_value mult_ih_inf_probs
#> 1    S  I         NA          NA      I      <NA>         NA             FALSE
#> 2    I  R         NA          NA   NULL     gamma         NA             FALSE
#>   mult_eh_inf_probs ih_prior_mean ih_prior_sd eh_prior_mean eh_prior_sd
#> 1             FALSE            -2           1            -3         1.5
#> 2             FALSE            -2           1            -3         1.5

# Split the infectious compartment into symptomatic (I_s) and asymptomatic
# (I_a) infections, with separate intra-household infection probabilities.
make_infection_model(
  transmit(from = "S",
           to = c("I_s", "I_a"),
           source = c("I_s", "I_a"),
           split = "phi"),
  progress(from = "I_s", to = "R", gamma_s = NA),
  progress(from = "I_a", to = "R", gamma_a = NA),
  mult_ih_inf_probs = TRUE)
#>   from  to split_name split_value   source rate_name rate_value
#> 1    S I_s        phi          NA I_s, I_a      <NA>         NA
#> 2    S I_a      1-phi          NA I_s, I_a      <NA>         NA
#> 3  I_s   R       <NA>          NA     NULL   gamma_s         NA
#> 4  I_a   R       <NA>          NA     NULL   gamma_a         NA
#>   mult_ih_inf_probs mult_eh_inf_probs ih_prior_mean ih_prior_sd eh_prior_mean
#> 1              TRUE             FALSE            -3         1.5            -3
#> 2              TRUE             FALSE            -3         1.5            -3
#> 3              TRUE             FALSE            -3         1.5            -3
#> 4              TRUE             FALSE            -3         1.5            -3
#>   eh_prior_sd
#> 1         1.5
#> 2         1.5
#> 3         1.5
#> 4         1.5
```
