# Estimate Test Sensitivity and Specificity

Specifies an observation type whose sensitivity and specificity are
estimated rather than fixed, for use in
[make_observation_model](https://accidda.github.io/hestia/reference/make_observation_model.md).
Compartments in `positive` give a positive result with probability equal
to the sensitivity, and all other compartments with probability one
minus the specificity. Sensitivity is constrained to exceed one minus
specificity, which rules out the mirror-image solution in which the test
is read the wrong way round.

## Usage

``` r
estimate_test(positive, sens, spec)
```

## Arguments

- positive:

  Character vector of compartments in which the target is present, so
  the test should be positive.

- sens:

  Beta prior on sensitivity, created with
  [beta_prior](https://accidda.github.io/hestia/reference/beta_prior.md).

- spec:

  Beta prior on specificity, created with
  [beta_prior](https://accidda.github.io/hestia/reference/beta_prior.md).

## Value

A list of class `hestia_estimated_test`.

## Examples

``` r
# Priors given by shape parameters
estimate_test(
  positive = "I",
  sens = beta_prior(shape1 = 9, shape2 = 1),
  spec = beta_prior(shape1 = 19, shape2 = 1)
)
#> <hestia estimated test>
#>   Positive compartments: I 
#>   Sensitivity prior:     Beta(9, 1): mean 0.9, SD 0.0905 
#>   Specificity prior:     Beta(19, 1): mean 0.95, SD 0.0476 

# Priors given by mean and standard deviation
estimate_test(
  positive = "I",
  sens = beta_prior(mean = 0.9, sd = 0.05),
  spec = beta_prior(mean = 0.95, sd = 0.03)
)
#> <hestia estimated test>
#>   Positive compartments: I 
#>   Sensitivity prior:     Beta(31.5, 3.5): mean 0.9, SD 0.05 
#>   Specificity prior:     Beta(49.19, 2.589): mean 0.95, SD 0.03 
```
