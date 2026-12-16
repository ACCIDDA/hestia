# Normal Prior Specification

Specifies a normal prior on the logit scale, for the household infection
probabilities (`ih_prior` and `eh_prior` in
[make_infection_model](https://accidda.github.io/hestia/reference/make_infection_model.md))
and the covariate slopes (`ih_cov_prior` and `eh_cov_prior` in
[run_model](https://accidda.github.io/hestia/reference/run_model.md)).

For an infection probability the prior is on the logit of the
probability. With covariates it is the prior on the intercept, the logit
probability when all covariates are 0. For a covariate slope it is the
prior on the log odds ratio for a one-unit increase in the covariate.
Printing the prior shows what it implies on both of these scales.

## Usage

``` r
normal_prior(mean, sd)
```

## Arguments

- mean:

  Single finite number giving the mean of the normal distribution.

- sd:

  Single finite positive number giving the standard deviation of the
  normal distribution.

## Value

A numeric vector `c(mean, sd)` of class `hestia_normal_prior`.

## Examples

``` r
# Default prior on the household infection probabilities
normal_prior(mean = -3, sd = 1.5)
#> <hestia normal prior> Normal(-3, 1.5) on the logit scale
#>   As an infection probability: median 0.0474, 95% interval 0.00263 to 0.485
#>   As a covariate odds ratio:   median 0.0498, 95% interval 0.00263 to 0.942

# Default prior on the covariate slopes
normal_prior(mean = 0, sd = 2)
#> <hestia normal prior> Normal(0, 2) on the logit scale
#>   As an infection probability: median 0.5, 95% interval 0.0195 to 0.981
#>   As a covariate odds ratio:   median 1, 95% interval 0.0198 to 50.4
```
