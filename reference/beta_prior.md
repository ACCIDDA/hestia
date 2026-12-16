# Beta Prior Specification

Specifies a Beta prior, for use as the sensitivity or specificity prior
in
[estimate_test](https://accidda.github.io/hestia/reference/estimate_test.md).
Give either the shape parameters (`shape1` and `shape2`) or the mean and
standard deviation (`mean` and `sd`), not both. A mean \\m\\ and
standard deviation \\s\\ are converted to shape parameters with \\k =
m(1 - m) / s^2 - 1\\, `shape1` \\= mk\\ and `shape2` \\= (1 - m)k\\. A
warning is given if either shape parameter is below 1, because the
density is then unbounded at 0 or 1.

## Usage

``` r
beta_prior(shape1 = NULL, shape2 = NULL, mean = NULL, sd = NULL)
```

## Arguments

- shape1, shape2:

  Positive numbers giving the shape parameters of the Beta distribution.

- mean:

  Number strictly between 0 and 1 giving the mean of the Beta
  distribution.

- sd:

  Positive number giving the standard deviation of the Beta
  distribution. It must be less than `sqrt(mean * (1 - mean))`.

## Value

A numeric vector `c(shape1, shape2)` of class `hestia_beta_prior`.

## Examples

``` r
beta_prior(shape1 = 9, shape2 = 1)
#> <hestia beta prior> Beta(9, 1): mean 0.9, SD 0.0905 
beta_prior(mean = 0.9, sd = 0.05)
#> <hestia beta prior> Beta(31.5, 3.5): mean 0.9, SD 0.05 
```
