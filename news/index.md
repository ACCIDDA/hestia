# Changelog

## hestia (development version)

- New
  [`estimate_test()`](https://accidda.github.io/hestia/reference/estimate_test.md)
  lets
  [`make_observation_model()`](https://accidda.github.io/hestia/reference/make_observation_model.md)
  estimate a test’s sensitivity and specificity instead of fixing them.
  Give the compartments in which the test should be positive, and Beta
  priors on sensitivity (`sens`) and specificity (`spec`). Sensitivity
  is constrained to exceed one minus specificity. Posterior draws are
  returned as `sens_<test>` and `spec_<test>`.
- New
  [`beta_prior()`](https://accidda.github.io/hestia/reference/beta_prior.md)
  specifies the Beta priors for
  [`estimate_test()`](https://accidda.github.io/hestia/reference/estimate_test.md),
  either by shape parameters (`shape1`, `shape2`) or by mean and
  standard deviation (`mean`, `sd`). It warns when a shape parameter is
  below 1, and printing a prior or an
  [`estimate_test()`](https://accidda.github.io/hestia/reference/estimate_test.md)
  specification shows both forms.
- New
  [`normal_prior()`](https://accidda.github.io/hestia/reference/normal_prior.md)
  specifies normal priors on the logit scale. Set the priors on the
  intra- and extra-household infection probabilities with the new
  `ih_prior` and `eh_prior` arguments of
  [`make_infection_model()`](https://accidda.github.io/hestia/reference/make_infection_model.md),
  and the priors on covariate slopes with the new `ih_cov_prior` and
  `eh_cov_prior` arguments of
  [`run_model()`](https://accidda.github.io/hestia/reference/run_model.md).
  [`make_infection_model()`](https://accidda.github.io/hestia/reference/make_infection_model.md)
  warns when an infection probability prior has a standard deviation
  above 1.5.
- The default priors have changed. The logit infection probabilities now
  have Normal(-3, 1.5) priors (previously Normal(-3, 3)), and the
  covariate slopes have Normal(0, 2) priors (previously Normal(0, 3)).
  Fits with default priors will differ from earlier versions.

## hestia 0.1.0

CRAN release: 2026-10-20

- Stan fitting and draw extraction now use `flexstanr`. Configure
  automatic, scheduler-aware within-chain threading with
  `stan_options(threading = TRUE)`.
- First release.
- Fit Bayesian compartmental infection models from individual-level
  outcome data, using Stan via ‘rstan’. Models are composed from an
  infection process and an observation process and fit with a single
  call.
- Infection-process building blocks:
  [`transmit()`](https://accidda.github.io/hestia/reference/transmit.md)
  and
  [`progress()`](https://accidda.github.io/hestia/reference/progress.md)
  define transitions, assembled with
  [`make_infection_model()`](https://accidda.github.io/hestia/reference/make_infection_model.md).
  Susceptible-infected- recovered (SIR), split symptomatic/asymptomatic
  (SIIR), and similar multi-compartment structures are supported.
- [`make_observation_model()`](https://accidda.github.io/hestia/reference/make_observation_model.md)
  defines the observation process (per-compartment detection
  probabilities for one or more tests).
- [`run_model()`](https://accidda.github.io/hestia/reference/run_model.md)
  fits the assembled model to the data and returns posterior draws on
  the natural (model) scale.
- [`get_transmission_details()`](https://accidda.github.io/hestia/reference/get_transmission_details.md)
  exposes the parameter structure of an infection model.
- Bundled simulated datasets and fitted-draw fixtures for examples and
  the vignettes: `sir`, `sir_cov`, `siir`, and the `sir_res`,
  `sir_cov_res`, `siir_res` posterior draws.
- Vignettes: “SIR” and “multiple infection compartments”.
