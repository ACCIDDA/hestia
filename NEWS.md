# hestia (development version)

* New `estimate_test()` lets `make_observation_model()` estimate a test's
  sensitivity and specificity instead of fixing them. Give the compartments in
  which the test should be positive, and Beta priors on sensitivity (`sens`)
  and specificity (`spec`). Sensitivity is constrained to exceed one minus
  specificity. Posterior draws are returned as `sens_<test>` and `spec_<test>`.
* New `beta_prior()` specifies the Beta priors for `estimate_test()`, either
  by shape parameters (`shape1`, `shape2`) or by mean and standard deviation
  (`mean`, `sd`). It warns when a shape parameter is below 1, and printing a
  prior or an `estimate_test()` specification shows both forms.
* New `normal_prior()` specifies normal priors on the logit scale. Set the
  priors on the intra- and extra-household infection probabilities with the new
  `ih_prior` and `eh_prior` arguments of `make_infection_model()`, and the
  priors on covariate slopes with the new `ih_cov_prior` and `eh_cov_prior`
  arguments of `run_model()`. `make_infection_model()` warns when an
  infection probability prior has a standard deviation above 1.5.
* The default priors have changed. The logit infection probabilities now have
  Normal(-3, 1.5) priors (previously Normal(-3, 3)), and the covariate slopes
  have Normal(0, 2) priors (previously Normal(0, 3)). Fits with default
  priors will differ from earlier versions.
* `run_model()` is faster: each log-density evaluation now takes about 20–35%
  less time (1.26–1.55 times faster in benchmarks), with the largest gains
  for models with competing transitions. The parts of the transition matrix
  that depend only on the parameters are now built once per evaluation rather
  than for every participant on every day. The likelihood itself is
  unchanged, so fits target the same posterior as before, though seeded runs
  may not reproduce earlier draws exactly because of floating-point rounding.

# hestia 0.1.0

* Stan fitting and draw extraction now use `flexstanr`. Configure automatic,
  scheduler-aware within-chain threading with
  `stan_options(threading = TRUE)`.
* First release.
* Fit Bayesian compartmental infection models from individual-level outcome
  data, using Stan via 'rstan'. Models are composed from an infection process
  and an observation process and fit with a single call.
* Infection-process building blocks: `transmit()` and `progress()` define
  transitions, assembled with `make_infection_model()`. Susceptible-infected-
  recovered (SIR), split symptomatic/asymptomatic (SIIR), and similar
  multi-compartment structures are supported.
* `make_observation_model()` defines the observation process (per-compartment
  detection probabilities for one or more tests).
* `run_model()` fits the assembled model to the data and returns posterior
  draws on the natural (model) scale.
* `get_transmission_details()` exposes the parameter structure of an infection
  model.
* Bundled simulated datasets and fitted-draw fixtures for examples and the
  vignettes: `sir`, `sir_cov`, `siir`, and the `sir_res`, `sir_cov_res`,
  `siir_res` posterior draws.
* Vignettes: "SIR" and "multiple infection compartments".
