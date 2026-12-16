# Tests for normal_prior() and the normal priors on the household infection
# probabilities (make_infection_model()) and covariate slopes (run_model()).
# None of these fit a model.

test_that("normal_prior returns mean and sd", {
  prior <- normal_prior(mean = -3, sd = 1.5)
  expect_s3_class(prior, "hestia_normal_prior")
  expect_equal(unclass(prior), c(mean = -3, sd = 1.5))
})

test_that("normal_prior validates its arguments", {
  expect_error(normal_prior(mean = "a", sd = 1), "mean")
  expect_error(normal_prior(mean = c(0, 1), sd = 1), "mean")
  expect_error(normal_prior(mean = Inf, sd = 1), "mean")
  expect_error(normal_prior(mean = NA_real_, sd = 1), "mean")
  expect_error(normal_prior(mean = 0, sd = 0), "sd")
  expect_error(normal_prior(mean = 0, sd = -1), "sd")
  expect_error(normal_prior(mean = 0, sd = Inf), "sd")
  expect_error(normal_prior(mean = 0), "sd")
})

test_that("normal_prior prints both implied scales", {
  out <- capture.output(print(normal_prior(mean = 0, sd = 1)))
  expect_match(out[1], "Normal(0, 1) on the logit scale", fixed = TRUE)
  # The 95% interval on the logit scale is 0 +/- 1.96. plogis(-1.96) and
  # plogis(1.96) round to 0.123 and 0.877; exp(-1.96) and exp(1.96) round to
  # 0.141 and 7.1.
  expect_match(
    out[2],
    "infection probability: median 0.5, 95% interval 0.123 to 0.877",
    fixed = TRUE
  )
  expect_match(
    out[3],
    "covariate odds ratio:   median 1, 95% interval 0.141 to 7.1",
    fixed = TRUE
  )
})

test_that("make_infection_model stores default intercept priors", {
  inf_model <- sir_infection_model()
  expect_equal(unique(inf_model$ih_prior_mean), -3)
  expect_equal(unique(inf_model$ih_prior_sd), 1.5)
  expect_equal(unique(inf_model$eh_prior_mean), -3)
  expect_equal(unique(inf_model$eh_prior_sd), 1.5)

  td <- get_transmission_details(inf_model)
  expect_equal(td$ih_prior, c(mean = -3, sd = 1.5))
  expect_equal(td$eh_prior, c(mean = -3, sd = 1.5))
})

test_that("make_infection_model stores custom intercept priors", {
  inf_model <- make_infection_model(
    transmit(from = "S", to = "I"),
    progress(from = "I", to = "R", gamma = NA),
    ih_prior = normal_prior(mean = -2, sd = 1),
    eh_prior = normal_prior(mean = -4, sd = 0.5)
  )
  td <- get_transmission_details(inf_model)
  expect_equal(td$ih_prior, c(mean = -2, sd = 1))
  expect_equal(td$eh_prior, c(mean = -4, sd = 0.5))
})

test_that("make_infection_model requires normal_prior() intercept priors", {
  expect_error(
    make_infection_model(
      transmit(from = "S", to = "I"),
      progress(from = "I", to = "R", gamma = NA),
      ih_prior = c(-3, 1.5)
    ),
    "'ih_prior' must be specified with normal_prior"
  )
  expect_error(
    make_infection_model(
      transmit(from = "S", to = "I"),
      progress(from = "I", to = "R", gamma = NA),
      eh_prior = c(-3, 1.5)
    ),
    "'eh_prior' must be specified with normal_prior"
  )
})

test_that("make_infection_model warns about wide intercept priors", {
  expect_warning(
    make_infection_model(
      transmit(from = "S", to = "I"),
      progress(from = "I", to = "R", gamma = NA),
      ih_prior = normal_prior(mean = -3, sd = 3)
    ),
    "'ih_prior'.*above 1.5"
  )
  expect_warning(
    make_infection_model(
      transmit(from = "S", to = "I"),
      progress(from = "I", to = "R", gamma = NA),
      eh_prior = normal_prior(mean = -3, sd = 1.6)
    ),
    "'eh_prior'.*above 1.5"
  )
  # The defaults (sd = 1.5) do not warn
  expect_no_warning(sir_infection_model())
})

test_that("models without prior columns fall back to the default", {
  inf_model <- sir_infection_model()
  prior_cols <- c(
    "ih_prior_mean",
    "ih_prior_sd",
    "eh_prior_mean",
    "eh_prior_sd"
  )
  inf_model[prior_cols] <- NULL
  td <- get_transmission_details(inf_model)
  expect_equal(td$ih_prior, c(mean = -3, sd = 1.5))
  expect_equal(td$eh_prior, c(mean = -3, sd = 1.5))
})

test_that("stan data carries the intercept priors", {
  inf_model <- make_infection_model(
    transmit(from = "S", to = "I"),
    progress(from = "I", to = "R", gamma = NA),
    ih_prior = normal_prior(mean = -2, sd = 1)
  )
  dat_stan <- make_stan_data(
    inf_model,
    sir_observation_model(),
    sir_subset(2),
    c(1 - 2 * 1e-10, 1e-10, 1e-10)
  )
  expect_equal(dat_stan$ih_prior, c(-2, 1))
  expect_equal(dat_stan$eh_prior, c(-3, 1.5))
  # Slope priors are only passed when covariates are used
  expect_null(dat_stan$ih_cov_prior)
  expect_null(dat_stan$eh_cov_prior)
})

test_that("stan data carries the covariate slope priors", {
  data_sub <- sir_cov$observations[sir_cov$observations$hh_id <= 3, ]
  cov_sub <- sir_cov$covariates[1:7, ]
  init_probs <- c(1 - 2 * 1e-10, 1e-10, 1e-10)

  dat_stan <- make_stan_data(
    sir_infection_model(),
    sir_observation_model(),
    data_sub,
    init_probs,
    ih_cov = cov_sub,
    eh_cov = cov_sub
  )
  expect_equal(dat_stan$ih_cov_prior, c(0, 2))
  expect_equal(dat_stan$eh_cov_prior, c(0, 2))

  dat_stan <- make_stan_data(
    sir_infection_model(),
    sir_observation_model(),
    data_sub,
    init_probs,
    ih_cov = cov_sub,
    eh_cov = cov_sub,
    ih_cov_prior = normal_prior(mean = 0.5, sd = 1),
    eh_cov_prior = normal_prior(mean = -0.5, sd = 0.5)
  )
  expect_equal(dat_stan$ih_cov_prior, c(0.5, 1))
  expect_equal(dat_stan$eh_cov_prior, c(-0.5, 0.5))

  expect_error(
    make_stan_data(
      sir_infection_model(),
      sir_observation_model(),
      data_sub,
      init_probs,
      ih_cov = cov_sub,
      eh_cov = cov_sub,
      ih_cov_prior = c(0, 2)
    ),
    "'ih_cov_prior' must be specified with normal_prior"
  )
})

test_that("run_model warns that slope priors without covariates are ignored", {
  # t_start after the data makes make_stan_data() stop before any fitting
  expect_warning(
    expect_error(
      run_model(
        sir_infection_model(),
        sir_observation_model(),
        sir_subset(2),
        c(1 - 2 * 1e-10, 1e-10, 1e-10),
        t_start = 1000,
        ih_cov_prior = normal_prior(mean = 0, sd = 1)
      ),
      "start time"
    ),
    "ignored because no covariates"
  )
})
