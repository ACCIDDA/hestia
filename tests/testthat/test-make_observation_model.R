test_that("can't multiple have observations with same name", {
  expect_error(
    obs_process <- make_observation_model(
      pcr = c("S" = 0.05, "I" = 0.95, "R" = 0.05),
      pcr = c("S" = 0.01, "I" = 0.01, "R" = 0.8)
    )
  )
})

test_that("length of output list equals number of observations", {
  expect_length(
    make_observation_model(
      a = c("S" = 0.05, "I" = 0.95, "R" = 0.05),
      b = c("S" = 0.01, "I" = 0.01, "R" = 0.8),
      c = c("S" = 0.01, "I" = 0.01, "R" = 0.8)
    ),
    3
  )
})

test_that("entry validation rejects bad observation specifications", {
  # No observations supplied
  expect_error(
    make_observation_model(),
    "observation"
  )

  # Unnamed observation specification
  expect_error(
    make_observation_model(c("S" = 0.05, "I" = 0.95, "R" = 0.05)),
    "named"
  )

  # Probability outside [0, 1]
  expect_error(
    make_observation_model(pcr = c("S" = 0.05, "I" = 1.5, "R" = 0.05)),
    "pcr"
  )

  # Detection probabilities must themselves be named by compartment
  expect_error(
    make_observation_model(pcr = c(0.05, 0.95, 0.05)),
    "pcr"
  )
})

test_that("beta_prior accepts shape parameters", {
  prior <- beta_prior(shape1 = 9, shape2 = 1)
  expect_s3_class(prior, "hestia_beta_prior")
  expect_equal(unclass(prior), c(shape1 = 9, shape2 = 1))
})

test_that("beta_prior converts mean and standard deviation to shapes", {
  prior <- beta_prior(mean = 0.9, sd = 0.05)
  expect_equal(unclass(prior), c(shape1 = 31.5, shape2 = 3.5))

  # Round trip: the implied mean and SD match the inputs
  a <- prior[["shape1"]]
  b <- prior[["shape2"]]
  expect_equal(a / (a + b), 0.9)
  expect_equal(sqrt(a * b / ((a + b)^2 * (a + b + 1))), 0.05)
})

test_that("beta_prior validates its arguments", {
  expect_error(beta_prior(), "either")
  expect_error(beta_prior(shape1 = 9, shape2 = 1, mean = 0.9), "not both")
  expect_error(beta_prior(shape1 = 9), "shape1")
  expect_error(beta_prior(shape1 = 9, shape2 = 0), "shape1")
  expect_error(beta_prior(shape1 = c(9, 1), shape2 = 1), "shape1")
  expect_error(beta_prior(mean = 0.9), "sd")
  expect_error(beta_prior(mean = 1, sd = 0.1), "mean")
  expect_error(beta_prior(mean = 0, sd = 0.1), "mean")
  expect_error(beta_prior(mean = 0.9, sd = 0), "sd")
  # Largest possible SD for mean 0.9 is sqrt(0.09) = 0.3
  expect_error(beta_prior(mean = 0.9, sd = 0.35), "less than 0.3")
})

test_that("beta_prior warns when a shape parameter is below 1", {
  expect_warning(beta_prior(shape1 = 0.5, shape2 = 2), "below 1")
  expect_warning(beta_prior(mean = 0.9, sd = 0.2), "below 1")
  expect_no_warning(beta_prior(shape1 = 1, shape2 = 1))
})

test_that("estimate_test validates its arguments", {
  sens <- beta_prior(shape1 = 9, shape2 = 1)
  spec <- beta_prior(shape1 = 19, shape2 = 1)
  pcr <- estimate_test(positive = "I", sens = sens, spec = spec)
  expect_s3_class(pcr, "hestia_estimated_test")
  expect_identical(make_observation_model(pcr = pcr)$pcr, pcr)

  expect_error(estimate_test(positive = character(0), sens = sens, spec = spec))
  # Plain c(a, b) vectors are no longer accepted
  expect_error(
    estimate_test(positive = "I", sens = c(9, 1), spec = spec),
    "'sens' must be specified with beta_prior"
  )
  expect_error(
    estimate_test(positive = "I", sens = sens, spec = c(19, 1)),
    "'spec' must be specified with beta_prior"
  )
})

test_that("print methods show shape parameters, mean and SD", {
  expect_output(
    print(beta_prior(shape1 = 9, shape2 = 1)),
    "Beta\\(9, 1\\): mean 0.9, SD 0.0905"
  )
  pcr <- estimate_test(
    positive = c("I", "R"),
    sens = beta_prior(mean = 0.9, sd = 0.05),
    spec = beta_prior(shape1 = 19, shape2 = 1)
  )
  out <- capture.output(print(pcr))
  expect_match(out, "Positive compartments: I, R", all = FALSE)
  expect_match(
    out,
    "Sensitivity prior: +Beta\\(31.5, 3.5\\): mean 0.9, SD 0.05",
    all = FALSE
  )
  expect_match(
    out,
    "Specificity prior: +Beta\\(19, 1\\): mean 0.95, SD 0.0476",
    all = FALSE
  )
})

test_that("stan data matches compartments by name", {
  inf_model <- sir_infection_model()
  data <- sir_subset(2)
  init_probs <- c(1 - 2 * 1e-10, 1e-10, 1e-10)

  ordered <- make_stan_data(
    inf_model,
    sir_observation_model(),
    data,
    init_probs
  )
  reordered <- make_stan_data(
    inf_model,
    make_observation_model(
      pcr = c("R" = 0.05, "S" = 0.05, "I" = 0.95),
      igg = c("I" = 0.01, "R" = 0.8, "S" = 0.01)
    ),
    data,
    init_probs
  )
  expect_equal(reordered$obs_fixed, ordered$obs_fixed)
  expect_equal(ordered$obs_fixed[1, 2, ], c(0.05, 0.95, 0.05))

  # Compartment names must match the infection model
  expect_error(
    make_stan_data(
      inf_model,
      make_observation_model(pcr = c("S" = 0.05, "I" = 0.95, "X" = 0.05)),
      data,
      init_probs
    ),
    "each compartment"
  )
})

test_that("stan data sets up estimated sensitivity and specificity", {
  inf_model <- sir_infection_model()
  data <- sir_subset(2)
  init_probs <- c(1 - 2 * 1e-10, 1e-10, 1e-10)

  dat_stan <- make_stan_data(
    inf_model,
    make_observation_model(
      pcr = estimate_test(
        positive = "I",
        sens = beta_prior(shape1 = 9, shape2 = 1),
        spec = beta_prior(shape1 = 19, shape2 = 1)
      ),
      igg = c("S" = 0.01, "I" = 0.01, "R" = 0.8)
    ),
    data,
    init_probs
  )

  expect_equal(dat_stan$n_est, 1)
  expect_equal(as.vector(dat_stan$est_test), 1)
  expect_equal(dat_stan$pos_state, matrix(c(0, 1, 0), nrow = 1))
  expect_equal(unname(dat_stan$se_prior[1, ]), c(9, 1))
  expect_equal(unname(dat_stan$sp_prior[1, ]), c(19, 1))
  expect_equal(dat_stan$obs_fixed[2, 2, ], c(0.01, 0.01, 0.8))

  # Inits start at the prior means, inside the sens > 1 - spec region
  init <- init_obs_params(dat_stan)
  expect_equal(as.vector(init$spec), 0.95)
  expect_equal(as.vector(init$sens), 0.9)

  # Positive compartments must be some, but not all, of the compartments
  for (positive in list("X", c("S", "I", "R"))) {
    expect_error(
      make_stan_data(
        inf_model,
        make_observation_model(
          pcr = estimate_test(
            positive = positive,
            sens = beta_prior(shape1 = 9, shape2 = 1),
            spec = beta_prior(shape1 = 19, shape2 = 1)
          )
        ),
        data,
        init_probs
      ),
      "not all"
    )
  }
})
