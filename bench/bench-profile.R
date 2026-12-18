# Profile the forward algorithm: time spent in each section of the likelihood.
#
# Runs the profiling copy bench/stan/profile/hmm.stan, which wraps sections of
# the forward algorithm in Stan profile() statements, through CmdStan, and
# reports the time in each section as a share of the total. Use it to decide
# where model changes are worth making; use bench/bench-grad.R to measure them.
#
# Requires cmdstanr and a CmdStan installation (cmdstanr::install_cmdstan()).
# rstan compiles profile() statements but cannot report their timings.
#
# Run from the package root as `Rscript bench/bench-profile.R [--key=value ...]`.
# All arguments are optional: --workloads (default sir_100 and siir_100; only
# the hmm.stan families sir and siir), --warmup and --sampling (default 50
# iterations each), --seed and --draws.
#
# Each workload is one short single-chain run started at a bundled posterior
# draw. Section times accumulate over every gradient evaluation in the run, so
# the shares are what matters, not the absolute times. Profile blocks add their
# own overhead to small sections; compare the profiling copy with the
# production model in bench/bench-grad.R to see how much.
#
# Sections (nested ones are indented):
#   priors              prior statements in the model block
#   base_trans          parameter-only parts of the transition matrix, once
#                       per log-density evaluation
#   likelihood          reduce_sum over households
#     forward_algorithm   hh_logalpha() for one household
#       hh_subset           copy the household's observations
#       t1_init             first time step
#       obs_lookup          observation probabilities for a participant-day
#       infection_prob      probability of avoiding infection in the household
#       dynamic_cols        set and finish the transition-matrix columns that
#                           depend on household state (infection columns)
#       forward_update      matrix-vector update and softmax
#     hh_llik             household log-likelihood from logalpha

source(file.path("bench", "R", "common.R"))
assert_pkg_root()

if (!requireNamespace("cmdstanr", quietly = TRUE)) {
  stop(
    "bench-profile.R needs cmdstanr and CmdStan. Install them with\n",
    "  install.packages('cmdstanr', repos = c('https://stan-dev.r-universe.dev',",
    " getOption('repos')))\n",
    "  cmdstanr::install_cmdstan()",
    call. = FALSE
  )
}

opts <- parse_args(list(
  workloads = "sir_100,siir_100",
  warmup = "50",
  sampling = "50",
  seed = "1",
  draws = "10"
))

load_hestia()
meta <- run_metadata()

stan_file <- file.path("bench", "stan", "profile", "hmm.stan")
exe_dir <- file.path("bench", ".cache", "cmdstan")
dir.create(exe_dir, showWarnings = FALSE, recursive = TRUE)
mod <- cmdstanr::cmdstan_model(stan_file, dir = exe_dir)

results <- list()
for (wname in split_csv(opts$workloads)) {
  w <- get_workload(wname, n_draws = as.integer(opts$draws))
  if (w$model != "hmm") {
    cat(sprintf(
      "%s: skipped (the profiling copy covers hmm.stan only)\n",
      wname
    ))
    next
  }

  # make_stan_data() returns some elements (y, trans_index, mult_index) as data
  # frames. rstan coerces them; cmdstanr needs plain matrices.
  stan_data <- lapply(w$stan_data, function(x) {
    if (is.data.frame(x)) as.matrix(x) else x
  })

  fit <- mod$sample(
    data = stan_data,
    init = list(w$pars[[1]]),
    chains = 1,
    iter_warmup = as.integer(opts$warmup),
    iter_sampling = as.integer(opts$sampling),
    seed = as.integer(opts$seed),
    refresh = 0,
    show_messages = FALSE
  )
  prof <- fit$profiles()[[1]]
  prof <- stats::aggregate(
    cbind(total_time, forward_time, reverse_time, autodiff_calls) ~ name,
    data = prof,
    FUN = sum
  )
  # Top-level sections only; the rest are nested inside "likelihood"
  total <- sum(prof$total_time[
    prof$name %in% c("priors", "base_trans", "likelihood")
  ])
  prof$share_pct <- 100 * prof$total_time / total
  prof <- prof[order(-prof$total_time), ]

  cat(sprintf(
    "\n%s (%d households, %d observations)\n",
    wname,
    w$n_hh,
    w$n_obs
  ))
  print(
    data.frame(
      section = prof$name,
      total_s = round(prof$total_time, 3),
      share_pct = round(prof$share_pct, 1),
      calls = prof$autodiff_calls
    ),
    row.names = FALSE
  )

  results[[length(results) + 1]] <- data.frame(
    workload = wname,
    n_hh = w$n_hh,
    n_obs = w$n_obs,
    section = prof$name,
    total_s = prof$total_time,
    forward_s = prof$forward_time,
    reverse_s = prof$reverse_time,
    autodiff_calls = prof$autodiff_calls,
    share_pct = prof$share_pct,
    warmup = as.integer(opts$warmup),
    sampling = as.integer(opts$sampling),
    as.data.frame(meta)
  )
}

if (length(results) > 0) {
  out <- do.call(rbind, results)
  dir.create(file.path("bench", "results"), showWarnings = FALSE)
  path <- file.path(
    "bench",
    "results",
    paste0("profile-", format(Sys.time(), "%Y%m%d-%H%M%S"), ".csv")
  )
  utils::write.csv(out, path, row.names = FALSE)
  cat("\nWrote ", path, "\n", sep = "")
}
