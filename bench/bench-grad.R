# Layer A benchmark: time per log-density + gradient evaluation.
#
# Compares a baseline and a candidate version of the hestia Stan models at fixed
# parameter values drawn from the bundled posterior fits. For each workload it
#   1. checks that both versions give the same log density and gradient
#      (the correctness gate), then
#   2. times rstan::grad_log_prob(), interleaving baseline and candidate in a
#      random order each round, and reports the median per-evaluation time and
#      the speedup (baseline / candidate).
#
# Run from the package root as `Rscript bench/bench-grad.R [--key=value ...]`.
# All arguments are optional; see bench/README.md for the full list. The main
# ones are --baseline (default main) and --candidate (default inst/stan), each a
# git ref or a directory holding hmm.stan / hmm_cov.stan, and --workloads
# (default sir_100, siir_100 and sir_cov_100, comma-separated).
#
# Workloads are <family>_<n households> or <family>_all, family one of sir,
# siir, sir_cov. Results print as a table and are written to
# bench/results/grad-<timestamp>.csv. Models are compiled once and cached in
# bench/.cache/. The models are compiled without threading, so reduce_sum runs
# serially: timings are single-threaded.

source(file.path("bench", "R", "common.R"))
assert_pkg_root()

opts <- parse_args(list(
  baseline = "main",
  candidate = "inst/stan",
  workloads = "sir_100,siir_100,sir_cov_100",
  rounds = "15",
  draws = "10",
  `min-batch` = "0.2",
  tol = "1e-8",
  seed = "1"
))
rounds <- as.integer(opts$rounds)
n_draws <- as.integer(opts$draws)
min_batch <- as.numeric(opts$`min-batch`)
tol <- as.numeric(opts$tol)
seed <- as.integer(opts$seed)

load_hestia()
meta <- run_metadata()

cat(sprintf(
  "Layer A: baseline = %s, candidate = %s, %d rounds, %d draws\n\n",
  opts$baseline,
  opts$candidate,
  rounds,
  n_draws
))

results <- list()
for (wname in split_csv(opts$workloads)) {
  w <- get_workload(wname, n_draws = n_draws, seed = seed)
  src <- list(
    baseline = resolve_stan_source(opts$baseline, w$model),
    candidate = resolve_stan_source(opts$candidate, w$model)
  )
  if (is.null(src$baseline) || is.null(src$candidate)) {
    cat(sprintf(
      "%s: skipped (no %s.stan in one of the sources)\n",
      wname,
      w$model
    ))
    next
  }

  fits <- lapply(src, function(s) instantiate(compile_cached(s$path), w))
  upars <- lapply(fits, unconstrained_pars, workload = w)

  # Correctness gate, at the baseline's unconstrained values (the parameter
  # transforms are the same in both unless the candidate reparameterises, in
  # which case the gate fails by design and Layer B is the right tool).
  gate <- compare_grads(
    eval_grads(fits$baseline, upars$baseline),
    eval_grads(fits$candidate, upars$baseline),
    tol
  )

  # Warm up, then size batches using the slower of the two versions.
  for (v in names(fits)) {
    eval_grads(fits[[v]], upars[[v]])
  }
  reps <- min(vapply(
    names(fits),
    function(v) {
      calibrate_reps(fits[[v]], upars[[v]], min_batch)
    },
    integer(1)
  ))

  set.seed(seed)
  times <- list(baseline = numeric(0), candidate = numeric(0))
  for (r in seq_len(rounds)) {
    for (v in sample(names(fits))) {
      times[[v]] <- c(times[[v]], time_batch(fits[[v]], upars[[v]], reps))
    }
  }

  med <- vapply(times, stats::median, numeric(1))
  for (v in names(fits)) {
    results[[length(results) + 1]] <- data.frame(
      workload = wname,
      n_hh = w$n_hh,
      n_obs = w$n_obs,
      version = v,
      source = src[[v]]$label,
      model_key = substr(model_key(src[[v]]$path), 1, 8),
      median_ms = 1000 * med[[v]],
      q25_ms = 1000 * unname(stats::quantile(times[[v]], 0.25)),
      q75_ms = 1000 * unname(stats::quantile(times[[v]], 0.75)),
      speedup = med[["baseline"]] / med[[v]],
      gate_pass = gate$pass,
      max_lp_rel_diff = gate$max_lp_diff,
      max_grad_rel_diff = gate$max_grad_diff,
      gate_note = gate$note,
      rounds = rounds,
      draws = n_draws,
      evals_per_batch = reps * n_draws,
      as.data.frame(meta)
    )
  }

  cat(sprintf(
    "%-14s baseline %9.3f ms  candidate %9.3f ms  speedup %5.2fx  gate %s (lp %.1e, grad %.1e)%s\n",
    wname,
    1000 * med[["baseline"]],
    1000 * med[["candidate"]],
    med[["baseline"]] / med[["candidate"]],
    if (gate$pass) "PASS" else "FAIL",
    gate$max_lp_diff,
    gate$max_grad_diff,
    if (nzchar(gate$note)) paste0(" [", gate$note, "]") else ""
  ))
}

if (length(results) > 0) {
  out <- do.call(rbind, results)
  dir.create(file.path("bench", "results"), showWarnings = FALSE)
  path <- file.path(
    "bench",
    "results",
    paste0("grad-", format(Sys.time(), "%Y%m%d-%H%M%S"), ".csv")
  )
  utils::write.csv(out, path, row.names = FALSE)
  cat("\nWrote ", path, "\n", sep = "")
}
