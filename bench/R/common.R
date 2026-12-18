# Shared helpers for the hestia benchmarks in bench/. See bench/README.md.
#
# Run every bench script from the package root, e.g.
#   Rscript bench/bench-grad.R --candidate=inst/stan
# The scripts source this file, which loads the package from source with
# pkgload so the internal make_stan_data() and the data-raw recipes are
# available.

# ---- Setup -------------------------------------------------------------------

#' Stop unless the working directory is the package root.
#' @noRd
assert_pkg_root <- function() {
  ok <- file.exists("DESCRIPTION") &&
    dir.exists("bench") &&
    any(grepl("^Package: hestia", readLines("DESCRIPTION", n = 1)))
  if (!ok) {
    stop("Run the bench scripts from the hestia package root.", call. = FALSE)
  }
}

#' Load hestia from source (for make_stan_data() and the bundled data) and the
#' data-raw recipes. compile = FALSE: the benchmarks compile their own copies
#' of the Stan models, so the package's own DLL is never rebuilt here.
#' @noRd
load_hestia <- function() {
  suppressMessages(pkgload::load_all(
    ".",
    compile = FALSE,
    export_all = TRUE,
    quiet = TRUE
  ))
  source(file.path("data-raw", "recipes.R"), local = globalenv())
  invisible(TRUE)
}

#' Parse `--key=value` command-line arguments into a named list, filling in
#' defaults. Unknown keys are an error so typos don't silently use a default.
#' @noRd
parse_args <- function(defaults, args = commandArgs(trailingOnly = TRUE)) {
  out <- defaults
  for (a in args) {
    m <- regmatches(a, regexec("^--([^=]+)=(.*)$", a))[[1]]
    if (length(m) != 3) {
      stop("Arguments must look like --key=value, got: ", a, call. = FALSE)
    }
    if (!m[2] %in% names(defaults)) {
      stop(
        "Unknown argument --",
        m[2],
        ". Known: ",
        paste0("--", names(defaults), collapse = ", "),
        call. = FALSE
      )
    }
    out[[m[2]]] <- m[3]
  }
  out
}

split_csv <- function(x) trimws(strsplit(x, ",", fixed = TRUE)[[1]])

# ---- Stan model sources and compilation ---------------------------------------

#' Resolve one Stan model (`model` is "hmm" or "hmm_cov") from a source spec.
#'
#' `spec` is either a directory containing `<model>.stan` (e.g. "inst/stan",
#' "bench/stan/profile") or a git ref (e.g. "main", "HEAD~1", a SHA), in which
#' case inst/stan/<model>.stan is read from that ref. Returns NULL if the source
#' has no such model, otherwise a list with the path of a file holding the
#' model code and a short label.
#' @noRd
resolve_stan_source <- function(spec, model) {
  fname <- paste0(model, ".stan")
  if (dir.exists(spec)) {
    path <- file.path(spec, fname)
    if (!file.exists(path)) {
      return(NULL)
    }
    return(list(path = path, label = spec))
  }
  code <- suppressWarnings(system2(
    "git",
    c("show", shQuote(paste0(spec, ":inst/stan/", fname))),
    stdout = TRUE,
    stderr = FALSE
  ))
  status <- attr(code, "status")
  if (!is.null(status) && status != 0) {
    stop(
      "'",
      spec,
      "' is neither a directory nor a git ref with inst/stan/",
      fname,
      call. = FALSE
    )
  }
  path <- file.path(
    tempdir(),
    paste0(gsub("[^A-Za-z0-9]", "_", spec), "_", fname)
  )
  writeLines(code, path)
  list(path = path, label = paste0("git:", spec))
}

#' Hash of the model code (line endings normalised) plus the rstan and
#' StanHeaders versions, used as the compile-cache key.
#' @noRd
model_key <- function(path) {
  code <- gsub("\r", "", readLines(path, warn = FALSE), fixed = TRUE)
  tmp <- tempfile(fileext = ".txt")
  writeLines(
    c(
      code,
      as.character(utils::packageVersion("rstan")),
      as.character(utils::packageVersion("StanHeaders"))
    ),
    tmp
  )
  unname(tools::md5sum(tmp))
}

# Models already compiled or loaded in this R session, by model_key(). rstan
# cannot attach a second copy of a model's DLL in one session, so a model is
# read from the disk cache at most once per session and reused from here.
session_models <- new.env(parent = emptyenv())

#' Compile a Stan model with rstan, caching the compiled model under
#' bench/.cache/ keyed by model_key(), so unchanged models are never
#' recompiled. Compiling one of the hestia models takes several minutes.
#' @noRd
compile_cached <- function(path) {
  key <- model_key(path)
  if (exists(key, envir = session_models, inherits = FALSE)) {
    return(get(key, envir = session_models, inherits = FALSE))
  }
  cache_dir <- file.path("bench", ".cache")
  cache <- file.path(cache_dir, paste0(key, ".rds"))
  if (file.exists(cache)) {
    sm <- readRDS(cache)
    assign(key, sm, envir = session_models)
    return(sm)
  }
  message(
    "Compiling ",
    path,
    " (cache key ",
    substr(key, 1, 8),
    "); this takes several minutes..."
  )
  sm <- rstan::stan_model(
    file = path,
    model_name = paste0("bench_", substr(key, 1, 8))
  )
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(sm, cache)
  assign(key, sm, envir = session_models)
  sm
}

# ---- Workloads ----------------------------------------------------------------

#' Benchmark-only recipe with competing transitions, for model branches the
#' bundled recipes don't reach. S has an infection exit (S -> I) and a
#' non-infection exit (S -> R, rate nu), so its column of the transition matrix
#' depends on household state AND has competing transitions; I has two
#' non-infection exits (recovery gamma, death mu), so its column competes but
#' depends only on parameters. It reuses the `sir` observations: the model need
#' not fit them, because the benchmarks compare versions of the model at the
#' same parameter values.
#' @noRd
build_compete_spec <- function() {
  list(
    inf_model = make_infection_model(
      transmit(from = "S", to = "I"),
      progress(from = "S", to = "R", nu = NA),
      progress(from = "I", to = "R", gamma = NA),
      progress(from = "I", to = "D", mu = NA)
    ),
    obs_model = make_observation_model(
      pcr = c("S" = 0.05, "I" = 0.95, "R" = 0.05, "D" = 0.05),
      igg = c("S" = 0.01, "I" = 0.01, "R" = 0.8, "D" = 0.01)
    ),
    data = sir,
    init_probs = c(1 - 3 * 1e-10, 1e-10, 1e-10, 1e-10)
  )
}

#' build_compete_spec() on the `sir_cov` observations and covariates, for the
#' covariate model (hmm_cov.stan).
#' @noRd
build_compete_cov_spec <- function() {
  spec <- build_compete_spec()
  spec$data <- sir_cov$observations
  spec$ih_cov <- sir_cov$covariates
  spec$eh_cov <- sir_cov$covariates
  spec
}

#' Random parameter sets in plausible ranges, for workload families with no
#' bundled fit: infection probabilities around the bundled fits' values, and
#' transition probabilities and multipliers between 0.01 and 0.2.
#' @noRd
random_stan_pars <- function(dat, cov = FALSE) {
  q <- function(n, lo, hi) array(stats::qlogis(stats::runif(n, lo, hi)))
  pars <- list(
    beta0_eh = q(dat$n_eh_inf_prob, 0.005, 0.02),
    beta0_ih = q(dat$n_ih_inf_prob, 0.05, 0.2),
    logit_params = q(dat$n_params, 0.01, 0.2),
    logit_mult_params = q(dat$n_mult_params, 0.01, 0.2),
    spec = array(numeric(0)),
    sens = array(numeric(0))
  )
  if (cov) {
    # Covariate slopes (log odds ratios) of modest size
    pars$beta_eh <- array(stats::rnorm(dat$k_eh, 0, 0.3))
    pars$beta_ih <- array(stats::rnorm(dat$k_ih, 0, 0.3))
  }
  pars
}

# Each workload family pairs a recipe with the Stan model it uses and the
# bundled fit whose posterior draws supply realistic parameter values (NULL:
# random_stan_pars()).
workload_families <- list(
  sir = list(
    recipe = "build_sir_res_spec",
    fit = "sir_res",
    model = "hmm",
    cov = FALSE
  ),
  siir = list(
    recipe = "build_siir_res_spec",
    fit = "siir_res",
    model = "hmm",
    cov = FALSE
  ),
  sir_cov = list(
    recipe = "build_sir_cov_res_spec",
    fit = "sir_cov_res",
    model = "hmm_cov",
    cov = TRUE
  ),
  compete = list(
    recipe = "build_compete_spec",
    fit = NULL,
    model = "hmm",
    cov = FALSE
  ),
  compete_cov = list(
    recipe = "build_compete_cov_spec",
    fit = NULL,
    model = "hmm_cov",
    cov = TRUE
  )
)

#' Parse a workload name such as "sir_100", "siir_25" or "sir_cov_all" into its
#' family and household count (NA for "all").
#' @noRd
parse_workload <- function(name) {
  m <- regmatches(name, regexec("^(.+)_([0-9]+|all)$", name))[[1]]
  if (length(m) != 3 || !m[2] %in% names(workload_families)) {
    stop(
      "Bad workload '",
      name,
      "'. Use <family>_<n households> or <family>_all, with family one of: ",
      paste(names(workload_families), collapse = ", "),
      call. = FALSE
    )
  }
  list(
    family = m[2],
    n_hh = if (m[3] == "all") NA_integer_ else as.integer(m[3])
  )
}

#' Map one row of a bundled fit's natural-scale draws back to the Stan
#' parameters, inverting rename_chains(): the draws are ordered extra-household
#' probabilities, intra-household probabilities, fitted transition rates,
#' fitted multipliers, then (covariate models) eh and ih coefficients.
#' Probabilities are on the probability scale (logit in Stan) and coefficients
#' on the odds-ratio scale (log in Stan). The bundled fits estimate no test
#' characteristics, so spec and sens are empty.
#' @noRd
draw_to_stan_pars <- function(row, dat, cov) {
  pos <- 0L
  take <- function(k) {
    out <- unname(row[pos + seq_len(k)])
    pos <<- pos + k
    out
  }
  pars <- list()
  pars$beta0_eh <- array(stats::qlogis(take(dat$n_eh_inf_prob)))
  pars$beta0_ih <- array(stats::qlogis(take(dat$n_ih_inf_prob)))
  pars$logit_params <- array(stats::qlogis(take(dat$n_params)))
  pars$logit_mult_params <- array(stats::qlogis(take(dat$n_mult_params)))
  if (cov) {
    pars$beta_eh <- array(log(take(dat$k_eh)))
    pars$beta_ih <- array(log(take(dat$k_ih)))
  }
  if (pos != length(row)) {
    stop(
      "Draw has ",
      length(row),
      " values but the Stan data imply ",
      pos,
      "; the recipe and the bundled fit no longer match.",
      call. = FALSE
    )
  }
  pars$spec <- array(numeric(0))
  pars$sens <- array(numeric(0))
  pars
}

#' Build (or load from bench/.cache/workloads/) a workload: the Stan data for
#' the first n_hh households of a recipe's data, and n_draws parameter sets
#' sampled from the matching bundled fit.
#' @noRd
get_workload <- function(name, n_draws = 10L, seed = 1L) {
  cache_dir <- file.path("bench", ".cache", "workloads")
  cache <- file.path(cache_dir, sprintf("%s_d%d_s%d.rds", name, n_draws, seed))
  if (file.exists(cache)) {
    return(readRDS(cache))
  }

  w <- parse_workload(name)
  fam <- workload_families[[w$family]]
  spec <- get(fam$recipe)()
  data <- spec$data
  n_hh <- if (is.na(w$n_hh)) max(data$hh_id) else w$n_hh
  if (n_hh > max(data$hh_id)) {
    stop(
      "Workload '",
      name,
      "' asks for more households than the data have.",
      call. = FALSE
    )
  }
  # make_stan_data() uses max(hh_id) as the household count, so keep the
  # contiguous ids 1..n_hh (as data-raw/tests/helper-bake.R does).
  data_sub <- data[data$hh_id <= n_hh, ]

  args <- list(
    inf_model = spec$inf_model,
    obs_model = spec$obs_model,
    data = data_sub,
    init_probs = spec$init_probs
  )
  if (fam$cov) {
    # Covariate frames have one row per individual in (hh_id, part_id) order.
    n_ind <- length(unique(paste(data_sub$hh_id, data_sub$part_id)))
    args$ih_cov <- spec$ih_cov[seq_len(n_ind), , drop = FALSE]
    args$eh_cov <- spec$eh_cov[seq_len(n_ind), , drop = FALSE]
  }
  dat <- do.call(make_stan_data, args)
  dat$save_llik <- 0L
  dat$save_states <- 0L

  set.seed(seed)
  if (is.null(fam$fit)) {
    pars <- replicate(
      n_draws,
      random_stan_pars(dat, fam$cov),
      simplify = FALSE
    )
  } else {
    fit_draws <- posterior::as_draws_matrix(get(fam$fit))
    rows <- sample(nrow(fit_draws), n_draws)
    pars <- lapply(rows, function(i) {
      row <- as.numeric(fit_draws[i, ])
      names(row) <- posterior::variables(fit_draws)
      draw_to_stan_pars(row, dat, fam$cov)
    })
  }

  out <- list(
    name = name,
    family = w$family,
    model = fam$model,
    n_hh = n_hh,
    n_obs = dat$n_obs,
    stan_data = dat,
    pars = pars
  )
  dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(out, cache)
  out
}

# ---- Log density and gradient ---------------------------------------------------

#' Instantiate a compiled model on a workload's data, so that rstan's
#' log_prob()/grad_log_prob() can be called. One fixed-parameter iteration is
#' the cheapest way to get a stanfit with the model instance attached.
#' @noRd
instantiate <- function(sm, workload) {
  fit <- suppressWarnings(rstan::sampling(
    sm,
    data = workload$stan_data,
    chains = 1,
    iter = 1,
    warmup = 0,
    algorithm = "Fixed_param",
    init = list(workload$pars[[1]]),
    refresh = 0,
    seed = 1
  ))
  if (fit@mode != 0) {
    stop(
      "Could not instantiate the model on workload ",
      workload$name,
      call. = FALSE
    )
  }
  fit
}

#' Unconstrained parameter vectors for each of the workload's parameter sets.
#' @noRd
unconstrained_pars <- function(fit, workload) {
  lapply(workload$pars, function(p) rstan::unconstrain_pars(fit, p))
}

#' Log density and gradient at each unconstrained parameter vector.
#' @noRd
eval_grads <- function(fit, upars) {
  lapply(upars, function(u) {
    g <- rstan::grad_log_prob(fit, u)
    list(lp = attr(g, "log_prob"), grad = as.numeric(g))
  })
}

#' Correctness gate: compare a candidate's log density and gradient with the
#' baseline's at the same parameter values. Differences are relative, with a
#' floor of 1 on the scale.
#' @noRd
compare_grads <- function(base, cand, tol) {
  if (length(base[[1]]$grad) != length(cand[[1]]$grad)) {
    return(list(
      pass = FALSE,
      max_lp_diff = NA_real_,
      max_grad_diff = NA_real_,
      note = "different number of parameters"
    ))
  }
  rel <- function(a, b) abs(a - b) / pmax(1, abs(a))
  lp_diff <- max(mapply(function(b, c) rel(b$lp, c$lp), base, cand))
  grad_diff <- max(mapply(function(b, c) max(rel(b$grad, c$grad)), base, cand))
  list(
    pass = is.finite(lp_diff) &&
      is.finite(grad_diff) &&
      lp_diff <= tol &&
      grad_diff <= tol,
    max_lp_diff = lp_diff,
    max_grad_diff = grad_diff,
    note = ""
  )
}

#' Seconds per gradient evaluation, from one timed batch that cycles through
#' the parameter vectors `reps` times.
#' @noRd
time_batch <- function(fit, upars, reps) {
  t0 <- Sys.time()
  for (r in seq_len(reps)) {
    for (u in upars) {
      rstan::grad_log_prob(fit, u)
    }
  }
  as.numeric(difftime(Sys.time(), t0, units = "secs")) / (reps * length(upars))
}

#' Number of passes through the parameter vectors needed for one batch to take
#' at least `min_batch_s` seconds, so timer resolution doesn't matter.
#' @noRd
calibrate_reps <- function(fit, upars, min_batch_s) {
  per_eval <- time_batch(fit, upars, 1L)
  max(1L, as.integer(ceiling(min_batch_s / (per_eval * length(upars)))))
}

# ---- Metadata -------------------------------------------------------------------

git_sha <- function() {
  sha <- suppressWarnings(system2(
    "git",
    c("rev-parse", "--short", "HEAD"),
    stdout = TRUE,
    stderr = FALSE
  ))
  dirty <- suppressWarnings(system2(
    "git",
    c("status", "--porcelain", "--", "inst/stan", "bench/stan"),
    stdout = TRUE,
    stderr = FALSE
  ))
  paste0(sha, if (length(dirty) > 0) "-dirty" else "")
}

run_metadata <- function() {
  list(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    git_sha = git_sha(),
    r_version = paste(R.version$major, R.version$minor, sep = "."),
    rstan_version = as.character(utils::packageVersion("rstan")),
    stanheaders_version = as.character(utils::packageVersion("StanHeaders")),
    os = Sys.info()[["sysname"]],
    cores = parallel::detectCores()
  )
}
