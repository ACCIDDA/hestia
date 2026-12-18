# Benchmarks

Tools for measuring how model changes affect hestia's run time. They are for
developers only: `bench/` is excluded from the package build, and CI only lints
it.

Sampling time is roughly (time per gradient evaluation) × (number of gradient
evaluations). These tools measure the first factor, and find where it goes:

| Script | Measures | Needs |
|---|---|---|
| `bench-grad.R` | Time per log-density + gradient evaluation, baseline vs candidate, with a correctness check | rstan |
| `bench-profile.R` | Share of that time spent in each section of the forward algorithm | cmdstanr + CmdStan |

Changes that alter the posterior's geometry (reparameterisations, new priors)
also change the number of gradient evaluations. Measure those with short seeded
sampling runs (effective sample size per second) as well.

Run everything from the package root. The scripts load hestia from source with
`pkgload::load_all()` and use the model recipes in `data-raw/recipes.R`.

## Workloads

A workload is one of the bundled datasets cut to its first *n* households:
`<family>_<n>` or `<family>_all`.

| Family | Model | Data and recipe | Parameter values from |
|---|---|---|---|
| `sir` | `hmm.stan` | `sir`, `build_sir_res_spec()` | `sir_res` |
| `siir` | `hmm.stan` | `siir`, `build_siir_res_spec()` | `siir_res` |
| `sir_cov` | `hmm_cov.stan` | `sir_cov`, `build_sir_cov_res_spec()` | `sir_cov_res` |
| `compete` | `hmm.stan` | `sir`, `build_compete_spec()` in `bench/R/common.R` | random, in plausible ranges |
| `compete_cov` | `hmm_cov.stan` | `sir_cov`, `build_compete_cov_spec()` in `bench/R/common.R` | random, in plausible ranges |

Each workload evaluates the model at `--draws` parameter sets (default 10)
sampled from the bundled posterior draws, so timings reflect realistic values.
The `compete` and `compete_cov` families cover model branches the bundled recipes don't reach:
S has both an infection and a non-infection exit, and S and I both have
competing transitions. It has no bundled fit, so its parameter sets are drawn
at random; the model doesn't need to fit the `sir` data it runs on, because the
benchmarks compare versions of the model at the same parameter values.
Workloads are cached in `bench/.cache/workloads/`; delete that folder after
changing the recipes, the data or `make_stan_data()`.

## Layer A: gradient timing (`bench-grad.R`)

```sh
# Working-tree models (inst/stan) against main, on the default workloads
Rscript bench/bench-grad.R

# Explicit sources: a git ref or a directory holding hmm.stan / hmm_cov.stan
Rscript bench/bench-grad.R --baseline=main --candidate=path/to/candidate

# Scaling sweep
Rscript bench/bench-grad.R --workloads=sir_25,sir_100,sir_all,siir_100,siir_all
```

| Argument | Default | Meaning |
|---|---|---|
| `--baseline` | `main` | Git ref (reads `inst/stan/` at that ref) or a directory |
| `--candidate` | `inst/stan` | Same, defaults to the working tree |
| `--workloads` | `sir_100,siir_100,sir_cov_100` | Comma-separated workload names |
| `--rounds` | `15` | Timed rounds; each times baseline and candidate once, in random order |
| `--draws` | `10` | Parameter sets per workload |
| `--min-batch` | `0.2` | Minimum seconds per timed batch |
| `--tol` | `1e-8` | Correctness-gate tolerance (relative) |
| `--seed` | `1` | Seed for draw selection and round order |

For each workload the script:

1. **Checks correctness.** It evaluates the log density and gradient of both
   versions at every parameter set and fails the gate if any differ by more
   than `--tol` (relative, floored at 1). A refactor that should be exact must
   pass. A candidate that reparameterises the model, or changes the priors,
   fails by design; compare its posterior with sampling runs instead.
2. **Times `rstan::grad_log_prob()`.** After a warm-up pass it runs `--rounds`
   rounds, timing each version once per round in random order, so drift in
   machine load affects both. Each timed batch cycles through the parameter
   sets enough times to last at least `--min-batch` seconds.

It prints one line per workload and writes
`bench/results/grad-<timestamp>.csv`. That file has the median and IQR per
evaluation, the speedup (baseline median / candidate median), the gate result,
the model code hashes, and the git SHA, R, rstan and StanHeaders versions.

Compiled models are cached in `bench/.cache/`, keyed by the model code and the
rstan and StanHeaders versions. The first run of each new version compiles it,
which takes several minutes. Models are compiled without threading, so
`reduce_sum` runs serially and timings are single-threaded.

For reliable numbers, run on an otherwise idle machine and compare results only
from the same machine. Running the same version as both baseline and candidate
(e.g. `--candidate=main`) shows the noise floor: the speedup should be close to
1.00.

## Profiling (`bench-profile.R`)

`bench/stan/profile/hmm.stan` is a copy of `inst/stan/hmm.stan` with sections
of the forward algorithm wrapped in Stan `profile()` statements. The section
names are listed at the top of `bench-profile.R`. rstan compiles `profile()`
statements but cannot report their timings, so the profiler runs through
CmdStan:

```r
install.packages(
  "cmdstanr",
  repos = c("https://stan-dev.r-universe.dev", getOption("repos"))
)
cmdstanr::install_cmdstan()
```

```sh
Rscript bench/bench-profile.R --workloads=sir_100,siir_100 --warmup=50 --sampling=50
```

Each workload is one short single-chain run started at a bundled posterior
draw. The script prints each section's time and share of the total, and writes
`bench/results/profile-<timestamp>.csv`. Shares are what matter. Profile blocks
add overhead, which inflates small, frequently called sections. Run the copy
through `bench-grad.R` to see the overall overhead:

```sh
Rscript bench/bench-grad.R --candidate=bench/stan/profile --workloads=sir_100,siir_100
```

That run also checks that the copy still matches the production model, so run
it after changing `inst/stan/hmm.stan` and re-syncing the copy. The profiling
copy covers `hmm.stan` only, not `hmm_cov.stan`.
