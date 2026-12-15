#' @title Logit Transformation
#' @param x Numeric value between 0 and 1
#' @returns A numeric value.
#'
#' @importFrom stats qlogis
#' @keywords internal
logit <- function(x) {
  qlogis(x)
}

#' @title Inverse Logit Transformation
#' @param x Numeric value
#' @returns A numeric value between 0 and 1.
#'
#' @importFrom stats plogis
#' @keywords internal
inv_logit <- function(x) {
  plogis(x)
}

#' @title Checking split parameter specification
#' @description Utility function for checking whether split parameter is
#'   properly defined
#'
#' @param to Character vector giving the name(s) of the destination compartment
#' @param split Numeric or character vector indicating how people moving out of
#'   the starting compartment are split between the destination compartments
#'
#' @keywords internal
split_check <- function(to, split) {
  # Make sure splits are valid
  if (length(split == 1) && sum(is.na(split)) == 1) {
    if (length(to) > 1) {
      stop("Need to specify a split if length(to) > 1")
    }
  } else {
    # single NA OK
    if (sum(is.na(split)) >= 1) {
      # otherwise NA not OK
      stop("Improper specification for split - cannot contain NA")
    } else if (!(is.character(split) || is.numeric(split))) {
      # Must be character or numeric
      stop("Must provide character or numeric values for split")
    } else if (is.numeric(split)) {
      # numeric
      if (sum(split < 0) > 0) {
        stop("Splits cannot be negative")
      }
      if (length(to) == 1) {
        stop("Cannot specify a split if length(to) == 1")
      } else {
        # multiple destination compartments
        if (length(split) == length(to)) {
          if (sum(split) != 1) {
            stop(
              "Values for split must sum to 1 if providing for all ",
              "destination compartments."
            )
          }
        } else {
          if (length(split) == length(to) - 1) {
            if (sum(split) > 1) {
              stop("Splits cannot sum to greater than 1")
            }
          } else {
            stop("length(split) must be equal to length(to) or length(to)-1")
          }
        }
      }
    } else {
      # not numeric
      if (length(to) == 1) {
        stop("Must have length(split) == 1 if length(to) == 1.")
      } else {
        # multiple destination compartments
        if (length(split) != length(to) - 1) {
          stop(
            "Number of parameter names for split must be one less than ",
            "the number of destination compartments."
          )
        }
      }
    }
  }
}

#' @title Checking to and from parameter specification
#' @description Utility function for checking whether to and from parameters
#'   are properly defined
#'
#' @param to Character vector giving the name(s) of the destination compartment
#' @param from string giving name of origin compartment
#'
#' @keywords internal
to_from_check <- function(to, from) {
  if (length(from) == 0 || length(to) == 0) {
    stop("'to' and 'from' arguments cannot be empty")
  }

  if (length(from) != 1) {
    stop("'from' must be of length one")
  }

  if (!is.character(from) || !is.character(to)) {
    stop("'to' and 'from' arguments must be characters")
  }

  if (length(intersect(to, from)) > 0) {
    stop("'to' and 'from' must be mutually exclusive")
  }
}


#' @title Define a non-infection transition
#'
#' @description Defines a state transition in the infection process model which
#'   does not represent an transmission (infection) event
#'
#' @param from string giving name of origin compartment
#' @param to string or vector of strings giving the name of the destination
#'   compartment
#' @param split an optional character or numeric vector indicating what
#'   proportion of individuals transition into each of the `to` compartments
#' @param ... Argument specifying the name and optionally the value of the
#'   transition rate parameter. For example if the parameter name is "gamma" and
#'   it is being fit this argument should be `gamma = NA`. If we want to provide
#'   a numeric value, x, for "gamma" this argument should be `gamma = x`.
#' @returns Data frame with a row for each unique transition and the following
#'   columns:
#'  - "from", the name of the origin compartment
#'  - "to", the name of the destination compartment
#'  - "source", NA (so output columns match with `transmit`)
#'  - "rate_name", name of transition rate parameter if fitting
#'  - "rate_value", numeric value of transition rate if not fitting
#'  - "split_name", name of split parameter if fitting
#'  - "split_value", numeric value of split if not fitting
#'
#' @examples
#' # Transition from compartment A to B which occurs at rate gamma where
#' # gamma is a user-specified value of 0.2
#' progress(from = "A", to = "B", gamma = 0.2)
#'
#' @examples
#' # Transition from compartment A to B which occurs at rate gamma where
#' # gamma is fit
#' progress(from = "A", to = "B", gamma = NA)
#'
#' @examples
#' # Transition from compartment A split into two destination compartments, B1
#' # and B2, were individuals leave A at rate delta (fit) and phi (fit) is the
#' # proportion of those who leave A who go into B1 (i.e. 1-phi go into B2).
#' # gamma is fit
#' progress(from = "A", to = c("B1", "B2"), split = "phi", delta = NA)
#'
#'
#' @importFrom dplyr bind_rows
#' @export
progress <- function(from, to, split = NA, ...) {
  .dots <- unlist(list(...))

  # Entry-level input validation
  check_to_from(from, to)
  check_split(split)
  check_rate_dots(.dots)

  # CHecks on parameter specification
  to_from_check(to, from)
  split_check(to, split)

  out <- list()
  for (i in seq_along(to)) {
    out[[i]] <- data.frame(
      from = from,
      to = to[i],
      rate_name = NA,
      rate_value = NA,
      split_name = NA,
      split_value = NA
    )

    out[[i]]$rate_name <- names(.dots)
    out[[i]]$rate_value <- .dots

    if (i == 1) {
      if (is.numeric(split[i])) {
        out[[i]]$split_value <- split[i]
      } else {
        out[[i]]$split_name <- split[i]
      }
    } else {
      if (is.numeric(split)) {
        if (length(split) >= i) {
          out[[i]]$split_value <- split[i]
        } else {
          out[[i]]$split_value <- 1 - sum(split[1:(i - 1)])
        }
      } else {
        if (length(split) >= i) {
          out[[i]]$split_name <- split[i]
        } else {
          out[[i]]$split_name <- paste0(
            "1-",
            paste(split[1:(i - 1)], sep = "-", collapse = "-")
          )
        }
      }
    }
  }

  out <- dplyr::bind_rows(out)

  if (!("rate_name" %in% colnames(out))) {
    stop("No paramter name provided for transition rate.")
  }

  out
}

#' @title Define a infection transition
#'
#' @description Defines a state transition in the infection process model which
#' is the result of a transmission (infection) event
#'
#' @param from string giving name of origin compartment
#' @param to string giving the name of the destination compartment
#' @param source string (or vector of strings) designating which compartments
#'   are infectious. If NA, the destination compartment is presumed to be the
#'   infectious compartment.
#' @param split an optional character or numeric vector indicating what
#'   proportion of individuals transition into each of the `to` compartments
#' @returns Data frame with a row for each unique transition and the following
#' columns:
#'  - "from", the name of the origin compartment
#'  - "to", the name of the destination compartment
#'  - "split_name", name of split parameter if fitting
#'  - "split_value", numeric value of split if not fitting
#'  - "source", names of compartment(s) that are the source of new infections
#'  i.e. the infectious compartments
#'
#' @examples
#' # Specify S > E transition in an SEIR model
#' transmit(from = "S", to = "E", source = "I")
#'
#' @examples
#' # Upon infection, individuals either enter Is (symptomatic infections) or
#' # Ia (asymptomatic infection) where 30% of infections are symptomatic.
#' transmit(from = "S", to = c("Is", "Ia"), split = 0.3)
#'
#' @importFrom dplyr bind_rows
#' @export
transmit <- function(from, to, source = NA, split = NA) {
  # Entry-level input validation
  check_to_from(from, to)
  check_split(split)

  # Checks on parameter specification
  to_from_check(to, from)
  split_check(to, split)

  out <- list()

  for (i in seq_along(to)) {
    out[[i]] <- data.frame(
      from = from,
      to = to[i],
      split_name = NA,
      split_value = NA
    )

    out[[i]]$source <- ifelse(sum(is.na(source)) > 0, list(to), list(source))

    if (i == 1) {
      if (is.numeric(split[i])) {
        out[[i]]$split_value <- split[i]
      } else {
        out[[i]]$split_name <- split[i]
      }
    } else {
      if (is.numeric(split)) {
        if (length(split) >= i) {
          out[[i]]$split_value <- split[i]
        } else {
          out[[i]]$split_value <- 1 - sum(split[1:(i - 1)])
        }
      } else {
        if (length(split) >= i) {
          out[[i]]$split_name <- split[i]
        } else {
          out[[i]]$split_name <- paste0(
            "1-",
            paste(split[1:(i - 1)], sep = "-", collapse = "-")
          )
        }
      }
    }
  }

  dplyr::bind_rows(out)
}

#' @title Build Infection Process Model
#'
#' @param ... a series of \link{progress} or \link{transmit} function calls
#' @param mult_ih_inf_probs If FALSE then all intra-household infection
#' probabilities are shared across infectious compartments. If TRUE, each
#' infection compartment has a distinct probability.
#' @param mult_eh_inf_probs If FALSE then all extra-household infection
#' probabilities are shared across infectious compartments. If TRUE, each
#' infection compartment has a distinct probability.
#' @param ih_prior Normal prior on the logit of the intra-household infection
#'   probability, created with \link{normal_prior}. When covariates are used it
#'   is the prior on the intercept, the logit probability when all covariates
#'   are 0. When `mult_ih_inf_probs = TRUE`, the same prior applies to each
#'   infectious compartment's probability. Defaults to
#'   `normal_prior(mean = -3, sd = 1.5)`. A warning is given if the standard
#'   deviation is above 1.5, because the implied prior on the probability
#'   scale then puts substantial weight near 0 and 1.
#' @param eh_prior Normal prior on the logit of the extra-household infection
#'   probability, created with \link{normal_prior}, as for `ih_prior`.
#'   Defaults to `normal_prior(mean = -3, sd = 1.5)`.
#' @returns A data frame with a row for each unique transition in the infection
#' process model and the following columns:
#'  - "from", the name of the origin compartment
#'  - "to", the name of the destination compartment
#'  - "source", NA (so output columns match with `transmit`)
#'  - "rate_name", name of transition rate parameter if fitting
#'  - "rate_value", numeric value of transition rate if not fitting
#'  - "split_name", name of split parameter if fitting
#'  - "split_value", numeric value of split if not fitting
#'  - "source", names of compartment(s) that are the source of new infections
#'  - "mult_ih_inf_probs", a logical indicator for whether infectious compartments
#'  have separate (`TRUE`) or shared (`FALSE`) intra-household infection
#'  probabilities
#'  - "mult_eh_inf_probs", the same for extra-household infection probabilities
#'  - "ih_prior_mean", "ih_prior_sd", "eh_prior_mean" and "eh_prior_sd", the
#'  normal priors on the logit infection probabilities
#'
#' @examples
#' # Basic SIR model with recovery rate gamma to be fit
#' make_infection_model(transmit(from = "S", to = "I"),
#'                      progress(from = "I", to = "R", gamma = NA))
#'
#' @examples
#' # The same model with a tighter prior on the intra-household infection
#' # probability
#' make_infection_model(transmit(from = "S", to = "I"),
#'                      progress(from = "I", to = "R", gamma = NA),
#'                      ih_prior = normal_prior(mean = -2, sd = 1))
#'
#' @examples
#' # Split the infectious compartment into symptomatic (I_s) and asymptomatic
#' # (I_a) infections, with separate intra-household infection probabilities.
#' make_infection_model(
#'   transmit(from = "S",
#'            to = c("I_s", "I_a"),
#'            source = c("I_s", "I_a"),
#'            split = "phi"),
#'   progress(from = "I_s", to = "R", gamma_s = NA),
#'   progress(from = "I_a", to = "R", gamma_a = NA),
#'   mult_ih_inf_probs = TRUE)
#'
#' @importFrom dplyr bind_rows
#' @importFrom checkmate assert_data_frame assert_flag
#' @export
make_infection_model <- function(
  ...,
  mult_ih_inf_probs = FALSE,
  mult_eh_inf_probs = FALSE,
  ih_prior = normal_prior(mean = -3, sd = 1.5),
  eh_prior = normal_prior(mean = -3, sd = 1.5)
) {
  .dots <- list(...)

  # Entry-level input validation
  checkmate::assert_flag(mult_ih_inf_probs, .var.name = "mult_ih_inf_probs")
  checkmate::assert_flag(mult_eh_inf_probs, .var.name = "mult_eh_inf_probs")
  check_intercept_prior(ih_prior, "ih_prior")
  check_intercept_prior(eh_prior, "eh_prior")
  if (length(.dots) == 0) {
    stop(
      "At least one transmit() or progress() transition must be supplied."
    )
  }
  for (i in seq_along(.dots)) {
    checkmate::assert_data_frame(
      .dots[[i]],
      min.rows = 1,
      .var.name = sprintf("transition %d", i)
    )
  }

  out <- dplyr::bind_rows(.dots)
  out$mult_ih_inf_probs <- mult_ih_inf_probs
  out$mult_eh_inf_probs <- mult_eh_inf_probs
  out$ih_prior_mean <- ih_prior[["mean"]]
  out$ih_prior_sd <- ih_prior[["sd"]]
  out$eh_prior_mean <- eh_prior[["mean"]]
  out$eh_prior_sd <- eh_prior[["sd"]]

  # Check that there is at least one transmit input
  if (!("source" %in% names(out))) {
    stop(
      "No infection process specified. Must have at least one transmit input."
    )
  }

  # Check for discontinuity
  states <- unique(c(out$from, out$to))
  graph <- matrix(0, nrow = length(states), ncol = length(states))
  rownames(graph) <- states
  colnames(graph) <- states
  for (i in seq_len(nrow(out))) {
    graph[out$from[i], out$to[i]] <- 1
    graph[out$to[i], out$from[i]] <- 1
  }

  if (!graph_connected(graph)) {
    stop("Compartmental model structure cannot be disconnected.")
  }

  # Check that source compartments are defined elsewhere in model
  sources <- unlist(out$source[!is.na(out$source)])
  if (length(which(!(sources %in% states))) > 0) {
    stop("Compartments specified in source argument do not exist in model.")
  }

  out
}

#' Check whether an undirected adjacency matrix is fully connected
#'
#' Breadth-first reachability from the first node. Replaces a single-use
#' dependency on Claddis::is_graph_connected (the only reason hestia imported
#' Claddis, whose heavy dependency tree failed to build on R-devel macOS).
#'
#' @param graph square symmetric 0/1 adjacency matrix.
#' @return TRUE if every node is reachable from the first, else FALSE.
#' @keywords internal
graph_connected <- function(graph) {
  n <- nrow(graph)
  if (n <= 1) {
    return(TRUE)
  }
  visited <- rep(FALSE, n)
  visited[1] <- TRUE
  queue <- 1L
  while (length(queue) > 0) {
    node <- queue[1]
    queue <- queue[-1]
    nbrs <- which(graph[node, ] != 0 & !visited)
    visited[nbrs] <- TRUE
    queue <- c(queue, nbrs)
  }
  all(visited)
}

#' @title Create Transmission Probability Matrix
#'
#' @param inf_model infection process model object yielded by
#'   make_infection_model()
#' @returns A list with the following entries:
#'  - "states", a character vector of state names
#'  - "trans_matrix", a matrix with transition rate values between origin
#'  (column) and destination (row) compartments where given. Where no values
#'  are provided for transition rates the entry is equal to 1e-10.
#'  - "mult_matrix", a matrix with split values for the transition between
#'  origin (column) and destination (row) compartments where given. Where no
#'  split values are provided for transition rates the entry is equal to 1.
#'  - "trans_to_fit", a data frame with information on all transitions within
#'  the model, with parameter indexing details if the transition rate is being
#'  fit
#'  - "mult_to_fit", a data frame with information on all splits specified in
#'  the model, with parameter indexing details if the split is being fit
#'  - "inf_states", numeric values corresponding to the indices in "states"
#'  which are the infectious states
#'  - "mult_ih_inf_probs", indicator for whether infectious states have shared or
#'  separate inta-household infection probabilities. If FALSE then all infection
#'  probabilities are shared across infectious compartments.
#'  - "mult_eh_inf_probs", the same for extra-household infection probabilities
#'  - "compete", indicators for competing transitions
#'  - "ih_prior" and "eh_prior", numeric vectors `c(mean, sd)` giving the
#'  normal priors on the logit intra- and extra-household infection
#'  probabilities
#'
#' @examples
#' # Split the infectious compartment into symptomatic (I_s) and asymptomatic
#' # (I_a) infections, with separate intra-household infection probabilities.
#' inf_model <- make_infection_model(
#'   transmit(from = "S",
#'            to = c("I_s", "I_a"),
#'            source = c("I_s", "I_a"),
#'            split = "phi"),
#'   progress(from = "I_s", to = "R", gamma_s = NA),
#'   progress(from = "I_a", to = "R", gamma_a = NA),
#'   mult_ih_inf_probs = TRUE)
#'
#' get_transmission_details(inf_model)
#'
#'
#' @global param
#' @global from
#' @global split_value
#' @global split_name
#'
#' @importFrom dplyr bind_rows mutate
#' @importFrom tidyr replace_na
#' @export
get_transmission_details <- function(inf_model) {
  states <- unique(c(inf_model$from, inf_model$to))
  trans <- matrix(1e-10, nrow = length(states), ncol = length(states))
  rownames(trans) <- paste("to", states, sep = "_")
  colnames(trans) <- paste("from", states, sep = "_")
  mult <- matrix(1, nrow = length(states), ncol = length(states))
  rownames(mult) <- paste("to", states, sep = "_")
  colnames(mult) <- paste("from", states, sep = "_")

  trans_to_fit <- data.frame(
    from = character(),
    to = character(),
    trans_row = numeric(),
    trans_col = numeric(),
    source = list(),
    rate_name = character(),
    param = numeric()
  )

  mult_to_fit <- data.frame(
    from = character(),
    to = character(),
    mult_row = numeric(),
    mult_col = numeric(),
    mult_name = character(),
    param = numeric()
  )

  if (!("rate_value" %in% colnames(inf_model))) {
    inf_model$rate_value <- NA
  }

  for (i in seq_len(nrow(inf_model))) {
    # Transition probabilities
    if (!is.na(inf_model$rate_value[i])) {
      trans[
        states == inf_model$to[i],
        states == inf_model$from[i]
      ] <- inf_model$rate_value[i]
    } else {
      temp <- data.frame(
        from = inf_model$from[i],
        to = inf_model$to[i],
        trans_row = which(states == inf_model$to[i]),
        trans_col = which(states == inf_model$from[i]),
        rate_name = inf_model$rate_name[i],
        param = NA
      )
      temp$source <- ifelse(
        is.null(inf_model$source[i][[1]]),
        list(0),
        list(which(states %in% inf_model$source[i][[1]]))
      )
      trans_to_fit <- dplyr::bind_rows(trans_to_fit, temp)
    }

    # Multipliers
    if (!is.na(inf_model$split_value[i])) {
      mult[
        states == inf_model$to[i],
        states == inf_model$from[i]
      ] <- inf_model$split_value[i]
    } else if (!is.na(inf_model$split_name[i])) {
      temp <- data.frame(
        from = inf_model$from[i],
        to = inf_model$to[i],
        mult_row = which(states == inf_model$to[i]),
        mult_col = which(states == inf_model$from[i]),
        mult_name = inf_model$split_name[i],
        param = NA
      )
      mult_to_fit <- dplyr::bind_rows(mult_to_fit, temp)
    }
  }

  # Identify unique parameters to fit - transitions
  if (sum(!is.na(trans_to_fit$rate_name)) > 0) {
    fac_levels <- unique(trans_to_fit$rate_name[!is.na(trans_to_fit$rate_name)])
    trans_to_fit$param <- as.numeric(factor(
      trans_to_fit$rate_name,
      levels = fac_levels
    ))
  }
  trans_to_fit <- trans_to_fit |>
    dplyr::mutate(param = tidyr::replace_na(param, 0))

  # Identify unique parameters to fit - multipliers
  if (sum(!is.na(mult_to_fit$mult_name)) > 0) {
    fac_levels <- unique(
      mult_to_fit$mult_name[
        !is.na(mult_to_fit$mult_name) &
          !grepl("1-", mult_to_fit$mult_name, fixed = TRUE)
      ]
    )
    mult_to_fit$param <- as.numeric(factor(
      mult_to_fit$mult_name,
      levels = fac_levels
    ))
  }
  mult_to_fit <- mult_to_fit |>
    dplyr::mutate(param = tidyr::replace_na(param, 0))

  if (nrow(mult_to_fit) > 0) {
    for (i in seq_len(nrow(mult_to_fit))) {
      if (grepl("1-", mult_to_fit$mult_name[i])) {
        to_match <- strsplit(mult_to_fit$mult_name[i], "-")[[1]]
        to_match <- to_match[to_match != "1"]
        matches <- unlist(mult_to_fit$param[
          mult_to_fit$mult_name %in% to_match
        ])
        mult_to_fit$param[i] <- list(-1 * matches)
      }
    }
  }

  # Check for competing transmission probabilities
  compete <- numeric(length = length(states))
  for (i in seq_along(states)) {
    temp <- inf_model |>
      dplyr::filter(from == states[i])

    if (nrow(temp) <= 1) {
      # Does not appear as an origin multiple times
      compete[i] <- 0
    } else {
      # Appears as an origin multiple times
      temp <- temp |>
        dplyr::mutate(
          both_na = ifelse(is.na(split_value) & is.na(split_name), 1, 0)
        )
      if (sum(temp$both_na == 1) > 0) {
        # at least one undefined split
        compete[i] <- 1
      } else {
        # No undefined splits
        if (sum(is.na(temp$split_name)) == 0) {
          # Only split names defined
          if (length(grep("1-", temp$split_name)) == 1) {
            # Only one "1-"
            compete[i] <- 0
          } else {
            # Multiple "1-"
            compete[i] <- 1
          }
        } else {
          # Not only split names defined
          if (sum(is.na(temp$split_value)) == 0) {
            # Only values defined
            if (sum(temp$split_value) == 1) {
              # Values sum to 1
              compete[i] <- 0
            } else {
              # Values doesn't sum to one
              checkmate::assert_count(sum(temp$split_value))
              compete[i] <- 1
            }
          } else {
            # Values and names defined
            compete[i] <- 1
          }
        }
      }
    }
  }

  list(
    states = states,
    trans_matrix = trans,
    mult_matrix = mult,
    trans_to_fit = trans_to_fit,
    mult_to_fit = mult_to_fit,
    inf_states = unique(
      unlist(trans_to_fit$source[is.na(trans_to_fit$rate_name)])
    ),
    mult_ih_inf_probs = inf_model$mult_ih_inf_probs[1],
    mult_eh_inf_probs = inf_model$mult_eh_inf_probs[1],
    compete = compete,
    ih_prior = intercept_prior_from_model(inf_model, "ih"),
    eh_prior = intercept_prior_from_model(inf_model, "eh")
  )
}

#' @title Read an Intercept Prior From an Infection Model
#'
#' @description Gets the normal prior on the intra- or extra-household logit
#'   infection probability stored in an infection model. Models without the
#'   prior columns, such as ones built before they were added, get the default
#'   `normal_prior(mean = -3, sd = 1.5)`.
#'
#' @param inf_model Infection process model object from
#'   \link{make_infection_model}.
#' @param type Either `"ih"` or `"eh"`.
#' @returns Numeric vector `c(mean = , sd = )`.
#'
#' @keywords internal
#' @noRd
intercept_prior_from_model <- function(inf_model, type) {
  cols <- paste0(type, c("_prior_mean", "_prior_sd"))
  if (!all(cols %in% names(inf_model))) {
    return(c(mean = -3, sd = 1.5))
  }
  c(mean = inf_model[[cols[1]]][1], sd = inf_model[[cols[2]]][1])
}

#' @title Make Observation Process Model
#'
#' @description Specifies, for each observation type (test), the probability of
#'   a positive result in each compartment. A test's characteristics are either
#'   fixed, or its sensitivity and specificity are estimated with
#'   \link{estimate_test}.
#'
#' @param ... A series of named observation types. Each is either a named
#'   numeric vector or an \link{estimate_test} specification. In a numeric
#'   vector, each entry is named for the corresponding compartment in the
#'   infection process model and gives the fixed probability of a positive
#'   observation given the individual is in that compartment.
#' @returns A list with one entry for each observation type: a matrix of
#'   negative and positive probabilities for a fixed test, or the
#'   \link{estimate_test} specification for an estimated one.
#'
#' @examples
#' # Observation process for an SIR model with two observations, PCR test
#' # results and presence of IgG antibodies.
#' make_observation_model(
#'   pcr = c("S" = 0.05, "I" = 0.95, "R" = 0.05),
#'   igg = c("S" = 0.01, "I" = 0.01, "R" = 0.8)
#' )
#'
#' # Estimate PCR sensitivity and specificity, keeping IgG fixed.
#' make_observation_model(
#'   pcr = estimate_test(
#'     positive = "I",
#'     sens = beta_prior(shape1 = 9, shape2 = 1),
#'     spec = beta_prior(shape1 = 19, shape2 = 1)
#'   ),
#'   igg = c("S" = 0.01, "I" = 0.01, "R" = 0.8)
#' )
#'
#' @export
make_observation_model <- function(...) {
  .dots <- list(...)

  # Entry-level input validation
  if (length(.dots) == 0) {
    stop("At least one observation specification must be supplied.")
  }
  obs_names <- names(.dots)
  if (is.null(obs_names) || any(obs_names == "")) {
    stop("Every observation specification must be named.")
  }

  ops <- list()
  for (i in seq_along(.dots)) {
    if (inherits(.dots[[i]], "hestia_estimated_test")) {
      ops[[i]] <- .dots[[i]]
      next
    }
    check_observation(.dots[[i]], nm = obs_names[i])
    op <- matrix(nrow = 2, ncol = length(.dots[[i]]))
    op[1, ] <- 1 - .dots[[i]]
    op[2, ] <- .dots[[i]]
    rownames(op) <- c("neg_obs", "pos_obs")
    colnames(op) <- names(.dots[[i]])
    ops[[i]] <- op
  }
  names(ops) <- names(.dots)

  if (length(unique(names(.dots))) < length(names(.dots))) {
    stop("Observation names must be unique")
  }

  ops
}

#' @title Estimate Test Sensitivity and Specificity
#'
#' @description Specifies an observation type whose sensitivity and specificity
#'   are estimated rather than fixed, for use in \link{make_observation_model}.
#'   Compartments in `positive` give a positive result with probability equal to
#'   the sensitivity, and all other compartments with probability one minus the
#'   specificity. Sensitivity is constrained to exceed one minus specificity,
#'   which rules out the mirror-image solution in which the test is read the
#'   wrong way round.
#'
#' @param positive Character vector of compartments in which the target is
#'   present, so the test should be positive.
#' @param sens Beta prior on sensitivity, created with \link{beta_prior}.
#' @param spec Beta prior on specificity, created with \link{beta_prior}.
#' @returns A list of class `hestia_estimated_test`.
#'
#' @importFrom checkmate assert_character
#' @examples
#' # Priors given by shape parameters
#' estimate_test(
#'   positive = "I",
#'   sens = beta_prior(shape1 = 9, shape2 = 1),
#'   spec = beta_prior(shape1 = 19, shape2 = 1)
#' )
#'
#' # Priors given by mean and standard deviation
#' estimate_test(
#'   positive = "I",
#'   sens = beta_prior(mean = 0.9, sd = 0.05),
#'   spec = beta_prior(mean = 0.95, sd = 0.03)
#' )
#'
#' @export
estimate_test <- function(positive, sens, spec) {
  checkmate::assert_character(
    positive,
    min.len = 1,
    min.chars = 1,
    any.missing = FALSE,
    unique = TRUE
  )
  priors <- list(sens = sens, spec = spec)
  for (nm in names(priors)) {
    if (!inherits(priors[[nm]], "hestia_beta_prior")) {
      stop("'", nm, "' must be specified with beta_prior().")
    }
  }

  structure(
    list(positive = positive, sens = sens, spec = spec),
    class = "hestia_estimated_test"
  )
}

#' @title Print an Estimated Test Specification
#'
#' @description Prints the positive compartments and the sensitivity and
#'   specificity priors of an \link{estimate_test} specification, giving each
#'   prior's shape parameters, mean and standard deviation.
#'
#' @param x A `hestia_estimated_test` object from \link{estimate_test}.
#' @param ... Unused.
#' @returns `x`, invisibly.
#'
#' @keywords internal
#' @noRd
#' @export
print.hestia_estimated_test <- function(x, ...) {
  cat("<hestia estimated test>\n")
  cat("  Positive compartments:", paste(x$positive, collapse = ", "), "\n")
  cat("  Sensitivity prior:    ", format_beta_prior(x$sens), "\n")
  cat("  Specificity prior:    ", format_beta_prior(x$spec), "\n")
  invisible(x)
}

#' @title Beta Prior Specification
#'
#' @description Specifies a Beta prior, for use as the sensitivity or
#'   specificity prior in \link{estimate_test}. Give either the shape
#'   parameters (`shape1` and `shape2`) or the mean and standard deviation
#'   (`mean` and `sd`), not both. A mean \eqn{m} and standard deviation
#'   \eqn{s} are converted to shape parameters with
#'   \eqn{k = m(1 - m) / s^2 - 1}, `shape1` \eqn{= mk} and
#'   `shape2` \eqn{= (1 - m)k}. A warning is given if either shape parameter
#'   is below 1, because the density is then unbounded at 0 or 1.
#'
#' @param shape1,shape2 Positive numbers giving the shape parameters of the
#'   Beta distribution.
#' @param mean Number strictly between 0 and 1 giving the mean of the Beta
#'   distribution.
#' @param sd Positive number giving the standard deviation of the Beta
#'   distribution. It must be less than `sqrt(mean * (1 - mean))`.
#' @returns A numeric vector `c(shape1, shape2)` of class `hestia_beta_prior`.
#'
#' @examples
#' beta_prior(shape1 = 9, shape2 = 1)
#' beta_prior(mean = 0.9, sd = 0.05)
#'
#' @export
beta_prior <- function(shape1 = NULL, shape2 = NULL, mean = NULL, sd = NULL) {
  is_pos_number <- function(v) {
    is.numeric(v) && length(v) == 1 && !is.na(v) && is.finite(v) && v > 0
  }
  use_shape <- !is.null(shape1) || !is.null(shape2)
  use_moments <- !is.null(mean) || !is.null(sd)

  if (use_shape == use_moments) {
    stop(
      "Specify either 'shape1' and 'shape2', or 'mean' and 'sd', but not both."
    )
  }

  if (use_shape) {
    if (!is_pos_number(shape1) || !is_pos_number(shape2)) {
      stop("'shape1' and 'shape2' must each be a single positive number.")
    }
  } else {
    if (!is_pos_number(mean) || mean >= 1) {
      stop("'mean' must be a single number strictly between 0 and 1.")
    }
    if (!is_pos_number(sd)) {
      stop("'sd' must be a single positive number.")
    }
    max_sd <- sqrt(mean * (1 - mean))
    if (sd >= max_sd) {
      stop(
        "No Beta distribution has mean ",
        format(mean),
        " and standard deviation ",
        format(sd),
        ": 'sd' must be less than ",
        format(signif(max_sd, 4)),
        " for this mean."
      )
    }
    k <- mean * (1 - mean) / sd^2 - 1
    shape1 <- mean * k
    shape2 <- (1 - mean) * k
  }

  if (shape1 < 1 || shape2 < 1) {
    warning(
      "Beta prior has a shape parameter below 1 (",
      format_beta_prior(c(shape1, shape2)),
      "), so its density is unbounded at 0 or 1.",
      call. = FALSE
    )
  }

  structure(c(shape1 = shape1, shape2 = shape2), class = "hestia_beta_prior")
}

#' @title Print a Beta Prior Specification
#'
#' @description Prints a \link{beta_prior} specification, giving its shape
#'   parameters, mean and standard deviation.
#'
#' @param x A `hestia_beta_prior` object from \link{beta_prior}.
#' @param ... Unused.
#' @returns `x`, invisibly.
#'
#' @keywords internal
#' @noRd
#' @export
print.hestia_beta_prior <- function(x, ...) {
  cat("<hestia beta prior>", format_beta_prior(x), "\n")
  invisible(x)
}

#' @title Format a Beta Prior
#'
#' @description Describes a Beta prior by its shape parameters, mean and
#'   standard deviation, as in `"Beta(9, 1): mean 0.9, SD 0.0905"`.
#'
#' @param x Numeric vector `c(shape1, shape2)`, such as a `hestia_beta_prior`.
#' @returns A character string.
#'
#' @keywords internal
#' @noRd
format_beta_prior <- function(x) {
  a <- unname(x[[1]])
  b <- unname(x[[2]])
  mu <- a / (a + b)
  sd <- sqrt(a * b / ((a + b)^2 * (a + b + 1)))
  sprintf(
    "Beta(%s, %s): mean %s, SD %s",
    format(signif(a, 4)),
    format(signif(b, 4)),
    format(signif(mu, 3)),
    format(signif(sd, 3))
  )
}

#' @title Normal Prior Specification
#'
#' @description Specifies a normal prior on the logit scale, for the household
#'   infection probabilities (`ih_prior` and `eh_prior` in
#'   \link{make_infection_model}) and the covariate slopes (`ih_cov_prior` and
#'   `eh_cov_prior` in \link{run_model}).
#'
#'   For an infection probability the prior is on the logit of the probability.
#'   With covariates it is the prior on the intercept, the logit probability
#'   when all covariates are 0. For a covariate slope it is the prior on the
#'   log odds ratio for a one-unit increase in the covariate. Printing the prior
#'   shows what it implies on both of these scales.
#'
#' @param mean Single finite number giving the mean of the normal distribution.
#' @param sd Single finite positive number giving the standard deviation of the
#'   normal distribution.
#' @returns A numeric vector `c(mean, sd)` of class `hestia_normal_prior`.
#'
#' @examples
#' # Default prior on the household infection probabilities
#' normal_prior(mean = -3, sd = 1.5)
#'
#' # Default prior on the covariate slopes
#' normal_prior(mean = 0, sd = 2)
#'
#' @export
normal_prior <- function(mean, sd) {
  is_number <- function(v) {
    is.numeric(v) && length(v) == 1 && is.finite(v)
  }
  if (!is_number(mean)) {
    stop("'mean' must be a single finite number.")
  }
  if (!is_number(sd) || sd <= 0) {
    stop("'sd' must be a single finite positive number.")
  }
  structure(c(mean = mean, sd = sd), class = "hestia_normal_prior")
}

#' @title Print a Normal Prior Specification
#'
#' @description Prints a \link{normal_prior} specification, with the median
#'   and 95% interval it implies for a probability (when used as a logit
#'   intercept) and for an odds ratio (when used as a covariate slope).
#'
#' @param x A `hestia_normal_prior` object from \link{normal_prior}.
#' @param ... Unused.
#' @returns `x`, invisibly.
#'
#' @keywords internal
#' @noRd
#' @export
print.hestia_normal_prior <- function(x, ...) {
  m <- x[["mean"]]
  s <- x[["sd"]]
  q <- m + c(0, -1, 1) * stats::qnorm(0.975) * s
  fmt <- function(v) format(signif(v, 3))
  cat("<hestia normal prior>", format_normal_prior(x), "on the logit scale\n")
  cat(
    "  As an infection probability: median ",
    fmt(plogis(q[1])),
    ", 95% interval ",
    fmt(plogis(q[2])),
    " to ",
    fmt(plogis(q[3])),
    "\n",
    sep = ""
  )
  cat(
    "  As a covariate odds ratio:   median ",
    fmt(exp(q[1])),
    ", 95% interval ",
    fmt(exp(q[2])),
    " to ",
    fmt(exp(q[3])),
    "\n",
    sep = ""
  )
  invisible(x)
}

#' @title Format a Normal Prior
#'
#' @description Describes a normal prior by its mean and standard deviation,
#'   as in `"Normal(-3, 1.5)"`.
#'
#' @param x Numeric vector `c(mean, sd)`, such as a `hestia_normal_prior`.
#' @returns A character string.
#'
#' @keywords internal
#' @noRd
format_normal_prior <- function(x) {
  sprintf(
    "Normal(%s, %s)",
    format(signif(unname(x[[1]]), 4)),
    format(signif(unname(x[[2]]), 4))
  )
}

#' @title Check a Normal Prior Argument
#'
#' @description Stops unless `x` was created with \link{normal_prior}.
#'
#' @param x Object to check.
#' @param arg Character name of the argument, for the error message.
#' @returns `x`, invisibly.
#'
#' @keywords internal
#' @noRd
check_normal_prior <- function(x, arg) {
  if (!inherits(x, "hestia_normal_prior")) {
    stop("'", arg, "' must be specified with normal_prior().", call. = FALSE)
  }
  invisible(x)
}

#' @title Check an Infection Probability Prior Argument
#'
#' @description Stops unless `x` was created with \link{normal_prior}, and
#'   warns if its standard deviation is above 1.5. On the logit scale such a
#'   prior puts substantial weight on infection probabilities near 0 and 1.
#'
#' @param x Object to check.
#' @param arg Character name of the argument, for the messages.
#' @returns `x`, invisibly.
#'
#' @keywords internal
#' @noRd
check_intercept_prior <- function(x, arg) {
  check_normal_prior(x, arg)
  if (x[["sd"]] > 1.5) {
    warning(
      "'",
      arg,
      "' (",
      format_normal_prior(x),
      ") has a standard deviation above 1.5 on the logit scale, so it puts ",
      "substantial prior weight on infection probabilities near 0 and 1.",
      call. = FALSE
    )
  }
  invisible(x)
}


#' @title Create Data for Stan Model
#'
#' @param inf_model Infection process model object generated by
#'   \link{make_infection_model}
#' @param obs_model Observation process model object generated by
#'   \link{make_observation_model}
#' @param data data frame with columns the following columns:
#'  - "t", time of observation
#'  - "hh_id", numeric household ID which must be 1, 2, ..., N where N is the
#'  total number of household
#'  - "part_id", participant ID within the household which must be 1, 2, ... n
#'  where n is the number of observed household members
#'  - "hh_size", number of household members (whether observed or not)
#'  - At least one column with binary outcome information where the column
#'  name matches the outcome name provided to \link{make_observation_model}
#' @param init_probs vector of initial probabilities for each infection process
#'   model state
#' @param t_start integer value corresponding to the start of model time
#' @param epsilon very small number to use for zero probability transitions
#' @param ih_cov NULL for run without covariates, otherwise data frame with
#'   intra-household covariates for each participant
#' @param eh_cov NULL for run without covariates, otherwise data frame with
#'   extra-household covariates for each participant
#' @param ih_cov_prior,eh_cov_prior Normal priors on the intra- and
#'   extra-household covariate slopes, created with \link{normal_prior}. Only
#'   passed to Stan when covariates are used.
#' @returns A list with data elements for input to stan model.
#'
#' @global hh_id
#' @global part_id
#' @global hh_size
#' @global row_id
#' @global trans_row
#' @global trans_col
#' @global mult_row
#' @global mult_col
#'
#' @importFrom dplyr arrange group_by summarize ungroup n select bind_rows
#' @importFrom tidyr unnest
#' @keywords internal
make_stan_data <- function(
  inf_model,
  obs_model,
  data,
  init_probs,
  t_start = 1,
  epsilon = 1e-10,
  ih_cov = NULL,
  eh_cov = NULL,
  ih_cov_prior = normal_prior(mean = 0, sd = 2),
  eh_cov_prior = normal_prior(mean = 0, sd = 2)
) {
  check_normal_prior(ih_cov_prior, "ih_cov_prior")
  check_normal_prior(eh_cov_prior, "eh_cov_prior")
  inf_details <- get_transmission_details(inf_model)

  if (sum(data$t < t_start) > 0) {
    stop(paste0(
      "The data contains values of t that are less than the indicated 
    start time of",
      t_start
    ))
  }

  dat <- data |>
    dplyr::mutate(t = t - t_start + 1) |>
    dplyr::arrange(hh_id, t, part_id)

  dat$row_id <- seq_len(nrow(dat))
  hh_sum <- dat |>
    dplyr::group_by(hh_id, hh_size) |>
    dplyr::summarize(
      hh_start_ind = min(row_id),
      hh_end_ind = max(row_id),
      hh_tmin = min(t),
      hh_tmax = max(t),
      obs_per_hh = dplyr::n()
    ) |>
    dplyr::ungroup()

  source_state_matrix <- matrix(
    0,
    nrow = nrow(inf_details$trans_to_fit),
    ncol = length(inf_details$states)
  )
  for (i in seq_len(nrow(inf_details$trans_to_fit))) {
    if (any(inf_details$trans_to_fit$source[[i]] == 0)) {
      next
    } else {
      source_state_matrix[i, inf_details$trans_to_fit$source[[i]]] <- 1
    }
  }

  # Observation process, matched to compartments by name. Estimated tests are
  # left at zero here and filled in from sensitivity and specificity in Stan.
  states <- inf_details$states
  obs_array <- array(0, dim = c(length(obs_model), 2, length(states)))
  est_test <- which(vapply(
    obs_model,
    inherits,
    logical(1),
    "hestia_estimated_test"
  ))
  pos_state <- matrix(0, nrow = length(est_test), ncol = length(states))
  for (i in seq_along(obs_model)) {
    obs <- obs_model[[i]]
    nm <- names(obs_model)[i]
    if (inherits(obs, "hestia_estimated_test")) {
      if (!all(obs$positive %in% states) || all(states %in% obs$positive)) {
        stop(
          "Positive compartments for '",
          nm,
          "' must be some, but not all, of: ",
          paste(states, collapse = ", "),
          "."
        )
      }
      pos_state[match(i, est_test), ] <- states %in% obs$positive
    } else {
      if (
        anyDuplicated(colnames(obs)) > 0 || !setequal(colnames(obs), states)
      ) {
        stop(
          "Observation '",
          nm,
          "' must have exactly one entry for each compartment: ",
          paste(states, collapse = ", "),
          "."
        )
      }
      obs_array[i, , ] <- obs[, states]
    }
  }

  # Beta prior hyperparameters for each estimated test, one row per test
  est_prior <- function(x) {
    matrix(
      as.numeric(unlist(lapply(obs_model[est_test], `[[`, x))),
      ncol = 2,
      byrow = TRUE,
      dimnames = list(names(est_test), c("a", "b"))
    )
  }

  # Expand multipliers if needed
  if (is.list(inf_details$mult_to_fit$param)) {
    mult_info <- data.frame()
    for (i in seq_len(nrow(inf_details$mult_to_fit))) {
      if (length(inf_details$mult_to_fit$param[i][[1]]) == 1) {
        mult_info <- dplyr::bind_rows(mult_info, inf_details$mult_to_fit[i, ])
      } else {
        for (j in seq_along(inf_details$mult_to_fit$param[i][[1]])) {
          temp <- inf_details$mult_to_fit[i, ] |>
            tidyr::unnest(param)
          mult_info <- dplyr::bind_rows(mult_info, temp)
        }
      }
    }
  } else {
    mult_info <- inf_details$mult_to_fit
  }

  # TODO: deal with missing observations (change NA to -1)

  dat_stan <- list(
    n_states = length(inf_details$states),
    trans = inf_details$trans_matrix,
    n_inf_states = length(inf_details$inf_states),
    inf_states = array(inf_details$inf_states),
    n_trans_fit = nrow(inf_details$trans_to_fit),
    param_index = array(inf_details$trans_to_fit$param),
    trans_index = inf_details$trans_to_fit |>
      dplyr::select(trans_row, trans_col),
    source_states = source_state_matrix,
    transition_multiplier = inf_details$mult_matrix,
    n_mult_fit = nrow(mult_info),
    n_mult_params = length(unique(abs(unlist(mult_info$param)))),
    compete = inf_details$compete,
    mult_param_index = unlist(mult_info$param),
    mult_index = mult_info |> dplyr::select(mult_row, mult_col),
    n_params = length(unique(
      inf_details$trans_to_fit$param[inf_details$trans_to_fit$param != 0]
    )),
    n_hh = max(dat$hh_id),
    hh_size = hh_sum$hh_size,
    n_obs = nrow(dat),
    n_obs_type = length(obs_model),
    n_unique_obs = 2,
    y = dat |> dplyr::select(names(obs_model)) + 1,
    part_id = dat$part_id,
    t_day = dat$t,
    obs_per_hh = hh_sum$obs_per_hh,
    hh_start_ind = hh_sum$hh_start_ind,
    hh_end_ind = hh_sum$hh_end_ind,
    hh_tmin = hh_sum$hh_tmin,
    hh_tmax = hh_sum$hh_tmax,
    obs_fixed = obs_array,
    n_est = length(est_test),
    est_test = array(as.integer(est_test)),
    pos_state = pos_state,
    se_prior = est_prior("sens"),
    sp_prior = est_prior("spec"),
    init_probs = init_probs,
    epsilon = epsilon,
    n_ih_inf_prob = ifelse(
      inf_details$mult_ih_inf_probs,
      length(inf_details$inf_states),
      1
    ),
    n_eh_inf_prob = ifelse(
      inf_details$mult_eh_inf_probs,
      length(inf_details$inf_states),
      1
    ),
    ih_prior = as.numeric(inf_details$ih_prior),
    eh_prior = as.numeric(inf_details$eh_prior)
  )

  # Get covariate information if applicable
  if (!(is.null(eh_cov) && is.null(ih_cov))) {
    if (!is.null(eh_cov) && !is.null(ih_cov)) {
      k_ih <- ncol(ih_cov)
      x_ih <- ih_cov

      k_eh <- ncol(eh_cov)
      x_eh <- eh_cov

      dat_stan <- append(
        dat_stan,
        list(
          k_ih = k_ih,
          x_ih = x_ih,
          k_eh = k_eh,
          x_eh = x_eh,
          ih_cov_prior = as.numeric(unclass(ih_cov_prior)),
          eh_cov_prior = as.numeric(unclass(eh_cov_prior))
        )
      )
    } else {
      stop(
        "Currently only support having covariates on both intra- and ",
        "extra-household infeciton probabilities."
      )
    }
  }

  dat_stan
}

#' @title Run Household Transmission Model
#'
#' @param inf_model Infection process model object generated by
#'   \link{make_infection_model}
#' @param obs_model Observation process model object generated by
#'   \link{make_observation_model}
#' @param data data frame with columns the following columns:
#'  - "t", time of observation
#'  - "hh_id", numeric household ID which must be 1, 2, ..., N where N is the
#'  total number of household
#'  - "part_id", participant ID within the household which must be 1, 2, ... n
#'  where n is the number of observed household members
#'  - "hh_size", number of household members (whether observed or not)
#'  - At least one column with binary outcome information where the column
#'  name matches the outcome name provided to \link{make_observation_model}
#' @param init_probs vector of initial probabilities for each infection process
#'   model state
#' @param t_start integer value corresponding to the start of model time
#' @param epsilon very small number to use for zero probability transitions
#' @param ih_cov NULL for run without covariates, otherwise data frame with
#'   intra-household covariates for each participant
#' @param eh_cov NULL for run without covariates, otherwise data frame with
#'   extra-household covariates for each participant
#' @param init initial conditions for MCMC chains
#' @param save_llik whether to write the per-household log-likelihood
#'   (`llik_final`) in the model's generated quantities, for use with
#'   `loo`/`waic` (default `FALSE`). When `FALSE`, `llik_final` is length 0 and
#'   the extra per-household forward pass is skipped.
#' @param save_states whether to write the per-participant log forward
#'   probabilities (`logalpha`) in the model's generated quantities, for
#'   reconstructing latent state probabilities (default `FALSE`). When
#'   `FALSE`, `logalpha` is a 0x0 matrix.
#' @param stan_opts a named list of Stan sampler options, as produced by
#'   [stan_options()] (for example `stan_options(iter = 1000)`).
#' @param ih_cov_prior Normal prior on each intra-household covariate slope,
#'   on the log odds ratio scale, created with \link{normal_prior}. Defaults to
#'   `normal_prior(mean = 0, sd = 2)`. Used only when covariates are supplied.
#'   The priors on the infection probabilities themselves are set in
#'   \link{make_infection_model}.
#' @param eh_cov_prior Normal prior on each extra-household covariate slope, as
#'   for `ih_cov_prior`. Defaults to `normal_prior(mean = 0, sd = 2)`.
#' @returns `draws_array` object with chains for each model parameter
#'
#' @examplesIf interactive()
#' # Subset sir package data to 10 households (for speedy example)
#' sir_sub <- sir[sir$hh_id <= 10, ]
#'
#' # Make infetion process model for SIR model
#' inf_mod <- make_infection_model(
#'   transmit(from = "S", to = "I"),
#'   progress(from = "I", to = "R", gamma = NA))
#'
#' # Make observation process model
#' obs_mod <- make_observation_model(
#'   pcr = c("S" = 0.05, "I" = 0.95, "R" = 0.05),
#'   igg = c("S" = 0.01, "I" = 0.01, "R" = 0.8))
#'
#' # Fitting the Stan model is slow, so it is not run on CRAN.
#' \donttest{
#' run_model(inf_model = inf_mod,
#'           obs_model = obs_mod,
#'           data = sir_sub,
#'           init_probs = c(1 - 2 * 1e-10, 1e-10, 1e-10))
#' }
#'
#' @export
run_model <- function(
  inf_model,
  obs_model,
  data,
  init_probs,
  t_start = 1,
  epsilon = 1e-10,
  ih_cov = NULL,
  eh_cov = NULL,
  init = NULL,
  save_llik = FALSE,
  save_states = FALSE,
  stan_opts = stan_options(),
  ih_cov_prior = normal_prior(mean = 0, sd = 2),
  eh_cov_prior = normal_prior(mean = 0, sd = 2)
) {
  # Entry-level input validation
  check_models(inf_model, obs_model)
  check_run_data(data, obs_model)
  check_init_probs(init_probs)
  checkmate::assert_flag(save_llik)
  checkmate::assert_flag(save_states)
  check_normal_prior(ih_cov_prior, "ih_cov_prior")
  check_normal_prior(eh_cov_prior, "eh_cov_prior")
  if (
    is.null(ih_cov) &&
      is.null(eh_cov) &&
      (!missing(ih_cov_prior) || !missing(eh_cov_prior))
  ) {
    warning(
      "'ih_cov_prior' and 'eh_cov_prior' are ignored because no covariates ",
      "were supplied.",
      call. = FALSE
    )
  }
  checkmate::assert_list(stan_opts, .var.name = "stan_opts")
  if (length(stan_opts) > 0 && is.null(names(stan_opts))) {
    stop(
      "'stan_opts' must be a named list, e.g. from stan_options().",
      call. = FALSE
    )
  }

  dat_stan <- make_stan_data(
    inf_model,
    obs_model,
    data,
    init_probs,
    t_start,
    epsilon,
    ih_cov,
    eh_cov,
    ih_cov_prior,
    eh_cov_prior
  )

  # Whether the generated-quantities block writes the per-household
  # log-likelihood (llik_final, for loo/waic). Off by default keeps it out of the
  # saved draws and skips the extra forward pass.
  dat_stan$save_llik <- as.integer(save_llik)
  # Whether to write the per-participant log forward probabilities (logalpha,
  # for reconstructing latent states). Off by default (empty 0x0 output).
  dat_stan$save_states <- as.integer(save_states)

  is_cov <- !is.null(eh_cov) && !is.null(ih_cov)

  chains <- stan_opts$chains

  if (is.null(init)) {
    obs_init <- init_obs_params(dat_stan)
    if (is_cov) {
      init <- rep(
        list(
          list(
            logit_params = array(rep(logit(0.5), dat_stan$n_params)),
            logit_mult_params = array(rep(
              logit(0.5),
              dat_stan$n_mult_params
            )),
            beta_eh = array(rep(0, dat_stan$k_eh)),
            beta_ih = array(rep(0, dat_stan$k_ih)),
            beta0_eh = array(rep(logit(0.02), dat_stan$n_eh_inf_prob)),
            beta0_ih = array(rep(logit(0.02), dat_stan$n_ih_inf_prob)),
            spec = obs_init$spec,
            sens = obs_init$sens
          )
        ),
        chains
      )
    } else {
      init <- rep(
        list(
          list(
            logit_params = array(rep(logit(0.5), dat_stan$n_params)),
            logit_mult_params = array(rep(
              logit(0.5),
              dat_stan$n_mult_params
            )),
            beta0_eh = array(rep(logit(0.02), dat_stan$n_eh_inf_prob)),
            beta0_ih = array(rep(logit(0.02), dat_stan$n_ih_inf_prob)),
            spec = obs_init$spec,
            sens = obs_init$sens
          )
        ),
        chains
      )
    }
  } else {
    init <- rep(list(init), chains)
  }

  model_name <- if (is_cov) "hmm_cov" else "hmm"
  drop_pars <- if (save_states) NULL else "logalpha"
  # `package` is left unset: fit_model() resolves the host package from the
  # calling frame, which is hestia's namespace here.
  stan_fit <- fit_model(
    model_name,
    dat_stan = dat_stan,
    init = init,
    stan_opts = stan_opts,
    drop_pars = drop_pars
  )

  stan_out <- list(
    stan_fit = stan_fit,
    stan_data = dat_stan,
    eh_cov_names = colnames(eh_cov),
    ih_cov_names = colnames(ih_cov)
  )

  rename_chains(inf_model, stan_out, save_llik, save_states)
}

#' @title Initial Values for Observation Parameters
#'
#' @description Starts specificities and sensitivities at their prior means.
#'   A sensitivity whose prior mean is not above its test's false-positive rate
#'   is raised to halfway between that rate and 1, so chains start inside the
#'   allowed region.
#'
#' @param dat_stan list of Stan data generated by `make_stan_data()`
#' @returns A list with numeric arrays "spec" and "sens".
#'
#' @keywords internal
#' @noRd
init_obs_params <- function(dat_stan) {
  spec <- as.numeric(dat_stan$sp_prior[, 1] / rowSums(dat_stan$sp_prior))
  sens <- as.numeric(dat_stan$se_prior[, 1] / rowSums(dat_stan$se_prior))
  sens <- ifelse(sens > 1 - spec, sens, 1 - spec / 2)
  list(spec = array(spec), sens = array(sens))
}

#' @title Extract chains and renames with user-provided parameter names
#'
#' @param inf_model Infection process model object generated by
#'   \link{make_infection_model}
#' @param model_output A list generated within \link{run_model} which contains
#'   the stanfit, the stan input data, and covariate names
#' @param save_llik whether to write the per-household log-likelihood
#'   (`llik_final`) in the model's generated quantities, for use with
#'   `loo`/`waic` (default `FALSE`). When `FALSE`, `llik_final` is length 0 and
#'   the extra per-household forward pass is skipped.
#' @param save_states whether to write the per-participant log forward
#'   probabilities (`logalpha`) in the model's generated quantities, for
#'   reconstructing latent state probabilities (default `FALSE`). When
#'   `FALSE`, `logalpha` is a 0x0 matrix.
#' @returns A `draws_array` object with chains for each model parameter
#'
#' @importFrom posterior variables subset_draws
#' @keywords internal
rename_chains <- function(inf_model, model_output, save_llik, save_states) {
  # Get parameter information
  inf_details <- get_transmission_details(inf_model)
  mult_names <- unique(inf_details$mult_to_fit$mult_name[
    inf_details$mult_to_fit$param >= 1
  ])
  trans_names <- unique(inf_details$trans_to_fit$rate_name[
    inf_details$trans_to_fit$param >= 1
  ])
  n_ih <- ifelse(
    inf_details$mult_ih_inf_probs == FALSE,
    1,
    length(inf_details$inf_states)
  )
  n_eh <- ifelse(
    inf_details$mult_eh_inf_probs == FALSE,
    1,
    length(inf_details$inf_states)
  )
  # Names of tests with estimated sensitivity and specificity (NULL if none;
  # sprintf, unlike paste0, returns nothing for NULL)
  est_names <- rownames(model_output$stan_data$se_prior)
  obs_names <- c(
    sprintf("spec_%s", est_names),
    sprintf("sens_%s", est_names)
  )

  # Extract chains. format = "draws" hands back a posterior draws_array with the
  # chain structure intact, whichever backend produced the fit, so this needs no
  # normalization step of its own.
  draws_full <- backend_extract(model_output$stan_fit, format = "draws")

  # Get variable names and subset to parameters of interest
  var_names <- posterior::variables(draws_full)

  # PUll out infection probability intercepts
  var_names_sub <- c(
    grep("beta0_eh", var_names, value = TRUE),
    grep("beta0_ih", var_names, value = TRUE)
  )

  if (length(trans_names) > 0) {
    var_names_sub <- c(
      var_names_sub,
      grep("logit_params", var_names, value = TRUE)
    )
  }

  if (length(mult_names) > 0) {
    var_names_sub <- c(
      var_names_sub,
      grep("logit_mult_params", var_names, value = TRUE)
    )
  }

  # Pull covariate coefficients if covariate run
  if (length(grep("beta_", var_names)) > 0) {
    var_names_sub <- c(
      var_names_sub,
      grep("beta_eh", var_names, value = TRUE),
      grep("beta_ih", var_names, value = TRUE)
    )
  }

  # Make new variable names from user-specified parameter names
  if (n_ih == 1) {
    ih_names <- "ih_prob"
  } else {
    ih_names <- paste0("ih_prob_", inf_details$states[inf_details$inf_states])
  }

  if (n_eh == 1) {
    eh_names <- "eh_prob"
  } else {
    eh_names <- paste0("eh_prob_", inf_details$states[inf_details$inf_states])
  }

  var_names_new <- c(eh_names, ih_names, trans_names, mult_names)

  if (length(grep("beta_", var_names)) > 0) {
    var_names_new <- c(
      var_names_new,
      paste0(model_output$eh_cov_names, "_eh"),
      paste0(model_output$ih_cov_names, "_ih")
    )
  }

  # Pull observation parameters (sensitivities and specificities)
  var_names_sub <- c(
    var_names_sub,
    grep("^spec\\[", var_names, value = TRUE),
    grep("^sens\\[", var_names, value = TRUE)
  )
  var_names_new <- c(var_names_new, obs_names)

  # Subset to variables of interest and rename
  draws <- posterior::subset_draws(draws_full, variable = var_names_sub)
  posterior::variables(draws) <- var_names_new

  # Return draws on the natural (model) scale rather than the fitting scale
  # (#19). Infection probabilities, transition rates and splits are fit on the
  # logit scale, so map them back with inv_logit(). Covariate coefficients are
  # fit on the log scale, so map them back with exp(). A draws_array has
  # dimensions [iteration, chain, variable], so we transform variable slices in
  # place by name. Observation parameters are already on the natural scale.
  coef_names <- character(0)
  if (length(grep("beta_", var_names)) > 0) {
    coef_names <- c(
      paste0(model_output$eh_cov_names, "_eh"),
      paste0(model_output$ih_cov_names, "_ih")
    )
  }
  prob_names <- setdiff(var_names_new, c(coef_names, obs_names))

  for (nm in prob_names) {
    draws[,, nm] <- inv_logit(draws[,, nm])
  }
  for (nm in coef_names) {
    draws[,, nm] <- exp(draws[,, nm])
  }

  if (save_llik) {
    draws <- posterior::bind_draws(
      draws,
      posterior::subset_draws(draws_full, variable = "llik_final")
    )
  }

  if (save_states) {
    draws <- posterior::bind_draws(
      draws,
      posterior::subset_draws(draws_full, variable = "logalpha")
    )
  }

  draws
}
