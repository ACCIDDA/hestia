// BENCHMARK-ONLY PROFILING COPY of inst/stan/hmm.stan. Not part of the package.
//
// Identical to inst/stan/hmm.stan except that sections of the forward algorithm
// and the model block are wrapped in profile("...") statements, so CmdStan
// reports the time spent in each (see bench/bench-profile.R). Variables
// declared inside a profile block are local to it, so a few declarations sit
// just outside their block.
//
// Keep it in sync with inst/stan/hmm.stan: after changing the production model,
// re-copy it and re-add the profile blocks. bench/bench-grad.R with
// --baseline=inst/stan --candidate=bench/stan/profile checks that this copy
// still gives the same log density and gradient as the production model.

functions {

  // function that is comparable to R's %in% function
  // pos is the value to test for matches
  // array pos_var is the 1-dimensional array of possible matches
  // returns pos_match=1 if pos matches at least one element of pos_var and pos_match=0 otherwise
  // example code:
  // if(r_in(3,{1,2,3,4})) will evaluate as TRUE
  // from: https://discourse.mc-stan.org/t/stan-equivalent-of-rs-in-function/3849

  int is_in(int pos, array[] int pos_var) {
    int pos_match;
    array[size(pos_var)] int all_matches;

    for (p in 1:size(pos_var)) {
      all_matches[p] = (pos_var[p] == pos);
    }

    if (sum(all_matches) > 0) return 1;
    else return 0;
  }

  // Multiplier matrix with the fitted multipliers filled in. Depends only on
  // parameters, so it is built once per gradient evaluation.
  matrix build_mult(matrix transition_multiplier, int n_mult_fit,
                    array[] int mult_param_index, array[,] int mult_index,
                    array[] real mult_params) {
    matrix[rows(transition_multiplier), cols(transition_multiplier)] mult =
      transition_multiplier;
    for(m in 1:n_mult_fit) {
      if(mult_param_index[m] > 0) {
        mult[mult_index[m, 1], mult_index[m, 2]] = mult_params[mult_param_index[m]];
      } else {
        mult[mult_index[m, 1], mult_index[m, 2]] += -1*mult_params[-mult_param_index[m]];
      }
    }
    return mult;
  }

  // Finish column i of a transition matrix (columns are starting states):
  // fill in the diagonal so the column sums to one, replace zeroes with
  // epsilon, normalize, then apply the competing-transition adjustment if
  // compete_i is 1. Each step reads only column i, so columns can be finished
  // independently.
  vector finish_col(vector col_in, int i, int compete_i, real epsilon) {
    int n = rows(col_in);
    vector[n] col = col_in;

    // diagonal = 1 - sum of the off-diagonal elements
    real d = 1;
    for(j in 1:n) {
      if(j != i) {
        d = d - col[j];
      }
    }
    col[i] = d;

    // replace zeroes with epsilon and normalize
    for(j in 1:n) {
      if(col[j] == 0) {
        col[j] = epsilon;
      }
    }
    col = col/sum(col);

    // competing transitions
    if(compete_i == 1) {
      real total = 1-(prod(rep_vector(1, n) - col))/(1-col[i]);
      vector[n] partition = col/(sum(col)-col[i]);
      partition[i] = 1;
      col = total*partition;
      col[i] = 1-total;
    }
    return col;
  }

  // Transition matrix with every column that does not depend on the
  // household's state finished. These are the columns of starting states with
  // no infection transition; they depend only on parameters, so the matrix is
  // built once per gradient evaluation. Columns with an infection transition
  // ("dynamic" columns) have their non-infection entries filled in and
  // multiplied; hh_logalpha() sets their infection entries and finishes them
  // at each step.
  matrix build_base_trans(matrix trans, matrix mult, int n_trans_fit,
                          array[] int param_index, array[,] int trans_index,
                          array[] int is_inf_trans, array[] int is_dyn_col,
                          array[] int compete, array[] real params,
                          real epsilon) {
    int n = rows(trans);
    matrix[n, n] out = trans;
    for(m in 1:n_trans_fit) {
      if(is_inf_trans[m] == 0) {
        out[trans_index[m, 1], trans_index[m, 2]] = params[param_index[m]];
      }
    }
    out = out .* mult;
    for(i in 1:n) {
      if(is_dyn_col[i] == 0) {
        out[, i] = finish_col(out[, i], i, compete[i], epsilon);
      }
    }
    return out;
  }

  // Per-household forward algorithm returning the log forward-probability matrix
  // (logalpha) for household h.
  matrix hh_logalpha(int h,
                     array[] int hh_size,
                     int n_obs_type,
                     int n_states,
                     array[,] int y,
                     array[] int part_id,
                     array[] int t_day,
                     array[] int obs_per_hh,
                     array[] int hh_start_ind,
                     array[] int hh_end_ind,
                     array[] int hh_tmin,
                     array[] int hh_tmax,
                     array[] int inf_states,
                     int n_ih_inf_prob,
                     array[,] int trans_index,
                     array[,] int source_states,
                     array[] int compete,
                     matrix base_trans,
                     matrix mult,
                     int n_dyn,
                     array[] int dyn_cols,
                     int n_inf_trans,
                     array[] int inf_trans,
                     array[] int eh_idx,
                     array[] real ih_prob,
                     array[] real eh_prob,
                     array[] matrix obs_prob,
                     vector init_probs,
                     real epsilon) {

    matrix[hh_size[h]*n_states, max(hh_tmax)] alpha; // forward prob, normalized
    matrix[hh_size[h]*n_states, max(hh_tmax)] logalpha; // log forward probability
    array[obs_per_hh[h], n_obs_type] int y_hh;
    array[obs_per_hh[h]] int part_id_hh;
    array[obs_per_hh[h]] int t_day_hh;
    int index; // index for next observation
    array[hh_size[h], n_states] int i_rows; // rows in alpha corresponding to infectious states
    int obs_switch; // indicator for whether there is an observation corresponding to this time step

    // subset to data only for the given HH
    profile("hh_subset") {
    y_hh = y[(hh_start_ind[h]):(hh_end_ind[h]),];
    t_day_hh = t_day[(hh_start_ind[h]):(hh_end_ind[h])];
    part_id_hh = part_id[(hh_start_ind[h]):(hh_end_ind[h])];
    }

    index = 1;

    { // START FORWARD ALGORITHM

    // Transition matrix for the current step. Its fixed columns come finished
    // from base_trans and never change; its dynamic columns are overwritten at
    // every step before use.
    matrix[n_states, n_states] trans_step = base_trans;

    // fill first column of alpha using starting probabilities
    profile("t1_init") {
    for(i in 1:hh_size[h]) {
      array[n_states] int ref;
      matrix[n_obs_type, n_states] obs; // observation component for enrolled memebrs, set to 1 if no observation for this time step

      ref = linspaced_int_array(n_states, n_states*(i-1)+1, n_states*(i-1)+n_states);

      obs_switch = 0;

      if(t_day_hh[index] == 1) {
        if(part_id_hh[index] == i) {
          obs_switch = 1;
        }
      }

      if(obs_switch == 1) {
        for(k in 1:n_obs_type) {
          if(y_hh[index, k] != -1) {
            obs[k, ] = obs_prob[k, y_hh[index, k],];
          } else {
            obs[k, ] = rep_row_vector(1, n_states);
          }
        }
      } else {
        obs = rep_matrix(1, n_obs_type, n_states);
      }

      if(obs_switch == 1) {
       index = min(index + 1, hh_end_ind[h]-hh_start_ind[h]+1);
      }

      // Fill in starting probability for SIR states
      logalpha[ref, 1] = log(init_probs);
      for(k in 1:n_obs_type) {
        logalpha[ref, 1] = logalpha[ref, 1] + to_vector(log(obs[k,]));
      }
      for(s in inf_states) {
        i_rows[i, s] = n_states*(i-1)+s;
      }

      // normalize and convert to the probability scale
      alpha[(n_states*(i-1)+1):(n_states*(i-1)+n_states), 1] = softmax(logalpha[ref,1]);

    } // end participant loop - t=1, update logalpha with observation probability
    } // end profile t1_init
    for (tt in 2:(hh_tmax[h])) {

      for(p in 1:hh_size[h]) {
        array[n_states] real no_inf_prob; // probability of avoiding all infections
        matrix[hh_size[h], n_states] no_hh_inf_prob; // probability of avoiding infection from each HH member
        array[n_states] int ref;
        vector[n_states] logalpha_temp; // log forward probability
        matrix[n_obs_type, n_states] obs;

        ref = linspaced_int_array(n_states, n_states*(p-1)+1, n_states*(p-1)+n_states);

        logalpha_temp = logalpha[ref,tt-1];

        profile("obs_lookup") {
        obs_switch = 0;

        if(t_day_hh[index] == tt) {
          if(part_id_hh[index] == p) {
            obs_switch = 1;
          }
        }

        if(obs_switch == 1) {
          for(k in 1:n_obs_type) {
            if(y_hh[index, k] != -1) {
              obs[k,] = obs_prob[k, y_hh[index, k], ];
            } else {
              obs[k,] = rep_row_vector(1, n_states);
            }
          }
        } else {
          obs = rep_matrix(1, n_obs_type, n_states);
        }

        if(obs_switch == 1) {
          index = min(index + 1, hh_end_ind[h]-hh_start_ind[h]+1);
        }
        } // end profile obs_lookup

        profile("infection_prob") {
        int ct = 1;
        for(s in 1:n_states) {
          if(is_in(s, inf_states)) {
            if(n_ih_inf_prob == 1) {
              no_hh_inf_prob[,s] = to_vector(alpha[i_rows[, s], tt-1])*(1-ih_prob[1]) + (1 - to_vector(alpha[i_rows[,s], tt-1])); // Pr of avoiding infection from each household member  
            } else {
              no_hh_inf_prob[,s] = to_vector(alpha[i_rows[, s], tt-1])*(1-ih_prob[ct]) + (1 - to_vector(alpha[i_rows[,s], tt-1]));
              ct += 1;  
            }
            no_hh_inf_prob[p, s] = 1; // Particpant can't infect themselves
            
          } else {
            no_hh_inf_prob[,s] = rep_vector(1, hh_size[h]);
          }
          no_inf_prob[s] = prod(no_hh_inf_prob[,s]); // Probability of avoiding infection from all household members
        }
        } // end profile infection_prob

        // Finish the dynamic columns: only these depend on the household's
        // state. Set each infection transition from the probability of
        // avoiding infection (times its multiplier, e.g. a split), then
        // finish the column as build_base_trans() does for fixed columns.
        profile("dynamic_cols") {
        for(d in 1:n_dyn) {
          int c = dyn_cols[d];
          vector[n_states] col = base_trans[, c];
          for(j in 1:n_inf_trans) {
            int m = inf_trans[j];
            if(trans_index[m, 2] == c) {
              real no_inf = 1;
              for(s in 1:n_states) {
                if(source_states[m,s] == 1) {
                  no_inf = no_inf*no_inf_prob[s];
                }
              }
              col[trans_index[m, 1]] = (1-(no_inf*(1-eh_prob[eh_idx[m]]))) *
                mult[trans_index[m, 1], c];
            }
          }
          trans_step[, c] = finish_col(col, c, compete[c], epsilon);
        }
        } // end profile dynamic_cols

        // Compute the probability of each epidemiological state
        profile("forward_update") {
        logalpha[ref, tt] = log(trans_step*exp(logalpha_temp));
        for(k in 1:n_obs_type) {
          logalpha[ref, tt] = logalpha[ref, tt] + to_vector(log(obs[k,]));
        }

        // normalize and convert to probability scale
        alpha[(n_states*(p-1)+1):(n_states*(p-1)+n_states), tt] = softmax(logalpha[ref,tt]);
        } // end profile forward_update

      } // end participant loop - update logalpha with observation probability

    } // end time loop
    } // END FORWARD ALGORITHM

    return logalpha;
  }

  // Household log-likelihood: sum over participants of the final-column
  // log_sum_exp of logalpha (household h's forward-algorithm contribution).
  real hh_llik(matrix logalpha, int hh_size_h, int n_states, int Th) {
    real s = 0;
    for(p in 1:hh_size_h) {
      array[n_states] int ref = linspaced_int_array(n_states, n_states*(p-1)+1, n_states*(p-1)+n_states);
      s += log_sum_exp(logalpha[ref, Th]);
    }
    return s;
  }

  // Summed forward-algorithm log-likelihood for households start:end. Body is
  // hmm.stan's transformed-parameters household loop; slice_hh is required by
  // the reduce_sum signature but unused (households indexed via start:end).
  real partial_log_lik(array[] int slice_hh, int start, int end,
                       array[] int hh_size,
                       int n_obs_type, 
                       int n_states,
                       array[,] int y, 
                       array[] int part_id, 
                       array[] int t_day,
                       array[] int obs_per_hh,
                       array[] int hh_start_ind, 
                       array[] int hh_end_ind,
                       array[] int hh_tmin, 
                       array[] int hh_tmax,
                       array[] int inf_states, 
                       int n_ih_inf_prob,
                       array[,] int trans_index,
                       array[,] int source_states,
                       array[] int compete,
                       matrix base_trans,
                       matrix mult,
                       int n_dyn,
                       array[] int dyn_cols,
                       int n_inf_trans,
                       array[] int inf_trans,
                       array[] int eh_idx,
                       array[] real ih_prob,
                       array[] real eh_prob,
                       array[] matrix obs_prob, 
                       vector init_probs, 
                       real epsilon) {

  real llik_sum = 0;

  for(h in start:end) {
    matrix[hh_size[h]*n_states, max(hh_tmax)] logalpha;
    profile("forward_algorithm") {
    logalpha =
      hh_logalpha(h, hh_size, n_obs_type, n_states, y, part_id, t_day,
                  obs_per_hh, hh_start_ind, hh_end_ind, hh_tmin, hh_tmax,
                  inf_states, n_ih_inf_prob, trans_index, source_states,
                  compete, base_trans, mult, n_dyn, dyn_cols, n_inf_trans,
                  inf_trans, eh_idx, ih_prob, eh_prob, obs_prob, init_probs,
                  epsilon);
    }
    profile("hh_llik") {
    llik_sum += hh_llik(logalpha, hh_size[h], n_states, hh_tmax[h]);
    }
  }

  return llik_sum;
  }

}


data {

  // Transitions
  int  n_states; // number of latent states
  matrix[n_states, n_states] trans; // transition probabilities, cols = starting state, rows = ending states
  int n_inf_states; // number of infectious states
  array[n_inf_states] int inf_states; // infectious states
  int n_trans_fit; // number of transitions to fit
  array[n_trans_fit] int param_index; // parameter corresponding with each non-infection transition to fit, 0 if an infection transition
  array[n_trans_fit, 2] int trans_index; // row/col indices of transition matrix corresponding to each parameter to be fit
  array[n_trans_fit, n_states] int source_states; // states that are the source of infecetion of the transition (0 if non-infection transition)
  int n_params; // number of additional (non-infection) parameters to fit
  array[n_states] int<lower=0, upper=1> compete; // competing transition indicator

  // Multipliers
  matrix[n_states, n_states] transition_multiplier; // transition multiplier - allows for transition splits
  int n_mult_fit; // number of multipliers to fit
  int n_mult_params; // number of unique multipliers parameters to fit
  array[n_mult_fit] int mult_param_index; // parameter corresponding with each non-infection transition to fit, negative if a 1- situation
  array[n_mult_fit, 2] int mult_index; // row/col indices of transition matrix corresponding to each parameter to be fit

  // Household information
  int n_hh; // number of households
  array[n_hh] int hh_size; // household size

  // Data
  int n_obs; // number of observations
  int n_obs_type; // number of observation types
  int n_unique_obs; // number of unique outcomes for enrolled individuals
  array[n_obs, n_obs_type] int y; // outcome vector, ordered by 1) household, then 2) time, then 3) individual
  array[n_obs] int part_id; // particpants associated with the observation
  array[n_obs] int t_day; // observation times for enrolled (day)
  array[n_hh] int obs_per_hh; // total number of observations per HH for enrolled
  array[n_hh] int hh_start_ind; // starting index for the HH
  array[n_hh] int hh_end_ind; // ending index for the HH
  array[n_hh] int hh_tmin; // minimum day for which there is a HH observation
  array[n_hh] int hh_tmax; // maximum day for which there is a HH observation

  // Observation process: rows are negative/positive, columns are states.
  // Tests with estimated sensitivity and specificity are filled in from them.
  array[n_obs_type] matrix[n_unique_obs, n_states] obs_fixed; // fixed tests
  int n_est; // number of tests with estimated sensitivity and specificity
  array[n_est] int est_test; // index of each estimated test
  matrix[n_est, n_states] pos_state; // 1 for states where the target is present
  matrix[n_est, 2] se_prior; // Beta(a, b) prior on each sensitivity
  matrix[n_est, 2] sp_prior; // Beta(a, b) prior on each specificity

  // Initial state probabilities
  vector[n_states] init_probs; // starting state probabilities

  real epsilon; // small number to avoid log(0) issues
  int n_ih_inf_prob; // number of intra-household infection probabilties to fit, either 1 or equal to the number of infectious compartments
  int n_eh_inf_prob; // number of extra-household infection probabilties to fit, either 1 or equal to the number of infectious compartments
  vector[2] ih_prior; // Normal(mean, sd) prior on the intra-household logit intercepts (beta0_ih)
  vector[2] eh_prior; // Normal(mean, sd) prior on the extra-household logit intercepts (beta0_eh)

  int<lower=0, upper=1> save_llik; // if 1, write per-household log-likelihood (llik_final) in generated quantities
  int<lower=0, upper=1> save_states; // if 1, write per-participant log forward probabilities (logalpha) in generated quantities
}

transformed data {
  // Which fitted transitions are infections, and which eh_prob each uses
  array[n_trans_fit] int is_inf_trans;
  array[n_trans_fit] int eh_idx = rep_array(0, n_trans_fit);
  // Columns (starting states) with an infection transition: the only columns
  // of the transition matrix that change from step to step
  array[n_states] int is_dyn_col = rep_array(0, n_states);
  {
    int ct = 1;
    for(m in 1:n_trans_fit) {
      is_inf_trans[m] = sum(source_states[m,]) > 0;
      if(is_inf_trans[m] == 1) {
        is_dyn_col[trans_index[m, 2]] = 1;
        eh_idx[m] = n_eh_inf_prob == 1 ? 1 : ct;
        ct += 1;
      }
    }
  }
  int n_dyn = sum(is_dyn_col);
  int n_inf_trans = sum(is_inf_trans);
  array[n_dyn] int dyn_cols; // indices of the dynamic columns
  array[n_inf_trans] int inf_trans; // indices of the infection transitions
  {
    int d = 1;
    int j = 1;
    for(i in 1:n_states) {
      if(is_dyn_col[i] == 1) {
        dyn_cols[d] = i;
        d += 1;
      }
    }
    for(m in 1:n_trans_fit) {
      if(is_inf_trans[m] == 1) {
        inf_trans[j] = m;
        j += 1;
      }
    }
  }
}

parameters {
  array[n_params] real logit_params;
  array[n_mult_params] real logit_mult_params;
  array[n_eh_inf_prob] real beta0_eh; // extra-household probability
  array[n_ih_inf_prob] real beta0_ih; // intra-household probability
  vector<lower=0, upper=1>[n_est] spec; // test specificities
  vector<lower=1 - spec, upper=1>[n_est] sens; // sensitivities, above the false-positive rate

}

transformed parameters {
  array[n_ih_inf_prob] real ih_prob;
  array[n_eh_inf_prob] real eh_prob;
  array[n_params] real params;
  array[n_mult_params] real mult_params;
  array[n_obs_type] matrix[n_unique_obs, n_states] obs_prob; // observation process, rows are negative/positive

  params = inv_logit(logit_params);
  mult_params = inv_logit(logit_mult_params);
  ih_prob = inv_logit(beta0_ih);
  eh_prob = inv_logit(beta0_eh);

  obs_prob = obs_fixed;
  for(i in 1:n_est) {
    obs_prob[est_test[i], 2,] = pos_state[i,] * sens[i] + (1 - pos_state[i,]) * (1 - spec[i]);
    obs_prob[est_test[i], 1,] = 1 - obs_prob[est_test[i], 2];
  }
}

model {

  profile("priors") {
  beta0_eh ~ normal(eh_prior[1], eh_prior[2]);
  beta0_ih ~ normal(ih_prior[1], ih_prior[2]);
  spec ~ beta(sp_prior[, 1], sp_prior[, 2]);
  sens ~ beta(se_prior[, 1], se_prior[, 2]);
  }

  // Parts of the transition matrix that depend only on parameters, built once
  // per log-density evaluation rather than at every step
  matrix[n_states, n_states] mult;
  matrix[n_states, n_states] base_trans;
  profile("base_trans") {
  mult = build_mult(transition_multiplier, n_mult_fit, mult_param_index,
                    mult_index, mult_params);
  base_trans = build_base_trans(trans, mult, n_trans_fit, param_index,
                                trans_index, is_inf_trans, is_dyn_col,
                                compete, params, epsilon);
  }

  // Parallelised forward algorithm (households are independent given params)
  profile("likelihood") {
  array[n_hh] int hh_indices;
  for(h in 1:n_hh) hh_indices[h] = h;

  target += reduce_sum(partial_log_lik, hh_indices, 1,
                       hh_size,
                       n_obs_type, n_states,
                       y, part_id, t_day,
                       obs_per_hh, hh_start_ind, hh_end_ind, hh_tmin, hh_tmax,
                       inf_states, n_ih_inf_prob,
                       trans_index, source_states, compete,
                       base_trans, mult, n_dyn, dyn_cols, n_inf_trans,
                       inf_trans, eh_idx, ih_prob, eh_prob,
                       obs_prob, init_probs, epsilon);
  }

}

generated quantities {
  // Per-household log-likelihood for loo/waic; empty (length 0) unless save_llik = 1.
  vector[save_llik ? n_hh : 0] llik_final;
  
  // Per-participant log forward probabilities; empty (0x0) unless save_states = 1.
  matrix[save_states ? sum(hh_size)*n_states : 0, save_states ? max(hh_tmax) : 0] logalpha;
  
  if(save_llik || save_states) {
    int row_offset = 0;
    matrix[n_states, n_states] mult = build_mult(transition_multiplier,
                                                 n_mult_fit, mult_param_index,
                                                 mult_index, mult_params);
    matrix[n_states, n_states] base_trans = build_base_trans(trans, mult,
                                                             n_trans_fit,
                                                             param_index,
                                                             trans_index,
                                                             is_inf_trans,
                                                             is_dyn_col,
                                                             compete, params,
                                                             epsilon);
    if(save_states) logalpha = rep_matrix(0, rows(logalpha), cols(logalpha));
    for(h in 1:n_hh) {
      int Th = hh_tmax[h];
      matrix[hh_size[h]*n_states, max(hh_tmax)] la =
        hh_logalpha(h, hh_size, n_obs_type, n_states, y, part_id, t_day,
                    obs_per_hh, hh_start_ind, hh_end_ind, hh_tmin, hh_tmax,
                    inf_states, n_ih_inf_prob, trans_index, source_states,
                    compete, base_trans, mult, n_dyn, dyn_cols, n_inf_trans,
                    inf_trans, eh_idx, ih_prob, eh_prob, obs_prob, init_probs,
                    epsilon);
      if(save_llik) llik_final[h] = hh_llik(la, hh_size[h], n_states, Th);
      if(save_states) logalpha[(row_offset+1):(row_offset+hh_size[h]*n_states), 1:Th] = la[, 1:Th];
      row_offset += hh_size[h]*n_states;
    }
  }
}
