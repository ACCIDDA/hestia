# Estimating Test Sensitivity and Specificity

## Estimating test characteristics using {estimate_test()} in {hestia}

In the standard parameterisation of {hestia} the test characteristics
(i.e. the emission probabilities) are treated as known. This vignette
shows how to estimate them. This is an extension to the basic
parameterisation, so please read [the SIR
vignette](https://accidda.github.io/hestia/articles/SIR.md) first for a
guide on how to specify the observation process model.

The section [‘Specifying the model’](#specifying-the-model) discusses
the practicalities of providing the priors to the observation process
model in R. The sections following this provide a more in depth look at
how to approach this and some of the potential pitfalls.

## Specifying the model

### Priors on the test characteristics

You can define the test characteristics in three ways.

**The first** is to provide the probability of a positive test directly
for each state (or “compartment”). Here the emission probabilities are
fixed rather than estimated by the model:

``` r

obs_process <- make_observation_model(
  pcr = c(S = 0.01, I = 0.95, R = 0.01) 
)
```

**The second** is to pass priors for the test characteristics to
[`estimate_test()`](https://accidda.github.io/hestia/reference/estimate_test.md)
in the form of the Beta distribution -
Beta$`(\text{shape1}, \text{shape2})`$ - and to specify which states are
defined by a positive test. Here `sens` and `spec` become parameters to
be estimated. e.g.

``` r

obs_process <- make_observation_model(
  pcr = estimate_test(positive = "I",  # Defines I(nfected) as the hidden state with a positive PCR test
                      sens = beta_prior(shape1 = 30, shape2 = 3),  # Using the Beta distribution
                      spec = beta_prior(shape1 = 30, shape2 = 3))
)
```

**The third** is to supply the priors for `sens` and `spec` as mean and
standard deviation. e.g.

``` r

obs_process <- make_observation_model(
  pcr = estimate_test(positive = "I",  
                      sens = beta_prior(mean = 0.9, sd = 0.05),  
                      spec = beta_prior(mean = 0.8, sd = 0.07))
)
```

Please note that the distributions are not used precisely as specified
in the model.  
For more details on this please see the [mirror-image
problem](#the-mirror-image-problem) section.

A combination of these can also be used, if for example you are
confident about the test characteristics of one test, but wish to
estimate them for another. e.g.

``` r

obs_process <- make_observation_model(
  pcr = estimate_test(positive = "I",  
                      sens = beta_prior(shape1 = 30, shape2 = 3),
                      spec = beta_prior(shape1 = 30, shape2 = 3)),
  igg = c(S = 0.01, I = 0.01, R = 0.8)
)
```

### Fitting and reading the output

Once
[`make_observation_model()`](https://accidda.github.io/hestia/reference/make_observation_model.md)
is specified, fitting is unchanged from the [standard
usage](https://accidda.github.io/hestia/articles/SIR.md). This example
fits a basic SIR infection process model, estimating the recovery rate,
to the bundled `sir` data, using the PCR and IgG observation process
model from the previous chunk:

``` r

# Basic SIR infection process model, estimating the recovery rate
inf_process <- make_infection_model(
  transmit(from = "S", to = "I"),
  progress(from = "I", to = "R", gamma = NA)
)

fit <- run_model(
  inf_model = inf_process,
  obs_model = obs_process,
  data = sir,
  init_probs = c(1 - 2 * 1e-10, 1e-10, 1e-10),
  stan_opts = stan_options(iter = 1000)
)
```

Estimated test characteristics appear in the draws alongside the other
parameters, on the probability scale, named `sens_<test>` and
`spec_<test>` (for example `sens_pcr` and `spec_pcr`). Every draw
satisfies `sens_pcr > 1 - spec_pcr`.

``` r

posterior::summarise_draws(
  posterior::subset_draws(fit, variable = c("sens_pcr", "spec_pcr")),
  "mean", "median", ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
)

# Prior vs posterior for sensitivity
sens_draws <- as.vector(posterior::extract_variable(fit, "sens_pcr"))

ggplot(data.frame(sens = sens_draws), aes(sens)) +
  geom_density(aes(colour = "Posterior")) +
  stat_function(aes(colour = "Input prior"), fun = dbeta, args = list(30, 3)) +
  labs(x = "Sensitivity", y = "Density", colour = NULL) +
  theme_minimal()
```

## Why estimate test characteristics?

In the basic implementation the observation process model is specified
by a fixed probability of testing positive in each state. In practice,
the sensitivity and specificity of a test are rarely known exactly.
Values from a manufacturer or a validation study come with uncertainty,
and they may not carry over to the setting of your study (different
sampling, different lab, different variant etc).

Rather than fixing these values, {hestia} can treat the test
characteristics as parameters and estimate them alongside the
transmission parameters. This provides additional flexibility in the
model and provides you with a posterior probability for these test
characteristics.

## Conversion from test characteristic to emission probabilities

### What the model needs

{hestia} fits a hidden Markov model. Conceptually, each person moves
between hidden states (such as S\[usceptible\], I\[nfected\] and
R\[ecovered\]), and on each test day we see a test result rather than
the state itself. The states and observed results are linked together by
emission probabilities, which are the probability of each test result
given the true state,

``` math
P(\text{result} \mid \text{state}).
```

These are properties of the test and do not depend on the prior
probability of infection.

### Sensitivity and specificity

A test is designed to detect some target. This could be RNA for a viral
PCR; antibody titre above a threshold for serology; or even a clinical
observation. For each test you say which state the target is expected to
be present in. e.g. for PCR in an SIR model, the target is expected to
be present in I and absent in S and R (note here that I\[nfected\] is
defined by target presence rather than clinical syndrome, and
R\[ecovered\] is defined by target clearance. This may not be the right
conceptualisation for your model).

The two test characteristics are then defined relative to the target:

- **Sensitivity (`sens`)**: the probability of a positive test result
  when the target is present.
- **Specificity (`spec`)**: the probability of a negative result when
  the target is absent. A false positive is therefore
  $`1 - \text{spec}`$.

### Building the emission matrix

Each state takes one of two values, depending on whether the target is
present:

| State | Target present? | P(positive \| state) | P(negative \| state) |
|-------|-----------------|----------------------|----------------------|
| S     | No              | $`1 - \text{spec}`$  | $`\text{spec}`$      |
| I     | Yes             | $`\text{sens}`$      | $`1 - \text{sens}`$  |
| R     | No              | $`1 - \text{spec}`$  | $`\text{spec}`$      |

So two values, `sens` and `spec`, fill the whole table. With `sens` =
0.9 and `spec` = 0.98 the PCR emission probabilities are:

|          | S    | I   | R    |
|----------|------|-----|------|
| Positive | 0.02 | 0.9 | 0.02 |
| Negative | 0.98 | 0.1 | 0.98 |

### How a test result is used

At each time step the model:

1.  predicts each person’s hidden state probabilities from the previous
    step and the household transmission process, then
2.  weights each state by the probability of the observed result: the
    `positive` row if the test was positive, the `negative` row if
    negative, then
3.  rescales so the state probabilities sum to one (softmax).

For example, suppose a person’s predicted probabilities before testing
are S = 0.7, I = 0.2, R = 0.1 and their PCR is positive:

| State | Prior | Likelihood, P(+ \| state) | Unnormalised weights | Normalised posterior, P(state \| positive) |
|----|----|----|----|----|
| S | 0.7 | 1 - Specificity = 0.02 | 0.7 \* 0.02 = 0.014 | 0.071 |
| I | 0.2 | Sensitivity = 0.9 | 0.2 \* 0.9 = 0.18 | 0.918 |
| R | 0.1 | 1 - Specificity = 0.02 | 0.1 \* 0.02 = 0.002 | 0.010 |

After the positive result the person is very likely to be in I. This
probability, $`P(\text{I} \mid \text{positive})`$, is a positive
predictive value. Note that it is an **output** of the model, not an
input. It depends on the predicted probability of infection, which in
turn depends on household exposure and the person’s other results.
`sens` and `spec` by contrast are constant across people and time within
a given parameter draw.

Results from different tests, or from the same test on different days,
are assumed to be independent given their corresponding hidden states at
that time point given the model parameters

## The mirror-image problem

### Why it happens

If you swap the labels “target present” and “target absent” and replace
`sens` with $`1 - \text{spec}`$ and `spec` with $`1 - \text{sens}`$ then
emission matrix is unchanged apart from which state it is attached to.
So a test with sensitivity = 0.95 and specificity = 0.95, where most
people are in S, can explain the data almost as well as a test with
sensitivity = 0.05 and specificity = 0.05, where most people are in I.  
How much of an issue this is depends on the model and data.

The household transmission structure and the initial state probabilities
break this symmetry in principle. A prior that favours the ‘correct’
solution can also lower the probability of the mirror image. However,
none of these reliably removes the mirror image problem. When present
some MCMC chains can settle on the mirror image and never leave.

### The constraint hestia uses

{hestia} rules out the mirror image by requiring

``` math
\text{sens} > 1 - \text{spec},
```

that is, a positive result is more likely when the target is present
than when it is absent, i.e. Youden’s index
$`J = \text{sens} + \text{spec} - 1`$ is positive. Any test where a
positive result means the target is more likely to be present than a
negative result satisfies this, so the constraint excludes only exactly
uninformative or inversely informative tests.

The constraint is built into the parameter space, so no sampler can
visit the mirror image.

### What this means for your priors

The constraint restricts the joint prior to pairs where
$`\text{sens} + \text{spec} > 1`$. Pairs outside that region have zero
prior density (the remaining density is rescaled to integrate to one).

For example, if both input priors are uniform, the allowed region is the
triangle above the line $`\text{sens} + \text{spec} = 1`$ in the unit
square. Half of the joint prior probability is therefore removed by the
constraint and the resulting marginal priors are not uniform: higher
values of either characteristic leave more possible values for the
other. The constraint also makes sensitivity and specificity dependent
in the joint prior.

The effect of this correction depends on both input priors. It is small
when they place little probability outside the “allowed” region, but can
be substantial for vague priors or priors concentrated near that
region’s boundary.

## Choosing priors

{hestia} uses the Beta distribution for priors in the Stan model. You
can either supply the priors directly using the beta distribution or as
central estimates which are then converted.

### The Beta distribution

`sens` and `spec` are probabilities, so a $`\text{Beta}(\alpha, \beta)`$
prior, which only takes values between 0 and 1, is a natural choice. Its
mean is $`\alpha / (\alpha + \beta)`$, and for a given mean, a larger
$`\alpha + \beta`$ gives a narrower prior.

One way to view $`\alpha`$ and $`\beta`$ is as pseudo-counts. For
sensitivity, a $`\text{Beta}(\alpha, \beta)`$ prior carries about as
much information as testing $`\alpha + \beta`$ people known to have the
target and seeing $`\alpha`$ positive and $`\beta`$ negative results.
For specificity, it has a similar interpretation to testing people known
*not* to have the target and seeing $`\alpha`$*negative* and
$`\beta`$*positive* results. These are called pseudo-counts (rather than
counts) because the shape parameters can include information from a
starting prior as well as observed results.

For example, suppose in a validation study 90 of 100 people known to
have the target test positive. Starting from a flat
$`\text{Beta}(1, 1)`$ prior, this gives
$`\text{Beta}(1 + 90, 1 + 10) = \text{Beta}(91, 11)`$, which can then be
used as the input prior for sensitivity parameter.

The plot compares the input prior for sensitivity (solid) with the
effective prior once the constraint is applied (dotted). The input prior
for specificity is $`\text{Beta}(2, 2)`$ throughout. To obtain the
dotted line, the solid line is multiplied at each sensitivity value by
the prior probability that specificity satisfies the constraint, then
rescaled so that the area under it is one.

![](estimate-test-characteristics_files/figure-html/beta-shapes-1.png)

### Choosing a prior from an estimate and its uncertainty

[`beta_prior()`](https://accidda.github.io/hestia/reference/beta_prior.md)
accepts a mean and standard deviation for the Beta prior. A published
estimate can help you choose the prior mean. Its standard error can help
you choose the prior standard deviation, but the two are not necessarily
equal. The standard error describes uncertainty in the published
estimate. The prior standard deviation describes your uncertainty about
the test characteristic in your study.

For a Beta distribution with mean $`m`$ and standard deviation $`s`$,

``` math
k = \frac{m(1 - m)}{s^2} - 1, \qquad a = m k, \qquad b = (1 - m) k.
```

Here $`k = a + b`$ is the prior concentration.
[`beta_prior()`](https://accidda.github.io/hestia/reference/beta_prior.md)
uses these formulas to convert the supplied mean and standard deviation
to shape parameters.

A few practical points:

- **Confidence intervals.** If you only have a 95% interval, a rough
  standard error is (upper − lower) / 3.92. For example, a reported
  sensitivity of 0.95 (95% CI 0.90 to 0.98) gives a standard error of
  about 0.02. Intervals near 0 or 1 are often asymmetric, so treat this
  as an approximation. Use this estimated standard error as a starting
  point when choosing the prior standard deviation.
- **Not every prior standard deviation is possible.** It must be less
  than $`\sqrt{m(1 - m)}`$. Near 0 or 1 this limit is small. For
  example, a prior with mean specificity 0.99 cannot have a standard
  deviation of 0.1.
- **Raw validation counts.** If a validation study found $`x`$ positives
  among $`n`$ people with the target, $`\text{Beta}(x + 1, n - x + 1)`$
  is a natural prior. For 90 of 100, that is $`\text{Beta}(91, 11)`$.

### Should the prior standard deviation equal the published standard error?

Not necessarily. A published standard error reflects sampling
uncertainty in the validation study. It does not account for possible
differences between that study and yours. For example, sampling or
laboratory methods may differ. You may choose a larger prior standard
deviation to reflect that additional uncertainty, and check how the
results change with different choices.

### What the data can tell you

How much the data can update each prior depends on the study:

- **Specificity** is informed by people who are almost certainly
  uninfected, such as isolated positive results in households with no
  other evidence of infection. With frequent testing and few infections,
  the data can say a lot about specificity.
- **Sensitivity** is informed by negative results in the middle of a run
  of positives. With infrequent testing or short lived infections, these
  are rare so the prior typically matters more.

Test characteristics are also correlated with other parameters:

- A low specificity and a high extra-household infection probability can
  both explain isolated positives.
- A low sensitivity and a short infectious period or infrequent sampling
  can both explain an infection episode with few positive results.

When the data cannot separate these, the posterior will lean on the
prior. That is fine, but it means the prior deserves as much thought as
the model structure. Reviewing how much the prior and posterior
densities change is an important part of reviewing the impact of these
decisions.

### Recommendations

1.  **Use informative priors where you can.** Draw on the manufacturer’s
    data, validation studies or something sensible from the literature.
    Prefer a prior centred on a realistic value with a widened prior
    standard deviation to a vague one.
2.  **Consider fixing what you know well.** If one test’s
    characteristics are well established, consider fixing it and
    estimating any others. This removes a source of non-identifiability.
3.  **Compare prior and posterior.** If the posterior looks just like
    the prior, the data have not informed that parameter, and the
    results depend on your choice of prior.
4.  **Check sensitivity to the prior.** Refit with a wider or shifted
    prior and see whether the transmission parameters you care about
    change.
5.  **Look at the joint posterior.** Plot `sens` and `spec` against the
    extra-household infection probability and recovery rate to spot the
    trade-offs described above.
