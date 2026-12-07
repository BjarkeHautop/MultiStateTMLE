# Fit the initial hazard models

Source: [`R/fit-initial.R`](https://github.com/BjarkeHautop/MultiStateTMLE/blob/HEAD/R/fit-initial.R)

## Description

Fits the initial (nuisance) hazard model for each event process (Cox models, or HAL), and the baseline treatment model if requested, and expands the data to the grid of all observed event times up to `tau`. It also builds the discrete product state space of the processes that other processes’ hazards depend on. The result is the input to [`tmle_estimate()`](tmle_estimate.llms.md) and [`intervention_curve()`](intervention_curve.llms.md).

## Usage

``` r
fit_initial(
  data,
  models,
  tau,
  censoring = "censoring",
  treatment_model = NULL,
  arms = NULL,
  state_variables = list(),
  control = list(),
  hal_control = list(),
  verbose = FALSE
)
```

## Arguments

[TABLE]

## Details

HAL fits are experimental and require a `fit.hal()` function to be available on the search path. `hal_control` may contain `cut_time` (35), `cut_one_way` (15), `cut_tk` (3), `cut_tk_values` (`NULL`), `two_way` (`NULL`), `reduce_nk` (0.025), `sl` (a list of HAL library specifications, built from `cut_one_way`, `cut_tk`, `cut_tk_values` and `two_way` by default), `screen_two_way` (`FALSE`), `lambda_cvs`, `event_dependent_cv` (`FALSE`), `npenalize_vars` (`NULL`), `v_folds` (10), `seed` (`NULL`), `reduce_seed_dependence` (`FALSE`), `penalize_time` (`FALSE`) and `verbose` (`FALSE`), with defaults in parentheses.

Columns of `data` named after a process or a state variable, such as the event counts and marks that `simevent::simulate_events()` adds, are ignored: their values are recomputed from `event`.

## Value

An object of class `initial_fit`, a list with elements:

- `n`: the number of individuals.

- `tau`, `treatment_model` and `arms`: as given (`arms` with its default filled in).

- `models`: the hazard models, as a list of [`hazard_model()`](hazard_model.llms.md)s named by process.

- `processes`: a `data.table` with one row per process and columns `name`, `type` (`"terminal"`, `"recurrent"` or `"one_jump"`, inferred from the data), `model`, `at_risk` (whether the process has a `limit` or `at_risk` condition) and `tracked` (the number of its events tracked in the state space, see Counts; `NA` if no hazard depends on it).

- `cox_fits`: the fitted `survival::coxph()` model of each process, named by process. [`as_sim_model()`](as_sim_model.llms.md) builds a simulation model from them.

It also contains the internal elements used by [`tmle_estimate()`](tmle_estimate.llms.md), among them `tmp_long` (the expanded data with fitted hazards and clever weights) and `state_space`: its `states`, one row per state with the values of the state variables, and `jumps`, the state after a jump of each process from each state.

## Parallel computation

The hazards in each state are predicted in parallel on the [`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html) set in the session, if any, such as `mirai::daemons(4)` for 4 local processes.

## Counts

A process used in a model or an `at_risk` condition enters as its number of events so far. The hazards are computed in a finite state space, so each count is tracked only up to the value beyond which no term using it changes: 1 for `I(relapse >= 1)`, 3 for `pmin(relapse, 3)` or `factor(pmin(relapse, 3))`, and `k` for `event_time(relapse, k)`. A process that can happen at most once, by its `limit` or in the data, is tracked up to 1. Terms that never stop changing, such as a plain `relapse` of a recurrent process, a difference of counts such as `I(stop - restart)`, or an `at_risk` condition such as `~ stop == restart`, give an error. Use a capped term instead, or a [`state_variable()`](state_variable.llms.md) for a quantity that depends on several processes. The `tracked` column of `processes` gives the count tracked for each process.

The state space holds the states that can be reached from the start under the `at_risk` conditions, and those in the data.

## Marks

A value recorded at each event of a process, such as a comorbidity score recorded at each readmission, enters through one process per value, such as `readmission_0` and `readmission_1` for a score of 0 and 1, each with its own hazard model. A [`state_variable()`](state_variable.llms.md) gives the current value: it starts at the baseline covariate and is set by each event, as in `state_variable(start = ~ score, readmission_0 = 0, readmission_1 = 1)`. The hazards can then use it by name. An intervention on the event scales the hazards of all its processes, as in `scale_intensity(readmission_0 = 0.5, readmission_1 = 0.5)`, and `risk(readmission_0, readmission_1)` estimates the risk of each.

Only values that change at the events of the modelled processes can be used, as the state space holds the whole history the hazards depend on.

## Reduced weights

The clever weight of the targeting step is the inverse probability of remaining uncensored (times the inverse probability of the treatment arm given `a` in [`tmle_estimate()`](tmle_estimate.llms.md)). When the censoring hazard depends on more than the hazards of the other processes do, the reduced weight replaces it by its expectation given the reduced state, the history those hazards depend on, which can be less variable. It is experimental, and computed by:

- `"regression"`: a SuperLearner regression of the weight on the reduced state and the time, among the rows with a positive weight. Needs the SuperLearner package.

- `"aj"`: the ratio of the probabilities of each individual’s reduced state without censoring and under the censoring model `reduced_censoring`, given their baseline covariates, by Aalen-Johansen propagation over the state space. Not supported with `fit = "hal"`.

## Examples

``` r
# Illness-death data: illness is an illness that can occur once, death ends
# follow-up, and so does censoring. One row per event:
head(illness_death)
#>   id      time     event  biomarker treatment
#> 1  1 2.8926838 censoring  0.2724785         1
#> 2  2 0.1282264   illness  0.3572619         0
#> 3  2 1.2558891     death  0.3572619         0
#> 4  3 0.6567113     death -0.8616620         0
#> 5  4 0.1752960   illness  0.8083350         1
#> 6  4 0.2409278     death  0.8083350         1

# One hazard model per process. The death hazard depends on whether the
# individual has fallen ill, and the illness can occur at most once:
fit <- fit_initial(
  illness_death,
  models = list(
    hazard_model(illness ~ biomarker + treatment, limit = 1),
    death ~ biomarker + treatment + illness,
    censoring ~ biomarker
  ),
  tau = 1
)
fit
#> Initial fit of 200 individuals up to tau = 1
#> 
#>         name     type                                   model at_risk tracked
#>       <char>   <char>                                  <char>  <lgcl>   <int>
#> 1:   illness one_jump         illness ~ biomarker + treatment    TRUE       1
#> 2:     death terminal death ~ biomarker + treatment + illness   FALSE      NA
#> 3: censoring terminal                   censoring ~ biomarker   FALSE      NA

# The process types are inferred from the data, and the hazard models are
# kept for reference:
fit$processes
#>         name     type                                   model at_risk tracked
#>       <char>   <char>                                  <char>  <lgcl>   <int>
#> 1:   illness one_jump         illness ~ biomarker + treatment    TRUE       1
#> 2:     death terminal death ~ biomarker + treatment + illness   FALSE      NA
#> 3: censoring terminal                   censoring ~ biomarker   FALSE      NA
fit$models$death
#> Hazard model: death ~ biomarker + treatment + illness

# With a baseline treatment, a treatment model prepares estimates under
# both arms, for `a` in tmle_estimate():
fit_treated <- fit_initial(
  illness_death,
  models = list(
    hazard_model(illness ~ biomarker + treatment, limit = 1),
    death ~ biomarker + treatment + illness,
    censoring ~ biomarker
  ),
  tau = 1,
  treatment_model = treatment ~ biomarker
)
fit_treated
#> Initial fit of 200 individuals up to tau = 1
#> 
#>         name     type                                   model at_risk tracked
#>       <char>   <char>                                  <char>  <lgcl>   <int>
#> 1:   illness one_jump         illness ~ biomarker + treatment    TRUE       1
#> 2:     death terminal death ~ biomarker + treatment + illness   FALSE      NA
#> 3: censoring terminal                   censoring ~ biomarker   FALSE      NA
#> 
#> Treatment model: treatment ~ biomarker, prepared for arms a = 0, 1

# Data simulated with simevent can be passed as is. Here relapse is
# recurrent, and the death hazard grows with the number of relapses so far.
# factor(pmin(relapse, 3)) gives an effect of each count up to 3, so 3
# relapses are tracked:
if (requireNamespace("simevent", quietly = TRUE)) {
  model <- simevent::sim_model(
    biomarker = simevent::sim_covariate(function(N) rnorm(N)),
    relapse = simevent::sim_process("transient", eta = 0.6, nu = 1),
    death = simevent::sim_process("terminal", eta = 0.2, nu = 1),
    censoring = simevent::sim_process("censoring", eta = 0.2, nu = 1),
    effects = list(
      simevent::sim_effect(relapse ~ biomarker, coef = 0.5),
      simevent::sim_effect(death ~ relapse, coef = 0.4)
    )
  )
  relapses <- simevent::simulate_events(model, n = 200, seed = 1)

  fit_initial(
    relapses,
    models = list(
      relapse ~ biomarker,
      death ~ biomarker + factor(pmin(relapse, 3)),
      censoring ~ biomarker
    ),
    tau = 2
  )
}
#> Initial fit of 200 individuals up to tau = 2
#> 
#>         name      type                                        model at_risk
#>       <char>    <char>                                       <char>  <lgcl>
#> 1:   relapse recurrent                          relapse ~ biomarker   FALSE
#> 2:     death  terminal death ~ biomarker + factor(pmin(relapse, 3))   FALSE
#> 3: censoring  terminal                        censoring ~ biomarker   FALSE
#>    tracked
#>      <int>
#> 1:       3
#> 2:      NA
#> 3:      NA
```
