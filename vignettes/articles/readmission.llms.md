# Case Study: Readmissions after Colorectal Cancer

Source: [`vignettes/articles/readmission.qmd`](https://github.com/BjarkeHautop/MultiStateTMLE/blob/HEAD/vignettes/articles/readmission.qmd)

``` r
library(MultiStateTMLE)
library(simevent)
```

In this article we analyse the `readmission` data from the [frailtypack](https://CRAN.R-project.org/package=frailtypack) package, on hospital readmissions and deaths after surgery for colorectal cancer.

Some of the estimates are slow, so we compute them [in parallel](../../reference/fit_initial.llms.md#parallel-computation) on 4 local processes:

``` r
mirai::daemons(4)
```

# The Data

The data contains 403 patients. A patient can be readmitted to hospital any number of times and is followed until death or censoring. Each row covers the time between two consecutive events, measured in days:

``` r
data(readmission, package = "frailtypack")
head(readmission)
#>   id enum t.start t.stop time event      chemo    sex dukes charlson death
#> 1  1    1       0     24   24     1    Treated Female     D        3     0
#> 2  1    2      24    457  433     1    Treated Female     D        0     0
#> 3  1    3     457   1037  580     0    Treated Female     D        0     0
#> 4  2    1       0    489  489     1 NonTreated   Male     C        0     0
#> 5  2    2     489   1182  693     0 NonTreated   Male     C        0     0
#> 6  3    1       0     15   15     1 NonTreated   Male     C        3     0
```

A row ends with a readmission if `event` is 1 and with death if `death` is 1. `fit_initial()` expects one row per event, so we reshape the data and switch to years as the time scale:

``` r
raw <- readmission[order(readmission$id, readmission$t.start), ]

events <- data.frame(
  id = raw$id,
  time = raw$t.stop / 365.25,
  event = ifelse(
    raw$event == 1,
    "readmission",
    ifelse(raw$death == 1, "death", "censoring")
  )
)
events$event <- factor(
  events$event,
  levels = c("readmission", "death", "censoring")
)
```

As baseline covariates we take each patient’s values in their first row, coded as 0/1 indicators: chemotherapy (`chemo`), sex (`female`), Dukes tumour stage C or D (`dukes_c` and `dukes_d`, with stages A–B as reference), and a Charlson comorbidity index above 0 (`charlson`):

``` r
first <- raw[!duplicated(raw$id), ]
covariates <- data.frame(
  id = first$id,
  chemo = as.integer(first$chemo == "Treated"),
  female = as.integer(first$sex == "Female"),
  dukes_c = as.integer(first$dukes == "C"),
  dukes_d = as.integer(first$dukes == "D"),
  charlson = as.integer(first$charlson != "0")
)

readm <- merge(events, covariates, by = "id")
head(readm)
#>   id       time       event chemo female dukes_c dukes_d charlson
#> 1  1 0.06570842 readmission     1      1       0       1        1
#> 2  1 1.25119781 readmission     1      1       0       1        1
#> 3  1 2.83915127   censoring     1      1       0       1        1
#> 4  2 1.33880903 readmission     0      0       1       0        0
#> 5  2 3.23613963   censoring     0      0       1       0        0
#> 6  3 0.04106776 readmission     0      0       1       0        1
table(readm$event)
#> 
#> readmission       death   censoring 
#>         458         109         294
```

> **NOTE:**
>
> The Charlson index is recorded again at every readmission, and for 96 patients it changes during follow-up. For now we only use the value at the start of follow-up. The updated values come in at the end, in [Updating the Charlson Index](#updating-the-charlson-index).

# Fitting the Hazards

Both the readmission and the death hazard depend on the baseline covariates and on how many times the patient has already been readmitted. We can’t use the count `readmission` directly, because readmission can happen any number of times and the hazards are computed on a [finite state space](../../reference/fit_initial.llms.md#counts). Instead we use `pmin(readmission, 2)`, which separates 0, 1, and 2 or more earlier readmissions. We look 3 years ahead:

``` r
models <- list(
  readmission ~ chemo + female + dukes_c + dukes_d + charlson +
    pmin(readmission, 2),
  death ~ chemo + female + dukes_c + dukes_d + charlson +
    pmin(readmission, 2),
  censoring ~ chemo + dukes_c + dukes_d
)
fit <- fit_initial(
  readm,
  models = models,
  tau = 3,
  treatment_model = chemo ~ female + dukes_c + dukes_d + charlson
)
fit
#> Initial fit of 403 individuals up to tau = 3
#> 
#>           name      type
#>         <char>    <char>
#> 1: readmission recurrent
#> 2:       death  terminal
#> 3:   censoring  terminal
#>                                                                                 model
#>                                                                                <char>
#> 1: readmission ~ chemo + female + dukes_c + dukes_d + charlson + pmin(readmission, 2)
#> 2:       death ~ chemo + female + dukes_c + dukes_d + charlson + pmin(readmission, 2)
#> 3:                                              censoring ~ chemo + dukes_c + dukes_d
#>    at_risk tracked
#>     <lgcl>   <int>
#> 1:   FALSE       2
#> 2:   FALSE      NA
#> 3:   FALSE      NA
#> 
#> Treatment model: chemo ~ female + dukes_c + dukes_d + charlson, prepared for arms a = 0, 1
```

The `treatment_model`, a logistic regression for chemotherapy, is needed later when we look at the effect of chemotherapy. In the Cox fits, each earlier readmission (counting up to 2) roughly doubles both the readmission and the death hazard:

``` r
exp(coef(fit$cox_fits$readmission))
#>                chemo               female              dukes_c 
#>            0.8179932            0.6783905            1.2100884 
#>              dukes_d             charlson pmin(readmission, 2) 
#>            2.4908218            1.5325724            2.1306688
exp(coef(fit$cox_fits$death))
#>                chemo               female              dukes_c 
#>            2.1780075            0.9390251            3.5776888 
#>              dukes_d             charlson pmin(readmission, 2) 
#>           19.2577397            1.0644779            2.0314842
```

# Fewer Readmissions

With no intervention, the estimated 3-year risk of death is:

``` r
observed <- tmle_estimate(fit, risk(death))
observed
#> TMLE estimate of risk(death)
#> without intervention
#> 
#>    target  estimate         se     lower     upper
#>    <char>     <num>      <num>     <num>     <num>
#> 1:  death 0.2650257 0.02275155 0.2204335 0.3096179
#> 
#> Initial estimate: 0.265; no targeting needed, as it already solves the EIC equation
```

For a recurrent event like readmission, `risk()` instead gives the expected number of events by `tau`:

``` r
observed_readmissions <- tmle_estimate(fit, risk(readmission))
coef(observed_readmissions)
#> readmission 
#>     1.07537
```

Now suppose better follow-up care cut the readmission hazard in half. The risk of death would then be:

``` r
halved <- tmle_estimate(fit, risk(death), scale_intensity(readmission = 0.5))
halved
#> TMLE estimate of risk(death)
#> under scale_intensity(readmission = 0.5)
#> 
#>    target  estimate         se     lower     upper
#>    <char>     <num>      <num>     <num>     <num>
#> 1:  death 0.2080728 0.02682564 0.1554955 0.2606501
#> 
#> Initial estimate: 0.2301; converged after 1 targeting step
```

This time the initial estimate was off target, so one targeting step was needed.

## The Intervention Curve

`intervention_curve()` shows how the expected number of readmissions and the risk of death change as we scale the readmission hazard by factors from 0 (no readmissions at all) to 1 (no intervention):

``` r
curve <- intervention_curve(
  fit,
  risk(death),
  exposure = risk(readmission),
  alpha = c(0, 0.25, 0.5, 0.75, 1)
)
curve
#> Intervention curve of risk(death) against risk(readmission)
#> over 5 scalings of the intensity of readmission
#> 
#>    alpha target exposure_estimate exposure_se  estimate         se     lower
#>    <num> <char>             <num>       <num>     <num>      <num>     <num>
#> 1:  0.00  death         0.0000000  0.00000000 0.1494664 0.02227752 0.1058032
#> 2:  0.25  death         0.1952471  0.01535786 0.1850900 0.02786451 0.1304766
#> 3:  0.50  death         0.4156054  0.03173125 0.2080728 0.02716400 0.1548324
#> 4:  0.75  death         0.6874005  0.05403058 0.2299393 0.02279450 0.1852630
#> 5:  1.00  death         1.0753699  0.10381556 0.2650257 0.02297042 0.2200045
#>        upper
#>        <num>
#> 1: 0.1931295
#> 2: 0.2397035
#> 3: 0.2613133
#> 4: 0.2746157
#> 5: 0.3100469
```

``` r
ce <- curve$estimate

plot(
  ce$exposure_estimate,
  ce$estimate,
  type = "b",
  pch = 19,
  las = 1,
  bty = "l",
  ylim = range(ce$lower, ce$upper),
  xlab = "Expected readmissions within 3 years",
  ylab = "Risk of death within 3 years"
)
arrows(
  ce$exposure_estimate,
  ce$lower,
  ce$exposure_estimate,
  ce$upper,
  angle = 90,
  code = 3,
  length = 0.04
)
```

![Estimated risk of death within 3 years plotted against the expected number of readmissions within 3 years, across interventions that scale the readmission hazard, with 95% confidence intervals. The risk of death increases with the number of readmissions.](readmission_files/figure-html/intervention-plot-1.png)

If all readmissions could be prevented, the risk of death would fall from 0.265 to 0.149.

> **WARNING:**
>
> Factors above 1 are allowed too. But each readmission increases the hazard of the next, so the expected number of readmissions grows fast with the factor, and estimates that far from the observed data are imprecise. We therefore stop at 1.

## Calibrating to Fewer Readmissions

Halving the hazard doesn’t tell us how many readmissions are avoided. With `calibrate()` we can set the target directly and ask what happens if there were 20% fewer readmissions:

``` r
calibrated <- tmle_estimate(
  fit,
  risk(death),
  calibrate(risk(readmission), relative_change(0.8))
)
calibrated
#> TMLE estimate of risk(death)
#> under calibrate(risk(readmission), relative_change(0.8))
#> 
#>    quantity  estimate         se     lower     upper
#>      <char>     <num>      <num>     <num>     <num>
#> 1:    alpha 0.8676271 0.01533759 0.8375660 0.8976883
#> 2:    theta 0.8602959 0.08305245 0.6975161 1.0230757
#> 
#> Estimates under the calibrated intervention:
#>    target  estimate         se     lower     upper  se_crude
#>    <char>     <num>      <num>     <num>     <num>     <num>
#> 1:  death 0.2438145 0.02240827 0.1998952 0.2877339 0.0222625
```

To get there, the readmission hazard has to be scaled by 0.87, and the risk of death falls by 2.1 percentage points.

# Chemotherapy and Readmissions

Patients who got chemotherapy are readmitted less often, yet their death hazard is higher given their covariates. How much of the effect of chemotherapy on death runs through readmissions? To find out, we estimate the risk of death in three scenarios: everyone gets chemotherapy, no one does, and everyone gets it but is readmitted at the rate of untreated patients:

``` r
treated <- tmle_estimate(fit, risk(death), a = 1)
untreated <- tmle_estimate(fit, risk(death), a = 0)
treated_calibrated <- tmle_estimate(
  fit,
  risk(death),
  calibrate(risk(readmission), relative_change(1), reference_a = 0),
  a = 1
)
treated_calibrated
#> TMLE estimate of risk(death)
#> under calibrate(risk(readmission), relative_change(1), reference_a = 0), with a = 1
#> 
#>    quantity estimate        se    lower    upper
#>      <char>    <num>     <num>    <num>    <num>
#> 1:    alpha 1.414386 0.1655759 1.089864 1.738909
#> 2:    theta 1.366108 0.1843114 1.004864 1.727351
#> 
#> Estimates under the calibrated intervention:
#>    target  estimate         se     lower     upper   se_crude
#>    <char>     <num>      <num>     <num>     <num>      <num>
#> 1:  death 0.3620393 0.04636563 0.2711643 0.4529143 0.04093616
```

To give treated patients the same readmission rate as untreated patients, their readmission hazard has to be multiplied by 1.41. `calibrated_contrasts()` then splits the total effect into the part that goes through readmissions and the rest:

``` r
contrasts <- calibrated_contrasts(treated, untreated, treated_calibrated)
contrasts
#> Decomposition of the effect of a on death into mediated and calibrated contrasts
#> 
#>    target   contrast    estimate         se        lower       upper
#>    <char>     <char>       <num>      <num>        <num>       <num>
#> 1:  death      total  0.08862993 0.04184973  0.006605963 0.170653895
#> 2:  death   mediated -0.04468199 0.02668420 -0.096982067 0.007618091
#> 3:  death calibrated  0.13331192 0.05002816  0.035258529 0.231365305
```

We estimate that chemotherapy increases the risk of death by 8.9 percentage points. The drop in readmissions lowers the risk by 4.5 points, so the increase comes from the part of the effect that doesn’t go through readmissions.

> **WARNING:**
>
> Chemotherapy was not randomised, so these are causal effects only if the covariates in the treatment and hazard models capture every reason why some patients got chemotherapy and others didn’t. The higher risk of death among treated patients could well be confounding by indication, for example if, within each Dukes stage, chemotherapy went to the patients with the worst prognosis.

# Checking the Analysis by Simulation

With only 403 patients, how much can we trust these estimates? The real data can’t tell us, since the true values are unknown. Instead we build a simulation model from the fitted hazards and check the analysis there. `as_sim_model()` turns the Cox fits into a [simevent](https://github.com/BjarkeHautop/simevent) model that resamples the patients’ covariates and simulates readmissions, deaths and censoring from the fitted hazards:

``` r
sim_readm <- as_sim_model(fit, readm)
sim_readm
#> <sim_model>
#>   5 covariate(s): chemo, female, dukes_c, dukes_d, charlson
#>   3 process(es): readmission, death, censoring
#>   15 effect(s):
#>     readmission ~ -0.2009012 * chemo
#>     readmission ~ -0.3880322 * female
#>     readmission ~ 0.1906934 * dukes_c
#>     readmission ~ 0.9126127 * dukes_d
#>     readmission ~ 0.4269476 * charlson
#>     readmission ~ 0.7564359 * pmin(readmission, 2)
#>     death ~ 0.7784105 * chemo
#>     death ~ -0.06291302 * female
#>     death ~ 1.274717 * dukes_c
#>     death ~ 2.957913 * dukes_d
#>     death ~ 0.06248442 * charlson
#>     death ~ 0.7087667 * pmin(readmission, 2)
#>     censoring ~ 0.3118315 * chemo
#>     censoring ~ 0.003333736 * dukes_c
#>     censoring ~ 0.4761185 * dukes_d
```

## The True Values

In the simulation model we can get the true values of the estimands by simulating a large number of patients without censoring. The function below returns the true expected number of readmissions and risk of death within 3 years under a given intervention. The intervention is passed on to simevent’s `intervene` argument: a factor on a process scales its hazard, and a value for a covariate sets that covariate for everyone:

``` r
true_values <- function(intervene, n = 5e4) {
  sim <- simulate_events(
    sim_readm,
    n = n,
    cens = 0,
    intervene = intervene,
    seed = 1
  )
  c(
    readmission = sum(sim$event == "readmission" & sim$time <= 3) / n,
    death = event_risk(sim, sim_readm, "death", tau = 3)$risk
  )
}

truth_observed <- true_values(list())
truth_observed
#> readmission       death 
#>     1.06854     0.26258
```

These agree with the estimates from the real data, 1.075 and 0.265. That is to be expected, since the simulation model is just the fitted model.

For the calibrated intervention we need the factor on the readmission hazard that leads to 20% fewer readmissions. We find it with `uniroot()`:

``` r
true_alpha <- uniroot(
  function(alpha) {
    true_values(list(readmission = alpha), n = 2e4)["readmission"] -
      0.8 * truth_observed["readmission"]
  },
  interval = c(0.5, 1),
  tol = 0.005
)$root
true_alpha
#> [1] 0.8353347
```

## Re-running the Analysis

Next we simulate a new dataset of 403 patients, this time with censoring, and run the analysis again. Simulated patients who are still alive when the fitted baseline hazards end get the event `max_cens`, which we treat as censoring:

``` r
sim <- simulate_events(sim_readm, n = 403, seed = 2)
sim$event[sim$event == "max_cens"] <- "censoring"
sim$event <- droplevels(sim$event)
head(sim)
#> Key: <id>
#>       id       time       event chemo female dukes_c dukes_d charlson
#>    <int>      <num>      <fctr> <num>  <num>   <num>   <num>    <num>
#> 1:     1 2.89785876   censoring     1      0       0       0        0
#> 2:     2 0.51259136 readmission     1      0       0       1        0
#> 3:     2 1.12292039       death     1      0       0       1        0
#> 4:     3 0.22690524       death     1      0       0       1        0
#> 5:     4 0.08046487 readmission     0      1       0       1        1
#> 6:     4 0.60740693       death     0      1       0       1        1
#>    readmission
#>          <num>
#> 1:           0
#> 2:           1
#> 3:           1
#> 4:           0
#> 5:           1
#> 6:           1
table(sim$event)
#> 
#> readmission       death   censoring 
#>         503         115         288
```

The simulated data has the same format as `readm`, so we fit the models just as before:

``` r
sim_fit <- fit_initial(sim, models = models, tau = 3)

sim_estimates <- list(
  observed = tmle_estimate(sim_fit, risk(death)),
  halved = tmle_estimate(
    sim_fit,
    risk(death),
    scale_intensity(readmission = 0.5)
  ),
  none = tmle_estimate(
    sim_fit,
    risk(death),
    scale_intensity(readmission = 0)
  ),
  calibrated = tmle_estimate(
    sim_fit,
    risk(death),
    calibrate(risk(readmission), relative_change(0.8))
  )
)
```

We then compare each estimate with the true risk of death under the same intervention:

``` r
check <- do.call(rbind, lapply(sim_estimates, function(est) {
  est$estimate[, c("estimate", "lower", "upper")]
}))
check$intervention <- names(sim_estimates)
check$truth <- c(
  truth_observed["death"],
  true_values(list(readmission = 0.5))["death"],
  true_values(list(readmission = 0))["death"],
  true_values(list(readmission = true_alpha))["death"]
)
check$covered <- check$lower <= check$truth & check$truth <= check$upper
check[, c("intervention", "estimate", "lower", "upper", "truth", "covered")]
#>    intervention  estimate     lower     upper   truth covered
#>          <char>     <num>     <num>     <num>   <num>  <lgcl>
#> 1:     observed 0.2557241 0.2121932 0.2992549 0.26258    TRUE
#> 2:       halved 0.2152627 0.1718809 0.2586446 0.23018    TRUE
#> 3:         none 0.1856285 0.1287368 0.2425202 0.18910    TRUE
#> 4:   calibrated 0.2433177 0.2005499 0.2860855 0.25196    TRUE
```

One simulated dataset can only show that the estimates are close to the truth. To estimate the coverage of the confidence intervals, rerun the last two chunks with many different seeds and count how often `covered` is `TRUE`.

> **TIP:**
>
> We find the true contrasts as in [Getting Started](../MultiStateTMLE.llms.md#explaining-a-treatment-effect). Each arm is simulated with chemotherapy set for everyone, and for the calibrated arm we search for the factor on the readmission hazard that gives treated patients the same expected number of readmissions as untreated patients:
>
> ``` r
> sim_trial_fit <- fit_initial(
>   sim,
>   models = models,
>   tau = 3,
>   treatment_model = chemo ~ female + dukes_c + dukes_d + charlson
> )
> sim_contrasts <- calibrated_contrasts(
>   tmle_estimate(sim_trial_fit, risk(death), a = 1),
>   tmle_estimate(sim_trial_fit, risk(death), a = 0),
>   tmle_estimate(
>     sim_trial_fit,
>     risk(death),
>     calibrate(risk(readmission), relative_change(1), reference_a = 0),
>     a = 1
>   )
> )
>
> truth_untreated <- true_values(list(chemo = 0))
> truth_treated <- true_values(list(chemo = 1))
> true_chemo_alpha <- uniroot(
>   function(alpha) {
>     true_values(list(chemo = 1, readmission = alpha), n = 2e4)["readmission"] -
>       truth_untreated["readmission"]
>   },
>   interval = c(1, 2),
>   tol = 0.005
> )$root
> truth_calibrated <- true_values(list(chemo = 1, readmission = true_chemo_alpha))
>
> check <- sim_contrasts$estimate[, c("contrast", "estimate", "lower", "upper")]
> check$truth <- c(
>   truth_treated["death"] - truth_untreated["death"],
>   truth_treated["death"] - truth_calibrated["death"],
>   truth_calibrated["death"] - truth_untreated["death"]
> )
> check
> #>      contrast    estimate       lower         upper    truth
> #>        <char>       <num>       <num>         <num>    <num>
> #> 1:      total  0.14414982  0.06316695  0.2251326869  0.09770
> #> 2:   mediated -0.02710612 -0.05384956 -0.0003626781 -0.02188
> #> 3: calibrated  0.17125594  0.08745895  0.2550529317  0.11958
> ```
>
> All intervals cover the true values. The contrasts are less precise than the risks, as each one compares two arms of about 200 patients.

# Updating the Charlson Index

So far the hazards have used the Charlson index at the start of follow-up. The index is recorded again at every readmission, so it can only change then. To let the hazards use the current index, we split readmissions by the index recorded at them: `readmission_0` when it is 0 and `readmission_1` when it is above 0. In the data, the index recorded at a readmission is in the row after it:

``` r
next_charlson <- c(as.character(raw$charlson)[-1], NA)
readmitted <- events$event == "readmission"
split_event <- as.character(events$event)
split_event[readmitted] <- ifelse(
  next_charlson[readmitted] == "0",
  "readmission_0",
  "readmission_1"
)
split_events <- events
split_events$event <- factor(
  split_event,
  levels = c("readmission_0", "readmission_1", "death", "censoring")
)
readm_split <- merge(split_events, covariates, by = "id")
table(readm_split$event)
#> 
#> readmission_0 readmission_1         death     censoring 
#>           291           167           109           294
```

Two `state_variable()`s give the hazards what they need. `charlson_now` is the current index: it starts at the baseline `charlson`, and each readmission sets it to the index recorded there. `readmissions` counts readmissions of both kinds up to 2, and takes the place of `pmin(readmission, 2)`:

``` r
split_variables <- list(
  charlson_now = state_variable(
    start = ~ charlson,
    readmission_0 = 0,
    readmission_1 = 1
  ),
  readmissions = state_variable(
    start = 0,
    readmission_0 = \(s) pmin(s + 1, 2),
    readmission_1 = \(s) pmin(s + 1, 2)
  )
)
hazard <- ~ chemo + female + dukes_c + dukes_d + charlson_now + readmissions
split_models <- list(
  update(hazard, readmission_0 ~ .),
  update(hazard, readmission_1 ~ .),
  update(hazard, death ~ .),
  censoring ~ chemo + dukes_c + dukes_d
)
split_fit <- fit_initial(
  readm_split,
  models = split_models,
  tau = 3,
  state_variables = split_variables
)
exp(coef(split_fit$cox_fits$death))
#>        chemo       female      dukes_c      dukes_d charlson_now readmissions 
#>    2.4717807    0.8472292    2.7996448   11.4623332    4.7233823    2.2224474
```

The current index predicts death much more strongly than the baseline index did. Halving the readmission hazard now means halving the hazards of both kinds of readmission:

``` r
split_observed <- tmle_estimate(split_fit, risk(death))
split_halved <- tmle_estimate(
  split_fit,
  risk(death),
  scale_intensity(readmission_0 = 0.5, readmission_1 = 0.5)
)
rbind(
  split_observed$estimate,
  split_halved$estimate
)
#>    target  estimate         se     lower    upper
#>    <char>     <num>      <num>     <num>    <num>
#> 1:  death 0.2663451 0.02270342 0.2218472 0.310843
#> 2:  death 0.2043979 0.02222036 0.1608468 0.247949
```

With fewer readmissions, patients more often keep their baseline index, so halving the readmission hazard also changes the risk of death through the index. The model with the baseline index misses this path. Here the risk of death falls from 0.266 to 0.204, compared with 0.265 to 0.208 in that model.

## Checking by Simulation

`as_sim_model()` turns each state variable into a simevent `sim_mark()` with the same start and update rules, so we can check this model just as before:

``` r
sim_split <- as_sim_model(split_fit, readm_split)
sim_split
#> <sim_model>
#>   7 covariate(s): chemo, female, dukes_c, dukes_d, charlson, charlson_now, readmissions
#>   4 process(es): readmission_0, readmission_1, death, censoring
#>   21 effect(s):
#>     readmission_0 ~ -0.2312542 * chemo
#>     readmission_0 ~ -0.4576288 * female
#>     readmission_0 ~ 0.08458776 * dukes_c
#>     readmission_0 ~ 0.2009621 * dukes_d
#>     readmission_0 ~ 0.2128149 * charlson_now
#>     readmission_0 ~ 0.788936 * readmissions
#>     readmission_1 ~ -0.1224507 * chemo
#>     readmission_1 ~ -0.3943379 * female
#>     readmission_1 ~ 0.5451954 * dukes_c
#>     readmission_1 ~ 1.924369 * dukes_d
#>     readmission_1 ~ 1.180017 * charlson_now
#>     readmission_1 ~ 0.8499421 * readmissions
#>     death ~ 0.9049388 * chemo
#>     death ~ -0.1657841 * female
#>     death ~ 1.029493 * dukes_c
#>     death ~ 2.439066 * dukes_d
#>     death ~ 1.552525 * charlson_now
#>     death ~ 0.798609 * readmissions
#>     censoring ~ 0.3118315 * chemo
#>     censoring ~ 0.003333736 * dukes_c
#>     censoring ~ 0.4761185 * dukes_d

split_truth <- function(intervene) {
  sim <- simulate_events(
    sim_split,
    n = 5e4,
    cens = 0,
    intervene = intervene,
    seed = 1
  )
  event_risk(sim, sim_split, "death", tau = 3)$risk
}
```

The simulated data has a column for each state variable, giving its value after each event. `fit_initial()` ignores these columns and recomputes the state variables from the events:

``` r
sim <- simulate_events(sim_split, n = 403, seed = 2)
sim$event[sim$event == "max_cens"] <- "censoring"
sim$event <- droplevels(sim$event)
head(sim[, c("id", "time", "event", "charlson", "charlson_now", "readmissions")])
#> Key: <id>
#>       id       time         event charlson charlson_now readmissions
#>    <int>      <num>        <fctr>    <num>        <num>        <num>
#> 1:     1 2.90979858     censoring        0            0            0
#> 2:     2 0.95567846 readmission_0        0            0            1
#> 3:     2 1.95671154         death        0            0            1
#> 4:     3 0.36195734 readmission_1        0            1            1
#> 5:     3 0.65655803         death        0            1            1
#> 6:     4 0.09622515 readmission_1        1            1            1

sim_split_fit <- fit_initial(
  sim,
  models = split_models,
  tau = 3,
  state_variables = split_variables
)
sim_split_estimates <- list(
  observed = tmle_estimate(sim_split_fit, risk(death)),
  halved = tmle_estimate(
    sim_split_fit,
    risk(death),
    scale_intensity(readmission_0 = 0.5, readmission_1 = 0.5)
  )
)

check <- do.call(rbind, lapply(sim_split_estimates, function(est) {
  est$estimate[, c("estimate", "lower", "upper")]
}))
check$intervention <- names(sim_split_estimates)
check$truth <- c(
  split_truth(list()),
  split_truth(list(readmission_0 = 0.5, readmission_1 = 0.5))
)
check[, c("intervention", "estimate", "lower", "upper", "truth")]
#>    intervention  estimate     lower     upper   truth
#>          <char>     <num>     <num>     <num>   <num>
#> 1:     observed 0.2451460 0.2013496 0.2889424 0.26546
#> 2:       halved 0.2227318 0.1778641 0.2675994 0.22992
```
