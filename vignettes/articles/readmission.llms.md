# Hospital Readmissions and Death after Colorectal Cancer

Source: [`vignettes/articles/readmission.qmd`](https://github.com/BjarkeHautop/MultiStateTMLE/blob/HEAD/vignettes/articles/readmission.qmd)

``` r
library(MultiStateTMLE)
library(simevent)
```

This article analyses real data from start to finish. We fit hazard models to the readmissions and deaths of colorectal cancer patients and estimate how the risk of death would change with fewer readmissions. We then turn the fitted model into a simulation model, where the true answers are known, and check that the same analysis recovers them.

The estimates below take a while to compute, so we run them in parallel on 4 local processes (see the Parallel computation section of `?fit_initial`):

``` r
mirai::daemons(4)
```

# The Data

The `readmission` data from the frailtypack package follows 403 patients after surgery for colorectal cancer. Patients can be readmitted to hospital any number of times, and follow-up ends at death or censoring. Each row is a gap between two events, with time in days:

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

`event` is 1 if the gap ends with a readmission, and `death` is 1 if it ends with death. We convert the data to the format of `fit_initial()`, with one row per event, and measure time in years:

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

We use the baseline covariates from each patient’s first row, coded as 0/1 indicators: whether the patient received chemotherapy (`chemo`), sex (`female`), the Dukes tumour stage (`dukes_c` and `dukes_d`, with stage A–B as reference) and whether the Charlson comorbidity index is above 0 (`charlson`):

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
> The Charlson index is recorded again at each readmission and changes during follow-up for 96 patients. To keep the example simple, we only use its value at the start of follow-up. The updated values could be used by splitting the readmissions by the index recorded at them, and tracking the current index with a `state_variable()` that starts at the baseline value (see the Marks section of `?fit_initial`).

# Fitting the Hazards

We model the readmission and death hazards with the baseline covariates and the number of earlier readmissions. A plain `readmission` term is not allowed for a recurrent event, since the hazards are computed in a finite state space (see the Counts section of `?fit_initial`). We therefore use `pmin(readmission, 2)`, which distinguishes 0, 1, and 2 or more readmissions. The time horizon is 3 years:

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

The `treatment_model` is a logistic regression for chemotherapy, which we need later to estimate the effect of chemotherapy. The Cox fits show that each earlier readmission (up to 2) roughly doubles both the readmission and the death hazard:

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

Without intervention, the estimated risk of death within 3 years is:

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

For a recurrent event such as readmission, `risk()` gives the expected number of events by `tau`:

``` r
observed_readmissions <- tmle_estimate(fit, risk(readmission))
coef(observed_readmissions)
#> readmission 
#>     1.07537
```

Suppose better follow-up care halved the readmission hazard. The risk of death would then be:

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

Here the initial estimate was not on target, and one targeting step was taken.

## The Intervention Curve

`intervention_curve()` traces the expected number of readmissions and the risk of death as the readmission hazard is scaled by factors from 0 (no readmissions) to 1 (as observed):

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

Preventing all readmissions would lower the risk of death from 0.265 to 0.149.

> **WARNING:**
>
> Factors above 1 are possible, but since each readmission raises the hazard of the next, the expected number of readmissions grows quickly with the factor. Estimates far outside the observed data are then imprecise, so we keep to factors of at most 1.

## Calibrating to Fewer Readmissions

A halved hazard does not say how many readmissions are prevented. With `calibrate()`, we instead ask what happens if readmissions were 20% fewer:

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

This requires scaling the readmission hazard by 0.87, and lowers the risk of death by 2.1 percentage points.

# Chemotherapy and Readmissions

Patients who received chemotherapy are readmitted less often, but have a higher death hazard given their covariates. How much of the effect of chemotherapy on death goes through readmissions? We estimate the risk of death if everyone, or no one, received chemotherapy, and if everyone received chemotherapy but had the readmission rate of untreated patients:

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

Giving treated patients the readmission rate of untreated patients requires multiplying their readmission hazard by 1.41. `calibrated_contrasts()` splits the total effect into the part mediated through readmissions and the remaining part:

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

Chemotherapy is estimated to raise the risk of death by 8.9 percentage points. Through fewer readmissions it lowers the risk by 4.5 points, so the increase comes from the remaining, calibrated, part.

> **WARNING:**
>
> Chemotherapy was not randomised. The estimates are causal effects only if the covariates in the treatment and hazard models account for all reasons why patients were and were not given chemotherapy. A higher risk of death among treated patients may well reflect confounding by indication, such as chemotherapy being given to patients with a worse prognosis within each Dukes stage.

# Checking the Analysis by Simulation

How far can we trust these estimates with 403 patients? On real data the true values are unknown, but we can make a simulation model from the fitted hazards and check the analysis there. `as_sim_model()` turns the Cox fits into a [simevent](https://github.com/BjarkeHautop/simevent) model, which resamples the covariates of the patients and simulates readmissions, deaths and censoring from the fitted hazards:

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

In this model, the true values of the estimands above can be computed by simulating a large number of patients without censoring. The function below returns the expected number of readmissions and the risk of death within 3 years, under an intervention given in simevent’s `intervene` argument, where a factor on a process scales its hazard, and a value of a covariate sets it for everyone:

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

The expected number of readmissions and the risk of death match the estimates from the real data, 1.075 and 0.265, as they should, since the simulation model is the fitted model.

The calibrated intervention needs the factor on the readmission hazard that gives 20% fewer readmissions, which we find with `uniroot()`:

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

We simulate one new dataset of 403 patients, with censoring, and repeat the analysis. A simulated patient still alive at the end of the fitted baseline hazards gets the event `max_cens`, which we count as censoring:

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

The simulated data has the format of `readm`, so the models are fitted as before:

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

Each estimate is compared with the true risk of death under the same intervention:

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

A single simulated dataset only shows that the estimates land close to the truth. To estimate the coverage of the confidence intervals, repeat the last two chunks for many seeds and count how often `covered` is `TRUE`.

> **TIP:**
>
> The true contrasts are found as in `vignette("MultiStateTMLE")`: each arm is simulated with chemotherapy set for everyone, and for the calibrated arm we search for the factor on the readmission hazard that gives treated patients the expected number of readmissions of untreated patients:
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
> All intervals cover the true values. The contrasts are estimated less precisely than the risks, since each compares two arms of about 200 patients.
