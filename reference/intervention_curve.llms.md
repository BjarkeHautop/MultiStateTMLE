# Trace the intervention curve over a grid of intensity scalings

Source: [`R/intervention-curve.R`](https://github.com/BjarkeHautop/MultiStateTMLE/blob/HEAD/R/intervention-curve.R)

## Description

For each scaling `alpha` of the intensity of the exposure process, estimates the exposure and the target under [`scale_intensity()`](interventions.llms.md) with that `alpha`. Plotting the target estimates against the exposure estimates traces out how the target responds to changes in the exposure on its own scale, such as its risk. The standard errors of the target estimates account for calibrating to the estimated exposure rather than to `alpha`, as in [`calibrate()`](interventions.llms.md).

## Usage

``` r
intervention_curve(
  initial_fit,
  target,
  exposure,
  alpha = seq(0, 5, length.out = 10),
  a = NULL,
  control = list(),
  verbose = FALSE
)
```

## Arguments

[TABLE]

## Value

An object of class `intervention_curve`, a list with elements:

- `estimate`: a `data.table` with one row per value of `alpha` and target process, and columns `alpha`, `target`, the exposure (`exposure_estimate`, with standard error `exposure_se`), and the target (`estimate`, with standard error `se` and the bounds `lower` and `upper` of a 95% Wald confidence interval).

- `target`, `exposure` and `a`: as given.

- `checks`: a `data.table` with the estimated derivatives with respect to `alpha` of the exposure (`derivative_exposure`) and target (`derivative_target`) estimates, per `alpha` and target process.

- `eic`: a list with, per value of `alpha`, the influence curves of the exposure estimate (`exposure_eic`), of `alpha` calibrated to it (`alpha_eic`), and lists named by target process of the target estimates accounting for its calibration (`eic`) and treating `alpha` as known (`eic_alpha_known`), as in [`tmle_estimate()`](tmle_estimate.llms.md).

## Examples

``` r
fit <- fit_initial(
  illness_death,
  models = list(
    hazard_model(illness ~ biomarker + treatment, limit = 1),
    death ~ biomarker + treatment + illness,
    censoring ~ biomarker
  ),
  tau = 1
)

# How the risk of death responds to the risk of illness, as the intensity
# of illness is scaled from 0 (no illness) to 2 (twice the observed
# intensity):
curve <- intervention_curve(
  fit,
  risk(death),
  exposure = risk(illness),
  alpha = c(0, 0.5, 1, 2)
)
curve
#> Intervention curve of risk(death) against risk(illness)
#> over 4 scalings of the intensity of illness
#> 
#>    alpha target exposure_estimate exposure_se  estimate         se     lower
#>    <num> <char>             <num>       <num>     <num>      <num>     <num>
#> 1:   0.0  death         0.0000000  0.00000000 0.2336750 0.03966975 0.1559237
#> 2:   0.5  death         0.2169103  0.02428345 0.2906665 0.03374676 0.2245241
#> 3:   1.0  death         0.3687958  0.03488168 0.3326759 0.03427321 0.2655017
#> 4:   2.0  death         0.5616300  0.04251611 0.3893948 0.04055059 0.3099171
#>        upper
#>        <num>
#> 1: 0.3114263
#> 2: 0.3568089
#> 3: 0.3998502
#> 4: 0.4688724

# Plot the risk of death against the risk of illness, with 95% confidence
# intervals:
est <- curve$estimate
plot(
  est$exposure_estimate,
  est$estimate,
  type = "b",
  ylim = range(est$lower, est$upper),
  xlab = "Risk of illness by time 1",
  ylab = "Risk of death by time 1"
)
arrows(
  est$exposure_estimate,
  est$lower,
  est$exposure_estimate,
  est$upper,
  angle = 90,
  code = 3,
  length = 0.03
)
```

![](intervention_curve_files/figure-html/unnamed-chunk-2-1.png)
