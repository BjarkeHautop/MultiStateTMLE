# Define a state variable

Source: [`R/state-variable.R`](https://github.com/BjarkeHautop/MultiStateTMLE/blob/HEAD/R/state-variable.R)

## Description

Describes a variable that [`fit_initial()`](fit_initial.llms.md) tracks over the event history of each individual, for use in the hazard models. It starts at `start`, and each event of a process named in `...` updates it by that process’s rule. Pass it to [`fit_initial()`](fit_initial.llms.md) in `state_variables`, named by the variable, which can then be used by name in the `models` formulas and their `at_risk` conditions, and in the `when` condition of a target in [`tmle_estimate()`](tmle_estimate.llms.md).

## Usage

``` r
state_variable(start, ...)
```

## Arguments

|  |  |
|----|----|
| `start` | The value of the variable before any event: a number, or a one-sided formula of baseline covariates, such as `~ charlson`, for a value that differs between individuals. The formula can’t use the treatment of `treatment_model` in [`fit_initial()`](fit_initial.llms.md). |
| `...` | The rules of the variable, named by the process whose events they apply to: a number, the value after an event of the process, or a vectorised function of the value before the event that returns the value after it, such as `\(s) pmin(s + 1, 3)`. Events of other processes leave the variable unchanged. |

## Value

An object of class `state_variable`.

## Examples

``` r
# Whether treatment is stopped: stop events (stop) set it to 1, and
# restart events (restart) set it back to 0:
state_variable(start = 0, stop = 1, restart = 0)
#> State variable starting at 0
#>   after stop: 1
#>   after restart: 0

# The number of stops, counted up to 3:
state_variable(start = 0, stop = \(s) pmin(s + 1, 3))
#> State variable starting at 0
#>   after stop: function (s) pmin(s + 1, 3)

# A comorbidity score recorded at baseline, and again at each readmission,
# where the readmissions are split by the score recorded at them
# (readmission_0 and readmission_1, see Marks in fit_initial()):
state_variable(start = ~ score, readmission_0 = 0, readmission_1 = 1)
#> State variable starting at ~score
#>   after readmission_0: 0
#>   after readmission_1: 1

# Treatment that is stopped and restarted, any number of times, with a
# death hazard that is higher while off treatment:
if (requireNamespace("simevent", quietly = TRUE)) {
  model <- simevent::sim_model(
    biomarker = simevent::sim_covariate(function(N) rnorm(N)),
    stop = simevent::sim_process("transient", eta = 0.8, nu = 1),
    restart = simevent::sim_process("transient", eta = 0.8, nu = 1),
    death = simevent::sim_process("terminal", eta = 0.2, nu = 1),
    censoring = simevent::sim_process("censoring", eta = 0.2, nu = 1),
    effects = list(
      simevent::sim_effect(stop ~ biomarker, coef = 0.5),
      simevent::sim_effect(death ~ (stop - restart), coef = 1),
      # Stops only while on treatment, restarts only while off it:
      simevent::sim_effect(stop ~ (stop != restart), coef = -1e5),
      simevent::sim_effect(restart ~ (restart != stop - 1), coef = -1e5)
    )
  )
  treatment <- simevent::simulate_events(model, n = 200, seed = 1)

  # Whether an individual is off treatment is the state variable off:
  fit <- fit_initial(
    treatment,
    models = list(
      hazard_model(stop ~ biomarker, at_risk = ~ off == 0),
      hazard_model(restart ~ biomarker, at_risk = ~ off == 1),
      death ~ biomarker + off,
      censoring ~ biomarker
    ),
    tau = 2,
    state_variables = list(
      off = state_variable(start = 0, stop = 1, restart = 0)
    )
  )
  print(fit)

  # A stop leads to a state with off = 1, and a restart to one with
  # off = 0:
  print(fit$state_space)

  tmle_estimate(fit, risk(death))
}
#> Initial fit of 200 individuals up to tau = 2
#> 
#>         name      type                   model at_risk tracked
#>       <char>    <char>                  <char>  <lgcl>   <int>
#> 1:      stop recurrent        stop ~ biomarker    TRUE       0
#> 2:   restart recurrent     restart ~ biomarker    TRUE       0
#> 3:     death  terminal death ~ biomarker + off   FALSE      NA
#> 4: censoring  terminal   censoring ~ biomarker   FALSE      NA
#> 
#> off: State variable starting at 0
#>   after stop: 1
#>   after restart: 0
#> $states
#>    state  stop restart   off
#>    <int> <int>   <int> <num>
#> 1:     1     0       0     0
#> 2:     2     0       0     1
#> 
#> $jumps
#> $jumps$stop
#> [1] 2 2
#> 
#> $jumps$restart
#> [1] 1 1
#> 
#> 
#> $times
#>   [1] 0.001513264 0.002980783 0.005651150 0.013248686 0.014842937 0.024629708
#>   [7] 0.026402582 0.030678798 0.033592026 0.033621602 0.033697998 0.036735271
#>  [13] 0.037600082 0.043140657 0.045091169 0.047754948 0.048320165 0.049513891
#>  [19] 0.049690847 0.050384054 0.052694279 0.056635927 0.070654102 0.076791262
#>  [25] 0.088585555 0.089103449 0.092701523 0.095839513 0.098158482 0.098575063
#>  [31] 0.098594425 0.098674265 0.108974753 0.128838210 0.132094253 0.133792536
#>  [37] 0.135044481 0.136946960 0.140841435 0.149078476 0.158717456 0.162521399
#>  [43] 0.163540557 0.164020014 0.171163801 0.174962097 0.175571187 0.176422122
#>  [49] 0.183406683 0.185866665 0.189485678 0.190038275 0.193093509 0.200251422
#>  [55] 0.203633612 0.210492096 0.211062176 0.222188422 0.223001974 0.226514733
#>  [61] 0.228121675 0.228356873 0.233023421 0.246178113 0.254614008 0.258099588
#>  [67] 0.262835296 0.264434202 0.265431088 0.273474490 0.279357574 0.280951832
#>  [73] 0.285364302 0.294852145 0.296605341 0.297227179 0.301797546 0.304814225
#>  [79] 0.306950534 0.312429901 0.324278166 0.324982220 0.333879614 0.334011243
#>  [85] 0.337023304 0.337129697 0.339289485 0.339599531 0.343937162 0.344700732
#>  [91] 0.347435055 0.349285639 0.349318968 0.359140809 0.359164573 0.359343242
#>  [97] 0.369839024 0.375835275 0.381042158 0.382685505 0.386595655 0.397095252
#> [103] 0.403528450 0.403850037 0.408290187 0.408474099 0.409701226 0.413425105
#> [109] 0.419565162 0.423532815 0.423628162 0.446031348 0.450885796 0.453939964
#> [115] 0.460748366 0.461205300 0.461464335 0.468148418 0.488863693 0.493561319
#> [121] 0.495598121 0.499851716 0.503627594 0.512046898 0.514071425 0.522465210
#> [127] 0.526099667 0.533340594 0.542707193 0.545401258 0.547518570 0.549400994
#> [133] 0.555113646 0.558980017 0.566871821 0.569062032 0.587113998 0.589608004
#> [139] 0.589749626 0.594944844 0.598257780 0.602075811 0.610597328 0.622513042
#> [145] 0.623901109 0.627468442 0.627800852 0.628225447 0.649131624 0.657909636
#> [151] 0.659278086 0.668698126 0.671229204 0.673046410 0.675046270 0.675425791
#> [157] 0.685334813 0.691551095 0.699112381 0.699862230 0.699874384 0.700837128
#> [163] 0.702104636 0.702339550 0.708074949 0.714923900 0.718178638 0.725994648
#> [169] 0.735365019 0.736606517 0.737944746 0.748864645 0.749820840 0.751433203
#> [175] 0.754624559 0.759684983 0.765201864 0.765782116 0.767193673 0.768180058
#> [181] 0.771507449 0.783285450 0.786592220 0.797676494 0.798997019 0.799449723
#> [187] 0.801158540 0.803229788 0.808214106 0.815349062 0.822012899 0.824275318
#> [193] 0.830281359 0.830930352 0.841296177 0.852139058 0.863400738 0.868836134
#> [199] 0.878334364 0.883896946 0.888853620 0.894308520 0.894459947 0.894937651
#> [205] 0.897074899 0.898772757 0.908394104 0.912872279 0.942214348 0.943583471
#> [211] 0.954482702 0.961398887 0.977612870 0.978750315 0.980728988 0.988234183
#> [217] 1.002420644 1.014693704 1.024052189 1.024367549 1.026679260 1.034214267
#> [223] 1.048789813 1.069676624 1.069758396 1.070655021 1.072701549 1.075370231
#> [229] 1.075900491 1.076296712 1.090335711 1.108026852 1.108065058 1.110125468
#> [235] 1.117870857 1.125769521 1.148488624 1.156018544 1.157563449 1.164853986
#> [241] 1.175445482 1.176194186 1.193155103 1.214481397 1.227584403 1.235680420
#> [247] 1.241456732 1.242946442 1.256588491 1.262089814 1.267573231 1.279413156
#> [253] 1.279993174 1.286474714 1.290380070 1.298778179 1.303341440 1.309108827
#> [259] 1.311309712 1.318722060 1.321148485 1.326829548 1.327330505 1.329719394
#> [265] 1.340500808 1.373347040 1.373366509 1.375205306 1.376381723 1.382946769
#> [271] 1.389089313 1.409429319 1.411712652 1.414884642 1.430570800 1.439809102
#> [277] 1.445116126 1.461269465 1.496880959 1.499083430 1.507954258 1.528632444
#> [283] 1.533067512 1.533974857 1.580946726 1.583561166 1.584123833 1.592978951
#> [289] 1.604097425 1.608902093 1.618399062 1.622131217 1.629767690 1.643729058
#> [295] 1.654583040 1.692994896 1.705910343 1.707434397 1.717551168 1.747813948
#> [301] 1.753307081 1.779716336 1.781800945 1.782393828 1.787030714 1.791148691
#> [307] 1.807234138 1.814862464 1.818623119 1.819904884 1.830390581 1.831854892
#> [313] 1.875828347 1.885662934 1.892768793 1.900432076 1.906550251 1.916641161
#> [319] 1.951172237 1.957710954 1.996721239 1.999785076
#> TMLE estimate of risk(death)
#> without intervention
#> 
#>    target  estimate         se     lower     upper
#>    <char>     <num>      <num>     <num>     <num>
#> 1:  death 0.4330546 0.03952905 0.3555791 0.5105301
#> 
#> Initial estimate: 0.4331; no targeting needed, as it already solves the EIC equation
```
