# Function reference

## Package overview

Overview of the MultiStateTMLE package.

[`MultiStateTMLE`](MultiStateTMLE-package.qmd) [`MultiStateTMLE-package`](MultiStateTMLE-package.qmd)  
MultiStateTMLE: Causal Inference for Multistate Event Processes via TMLE

## Initial fit

Fitting the initial (nuisance) hazard models and building the discrete product state space used internally.

[`fit_initial()`](../reference/fit_initial.llms.md)  
Fit the initial hazard models

[`hazard_model()`](hazard_model.qmd)  
Specify the hazard model of an event process

[`state_variable()`](state_variable.qmd)  
Define a state variable

[`as_sim_model()`](as_sim_model.qmd)  
Build a simulation model from an initial fit

## Targeted estimation

Estimating a target parameter under a stochastic intensity intervention, fixed or calibrated.

[`tmle_estimate()`](tmle_estimate.qmd)  
Targeted estimation under a stochastic intensity intervention

[`risk()`](target-parameters.qmd) [`years_lost()`](target-parameters.qmd)  
Target parameters

[`scale_intensity()`](interventions.qmd) [`calibrate()`](interventions.qmd) [`level()`](interventions.qmd) [`absolute_change()`](interventions.qmd) [`relative_change()`](interventions.qmd)  
Stochastic intensity interventions

## Calibration

Tracing the intervention curve, and decomposing treatment effects into calibrated contrasts.

[`intervention_curve()`](intervention_curve.qmd)  
Trace the intervention curve over a grid of intensity scalings

[`calibrated_contrasts()`](calibrated_contrasts.qmd)  
Decompose a treatment effect into mediated and calibrated contrasts

## Results

Printing, extracting estimates from, and computing confidence intervals for the result objects.

[`print(`*`<initial_fit>`*`)`](../reference/result-methods.llms.md) [`print(`*`<tmle_estimate>`*`)`](../reference/result-methods.llms.md) [`print(`*`<intervention_curve>`*`)`](../reference/result-methods.llms.md) [`print(`*`<calibrated_contrasts>`*`)`](../reference/result-methods.llms.md) [`coef(`*`<tmle_estimate>`*`)`](../reference/result-methods.llms.md) [`confint(`*`<tmle_estimate>`*`)`](../reference/result-methods.llms.md)  
Methods for the result objects

## Data

Example data.

[`illness_death`](illness_death.qmd)  
Simulated illness-death trial data
