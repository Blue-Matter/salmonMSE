# Fit conditioning model to historical data

Bayesian stock reconstruction model of natural and hatchery origin fish
population. Maturity and age-1 natural mortality are estimated from
coded wire tag catch and escapement at age. A separate series of
observed escapement, and hatchery releases reconstructs the population
of interest, informed by natural mortality and maturity from CWT
([Korman and Walters
2024](https://publications.gc.ca/site/eng/9.940685/publication.html),
expanding upon [Cunningham et al.
2018](https://doi.org/10.1111/gcb.14315)). The model estimates
time-varying maturity rate as well as time-varying ocean survival as a
linear model of covariates (separate covariates for age 1 vs. ages 2+).
The model can include either a preterminal juvenile fishery, terminal
return fishery, or both (see Data and start sections of the
documentation).`fit_CM()` generates the RTMB model from data which can
then be passed to `sample_CM()` to run the MCMC in Stan. Generate a
markdown report with
[`report_CM()`](https://docs.salmonmse.com/reference/report_CM.md).More
information is available on the
[salmonMSE](https://docs.salmonmse.com/articles/conditioning.html)
website

## Usage

``` r
fit_CM(
  data,
  start = list(),
  map = list(),
  lower = list(),
  upper = list(),
  do_fit = TRUE,
  verbose = TRUE,
  silent = TRUE,
  control = list(eval.max = 1e+05, iter.max = 1e+05),
  ...
)

sample_CM(fit, ...)
```

## Arguments

- data:

  A list containing data inputs. See details.

- start:

  An optional list containing parameter starting values. See details.

- map:

  An optional list that describes how parameters are fixed in the model.
  See [`TMB::MakeADFun()`](https://rdrr.io/pkg/TMB/man/MakeADFun.html).

- lower:

  Named list containing lower bounds for parameters. See details.

- upper:

  Named list containing upper bounds for parameters. See details.

- do_fit:

  Logical, whether to do the fit and estimate the Hessian.

- verbose:

  Logical, whether to report messages to console.

- silent:

  Logical, whether to silence output from RTMB to the console.

- control:

  List, `control` argument to pass to
  [`stats::nlminb()`](https://rdrr.io/r/stats/nlminb.html).

- ...:

  For `fit_CM`, arguments to `RTMB::MakeADFun()`. For `sample_CM`,
  arguments to
  [`rstan::sampling()`](https://mc-stan.org/rstan/reference/stanmodel-method-sampling.html)

- fit:

  List of output from `fit_CM()`

## Value

- `fit_CM()` returns a named list containing the RTMB model (`obj`),
  nlminb output (`opt`), standard errors (`SD`), and parameter bounds
  (`lower` and `upper`)

- `sample_CM()` returns a `stanfit` object containing the MCMC chains

## Data

Data should passed through a named list with the following entries.

- `Nages` Integer, number of age classes in the model

- `Ldyr` Integer, number of years in the model

- `lht` Integer, life history type. Should be 1 for now

- `n_r` Integer, number of release strategies for CWT, subset of a
  hatchery-origin brood year that differ in maturity rate. Default is 1.

- `cwtrelease` Matrix `[Ldyr, n_r]`, coded wire tag (CWT) releases by
  **release year and release strategy** (assumes broodyear is release
  year minus 1)

- `cwtesc` Array `[Ldyr, Nages, n_r]`. CWT escapement **by release year,
  age, and release strategy** (assumes broodyear is release year minus
  1). Poisson likelihood.

- `cwtcatPT` Array `[Ldyr, Nages, n_r]`. CWT preterminal kept catch
  (juvenile fish), **by release year, age, and release strategy**.
  Poisson likelihood. Set all values to zero to turn off parameters
  related to the preterminal fishery.

- `cwtcatT` Array `[Ldyr, Nages, n_r]`. CWT terminal kept catch
  (returning, mature fish), **by release year, age, and release
  strategy**. Poisson likelihood. Set all values to zero to turn off
  parameters related to the terminal fishery.

- `bvulPT` Vector length `Nages`. Prior mean for the vulnerability at
  age to the preterminal fishery.

- `bvulT` Vector length `Nages`. Prior mean for the vulnerability at age
  to the terminal fishery.

- `RelRegFPT` Vector `Ldyr`. Trend in relative regional preterminal
  fishing effort. Fishing mortality is estimated by estimating a scaling
  coefficient and annual deviations from this vector. Default is
  `rep(1, d$Ldyr)`, i.e., no prior trend, if `cwtcatPT` is provided,
  otherwise zero.

- `RelRegFT` Vector `Ldyr`. Trend in relative regional terminal fishing
  mortality. Default is `rep(1, d$Ldyr)`, i.e., no prior trend, if
  `cwtcatT` is provided, otherwise zero.

- `releasePT` Vector `Ldyr`. Proportion of catch that is released in the
  preterminal fishery. Default is `rep(0, d$Ldyr)`.

- `releaseT` Vector `Ldyr`. Proportion of catch that is released in the
  terminal fishery. Default is `rep(0, d$Ldyr)`.

- `deltaPT` Numeric, proportion of released fish that die in the
  preterminal fishery. Default is 1, i.e., 100% mortality.

- `deltaT` Numeric, proportion of released fish that die in the terminal
  fishery. Default is 1, i.e., 100% mortality.

- `bmatt` Vector length `Nages`. Proportion maturing at age, base values
  for converting between spawners and egg production at replacement for
  the stock-recruit relationship. Also the prior means if year-specific
  maturity rates are estimated. **If estimating maturity, you likely
  want to tune these values to be close to historical values for
  reference points.**

- `mobase`. Vector length `Nages`. Natural mortality at age, base values
  for converting between spawners and egg production at replacement for
  the stock-recruit relationship and the the spawners at age at
  replacement. **If estimating natural mortality, you likely want to
  tune these values to be close to historical values for reference
  points.**

- `covariate1` *Optional*. Matrix `[Ldyr, ncov1]` of linear covariates
  that predict natural mortality for age 1.

- `covariate` *Optional*. Matrix `[Ldyr, ncov]` of linear covariates
  that predict natural mortality for ages 2+.

- `hatchsurv` Numeric, survival of hatchery-origin juveniles after
  release but prior to entering the marine environment.
  Density-independent. Default is 1. If less than 1, then
  hatchery-origin fish have lower survival to age 2 (first year of
  marine life stage) compared to natural-origin fish.

- `gamma` *Optional*. Numeric, the relative spawning success of hatchery
  origin spawners. Default is 1.

- `ssum` Numeric, proportion of spawners that is female. Can also be a
  vector `Nages`

- `fec` Vector length `Nages`. Fecundity, egg production at age

- `r_matt` Indexing integer, the release strategy for which to use
  maturity parameter for the natural system. Default is 1.

- `obsescape` Vector length `Ldyr` by **return year**, total observed
  escapement from fisheries, i.e., return to river (all ages and both
  hatchery/natural fish). Lognormal likelhood.

- `propwildspawn` Vector length `Ldyr` by **return year**, proportion of
  the escapement that spawn (accounts for en-route mortality and
  broodtake)

- `hatchrelease` Vector length `Ldyr+1` by **release year**, number of
  hatchery releases for the population. Default is zero.

- `obs_pHOS` *Optional*. Vector length `Ldyr` by **return year**,
  observations of proportion of hatchery origin spawners (census)
  (between 0-1) *by brood year*. Fitted to model with logistic-normal
  likelihood.

- `pHOS_sd` Numeric, logistic-normal standard deviation of pHOS
  observations. Default is 1.

- `pHOS_init` Numeric, initial pHOS for equilibrium juvenile abundance
  in the first year of the model. Default is 0.

- `s_enroute` Numeric, survival of escapement (from marine fisheries) to
  spawning grounds for the main population. Default is 1.

- `s_enroute_CWT` Numeric, survival of CWT to hatchery after marine
  exploitation. Default is `s_enroute`.

- `so_mu` Numeric, the prior mean for spawners at replacement in
  logspace, aka `Srep`. **Default is `log(3 * max(data$obsescape))`**.
  Not used if `smax_mu` is provided.

- `so_sd` Numeric, the lognormal prior standard deviation for spawners
  at replacement. **Default is 0.5**. Not used if `smax_sd` is provided.

- `smax_mu` *Optional* Numeric, the prior mean for spawners that
  maximizes recruitment in logspace. Choose between `so_mu` or
  `smax_mu`. Leave as `NULL` if using `so_mu`

- `smax_sd` *Optional* Numeric, the lognormal prior standard deviation
  for spawners that maximizes recruitment. Choose between `so_sd` or
  `smax_sd`. Leave as `NULL` if using `so_sd`

- `cr_mu` *Optional* Numeric, the prior mean for productivity (recruits
  per spawners) in logspace. If `NULL`, a uniform prior is used.

- `cr_sd` *Optional* Numeric, the lognormal prior standard deviation for
  productivity. If `NULL`, a uniform prior is used.

- `finitPT` Numeric, initial preterminal fishing mortality for
  calculating the equilibrium juvenile proportions at age in the first
  year of the model. Default is 0. Set to `"estimate"` to allow the
  model to estimate the equilibrium condition.

- `finitT` Numeric, initial terminal fishing mortality for calculating
  the equilibrium juvenile proportions at age in the first year of the
  model. Default is 0. Set to `"estimate"` to allow the model to
  estimate the equilibrium condition.

- `spawn_init` Numeric, initial spawners to calculate equilibrium
  abundance in the first year of the model. Default is `obsescape[1]`.

- `cwtExp` Numeric, the CWT expansion factor. **Default is 1, which
  assumes CWT catches have already been expanded.**. Typically greater
  than 1, i.e., the reciprocal of the catch sampling rate (higher
  factors for lower sampling rate). For example, `cwtExp = 10` divides
  the CWT predictions by 10 for the likelihood of the data. The Poisson
  distribution is used for the likelihood of the CWT observations, and
  the expansion parameter can be used to downweight the CWT likelihood
  relative to the escapement time series. However it requires
  adjustments of the CWT catches prior to fitting to ensure the proper
  population scale. If the expanded catch is 100, then the input CWT
  catch should be 10 and 50 with `cwtExp` of 10 and 2, respectively, to
  maintain the same population scale. The Poisson variance scales with
  the mean and is higher with `cwtExp = 2`.

- `fitness` Logical, whether to calculate fitness effects on survival.
  Default is `FALSE`.

- `theta` Vector length 2, the optimum phenotype value for the natural
  and hatchery environments. Default is 100 and 80, respectively. See
  [online
  article](https://docs.salmonmse.com/articles/equations.html#fitness-effects-on-survival)
  for more information.

- `rel_loss` Vector length 3, the loss in fitness apportioned between
  the egg, fry (both prior to density-dependence), and smolt (after
  density-dependence) life stage. The three values should sum to 1.

- `zbar_start` Vector length 2, the mean phenotype of the spawners and
  broodtake in the natural and hatchery environment, respectively, at
  the start of the model. Default values of 100 and 100, implying
  maximum fitness at for the natural environment at the start of the
  model.

- `fitness_variance` Numeric. The variance (omega-squared) of the
  fitness function. Assumed identical between the natural and hatchery
  environments. Default is 100.

- `phenotype_variance` Numeric. The variance (sigma-squared) of the
  phenotypic trait (with optimum theta). Assumed identical between the
  natural and hatchery environments. Default is 10.

- `heritability` Numeric. The heritability (h-squared) of the phenotypic
  trait. Between 0-1. Default is 0.5.

- `fitness_floor` Numeric. The minimum fitness value in the natural and
  hatchery environments. Default is 0.5.

## start

Starting values for parameters can be provided through a named list:

- `log_cr` Numeric, log of the compensation ratio (productivity).
  Default is 3.

- `log_so` Numeric, log of spawners at replacement. Default is
  `log(3 * max(data$obsescape))`. **Only used if there is no prior on
  log_smax**

- `log_smax` Numeric, log of spawners at maximum recruitment. Default is
  `log(mean(data$obsescape))`. **Only used if there is a prior on
  log_smax**

- `moadd` Numeric, additive term to base natural mortality rate for age
  1 juveniles. Default is zero.

- `wt` Vector `Ldyr`. Annual deviates in natural mortality during the
  freshwater life stage (affects egg to smolt survival). Estimated with
  normal prior with mean zero and standard deviation `p$wt_sd`. Default
  is zero.

- `wto` Vector `Ldyr`. Annual deviates in natural mortality for age 1
  juveniles (marine life stage). Estimated with normal prior with mean
  zero and standard deviation `p$wto_sd`. Default is zero.

- `log_FbasePT` Numeric, scaling coefficient to estimate preterminal
  fishing mortality from `data$RelRegFPT`. Default is `log(0.1)`.

- `log_FbaseT` Numeric, scaling coefficient to estimate preterminal
  fishing mortality from `data$RelRegFT`. Default is `log(0.1)`.

- `log_fanomalyPT` Vector `Ldyr`. Annual lognormal deviates from
  `exp(log_FbasePT) * data$RelRegFPT` to estimate preterminal fishing
  mortality. Estimated with normal prior with mean zero and standard
  deviation `p$fanomaly_sd`. Default is zero.

- `log_fanomalyT` Vector `Ldyr`. Annual lognormal deviates from
  `exp(log_FbaseT) * data$RelRegFT` to estimate terminal fishing
  mortality. Estimated with normal prior with mean zero and standard
  deviation `p$fanomalyPT_sd`. Default is zero.

- `lnE_sd` Numeric, lognormal standard deviation of the observed
  escapement. Estimated with hierarchical `gamma(2, 5)` prior. Default
  is 0.1.

- `wt_sd` Numeric, lognormal standard deviation of the egg to smolt
  (freshwater) natural mortality deviates. Estimated with hierarchical
  `gamma(2, 5)` prior. Default is 1.

- `wto_sd` Numeric, lognormal standard deviation of the age 1 (marine)
  natural mortality deviates. Estimated with hierarchical `gamma(2, 5)`
  prior. Default is 1.

- `fanomalyPT_sd` Numeric, lognormal standard deviation of `fanomalyPT`.
  Estimated with hierarchical `gamma(2, 5)` prior. Default is 1.

- `fanomalyT_sd` Numeric, lognormal standard deviation of `fanomalyT`.
  Estimated with hierarchical `gamma(2, 5)` prior. Default is 1.

- `logit_vulPT` Vector `Nages-2` of preterminal vulnerability at age in
  logit space. Fixed to zero and one at age 1 and the maximum age,
  respectively. Default is `qlogis(data$bvul_PT[-c(1, data$Nages)])`.

- `logit_vulT` Vector `Nages-2` of terminal vulnerability at age in
  logit space. Fixed to zero and one at age 1 and the maximum age,
  respectively. Default is `qlogis(data$bvul_T[-c(1, data$Nages)])`.

- `logit_matt` Matrix `Ldyr, Nages-2` maturity by year and age in logit
  space. Maturity is fixed to zero and one at age 1 and the maximum age,
  respectively. Default is
  `matrix(qlogis(data$bmatt[-c(1, data$Nages)]), data$Ldyr, data$Nages-2, byrow = TRUE)`.

- `sd_matt` Vector `Nages-2`. Logit standard deviation of maturity
  (`logit_matt`) by age class. Default is 0.5.

- `b1` Vector `ncov1` of coefficients for linear covariates that predict
  natural mortality for age 1. Default is zero.

- `b` Vector `ncov` of coefficients for linear covariates that predict
  natural mortality for ages 2+. Default is zero.

## Bounds

By default, the standard deviation parameters and parameters in normal
space (e.g., `FbasePT`, `Fbase_T`) have a lower bound of zero. `moadd`
has a lower bound of zero by default, but it is feasible that this
parameter can be negative as well. Deviation parameters centred around
zero are bounded between -3 to 3. The `log_cr` parameter has a lower
bound of zero.

All other parameters are unbounded.

## Covariates on natural mortality

Natural mortality is modeled as the sum of a base value
\\M^\textrm{base}\\, additional scaling factor for age 1
\\M^\textrm{add}\\, a linear system of covariates \\X\\ and coefficients
\\b\\:

\$\$ M\_{y,a} = \begin{cases} M^\textrm{base}\_a + M^\textrm{add} +
\sum_j b^1_j X^1\_{y,j} & \quad a = 1\\ M^\textrm{base}\_a + \sum_j b_j
X\_{y,j} & \quad a = 2, \ldots, A \end{cases} \$\$

## References

Cunningham, C.J., Westley, P.A.H., and Adkison, M.D. 2018. Signals of
large scale climate drivers, hatchery enhancement, and marine factors in
Yukon River Chinook salmon survival revealed with a Bayesian life
history model. Global Change Biology 24: 4399–4416.

Korman, J. and Walters, C. 2024. A life cycle model for Chinook salmon
population dynamics. Canadian Contractor Report of Hydrography and Ocean
Sciences 62: vi + 60 p.

## See also

[`report_CM()`](https://docs.salmonmse.com/reference/report_CM.md)

[`CM2SOM()`](https://docs.salmonmse.com/reference/CM2SOM.md)

## Author

Q. Huynh from Stan code provided by J. Korman and C. Walters
