# EFSA Bayesian Benchmark Dose Response Platform

Whenever changes are expected to influence modeling results, this is explicitly mentioned here.

## BMABMDR 0.2.5

* the stan models now add the normal and uniform prior densities with target += (normal_lpdf, uniform_lpdf,
  and for the truncated priors on d the term -normal_lcdf), instead of the ~ statement, which drops the
  normalising constants. Posterior inference, BMD estimation and Laplace results are unchanged, but marginal
  likelihoods obtained with bridge sampling are now fully normalised. **This influences modeling results:**
  bridge-sampling Bayes factors that compare models with different dropped constants were biased: the
  goodness-of-fit Bayes factor for quantal data (modelTestQ, MCMC; saturated model versus fitted model), the
  Bayes factors of the test for a dose-response (saturated model versus null model) and, with a prior on d
  other than the default 'N11', the weights of the QE4 model versus the other models. The Bayes factor in
  favour of the saturated model was too large, so a model could incorrectly be judged to fit insufficiently.

* the output of a covariate analysis (full.laplace_MA_Cov, full.laplace_MA_Q_Cov, sampling_MA_Cov,
  sampling_MA_Q_Cov) now has class BMADRCov, with its own print(), summary() and plot() methods. plot()
  returns the BMD credible intervals and model weights per covariate level, the model fit (via basic.plot() /
  basic.plotQ()) and the model-averaged dose-response curve per covariate level.

* fixed basic.plotQ() for the submodel without covariate effect ('none'): the parameters were selected by
  position (as for the continuous models), so the d parameter was taken from a fitted mean instead of par3
  and the plotted curve was wrong. Both basic.plot() and basic.plotQ() now select the parameters by name.

* model-averaged BMD draws are no longer truncated at maxDose^2 (a bound from before extended.value was introduced,
  which depended on the dose units). Instead, draws above the upper bound of the BMD prior (possible with the
  Laplace approximation) are set to that bound, before BMDL/BMD/BMDU are computed; p.msg then reports the
  percentage of draws affected, and a warning is issued (only when at least 0.01% of the draws were affected). 
  **This can influence modeling results:** the Laplace BMDU can change when draws exceeded the prior bound, 
  and MCMC BMD_Mixture quantiles are no longer cut at maxDose^2 when 1 < maxDose < extended.value.

* covariate analysis (Laplace): the Quadratic Exponential (QE4) models now use their own starting values (startQ)
  in fun_cov_selection() and fun_cov_selectionQ(), as in the analyses without covariate. This can slightly
  change results for the QE4 models if the optimiser previously converged to a different mode.

* Added a preliminary test for intra-litter correlation (litter effect): anycorrelationC() for continuous
  individual data and anycorrelationQ() for quantal litter data. A Bayes factor compares a saturated model
  with and without intra-litter correlation (bridge sampling); the result is reported only. New stan models
  mLitterN and mLitterQ.
  
* added parameter constraints for rho in quantal litter data
  
* fixed bug in anydoseresponseC() calculation of BIC

* plot.BMADR, plot.BMADRQ, print.BMADR and summary.BMADR are now registered as S3 methods

* Added bridge sampling functionality for covariate analysis

* corrected the constant (2*pi)^(k/2) in the Laplace weights to the number of parameters k of the models
  (clustered continuous: 6, quantal: 3, quantal beta-binomial: 4). The constant is the same for all models
  within an analysis and cancels when the weights are normalised, so results are unchanged.

**MAJOR BUG FIXES**:

* the Laplace approximation of the marginal likelihood now includes the Jacobian of the bounded
  correlation parameter rho in the beta-binomial quantal models. **This influences modeling results**
  (Laplace weights of clustered quantal data).

* fixed the Laplace approximation of the marginal likelihood: the Hessian returned by
  rstan::optimizing() is on the unconstrained scale, but the Jacobian of the transformation was
  missing from the model weights. **This influences modeling results:** Laplace model weights
  (and submodel weights in the covariate analysis), and hence model-averaged BMD/BMDL/BMDU, can change.

* fixed the computation of the Laplace weights of the covariate submodels (fun.w(), fun.w.QE4(),
  fun.wQ(), fun.wQ.QE4()): the prior density at the mode was computed as a sum over covariate
  levels instead of the product of the prior densities of all parameters, and the prior on c was
  counted once per covariate level. **This influences modeling results:** submodel weights,
  selected submodels, model weights and model-averaged BMD/BMDL/BMDU from full.laplace_MA_Cov()
  and full.laplace_MA_Q_Cov() can change. Analyses without covariate are not affected.

* fixed use of the wrong priors for the Quadratic Exponential model in the covariate analysis:
  in fun_cov_selectionQ() the QE4 submodel weights were overwritten by weights based on the
  non-QE4 priors, and in full.laplace_MA_Cov() the final model weights of QE4_N and QE4_LN used
  the non-QE4 priors. **This influences modeling results** for the QE4 models (and hence model
  averaging) in the covariate analysis.

* internal: the four fun.w functions now share one helper per data type and compute the prior
  on the log scale.
  
## BMABMDR 0.2.4  

* fixed issue in optimization check
  
## BMABMDR 0.2.3  

* fixed syntax issue in optimizing for Laplace
  
## BMABMDR 0.2.2

* fixed compilation issues

## BMABMDR 0.2.1

* dose response test: changed output to give BF in favor of the NULL model

## BMABMDR 0.2.0

**MAJOR BUG FIX**: 

* fixed bug in the lognormal Stan models: the Jacobian term was computed on the
  shifted log-scale data, which made the log marginal likelihoods of all lognormal
  models too low when at least one geometric mean is < 1. **This influences modeling
  results:** model weights and model-averaged BMD/BMDL/BMDU from sampling_MA()
  (incl. clustered and covariate versions) were biased towards the normal models
  for such data. Laplace results and fits of individual models are not affected.

* fixed missing Jacobian term for the control group in the lognormal model
  LN4 with covariates (BMD & d on covariate), which affects its model weight

## BMABMDR 0.1.21

* added column with weights of converged models to summary.BMADR() output

* fixed plotting to include only converged models in weights plot (if requested)

* added more informative warning messages

* added option for custom prior on d for covariate analysis

* fixed plot of model fits showing incorrect x-axis (dose levels)

* fixed installation issue (updated Stan syntax) - rstan version should now be at least 2.26.x !!

* included user-specific plot axis labels

* fixed issue with continuous clustered data when no between-litter variation is present

* changed cutoff for bayes factor in dose-response test 

## BMABMDR 0.1.20

* corrected plotting functions to display BMD posterior always above 0

## BMABMDR 0.1.19

* corrected plotting functions

## BMABMDR 0.1.18

* fixed issue with covariate ordering

## BMABMDR 0.1.17

* added function to fit PERT to posterior

* fixed issue with extended dose range for continuous data w/ litter effect

## BMABMDR 0.1.16

* fixed issue in PREP_DATA() for fold change parameter (error 'negative shape parameter')

* fixed starting value for rho (>0 for clustered quantal data)

## BMABMDR 0.1.15

* fixed issue in anydoseresponseQ() for clustered quantal data

* fixed issue in fitting for clustered quantal data with unequal litter sizes

## BMABMDR 0.1.14

* added possibility to use prior weights that are not 0/1

## BMABMDR 0.1.13

* fixed error in covariate analysis when using individual data (lognormal data preparation)

## BMABMDR 0.1.12

* fixed extracted parameters of saturated model for quantal data

## BMABMDR 0.1.11

* fixed modelTestQ() for data with multiple observations per dose (w/o litter effect)

## BMABMDR 0.1.10

* fixed modelTestQ() for data with multiple observations per dose (w/o litter effect)

* fixed plot.BMADR() for continuous data (mistake in plot of dose levels introduced in 0.1.9)

* fixed testallmodels option to include all models with prior.weight > 0

## BMABMDR 0.1.9

* fixed sporadic error in plot.BMADR()

* fixed error in plot.BMADRQ() for clustered quantal data (when updating ggplot to 3.5.1)

* fixed data (SD) in basic.plot() for lognormal models

* fixed estimate of rho (was not given in output) for Quantal clustered model QE4

## BMABMDR 0.1.8

* corrected label in plots for XX% CrI (added 'pvec' to output from Laplace and Sampling methods)

* fixed plot.BMADR() for continuous clustered data

## BMABMDR 0.1.7

* fixed modelTest() for lognormal distribution

## BMABMDR 0.1.6

* fixed covariates weights calculation / likelihood: fold change parameter

* fixed covariate analysis throwing error when model was not fit

* fixed mistake in data passed to saturated model for clustered LN data prep: **litters of size 1 can be included in the analysis**

* for testallmodels = TRUE, fixed bayes factor for lognormal models

* covariate analysis (continuous): added option to give geometric summary statistics as input in full.laplace_MA_Cov()

* adjusted default pvec in samplingQ_MA() to give 90%CrI instead of 95%CrI

* change of quantal data saturated model: this may impact results of the DR test and bayes factors for GOF

* added option to enforce monotonicity in the saturated model (quantal)

## BMABMDR 0.1.5

* included option to compare all Quantal models to saturated model

## BMABMDR 0.1.4

* added option for informative priors in covariate analysis (not to be included in WebApp)

## BMABMDR 0.1.3

* fixed covariates likelihood fold change parameter

* fixed null model start values

## BMABMDR 0.1.2

* fixed start value BMD if 0

## BMABMDR 0.1.1

* changed mistake in BMD start value calculation in covariate analysis

## BMABMDR 0.1.0

* fixed error in basic.plot()

## BMABMDR 0.0.0.9087

* fixed error in modelTestQ()

## BMABMDR 0.0.0.9086

* fixed error in covariate analysis when using only lognormal distribution

## BMABMDR 0.0.0.9085

* fixed error in covariate analysis when using only lognormal distribution

## BMABMDR 0.0.0.9084

* updated modelTest w/ possibility to test each model against saturated model

## BMABMDR 0.0.0.9083

* implemented modelTest w/ possibility to test each model against saturated model

## BMABMDR 0.0.0.9083

* allow litters of size 1 for clustered quantal data

## BMABMDR 0.0.0.9082

* fixed dataprep for maxDose<1

## BMABMDR 0.0.0.9081

* fixed anydoseresponseQ()

## BMABMDR 0.0.0.9080

* fixed error in modelTestQ()

## BMABMDR 0.0.0.9079

* implemented anydoseresponseQ without using 'brms' package

## BMABMDR 0.0.0.9078

* fix error in modelTest()

## BMABMDR 0.0.0.9077

* fix error in Laplace function

## BMABMDR 0.0.0.9076

* fixed error in quantile() function

## BMABMDR 0.0.0.9075

* added output in Laplace function (for use in simulations)

* fixed error in solving Hessian

## BMABMDR 0.0.0.9074

* updated modelTest function

## BMABMDR 0.0.0.9073

* provide error message if clustered = TRUE but some litters contain only one observation

## BMABMDR 0.0.0.9072

* fixed error in plot for heavily left-skewed distribution

## BMABMDR 0.0.0.9071

* fixed error in sampling

## BMABMDR 0.0.0.9070

* use default start values for MCMC if optimizing step not working

## BMABMDR 0.0.0.9069

* change in weights calculation to prevent error in solve(), now using Moore-Penrose pseudoinverse of hessian

## BMABMDR 0.0.0.9068

* fixed warnings that trigger an error in R-4.3

## BMABMDR 0.0.0.9067

* added 'Covariate' column to output of full.laplace_MA_Cov in summary table

## BMABMDR 0.0.0.9065

* added option for extended dose range upper value (default = 3)

* fixed error Covariate analysis (BMD prior if maxDose/2 < 0.5)

## BMABMDR 0.0.0.9064

* added model-averaged posterior of bkg and maxy (not relevant for R4EU platform)

* fixed error in plot function

## BMABMDR 0.0.0.9063

* fixed graphical presentation of BMD posterior

## BMABMDR 0.0.0.9062

* fixed code that occasionally triggers error in ModelTest

* plot_prior: truncated prior for d

* implemented user-defined prior for d (in PREP_DATA_*: option prior.d = 'custom')

* added License file

## BMABMDR 0.0.0.9061

* added option to plot function to indicate whether only converged models (conv = TRUE) should be plotted, defaults to FALSE

* set MA_conv equal to MA if all models converged

* updated plot legends

## BMABMDR 0.0.0.9060

* fixed likelihood L4_Q clustered

* fix compatibility with ggplot2 v3.4.2

## BMABMDR 0.0.0.9059

* warning message sampling specifying whether models are excluded for Bridge or Laplace

* exclude models that are not included in MA (due to fitting problems) from plots

* reversed BF in modelTest to correspond to Platform documentation

* fixed error induced by modelTest (likelihood calculation)

## BMABMDR 0.0.0.9058

* reversed BF in modelTest

* updated package documentation

## BMABMDR 0.0.0.9057

* Fixed covariate plot

## BMABMDR 0.0.0.9056

* Updated quantal covariate analysis

## BMABMDR 0.0.0.9055

* Fixed error continuous covariate analysis (to do for quantal)

## BMABMDR 0.0.0.9054

* Updated output of Shapiro Wilks test to be more specific

* Added covariate levels to summary table in full.laplace_MA_Cov()

## BMABMDR 0.0.0.9053

* Updated x-range for plot_priorQ

* Changed covariate plot to log10-scale for dose 

## BMABMDR 0.0.0.9052

* Updated plots to allow for non-zero first dose

* Updated continuous PREP_DATA functions to allow for non-zero first dose

## BMABMDR 0.0.0.9051

* Fixed plot for quantal covariates (accounting for different dose levels between covariate levels)

* Updated implementation for continuous covariates accounting for different dose levels

## BMABMDR 0.0.0.9050

* Fixed BMD shape for informative prior (should not default to 4)

## BMABMDR 0.0.0.9049

* Fixed covariates plot and summary tables to be on original dose range

## BMABMDR 0.0.0.9048

* Fixed dependency issue in anydoseresponse for continuous data

## BMABMDR 0.0.0.9047

* Updated anydoseresponseQ() to use the brms package --> 'use.mcmc' argument is gone now

* Model-averaged posterior is truncated AFTER calculating the credible interval

## BMABMDR 0.0.0.9046

* Updated plotting functions to use correct data (arithmetic vs geometric)

* Model-averaged posterior truncated at maxDose^2; when this happens, a warning is included in the output as 'p.msg'

* Model-specific BMD plot also truncated at maxDose^2

## Update 29/11/2022

* Added 'log' option in plot.BMADR() function (defaults to FALSE, if TRUE the response is plotted on log10 scale)

* Fixed gamlss error for continuous data

## Update 29/09/2022

* Fixed small error in covariate implementation (Laplace function)

## Update 27/09/2022

* LL.R updated to include likelihood of null model for quantal and clustered continuous data

* anydoseresponse.R updated to include option to use Laplace (use.mcmc = FALSE) for clustered quantal and clustered continuous data

## Updates 22/09/2022

* PREP_DATA_N_C and PREP_DATA_LN_C now return 4 additional objects: shapiro.p, shapiro.msg, bartlett.p, bartlett.msg (containing the p-value for shapiro/bartlett test and the corresponding message)

* anydoseresponseQ now works with Laplace for clustered data by specifying 'cluster = TRUE, use.mcmc = FALSE'

## Updates 27/07/2022

* Merged plot_prior.R scripts for clustered and unclustered endpoints

* Added getBMD.R script for covariates

* Added fun_cov_selection.R script for covariates

* Added plot_model_fit.R script for covariates

* Merged output.R scripts for all endpoints

* Merged classes.R scripts for all endpoints

* Merged diagnostics.R scripts for all endpoints

* Merged anydoseresponse.R scripts for all endpoints

* Merged DRM.R scripts for all endpoints

* Merged FUNs.R scripts for all endpoints

* Added NtoLN() and LNtoN() functions to FUNs.R script

* Merged fun_Data.R scripts for all endpoints

* Merged fun_Laplace.R scripts for all endpoints

* Merged fct_optim.R scripts for all endpoints

* Merged LL.R scripts for all endpoints

* Merged fun_modelTest.R scripts for all endpoints

* Merged fct_mcmc.R scripts for all endpoints

* Merged fun_Sampling.R scripts for all endpoints

* Merged plot_prior.R scripts for all endpoints


## General Updates

* Added help files to all the functions 

* Added News.md file

* Added tests and examples

* Added two internal datasets


## Specific Updates

* Added function to get the available models. 

* Updated methods for continuous endpoints in case of negative geometric means (this change affects almost all files)

* Internal datsets are now available for testing the functions in the package

* The available datasets are: immunotoxicity(continuous-increasing), LearningMemory(continuous-decreasing)

* To get the default prior for the maximum response (similar for LN):

    data\_N <- PREP\_DATA\_N(summ.data, sumstats = T, q = q)
    
    min.maxresp <- data\_N\$data\$priorlb[3]*data\_N\$data\$priormu[1]
    
    mode.maxresp <- data\_N\$data\$priormu[3]*data\_N\$data\$priormu[1]
    
    max.maxresp <- data\_N\$data\$priorub[3]*data\_N\$data\$priormu[1]
