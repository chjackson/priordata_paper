library(targets)
library(tarchetypes)

tar_option_set(packages = c("tidyverse","rstan","posterior","tidybayes","survextrap","priordata","pbbo","ParamHelpers","flexmix","mlrMBO"))

## TODO set up renv to specify versions, eg need survextrap > 1.0.1

tar_source(c(
  "R/survival_example.R",
  "R/height_example.R",
  "R/tikz_figures.R"
))

list(

### SURVIVAL EXAMPLE
  tar_target(consts, list(nsim_sv=nsim_sv)),

## Illustration of the background
  tar_target(fig_mspline_example, plot_mspline_example()),

## Illustration of vague prior-implied and elicited QOI
  tar_target(fig_surv_prior_samples, plot_surv_prior_samples()),

## Sample of QOI (10 year survival prob) from the prior 
  tar_target(priorsample_surv, make_priorsample_surv()),

## Prior data, deduced by conjugacy (including prior and posterior beta pars)
  tar_target(pdata_surv_conj, make_pdata_surv_conj(priorsample_surv, beta_elic)),

## Prior data, refined by numerical methods.  $opt contains 1-row df with results
  tar_target(priordata_res, do_priordata_opt(pdata_surv_conj, priorsample_surv)),

  tar_target(cdf_elicx, make_cdf_elicx(priorsample_surv, priordata_res)),

## Illustrate goodness of fit of prior data to elicited info
  tar_target(fig_results_survival, plot_results_survival(priordata_res, pdata_surv_conj, cdf_elicx, mand_cdf)),

## Comparison with Andrew Manderson's method
  tar_target(mand_opt, do_manderson_opt()),

## CDF of 10 year survival under the priors derived by Manderson's method
  tar_target(mand_cdf, make_mand_cdf(mand_opt)),

  
### HEIGHT EXAMPLE 
## Illustration of the background
  tar_target(fig_height_example, plot_height_example()),

  ## Elicited dist and its summaries, by age
  tar_target(hconsts, list(nsim_ht=nsim_ht, height_elic=height_elic)),

  tar_target(height_elic_summ, make_height_elic_summ()),

## Monte Carlo sample of qoi from vague prior 
  tar_target(priorsample_ht_age, make_priorsample_ht_age()),

## Illustrate vague prior 
  tar_target(fig_height_vague_priors, plot_height_vague_priors(priorsample_ht_age)),

## Prior data, deduced by conjugacy 
  tar_target(pdata_ht_conj, make_pdata_ht_conj(priorsample_ht_age)),

## Core computation behind accurate numerical method 
##  tar_target(mbores, make_mbores(priorsample_ht_age, height_elic_summ)),

# Prior data from accurate numerical method
## tar_target(pdata_exact, make_pdata_exact(mbores)),
  tar_target(pdata_ht_opt, make_pdata_ht_opt(pdata_ht_conj, priorsample_ht_age, height_elic_summ)),

#  Inference of height distribution under both conjugate and exact priors
  tar_target(cdfs, make_cdfs_all(pdata_ht_conj, pdata_ht_opt, 
    priorsample_ht_age, height_elic_summ)),

# Plot CDFs of height. 
## Loss surface around the solutions, for inset contour plots
  tar_target(loss_contours, make_loss_contours(pdata_ht_conj, pdata_ht_opt,
    priorsample_ht_age, height_elic_summ)),

  tar_target(fig_elic_height, plot_elic_height(cdfs, height_elic_summ, loss_contours,
    pdata_ht_conj, pdata_ht_opt)),


### TIKZ FIGURES (DAGs)
## LaTeX sources tracked as files, so figures rebuild only when a source changes.
## Standalone sources can also be compiled by hand: see R/tikz_figures.R
  tar_target(tikz_preamble, "fig_source/tikz_preamble.tex", format="file"),
  tar_target(dag_tex, "fig_source/dag.tex", format="file"),
  tar_target(dag_pred_tex, "fig_source/dag_pred.tex", format="file"),
  tar_target(fig_dag, build_tikz(dag_tex, "figures/dag.pdf", tikz_preamble), format="file"),
  tar_target(fig_dag_pred, build_tikz(dag_pred_tex, "figures/dag_pred.pdf", tikz_preamble), format="file"),

  tar_quarto(manuscript, "main.qmd")
)
