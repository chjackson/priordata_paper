## Constants

mspl <- survextrap::mspline_spec(survival::Surv(years,status) ~ 1,
                                 data=survextrap::colons, add_knots=10)
beta_elic <- list(a=7, b=15)
elic_surv_summ <- data.frame(time = c(10, 10, 10),
                             probs = c(0.025, 0.5, 0.975)) |>
  dplyr::mutate(quantiles = qbeta(probs, beta_elic$a, beta_elic$b))
nsim_sv <- 50000

## Functions 

plot_mspline_example <- function(){
  p_example <- c(0.2, 5, 15, 4, 1)
  knots <- c(5,10,15,20)
  cols <- c(flex="red",samep="darkgreen",const="blue")
  bdf <- mspline_plotdata(knots=knots, scale=3, coefs=p_example, tmax=25)
  ggplot(bdf, aes(x=time, y=value, group=term)) +
    geom_line(col="gray60") +
    geom_line(aes(x=time, y=haz), col=cols["flex"], inherit.aes = FALSE, lwd=1.5) +
    xlab("Years") +
    ylab("Hazard") +
    theme_minimal() +
    theme(panel.grid.minor = element_blank()) +
    scale_x_continuous(breaks=knots, limits=c(0, 25)) +
    scale_y_continuous(limits=c(0, max(c(bdf$value, bdf$haz)))) 
}

make_elic_surv_summ <- function(){
  elic_surv_summ <- data.frame(time = c(10, 10, 10),
                     probs = c(0.025, 0.5, 0.975)) |>
    mutate(quantiles = qbeta(probs, beta_elic$a, beta_elic$b))
  elic_surv_summ
}

plot_surv_prior_samples <- function(){
  set.seed(2)
  survdf <- prior_sample_survival(knots=mspl$knots, df=mspl$df, 
                                  prior_hsd = p_gamma(2, 1), 
                                  prior_hscale = p_normal(0, 10), 
                                  smooth_model="random_walk", 
                                  nsim=50)
  elic_wide <- elic_surv_summ |> 
    pivot_wider(names_from=probs, values_from=quantiles)
  ggplot(survdf, aes(x=time, y=surv, group=rep)) +
    geom_line(alpha=0.3, lwd=1.5) +
    theme_minimal() +
    theme(panel.grid.minor = element_blank()) +
    xlab("Years") + ylab("Survival probability") +
    geom_errorbar(data=elic_wide, aes(x=time,ymin=`0.025`,ymax=`0.975`),
                  inherit.aes=FALSE, lwd=2, col="blue", width=0.2) +
    geom_point(data=elic_wide, aes(x=time, y=`0.5`),
               inherit.aes = FALSE, size=1.5)
}

make_priorsample_surv <- function(){
  sam <- prior_sample(mspl, 
                      prior_hsd = p_gamma(2, 1), 
                      prior_hscale = p_normal(0, 10), 
                      smooth_model="random_walk", nsim=nsim_sv)
  priorsample_logH10 <- Hsurvmspline(10, sam$alpha, sam$coefs, mspl$knots, log=TRUE)
  fudge01 <- function(x, eps=1e-08){pmin(pmax(x, eps), 1 - eps)}
  fudge01(exp(-exp(priorsample_logH10)))  
}

make_pdata_surv_conj <- function(priorsample_surv, beta_elic){
  pdata_surv_conj <- priordata_conjugate_binomial(priorsample_surv, beta_elic=beta_elic)
  pdata_surv_conj
}

do_priordata_opt <- function(pdata_surv_conj, priorsample_surv){
  priordata_res <- priordata_opt_binomial(
    sample_prior = priorsample_surv,
    elicited = elic_surv_summ,
    pdata_init = pdata_surv_conj,
    diag = TRUE
  )
  priordata_res
}

make_cdf_elicx <- function(priorsample_surv, priordata_res){
  set.seed(1)
  cdf <- post_cdf_binomial(priorsample_surv, priordata_res,
                           elic_surv_summ$quantiles, mcse = "boot", diag=TRUE)
  cdf_elicx <- elic_surv_summ
  cdf_elicx$fitted <- cdf
  cdf_elicx$fitted_se <- attr(cdf, "mcse")
  cdf_elicx$fitted_lower <- cdf - 1.96 * attr(cdf, "mcse")
  cdf_elicx$fitted_upper <- cdf + 1.96 * attr(cdf, "mcse")
  attr(cdf_elicx, "khat") <- attr(cdf, "psis")$diagnostics$pareto_k
  stopifnot(attr(cdf_elicx, "khat") < 0.7)
  attr(cdf_elicx, "ess") <- attr(cdf, "psis")$diagnostics$n_eff
  cdf_elicx
}


do_manderson_opt <- function(){
  target_lcdf <- function(x) {
    pbeta(x, beta_elic$a, beta_elic$b, log.p = TRUE) 
  }

  target_lpdf <- function(x) {
    dbeta(x, beta_elic$a, beta_elic$b, log = TRUE) 
  }

  target_sampler <- function(n) {
    rbeta(n=n, beta_elic$a, beta_elic$b) 
  }

  elic_time <- 10 

  prior_predictive_sampler <- function(n, lambda) {
    prior_hsd <- p_gamma(lambda["hsd_shape"], lambda["hsd_rate"])
    prior_hscale <- p_normal(lambda["hscale_mean"], lambda["hscale_sd"])
    psam <- survextrap::prior_sample(mspline=mspl, 
                                     prior_hsd=prior_hsd, 
                                     prior_hscale=prior_hscale, 
                                     smooth_model="random_walk",
                                     nsim=n)
    psurvmspline(elic_time, alpha=psam$alpha, coefs=psam$coefs, 
                 knots=mspl$knots, lower.tail=FALSE)
  }

  param_set <- makeParamSet(
    makeNumericParam(id = "hsd_shape", lower = 0.1, upper = 5),
    makeNumericParam(id = "hsd_rate", lower = 0.1, upper = 10),
    makeNumericParam(id = "hscale_mean", lower = -2, upper = 2),
    makeNumericParam(id = "hscale_sd", lower = 0.1, upper = 5)
  )

  pbbo_res <- suppressWarnings(pbbo(
    target_lcdf = target_lcdf,
    target_lpdf = target_lpdf,
    target_sampler = target_sampler,
    prior_predictive_sampler = prior_predictive_sampler,
    param_set = param_set,
    n_crs2_iters = 300,
    n_internal_prior_draws = 5e3,
    n_internal_importance_draws = 1e3,
    importance_method = "uniform",
    bayes_opt_batches = 2, # from 1
    bayes_opt_iters_per_batch = 100, # from 50 
    bayes_opt_design_points_per_batch = 40
  ))

  mand_opt <- pbbo_res %>%
    get_best_lambda()
  mand_opt
}

## CDF of 10 year survival implied by the priors derived by the method of
## Manderson and Goudie, evaluated at the same points as the prior data CDFs
make_mand_cdf <- function(mand_opt, x = ppoints(100)){
  psam <- survextrap::prior_sample(mspline = mspl,
                                   prior_hsd = p_gamma(mand_opt[["hsd_shape"]],
                                                       mand_opt[["hsd_rate"]]),
                                   prior_hscale = p_normal(mand_opt[["hscale_mean"]],
                                                           mand_opt[["hscale_sd"]]),
                                   smooth_model = "random_walk",
                                   nsim = nsim_sv)
  surv10 <- psurvmspline(10, alpha = psam$alpha, coefs = psam$coefs,
                         knots = mspl$knots, lower.tail = FALSE)
  data.frame(x = x, cdf = ecdf(surv10)(x))
}


plot_results_survival <- function(priordata_res, pdata_surv_conj, cdf_elicx, mand_cdf){
  diags <- attr(priordata_res,"diag")
  heatmap <- ggplot(diags$loss, aes(x=y, y=n, fill=loss)) + 
    geom_tile() + theme(legend.position = "none") + 
    ggtitle("Loss (darker is lower)") + 
    theme(plot.title=element_text(size=10),
          axis.title=element_text(size=10)) +
    scale_x_continuous(breaks=seq(0,12,by=2))
  y_opt <- priordata_res
  resplot <- 
    diags$cdf |> 
    left_join(diags$loss, by=c("y","n")) |>
    mutate(yn=sprintf("y=%s, n=%s, loss=%s", 
                      y, n, round(loss,2))) |>
    filter((y==pdata_surv_conj$y & n==pdata_surv_conj$n) | 
           (y==y_opt$y & n==y_opt$n) | 
           (y==6 & n==23) |
           (y==8 & n==23))
  pd_levels <- levels(factor(resplot$yn))[c(2,3,1,4)]

  mand_lab <- "Derived priors"
  all_levels <- c(pd_levels, mand_lab)
  resplot <- resplot |> mutate(yn = factor(yn, levels=all_levels))
  mand_cdf <- mand_cdf |> mutate(yn = factor(mand_lab, levels=all_levels))
  cdf_elicx <- cdf_elicx |>
    mutate(yn=sprintf("y=%s, n=%s, loss=%s", 
                      y_opt$y, y_opt$n, round(y_opt$loss,2)),
           yn = factor(yn, levels=all_levels))
  cols <- setNames(c(scales::hue_pal()(length(pd_levels)), "black"), all_levels)
  lwds <- c(rep(1.5, length(pd_levels)), 0.5)
  
  ggplot(resplot,
         aes(x=x, y=cdf, col=yn, group=yn)) + 
    xlab("10 year survival probability") + 
    ylab("Cumulative belief distribution") +
    geom_line(lwd=1.5) + 
    geom_line(data = mand_cdf, lwd=0.5, alpha=0.5) +
    geom_errorbar(data = cdf_elicx, lwd=1.5, width=0.01, 
                  aes(x=quantiles, ymin=fitted_lower, ymax=fitted_upper, col=yn),
                  inherit.aes = FALSE) +
    geom_point(data = cdf_elicx, aes(x=quantiles, y=probs), 
               size=1.8, inherit.aes = FALSE, alpha=0.5) +
    annotation_custom(grob=ggplotGrob(heatmap), 
                      xmin = 0.6, xmax=1, ymin=0, ymax=0.72) + 
    scale_colour_manual(values = cols, breaks = all_levels, drop = FALSE) +
    guides(colour = guide_legend(position="inside",
                                 override.aes = list(linewidth = lwds))) +
    theme(legend.position.inside = c(0,0.95),
          legend.justification.inside = c(0, 1),
          legend.background = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(size=10))
}
