## Constants

nsim <- 50000
height_elic <- data.frame(age = c(2, 8, 13, 18, 30),
                          ybar = c(88, 130, 160, 172, 172),
                          se = c(3.5, 5.5, 8, 9.5, 5)) |>
  dplyr::mutate(lower=ybar-1.96*se, upper=ybar+1.96*se)


## Functions

plot_height_example <- function(){
  hdf <- data.frame(
    age = seq(0, 30, by=0.1) 
  ) |>
    mutate(height = PB1(age, h0=140, h1=160, gamma=13, s0=0.1, s1=2))
  ggplot(hdf, aes(x=age, y=height)) +
    geom_line(lwd=1.5) + 
    scale_x_continuous(breaks=c(0,13,20),
                       labels = scales::label_parse()(c("0","gamma==13","20"))) +
    scale_y_continuous(breaks=c(0,50,100,140,160), 
                       labels = scales::label_parse()(
                         c("0","50", "100","h[0]==140","h[1]==160"))) +
    theme(axis.text=element_text(size=15),
          axis.title=element_text(size=15)) +
    ylab("Height (cm)") + xlab("Age (years)")
}

make_height_elic_summ <- function(){
  probs <- c(0.025, 0.5, 0.975)
  nage <- nrow(height_elic)
  height_elic_summ <- height_elic[rep(1:nage, each=3),] |>
    mutate(probs = rep(probs, nage)) |>
    mutate(quantiles = qnorm(probs, ybar, se)) |>
    select(age, probs, quantiles)
  height_elic_summ
  ## pv() default priors are in priordata package
}

make_priorsample_ht_age <- function(){
  standat_priorpred <- priordata:::height_standat(obsdata=NULL, pdata=NULL,
                                                  age_pred = 0:30)
  set.seed(1)
  sampp <- rstan::sampling(priordata:::stanmodels$height, data=standat_priorpred, chains=1, iter=nsim, refresh=0)

  logabs <- function(x){
    ## For display of quantities skewed in both positive and negative directions
    ## Squashes positive and negative numbers towards zero by a log transform
    ifelse(abs(x) <= 1, x, sign(x)*log10(abs(x)))
  }

  priorsample_ht_age <- as_draws(sampp) |> 
    tidybayes::gather_draws(height_pred[age]) |> 
    mutate(age = (0:30)[age], 
           logvalue = logabs(.value))
  priorsample_ht_age
}

plot_height_vague_priors <- function(priorsample_ht_age){
  brks <- c(20, 50, 100, 150, 200, 300)
  labs <- c(20, 50, 100, 150, 200, 300)

  sla <- priorsample_ht_age |> group_by(age) 
  interval95 <- sla |> median_qi(.value)
  interval50 <- sla |> median_qi(.value, .width=0.5)

  ggplot(priorsample_ht_age |> filter(.draw <= 20), 
         aes(x=age, y=.value, group=.draw)) + 
    geom_ribbon(data=interval95, aes(x=age, ymin=.lower, ymax=.upper), 
                fill="gray90", alpha=0.5, inherit.aes = FALSE) +
    geom_ribbon(data=interval50, aes(x=age, ymin=.lower, ymax=.upper), 
                fill="gray70", alpha=0.5, inherit.aes = FALSE) +
    geom_line(lwd=0.7, col="purple", alpha=0.3) + 
    theme_bw() +
    coord_cartesian(ylim=c(50, 200)) +
    scale_y_continuous(breaks = brks, labels = labs) + 
    xlab("Age (years)") + ylab("Height (cm, log10 scale)") +
    geom_pointrange(aes(x=age, y=ybar, ymin=lower, ymax=upper),
                    data=height_elic, #|> 
                                        #mutate(ybar=log10(ybar), lower=log10(lower), upper=log10(upper)), 
                    col="blue", size=0.4, lwd=1, 
                    inherit.aes = FALSE)
}


make_pdata_ht_conj <- function(priorsample_ht_age){
  pdata_ht_conj <- NULL
  for (i in seq_along(height_elic$age)){
    agei <- height_elic$age[i]
    sample_prior <- priorsample_ht_age |> filter(age==agei) |> pull(.value)
    cpost  <- as.list(height_elic |> filter(age==agei) |> select(ybar, se))
    pdata_ht_conj <- rbind(pdata_ht_conj, 
                          priordata_conjugate_normal(sample_prior, cpost))
  }
  pdata_ht_conj$age <- height_elic$age
  pdata_ht_conj
}


### TODO add contour inset to Fig 8 or separate 


bayes_opt <- function(agei, priorsample_ht_age, height_elic_summ, method="exact") { # needs height_elic_summ, height_elic, mixpriors 
  elicited <- height_elic_summ |>  filter(age==agei)
  
  hfn <- function(pdata, ...) height_model_fn(pdata, agei, ...)
#  mixprior <- if (method=="mixture") mixpriors[[match(agei, height_elic$age)]] else NULL
  model_fn <- if (method=="exact") hfn else NULL 
  init_ybar <- height_elic$ybar[height_elic$age==agei]
  init_se <- height_elic$se[height_elic$age==agei]
  sample_prior <- priorsample_ht_age |> filter(age==agei) |> pull(.value)
  
  obj <- makeSingleObjectiveFunction(
    name = "normal_objective",
    fn = function(x) { 
      normal_objective(par=c(x[["ybar"]],x[["logse"]]),
                       sample_prior=sample_prior,
                       elicited=elicited, mixprior=NULL, model_fn=model_fn,
                       refresh=0)
    },
    par.set = makeParamSet(
      makeNumericParam("ybar", lower=init_ybar*0.9, upper=init_ybar/0.9),
      makeNumericParam("logse", lower=log(init_se)*0.9, upper=log(init_se)/0.9)
    ),
    minimize = TRUE,
    noisy = TRUE
  )
  des <- generateDesign(n = 10, par.set = getParamSet(obj), fun = lhs::randomLHS)
  surr_km <- mlr::makeLearner("regr.km", predict.type = "se", covtype = "matern3_2", 
                         nugget.estim = TRUE,
                         control = list(trace = FALSE))
  control <- mlrMBO::makeMBOControl(final.method = "best.predicted", final.evals=20)
  min_in_sec <- 60 
  control <- mlrMBO::setMBOControlTermination(control, time.budget = 1*min_in_sec)
  control <- mlrMBO::setMBOControlInfill(control, crit = mlrMBO::makeMBOInfillCritAEI())
  run <- mbo(obj, design = des, learner = surr_km, control = control, show.info = TRUE)
  run
}

make_mbores <- function(priorsample_ht_age, height_elic_summ){
  set.seed(1)
  mbores <- vector(5, mode="list")
  for (i in 1:5){
    mbores[[i]] <- bayes_opt(height_elic$age[i], priorsample_ht_age, height_elic_summ, height_elic, method="exact")
  }
  mbores
}


make_pdata_ht_opt <- function(pdata_ht_conj, priorsample_ht_age, height_elic_summ){
#  pdata_opt <- lapply(mbores, function(x){
#    as.data.frame(x$x) |> mutate(se=exp(logse)) |> select(ybar,se)
#  })
#  pdata_opt <- do.call("rbind", pdata_opt) |> mutate(age=height_elic$age)

  pdata_opt <- data.frame(age = numeric(), ybar = numeric(), se = numeric())
  for (i in seq_along(height_elic$age)) {
    agei <- height_elic$age[i]
    pdata <- pdata_ht_conj |> filter(age == agei)
    sample_prior <- priorsample_ht_age |> filter(age == agei) |> pull(.value)
    elicited <- height_elic_summ |> filter(age == agei)
    nopt <- normal_opt(pdata, sample_prior, elicited,
                       optim_control = list(trace = 1, REPORT = 1))
    pdata_opt <- rbind(pdata_opt, cbind(age = agei, nopt))
  }

  pdata_opt
}


make_cdfs <- function(pdata, priorsample_ht_age, height_elic_summ, seed=1){
  set.seed(seed)
  loss <- mcse <- khat <- ess <- numeric(5)
  nx <- 100; x <- matrix(nrow=nx, ncol=5) 
  cdfs <- matrix(nrow=nx, ncol=5)

  for (i in 1:nrow(height_elic)){
    agei <- height_elic$age[i]
    pdatai <- pdata |> filter(age==agei)
    elicited <- height_elic_summ |>  filter(age==agei)
    sample_prior <- priorsample_ht_age |> filter(age==agei) |> pull(.value)
    x[,i] <- seq(height_elic$ybar[i] - 3*height_elic$se[i],
                 height_elic$ybar[i] + 3*height_elic$se[i], length=nx)

    cdfs[,i] <- post_cdf_normal(sample_prior, pdatai, x[,i])
    lcn <- loss_cdf_normal(sample_prior, pdatai, elicited, mcse="boot", diag=TRUE)
    loss[i] <- lcn
    mcse[i] <- attr(lcn,"mcse")
    khat[i] <- attr(lcn, "psis")$diagnostics$pareto_k
    stopifnot(khat[i] < 0.7)
    ess[i] <- attr(lcn, "psis")$diagnostics$n_eff
  }
  lossdf <- data.frame(age=height_elic$age, loss=loss, mcse=mcse,
                       khat=khat, ess=ess) |>
    mutate(lab=sprintf("MAD loss %s (MCSE %s)", round(loss,3), mcse=signif(mcse,1)),
           y = 0.8) |>
    left_join(height_elic |> select(age, x=lower))
  
  cdfs <- as.data.frame(cdfs) |> 
    pivot_longer(cols=V1:V5, names_to="age", names_prefix="V", values_to="cdf") |>
    mutate(age = height_elic$age[as.numeric(age)],
           x = as.numeric(t(x)))
  list(cdfs=cdfs, lossdf=lossdf)
}

make_cdfs_all <- function(pdata_ht_conj, pdata_ht_opt, priorsample_ht_age, height_elic_summ){
  resconj <- make_cdfs(pdata_ht_conj, priorsample_ht_age, height_elic_summ, seed=1)
  resopt <- make_cdfs(pdata_ht_opt, priorsample_ht_age, height_elic_summ, seed=2)

  if (0){
    resc$diags ## checking convergence - occasional failures for particular seed 
    rese$diags ## Prioritise rhat and traces over divergence proportion
  }

  cdfs <- list(resconj=resconj, resopt=resopt)
  cdfs
}

plot_elic_height <- function(cdfs, height_elic_summ, loss_contours,
                             pdata_ht_conj, pdata_ht_opt){
  resconj <- cdfs$resconj
  resopt <- cdfs$resopt
  models <- c("Conjugate","Optimised")
  lossdf <- rbind(resconj$lossdf, resopt$lossdf)
  lossdf$npcy <- rep(c(0.97, 0.89), each=5)  # top left of panel, where the CDF is near 0
  lossdf$model <- rep(models, each=5)
  cdfs <- rbind(resconj$cdfs, resopt$cdfs) |> 
    mutate(model =rep(models, each=nrow(resconj$cdfs)))
  ## Inset contour plots of the loss surface, one per panel
  insets <- tibble(age = height_elic$age, npcx = 0.99, npcy = 0.02)
  insets$plot <- lapply(height_elic$age, function(agei){
    plot_loss_inset(loss_contours |> filter(age==agei),
                    pdata_ht_conj |> filter(age==agei),
                    pdata_ht_opt |> filter(age==agei))
  })
  ggplot(cdfs,
         aes(x=x, y=cdf, col=model, group=model)) + 
    geom_line() +  
    facet_wrap(~age, nrow=3, scales="free_x",
               labeller=labeller(age=function(x) paste("Age", x))) +
    geom_point(data=height_elic_summ, aes(x=quantiles, y=probs), inherit.aes=FALSE, 
               col="black") +
    ggpp::geom_text_npc(data=lossdf, aes(npcx=0.02, npcy=npcy, label=lab, col=model), hjust=0, vjust=1, 
              size=2, show.legend=FALSE) +
    ggpp::geom_plot_npc(data=insets, aes(npcx=npcx, npcy=npcy, label=plot),
                        hjust=1, vjust=0, vp.width=0.42, vp.height=0.45,
                        inherit.aes=FALSE) +
    scale_colour_manual(breaks=models, values=c("black","blue")) +
    theme(legend.position = "inside",
          legend.position.inside = c(1,0),
          legend.justification = c(1,0),
          legend.title = element_blank()) +
    xlab("Individual height (cm)") + ylab("Cumulative distribution")
}


## Calculate loss at the conjugate solution
## for supplementary figure showing the optimisation progress

make_initloss_opt <- function(pdata_ht_conj, priorsample_ht_age, height_elic_summ){
  make_initloss <- function(i, ninit=10, method="exact"){
    agei <- height_elic$age[i]
    pdata_init <- pdata_ht_conj |> filter(age==agei)
    pdata_init_vec <- c(ybar=pdata_init$ybar, logse=log(pdata_init$se))
    sample_prior <- priorsample_ht_age |> filter(age==agei) |> pull(.value)
    elicited <- height_elic_summ |>  filter(age==agei)
    hfn <- function(pdata, ...) height_model_fn(pdata, agei, ...)
    initloss <- numeric(ninit)
    for (i in 1:ninit){
      initloss[i] <- priordata::normal_objective(pdata_init_vec, 
                                                 sample_prior=sample_prior,
                                                 elicited=elicited,
                                                 mixprior=NULL, model_fn=hfn,
                                                 refresh = 0)
      cat(sprintf("done %s/%s inits\n", i, ninit))
    }
    data.frame(age=agei, initloss=initloss)
  }
  initloss_opt <- vector(5, mode="list")
  set.seed(1)
  for (i in 1:5){
    initloss_opt[[i]] <- make_initloss(i, ninit=10, method="exact")
    cat(sprintf("done %s/5 ages\n", i))
  }
  initloss_opt <- do.call("rbind", initloss_opt)
  initloss_opt
}

## Loss surface over (ybar, log se) for each age, for the inset contour
## plots in plot_elic_height().  The grid is centred on the optimised
## solution, and wide enough to include the conjugate solution, with a
## minimum width so the minimum is visible in each direction.

make_loss_contours <- function(pdata_ht_conj, pdata_ht_opt, priorsample_ht_age,
                               height_elic_summ, ngrid=61,
                               min_hw_ybar=0.3, min_hw_logse=0.15){
  res <- vector(nrow(height_elic), mode="list")
  for (i in seq_along(height_elic$age)){
    agei <- height_elic$age[i]
    conj <- pdata_ht_conj |> filter(age==agei)
    opt <- pdata_ht_opt |> filter(age==agei)
    sample_prior <- priorsample_ht_age |> filter(age==agei) |> pull(.value)
    elicited <- height_elic_summ |>  filter(age==agei)

    hw_ybar <- max(1.5*abs(conj$ybar - opt$ybar), min_hw_ybar)
    hw_logse <- max(1.5*abs(log(conj$se) - log(opt$se)), min_hw_logse)
    xvals <- opt$ybar + hw_ybar*seq(-1, 1, length.out=ngrid)
    yvals <- log(opt$se) + hw_logse*seq(-1, 1, length.out=ngrid)
    grid <- expand.grid(ybar=xvals, logse=yvals)
    grid$loss <- mapply(function(yb, lse){
      loss_cdf_normal(sample_prior, list(ybar=yb, se=exp(lse)), elicited,
                      mcse="none")
    }, grid$ybar, grid$logse)
    res[[i]] <- cbind(age=agei, grid)
  }
  do.call("rbind", res)
}

## Inset ggplot of the loss contours for one age

plot_loss_inset <- function(contours, conj, opt){
  ## Contour levels spaced on the log scale, so that contours are
  ## visible close to the minimum as well as further away
  lrange <- log(range(contours$loss))
  brks <- exp(seq(lrange[1], lrange[2], length.out=12))[-1]
  pts <- data.frame(ybar = c(conj$ybar, opt$ybar),
                    logse = log(c(conj$se, opt$se)),
                    model = c("Conjugate","Optimised"))
  ggplot(contours, aes(x=ybar, y=logse)) +
    geom_contour(aes(z=loss), breaks=brks, col="gray50", linewidth=0.25) +
    geom_point(data=pts, aes(col=model), size=2) +
    scale_colour_manual(breaks=c("Conjugate","Optimised"),
                        values=c("black","blue"), guide="none") +
    scale_x_continuous(breaks=scales::breaks_extended(n=3), expand=c(0,0)) +
    scale_y_continuous(breaks=scales::breaks_extended(n=3), expand=c(0,0)) +
    labs(x=expression(bar(y)), y="log(se)") +
    theme_bw(base_size=3) +
    theme(axis.title = element_text(size=5),
          axis.title.x = element_text(margin=margin(t=1)),
          axis.title.y = element_text(margin=margin(r=1)),
          axis.text = element_text(size=4),
          axis.ticks.length = unit(1, "pt"),
          panel.grid = element_blank(),
          plot.margin = margin(1, 1, 1, 1),
          plot.background = element_rect(fill="white", colour=NA))
}

plot_bayesopt_contours <- function(pdata_ht_conj, mbores){
  make_contourpoints_df <- function(res){
    optpath_df <- as.data.frame(res$opt.path) 
    contourpoints_df <- optpath_df |>  
      filter(prop.type %in% c("initdesign","infill_aei")) |>
      select(x=ybar, y=logse, z=y, prop.type)
  }
  contourpoints_list <- lapply(mbores, make_contourpoints_df) |>
    setNames(paste("Age", height_elic$age))

  contourpoints_df <- contourpoints_list |>
    purrr::list_rbind(names_to = "age") |>
    mutate(age = factor(age, levels = unique(age)))

  make_interp_df <- function(c_df){
    interp <- do.call(akima::interp, c_df |> select(x,y,z))
    interp_df <- data.frame(x=rep(interp$x, length(interp$y)), 
                            y=rep(interp$y, each=length(interp$x)), 
                            z=as.numeric(interp$z))
    interp_df
  }
  interp_df <- lapply(contourpoints_list, make_interp_df) |>
    purrr::list_rbind(names_to = "age") |>
    mutate(age = factor(age, levels = unique(age)))

  conj_df <- pdata_ht_conj |> 
    select(x=ybar, y=se, age) |> 
    mutate(y=log(y), 
           age=paste("Age",age), 
           age=factor(age,levels=unique(age))) |>
    mutate(model="Conjugate solution")

  sol_df <- lapply(mbores, function(x){
    as.data.frame(x$x) |> rename(x=ybar, y=logse)
  }) |> 
    setNames(paste("Age", height_elic$age)) |>
    purrr::list_rbind(names_to="age")  |>
    mutate(age = factor(age, levels = unique(age)),
           model = "Bayesian optimisation solution") |>
    full_join(conj_df, by = join_by(age, x, y, model))

  ggplot(contourpoints_df, aes(x=x,y=y)) + 
    facet_wrap(~age, nrow=2, ncol=3, scales="free") +
    theme_bw() + 
    geom_point(col="gray") + 
    geom_contour(data=interp_df, aes(x=x,y=y,z=z), col="gray") + 
    geom_point(data=sol_df, aes(col=model), size=3, alpha=0.5) +
    scale_color_manual(breaks=c("Conjugate solution","Bayesian optimisation solution"),
                       values=c("blue","black")) +
    theme(legend.position = "inside",
          legend.position.inside = c(1, 0),
          legend.justification = c(1, 0), 
          legend.title = element_blank()) +
    xlab(expression(bar(y) ~ ": Mean height(cm)")) +
    ylab("Log standard error")
}

plot_bayesopt_path <- function(pdata_ht_conj, mbores, initloss_opt){
  make_yspace <- function(mboresi){
    as.data.frame(mboresi$opt.path) |> 
      filter(prop.type %in% c("infill_aei","final_eval")) |> 
      select(dob, y, prop.type) 
  }
  initloss_df <- data.frame(dob=0, y=initloss_opt$initloss, prop.type="init",
                            age = paste("Age",initloss_opt$age))
  models <- c("Conjugate estimate","Proposed points","Solution")
  yspace_df <- lapply(mbores, make_yspace) |>
    purrr::list_rbind(names_to = "age") |>
    mutate(age = paste("Age", height_elic$age[age])) |>
    full_join(initloss_df,
              by = join_by(age, dob, y, prop.type)) |>
    mutate(age = factor(age, levels = unique(age))) |>
    mutate(prop.type = factor(prop.type, 
                              labels = c("Solution",
                                         "Proposed points",
                                         "Conjugate estimate")),
           prop.type = factor(prop.type, levels = models))

  ggplot(yspace_df, aes(x=dob, y=y, col=prop.type)) + 
    facet_wrap(~age, nrow=2, ncol=3, scales="free") +
    geom_point() +
    scale_color_manual(breaks = models, 
                       values = c("blue","gray","black")) +
    theme(legend.position = "inside",
          legend.position.inside = c(1, 0),
          legend.justification = c(1, 0), 
          legend.title = element_blank()) +
    xlab("Iteration number") + 
    ylab("Loss (mean absolute difference between probabilities)")

}
