library(targets)
library(tarchetypes)

tar_make()

tar_make(fig_elic_height)

tar_load_globals() # functions and constants 

tar_load(cdfs)
cdfs$resopt$lossdf

tar_make(names=!mand_opt)


tar_load(c(pdata_ht_conj, priorsample_ht_age, height_elic_summ))
tar_load(pdata_ht_conj)

tar_network()
tar_visnetwork()

# Temporarily ignore a particular target in development 
# tar_make(names=!mbores)

# For interactive / debug use 

tar_load(height_elic_summ)
height_elic_summ
height_elic

cdf <- post_cdf_binomial(priorsample_surv, priordata_res$opt,
                        elic_surv_summ$quantiles, mcse = "boot", diag=TRUE)
cdf

make_cdf_elicx(priorsample_surv, priordata_res, elic_surv_summ)
