library(dplyr)
library(readr)
library(glue)

source("helper_functions.R")

model_path <- "Z:/PPF_Fit/malariasimulation" #path to my malariasim fork... must be local repo

orderly2::orderly_parameters(country = 'Benin', arm = 'pyr', fit = "eir", burnin = 20, n_pop = 5000)

#Reading in data!
orderly2::orderly_dependency(
  "clean_data", 
  "latest()", 
  c(
    "country_base_params.rds" = paste0(country, "_base_params.rds"),
    "bite_params_df.rds" = "bite_params_df.rds",
    "df_species_in.rds" = "df_species_in.rds",
    "df.rds" = "df.rds",
    "pyr_data.rds" = paste0("pyr_", country, ".rds"),
    "new_net_data.rds" =paste0(arm,"_", country, ".rds"),
    "ret_params.rds" = "decay_params.rds"
  )
)

#reading in data
params <- read_rds("country_base_params.rds")
bite_params_df <- read_rds("bite_params_df.rds")
df_species_in <- read_rds("df_species_in.rds")
df <- read_rds("df.rds")
ret_params <-read_rds("ret_params.rds")

names(ret_params)[names(ret_params) == "country"] <- "Country"
names(ret_params)[names(ret_params) == "net"] <- "Treatment"

#function with dates for each part of CRT....
dates <- give_me_times(country)

#Arm we want! need to convert arm to net tyle 
if (arm == "ppf"){
  net <- "RG"
} else if (arm == "pyr") {
  net <-  "Pyrethroid_only"
}  else if (arm == "cfp"){
  net <- "IG2"            
} else{
  net <- "PBO"
}

Drugs <- TRUE
Species <- TRUE
burnin <- burnin*365



if (fit == "eir"){
  #using the general malarisim not my fork for cali fit..
  detach("package:malariasimulation", unload=TRUE)
  library(malariasimulation)
  
  params <- build_based(params,Drugs, Species)
  
  net_params <- read_rds("pyr_data.rds")
 
  params$timesteps <- burnin + dates$base_survey_time  + 50 

  baseline_data <- df %>% filter( Country == country & Net == net & Time_months == "baseline")
  
  #mean any net use
  coverage_any_net <- df %>% filter( Country == country & Net == net) %>% pull(Bed_net_use_both)
  mean_any_net <-  mean(coverage_any_net,  na.rm=TRUE)

  baseline_prev <- baseline_data$Malaria_prevalence

  baseline_coverage <- min(baseline_data$Bed_net_use_both, mean_any_net)

  rnm <- 0.24

  rn0 <- net_params$RP0_med
  dn0 <- net_params$DP0_med

  gamman <- net_params$Gam_med

  bednetparams <- params
    
  retention <- 10^10

  bednetparams$bednet_timesteps <- c(1, dates$final_int_time + burnin)
  bednetparams$bednet_coverages <- rep(baseline_coverage, length(bednetparams$bednet_timesteps))
  bednetparams$bednets <- TRUE

  n_nets <- length(bednetparams$bednet_coverages)

  bednetparams <- set_bednets(bednetparams,
                                  
                                  timesteps = bednetparams$bednet_timesteps,
                                  
                                  coverages = bednetparams$bednet_coverages,
                                  
                                  retention = retention, # assumed
                                  
                                  dn0 = matrix(c(dn0, dn0, dn0, rep(dn0, 1 * 3)), nrow =  n_nets, ncol = 3),
                                  rn  = matrix(c(rn0, rn0, rn0, rep(rn0, 1 * 3)), nrow =  n_nets, ncol = 3),
                                  rnm = matrix(c(rnm, rnm, rnm, rep(rnm, 1 * 3)), nrow =  n_nets, ncol = 3),
                                  gamman = rep(gamman/log(2) * 365,  n_nets) # divided by log(2) because gamman is treated as the mean in malariasim
  )
  
  bednetparams$human_population <- n_pop
  
  saveRDS(bednetparams, "params.rds")
  return(1)

} else{
  detach("package:malariasimulation", unload=TRUE)
  #Now building params for full model
  devtools::load_all(model_path)
  
  params <- build_based(params, Drugs, Species)

  #Now we need to get the init eir!
  orderly2::orderly_dependency(
    "fit_eir", 
    "latest(
      parameter:country == this:country && 
      parameter:arm == this:arm
    )", 
    c("eir.rds")
  )

  init_eir <- read_rds("eir.rds")

  new_net_params <- read_rds("new_net_data.rds") #either ppf, cfp, or pbo ...
  pyr_net_params <- read_rds("pyr_data.rds")

  params$timesteps <- burnin + dates$trial_start  + 365*4 

  baseline_data <- df %>% filter( Country == country & Net == net & Time_months == "baseline")

  #mean any net use
  coverage_any_net <- df %>% filter( Country == country & Net == net) %>% pull(Bed_net_use_both)
  trial_coverage <-  mean(coverage_any_net,  na.rm=TRUE)

  species <- read_rds("df_species_in.rds") %>% filter(Net == net, Country == country)

  bednet_timesteps <- c(1, dates$final_int_time + burnin, dates$trial_start + burnin)
  
  baseline_coverage <- min(baseline_data$Bed_net_use_both, trial_coverage)
  
  nt <- length(bednet_timesteps)

  total_coverage <- c(baseline_coverage, baseline_coverage, trial_coverage) 

  #Here we are storing the net params..
  #new nets
  new <- list(
    DP0 = new_net_params$DP0_med[[1]],
    RP0 = new_net_params$RP0_med[[1]], 
    Gam = new_net_params$Gam_med[[1]] 
  )

  #now the default pyr net
  pyr <- list(
    DP0 = pyr_net_params$DP0_med[[1]],
    RP0 = pyr_net_params$RP0_med[[1]], 
    Gam = pyr_net_params$Gam_med[[1]]
  )


  #now we need to work out the retentions... these are median half lives in years...
  Ret_pyr <- ret_params %>% filter(Country == country, Treatment == "pyr") %>% pull(median_t_half)
  Ret_new <-  ret_params %>% filter(Country == country, Treatment == arm) %>% pull(median_t_half)

  
  if (arm == "pyr"){ 
      net_data <- list(pyr,pyr) 
      nn <- length(net_data)
    
      coverage_by_net <- array(0, dim = c(nt, nn))
      coverage_by_net[1,2] <- 1
      coverage_by_net[2,2] <- 1
      coverage_by_net[3,1] <- 1
      rets <- c(Ret_pyr*365, 10^10)
      
  }else { #new net... the first colunm is replacement pyr nets, the second is trial new nets and third is baseline pyr nets
    net_data <- list(pyr,new, pyr) 
    nn <- length(net_data)
    coverage_by_net <- array(0, dim = c(nt, nn))
    coverage_by_net[1,3] <- 1
    coverage_by_net[2,3] <- 1
    coverage_by_net[3,2] <- 1

    rets <- c(Ret_pyr*365,  Ret_new*365, 10^10)
  }

  #Now coverage by net 
  nv <- 3 #number of vectors

  dn0 <- array(0, dim = c(nt, nv, nn))
  rn <- array(0, dim = c(nt, nv, nn))
  rnm <- array(0, dim = c(nt, nv, nn))
  
  gammad <- array(0, dim = c(nt, nn))

  #now running over number of nets

  for (i in 1:nn){
    s_net <- net_data[[i]]

    rnm[,,i] = 0.24

    rn[,,i] = s_net$RP0[[1]]
    
    dn0[,,i] = s_net$DP0[[1]]

    gammad[,i] = s_net$Gam[[1]] / log(2) * 365
  
  }

  multi_net_params <- list(times = bednet_timesteps, cov = total_coverage, cov_n = coverage_by_net, 
    ret = rets, dn0 = dn0, rn = rn, rnm = rnm, gammad = gammad)

  bednetparams <- params

  bednetparams <- set_bednets(
    bednetparams,
    timesteps = multi_net_params$times,
    coverages = multi_net_params$cov, 
    coverage_by_type = multi_net_params$cov_n,
    retention = multi_net_params$ret, 
    dn0 = multi_net_params$dn0, 
    rn = multi_net_params$rn, 
    rnm = multi_net_params$rnm, 
    gamman =  multi_net_params$gammad, 
    replace = 1 #if 1 then people replace net otherwise will have no net after retention period
  )
  
  bednetparams$human_population <- n_pop

  bednetparams <- bednetparams  |>
    set_equilibrium(init_EIR = init_eir)

  saveRDS(bednetparams, "sim_params.rds")

}


