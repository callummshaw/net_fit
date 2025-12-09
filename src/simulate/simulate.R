library(readr)
library(dplyr)
library(glue)

model_path <- "Z:/PPF_Fit/malariasimulation" #path to my malariasim fork... must be local repo
detach("package:malariasimulation", unload=TRUE)

#Now building params for full model
devtools::load_all(model_path)


orderly2::orderly_parameters(country = 'Benin', arm = 'pyr')

orderly2::orderly_dependency(
  "build_fit_params", 
  "latest(
    parameter:country == 'Benin' && 
    parameter:arm == 'ppf' && 
    parameter:fit == 'None'
  )", 
  c("sim_params.rds")
)

params <- read_rds("sim_params.rds")

#Need to do this so same people always get bednets
correlationsK <- get_correlation_parameters(params)
correlationsK$inter_round_rho('bednets', 1)

output <- run_simulation(timesteps = params$timesteps, parameters = params, correlations = correlationsK)

saveRDS(output, glue("sample_{country}_{arm}_output.rds"))

