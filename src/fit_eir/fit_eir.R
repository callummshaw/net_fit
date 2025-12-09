library(readr)
library(dplyr)
library(ggplot2)
library(malariasimulation)
library(cali)
source("helper_function.R")


orderly2::orderly_parameters(country = 'Benin', arm = 'pyr', burnin = 20)
orderly2::orderly_dependency(
  "clean_data", 
  "latest()", 
  c("df.rds" = "df.rds")
)


orderly2::orderly_dependency(
  "build_fit_params", 
  "latest(
    parameter:country == this:country && 
    parameter:arm == this:arm && 
    parameter:fit == 'eir'
  )", 
  c("params.rds" = "params.rds")
)



#Arm we want!
if (arm == "ppf"){
  net <- "RG"
} else if (arm == "pyr") {
  net <-  "Pyrethroid_only"
}  else if (arm == "cfp"){
  net <- "IG2"            
} else{
  net <- "PBO"
}

dates <- give_me_times(country)
df <- read_rds("df.rds")

baseline_data <- df %>% filter( Country == country & Net == net & Time_months == "baseline")

target <- baseline_data$Malaria_prevalence
params <- read_rds("params.rds")

low_eir <- 50
high_eir <- 250


set.seed(123)

summary_pfpr <- function(output){

  ind = dates$base_survey_time + 20*365
  min_age = baseline_data$Malaria_prev_min_age*365
  max_age = baseline_data$Malaria_prev_max_age*365

  dis <- output[(ind-15):(ind+15),paste0('n_detect_lm_',min_age,'_',max_age)]
  pop <- output[(ind-15):(ind+15),paste0('n_age_',min_age,'_',max_age)]
  prop <- mean(dis/pop) 
  return(prop)
}



out <- calibrate(
  parameters = params,
  target = target,
  summary_function = summary_pfpr,
  eq_prevalence = target,
  eir_limits = c(low_eir, high_eir),
  max_attempts = 25
)

saveRDS(out, "eir.rds")

parameters <- set_equilibrium(params, init_EIR = out)
raw <- run_simulation(parameters$timesteps, parameters = parameters)

baseline_data$time <- dates$base_survey_time
 
min_age = baseline_data$Malaria_prev_min_age*365
max_age = baseline_data$Malaria_prev_max_age*365

dis <- raw[,paste0('n_detect_lm_',min_age,'_',max_age)]
pop <- raw[,paste0('n_age_',min_age,'_',max_age)]

sim_out <- data.frame(time = raw$timestep, pfpr = dis/pop)


 p <- ggplot(data = sim_out) +
  geom_point(data = baseline_data, aes(x = time/365 + 20 + 1980, y = Malaria_prevalence ), col = "dodgerblue", size = 4) + 
  geom_line(aes(x = time/365 + 1980, y = pfpr), col = "deeppink", linewidth = 1) +
  ylim(0, 1) +
  #xlim(2015,2020)+
  xlab("Time") +
  ylab("PfPr")+
  theme_bw()
p
ggsave(filename = "eir_check.png", p)
