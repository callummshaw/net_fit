library(malariasimulation)

give_me_times <- function(country){

  start_date <- as.Date("01/01/2000", format = "%d/%m/%Y")

  # Benin times
  # March 20th 2020 is the assumed intervention time - when nets are rolled out
  # October to November 2019 - baseline time
  mass_dist_dates_T <- c(as.Date("01/01/2015", format = "%d/%m/%Y"))
  mass_dist_times_T <- as.vector(difftime(mass_dist_dates_T, start_date))
    
  intervention_date_T <- as.Date("27/01/2019", format = "%d/%m/%Y") # LLINs were distributed among households between Jan 26 and Jan 28, 2019.
  baseline_start_date_T <- as.Date("15/10/2018", format = "%d/%m/%Y") # we did cross-sectional surveys to collect data on household factors and malaria infection prevalence at baseline (October 2018) 

  int_time_T <- difftime(intervention_date_T, start_date)[[1]]
  baseline_time_T <- difftime(baseline_start_date_T, start_date)[[1]]
    

  mass_dist_dates_B <- c(as.Date("01/01/2017", format = "%d/%m/%Y"))
  mass_dist_times_B <- as.vector(difftime(mass_dist_dates_B, start_date))

  intervention_date_B <- as.Date("20/03/2020", format = "%d/%m/%Y") # between March 19 and 22, 2020,LLINs were distributed
  baseline_start_date_B <- as.Date("01/11/2019", format = "%d/%m/%Y") # baseline cross sectional survey was in October and November 2019 - calculated the mean prevalence on the baseline +/- 15 days

  int_time_B <- difftime(intervention_date_B, start_date)[[1]]
  baseline_time_B <- difftime(baseline_start_date_B, start_date)[[1]]

  if (country == "Benin"){
    return(list(final_int_time = mass_dist_times_B, base_survey_time = baseline_time_B, trial_start = int_time_B))
  } else{
    return(list(final_int_time = mass_dist_times_T, base_survey_time = baseline_time_T, trial_start = int_time_T))
  }

}
