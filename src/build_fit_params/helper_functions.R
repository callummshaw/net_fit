build_multi_net <- function(time, nv, net_data, rets, total_coverage, coverage_by_net){

  nt <- length(time)
  nn <- length(net_data)

  dn0 <- array(0, dim = c(nt, nv, nn))
  rn <- array(0, dim = c(nt, nv, nn))
  rnm <- array(0, dim = c(nt, nv, nn))
  
  gammad <- array(0, dim = c(nt, nn))

  #gammar <- array(0, dim = c(nt, nn))
  for (i in 1:nn){

    s_net <- net_data[[i]]

    rnm[,,i] = 0.24

    rn[,,i] = s_net$RP0_med
    
    dn0[,,i] = s_net$DP0_med

    gammad[,i] = s_net$Gam_med / log(2) * 365
  
  }

  list(times = time, cov = total_coverage, cov_n = coverage_by_net, 
    ret = rets, dn0 = dn0, rn = rn, rnm = rnm, gammad = gammad)

}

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


build_based <- function(
  params,
  Drugs, 
  Species
) {
  if (Drugs){

    if (country == "Benin"){
      AL_cov <- c(0.16)
      SP_AQ_cov <- c(0.27)
    } else{
      AL_cov <- c(0.50)
      SP_AQ_cov <- c(0.06)
    }

    params <- set_drugs(params, list(AL_params, SP_AQ_params))

    params <- set_clinical_treatment(params, 
                                          drug=1,
                                          time=c(1),
                                          coverage=AL_cov) 
    params <- set_clinical_treatment(params, 
                                          drug=2,
                                          time=c(1),
                                          coverage=SP_AQ_cov)

  }

  if (Species){
    #Now setting the vector params
    gam_params <- malariasimulation::gamb_params 
    coluzzi_params <- malariasimulation::gamb_params
    fun_params <- malariasimulation::fun_params

    gam_params['species'] <- "gambiae"
    coluzzi_params['species'] <- "coluzzi"
    fun_params['species'] <- "funestus"

    bite_params_country <- bite_params_df %>% filter(Country_clean == country)

    bite_fun <- bite_params_country %>% filter(species == "An_funestus")
    bite_gam <- bite_params_country %>% filter(species == "An_gambiae_sl")

    gam_params[["phi_bednets"]] <- bite_gam$phi_bed[[1]]
    gam_params[["phi_indoors"]] <- bite_gam$phi_indoor[[1]]
      
    # assuming the coluzzi has the same parameters as gambiae
    coluzzi_params[["phi_bednets"]] <- bite_gam$phi_bed[[1]]
    coluzzi_params[["phi_indoors"]] <- bite_gam$phi_indoor[[1]]

    fun_params[["phi_bednets"]] <- bite_fun$phi_bed[[1]]
    fun_params[["phi_indoors"]] <- bite_fun$phi_indoor[[1]]

    df_species <- df_species_in %>% filter( Net == net, Country == country)

    params <- set_species(
      params,
      list(
        gam_params, 
        coluzzi_params,
        fun_params
      ),
      c(
        df_species$prop_gambiae,
        df_species$prop_coluzzi,
        df_species$prop_funestus
      )
    ) 
  }


  #Setting rendering ages--
  params$prevalence_rendering_min_ages <-  c(0, 5,  0, 0.5, 0.5) * 365 ## Prev in 6 months to 14 years measured
  params$prevalence_rendering_max_ages <- c(5,15,100, 14, 10) * 365
        
  params$clinical_incidence_rendering_min_ages <- c(0, 5,  0, 0.5, 0.5) * 365 ## All age clin_inc
  params$clinical_incidence_rendering_max_ages <- c(5,15,100, 14, 10) * 365
        
  params$severe_incidence_rendering_min_ages <- c(0, 5,  0, 0.5, 0.5) * 365
  params$severe_incidence_rendering_max_ages <- c(5,15,100, 14, 10) * 365

  params
}