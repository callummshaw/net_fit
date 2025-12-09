library(dplyr)
library(readr)
library(readxl)
library(site)
library(malariasimulation)

#Reading in and processing data!

#Benin net parameters

PYR_BEN_path <- "sample_pyr_benin.csv"
PPF_BEN_path <- "sample_ppf_benin.csv"

#Tanzania net parameters

PYR_TAN_path <- "sample_pyr_tanzania.csv"
PPF_TAN_path <- "sample_ppf_tanzania.csv"

ppf_b_data <- read_csv(PPF_BEN_path)
saveRDS(ppf_b_data,"ppf_Benin.rds")

ppf_t_data <- read_csv(PPF_TAN_path)
saveRDS(ppf_t_data,"ppf_Tanzania.rds")


pyr_b_data <- read_csv(PYR_BEN_path)
saveRDS(pyr_b_data,"pyr_Benin.rds")

pyr_t_data <- read_csv(PYR_TAN_path)
saveRDS(pyr_t_data,"pyr_Tanzania.rds")


#RCT prevalence and net usage data (for all nets...)
RCT_path <- "data_RCT.xlsx"

#Retention decay data will need to be udpated by for all the net types you want 
RET_path <- "decay_params.rds"

#Lit review biting params
BIT_path <- "PNAS.biting.time.xlsx"

#This function uses the site files to generate the correct seasonality and vector species
prepare_params <- function(country){

  if (country == "Benin"){
    print("Loading Benin!")
    site  <- fetch_site("BEN")

    filter <- data.frame(
      country = "Benin",
      iso3c = "BEN",
      name_1 = "Zou",
      urban_rural = "rural"
    )
  } else{
    print("Loading Tanzania!")
    site <-fetch_site("TZA")

    filter <- data.frame(
      country = "Tanzania",
      iso3c = "TZA",
      name_1 = "Mwanza",
      urban_rural = "rural"
    )
    
  }
  s_site <- subset_site(
    site = site,
    site_filter = filter
  )
 
  #now building parameters!
  params <- get_parameters()
  params <- params |>
    site:::add_seasonality(seasonality = s_site$seasonality$seasonality_parameters)|>
    site:::add_vectors(vectors = s_site$vectors$vector_species)
 
  saveRDS(params, paste0(country,"_base_params.rds"))

}

prepare_params("Benin")
prepare_params("Tanzania")



df <- read_excel(RCT_path, sheet = "df") 

df <- df %>% 
  mutate(Bed_net_use_both = Bed_net_use_both/100,
         Bed_net_use_RCT = Bed_net_use_RCT/100,
         Malaria_prevalence = Malaria_prevalence/100,
         Malaria_prevalence_l = Malaria_prevalence - 1.96*sqrt(Malaria_prevalence * (1 - Malaria_prevalence) / Malaria_prev_n_tested),
         Malaria_prevalence_u = Malaria_prevalence + 1.96*sqrt(Malaria_prevalence * (1 - Malaria_prevalence) / Malaria_prev_n_tested))

saveRDS(df,"df.rds")


df_species <- read_excel(RCT_path, sheet = "site_params")

df_species_in <- df_species %>% rowwise() %>% mutate(
  total_n_species = n_gambiae + n_g_or_c + n_coluzzi + n_funestus,
  prop_gambiae = (n_gambiae + n_g_or_c/2) / total_n_species,
  prop_coluzzi = (n_coluzzi + n_g_or_c/2) / total_n_species,
  prop_funestus = n_funestus / total_n_species,
  bioassay_mortality = weighted.mean(x = c(bioassay_gambiae_mortality_y1, bioassay_gambiae_mortality_y2),
                                     w = c(bioassay_gambiae_n_tested_y1, bioassay_gambiae_n_tested_y2), 
                                     na.rm = TRUE)/100
)

saveRDS(df_species_in,"df_species_in.rds")

bite_params <- read_excel(BIT_path, sheet = "All data for GLMMs")

# calculating the median parameter values by country
bite_params_df <- bite_params %>% 
  group_by(Country_clean, species) %>% 
  summarise(phi_indoor = median(Indoor_phi_mnHuman), phi_bed = median(Inbed_phi_mnHuman)) %>% 
  mutate(country = ifelse(Country_clean == "BK", "Burkina_Faso", Country_clean))

saveRDS(bite_params_df,"bite_params_df.rds")

