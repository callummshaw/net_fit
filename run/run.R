library(tidyr)
library(glue)
library(dplyr)
library(purrr)

##################################################
## Import data
##################################################

#This is where your fitted net parameters and retention parameters go...
orderly2::orderly_run("clean_data")


#Storing all arms in a grid to save time...

grid <- expand_grid(
  Country = c("Benin", "Tanzania"),
  Arm = c("pyr","ppf")
) 

##################################################
## Build eir parameters
##################################################

#This is where we build parameters for eir fitting... need to do each arm of CRT

pmap(grid, function(Country, Arm) {
  orderly2::orderly_run(
    "build_fit_params", 
    list(
      country = Country, 
      arm = Arm, 
      fit = "eir", 
      n_pop = 5000
    )
  )
})

##################################################
## fit eir 
##################################################

pmap(grid, function(Country, Arm) {
  orderly2::orderly_run(
    "fit_eir", 
    list(
      country = Country, 
      arm = Arm
    )
  )
})


##################################################
## Build params for full simulations
##################################################


pmap(grid, function(Country, Arm) {
  orderly2::orderly_run(
    "build_fit_params", 
    list(
      country = Country, 
      arm = Arm,
      fit = "None",
      n_pop = 5000
    )
  )
})


##################################################
## Run full simulations
##################################################

pmap(grid, function(Country, Arm) {
  orderly2::orderly_run(
    "simulate", 
    list(
      country = Country, 
      arm = Arm
    )
  )
})
