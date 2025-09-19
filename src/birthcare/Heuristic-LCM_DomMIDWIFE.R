################################################################
#
# Identifying simplifying heuristics and assessing their impact
# in Discrete Choice Experiments: a proof-of-principle
#
# Authors: SM Marceta, NVR Smeele, JD Swait, J Veldwijk
#
# Affiliations: Erasmus School of Health Policy & Management,
#               Erasmus University Rotterdam, Erasmus Choice
#               Modelling Centre
#
# Case study: Birthcare choice experiment
#
# Model: Latent class model with dominance class for information
#        by Midwife
#
# v0.2 (September, 2025)
#
# Created by: Nicholas Smeele (smeele@eshpm.eur.nl)
# Corresponding author: Stella Marceta (marceta@eshpm.eur.nl)
#
################################################################

# Reset R-environment
rm(list = ls())

# Load library
library(apollo)

# Initialise code
apollo_initialise()

# Set core controls
apollo_control = list(
  modelName       = "LC-DOM-MIDWIFE",
  modelDescr      = "LC model with dominance class for information by midwife",
  indivID         = "RESP_ID",
  nCores          = 10,
  seed            = 100,
  outputDirectory = "results/birthcare/LCM-DomMIDWIFE"
)

# Load data
path_data = "data/birthcare/birthcare_data.csv"
database = read.csv(path_data, header=TRUE)

# Initialise model params
## Use estimates from RUM-LCM as starting values for the RUM classes
apollo_beta=c(# Class 1 = RUM
              asc_out_1             = -3.19881,
              b_infocare_full_1     = -0.48862,
              b_infomid_med_1       = 0.01647,
              b_infomid_max_1       = 0.10048,
              b_advice_mixed_1      = -0.17490,
              b_orgcare_fchoice_1   = 0.97810,
              b_orgcare_nochoice_1  = 0.33814,
              b_ttime_1             = -0.21883,

              # Class 2 = RUM
              asc_out_2             = -1.22372,
              b_infocare_full_2     = -0.96451,
              b_infomid_med_2       = 0.37418,
              b_infomid_max_2       = 0.83292,
              b_advice_mixed_2      = -1.03776,
              b_orgcare_fchoice_2   = 1.23519,
              b_orgcare_nochoice_2  = 0.28944,
              b_ttime_2             = -0.88869,

              # Class 3 = RUM
              asc_out_3             = 1.26405,
              b_infocare_full_3     = -2.05383,
              b_infomid_med_3       = 0.29555,
              b_infomid_max_3       = 0.64125,
              b_advice_mixed_3      = 0.51496,
              b_orgcare_fchoice_3   = 1.95178,
              b_orgcare_nochoice_3  = 1.21288,
              b_ttime_3             = -0.04678,

              # Class 4 = RUM
              asc_out_4             = 0.85209,
              b_infocare_full_4     = -2.37221,
              b_infomid_med_4       = 0.24909,
              b_infomid_max_4       = 0.65109,
              b_advice_mixed_4      = -0.96935,
              b_orgcare_fchoice_4   = 1.45598,
              b_orgcare_nochoice_4  = 0.24868,
              b_ttime_4             = -0.59380,

              # Class 5 = dominance for information by midwife
              #asc_out_5 = 0,
              b_infocare_full_5     = 0,
              b_infomid_med_5       = 0,
              b_infomid_max_5       = 0,
              b_advice_mixed_5      = 0,
              b_orgcare_fchoice_5   = 0,
              b_orgcare_nochoice_5  = 0,
              b_ttime_5             = 0,

              # Class membership
              delta_1          = 0,
              delta_2          = 0,
              delta_3          = 0,
              delta_4          = 0,
              delta_5          = 0)

apollo_fixed = c("delta_5", "b_infocare_full_5", "b_advice_mixed_5", "b_orgcare_fchoice_5", "b_orgcare_nochoice_5", "b_ttime_5")

# Define latent class model params
apollo_lcPars=function(apollo_beta, apollo_inputs){
  lcpars = list()

  lcpars[["b_infocare_full"]] = list(b_infocare_full_1, b_infocare_full_2, b_infocare_full_3, b_infocare_full_4, b_infocare_full_5)
  lcpars[["b_infomid_med"]] = list(b_infomid_med_1, b_infomid_med_2, b_infomid_med_3, b_infomid_med_4, b_infomid_med_5)
  lcpars[["b_infomid_max"]] = list(b_infomid_max_1, b_infomid_max_2, b_infomid_max_3, b_infomid_max_4, b_infomid_max_5)
  lcpars[["b_advice_mixed"]] = list(b_advice_mixed_1, b_advice_mixed_2, b_advice_mixed_3, b_advice_mixed_4, b_advice_mixed_5)
  lcpars[["b_orgcare_fchoice"]] = list(b_orgcare_fchoice_1, b_orgcare_fchoice_2, b_orgcare_fchoice_3, b_orgcare_fchoice_4, b_orgcare_fchoice_5)
  lcpars[["b_orgcare_nochoice"]] = list(b_orgcare_nochoice_1, b_orgcare_nochoice_2, b_orgcare_nochoice_3, b_orgcare_nochoice_4, b_orgcare_nochoice_5)
  lcpars[["b_ttime"]] = list(b_ttime_1, b_ttime_2, b_ttime_3, b_ttime_4, b_ttime_5)
  lcpars[["asc_out"]] = list(asc_out_1, asc_out_2, asc_out_3, asc_out_4)

  # Utilities of class allocation model
  V=list()
  V[["class_1"]] = delta_1
  V[["class_2"]] = delta_2
  V[["class_3"]] = delta_3
  V[["class_4"]] = delta_4
  V[["class_5"]] = delta_5

  # Settings for class allocation models
  classAlloc_settings = list(
    classes      = c(class_1=1, class_2=2, class_3=3, class_4=4, class_5=5),
    avail        = 1,
    utilities    = V
  )
  
  lcpars[["pi_values"]] = apollo_classAlloc(classAlloc_settings)
  return(lcpars)
}

# Checkpoint for model inputs
apollo_inputs = apollo_validateInputs()

# Define model and likelihood function
apollo_probabilities=function(apollo_beta, apollo_inputs, functionality="estimate"){
    
  # Attach inputs and detach after function exit
  apollo_attach(apollo_beta, apollo_inputs)
  on.exit(apollo_detach(apollo_beta, apollo_inputs))

  # Create list of probabilities P
  P = list()

  # Define settings for MNL model component that are generic across classes
  mnl_settings = list(
    alternatives  = c(A1=1, A2=2, A3=3), 
    avail         = list(A1=1, A2=1, A3=1), 
    choiceVar     = choice
  )

  # Penalty for the opt-out in the dominance decision rule
  penalty = -15

  for(s in 1:5){
    V=list()
    if(s==5){
      # Utility functions for class 5 (dominance for Midwife information)
      V[["A1"]]  = b_infocare_full[[s]] * epd1 + b_infomid_med[[s]] * infomed1 + b_infomid_max[[s]] * infomax1 +
                  b_advice_mixed[[s]] * soc1 + b_orgcare_fchoice[[s]] * igoecht1 + b_orgcare_nochoice[[s]] * igovrij1 +
                  b_ttime[[s]] * cost1

      V[["A2"]]  = b_infocare_full[[s]] * epd2 + b_infomid_med[[s]] * infomed2 + b_infomid_max[[s]] * infomax2 +
                  b_advice_mixed[[s]] * soc2 + b_orgcare_fchoice[[s]] * igoecht2 + b_orgcare_nochoice[[s]] * igovrij2 +
                  b_ttime[[s]] * cost2

      V[["A3"]] = penalty

    } else {
      # Utility functions for RUM classes
      V[["A1"]]  = b_infocare_full[[s]] * epd1 + b_infomid_med[[s]] * infomed1 + b_infomid_max[[s]] * infomax1 +
                  b_advice_mixed[[s]] * soc1 + b_orgcare_fchoice[[s]] * igoecht1 + b_orgcare_nochoice[[s]] * igovrij1 +
                  b_ttime[[s]] * cost1

      V[["A2"]]  = b_infocare_full[[s]] * epd2 + b_infomid_med[[s]] * infomed2 + b_infomid_max[[s]] * infomax2 +
                  b_advice_mixed[[s]] * soc2 + b_orgcare_fchoice[[s]] * igoecht2 + b_orgcare_nochoice[[s]] * igovrij2 +
                  b_ttime[[s]] * cost2

      V[["A3"]] = asc_out[[s]]
    }

    mnl_settings$utilities = V
    mnl_settings$componentName = paste0("Class_",s)

    # Compute within-class choice probabilities using MNL model
    P[[paste0("Class_",s)]] = apollo_mnl(mnl_settings, functionality)
    
    # Take product across observation for same individual
    P[[paste0("Class_",s)]] = apollo_panelProd(P[[paste0("Class_",s)]], apollo_inputs ,functionality)
  }

  # Compute latent class model probabilities
  lc_settings   = list(inClassProb = P, classProb=pi_values)
  P[["model"]] = apollo_lc(lc_settings, apollo_inputs, functionality)

  # Prepare and return outputs of function
  P = apollo_prepareProb(P, apollo_inputs, functionality)
  return(P)
}

# Searching for starting value
apollo_beta = apollo_searchStart(apollo_beta,
                                  apollo_fixed,
                                  apollo_probabilities,
                                  apollo_inputs,
                                  searchStart_settings=list(nCandidates=100))

# Estimate model
model = apollo_estimate(apollo_beta, apollo_fixed, apollo_probabilities, apollo_inputs)

# Output model results
modelOutput_setting=list(printPVal=2)
apollo_modelOutput(model, modelOutput_setting)

# Save model results
apollo_saveOutput(model, modelOutput_setting)