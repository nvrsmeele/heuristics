#########################################################################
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
# Case study: Antibiotic choice experiment
#
# Model: Latent class model with all RUM classes (original results)
#
# v0.2 (September, 2025)
#
# Created by: Nicholas Smeele (smeele@eshpm.eur.nl)
# Corresponding author: Stella Marceta (marceta@eshpm.eur.nl)
#
#########################################################################

# Reset R-environment
rm(list = ls())

# Load library
library(apollo)

# Initialise code
apollo_initialise()

# Set core controls
apollo_control = list(
  modelName       = "LC-RUM",
  modelDescr      = "LC model with all RUM classes",
  indivID         = "RespNum",
  nCores          = 10,
  seed            = 100,
  outputDirectory = "results/antibiotic/RUM-LCM"
)

# Load data
path_data = "data/antibiotic/antibiotic_data.csv"
database = read.csv(path_data, header=TRUE)

# Initialise model params
apollo_beta=c(# Class 1 = RUM
              b_ARmed_1      = 0,
              b_ARhigh_1     = 0,
              b_Durmed_1     = 0,
              b_Durhigh_1    = 0,
              b_SElow_1      = 0,
              b_SEmid_1      = 0,
              b_SEhigh_1     = 0,
              b_fail_1       = 0,
              b_cost_1       = 0,

              # Class 2 = RUM
              b_ARmed_2      = 0,
              b_ARhigh_2     = 0,
              b_Durmed_2     = 0,
              b_Durhigh_2    = 0,
              b_SElow_2      = 0,
              b_SEmid_2      = 0,
              b_SEhigh_2     = 0,
              b_fail_2       = 0,
              b_cost_2       = 0,

              # Class 3 = RUM
              b_ARmed_3      = 0,
              b_ARhigh_3     = 0,
              b_Durmed_3     = 0,
              b_Durhigh_3    = 0,
              b_SElow_3      = 0,
              b_SEmid_3      = 0,
              b_SEhigh_3     = 0,
              b_fail_3       = 0,
              b_cost_3       = 0,

              # Class membership
              delta_1          = 0,
              delta_2          = 0,
              delta_3          = 0)

apollo_fixed = c("delta_3")

# Define latent class model params
apollo_lcPars=function(apollo_beta, apollo_inputs){
  lcpars = list()

  lcpars[["b_ARmed"]] = list(b_ARmed_1, b_ARmed_2, b_ARmed_3)
  lcpars[["b_ARhigh"]] = list(b_ARhigh_1, b_ARhigh_2, b_ARhigh_3)
  lcpars[["b_Durmed"]] = list(b_Durmed_1, b_Durmed_2, b_Durmed_3)
  lcpars[["b_Durhigh"]] = list(b_Durhigh_1, b_Durhigh_2, b_Durhigh_3)
  lcpars[["b_SElow"]] = list(b_SElow_1, b_SElow_2, b_SElow_3)
  lcpars[["b_SEmid"]] = list(b_SEmid_1, b_SEmid_2, b_SEmid_3)
  lcpars[["b_SEhigh"]] = list(b_SEhigh_1, b_SEhigh_2, b_SEhigh_3)
  lcpars[["b_fail"]] = list(b_fail_1, b_fail_2, b_fail_3)
  lcpars[["b_cost"]] = list(b_cost_1, b_cost_2, b_cost_3)

  # Utilities of class allocation model
  V=list()
  V[["class_1"]] = delta_1
  V[["class_2"]] = delta_2
  V[["class_3"]] = delta_3

  # Settings for class allocation models
  classAlloc_settings = list(
    classes      = c(class_1=1, class_2=2, class_3=3),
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
    alternatives  = c(A1=1, A2=2), 
    avail         = list(A1=1, A2=1), 
    choiceVar     = choice
  )

  for(s in 1:3){
    V=list()
    # Utility functions for RUM classes
    V[["A1"]]  = b_ARmed[[s]] * Rmed1 + b_ARhigh[[s]] * Rhigh1 + b_Durmed[[s]] * Dmed1 + b_Durhigh[[s]] * Dhigh1 +
                 b_SElow[[s]] * SElow1 + b_SEmid[[s]] * SEmed1 + b_SEhigh[[s]] * SEhigh1 +
                 b_fail[[s]] * Fail1 + b_cost[[s]] * Costs1

    V[["A2"]]  = b_ARmed[[s]] * Rmed2 + b_ARhigh[[s]] * Rhigh2 + b_Durmed[[s]] * Dmed2 + b_Durhigh[[s]] * Dhigh2 +
                 b_SElow[[s]] * SElow2 + b_SEmid[[s]] * SEmed2 + b_SEhigh[[s]] * SEhigh2 +
                 b_fail[[s]] * Fail2 + b_cost[[s]] * Costs2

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