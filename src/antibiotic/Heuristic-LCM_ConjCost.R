###############################################################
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
# Model: Latent class model with conjunctive class for cost
#
# v0.2 (September, 2025)
#
# Created by: Nicholas Smeele (smeele@eshpm.eur.nl)
# Corresponding author: Stella Marceta (marceta@eshpm.eur.nl)
#
###############################################################

# Reset R-environment
rm(list = ls())

# Load library
library(apollo)

# Initialise code
apollo_initialise()

# Set core controls
apollo_control = list(
  modelName       = "LC-CONJUNCTIVE",
  modelDescr      = "LC model with conjunctive class",
  indivID         = "RespNum",
  nCores          = 10,
  seed            = 100,
  outputDirectory = "results/antibiotic/LCM-ConjCost"
)

# Load data
path_data = "data/antibiotic/antibiotic_data.csv"
database = read.csv(path_data, header=TRUE)

# Conditions for the conjunctive decision rule
database$CostCond1 = ifelse(database$Costs1 == 10, 1, 0)
database$CostCond2 = ifelse(database$Costs2 == 10, 1, 0)

# Initialise model params
## Use estimates from RUM-LCM as starting values for the RUM classes
apollo_beta=c(# Class 1 = RUM
              b_ARmed_1      = -1.701253,
              b_ARhigh_1     = -4.236612,
              b_Durmed_1     = 0.117548,
              b_Durhigh_1    = -0.259222,
              b_SElow_1      = -0.253274,
              b_SEmid_1      = -0.218555,
              b_SEhigh_1     = -0.725426,
              b_fail_1       = -0.597266,
              b_cost_1       = -0.147351,

              # Class 2 = RUM
              b_ARmed_2      = -0.485270,
              b_ARhigh_2     = -0.822049,
              b_Durmed_2     = 0.157637,
              b_Durhigh_2    = -0.387590,
              b_SElow_2      = -0.117981,
              b_SEmid_2      = 0.001965,
              b_SEhigh_2     = -0.217594,
              b_fail_2       = -0.163757,
              b_cost_2       = -0.432339,

              # Class 3 = RUM
              b_ARmed_3      = -0.114355,
              b_ARhigh_3     = -0.520232,
              b_Durmed_3     = 0.047174,
              b_Durhigh_3    = -0.167972,
              b_SElow_3      = -0.330736,
              b_SEmid_3      = -0.769058,
              b_SEhigh_3     = -1.584550,
              b_fail_3       = -0.949030,
              b_cost_3       = -0.052561,

              # Class 4 = conjunctive, reject alternative if costs == 100
              b_ARmed_4      = 0,
              b_ARhigh_4     = 0,
              b_Durmed_4     = 0,
              b_Durhigh_4    = 0,
              b_SElow_4      = 0,
              b_SEmid_4      = 0,
              b_SEhigh_4     = 0,
              b_fail_4       = 0,
              b_cost_4       = 0,

              # Class membership
              delta_1          = 0,
              delta_2          = 0,
              delta_3          = 0,
              delta_4          = 0)

apollo_fixed = c("delta_4")

# Define latent class model params
apollo_lcPars=function(apollo_beta, apollo_inputs){
  lcpars = list()

  lcpars[["b_ARmed"]] = list(b_ARmed_1, b_ARmed_2, b_ARmed_3, b_ARmed_4)
  lcpars[["b_ARhigh"]] = list(b_ARhigh_1, b_ARhigh_2, b_ARhigh_3, b_ARhigh_4)
  lcpars[["b_Durmed"]] = list(b_Durmed_1, b_Durmed_2, b_Durmed_3, b_Durmed_4)
  lcpars[["b_Durhigh"]] = list(b_Durhigh_1, b_Durhigh_2, b_Durhigh_3, b_Durhigh_4)
  lcpars[["b_SElow"]] = list(b_SElow_1, b_SElow_2, b_SElow_3, b_SElow_4)
  lcpars[["b_SEmid"]] = list(b_SEmid_1, b_SEmid_2, b_SEmid_3, b_SEmid_4)
  lcpars[["b_SEhigh"]] = list(b_SEhigh_1, b_SEhigh_2, b_SEhigh_3, b_SEhigh_4)
  lcpars[["b_fail"]] = list(b_fail_1, b_fail_2, b_fail_3, b_fail_4)
  lcpars[["b_cost"]] = list(b_cost_1, b_cost_2, b_cost_3, b_cost_4)

  # Utilities of class allocation model
  V=list()
  V[["class_1"]] = delta_1
  V[["class_2"]] = delta_2
  V[["class_3"]] = delta_3
  V[["class_4"]] = delta_4

  # Settings for class allocation models
  classAlloc_settings = list(
    classes      = c(class_1=1, class_2=2, class_3=3, class_4=4),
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

  # Penalty for the conjunctive decision rule
  penalty = -15

  for(s in 1:4){
    V=list()
    if(s==4){
      # Utility functions for class 4 (conjunctive decision rule)
      V[["A1"]]  = ifelse(CostCond1==1, penalty,
                          b_ARmed[[s]] * Rmed1 + b_ARhigh[[s]] * Rhigh1 + b_Durmed[[s]] * Dmed1 + b_Durhigh[[s]] * Dhigh1 +
                          b_SElow[[s]] * SElow1 + b_SEmid[[s]] * SEmed1 + b_SEhigh[[s]] * SEhigh1 +
                          b_fail[[s]] * Fail1 + b_cost[[s]] * Costs1)

      V[["A2"]]  = ifelse(CostCond2==1, penalty,
                          b_ARmed[[s]] * Rmed2 + b_ARhigh[[s]] * Rhigh2 + b_Durmed[[s]] * Dmed2 + b_Durhigh[[s]] * Dhigh2 +
                          b_SElow[[s]] * SElow2 + b_SEmid[[s]] * SEmed2 + b_SEhigh[[s]] * SEhigh2 +
                          b_fail[[s]] * Fail2 + b_cost[[s]] * Costs2)
    } else {
      # Utility functions for RUM classes
      V[["A1"]]  = b_ARmed[[s]] * Rmed1 + b_ARhigh[[s]] * Rhigh1 + b_Durmed[[s]] * Dmed1 + b_Durhigh[[s]] * Dhigh1 +
                   b_SElow[[s]] * SElow1 + b_SEmid[[s]] * SEmed1 + b_SEhigh[[s]] * SEhigh1 +
                   b_fail[[s]] * Fail1 + b_cost[[s]] * Costs1

      V[["A2"]]  = b_ARmed[[s]] * Rmed2 + b_ARhigh[[s]] * Rhigh2 + b_Durmed[[s]] * Dmed2 + b_Durhigh[[s]] * Dhigh2 +
                   b_SElow[[s]] * SElow2 + b_SEmid[[s]] * SEmed2 + b_SEhigh[[s]] * SEhigh2 +
                   b_fail[[s]] * Fail2 + b_cost[[s]] * Costs2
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