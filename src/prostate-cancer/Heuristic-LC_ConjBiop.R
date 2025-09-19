###################################################################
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
# Case study: Prostate cancer choice experiment
#
# Model: Latent class model with conjunctive class for risk of
#        unnecessary biopsy
#
# v0.2 (September, 2025)
#
# Created by: Nicholas Smeele (smeele@eshpm.eur.nl)
# Corresponding author: Stella Marceta (marceta@eshpm.eur.nl)
#
###################################################################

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
  indivID         = "ID",
  nCores          = 10,
  seed            = 100,
  outputDirectory = "results/prostate-cancer/LCM-ConjBiop"
)

# Load data
path_data = "data/prostate-cancer/prostatecancer_data.csv"
database = read.csv(path_data, header=TRUE)

# Conditions for the conjunctive decision rule
database$CondBIOPSY1 = ifelse(database$BIOPSY1 > 6, 1, 0)
database$CondBIOPSY2 = ifelse(database$BIOPSY2 > 6, 1, 0)

# Initialise model params
## Use estimates from RUM-LCM as starting values for the RUM classes
apollo_beta=c(# Class 1 = RUM
              asc_optout_1          = 0.757791,
              b_death_1             = 0.745647,
              b_freq2_1             = 0.253768,
              b_freq3_1             = 0.093688,
              b_freq4_1             = 0.160765,
              b_biopsy_1            = -0.051912,
              b_treat_1             = -0.157141,
              b_cost_1              = -1.277044,

              gamma_death_cost_1    = -0.026711,
              gamma_biop_cost_1     = 0.036696,
              gamma_treat_cost_1    = 0.031704,
              gamma_death_biop_1    = -0.025569,
              delta_cost_1          = 0.135175,
              delta_death_1         = -0.057288,

              # Class 2 = RUM
              asc_optout_2          = -4.176642,
              b_death_2             = 0.630097,
              b_freq2_2             = 0.136168,
              b_freq3_2             = -0.020916,
              b_freq4_2             = -0.261099,
              b_biopsy_2            = -0.153757,
              b_treat_2             = -0.062985,
              b_cost_2              = -0.297432,

              gamma_death_cost_2    = 0.062240,
              gamma_biop_cost_2     = 0.068287,
              gamma_treat_cost_2    = -5.459e-05,
              gamma_death_biop_2    = 0.003930,
              delta_cost_2          = -0.140349,
              delta_death_2         = -0.052162,

              # Class 3 = Conjunctive
              asc_optout_3          = 0,
              b_death_3             = 0,
              b_freq2_3             = 0,
              b_freq3_3             = 0,
              b_freq4_3             = 0,
              b_biopsy_3            = 0,
              b_treat_3             = 0,
              b_cost_3              = 0,

              gamma_death_cost_3    = 0,
              gamma_biop_cost_3     = 0,
              gamma_treat_cost_3    = 0,
              gamma_death_biop_3    = 0,
              delta_cost_3          = 0,
              delta_death_3         = 0,

              # Class membership
              delta_1          = 0,
              delta_2          = 0,
              delta_3          = 0)

apollo_fixed = c("delta_3")

# Define latent class model params
apollo_lcPars=function(apollo_beta, apollo_inputs){
  lcpars = list()

  lcpars[["b_death"]] = list(b_death_1, b_death_2, b_death_3)
  lcpars[["b_freq2"]] = list(b_freq2_1, b_freq2_2, b_freq2_3)
  lcpars[["b_freq3"]] = list(b_freq3_1, b_freq3_2, b_freq3_3)
  lcpars[["b_freq4"]] = list(b_freq4_1, b_freq4_2, b_freq4_3)
  lcpars[["b_biopsy"]] = list(b_biopsy_1, b_biopsy_2, b_biopsy_3)
  lcpars[["b_treat"]] = list(b_treat_1, b_treat_2, b_treat_3)
  lcpars[["b_cost"]] = list(b_cost_1, b_cost_2, b_cost_3)
  lcpars[["asc_optout"]] = list(asc_optout_1, asc_optout_2, asc_optout_3)

  lcpars[["gamma_death_cost"]] = list(gamma_death_cost_1, gamma_death_cost_2, gamma_death_cost_3)
  lcpars[["gamma_biop_cost"]] = list(gamma_biop_cost_1, gamma_biop_cost_2, gamma_biop_cost_3)
  lcpars[["gamma_treat_cost"]] = list(gamma_treat_cost_1, gamma_treat_cost_2, gamma_treat_cost_3)
  lcpars[["gamma_death_biop"]] = list(gamma_death_biop_1, gamma_death_biop_2, gamma_death_biop_3)
  lcpars[["delta_cost"]] = list(delta_cost_1, delta_cost_2, delta_cost_3)
  lcpars[["delta_death"]] = list(delta_death_1, delta_death_2, delta_death_3)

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
    alternatives  = c(A1=1, A2=2, A3=3), 
    avail         = list(A1=1, A2=1, A3=1), 
    choiceVar     = PREF
  )

  # Penalty for the conjunctive decision rule
  penalty = -15

  for(s in 1:3){
    V=list()
    if(s==3){
        # Utility functions for class 3 (conjunctive decision rule)
        V[["A1"]]  = ifelse(CondBIOPSY1==1, penalty,
                            b_death[[s]] * STERF1 + b_freq2[[s]] * FREQ21 + b_freq3[[s]] * FREQ31 + b_freq4[[s]] * FREQ41 +
                            b_biopsy[[s]] * BIOPSY1 + b_treat[[s]] * TREAT1 + b_cost[[s]] * COSTS1+
                            gamma_death_cost[[s]] * STERF1 * COSTS1 + gamma_biop_cost[[s]] * BIOPSY1 * COSTS1 +
                            gamma_treat_cost[[s]] * TREAT1 * COSTS1 + gamma_death_biop[[s]] * STERF1 * BIOPSY1 +
                            delta_cost[[s]] * COSTS1^2 + delta_death[[s]] * STERF1^2)
        
        V[["A2"]]  = ifelse(CondBIOPSY2==1, penalty,
                            b_death[[s]] * STERF2 + b_freq2[[s]] * FREQ22 + b_freq3[[s]] * FREQ32 + b_freq4[[s]] * FREQ42 +
                            b_biopsy[[s]] * BIOPSY2 + b_treat[[s]] * TREAT2 + b_cost[[s]] * COSTS2 +
                            gamma_death_cost[[s]] * STERF2 * COSTS2 + gamma_biop_cost[[s]] * BIOPSY2 * COSTS2 +
                            gamma_treat_cost[[s]] * TREAT2 * COSTS2 + gamma_death_biop[[s]] * STERF2 * BIOPSY2 +
                            delta_cost[[s]] * COSTS2^2 + delta_death[[s]] * STERF2^2)

        V[["A3"]]  = asc_optout[[s]]

    } else {
        # Utility functions for RUM classes
        V[["A1"]]  = b_death[[s]] * STERF1 + b_freq2[[s]] * FREQ21 + b_freq3[[s]] * FREQ31 + b_freq4[[s]] * FREQ41 +
                    b_biopsy[[s]] * BIOPSY1 + b_treat[[s]] * TREAT1 + b_cost[[s]] * COSTS1 +
                    gamma_death_cost[[s]] * STERF1 * COSTS1 + gamma_biop_cost[[s]] * BIOPSY1 * COSTS1 +
                    gamma_treat_cost[[s]] * TREAT1 * COSTS1 + gamma_death_biop[[s]] * STERF1 * BIOPSY1 +
                    delta_cost[[s]] * COSTS1^2 + delta_death[[s]] * STERF1^2

        V[["A2"]]  = b_death[[s]] * STERF2 + b_freq2[[s]] * FREQ22 + b_freq3[[s]] * FREQ32 + b_freq4[[s]] * FREQ42 +
                    b_biopsy[[s]] * BIOPSY2 + b_treat[[s]] * TREAT2 + b_cost[[s]] * COSTS2 +
                    gamma_death_cost[[s]] * STERF2 * COSTS2 + gamma_biop_cost[[s]] * BIOPSY2 * COSTS2 +
                    gamma_treat_cost[[s]] * TREAT2 * COSTS2 + gamma_death_biop[[s]] * STERF2 * BIOPSY2 +
                    delta_cost[[s]] * COSTS2^2 + delta_death[[s]] * STERF2^2
        
        V[["A3"]]  = asc_optout[[s]]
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
