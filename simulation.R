#### This script performs the simulation and saves the output ####

#### load packages and functions ####
library(conflicted)
library(clue)
library(dplyr)
library(EasyMx)
library(ezLVAR)
library(flock)
library(lavaan)
library(MASS)
library(mcclust)
library(OpenMx)
library(purrr)
library(tidyr)
library(truncnorm)
library(RcppAlgos)
library(stringr)

# packages for parallel processing:
library(parabar)
library(parallel)

# load functions
source("do_sim.R")
source("auxiliary_functions.R")

#### define condition grid
cond <- expand.grid(
  replication = 1:100,
  n_obs = c(56, 112),
  n_clusters = c(2, 4),
  n_factors = c(2, 4)
)

# add seeds:
set.seed(123)
cond$seed <- sample(1:(nrow(cond) * 5), size = nrow(cond), replace = FALSE)
# add iteration number:
cond$iteration <- 1:nrow(cond) # (unique) number of each iteration
cond <- cond |> relocate(iteration) # move iteration column to beginning

#### Three-Step Estimation ####
## set up parallel computing
## open cluster
numCores <- parallel::detectCores() - 1
backend <- start_backend(
  numCores,
  cluster_type = "psock",
  backend_type = "async"
)


## load libraries in cluster
parabar::evaluate(backend, {
  library(conflicted)
  library(clue)
  library(dplyr)
  library(EasyMx)
  library(ezLVAR)
  library(flock)
  library(lavaan)
  library(MASS)
  library(mcclust)
  library(OpenMx)
  library(purrr)
  library(tidyr)
  library(truncnorm)
  library(RcppAlgos)
  library(stringr)

  source("do_sim.R")
  source("auxiliary_functions.R")
})

## load objects in cluster
export(backend, "cond")

## prepare error file
error_template <- cond[0, ]
error_template$error_message <- character()
write.table(
  error_template,
  file = "error_sim_threestep.csv",
  sep = ",",
  row.names = FALSE,
  col.names = TRUE
)

## perform simulation
start <- Sys.time()
output <- par_lapply(
  backend,
  1:nrow(cond),
  run_one_sim,
  cond = cond,
  estimation = "threestep",
  outputfile = "output_sim_threestep.csv",
  errorfile = "error_sim_threestep.csv",
  verbose = FALSE
)
end <- Sys.time()

# close cluster:
stop_backend(backend)

#### One-Step Estimation ####
## select only subset of conditions for one-step estimation
cond_onestep <- cond |>
  dplyr::filter(
    (n_clusters == 2 & n_factors == 2 & n_obs == 56) |
      (n_clusters == 4 & n_factors == 4 & n_obs == 112)
  )
## set up parallel computing
## open cluster
numCores <- parallel::detectCores() - 1
backend <- start_backend(
  numCores,
  cluster_type = "psock",
  backend_type = "async"
)


## load libraries in cluster
parabar::evaluate(backend, {
  library(conflicted)
  library(clue)
  library(dplyr)
  library(EasyMx)
  library(ezLVAR)
  library(flock)
  library(lavaan)
  library(MASS)
  library(mcclust)
  library(OpenMx)
  library(purrr)
  library(tidyr)
  library(truncnorm)
  library(RcppAlgos)
  library(stringr)

  source("do_sim.R")
  source("auxiliary_functions.R")
})

## load objects in cluster
export(backend, "cond_onestep")

## prepare error file
error_template <- cond_onestep[0, ]
error_template$error_message <- character()
write.table(
  error_template,
  file = "error_sim_onestep.csv",
  sep = ",",
  row.names = FALSE,
  col.names = TRUE
)

## perform simulation
start <- Sys.time()
output <- par_lapply(
  backend,
  1:nrow(cond_onestep),
  run_one_sim,
  cond = cond_onestep,
  estimation = "onestep",
  outputfile = "output_sim_onestep.csv",
  errorfile = "error_sim_onestep.csv",
  verbose = FALSE
)
end <- Sys.time()

# close cluster:
stop_backend(backend)
