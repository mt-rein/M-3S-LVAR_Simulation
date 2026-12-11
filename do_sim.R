#### do_sim() ####
# This script defines the simulation function do_sim
do_sim <- function(pos, cond, estimation, outputfile, verbose = FALSE) {
  # pos = position in the condition grid
  # cond = the condition grid
  # estimation = estimation method ("onestep" or "threestep")
  # outputfile = file name for the output CSV file
  # verbose = if TRUE, prints a message after the iteration is finished

  output_list <- list(
    "iteration" = cond$iteration[pos],
    "replication" = cond$replication[pos]
  )

  # get condition levels and set seed:
  n_obs <- output_list[["n_obs"]] <- cond$n_obs[pos]
  n_clusters <- output_list[["n_clusters"]] <- cond$n_clusters[pos]
  n_factors <- output_list[["n_factors"]] <- cond$n_factors[pos]
  seed <- output_list[["seed"]] <- cond$seed[pos]
  set.seed(seed)

  # set data generation parameters ----
  n_persons = 60
  ## regression parameters ----
  # full matrices:
  phi_k1_full <- matrix(
    c(0.6, 0, 0, 0, 0, 0.6, 0, 0, 0, 0, 0.6, 0, 0, 0, 0, 0.6),
    ncol = 4,
    byrow = TRUE
  )

  phi_k2_full <- matrix(
    c(
      0.3,
      0.2,
      0.2,
      0.2,
      0.2,
      0.3,
      0.2,
      0.2,
      0.2,
      0.2,
      0.3,
      0.2,
      0.2,
      0.2,
      0.2,
      0.3
    ),
    ncol = 4,
    byrow = TRUE
  )

  phi_k3_full <- matrix(
    c(
      0.6,
      -0.3,
      0.2,
      0,
      0.2,
      0.1,
      -0.2,
      0.2,
      -0.1,
      0.2,
      0.5,
      -0.2,
      0.1,
      0,
      0,
      0.2
    ),
    ncol = 4,
    byrow = TRUE
  )

  phi_k4_full <- matrix(
    c(
      0.3,
      -0.1,
      -0.1,
      -0.1,
      -0.1,
      0.3,
      -0.1,
      -0.1,
      -0.1,
      -0.1,
      0.3,
      -0.1,
      -0.1,
      -0.1,
      -0.1,
      0.3
    ),
    ncol = 4,
    byrow = TRUE
  )

  phimat_k1_pop <- phi_k1_full[1:n_factors, 1:n_factors]
  phimat_k2_pop <- phi_k2_full[1:n_factors, 1:n_factors]

  if (n_clusters == 2) {
    phimat_k3_pop <- phimat_k4_pop <- matrix(
      NA,
      nrow = n_factors,
      ncol = n_factors
    )
  } else {
    phimat_k3_pop <- phi_k3_full[1:n_factors, 1:n_factors]
    phimat_k4_pop <- phi_k4_full[1:n_factors, 1:n_factors]
  }

  ## innovation variances ----
  # if two factors:
  zeta_full <- matrix(
    c(
      200,
      -50,
      50,
      -50,
      -50,
      200,
      -50,
      50,
      50,
      -50,
      200,
      -50,
      -50,
      50,
      -50,
      200
    ),
    ncol = 4,
    byrow = TRUE
  )

  zetamat_k1_pop <- zeta_full[1:n_factors, 1:n_factors]
  zetamat_k2_pop <- zeta_full[1:n_factors, 1:n_factors]
  if (n_clusters == 2) {
    zetamat_k3_pop <- zetamat_k4_pop <- matrix(
      NA,
      nrow = n_factors,
      ncol = n_factors
    )
  } else {
    zetamat_k3_pop <- zeta_full[1:n_factors, 1:n_factors]
    zetamat_k4_pop <- zeta_full[1:n_factors, 1:n_factors]
  }

  ## grand means ----
  grandmeans <- rep(0, n_factors)
  muvar_full <- matrix(
    c(
      50,
      -12.5,
      12.5,
      -12.5,
      -12.5,
      50,
      -12.5,
      12.5,
      12.5,
      -12.5,
      50,
      -12.5,
      -12.5,
      12.5,
      -12.5,
      50
    ),
    ncol = 4,
    byrow = TRUE
  )

  mu_variance <- muvar_full[1:n_factors, 1:n_factors]

  ## measurement model parameters ----
  # loadings:
  lambda_f1_pop <- c(1, 0.9, 0.6, 0.7)
  lambda_f2_pop <- c(1, 1.5, 1.4, 1.6)
  if (n_factors == 4) {
    lambda_f3_pop <- c(1, 0.8, 0.7, 0.9)
    lambda_f4_pop <- c(1, 1.2, 1.3, 1.1)
  } else {
    lambda_f3_pop <- lambda_f4_pop <- rep(NA, 4)
  }

  if (n_factors == 2) {
    lambda <- list(
      f1 = lambda_f1_pop,
      f2 = lambda_f2_pop
    ) |>
      lavaan::lav_matrix_bdiag()
  }
  if (n_factors == 4) {
    lambda <- list(
      f1 = lambda_f1_pop,
      f2 = lambda_f2_pop,
      f3 = lambda_f3_pop,
      f4 = lambda_f4_pop
    ) |>
      lavaan::lav_matrix_bdiag()
  }

  # residual variances:
  theta_f1_pop <- c(67, 196, 428, 351)
  theta_f2_pop <- c(450, 204, 304, 373)
  if (n_factors == 4) {
    theta_f3_pop <- c(79, 218, 353, 409)
    theta_f4_pop <- c(385, 156, 252, 304)
  } else {
    theta_f3_pop <- theta_f4_pop <- rep(NA, 4)
  }

  if (n_factors == 2) {
    theta <- diag(c(theta_f1_pop, theta_f2_pop))
  }
  if (n_factors == 4) {
    theta <- diag(c(
      theta_f1_pop,
      theta_f2_pop,
      theta_f3_pop,
      theta_f4_pop
    ))
  }

  # intercepts:
  tau_f1_pop <- c(55, 53, 57, 59)
  tau_f2_pop <- c(25, 19, 22, 31)
  if (n_factors == 4) {
    tau_f3_pop <- c(45, 47, 49, 51)
    tau_f4_pop <- c(15, 17, 19, 21)
  } else {
    tau_f3_pop <- tau_f4_pop <- rep(NA, 4)
  }

  if (n_factors == 2) {
    tau <- c(tau_f1_pop, tau_f2_pop)
  }
  if (n_factors == 4) {
    tau <- c(tau_f1_pop, tau_f2_pop, tau_f3_pop, tau_f4_pop)
  }

  # generate data ----
  # create cluster assignment vector:
  cluster_ids <- paste0("cluster", 1:n_clusters)
  clusterassignment_true <- rep(
    cluster_ids,
    length.out = n_persons
  ) |>
    # shuffle:
    sample(n_persons) |>
    factor()

  # create empty data frame for all (observed) items:
  eta_vars <- paste0("eta", 1:n_factors)
  eta <- data.frame(
    id = integer(),
    obs = integer(),
    k_true = factor(levels = levels(clusterassignment_true))
  )
  # add eta variables (depending on number of factors)
  for (var in eta_vars) {
    eta[[var]] <- numeric()
  }

  for (i in 1:n_persons) {
    # get cluster membership:
    k_i <- clusterassignment_true[i]

    # create (partly person-specific) data-generating parameter values
    # from population values
    # get correct phi matrix:
    if (k_i == "cluster1") {
      phimat <- phimat_k1_pop
      zetamat <- zetamat_k1_pop
    }
    if (k_i == "cluster2") {
      phimat <- phimat_k2_pop
      zetamat <- zetamat_k2_pop
    }
    if (k_i == "cluster3") {
      phimat <- phimat_k3_pop
      zetamat <- zetamat_k3_pop
    }
    if (k_i == "cluster4") {
      phimat <- phimat_k4_pop
      zetamat <- zetamat_k4_pop
    }

    # generate person-specific latent means:
    mu_i <- MASS::mvrnorm(1, mu = grandmeans, Sigma = mu_variance)

    # generate time series:
    eta_i <- sim_VAR(
      factors = n_factors,
      obs = n_obs,
      phi = phimat,
      zeta = zetamat,
      mu = mu_i,
      burn_in = 10
    )

    eta_i$id <- i
    eta_i$k_true <- k_i

    # add person-data to full data frame:
    eta <- dplyr::bind_rows(eta, eta_i)
  }

  # generate measurement error from residual variances:
  epsilon <- MASS::mvrnorm(
    nrow(eta),
    mu = rep(0, n_factors * 4),
    Sigma = theta,
    empirical = FALSE
  )

  # transform factor scores into observed scores:
  data <- (t(tau + lambda %*% t(eta[, eta_vars])) +
             epsilon) |>
    as.data.frame()
  colnames(data) <- paste0(
    "f",
    rep(1:n_factors, each = 4),
    "_v",
    rep(1:4, times = n_factors)
  )
  # add id, obs and true cluster variable:
  data$id <- eta$id
  data$obs <- eta$obs
  data$k_true <- eta$k_true

  # add population parameters to output ----
  # phi:
  for (k in 1:4) {
    # get phimat of cluster k:
    phimat <- get(paste0("phimat_k", k, "_pop"))
    # loop over all entries, check if they exist, and extract value/set to NA:
    for (i in 1:4) {
      for (j in 1:4) {
        out_name <- paste0("phi", i, j, "_k", k, "_pop")
        value <- ifelse(i <= n_factors && j <= n_factors, phimat[i, j], NA)
        output_list[[out_name]] <- value
      }
    }
  }

  # zeta:
  for (k in 1:4) {
    # get zetamat of cluster k:
    zetamat <- get(paste0("zetamat_k", k, "_pop"))
    # loop over all entries, check if they exist, and extract value/set to NA:
    for (i in 1:4) {
      for (j in i:4) {
        # (j in i:4) ensures j >= i (diagonal + upper triangle)
        out_name <- paste0("zeta", i, j, "_k", k, "_pop")
        value <- ifelse(i <= n_factors && j <= n_factors, zetamat[i, j], NA)
        output_list[[out_name]] <- value
      }
    }
  }

  # loadings:
  for (f in 1:4) {
    lambda_f <- get(paste0("lambda_f", f, "_pop"))
    for (v in 1:4) {
      out_name <- paste0("lambda_f", f, "_v", v, "_pop")
      value <- ifelse(f <= n_factors, lambda_f[v], NA)
      output_list[[out_name]] <- value
    }
  }

  # residual variances:
  for (f in 1:4) {
    theta_f <- get(paste0("theta_f", f, "_pop"))
    for (v in 1:4) {
      out_name <- paste0("theta_f", f, "_v", v, "_pop")
      value <- ifelse(f <= n_factors, theta_f[v], NA)
      output_list[[out_name]] <- value
    }
  }

  # intercepts:
  for (f in 1:4) {
    tau_f <- get(paste0("tau_f", f, "_pop"))
    for (v in 1:4) {
      out_name <- paste0("tau_f", f, "_v", v, "_pop")
      value <- ifelse(f <= n_factors, tau_f[v], NA)
      output_list[[out_name]] <- value
    }
  }

  # Three-Step Estimation ----
  if (estimation == "threestep") {
    ## Step 1 ----
    start <- Sys.time()
    # MM in lavaan syntax:
    if (n_factors == 2) {
      model_step1 <- list(
        "
      f1 =~ f1_v1 + f1_v2 + f1_v3 + f1_v4
      ",
        "
      f2 =~ f2_v1 + f2_v2 + f2_v3 + f2_v4
      "
      )
    }
    if (n_factors == 4) {
      model_step1 <- list(
        "
      f1 =~ f1_v1 + f1_v2 + f1_v3 + f1_v4
      ",
        "
      f2 =~ f2_v1 + f2_v2 + f2_v3 + f2_v4
      ",
        "
      f3 =~ f3_v1 + f3_v2 + f3_v3 + f3_v4
      ",
        "
      f4 =~ f4_v1 + f4_v2 + f4_v3 + f4_v4
      "
      )
    }

    # run step 1:
    output_step1 <- run_step1(
      data = data,
      measurementmodel = model_step1,
      id = "id"
    )
    # extract error/warning messages (if applicable):
    step1_warning <- ifelse(rlang::is_empty(output_step1$warnings), FALSE, TRUE)
    step1_warning_text <- ifelse(
      step1_warning,
      paste(c(output_step1$warnings), collapse = "; "),
      ""
    )
    step1_error <- ifelse(rlang::is_empty(output_step1$result$error), FALSE, TRUE)
    step1_error_text <- ifelse(
      step1_error,
      paste(c(output_step1$result$error), collapse = "; "),
      ""
    )

    ## Step 2 ----
    # only proceed if there is no error in step 1:
    if (!step1_error) {
      # extract MM estimates:
      results_MM <- output_step1$result$result$mm_output
      # loadings:
      for (f in 1:4) {
        if (f <= n_factors) {
          PE_f <- lavaan::parameterEstimates(results_MM[[f]])
          for (v in 1:4) {
            item_name <- paste0("f", f, "_v", v)
            out_name <- paste0("lambda_", item_name, "_est")
            output_list[[out_name]] <- PE_f$est[
              PE_f$lhs == paste0("f", f) &
                PE_f$op == "=~" &
                PE_f$rhs == item_name
            ]
          }
        } else {
          for (v in 1:4) {
            out_name <- paste0("lambda_f", f, "_v", v, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      # residual variances:
      for (f in 1:4) {
        if (f <= n_factors) {
          PE_f <- lavaan::parameterEstimates(results_MM[[f]])
          for (v in 1:4) {
            item_name <- paste0("f", f, "_v", v)
            out_name <- paste0("theta_", item_name, "_est")
            output_list[[out_name]] <- PE_f$est[
              PE_f$lhs == item_name &
                PE_f$op == "~~" &
                PE_f$rhs == item_name
            ]
          }
        } else {
          for (v in 1:4) {
            out_name <- paste0("theta_f", f, "_v", v, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      # intercepts:
      for (f in 1:4) {
        if (f <= n_factors) {
          PE_f <- lavaan::parameterEstimates(results_MM[[f]])
          for (v in 1:4) {
            item_name <- paste0("f", f, "_v", v)
            out_name <- paste0("tau_", item_name, "_est")
            output_list[[out_name]] <- PE_f$est[
              PE_f$lhs == item_name &
                PE_f$op == "~1"
            ]
          }
        } else {
          for (v in 1:4) {
            out_name <- paste0("tau_f", f, "_v", v, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      ## perform step 2:
      output_step2 <- run_step2(
        step1output = output_step1$result$result
      )
      # extract error/warning messages (if applicable):
      step2_warning <- ifelse(rlang::is_empty(output_step2$warnings), FALSE, TRUE)
      step2_warning_text <- ifelse(
        step2_warning,
        paste(c(output_step2$warnings), collapse = "; "),
        ""
      )
      step2_error <- ifelse(
        rlang::is_empty(output_step2$result$error),
        FALSE,
        TRUE
      )
      step2_error_text <- ifelse(
        step2_error,
        paste(c(output_step2$result$error), collapse = "; "),
        ""
      )
    } else {
      # set MM estimates to NA:
      # loadings:
      for (f in 1:4) {
        for (v in 1:4) {
          out_name <- paste0("lambda_f", f, "_v", v, "_est")
          output_list[[out_name]] <- NA
        }
      }
      # residual variances:
      for (f in 1:4) {
        for (v in 1:4) {
          out_name <- paste0("theta_f", f, "_v", v, "_est")
          output_list[[out_name]] <- NA
        }
      }
      # intercepts:
      for (f in 1:4) {
        for (v in 1:4) {
          out_name <- paste0("tau_f", f, "_v", v, "_est")
          output_list[[out_name]] <- NA
        }
      }

      step2_warning <- FALSE
      step2_warning_text <- "step1 not successful"
      step2_error <- FALSE
      step2_error_text <- "step1 not successful"
    }

    ## Step 3 ----
    # only proceed if there is no error in step 1 as well as step 2
    if (!step1_error && !step2_error) {
      A_matrix <- create_A(
        step2output = output_step2$result$result,
        random_intercept = TRUE
      )
      Q_matrix <- create_Q(
        step2output = output_step2$result$result,
        random_intercept = TRUE
      )
      P0_matrix <- create_P0(
        step2output = output_step2$result$result,
        random_intercept = TRUE
      )

      output_step3 <- run_step3(
        step2output = output_step2$result$result,
        A = A_matrix,
        Q = Q_matrix,
        P0 = P0_matrix,
        mixture = TRUE,
        n_clusters = n_clusters,
        n_starts = 25,
        n_best_starts = 15,
        tryhard = TRUE,
        verbose = FALSE
      )
      duration <- difftime(Sys.time(), start, unit = "s")
      # extract error/warning messages (if applicable):
      step3_warning <- ifelse(rlang::is_empty(output_step3$warnings), FALSE, TRUE)
      step3_warning_text <- ifelse(
        step3_warning,
        paste(c(output_step3$warnings), collapse = "; "),
        ""
      )
      step3_error <- ifelse(
        rlang::is_empty(output_step3$result$error),
        FALSE,
        TRUE
      )
      step3_error_text <- ifelse(
        step3_error,
        paste(c(output_step3$result$error), collapse = "; "),
        ""
      )
    } else {
      step3_warning <- FALSE
      step3_warning_text <- "step1 or step2 not successful"
      step3_error <- FALSE
      step3_error_text <- "step1 or step2 not successful"
    }

    ## extract results of three-step estimation ----
    if (!step1_error && !step2_error && !step3_error) {
      ## if step 3 was successful:
      results <- output_step3$result$result

      ## check if all clusters are present in the results:
      # check if all clusters are present in the estimates matrix:
      missing_estimates <- setdiff(cluster_ids, rownames(results$estimates))

      # if there are missing clusters, add rows of NAs for them:
      if (length(missing_estimates) > 0) {
        na_rows <- matrix(NA, nrow = length(missing_estimates), ncol = ncol(results$estimates))
        rownames(na_rows) <- missing_estimates
        results$estimates <- rbind(results$estimates, na_rows)
      }

      # reorder the estimates matrix to match the order of cluster_ids:
      results$estimates <- results$estimates[cluster_ids, , drop = FALSE]

      # check if all clusters are present in the standard errors matrix:
      missing_standarderrors <- setdiff(
        cluster_ids, rownames(results$standarderrors)
      )

      # if there are missing clusters, add rows of NAs for them:
      if (length(missing_standarderrors) > 0) {
        na_rows <- matrix(NA, nrow = length(missing_standarderrors), ncol = ncol(results$standarderrors))
        rownames(na_rows) <- missing_standarderrors
        results$standarderrors <- rbind(results$standarderrors, na_rows)
      }

      # reorder the standard errors matrix to match the order of cluster_ids:
      results$standarderrors <- results$standarderrors[cluster_ids, , drop = FALSE]

      ### adjust potential label switching ----
      mapping <- adjust_labels(
        estimated_clusters = results$posterior_probabilities$modal,
        true_clusters = clusterassignment_true
      )
      # swap the labels accordingly in the output of step 3:
      rownames(results$estimates) <-
        rownames(results$standarderrors) <-
        names(results$model) <-
        unname(mapping)
      clusterassignment_estimated <- mapping[
        results$posterior_probabilities$modal
      ] |>
        unname() |>
        factor(levels = levels(clusterassignment_true))

      ### duration, number of non-convergences, cluster recovery status ----
      output_list[["duration"]] <- duration |>
        as.numeric()
      output_list[["nonconvergences"]] <- results$n_nonconverged

      # ARI:
      output_list[["ARI"]] <- mcclust::arandi(
        clusterassignment_true,
        clusterassignment_estimated,
        adjust = TRUE
      )

      # status codes:
      codes <- results$status_code |> unname()
      output_list[["status_k1"]] <- codes[1]
      output_list[["status_k2"]] <- codes[2]
      if (n_clusters == 4) {
        output_list[["status_k3"]] <- codes[3]
        output_list[["status_k4"]] <- codes[4]
      } else {
        output_list[["status_k3"]] <- NA
        output_list[["status_k4"]] <- NA
      }

      ### estimates and standard errors ----
      # estimates:
      estimates <- results$estimates
      # phi:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_est")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("phi_f", i, "_f", j)
              output_list[[out_name]] <- estimates[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

      # zeta:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # (j in i:4) ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_est")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("zeta_f", i, "_f", j)
              output_list[[out_name]] <- estimates[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

      # standard errors:
      standarderrors <- results$standarderrors
      # phi:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_se")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("phi_f", i, "_f", j)
              output_list[[out_name]] <- standarderrors[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

      # zeta:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # (j in i:4) ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_se")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("zeta_f", i, "_f", j)
              output_list[[out_name]] <- standarderrors[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }
    } else {
      # if step 3 was not successful, set all values to NA
      output_list[["duration"]] <- NA
      output_list[["nonconvergences"]] <- NA
      output_list[["ARI"]] <- NA
      output_list[["status_k1"]] <- NA
      output_list[["status_k2"]] <- NA
      output_list[["status_k3"]] <- NA
      output_list[["status_k4"]] <- NA

      ## estimates:
      # phis:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      # zetas:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      ## standard errors:
      # phis:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_se")
            output_list[[out_name]] <- NA
          }
        }
      }

      # zetas:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_se")
            output_list[[out_name]] <- NA
          }
        }
      }
    }

    ## add warnings and errors to output ----
    warnings_errors <- c(
      "step1_warning",
      "step2_warning",
      "step3_warning",
      "step1_error",
      "step2_error",
      "step3_error",
      "step1_warning_text",
      "step2_warning_text",
      "step3_warning_text",
      "step1_error_text",
      "step2_error_text",
      "step3_error_text"
    )
  }

  # One-Step Estimation ----
  if (estimation == "onestep") {
    start <- Sys.time()
    ## create model matrices ----
    xdim <- 2*n_factors # number of latent constructs (dynamics and random intercepts)
    udim <- 1 # covariates (not present)
    ydim <- 4*n_factors # number of observed variables

    ## A matrices (1 for each clusters)
    amats <- lapply(1:n_clusters, function(k) {
      a_values <- matrix(0, xdim, xdim)
      a_free <- matrix(FALSE, xdim, xdim)
      a_labels <- matrix(NA_character_, xdim, xdim)

      # freely estimate every auto-regressive and cross-regressive effect
      for (i in 1:n_factors) {
        for (j in 1:n_factors) {
          a_free[i, j] <- TRUE
          a_labels[i, j] <- paste0("phi_f", i, "_f", j, "_k", k)
        }
      }

      # add the random intercept specification (diagonal elements of the lower right block fixed to 1)
      ri_indices <- n_factors + 1:n_factors
      diag(a_values)[ri_indices] <- 1

      mxMatrix(
        type   = "Full",
        name   = paste0("A", k),
        nrow   = xdim,
        ncol   = xdim,
        free   = a_free,
        values = a_values,
        labels = a_labels
      )
    })


    ## B matrix
    bmat <- mxMatrix("Zero", name = "B", nrow = xdim, ncol = udim)

    ## C matrix
    # prepare C matrix values, free parameters, and labels
    c_values <- matrix(0, nrow = ydim, ncol = xdim)
    c_free <- matrix(FALSE, nrow = ydim, ncol = xdim)
    c_labels <- matrix(NA_character_, nrow = ydim, ncol = xdim)

    # loop over all factors and items
    for (f in 1:n_factors) {
      for (v in 1:4) {
        # index of the item
        item_row <- (f - 1) * 4 + v
        # index of the random intercept column for this factor
        ri_col <- n_factors + f
        # create a label for the loading
        loading_label <- paste0("lambda_f", f, "_v", v)

        # each item measures both the dynamic state and random intercept of its
        # factor, with the same loading.
        c_values[item_row, f] <- 1
        c_values[item_row, ri_col] <- 1
        c_labels[item_row, f] <- loading_label
        c_labels[item_row, ri_col] <- loading_label


        # fix the first loading of each factor to 1, estimate the others
        if (v > 1) {
          c_free[item_row, f] <- TRUE
          c_free[item_row, ri_col] <- TRUE
        }
      }
    }

    cmat <- mxMatrix(
      type   = "Full",
      name   = "C",
      nrow   = ydim,
      ncol   = xdim,
      free   = c_free,
      values = c_values,
      labels = c_labels,
      dimnames = list(
        colnames(data)[1:ydim],
        c(
          paste0("f", 1:n_factors),
          paste0("f", 1:n_factors, "_RI")
        )
      )
    )

    ## D matrix
    dmat <- mxMatrix(
      "Full",
      name = "D",
      nrow = ydim,
      ncol = udim,
      free = TRUE,
      values = 0,
      labels = paste0("tau_", colnames(data)[1:ydim])
    )

    ## Q matrix
    qmats <- lapply(1:n_clusters, function(k) {
      q_values <- matrix(0, nrow = xdim, ncol = xdim)
      q_free   <- matrix(FALSE, nrow = xdim, ncol = xdim)
      q_labels <- matrix(NA_character_, nrow = xdim, ncol = xdim)


      # use 200 as starting values for the innovation variances
      diag(q_values)[1:n_factors] <- 200

      for (i in 1:n_factors) {
        for (j in 1:n_factors) {
          # freely estimate the innovation (co)variances:
          q_free[i, j] <- TRUE
          # create the labels:
          q_labels[i, j] <- paste0(
            "zeta_f", min(i, j),
            "_f", max(i, j),
            "_k", k
          )
        }
      }

      mxMatrix(
        type   = "Full",
        name   = paste0("Q", k),
        nrow   = xdim,
        ncol   = xdim,
        free   = q_free,
        values = q_values,
        labels = q_labels
      )
    })

    ## R matrix
    rmat <- mxMatrix(
      type   = "Diag",
      name   = "R",
      nrow   = ydim,
      ncol   = ydim,
      free   = TRUE,
      values = 300,
      labels = paste0(
        "theta_f", rep(1:n_factors, each = 4),
        "_v", rep(1:4, times = n_factors)
      )
    )


    ## x0 matrix
    xmat <- mxMatrix(
      "Full",
      name = "x0",
      nrow = xdim,
      ncol = 1,
      free = FALSE,
      values = 0
    )

    ## P0 matrix
    pmats <- lapply(1:n_clusters, function(k) {
      p_values <- matrix(0, nrow = xdim, ncol = xdim)
      p_free   <- matrix(FALSE, nrow = xdim, ncol = xdim)
      p_labels <- matrix(NA_character_, nrow = xdim, ncol = xdim)


      # starting values: 200 on the diagonal
      diag(p_values) <- c(
        rep(200, n_factors),
        # initial dynamic-state variances
        rep(25, n_factors)
        # random-intercept variances
      )

      for (i in 1:n_factors) {
        for (j in 1:n_factors) {
          # freely estimate the initial (co)variances of the dynamics:
          # (upper left block)
          p_free[i, j] <- TRUE
          # create corresponding labels:
          p_labels[i, j] <- paste0(
            "P0_f", min(i, j),
            "_f", max(i, j),
            "_k", k
          )

          # freely estimate the initial (co)variances of the random intercepts:
          # (lower right block)
          ri_i <- n_factors + i
          ri_j <- n_factors + j

          p_free[ri_i, ri_j] <- TRUE
          # create corresponding labels:
          p_labels[ri_i, ri_j] <- paste0(
            "P0_icp_f", min(i, j),
            "_f", max(i, j),
            "_k", k
          )
        }
      }

      mxMatrix(
        type   = "Full",
        name   = paste0("P0", k),
        nrow   = xdim,
        ncol   = xdim,
        free   = p_free,
        values = p_values,
        labels = p_labels
      )
    })

    ## u matrix
    # value = 1 for item intercepts
    umat <- mxMatrix(
      "Full",
      name = "u",
      nrow = udim,
      ncol = 1,
      free = FALSE,
      values = 1
    )

    ## create models for each cluster ----
    clustermodels <- lapply(1:n_clusters, function(k) {
      mxModel(
        model = paste0("SSM_k", k),
        # pick correct cluster-specific matrices:
        amats[[k]],
        bmat,
        cmat,
        dmat,
        qmats[[k]],
        rmat,
        xmat,
        pmats[[k]],
        umat,
        mxExpectationStateSpace(
          A  = paste0("A", k),
          B  = "B",
          C  = "C",
          D  = "D",
          Q  = paste0("Q", k),
          R  = "R",
          x0 = "x0",
          P0 = paste0("P0", k),
          u  = "u"
        ),
        mxFitFunctionML()
      )
    })


    ## create and fit the full model with EasyMx ----
    full_model <- emxStateSpaceMixtureModel(clustermodels, data = data, run = FALSE,
                                      ID = "id")
    output_SSMM <- run_SSMM(full_model, extraTries = 15, silent = TRUE)
    duration <- difftime(Sys.time(), start, unit = "s")

    # extract error/warning messages (if applicable):
    SSMM_warning <- ifelse(rlang::is_empty(output_SSMM$warnings), FALSE, TRUE)
    SSMM_warning_text <- ifelse(
      SSMM_warning,
      paste(c(output_SSMM$warnings), collapse = "; "),
      ""
    )
    SSMM_error <- ifelse(
      rlang::is_empty(output_SSMM$result$error),
      FALSE,
      TRUE
    )
    SSMM_error_text <- ifelse(
      SSMM_error,
      paste(c(output_SSMM$result$error), collapse = "; "),
      ""
    )

    ## extract results ----
    if (!SSMM_error) {
      model_run <- output_SSMM$result$result

      clusterassignment_est <- emxStateSpaceMixtureClassify(model_run)$estimated_classes
      clusterassignment_est <- paste0("cluster", clusterassignment_est)
      coefs <- coef(model_run)
      coef_names <- names(coefs)

      ### create output matrices for estimates and standard errors ----
      #### MM estimates ----
      # Named vector of lambdas, thetas, taus (cluster-invariant parameters)
      MM_patterns <- c("^lambda_", "^theta_", "^tau_")
      MM_mask <- grepl(paste(MM_patterns, collapse = "|"), coef_names)
      MM_estimates <- coefs[MM_mask]

      # loadings:
      for (f in 1:4) {
        if (f <= n_factors) {
          for (v in 1:4) {
            item_name <- paste0("f", f, "_v", v)
            out_name <- paste0("lambda_", item_name, "_est")

            if (v == 1) {

              # Marker loading is fixed, not estimated.
              output_list[[out_name]] <- 1
            } else {
              parameter_name <- paste0("lambda_", item_name)
              output_list[[out_name]] <-
                as.numeric(MM_estimates[parameter_name])
            }
          }
        } else {
          for (v in 1:4) {
            out_name <- paste0("lambda_f", f, "_v", v, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      # residual variances:
      for (f in 1:4) {
        if (f <= n_factors) {
          for (v in 1:4) {
            item_name <- paste0("f", f, "_v", v)
            parameter_name <- paste0("theta_", item_name)
            out_name <- paste0(parameter_name, "_est")

            output_list[[out_name]] <-
              as.numeric(MM_estimates[parameter_name])
          }
        } else {
          for (v in 1:4) {
            out_name <- paste0("theta_f", f, "_v", v, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      # intercepts:
      for (f in 1:4) {
        if (f <= n_factors) {
          for (v in 1:4) {
            item_name <- paste0("f", f, "_v", v)
            parameter_name <- paste0("tau_", item_name)
            out_name <- paste0(parameter_name, "_est")

            output_list[[out_name]] <-
              as.numeric(MM_estimates[parameter_name])
          }
        } else {
          for (v in 1:4) {
            out_name <- paste0("tau_f", f, "_v", v, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      #### SM estimates ----
      # extract SM estimates:
      SM_mask <- grepl("_(k\\d+)$", coef_names)
      SM_coefs <- coefs[SM_mask]

      # parameter names (without cluster suffix):
      param_names <- unique(gsub("_(k\\d+)$", "", names(SM_coefs)))
      n_params <- length(param_names)

      # create matrix with n_clusters rows and n_params columns
      SM_estimates <- matrix(NA, nrow = n_clusters, ncol = n_params)
      colnames(SM_estimates) <- param_names
      rownames(SM_estimates) <- cluster_ids
      for (k in 1:n_clusters) {
        for (param in param_names) {
          SM_estimates[k, param] <- SM_coefs[paste0(param, "_k", k)] |>
            as.numeric()
        }
      }

      # extract SM standard errors:
      # extract standard errors:
      standarderrors <- model_run$output$standardErrors[, 1]

      # create matrix with n_clusters rows and n_params columns
      SM_standarderrors <- matrix(NA, nrow = n_clusters, ncol = n_params)
      colnames(SM_standarderrors) <- param_names
      rownames(SM_standarderrors) <- cluster_ids
      for (k in 1:n_clusters) {
        for (param in param_names) {
          SM_standarderrors[k, param] <- standarderrors[paste0(param, "_k", k)] |>
            as.numeric()
        }
      }

      ### adjust potential label switching: ----
      mapping <- adjust_labels(
        estimated_clusters = clusterassignment_est,
        true_clusters = clusterassignment_true
      )
      # swap the labels accordingly in the output of step 3:
      rownames(SM_estimates) <-
        rownames(SM_standarderrors) <-
        unname(mapping)
      clusterassignment_est <- mapping[
        clusterassignment_est
      ] |>
        unname() |>
        factor(levels = levels(clusterassignment_true))

      ### duration, cluster recovery, status ----
      # duration:
      output_list[["duration"]] <- duration |>
        as.numeric()

      # ARI:
      output_list[["ARI"]] <- mcclust::arandi(
        clusterassignment_true,
        clusterassignment_est,
        adjust = TRUE
      )

      # status code:
      output_list[["status_code"]] <- model_run$output$status$code

      ### estimates and standard errors ----
      # estimates:
      # phi:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_est")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("phi_f", i, "_f", j)
              output_list[[out_name]] <-
                SM_estimates[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

      # zeta:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # (j in i:4) ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_est")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("zeta_f", i, "_f", j)
              output_list[[out_name]] <-
                SM_estimates[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

      # standard errors:
      # phi:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_se")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("phi_f", i, "_f", j)
              output_list[[out_name]] <-
                SM_standarderrors[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

      # zeta:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # (j in i:4) ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_se")
            # check if cluster AND factors exist:
            if (k <= n_clusters && i <= n_factors && j <= n_factors) {
              param_name <- paste0("zeta_f", i, "_f", j)
              output_list[[out_name]] <-
                SM_standarderrors[cluster_ids[k], param_name]
            } else {
              output_list[[out_name]] <- NA
            }
          }
        }
      }

    } else {
      # if model estimation was not successful, set all values to NA
      ## MM estimates:
      # loadings:
      for (f in 1:4) {
        for (v in 1:4) {
          out_name <- paste0("lambda_f", f, "_v", v, "_est")
          output_list[[out_name]] <- NA
        }
      }

      # residual variances:
      for (f in 1:4) {
        for (v in 1:4) {
          out_name <- paste0("theta_f", f, "_v", v, "_est")
          output_list[[out_name]] <- NA
        }
      }

      # intercepts:
      for (f in 1:4) {
        for (v in 1:4) {
          out_name <- paste0("tau_f", f, "_v", v, "_est")
          output_list[[out_name]] <- NA
        }
      }

      ## duration, ARI, and status:
      output_list[["duration"]] <- NA
      output_list[["ARI"]] <- NA
      output_list[["status_code"]] <- NA

      ## SM estimates:
      # phis:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      # zetas:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_est")
            output_list[[out_name]] <- NA
          }
        }
      }

      ## standard errors:
      # phis:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in 1:4) {
            out_name <- paste0("phi", i, j, "_k", k, "_se")
            output_list[[out_name]] <- NA
          }
        }
      }

      # zetas:
      for (k in 1:4) {
        for (i in 1:4) {
          for (j in i:4) {
            # ensures j >= i (diagonal + upper triangle)
            out_name <- paste0("zeta", i, j, "_k", k, "_se")
            output_list[[out_name]] <- NA
          }
        }
      }
    }

    #### add warnings and errors to output ####
    warnings_errors <- c(
      "SSMM_warning",
      "SSMM_error",
      "SSMM_warning_text",
      "SSMM_error_text"
    )
  }

  # write output file ----
  for (x in warnings_errors) {
    output_list[[x]] <- get(x)
  }

  # remove all whitespace, linebreaks, and commata from error and warning strings:
  text_elements <- grep("_text$", names(output_list), value = TRUE)
  output_list[text_elements] <- output_list[text_elements] |>
    map(
      ~ {
        .x |>
          str_squish() |>
          str_replace_all(",", "")
      }
    )

  output_vector <- unlist(output_list, use.names = TRUE)

  # lock the file to prevent multiple processes accessing it simultaneously:
  lock <- flock::lock("simulation_lock")
  # unlock the file upon exiting the function, even if an error occurs:
  on.exit(flock::unlock(lock), add = TRUE)

  # check if file exists:
  if (!file.exists(outputfile)) {
    # if file does not yet exist, create it:
    write.table(
      t(output_vector),
      file = outputfile,
      append = FALSE,
      quote = FALSE,
      sep = ",",
      row.names = FALSE,
      col.names = TRUE
    )
  } else {
    # if file already exists, append to it:
    write.table(
      t(output_vector),
      file = outputfile,
      append = TRUE,
      quote = FALSE,
      sep = ",",
      row.names = FALSE,
      col.names = FALSE
    )
  }

  if (verbose == TRUE) {
    print(paste("Simulation", pos, "completed at", Sys.time())) # prints a message when a replication is done (as a sign that R did not crash)
  }

  return(output_vector)
}

#### run_one_sim() ####
#### wrapper function around do_sim() to catch errors and warnings ####
run_one_sim <- function(
    pos,
    cond,
    estimation,
    outputfile,
    errorfile,
    verbose = FALSE
) {
  tryCatch(
    {
      do_sim(
        pos,
        cond = cond,
        estimation = estimation,
        outputfile = outputfile,
        verbose = verbose
      )

      list(
        success = TRUE,
        iteration = cond$iteration[pos]
      )
    },
    error = function(e) {
      error_row <- cond[pos, , drop = FALSE]
      error_row$error_message <- conditionMessage(e)

      lock <- flock::lock("error_lock")
      on.exit(flock::unlock(lock), add = TRUE)

      write.table(
        error_row,
        file = errorfile,
        sep = ",",
        row.names = FALSE,
        col.names = FALSE,
        append = TRUE
      )

      list(
        success = FALSE,
        iteration = cond$iteration[pos],
        error = conditionMessage(e)
      )
    }
  )
}
