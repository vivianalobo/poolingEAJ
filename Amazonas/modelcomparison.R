############################################################
## Exposure-weighted errors calculated at each MCMC iteration
## obs: age × population matrix
## fit: MCMC iteration × age × population array
## expo: age × population exposure matrix
############################################################

posterior_weighted_metrics <- function(obs, fit, expo) {
  
  obs <- as.matrix(obs)
  expo <- as.matrix(expo)
  
  stopifnot(length(dim(fit)) == 3L, identical(dim(obs), dim(expo)), dim(fit)[2] == nrow(obs), dim(fit)[3] == ncol(obs))
  stopifnot(all(is.finite(obs)), all(is.finite(fit)), all(is.finite(expo)), all(expo >= 0), all(colSums(expo) > 0))
  
  S <- dim(fit)[1]
  N <- dim(fit)[2]
  J <- dim(fit)[3]
  
  population_names <- colnames(obs)
  if (is.null(population_names)) population_names <- paste0("Population_", seq_len(J))
  
  WMAE <- WRMSE <- matrix(NA_real_, nrow = S, ncol = J + 1)
  colnames(WMAE) <- colnames(WRMSE) <- c(population_names, "Total")
  
  ## Calculate errors separately for each posterior draw
  for (s in seq_len(S)) {
    
    fitted_s <- matrix(fit[s, , ], nrow = N, ncol = J)
    error_s <- obs - fitted_s
    
    WMAE[s, seq_len(J)] <- colSums(expo * abs(error_s)) / colSums(expo)
    WRMSE[s, seq_len(J)] <- sqrt(colSums(expo * error_s^2) / colSums(expo))
    
    ## Overall errors, weighted across ages and populations
    WMAE[s, J + 1] <- sum(expo * abs(error_s)) / sum(expo)
    WRMSE[s, J + 1] <- sqrt(sum(expo * error_s^2) / sum(expo))
  }
  
  ## Summarise the posterior distribution of each measure
  summary_table <- data.frame(
    Population = c(population_names, "Total"),
    WMAE_mean = colMeans(WMAE),
    WMAE_lower = apply(WMAE, 2, quantile, probs = 0.025),
    WMAE_upper = apply(WMAE, 2, quantile, probs = 0.975),
    WRMSE_mean = colMeans(WRMSE),
    WRMSE_lower = apply(WRMSE, 2, quantile, probs = 0.025),
    WRMSE_upper = apply(WRMSE, 2, quantile, probs = 0.975),
    row.names = NULL
  )
  
  return(list(summary = summary_table, draws = list(WMAE = WMAE, WRMSE = WRMSE)))
}



############################################################
## Log posterior predictive density
## y: age × population matrix of observed log-mortality rates
## fit$mu: posterior draw × age × population
## fit$V: posterior draw × population × population
############################################################

calculate_lppd <- function(y, fit, target_cols = seq_len(ncol(as.matrix(y)))) {
  
  y <- as.matrix(y)
  
  stopifnot(length(dim(fit$mu)) == 3L, length(dim(fit$V)) == 3L)
  stopifnot(nrow(y) == dim(fit$mu)[2], ncol(y) == dim(fit$mu)[3])
  stopifnot(dim(fit$V)[1] == dim(fit$mu)[1], dim(fit$V)[2] == ncol(y), dim(fit$V)[3] == ncol(y))
  stopifnot(length(target_cols) > 0L, !anyNA(target_cols), all(target_cols %in% seq_len(ncol(y))), !anyDuplicated(target_cols))
  
  observed <- y[, target_cols, drop = FALSE]
  
  S <- dim(fit$mu)[1]
  N <- nrow(observed)
  J <- ncol(observed)
  
  stopifnot(all(is.finite(observed)))
  
  log_density <- matrix(NA_real_, nrow = S, ncol = N)
  
  ## Evaluate the joint sampling density at each posterior draw
  for (s in seq_len(S)) {
    
    fitted_s <- matrix(fit$mu[s, , target_cols, drop = FALSE], nrow = N, ncol = J)
    covariance_s <- matrix(fit$V[s, target_cols, target_cols, drop = FALSE], nrow = J, ncol = J)
    
    for (x in seq_len(N)) {
      log_density[s, x] <- mvtnorm::dmvnorm(observed[x, ], mean = fitted_s[x, ], sigma = covariance_s, log = TRUE)
    }
  }
  
  ## Numerically stable log of the mean density
  log_mean_exp <- function(values) {
    maximum <- max(values)
    if (!is.finite(maximum)) stop("Non-finite log-density values.")
    return(maximum + log(mean(exp(values - maximum))))
  }
  
  lppd_by_age <- apply(log_density, 2, log_mean_exp)
  
  return(list(LPPD = sum(lppd_by_age), by_age = lppd_by_age))
}


############################################################
## WAIC based on the observed log-mortality vectors
## Pointwise unit: target populations jointly at each age
############################################################

calculate_waic <- function(y, fit, target_cols = seq_len(ncol(as.matrix(y)))) {
  
  y <- as.matrix(y)
  
  stopifnot(length(dim(fit$mu)) == 3L, length(dim(fit$V)) == 3L)
  stopifnot(nrow(y) == dim(fit$mu)[2], ncol(y) == dim(fit$mu)[3])
  stopifnot(dim(fit$V)[1] == dim(fit$mu)[1], dim(fit$V)[2] == ncol(y), dim(fit$V)[3] == ncol(y))
  stopifnot(length(target_cols) > 0L, !anyNA(target_cols), all(target_cols %in% seq_len(ncol(y))), !anyDuplicated(target_cols))
  
  observed <- y[, target_cols, drop = FALSE]
  
  S <- dim(fit$mu)[1]
  N <- nrow(observed)
  J <- ncol(observed)
  
  stopifnot(S >= 2L, all(is.finite(observed)))
  
  log_lik <- matrix(NA_real_, nrow = S, ncol = N)
  
  ## Evaluate the joint log-likelihood at each posterior draw
  for (s in seq_len(S)) {
    
    fitted_s <- matrix(fit$mu[s, , target_cols, drop = FALSE], nrow = N, ncol = J)
    covariance_s <- matrix(fit$V[s, target_cols, target_cols, drop = FALSE], nrow = J, ncol = J)
    
    for (x in seq_len(N)) {
      log_lik[s, x] <- mvtnorm::dmvnorm(observed[x, ], mean = fitted_s[x, ], sigma = covariance_s, log = TRUE)
    }
  }
  
  if (any(!is.finite(log_lik))) stop("Non-finite log-likelihood values.")
  
  ## Numerically stable log of the mean density
  log_mean_exp <- function(values) {
    maximum <- max(values)
    return(maximum + log(mean(exp(values - maximum))))
  }
  
  ## Pointwise LPPD and effective complexity penalty
  lppd_by_age <- apply(log_lik, 2, log_mean_exp)
  p_waic_by_age <- apply(log_lik, 2, var)
  
  ## WAIC: smaller values indicate better performance
  waic_by_age <- -2 * (lppd_by_age - p_waic_by_age)
  
  summary_table <- data.frame(LPPD = sum(lppd_by_age), p_WAIC = sum(p_waic_by_age), WAIC = sum(waic_by_age), High_variance_ages = sum(p_waic_by_age > 0.4))
  
  pointwise_table <- data.frame(Age = if (is.null(rownames(y))) seq_len(N) else rownames(y), LPPD = lppd_by_age, p_WAIC = p_waic_by_age, WAIC = waic_by_age)
  
  if (any(p_waic_by_age > 0.4)) {
    warning("Some pointwise log-likelihood variances exceed 0.4; check WAIC reliability.")
  }
  
  return(list(summary = summary_table, by_age = pointwise_table))
}


############################################################
## Posterior predictive scores evaluated in sample
## IS: marginal central 95% prediction intervals
## ES and VS: target populations jointly at each age
## VS: p = 0.25, equal weights for unordered pairs
############################################################

calculate_scores <- function(y, fit, target_cols = seq_len(ncol(as.matrix(y))), n_score = 4000L, alpha = 0.05, seed = 123L) {
  
  y <- as.matrix(y)
  
  stopifnot(length(dim(fit$mu)) == 3L, length(dim(fit$V)) == 3L)
  stopifnot(nrow(y) == dim(fit$mu)[2], ncol(y) == dim(fit$mu)[3])
  stopifnot(dim(fit$V)[1] == dim(fit$mu)[1], dim(fit$V)[2] == ncol(y), dim(fit$V)[3] == ncol(y))
  stopifnot(length(target_cols) > 0L, !anyNA(target_cols), all(target_cols %in% seq_len(ncol(y))), !anyDuplicated(target_cols))
  stopifnot(length(alpha) == 1L, is.finite(alpha), alpha > 0, alpha < 1)
  stopifnot(length(n_score) == 1L, is.finite(n_score), n_score >= 2L, n_score == as.integer(n_score))
  
  observed <- y[, target_cols, drop = FALSE]
  
  S <- dim(fit$mu)[1]
  N <- nrow(observed)
  J <- ncol(observed)
  
  stopifnot(S >= 2L, all(is.finite(observed)), all(is.finite(fit$mu)), all(is.finite(fit$V)))
  
  population_names <- colnames(observed)
  if (is.null(population_names)) population_names <- paste0("Population_", target_cols)
  
  age_labels <- rownames(y)
  if (is.null(age_labels)) age_labels <- seq_len(N)
  
  ## Preserve the external random-number state
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  
  set.seed(seed)
  
  ## Independently sample posterior indices for two predictive replicates
  index_A <- sample.int(S, n_score, replace = TRUE)
  index_B <- sample.int(S, n_score, replace = TRUE)
  
  A <- B <- array(NA_real_, dim = c(n_score, N, J))
  
  ## Simulate on the log-mortality scale, including observation noise
  ## Target subsets use the marginal covariance of those populations
  for (b in seq_len(n_score)) {
    
    mean_A <- matrix(fit$mu[index_A[b], , target_cols, drop = FALSE], nrow = N, ncol = J)
    mean_B <- matrix(fit$mu[index_B[b], , target_cols, drop = FALSE], nrow = N, ncol = J)
    
    V_A <- matrix(fit$V[index_A[b], target_cols, target_cols, drop = FALSE], nrow = J, ncol = J)
    V_B <- matrix(fit$V[index_B[b], target_cols, target_cols, drop = FALSE], nrow = J, ncol = J)
    
    chol_A <- chol((V_A + t(V_A)) / 2)
    chol_B <- chol((V_B + t(V_B)) / 2)
    
    A[b, , ] <- mean_A + matrix(rnorm(N * J), nrow = N, ncol = J) %*% chol_A
    B[b, , ] <- mean_B + matrix(rnorm(N * J), nrow = N, ncol = J) %*% chol_B
  }
  
  IS <- lower <- upper <- matrix(NA_real_, nrow = N, ncol = J)
  ES <- numeric(N)
  VS <- rep(NA_real_, N)
  
  pairs <- if (J > 1L) utils::combn(J, 2L) else NULL
  
  for (x in seq_len(N)) {
    
    draws_A <- matrix(A[, x, , drop = FALSE], nrow = n_score, ncol = J)
    draws_B <- matrix(B[, x, , drop = FALSE], nrow = n_score, ncol = J)
    
    ## Interval score for each age and population
    for (j in seq_len(J)) {
      
      limits <- quantile(draws_A[, j], probs = c(alpha / 2, 1 - alpha / 2), names = FALSE)
      
      lower[x, j] <- limits[1]
      upper[x, j] <- limits[2]
      
      IS[x, j] <- (limits[2] - limits[1]) +
        (2 / alpha) * max(limits[1] - observed[x, j], 0) +
        (2 / alpha) * max(observed[x, j] - limits[2], 0)
    }
    
    ## Energy score: Euclidean norm across populations
    errors <- sweep(draws_A, 2, observed[x, ], FUN = "-")
    ES[x] <- mean(sqrt(rowSums(errors^2))) - 0.5 * mean(sqrt(rowSums((draws_A - draws_B)^2)))
    
    ## Variogram score: sum over unordered population pairs
    if (J > 1L) {
      
      pair_scores <- vapply(seq_len(ncol(pairs)), function(k) {
        
        j <- pairs[1, k]
        l <- pairs[2, k]
        
        observed_difference <- abs(observed[x, j] - observed[x, l])^0.25
        expected_difference <- mean(abs(draws_A[, j] - draws_A[, l])^0.25)
        
        return((observed_difference - expected_difference)^2)
        
      }, numeric(1))
      
      VS[x] <- sum(pair_scores)
    }
  }
  
  ## Overall scores: equal weighting across ages and target populations
  summary_table <- data.frame(IS = mean(IS), ES = mean(ES), VS_025 = if (J > 1L) mean(VS) else NA_real_)
  
  ## Scores by age and marginal interval details
  age_table <- data.frame(Age = age_labels, IS = rowMeans(IS), ES = ES, VS_025 = VS)
  population_table <- data.frame(Age = rep(age_labels, times = J), Population = rep(population_names, each = N), Observed = as.vector(observed), Lower = as.vector(lower), Upper = as.vector(upper), IS = as.vector(IS))
  
  return(list(summary = summary_table, by_age = age_table, by_population = population_table))
}



#============================================================================================
### Table 2: Model comparison based on the log posterior predictive density (LPPD), 
#the exposure-weighted mean absolute error (WMAE), and the exposure-weighted root mean squared error
#(WRMSE), WAIC and IS.  The best-performing model is highlighted in boldface.

## Extract exposures in the same age order as the observations
extract_exposure <- function(region, population_sex) {
  x <- df.agregado[df.agregado$Microrregião.IBGE == region & df.agregado$sex == population_sex, ]
  x <- x[order(x$age_start), ]
  stopifnot(nrow(x) == length(age), all(x$age_start == age), all(is.finite(x$Ex)), all(x$Ex > 0))
  return(x$Ex)
}

## Calculate all measures for an existing fit
summarise_model_metrics <- function(model_name, observed, fit, exposure, seed) {
  
 # errors <- posterior_weighted_metrics(obs = observed, fit = fit$mu, expo = exposure)
  errors <- posterior_weighted_metrics(obs = as.matrix(observed)[, 1:2, drop = FALSE], fit = fit$mu[, , 1:2, drop = FALSE], expo = as.matrix(exposure)[, 1:2, drop = FALSE])
    waic <- calculate_waic(y = observed, fit = fit, target_cols = 1:2)
  scores <- calculate_scores(y = observed, fit = fit, seed = seed, target_cols = 1:2)
  
  total <- errors$summary[errors$summary$Population == "Total", ]
  
  summary_table <- data.frame(Model = model_name, N_populations = ncol(observed), LPPD = waic$summary$LPPD, WMAE = total$WMAE_mean, WRMSE = total$WRMSE_mean, WAIC = waic$summary$WAIC, IS = scores$summary$IS, ES = scores$summary$ES, VS_025 = scores$summary$VS_025)
  
  return(list(summary = summary_table, errors = errors, waic = waic, scores = scores))
}

############################################################
## Japurá
## Population order: female Japurá, male Japurá, male Manaus
############################################################

expo_japura <- cbind(F_Japura = extract_exposure("JAPURA", "Female"), M_Japura = extract_exposure("JAPURA", "Male"), M_Manaus = extract_exposure("MANAUS", "Male"))

metrics_japura_multivariate <- summarise_model_metrics(model_name = "Multivariate", observed = y.japura, fit = fit.joint.japura.without.alpha, exposure = expo_japura, seed = 124L)
metrics_japura_common <- summarise_model_metrics(model_name = "Multivariate w/ common term", observed = y.japura, fit = fit.joint.japura, exposure = expo_japura, seed = 125L)





############################################################
## Juruá
## Population order: female Juruá, male Juruá, male Manaus
############################################################

expo_jurua <- cbind(F_Jurua = extract_exposure("JURUA", "Female"), M_Jurua = extract_exposure("JURUA", "Male"), M_Manaus = extract_exposure("MANAUS", "Male"))

metrics_jurua_multivariate <- summarise_model_metrics(model_name = "Multivariate", observed = y.jurua, fit = fit.joint.jurua.without.alpha, exposure = expo_jurua, seed = 124L)
metrics_jurua_common <- summarise_model_metrics(model_name = "Multivariate w/ common term", observed = y.jurua, fit = fit.joint.jurua, exposure = expo_jurua, seed = 125L)




############################################################
## Combine separately fitted female and male models
#### Univariate models
############################################################

combine_univariate_fits <- function(fit_female, fit_male, seed = 321L) {
  
  mu_F <- as.matrix(fit_female$mu)
  mu_M <- as.matrix(fit_male$mu)
  variance_F <- fit_female$sig2
  variance_M <- fit_male$sig2
  
  stopifnot(ncol(mu_F) == ncol(mu_M), nrow(mu_F) == length(variance_F), nrow(mu_M) == length(variance_M))
  stopifnot(all(is.finite(mu_F)), all(is.finite(mu_M)), all(is.finite(variance_F)), all(is.finite(variance_M)), all(variance_F > 0), all(variance_M > 0))
  stopifnot(isTRUE(all.equal(fit_female$info$ages, fit_male$info$ages)))
  
  ## Preserve the external random-number state
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  
  set.seed(seed)
  
  S <- min(nrow(mu_F), nrow(mu_M))
  N <- ncol(mu_F)
  
  ## Independent pairing prevents artificial cross-population dependence
  index_F <- sample.int(nrow(mu_F), size = S, replace = FALSE)
  index_M <- sample.int(nrow(mu_M), size = S, replace = FALSE)
  
  mu <- array(NA_real_, dim = c(S, N, 2L))
  mu[, , 1] <- mu_F[index_F, , drop = FALSE]
  mu[, , 2] <- mu_M[index_M, , drop = FALSE]
  
  ## Independent observation errors: diagonal covariance matrix
  V <- array(0, dim = c(S, 2L, 2L))
  V[, 1, 1] <- variance_F[index_F]
  V[, 2, 2] <- variance_M[index_M]
  
  return(list(mu = mu, V = V))
}

############################################################
## Juruá: independently fitted female and male models
############################################################

fit_jurua_independent <- combine_univariate_fits(fit_female = fit.juruaF, fit_male = fit.juruaM, seed = 321L)

## Use the observations stored in the fitted models
y_jurua_independent <- cbind(F_Jurua = fit.juruaF$info$y, M_Jurua = fit.juruaM$info$y)
rownames(y_jurua_independent) <- fit.juruaF$info$ages

## Calculate all measures using the previously defined functions
metrics_jurua_univariate <- summarise_model_metrics(model_name = "Univariate", observed = y_jurua_independent, fit = fit_jurua_independent, exposure = expo_jurua[, 1:2, drop = FALSE], seed = 123L)

## Combine with the existing multivariate results
comparison_jurua <- rbind(metrics_jurua_univariate$summary, metrics_jurua_multivariate$summary, metrics_jurua_common$summary)
comparison_jurua$N_populations <- 2L
rownames(comparison_jurua) <- NULL

print(comparison_jurua, row.names = FALSE, digits = 5)


############################################################
## Japurá: independently fitted female and male models
############################################################

fit_japura_independent <- combine_univariate_fits(fit_female = fit.japuraF, fit_male = fit.japuraM, seed = 322L)

y_japura_independent <- cbind(F_Japura = fit.japuraF$info$y, M_Japura = fit.japuraM$info$y)
rownames(y_japura_independent) <- fit.japuraF$info$ages

## Calculate all measures for the independent univariate models
metrics_japura_univariate <- summarise_model_metrics(model_name = "Univariate", observed = y_japura_independent, fit = fit_japura_independent, exposure = expo_japura[, 1:2, drop = FALSE], seed = 123L)

## Combine with the previously calculated multivariate results
comparison_japura <- rbind(metrics_japura_univariate$summary, metrics_japura_multivariate$summary, metrics_japura_common$summary)
comparison_japura$N_populations <- 2L
rownames(comparison_japura) <- NULL

print(comparison_japura, row.names = FALSE, digits = 5)



########================================================================================== 
## 4.1.3 Pooling information across microregions
#We investigate the joint modelling of male mortality across the Manaus, Rio Negro, and Japurá micro-regions in Amazonas.
#These regions exhibit substantial demographic heterogeneity and markedly different exposure sizes, ranging from the 
#comparatively large and more stable population of Manaus to the sparse mortality data observed in Japurá. 
#This application assesses whether the proposed multivariate framework can pool information across geographically
#related populations while preserving region-specific mortality dynamics.


### Table 3: model comparison 


