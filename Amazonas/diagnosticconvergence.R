#############################################################
###### MCMC convergence diagnostics
###### amazon dataset
#############################################################

library(coda)

########==================================================================================
###4.1.1 Joint modelling of male and female mortality in Manaus
########==================================================================================

############################################################
## Diagnósticos MCMC — Seção 4.1.1
## Manaus: feminino e masculino
## Com termo comum: fit.manaus3
## Sem termo comum: fit.t3usual
############################################################

library(coda)

diagnosticos_componentes <- function(fit, nome_modelo) {
  
  resumir <- function(amostras, componente) {
    
    cadeia <- coda::mcmc(as.matrix(amostras))
    
    ess <- coda::effectiveSize(cadeia)
    z <- coda::geweke.diag(cadeia)$z
    
    ess_validos <- ess[is.finite(ess)]
    z_validos <- z[is.finite(z)]
    
    data.frame(
      Modelo = nome_modelo,
      Componente = componente,
      N_parametros = ncol(cadeia),
      ESS_minimo = if (length(ess_validos)) {
        min(ess_validos)
      } else NA_real_,
      ESS_mediano = if (length(ess_validos)) {
        median(ess_validos)
      } else NA_real_,
      Geweke_max_abs = if (length(z_validos)) {
        max(abs(z_validos))
      } else NA_real_,
      Geweke_percentual_fora = if (length(z_validos)) {
        100 * mean(abs(z_validos) > 1.96)
      } else NA_real_,
      Geweke_nao_finito = sum(!is.finite(z))
    )
  }
  
  stopifnot(
    dim(fit$V)[2] == 2,
    dim(fit$theta)[3] %in% c(4, 5)
  )
  
  ## Cada matriz: iterações × idades
  componentes <- list(
    mu_feminino    = fit$theta[, , 1],
    mu_masculino   = fit$theta[, , 2],
    beta_feminino  = fit$theta[, , 3],
    beta_masculino = fit$theta[, , 4]
  )
  
  if (dim(fit$theta)[3] == 5) {
    componentes$alpha <- fit$theta[, , 5]
  }
  
  ## Cada elemento distinto da matriz V
  componentes$V_11 <- matrix(fit$V[, 1, 1], ncol = 1)
  componentes$V_12 <- matrix(fit$V[, 1, 2], ncol = 1)
  componentes$V_22 <- matrix(fit$V[, 2, 2], ncol = 1)
  
  resultado <- do.call(
    rbind,
    lapply(names(componentes), function(nome) {
      resumir(componentes[[nome]], nome)
    })
  )
  
  rownames(resultado) <- NULL
  resultado
}

## Apenas os dois modelos selecionados da seção 4.1.1
diagnosticos_manaus <- rbind(
  diagnosticos_componentes(
    fit.t3,
    "Com termo comum"
  ),
  diagnosticos_componentes(
    fit.t3wtct,
    "Sem termo comum"
  )
)

print(diagnosticos_manaus, row.names = FALSE)


########================================================================================== 
###4.1.2 Borrowing strength across sexes in sparse populations
########================================================================================== 

############################################################
## MCMC diagnostics — Juruá and Japurá
## Evaluates existing chains without rerunning the models
############################################################

mcmc_diagnostics <- function(fit, model_name, populations) {
  
  J <- dim(fit$V)[2]
  S <- dim(fit$theta)[1]
  p <- dim(fit$theta)[3]
  
  stopifnot(length(populations) == J, p %in% c(2 * J, 2 * J + 1))
  
  components <- list()
  
  ## State order: mu_1,...,mu_J, beta_1,...,beta_J, alpha
  for (j in seq_len(J)) {
    components[[paste0("mu_", populations[j])]] <- matrix(fit$theta[, , j], nrow = S)
    components[[paste0("beta_", populations[j])]] <- matrix(fit$theta[, , J + j], nrow = S)
  }
  
  ## Common age component, when included
  if (p == 2 * J + 1) {
    components$alpha <- matrix(fit$theta[, , p], nrow = S)
  }
  
  ## Distinct elements of the observation covariance matrix
  for (j in seq_len(J)) {
    for (k in j:J) {
      components[[paste0("V_", j, "_", k)]] <- matrix(fit$V[, j, k], ncol = 1)
    }
  }
  
  results <- lapply(names(components), function(component_name) {
    
    chain <- coda::mcmc(components[[component_name]])
    
    ess <- coda::effectiveSize(chain)
    z <- coda::geweke.diag(chain)$z
    
    valid_ess <- ess[is.finite(ess)]
    valid_z <- z[is.finite(z)]
    
    ## Percentages refer to scalar parameter chains, not MCMC iterations
    data.frame(Model = model_name,
               Component = component_name,
               N_samples = nrow(chain),
               N_parameters = ncol(chain),
               ESS_min = if (length(valid_ess)) min(valid_ess) else NA_real_,
               ESS_median = if (length(valid_ess)) median(valid_ess) else NA_real_,
               Geweke_max_abs = if (length(valid_z)) max(abs(valid_z)) else NA_real_,
               Geweke_outside_pct = if (length(valid_z)) 100 * mean(abs(valid_z) > 1.96) else NA_real_,
               Geweke_non_finite = sum(!is.finite(z)))
  })
  
  results <- do.call(rbind, results)
  rownames(results) <- NULL
  
  return(results)
}

############################################################
## Juruá
## Population order: female Juruá, male Juruá, male Manaus
## The first model includes only the two Juruá populations
############################################################

diag_jurua_model2 <- mcmc_diagnostics(fit = fit.joint.jurua.without.alpha, model_name = "Multivariate", populations = c("F_Jurua", "M_Jurua", "M_Manaus"))
diag_jurua_model3 <- mcmc_diagnostics(fit = fit.joint.jurua, model_name = "Multivariate w/ common term", populations = c("F_Jurua", "M_Jurua", "M_Manaus"))

diagnostics_jurua <- rbind(diag_jurua_model2, diag_jurua_model3)

rownames(diagnostics_jurua) <- NULL

print(diagnostics_jurua, row.names = FALSE, digits = 5)

############################################################
## Japurá
## Population order: female Japurá, male Japurá, male Manaus
## The first model includes only the two Japurá populations
############################################################

diag_japura_model2 <- mcmc_diagnostics(fit = fit.joint.japura.without.alpha, model_name = "Multivariate", populations = c("F_Japura", "M_Japura", "M_Manaus"))
diag_japura_model3 <- mcmc_diagnostics(fit = fit.joint.japura, model_name = "Multivariate w/ common term", populations = c("F_Japura", "M_Japura", "M_Manaus"))

diagnostics_japura <- rbind(diag_japura_model2, diag_japura_model3)
rownames(diagnostics_japura) <- NULL

print(diagnostics_japura, row.names = FALSE, digits = 5)


########================================================================================== 
## 4.1.3 Pooling information across microregions
########================================================================================== 

############################################################
## MCMC diagnostics — Male mortality across microregions
## Discount configuration 3
## Population order: Rio Negro, Japurá, Manaus
## Uses existing chains without rerunning the models
############################################################


## Model 1: multivariate model without a common component
diag_regions_model1 <- mcmc_diagnostics(fit = fit.joint.all.without.alpha, model_name = "Multivariate", populations = c("M_RioNegro", "M_Japura", "M_Manaus"))
## Model 2: multivariate model with a common component, configuration 3
diag_regions_model2 <- mcmc_diagnostics(fit = fit.region.all3, model_name = "Multivariate w/ common term", populations = c("M_RioNegro", "M_Japura", "M_Manaus"))

## Combine diagnostic summaries
diagnostics_regions <- rbind(diag_regions_model1, diag_regions_model2)
rownames(diagnostics_regions) <- NULL

## Display and export results
print(diagnostics_regions, row.names = FALSE, digits = 5)

