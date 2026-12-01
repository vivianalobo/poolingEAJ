
#predict_bivar2 <- function(y, m0, C0, h, V, Ft, Gt, delta, ages, lower, upper){
 
predict.multivariate <- function(y, m0, C0, h, V, Ft, Gt, delta, ages){
  
  n = dim(V)[1]
  N = nrow(y)
  q = ncol(y)
  p = length(m0)

  # Detecta se existe termo comum
  common = (p %% 2 != 0)
  if(common){
    J = (p - 1) / 2
  } else {
    J = p / 2
  }
  
  # Ajusta dimensão de delta
  if(is.null(dim(delta))){
    
    if(common){
      delta = matrix(delta, nrow = N, ncol = J + 1)
    } else {
      delta = matrix(delta, nrow = N, ncol = J)
    }
    
  }
  
  make_Wt <- function(Ct, delta_row){
    vec_delta <- numeric(p)
    deltas_j <- delta_row[1:J]
    # mu
    vec_delta[1:J] <- (1 - deltas_j) / deltas_j
    # beta
    vec_delta[(J+1):(2*J)] <- (1 - deltas_j) / deltas_j
    # termo comum (se existir)
    if(common){
      delta_g <- delta_row[J + 1]
      vec_delta[2*J + 1] <-
        (1 - delta_g) / delta_g
    }
    D <- diag(sqrt(vec_delta))
    Wt <- D %*% Ct %*% D
    return(Wt)
  }
  
  
  
  # if(length(delta) > 1){ delta_pred = delta[N] } else{ delta_pred = delta }
  # 
  
  delta_pred = delta[N, ]
  
  sim <- array(NA, dim = c(n, h, q))

  for(i in 1:n){
    aux = ff(m0 = m0, C0 = C0, y = as.matrix(y),
             V = V[i,,], Ft = Ft, Gt = Gt, delta = delta)

    Wt = make_Wt(aux$C[N,,], delta_pred) #aux$C[N,,] * (1 - delta_pred) / delta_pred
    at = Gt %*% aux$m[N,]
    Rt = Gt %*% aux$C[N,,] %*% t(Gt) + Wt
    ft = Ft %*% at
    Qt = Ft %*% Rt %*% t(Ft) + V[i,,]
    At = Rt %*% t(Ft) %*% solve(Qt)
    Ct = Rt - At %*% Ft %*% Rt   ## second moment


    sim[i,1,] <- MASS::mvrnorm(1, ft, Qt)

    #### verificar entradas de lower e upper

    if(h > 1) for(k in 2:h){
      Wt = Ct #make_Wt(Ct, delta_pred)#Ct #* (1 - delta_pred) / delta_pred ## Confirmar essa linha
      at = Gt %*% at
      Rt = Gt %*% Rt %*% t(Gt) + Wt
      ft = Ft %*% at
      Qt = Ft %*% Rt %*% t(Ft) + V[i]
      At = Rt %*% t(Ft) %*% solve(Qt)
      Ct = Rt - At %*% Ft %*% Rt   ## second moment

      sim[i,k,] <- MASS::mvrnorm(1, ft, Qt)

    }
  }

  qx_sim = exp(sim)
  qx_sim[qx_sim < 0] = 0
  
  return(qx_sim)
}



