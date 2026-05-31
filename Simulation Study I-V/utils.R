library(callr)
library(clubSandwich)
library(glmmTMB)
library(lmerTest)
library(MASS)
library(tidyverse)
source('contGEE_BCV2_ED.R')

t_generator <- function(pattern = c("uniform",
                                    "cluster_mixed",
                                    "cluster_period_mixed"),
                        I, J, K,
                        norm_rate = 1,
                        exp_rate = 1.5) {
  pattern <- match.arg(pattern)
  
  draw_unit <- function(dist, K, norm_rate, exp_rate) {
    raw <- switch(dist,
                  "uniform" = runif(K, 0, 1),
                  "normal" = rnorm(K, mean = 0, sd = norm_rate),
                  "exponential" = rexp(K, rate = exp_rate))
    if (dist != "uniform") {
      rng <- range(raw)
      raw <- (raw - rng[1]) / (rng[2] - rng[1])
    }
    
    mach_eps  <- .Machine$double.eps
    raw  <- pmax(raw,  mach_eps)
    
    raw
  }
  
  t_vec <- numeric(I * J * K)
  idx   <- 1
  
  for (i in seq_len(I)) {
    if (pattern == "cluster_mixed") {
      dist_cluster <- sample(c("uniform", "normal", "exponential"), 1)
    }
    
    for (j in seq_len(J)) {
      if (pattern == "cluster_period_mixed") {
        dist_cp <- sample(c("uniform", "normal", "exponential"), 1)
      }
      
      dist_use <- switch(pattern,
                         "uniform" = "uniform",
                         "cluster_mixed" = dist_cluster,
                         "cluster_period_mixed" = dist_cp
      )
      
      t_local <- draw_unit(dist_use, K, norm_rate, exp_rate) + (j - 1)
      t_vec[idx + seq_len(K) - 1] <- t_local
      idx <- idx + K
    }
  }
  
  as.factor(t_vec)
}

generate_df <- function(
  I, # number of cluster
  J, # number of period
  K, # number of individuals per cluster-period
  tau_epsilon_sq, # individual squared error
  cac, # cluster autocorrelation
  wpicc, # within-period ICC
  wpicc_trt, # wpicc in treatment
  delta, # constant treatment effect
  period_effect,
  recruitment_pattern,
  RI_exist
){
  Q <- J - 1
  I_q <- I / Q
  design <- matrix(data = 0, nrow = Q, ncol = J)
  for(i in 1 : Q){
    design[i, (i + 1) : J] <- 1
  }
  design <- design %x% rep(1, I_q)
  
  tau_gamma_sq <- tau_epsilon_sq * wpicc / (1 - wpicc)
  
  epsilon <- rnorm(n = I * J * K, mean = 0, 
             sd = sqrt(tau_epsilon_sq))
  
  Yijk <- c()
  for (i in 1 : I) {
    for (j in 1 : J) {
      for (k in 1 : K) {
        l <- (i - 1) * J * K + (j - 1) * K + k
        Yijk[l] <- epsilon[l]
      }
    }
  }
  
  vec_design <- as.vector(kronecker(as.vector(t(design)), 
                              matrix(rep(1, K), ncol = 1)))
  vec_cluster <- as.factor(rep(1 : I, each = J * K))
  vec_period <- as.factor(rep(1 : J, each = K, times = I))
  vec_id <- as.factor(seq(1, I * J * K, by = 1))
  
  vec_M <- t_generator(recruitment_pattern, I, J, K)
  
  df <- data.frame(
    out_cont_1 = Yijk,
    trt = vec_design,
    id_cluster = vec_cluster,
    time = vec_period,
    t_ijk = vec_M,
    id_individual = vec_id
  )
  
  cluster_list <- split(df, df$id_cluster)
  
  gammas <- do.call(rbind, lapply(cluster_list, function(cluster_data) {
    t_cont_values <- as.numeric(as.character(cluster_data$t_ijk))
    t_diff <- outer(t_cont_values, t_cont_values, 
                    FUN = function(x, y) abs(x - y))
    corr_matrix <- cac ^ t_diff
    cov_matrix <- tau_gamma_sq * corr_matrix
    gamma_values <- mvrnorm(n = 1, mu = rep(0, length(t_cont_values)), 
                            Sigma = cov_matrix)
    data.frame(id_cluster = cluster_data$id_cluster, 
               t_ijk = cluster_data$t_ijk, 
               id_individual = cluster_data$id_individual, 
               gamma.var = gamma_values)
  }))
  
  df <- df %>%
    left_join(gammas, by = c("id_cluster", "t_ijk", "id_individual"))
  
  if (period_effect == "discrete") {
    df$out_cont_1 <- df$out_cont_1 + df$gamma.var + 
      0.5 * as.numeric(as.character(df$time))^2 / J
  } else if (period_effect == "continuous") {
    df$out_cont_1 <- df$out_cont_1 + df$gamma.var + 
      0.5 * as.numeric(as.character(df$t_ijk))^2 / J + 
      sin(6 * pi * as.numeric(as.character(df$t_ijk))) / J
  }
  
  if (RI_exist == TRUE) {
    # tau_upsilon_sq
    tau_upsilon_sq <- (wpicc_trt * (tau_gamma_sq + tau_epsilon_sq) - 
                         tau_gamma_sq) / (1 - wpicc_trt)
    
    random_trt <- rnorm(n = I, mean = 0, sd = sqrt(tau_upsilon_sq))
    
    df <- df %>%
      mutate(out_cont_1 = out_cont_1 + (0 + random_trt[id_cluster]) * trt)
  }
  
  return(df)
}

# calculate naive variance estimators
get_nve <- function(m1, m2, m3){
  nai_e <- sqrt(vcov(m1)[2, 2])
  nai_ne <- sqrt(vcov(m2)[2, 2])
  nai_dtd <- sqrt(vcov(m3)$cond[2, 2])
  return(c(nai_e, nai_ne, nai_dtd))
}

# calculate robust variance estimators
get_rve <- function(m1, m2, m3, data, I, J, K){
  rob_e_cr0 <- unname(sqrt(diag(clubSandwich::vcovCR(m1, type = "CR0")))[2])
  rob_ne_cr0 <- unname(sqrt(diag(clubSandwich::vcovCR(m2, type = "CR0")))[2])
  rob_e_cr3 <- unname(sqrt(diag(clubSandwich::vcovCR(m1, type = "CR3")))[2])
  rob_ne_cr3 <- unname(sqrt(diag(clubSandwich::vcovCR(m2, type = "CR3")))[2])
  
  V_AR_un <- VarCorr(m3)
  
  results <- contGEEBCV(
    y = data$out_cont_1, 
    X = model.matrix(~ trt + time, data = data), 
    beta = as.numeric(summary(m3)$coefficients$cond[, 1]), 
    tau = round(V_AR_un$cond$id_cluster[1,1] / 
                  sum(V_AR_un$cond$id_cluster[1,1], 
                      (attr(V_AR_un$cond, "sc"))^2), 8), 
    rho = round(attr(V_AR_un$cond$id_cluster, "correlation")[1, 2], 8), 
    phi = var(data$out_cont_1), 
    id = data$id_cluster, 
    t = J, 
    mv = rep(K, I * J)
  )
  
  rob_dtd <- sqrt(results$robust[2, 2])
  rob_dtd_MD <- sqrt(results$varMD[2, 2])
  
  return(c(rob_e_cr0, rob_ne_cr0, rob_dtd, rob_e_cr3, rob_ne_cr3, rob_dtd_MD))
}

# calculate Abias
get_abias <- function(m1, m2, m3, theta){
  Abias_e <- abs(unname(fixef(m1)[2]) - theta)
  Abias_ne <- abs(unname(fixef(m2)[2]) - theta)
  Abias_dtd <- abs(unname(fixef(m3)$cond[2]) - theta)
  return(c(Abias_e, Abias_ne, Abias_dtd))
}

# get estimate
get_est <- function(m1, m2, m3){
  est_e <- unname(fixef(m1)[2])
  est_ne <- unname(fixef(m2)[2])
  est_dtd <- unname(fixef(m3)$cond[2])
  return(c(est_e, est_ne, est_dtd))
}

# check convergence
get_convergence <- function(m1, m2, m3){
  con_e <- ifelse(is.null(m1@optinfo$conv$lme4$code), 1, 0)
  con_ne <- ifelse(is.null(m2@optinfo$conv$lme4$code), 1, 0)
  con_dtd <- ifelse(m3$fit$convergence == 0, 1, 0)
  return(c(con_e, con_ne, con_dtd))
}