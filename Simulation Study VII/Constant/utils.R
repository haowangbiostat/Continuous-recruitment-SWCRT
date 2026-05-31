library(callr)
library(clubSandwich)
library(glmmTMB)
library(lmerTest)
library(MASS)
library(tidyverse)
source('contGEE_BCV2_ED.R')

draw_unit <- function(dist,
                      K,
                      norm_rate = 1,
                      exp_rate  = 1.5) {
  
  raw <- switch(dist,
                "uniform"     = runif(K, 0, 1),
                "normal"      = rnorm(K, mean = 0, sd = norm_rate),
                "exponential" = rexp(K,  rate = exp_rate))
  if (dist != "uniform") {
    rng <- range(raw)
    raw <- (raw - rng[1]) / (rng[2] - rng[1])
  }
  pmax(raw, .Machine$double.eps)
}

generate_df <- function(
  I, # number of cluster
  J, # number of period
  K_control = 25,
  K_treatment = 75,
  tau_epsilon_sq, # individual squared error
  cac, # cluster autocorrelation
  wpicc, # within-period ICC
  wpicc_trt, # wpicc in treatment
  delta, # constant treatment effect
  period_effect,
  RI_exist,
  norm_rate = 1,
  exp_rate = 1.5
){
  Q <- J - 1
  I_q <- I / Q
  design <- matrix(data = 0, nrow = Q, ncol = J)
  for(i in 1 : Q){
    design[i, (i + 1) : J] <- 1
  }
  design <- design %x% rep(1, I_q)
  
  tau_gamma_sq <- tau_epsilon_sq * wpicc / (1 - wpicc)
  
  rows <- vector("list", I * J)
  rowid <- 1
  id_counter <- 1L
  
  for (i in seq_len(I)) {
    for (j in seq_len(J)) {
      
      trt_current <- design[i, j]
      K_current <- ifelse(trt_current == 1, K_treatment, K_control)
      dist_use  <- if (trt_current == 1) {
        sample(c("uniform","normal","exponential"), 1)
      } else {
        "uniform"
      }
      
      t_local <- draw_unit(dist_use, K_current, norm_rate, exp_rate) + (j - 1)
      
      eps_local <- rnorm(K_current, 0, sqrt(tau_epsilon_sq))
      
      rows[[rowid]] <- data.frame(
        out_cont_1 = eps_local,
        trt = trt_current,
        id_cluster = as.factor(i),
        time = as.factor(j),
        t_ijk = as.factor(t_local),
        id_individual = seq(id_counter, length.out = K_current)
      )
      
      id_counter <- id_counter + K_current
      rowid <- rowid + 1
    }
  }
  
  df <- dplyr::bind_rows(rows)
  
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
get_rve <- function(m1, m2, m3, data, I, J, K_control, K_treatment){
  rob_e_cr0 <- unname(sqrt(diag(clubSandwich::vcovCR(m1, type = "CR0")))[2])
  rob_ne_cr0 <- unname(sqrt(diag(clubSandwich::vcovCR(m2, type = "CR0")))[2])
  rob_e_cr3 <- unname(sqrt(diag(clubSandwich::vcovCR(m1, type = "CR3")))[2])
  rob_ne_cr3 <- unname(sqrt(diag(clubSandwich::vcovCR(m2, type = "CR3")))[2])
  
  V_AR_un <- VarCorr(m3)
  
  Q <- J - 1
  I_q <- I / Q
  design <- matrix(0, nrow = Q, ncol = J)
  for (i in 1:Q) design[i, (i + 1):J] <- 1
  design <- design %x% rep(1, I_q)
  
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
    mv <- ifelse(as.vector(t(design)) == 1,
                 K_treatment,
                 K_control)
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