library(callr)
library(clubSandwich)
library(glmmTMB)
library(lmerTest)
library(MASS)
library(tidyverse)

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
    tau_epsilon_sq, # individual squared error
    cac, # cluster autocorrelation
    wpicc, # within-period ICC
    wpicc_trt, # wpicc in treatment
    delta, # constant treatment effect
    period_effect,
    RI_exist,
    norm_rate = 1,
    exp_rate = 1.5,
    seed
){
  set.seed(seed)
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
      
      if (trt_current == 0) {
        K_current <- K_control
      } else {
        sequence_num <- ceiling(i / I_q)
        exposure_time <- j - sequence_num
        
        K_current <- switch(as.character(exposure_time),
                            "1" = 50,
                            "2" = 75,
                            "3" = 100,
                            "4" = 125,
                            125)
      }
      
      dist_use  <- if (trt_current == 1) {
        # sample(c("uniform","normal","exponential"), 1)
        "uniform"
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
get_rve <- function(m1, m2, m3, data, I, J, K_control){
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
  
  mv <- numeric(I * J)
  idx <- 1
  for (i in 1:I) {
    for (j in 1:J) {
      if (design[i, j] == 0) {
        mv[idx] <- K_control  # 25 for control
      } else {
        sequence_num <- ceiling(i / I_q)
        exposure_time <- j - sequence_num
        
        mv[idx] <- switch(as.character(exposure_time),
                          "1" = 50,
                          "2" = 75,
                          "3" = 100,
                          "4" = 125,
                          125)
      }
      idx <- idx + 1
    }
  }
  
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
    mv <- mv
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

########################################
# continuous outcome GEE
# Bias-corrected Variance
########################################

########################################
# Input
# y: N by 1 vector of outcomes
# X: N by p design matrix (including intercept)
# beta: p by 1 mean model parameter estimates
# tau: 1 by 1 within-period correlation parameter estimate
# rho: 1 by 1 decay correlation parameter estimate
# phi: 1 by 1 dispersion parameter estimate
# id: N by 1 cluster indicator
# t: period
# mv: vector of cluster-period sizes
########################################

contGEEBCV=function(y,X,beta,tau,rho,phi,id,t,mv){
  
  # Creates two vectors that have the start and end points for each cluster
  BEGINEND=function(n){
    last=cumsum(n)
    first=last-n+1
    return(cbind(first,last))
  }
  
  # Calculate the inverse for symmetric and positive finite matrix
  FINDINV=function(A){
    require(MASS)
    AHALF=chol(A)
    GINV=ginv(AHALF)
    AINV=tcrossprod(GINV)
    return(AINV)
  }
  
  # Generate exponential decay correlation
  ed <- function(ni, t, tau, rho){
    Ni <- sum(ni)
    R<-matrix(0,Ni,Ni)
    id<-BEGINEND(ni)
    for(j in 1:(t-1)){
      row=col=(id[j,1]:id[j,2])
      R[row,col]=(1-tau)*diag(ni[j])+tau*matrix(1,ni[j],ni[j])
      for(k in (j+1):t){
        col=(id[k,1]:id[k,2])
        R[row,col]=tau * rho^(abs(k-j))
      }
    }
    row=col=(id[t,1]:id[t,2])
    R[row,col]=(1-tau)*diag(ni[t])+tau*matrix(1,ni[t],ni[t])
    R[lower.tri(R)] = t(R)[lower.tri(R)]
    
    return(R)
  }
  
  # Score function
  SCORE=function(beta,tau,rho,phi,y,X,n,p,t,mv){
    U=rep(0,p)
    UUtran=Ustar=matrix(0,p,p)
    locx=BEGINEND(n)
    
    for(i in 1:length(n)){
      X_c=X[locx[i,1]:locx[i,2],,drop=FALSE]
      y_c=y[locx[i,1]:locx[i,2]]
      
      U_c=rep(0,p)
      Ustar_c=matrix(0,p,p)
      mu_c=X_c%*%beta
      
      C=X_c
      A=y_c-mu_c
      
      mviv <- mv[(t*i-(t-1)):(t*i)]
      R <- ed(mviv, t, tau, rho)
      INVR=solve(R)
      INVB=INVR/phi
      
      U_c=t(C)%*%INVB%*%A
      UUtran_c=tcrossprod(U_c)
      Ustar_c=t(C)%*%INVB%*%C
      U=U+U_c
      UUtran=UUtran+UUtran_c
      Ustar=Ustar+Ustar_c
    }
    return(list(U=U,UUtran=UUtran,Ustar=Ustar))
  }
  
  # Compute (A - mm`)^{-1}c without performing the inverse directly
  INVBIG=function(ainvc,ainvm,m,c,start,end){
    for(i in start:end){
      b=ainvm[,i]
      bt=t(b)
      btm=bt%*%m
      btmi=btm[,i]
      gam=1-btmi
      bg=b/gam
      ainvc=ainvc+bg%*%(bt%*%c)
      if(i<end){
        ainvm=ainvm+bg%*%btm
      }
    }
    return(ainvc)
  }
  
  # Creates bias-corrected covariance matrix of beta
  p=ncol(X)
  n=as.numeric(table(id))
  SCORE_RES=SCORE(beta,tau,rho,phi,y,X,n,p,t,mv)
  U=SCORE_RES$U
  UUtran=SCORE_RES$UUtran
  Ustar=SCORE_RES$Ustar
  
  # Naive or Model-based estimator
  naive=FINDINV(Ustar)
  
  # BC0 or usual Sandwich estimator     
  robust=naive%*%UUtran%*%t(naive)
  
  # new commands to compute INV(I - H1)
  eigenRES1=eigen(naive)
  evals1=eigenRES1$values
  evecs1=eigenRES1$vectors
  sqrevals1=sqrt(evals1)
  sqe1=evecs1%*%diag(sqrevals1)
  
  # Bias-corrected variance
  Ustar_c_array=UUtran_c_array=array(0,c(p,p,length(n)))
  UUtran=UUbc=UUbc2=UUbc3=Ustar=matrix(0,p,p)
  
  locx=BEGINEND(n)
  
  for(i in 1:length(n)){
    X_c=X[locx[i,1]:locx[i,2],,drop=FALSE]
    y_c=y[locx[i,1]:locx[i,2]]
    mu_c=X_c%*%beta
    
    U_i=U_c=rep(0,p)
    Ustar_c=matrix(0,p,p)
    
    # commands for beta
    C=X_c
    A=y_c-mu_c
    
    mviv <- mv[(t*i-(t-1)):(t*i)]
    R <- ed(mviv, t, tau, rho)
    INVR=solve(R)
    INVB=INVR/phi
    U_i=t(C)%*%INVB%*%A
    
    # commands for generalized inverse - beta
    ai1=INVB
    mm1=C%*%sqe1
    ai1A=ai1%*%A
    ai1m1=ai1%*%mm1
    ai1A=INVBIG(ai1A,ai1m1,mm1,A,1,p)
    U_c=t(C)%*%ai1A
    
    Ustar_c=t(C)%*%INVB%*%C
    Ustar=Ustar+Ustar_c
    UUtran_c=tcrossprod(U_i)
    UUtran=UUtran+UUtran_c
    UUbc_c=tcrossprod(U_c)
    UUbc=UUbc+UUbc_c
    UUbc_ic=tcrossprod(U_c,U_i)
    UUbc2=UUbc2+UUbc_ic
    
    Ustar_c_array[,,i]=Ustar_c
    UUtran_c_array[,,i]=UUtran_c
  }
  
  # calculating adjustment factor for BC3
  # for(i in 1:length(n)){      
  #   Hi=diag(1/sqrt(1-pmin(0.75,c(diag(Ustar_c_array[,,i]%*%naive)))))
  #   UUbc3=UUbc3+Hi%*%UUtran_c_array[,,i]%*%Hi
  # }
  
  # BC1 or Variance estimator due to Kauermann and Carroll (2001);
  varKC=naive%*%(UUbc2+t(UUbc2))%*%t(naive)/2
  
  # BC2 or Variance estimator due to Mancl and DeRouen (2001);
  varMD=naive%*%UUbc%*%t(naive)
  
  # BC3 or Variance estimator due to Fay and Graubard (2001);
  # varFG=naive%*%UUbc3%*%t(naive)
  
  ########################################
  # Output
  # naive: naive or model-based var
  # robust: robust sandwich var
  # varMD: bias-corrected sandwich var due to Mancl and DeRouen (2001)
  # varKC: bias-corrected sandwich var due to Kauermann and Carroll (2001)
  # varFG: bias-corrected sandwich var due to Fay and Graubard (2001)
  ########################################
  return(list(naive=naive,robust=robust,varMD=varMD,varKC=varKC))
}

task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID")
if (task_id == "") {
  task_id <- "1"
}
sim_id <- as.numeric(task_id)

# Setup parameters
I <- 96
J <- 5
K_control <- 25
tau_epsilon_sq <- 1
cac <- 0.5
wpicc <- 0.01
wpicc_trt <- 0.1
delta <- 0

seed <- sim_id

output_dir <- "/vast/palmer/scratch/li_fan/hw575/CR_sim/s1"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(seed)
print(paste("Running simulation", sim_id, "with seed", seed))

result_sim <- try({
  data <- generate_df(I = I,
                      J = J,
                      K_control,
                      tau_epsilon_sq = tau_epsilon_sq,
                      cac = cac,
                      wpicc = wpicc,
                      wpicc_trt = wpicc_trt,
                      delta = delta,
                      period_effect = "continuous",
                      RI_exist = TRUE,
                      norm_rate = 1,
                      exp_rate = 1.5,
                      seed = seed)
  
  fit_e <- lmerTest::lmer(out_cont_1 ~ trt + time + (1 | id_cluster), 
                          data = data)
  fit_ne <- lmerTest::lmer(out_cont_1 ~ trt + time + (1 | id_cluster) + 
                             (1|time : id_cluster), data = data) 
  fit_dtd <- glmmTMB::glmmTMB(out_cont_1 ~ trt + time + 
                                ar1(time + 0 | id_cluster), 
                              REML = TRUE, data = data, family = gaussian)
  
  naive_se <- get_nve(fit_e, fit_ne, fit_dtd)
  robust_temp <- get_rve(fit_e, fit_ne, fit_dtd, data, I, J, K_control)
  robust_se <- robust_temp[1:3]
  robust_se_corr <- robust_temp[4:6]
  abias <- get_abias(fit_e, fit_ne, fit_dtd, delta)
  treatment_effect <- get_est(fit_e, fit_ne, fit_dtd)
  convergence <- get_convergence(fit_e, fit_ne, fit_dtd)
  
  naive_coverage <- numeric(3)
  robust_coverage <- numeric(3)
  robust_coverage_corr <- numeric(3)
  
  for (model_idx in 1:3) {
    naive_lower <- treatment_effect[model_idx] - qt(0.975, I - 2) * naive_se[model_idx]
    naive_upper <- treatment_effect[model_idx] + qt(0.975, I - 2) * naive_se[model_idx]
    naive_coverage[model_idx] <- ifelse(delta > naive_lower & delta < naive_upper, 1, 0) * 100
    
    robust_lower <- treatment_effect[model_idx] - qt(0.975, I - 2) * robust_se[model_idx]
    robust_upper <- treatment_effect[model_idx] + qt(0.975, I - 2) * robust_se[model_idx]
    robust_coverage[model_idx] <- ifelse(delta > robust_lower & delta < robust_upper, 1, 0) * 100
    
    robust_corr_lower <- treatment_effect[model_idx] - qt(0.975, I - 2) * robust_se_corr[model_idx]
    robust_corr_upper <- treatment_effect[model_idx] + qt(0.975, I - 2) * robust_se_corr[model_idx]
    robust_coverage_corr[model_idx] <- ifelse(delta > robust_corr_lower & delta < robust_corr_upper, 1, 0) * 100
  }
  
  results <- list(
    simulation = sim_id,
    seed = seed,
    treatment_effect = treatment_effect,
    abias = abias,
    naive_se = naive_se,
    robust_se = robust_se,
    robust_se_corr = robust_se_corr,
    naive_coverage = naive_coverage,
    robust_coverage = robust_coverage,
    robust_coverage_corr = robust_coverage_corr,
    convergence = convergence,
    model_names = c("e", "ne", "dtd"),
    success = TRUE
  )
  
}, silent = FALSE)

if (inherits(result_sim, "try-error")) {
  results <- list(
    simulation = sim_id,
    seed = seed,
    error = as.character(result_sim),
    success = FALSE
  )
  cat("Error in simulation", sim_id, "with seed", seed, ":", results$error, "\n")
} else {
  results <- result_sim
}

saveRDS(results, file = file.path(output_dir, paste0("sim_", sim_id, "_seed_", seed, ".rds")))
print(paste("Simulation", sim_id, "finished and saved."))