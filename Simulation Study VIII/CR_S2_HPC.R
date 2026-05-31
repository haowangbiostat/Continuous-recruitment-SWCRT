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

library(callr)
library(clubSandwich)
library(glmmTMB)
library(lmerTest)
library(MASS)
library(tidyverse)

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
library(glmmrBase)

# --------------------------------------------------------------
# SLURM array task handling
# --------------------------------------------------------------
task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID")
if (task_id == "") task_id <- "1"
sim_id <- as.numeric(task_id)
seed   <- sim_id

# --------------------------------------------------------------
# Output directory (adjust path as needed)
# --------------------------------------------------------------
output_dir <- "results"
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

set.seed(seed)
print(paste("Running simulation", sim_id, "with seed", seed))

# --------------------------------------------------------------
# Parameters
# --------------------------------------------------------------
I <- 32
J <- 5
K <- 50
tau_epsilon_sq <- 1
cac            <- 0.5
wpicc          <- 0.01
wpicc_trt      <- 0.1
delta          <- 0

# --------------------------------------------------------------
# CTD-specific extractors (confirmed API)
# --------------------------------------------------------------
get_est_ctd <- function(fit) unname(coef(fit)[2])
get_naive_se_ctd <- function(fit) sqrt(vcov(fit)[2, 2])
get_abias_ctd <- function(fit, theta) abs(get_est_ctd(fit) - theta)
get_convergence_ctd <- function(fit) as.integer(isTRUE(fit$converged))

# --------------------------------------------------------------
# Generate data
# --------------------------------------------------------------
data <- generate_df(
  I = I, J = J, K = K,
  tau_epsilon_sq = tau_epsilon_sq,
  cac = cac, wpicc = wpicc, wpicc_trt = wpicc_trt,
  delta = delta,
  period_effect       = "continuous",
  recruitment_pattern = "cluster_period_mixed",
  RI_exist            = TRUE
)

# Prepare numeric time for CTD (generate_df stores t_ijk as factor)
data$t_ijk_num <- as.numeric(as.character(data$t_ijk))

# ==============================================================
# Fit original three models (EXCH, NE, DTD)
# ==============================================================
results_3 <- NULL

tryCatch({
  
  time_e <- system.time({
    fit_e <- lmerTest::lmer(out_cont_1 ~ trt + time + (1 | id_cluster),
                            data = data)
  })["elapsed"]
  
  time_ne <- system.time({
    fit_ne <- lmerTest::lmer(out_cont_1 ~ trt + time + (1 | id_cluster) +
                               (1 | time:id_cluster), data = data)
  })["elapsed"]
  
  time_dtd <- system.time({
    fit_dtd <- glmmTMB::glmmTMB(out_cont_1 ~ trt + time +
                                  ar1(time + 0 | id_cluster),
                                REML = TRUE, data = data, family = gaussian)
  })["elapsed"]
  
  # Extractors (unchanged from Code in File)
  estimates_3      <- get_est(fit_e, fit_ne, fit_dtd)
  abias_3          <- get_abias(fit_e, fit_ne, fit_dtd, delta)
  naive_ses_3      <- get_nve(fit_e, fit_ne, fit_dtd)
  robust_temp      <- get_rve(fit_e, fit_ne, fit_dtd, data, I, J, K)
  robust_ses_3       <- robust_temp[1:3]
  robust_ses_corr_3  <- robust_temp[4:6]
  convergence_3    <- get_convergence(fit_e, fit_ne, fit_dtd)
  
  # Coverage (I-2 d.f., same as original)
  naive_cov_3 <- robust_cov_3 <- robust_cov_corr_3 <- numeric(3)
  for (idx in 1:3) {
    nl <- estimates_3[idx] - qt(0.975, I - 2) * naive_ses_3[idx]
    nu <- estimates_3[idx] + qt(0.975, I - 2) * naive_ses_3[idx]
    naive_cov_3[idx] <- ifelse(delta > nl & delta < nu, 1, 0) * 100
    
    rl <- estimates_3[idx] - qt(0.975, I - 2) * robust_ses_3[idx]
    ru <- estimates_3[idx] + qt(0.975, I - 2) * robust_ses_3[idx]
    robust_cov_3[idx] <- ifelse(delta > rl & delta < ru, 1, 0) * 100
    
    rcl <- estimates_3[idx] - qt(0.975, I - 2) * robust_ses_corr_3[idx]
    rcu <- estimates_3[idx] + qt(0.975, I - 2) * robust_ses_corr_3[idx]
    robust_cov_corr_3[idx] <- ifelse(delta > rcl & delta < rcu, 1, 0) * 100
  }
  
  results_3 <- data.frame(
    model            = c("e", "ne", "dtd"),
    treatment_effect = estimates_3,
    Abias            = abias_3,
    naive_se         = naive_ses_3,
    robust_se        = robust_ses_3,
    robust_se_corr   = robust_ses_corr_3,
    naive_coverage   = naive_cov_3,
    robust_coverage  = robust_cov_3,
    robust_coverage_corr = robust_cov_corr_3,
    convergence      = convergence_3,
    fit_time         = c(time_e, time_ne, time_dtd),
    status           = "success",
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
  
  rm(fit_e, fit_ne, fit_dtd)
  
}, error = function(e) {
  warning(sprintf("Sim %d: EXCH/NE/DTD failed: %s", sim_id, e$message))
  results_3 <<- data.frame(
    model            = c("e", "ne", "dtd"),
    treatment_effect = NA_real_,
    Abias            = NA_real_,
    naive_se         = NA_real_,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = NA_real_,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = NA_integer_,
    fit_time         = NA_real_,
    status           = paste0("error: ", e$message),
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
})

# ==============================================================
# Fit CTD model (glmmrBase)
# ==============================================================
results_ctd <- NULL

tryCatch({
  
  time_ctd <- system.time({
    mod_ctd <- Model$new(
      formula = out_cont_1 ~ trt + factor(time) +
        (1 | gr(id_cluster) * fexp0(t_ijk_num)),
      data    = data,
      family  = gaussian()
    )
    fit_ctd <- mod_ctd$fit()
  })["elapsed"]
  
  ctd_est        <- get_est_ctd(fit_ctd)
  ctd_naive_se   <- get_naive_se_ctd(fit_ctd)
  ctd_abias      <- get_abias_ctd(fit_ctd, delta)
  ctd_conv       <- get_convergence_ctd(fit_ctd)
  
  ctd_nl <- ctd_est - qt(0.975, I - 2) * ctd_naive_se
  ctd_nu <- ctd_est + qt(0.975, I - 2) * ctd_naive_se
  ctd_naive_cov <- ifelse(delta > ctd_nl & delta < ctd_nu, 1, 0) * 100
  
  results_ctd <- data.frame(
    model            = "ctd",
    treatment_effect = ctd_est,
    Abias            = ctd_abias,
    naive_se         = ctd_naive_se,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = ctd_naive_cov,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = ctd_conv,
    fit_time         = time_ctd,
    status           = "success",
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
  
  rm(mod_ctd, fit_ctd)
  
}, error = function(e) {
  warning(sprintf("Sim %d: CTD failed: %s", sim_id, e$message))
  results_ctd <<- data.frame(
    model            = "ctd",
    treatment_effect = NA_real_,
    Abias            = NA_real_,
    naive_se         = NA_real_,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = NA_real_,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = NA_integer_,
    fit_time         = NA_real_,
    status           = paste0("error: ", e$message),
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
})

results_ctd_cont <- NULL

tryCatch({
  
  time_ctd_cont <- system.time({
    mod_ctd_cont <- Model$new(
      formula = out_cont_1 ~ trt + t_ijk_num +
        (1 | gr(id_cluster) * fexp0(t_ijk_num)),
      data    = data,
      family  = gaussian()
    )
    fit_ctd_cont <- mod_ctd_cont$fit()
  })["elapsed"]
  
  ctd_cont_est      <- get_est_ctd(fit_ctd_cont)
  ctd_cont_naive_se <- get_naive_se_ctd(fit_ctd_cont)
  ctd_cont_abias    <- get_abias_ctd(fit_ctd_cont, delta)
  ctd_cont_conv     <- get_convergence_ctd(fit_ctd_cont)
  
  ctd_cont_nl <- ctd_cont_est - qt(0.975, I - 2) * ctd_cont_naive_se
  ctd_cont_nu <- ctd_cont_est + qt(0.975, I - 2) * ctd_cont_naive_se
  ctd_cont_naive_cov <- ifelse(delta > ctd_cont_nl & delta < ctd_cont_nu, 1, 0) * 100
  
  results_ctd_cont <- data.frame(
    model            = "ctd_cont",
    treatment_effect = ctd_cont_est,
    Abias            = ctd_cont_abias,
    naive_se         = ctd_cont_naive_se,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = ctd_cont_naive_cov,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = ctd_cont_conv,
    fit_time         = time_ctd_cont,
    status           = "success",
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
  
  rm(mod_ctd_cont, fit_ctd_cont)
  
}, error = function(e) {
  warning(sprintf("Sim %d: CTD (continuous time) failed: %s", sim_id, e$message))
  results_ctd_cont <<- data.frame(
    model            = "ctd_cont",
    treatment_effect = NA_real_,
    Abias            = NA_real_,
    naive_se         = NA_real_,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = NA_real_,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = NA_integer_,
    fit_time         = NA_real_,
    status           = paste0("error: ", e$message),
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
})

results_ctd_poly <- NULL

tryCatch({
  
  # orthogonal degree-2 polynomial basis in continuous time
  poly_basis <- poly(data$t_ijk_num, 2)
  data$t_poly1 <- poly_basis[, 1]
  data$t_poly2 <- poly_basis[, 2]
  
  time_ctd_poly <- system.time({
    mod_ctd_poly <- Model$new(
      formula = out_cont_1 ~ trt + t_poly1 + t_poly2 +
        (1 | gr(id_cluster) * fexp0(t_ijk_num)),
      data    = data,
      family  = gaussian()
    )
    fit_ctd_poly <- mod_ctd_poly$fit()
  })["elapsed"]
  
  ctd_poly_est      <- get_est_ctd(fit_ctd_poly)
  ctd_poly_naive_se <- get_naive_se_ctd(fit_ctd_poly)
  ctd_poly_abias    <- get_abias_ctd(fit_ctd_poly, delta)
  ctd_poly_conv     <- get_convergence_ctd(fit_ctd_poly)
  
  ctd_poly_nl <- ctd_poly_est - qt(0.975, I - 2) * ctd_poly_naive_se
  ctd_poly_nu <- ctd_poly_est + qt(0.975, I - 2) * ctd_poly_naive_se
  ctd_poly_naive_cov <- ifelse(delta > ctd_poly_nl & delta < ctd_poly_nu, 1, 0) * 100
  
  results_ctd_poly <- data.frame(
    model            = "ctd_poly",
    treatment_effect = ctd_poly_est,
    Abias            = ctd_poly_abias,
    naive_se         = ctd_poly_naive_se,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = ctd_poly_naive_cov,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = ctd_poly_conv,
    fit_time         = time_ctd_poly,
    status           = "success",
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
  
  rm(mod_ctd_poly, fit_ctd_poly)
  
}, error = function(e) {
  warning(sprintf("Sim %d: CTD (poly time) failed: %s", sim_id, e$message))
  results_ctd_poly <<- data.frame(
    model            = "ctd_poly",
    treatment_effect = NA_real_,
    Abias            = NA_real_,
    naive_se         = NA_real_,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = NA_real_,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = NA_integer_,
    fit_time         = NA_real_,
    status           = paste0("error: ", e$message),
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
})

results_ctd_oracle <- NULL

tryCatch({
  
  data$t_quad <- data$t_ijk_num^2
  data$t_sin  <- sin(6 * pi * data$t_ijk_num)
  
  time_ctd_oracle <- system.time({
    mod_ctd_oracle <- Model$new(
      formula = out_cont_1 ~ trt + t_quad + t_sin +
        (1 | gr(id_cluster) * fexp0(t_ijk_num)),
      data    = data,
      family  = gaussian()
    )
    fit_ctd_oracle <- mod_ctd_oracle$fit()
  })["elapsed"]
  
  ctd_oracle_est      <- get_est_ctd(fit_ctd_oracle)
  ctd_oracle_naive_se <- get_naive_se_ctd(fit_ctd_oracle)
  ctd_oracle_abias    <- get_abias_ctd(fit_ctd_oracle, delta)
  ctd_oracle_conv     <- get_convergence_ctd(fit_ctd_oracle)
  
  ctd_oracle_nl <- ctd_oracle_est - qt(0.975, I - 2) * ctd_oracle_naive_se
  ctd_oracle_nu <- ctd_oracle_est + qt(0.975, I - 2) * ctd_oracle_naive_se
  ctd_oracle_naive_cov <- ifelse(delta > ctd_oracle_nl & delta < ctd_oracle_nu, 1, 0) * 100
  
  results_ctd_oracle <- data.frame(
    model            = "ctd_oracle",
    treatment_effect = ctd_oracle_est,
    Abias            = ctd_oracle_abias,
    naive_se         = ctd_oracle_naive_se,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = ctd_oracle_naive_cov,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = ctd_oracle_conv,
    fit_time         = time_ctd_oracle,
    status           = "success",
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
  
  rm(mod_ctd_oracle, fit_ctd_oracle)
  
}, error = function(e) {
  warning(sprintf("Sim %d: CTD (oracle time) failed: %s", sim_id, e$message))
  results_ctd_oracle <<- data.frame(
    model            = "ctd_oracle",
    treatment_effect = NA_real_, Abias = NA_real_, naive_se = NA_real_,
    robust_se = NA_real_, robust_se_corr = NA_real_,
    naive_coverage = NA_real_, robust_coverage = NA_real_,
    robust_coverage_corr = NA_real_, convergence = NA_integer_,
    fit_time = NA_real_, status = paste0("error: ", e$message),
    stringsAsFactors = FALSE, row.names = NULL
  )
})

results_ctd_ns <- NULL

tryCatch({
  
  library(splines)
  ns_basis <- ns(data$t_ijk_num, df = 4)
  data$t_ns1 <- ns_basis[, 1]
  data$t_ns2 <- ns_basis[, 2]
  data$t_ns3 <- ns_basis[, 3]
  data$t_ns4 <- ns_basis[, 4]
  
  time_ctd_ns <- system.time({
    mod_ctd_ns <- Model$new(
      formula = out_cont_1 ~ trt + t_ns1 + t_ns2 + t_ns3 + t_ns4 +
        (1 | gr(id_cluster) * fexp0(t_ijk_num)),
      data    = data,
      family  = gaussian()
    )
    fit_ctd_ns <- mod_ctd_ns$fit()
  })["elapsed"]
  
  ctd_ns_est      <- get_est_ctd(fit_ctd_ns)
  ctd_ns_naive_se <- get_naive_se_ctd(fit_ctd_ns)
  ctd_ns_abias    <- get_abias_ctd(fit_ctd_ns, delta)
  ctd_ns_conv     <- get_convergence_ctd(fit_ctd_ns)
  
  ctd_ns_nl <- ctd_ns_est - qt(0.975, I - 2) * ctd_ns_naive_se
  ctd_ns_nu <- ctd_ns_est + qt(0.975, I - 2) * ctd_ns_naive_se
  ctd_ns_naive_cov <- ifelse(delta > ctd_ns_nl & delta < ctd_ns_nu, 1, 0) * 100
  
  results_ctd_ns <- data.frame(
    model            = "ctd_ns",
    treatment_effect = ctd_ns_est,
    Abias            = ctd_ns_abias,
    naive_se         = ctd_ns_naive_se,
    robust_se        = NA_real_,
    robust_se_corr   = NA_real_,
    naive_coverage   = ctd_ns_naive_cov,
    robust_coverage  = NA_real_,
    robust_coverage_corr = NA_real_,
    convergence      = ctd_ns_conv,
    fit_time         = time_ctd_ns,
    status           = "success",
    stringsAsFactors = FALSE,
    row.names        = NULL
  )
  
  rm(mod_ctd_ns, fit_ctd_ns)
  
}, error = function(e) {
  warning(sprintf("Sim %d: CTD (ns time) failed: %s", sim_id, e$message))
  results_ctd_ns <<- data.frame(
    model            = "ctd_ns",
    treatment_effect = NA_real_, Abias = NA_real_, naive_se = NA_real_,
    robust_se = NA_real_, robust_se_corr = NA_real_,
    naive_coverage = NA_real_, robust_coverage = NA_real_,
    robust_coverage_corr = NA_real_, convergence = NA_integer_,
    fit_time = NA_real_, status = paste0("error: ", e$message),
    stringsAsFactors = FALSE, row.names = NULL
  )
})

# ==============================================================
# Combine and save
# ==============================================================
results <- rbind(results_3, results_ctd, results_ctd_cont, results_ctd_poly,
                 results_ctd_oracle, results_ctd_ns)
results$simulation <- sim_id

sim_results <- list(
  results       = results,
  simulation_id = sim_id,
  seed          = seed,
  params        = list(
    I = I, J = J, K = K,
    tau_epsilon_sq = tau_epsilon_sq,
    cac = cac, wpicc = wpicc,
    wpicc_trt = wpicc_trt, delta = delta,
    period_effect       = "continuous",
    recruitment_pattern = "cluster_period_mixed",
    RI_exist            = TRUE
  )
)

filename <- file.path(output_dir, sprintf("sim_results_seed_%04d.rds", seed))
saveRDS(sim_results, file = filename)

gc(verbose = FALSE)
print(paste("Simulation", sim_id, "finished and saved to", filename))