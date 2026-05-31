source('utils.R')

# setup
I <- 32
J <- 5
K_control <- 25
K_treatment <- 75
tau_epsilon_sq <- 1
cac <- 0.5
wpicc <- 0.01
wpicc_trt <- 0.1
delta <- 0

n_sim <- 2000
initial_seed <- 6001
seeds <- initial_seed:(initial_seed + 2 * n_sim - 1)

temp <- data.frame(simulation = integer(),
                   model = character(),
                   treatment_effect = numeric(),
                   Abias = numeric(),
                   naive_se = numeric(),
                   robust_se = numeric(),
                   naive_coverage = numeric(),
                   robust_coverage = numeric(),
                   convergence = logical(),
                   stringsAsFactors = FALSE)

treatment_effects <- matrix(NA, nrow = n_sim, ncol = 3)
Abias <- matrix(NA, nrow = n_sim, ncol = 3)
naive_ses <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_corr <- matrix(NA, nrow = n_sim, ncol = 3)
naive_coverage <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_corr <- matrix(NA, nrow = n_sim, ncol = 3)
convergence <- matrix(NA, nrow = n_sim, ncol = 3)

colnames(treatment_effects) <- c("e", "ne", "dtd")
colnames(Abias) <- c("e", "ne", "dtd")
colnames(naive_ses) <- c("e", "ne", "dtd")
colnames(robust_ses) <- c("e", "ne", "dtd")
colnames(robust_ses_corr) <- c("e", "ne", "dtd")
colnames(naive_coverage) <- c("e", "ne", "dtd")
colnames(robust_coverage) <- c("e", "ne", "dtd")
colnames(robust_coverage_corr) <- c("e", "ne", "dtd")
colnames(convergence) <- c("e", "ne", "dtd")

sim_count <- 0
seed_count <- 1
batch_size <- 1

while (sim_count < n_sim) {
  set.seed(seeds[seed_count])
  sim <- sim_count + 1
  print(paste("Running simulation", sim, "with seed", seeds[seed_count]))
  
  result_sim <- try({
    data <- generate_df(I = I,
                        J = J,
                        K_control, K_treatment,
                        tau_epsilon_sq = tau_epsilon_sq,
                        cac = cac,
                        wpicc = wpicc,
                        wpicc_trt = wpicc_trt,
                        delta = delta,
                        period_effect = "continuous",
                        RI_exist = TRUE,
                        norm_rate = 1,
                        exp_rate = 1.5
    )
    
    # fit exchangeable model
    fit_e <- lmerTest::lmer(out_cont_1 ~  trt + time + (1 | id_cluster), 
                            data = data)
    # fit nested exchangeable model
    fit_ne <- lmerTest::lmer(out_cont_1 ~  trt + time + (1 | id_cluster) + 
                               (1|time : id_cluster), data = data) 
    # fit discrete-time decay model
    fit_dtd <- glmmTMB::glmmTMB(out_cont_1 ~  trt + time + 
                                  ar1(time + 0 | id_cluster), 
                                REML = TRUE, data = data, family = gaussian)
    
    naive_ses[sim, ] <- get_nve(fit_e , fit_ne, fit_dtd)
    
    robust_temp <- get_rve(fit_e , fit_ne, fit_dtd, data, I, J, K_control, K_treatment)
    robust_ses[sim, ] <- robust_temp[1:3]
    robust_ses_corr[sim, ] <- robust_temp[4:6]
    
    Abias[sim, ] <- get_abias(fit_e , fit_ne, fit_dtd, delta)
    
    treatment_effects[sim, ] <- get_est(fit_e , fit_ne, fit_dtd)
    
    convergence[sim, ] <- get_convergence(fit_e , fit_ne, fit_dtd)
    
    for (model_idx in 1:3) {
      naive_lower = treatment_effects[sim, model_idx] - 
        qt(0.975, I - 2) * naive_ses[sim, model_idx]
      naive_upper = treatment_effects[sim, model_idx] + 
        qt(0.975, I - 2) * naive_ses[sim, model_idx]
      naive_coverage[sim, model_idx] <- ifelse(delta > naive_lower & 
                                                 delta < naive_upper, 1, 0) * 100
      
      robust_lower = treatment_effects[sim, model_idx] - 
        qt(0.975, I - 2) * robust_ses[sim, model_idx]
      robust_upper = treatment_effects[sim, model_idx] + 
        qt(0.975, I - 2) * robust_ses[sim, model_idx]
      robust_coverage[sim, model_idx] <- ifelse(delta > robust_lower & 
                                                  delta < robust_upper, 1, 0) * 100
      
      robust_corr_lower = treatment_effects[sim, model_idx] - 
        qt(0.975, I - 2) * robust_ses_corr[sim, model_idx]
      robust_corr_upper = treatment_effects[sim, model_idx] + 
        qt(0.975, I - 2) * robust_ses_corr[sim, model_idx]
      robust_coverage_corr[sim, model_idx] <- ifelse(delta > robust_corr_lower & 
                                                       delta < robust_corr_upper, 1, 0) * 100
    }
    
    for (model_type in c("e", "ne", "dtd")) {
      temp <- rbind(temp, data.frame(
        simulation = sim,
        model = model_type,
        treatment_effect = treatment_effects[sim, model_type],
        Abias = Abias[sim, model_type],
        naive_se = naive_ses[sim, model_type],
        robust_se = robust_ses[sim, model_type],
        robust_se_corr = robust_ses_corr[sim, model_type],
        naive_coverage = naive_coverage[sim, model_type],
        robust_coverage = robust_coverage[sim, model_type],
        robust_coverage_corr = robust_coverage_corr[sim, model_type],
        convergence = convergence[sim, model_type]
      ))
    }
    
    if (sim %% batch_size == 0) {
      file_name <- sprintf("simulation_%04d_seed_%04d.csv", 
                           sim, seeds[seed_count])
      write.csv(temp, file_name, row.names = FALSE)
      temp <- data.frame(simulation = integer(),
                         model = character(),
                         treatment_effect = numeric(),
                         Abias = numeric(),
                         naive_se = numeric(),
                         robust_se = numeric(),
                         robust_se_corr = numeric(),
                         naive_coverage = numeric(),
                         robust_coverage = numeric(),
                         robust_coverage_corr = numeric(),
                         convergence = logical(),
                         stringsAsFactors = FALSE)
    }
    
    rm(fit_e, fit_ne, fit_dtd, data); gc()
    sim_count <- sim_count + 1
    seed_count <- seed_count + 1
    
  }, silent = FALSE)
  
  if (inherits(result_sim, "try-error")) {
    cat("An error occurred in simulation", sim, 
        "with seed", seeds[seed_count], ". Skipping to the next iteration.\n")
    seed_count <- seed_count + 1
  }
}