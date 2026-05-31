source('utils.R')

# setup
I <- 32
J <- 5
K <- 50
tau_epsilon_sq <- 1
cac <- 0.5
wpicc <- 0.01
wpicc_trt <- 0.1
sd_expt = 1 # standard deviation of exposure time heterogeneity
scale2 <- function(x) {
  return(sd_expt*(x-mean(x))/sd(x) + 0)
}
e <- 1 : (J - 1)
true <- sin(0.8 * pi * (e - 1) / (J - 2)) * log(1.2) / mean(sin(0.8 * pi * (e-1) / (J - 2)))
true <- scale2(true)
delta <- c(0, true) # treatment effect

n_sim <- 2000
initial_seed <- 1
seeds <- initial_seed:(initial_seed + 2 * n_sim - 1)

temp <- data.frame()

treatment_effects_1 <- matrix(NA, nrow = n_sim, ncol = 3)
treatment_effects_2 <- matrix(NA, nrow = n_sim, ncol = 3)
treatment_effects_3 <- matrix(NA, nrow = n_sim, ncol = 3)
treatment_effects_4 <- matrix(NA, nrow = n_sim, ncol = 3)
treatment_effects_avg <- matrix(NA, nrow = n_sim, ncol = 3)

Abias_1 <- matrix(NA, nrow = n_sim, ncol = 3)
Abias_2 <- matrix(NA, nrow = n_sim, ncol = 3)
Abias_3 <- matrix(NA, nrow = n_sim, ncol = 3)
Abias_4 <- matrix(NA, nrow = n_sim, ncol = 3)
Abias_avg <- matrix(NA, nrow = n_sim, ncol = 3)

naive_ses_1 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_ses_2 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_ses_3 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_ses_4 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_ses_avg <- matrix(NA, nrow = n_sim, ncol = 3)

robust_ses_1 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_2 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_3 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_4 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_avg <- matrix(NA, nrow = n_sim, ncol = 3)

robust_ses_corr_1 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_corr_2 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_corr_3 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_corr_4 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_ses_corr_avg <- matrix(NA, nrow = n_sim, ncol = 3)

naive_coverage_1 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_coverage_2 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_coverage_3 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_coverage_4 <- matrix(NA, nrow = n_sim, ncol = 3)
naive_coverage_avg <- matrix(NA, nrow = n_sim, ncol = 3)

robust_coverage_1 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_2 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_3 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_4 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_avg <- matrix(NA, nrow = n_sim, ncol = 3)

robust_coverage_corr_1 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_corr_2 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_corr_3 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_corr_4 <- matrix(NA, nrow = n_sim, ncol = 3)
robust_coverage_corr_avg <- matrix(NA, nrow = n_sim, ncol = 3)

convergence <- matrix(NA, nrow = n_sim, ncol = 3)

colnames(treatment_effects_1) <- c("e", "ne", "dtd")
colnames(treatment_effects_2) <- c("e", "ne", "dtd")
colnames(treatment_effects_3) <- c("e", "ne", "dtd")
colnames(treatment_effects_4) <- c("e", "ne", "dtd")
colnames(treatment_effects_avg) <- c("e", "ne", "dtd")

colnames(Abias_1) <- c("e", "ne", "dtd")
colnames(Abias_2) <- c("e", "ne", "dtd")
colnames(Abias_3) <- c("e", "ne", "dtd")
colnames(Abias_4) <- c("e", "ne", "dtd")
colnames(Abias_avg) <- c("e", "ne", "dtd")

colnames(naive_ses_1) <- c("e", "ne", "dtd")
colnames(naive_ses_2) <- c("e", "ne", "dtd")
colnames(naive_ses_3) <- c("e", "ne", "dtd")
colnames(naive_ses_4) <- c("e", "ne", "dtd")
colnames(naive_ses_avg) <- c("e", "ne", "dtd")

colnames(robust_ses_1) <- c("e", "ne", "dtd")
colnames(robust_ses_2) <- c("e", "ne", "dtd")
colnames(robust_ses_3) <- c("e", "ne", "dtd")
colnames(robust_ses_4) <- c("e", "ne", "dtd")
colnames(robust_ses_avg) <- c("e", "ne", "dtd")

colnames(robust_ses_corr_1) <- c("e", "ne", "dtd")
colnames(robust_ses_corr_2) <- c("e", "ne", "dtd")
colnames(robust_ses_corr_3) <- c("e", "ne", "dtd")
colnames(robust_ses_corr_4) <- c("e", "ne", "dtd")
colnames(robust_ses_corr_avg) <- c("e", "ne", "dtd")

colnames(naive_coverage_1) <- c("e", "ne", "dtd")
colnames(naive_coverage_2) <- c("e", "ne", "dtd")
colnames(naive_coverage_3) <- c("e", "ne", "dtd")
colnames(naive_coverage_4) <- c("e", "ne", "dtd")
colnames(naive_coverage_avg) <- c("e", "ne", "dtd")

colnames(robust_coverage_1) <- c("e", "ne", "dtd")
colnames(robust_coverage_2) <- c("e", "ne", "dtd")
colnames(robust_coverage_3) <- c("e", "ne", "dtd")
colnames(robust_coverage_4) <- c("e", "ne", "dtd")
colnames(robust_coverage_avg) <- c("e", "ne", "dtd")

colnames(robust_coverage_corr_1) <- c("e", "ne", "dtd")
colnames(robust_coverage_corr_2) <- c("e", "ne", "dtd")
colnames(robust_coverage_corr_3) <- c("e", "ne", "dtd")
colnames(robust_coverage_corr_4) <- c("e", "ne", "dtd")
colnames(robust_coverage_corr_avg) <- c("e", "ne", "dtd")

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
                        K = K,
                        tau_epsilon_sq = tau_epsilon_sq,
                        cac = cac,
                        wpicc = wpicc,
                        wpicc_trt = wpicc_trt,
                        delta = delta,
                        period_effect = "continuous",
                        recruitment_pattern = "cluster_period_mixed",
                        RI_exist = TRUE
    )
    
    # fit exchangeable model
    fit_e <- lmerTest::lmer(out_cont_1 ~  as.factor(time_on_trt) + time + (1 | id_cluster), 
                            data = data)
    # fit nested exchangeable model
    fit_ne <- lmerTest::lmer(out_cont_1 ~  as.factor(time_on_trt) + time + (1 | id_cluster) + 
                               (1|time : id_cluster), data = data) 
    # fit discrete-time decay model
    fit_dtd <- glmmTMB::glmmTMB(out_cont_1 ~  as.factor(time_on_trt) + time + 
                                  ar1(time + 0 | id_cluster), 
                                REML = TRUE, data = data, family = gaussian)
    
    naive_temp <- get_nve(fit_e , fit_ne, fit_dtd)
    naive_ses_1[sim, ] <- c(naive_temp[1], naive_temp[5], naive_temp[9])
    naive_ses_2[sim, ] <- c(naive_temp[2], naive_temp[6], naive_temp[10])
    naive_ses_3[sim, ] <- c(naive_temp[3], naive_temp[7], naive_temp[11])
    naive_ses_4[sim, ] <- c(naive_temp[4], naive_temp[8], naive_temp[12])
    naive_ses_avg[sim, ] <- get_nve_avg(fit_e , fit_ne, fit_dtd)
    
    robust_temp <- get_rve(fit_e , fit_ne, fit_dtd, data, I, J)
    robust_ses_1[sim, ] <- c(robust_temp[1], robust_temp[5], robust_temp[9])
    robust_ses_2[sim, ] <- c(robust_temp[2], robust_temp[6], robust_temp[10])
    robust_ses_3[sim, ] <- c(robust_temp[3], robust_temp[7], robust_temp[11])
    robust_ses_4[sim, ] <- c(robust_temp[4], robust_temp[8], robust_temp[12])
    
    robust_avg_temp <- get_rve_avg(fit_e , fit_ne, fit_dtd)
    robust_ses_avg[sim, ] <- c(robust_avg_temp[1], robust_avg_temp[2], robust_temp[25])
    robust_ses_corr_avg[sim, ] <- c(robust_avg_temp[3], robust_avg_temp[4], robust_temp[26])
    
    robust_ses_corr_1[sim, ] <- c(robust_temp[13], robust_temp[17], robust_temp[21])
    robust_ses_corr_2[sim, ] <- c(robust_temp[14], robust_temp[18], robust_temp[22])
    robust_ses_corr_3[sim, ] <- c(robust_temp[15], robust_temp[19], robust_temp[23])
    robust_ses_corr_4[sim, ] <- c(robust_temp[16], robust_temp[20], robust_temp[24])
    
    Abias_temp <- get_abias(fit_e , fit_ne, fit_dtd, delta)
    Abias_1[sim, ] <- c(Abias_temp[1], Abias_temp[5], Abias_temp[9])
    Abias_2[sim, ] <- c(Abias_temp[2], Abias_temp[6], Abias_temp[10])
    Abias_3[sim, ] <- c(Abias_temp[3], Abias_temp[7], Abias_temp[11])
    Abias_4[sim, ] <- c(Abias_temp[4], Abias_temp[8], Abias_temp[12])
    Abias_avg[sim, ] <- c(Abias_temp[13], Abias_temp[14], Abias_temp[15])
    
    treatment_effects_temp <- get_est(fit_e , fit_ne, fit_dtd)
    treatment_effects_1[sim, ] <- c(treatment_effects_temp[1], treatment_effects_temp[5], treatment_effects_temp[9])
    treatment_effects_2[sim, ] <- c(treatment_effects_temp[2], treatment_effects_temp[6], treatment_effects_temp[10])
    treatment_effects_3[sim, ] <- c(treatment_effects_temp[3], treatment_effects_temp[7], treatment_effects_temp[11])
    treatment_effects_4[sim, ] <- c(treatment_effects_temp[4], treatment_effects_temp[8], treatment_effects_temp[12])
    treatment_effects_avg[sim, ] <- c(treatment_effects_temp[13], treatment_effects_temp[14], treatment_effects_temp[15])
    
    convergence[sim, ] <- get_convergence(fit_e , fit_ne, fit_dtd)
    
    for (model_idx in 1:3) {
      
      naive_lower_1 = treatment_effects_1[sim, model_idx] - qt(0.975, I - 2) * naive_ses_1[sim, model_idx]
      naive_upper_1 = treatment_effects_1[sim, model_idx] + qt(0.975, I - 2) * naive_ses_1[sim, model_idx]
      naive_coverage_1[sim, model_idx] <- ifelse(delta[2] > naive_lower_1 & delta[2] < naive_upper_1, 1, 0) * 100
      naive_lower_2 = treatment_effects_2[sim, model_idx] - qt(0.975, I - 2) * naive_ses_2[sim, model_idx]
      naive_upper_2 = treatment_effects_2[sim, model_idx] + qt(0.975, I - 2) * naive_ses_2[sim, model_idx]
      naive_coverage_2[sim, model_idx] <- ifelse(delta[3] > naive_lower_2 & delta[3] < naive_upper_2, 1, 0) * 100
      naive_lower_3 = treatment_effects_3[sim, model_idx] - qt(0.975, I - 2) * naive_ses_3[sim, model_idx]
      naive_upper_3 = treatment_effects_3[sim, model_idx] + qt(0.975, I - 2) * naive_ses_3[sim, model_idx]
      naive_coverage_3[sim, model_idx] <- ifelse(delta[4] > naive_lower_3 & delta[4] < naive_upper_3, 1, 0) * 100
      naive_lower_4 = treatment_effects_4[sim, model_idx] - qt(0.975, I - 2) * naive_ses_4[sim, model_idx]
      naive_upper_4 = treatment_effects_4[sim, model_idx] + qt(0.975, I - 2) * naive_ses_4[sim, model_idx]
      naive_coverage_4[sim, model_idx] <- ifelse(delta[5] > naive_lower_4 & delta[5] < naive_upper_4, 1, 0) * 100
      naive_lower_avg = treatment_effects_avg[sim, model_idx] - qt(0.975, I - 2) * naive_ses_avg[sim, model_idx]
      naive_upper_avg = treatment_effects_avg[sim, model_idx] + qt(0.975, I - 2) * naive_ses_avg[sim, model_idx]
      naive_coverage_avg[sim, model_idx] <- ifelse(mean(delta[2:5]) > naive_lower_avg & mean(delta[2:5]) < naive_upper_avg, 1, 0) * 100
      
      robust_lower_1 = treatment_effects_1[sim, model_idx] - qt(0.975, I - 2) * robust_ses_1[sim, model_idx]
      robust_upper_1 = treatment_effects_1[sim, model_idx] + qt(0.975, I - 2) * robust_ses_1[sim, model_idx]
      robust_coverage_1[sim, model_idx] <- ifelse(delta[2] > robust_lower_1 & delta[2] < robust_upper_1, 1, 0) * 100
      robust_lower_2 = treatment_effects_2[sim, model_idx] - qt(0.975, I - 2) * robust_ses_2[sim, model_idx]
      robust_upper_2 = treatment_effects_2[sim, model_idx] + qt(0.975, I - 2) * robust_ses_2[sim, model_idx]
      robust_coverage_2[sim, model_idx] <- ifelse(delta[3] > robust_lower_2 & delta[3] < robust_upper_2, 1, 0) * 100
      robust_lower_3 = treatment_effects_3[sim, model_idx] - qt(0.975, I - 2) * robust_ses_3[sim, model_idx]
      robust_upper_3 = treatment_effects_3[sim, model_idx] + qt(0.975, I - 2) * robust_ses_3[sim, model_idx]
      robust_coverage_3[sim, model_idx] <- ifelse(delta[4] > robust_lower_3 & delta[4] < robust_upper_3, 1, 0) * 100
      robust_lower_4 = treatment_effects_4[sim, model_idx] - qt(0.975, I - 2) * robust_ses_4[sim, model_idx]
      robust_upper_4 = treatment_effects_4[sim, model_idx] + qt(0.975, I - 2) * robust_ses_4[sim, model_idx]
      robust_coverage_4[sim, model_idx] <- ifelse(delta[5] > robust_lower_4 & delta[5] < robust_upper_4, 1, 0) * 100
      robust_lower_avg = treatment_effects_avg[sim, model_idx] - qt(0.975, I - 2) * robust_ses_avg[sim, model_idx]
      robust_upper_avg = treatment_effects_avg[sim, model_idx] + qt(0.975, I - 2) * robust_ses_avg[sim, model_idx]
      robust_coverage_avg[sim, model_idx] <- ifelse(mean(delta[2:5]) > robust_lower_avg & mean(delta[2:5]) < robust_upper_avg, 1, 0) * 100
      
      robust_corr_lower_1 = treatment_effects_1[sim, model_idx] - qt(0.975, I - 2) * robust_ses_corr_1[sim, model_idx]
      robust_corr_upper_1 = treatment_effects_1[sim, model_idx] + qt(0.975, I - 2) * robust_ses_corr_1[sim, model_idx]
      robust_coverage_corr_1[sim, model_idx] <- ifelse(delta[2] > robust_corr_lower_1 & delta[2] < robust_corr_upper_1, 1, 0) * 100
      robust_corr_lower_2 = treatment_effects_2[sim, model_idx] - qt(0.975, I - 2) * robust_ses_corr_2[sim, model_idx]
      robust_corr_upper_2 = treatment_effects_2[sim, model_idx] + qt(0.975, I - 2) * robust_ses_corr_2[sim, model_idx]
      robust_coverage_corr_2[sim, model_idx] <- ifelse(delta[3] > robust_corr_lower_2 & delta[3] < robust_corr_upper_2, 1, 0) * 100
      robust_corr_lower_3 = treatment_effects_3[sim, model_idx] - qt(0.975, I - 2) * robust_ses_corr_3[sim, model_idx]
      robust_corr_upper_3 = treatment_effects_3[sim, model_idx] + qt(0.975, I - 2) * robust_ses_corr_3[sim, model_idx]
      robust_coverage_corr_3[sim, model_idx] <- ifelse(delta[4] > robust_corr_lower_3 & delta[4] < robust_corr_upper_3, 1, 0) * 100
      robust_corr_lower_4 = treatment_effects_4[sim, model_idx] - qt(0.975, I - 2) * robust_ses_corr_4[sim, model_idx]
      robust_corr_upper_4 = treatment_effects_4[sim, model_idx] + qt(0.975, I - 2) * robust_ses_corr_4[sim, model_idx]
      robust_coverage_corr_4[sim, model_idx] <- ifelse(delta[5] > robust_corr_lower_4 & delta[5] < robust_corr_upper_4, 1, 0) * 100
      robust_corr_lower_avg = treatment_effects_avg[sim, model_idx] - qt(0.975, I - 2) * robust_ses_corr_avg[sim, model_idx]
      robust_corr_upper_avg = treatment_effects_avg[sim, model_idx] + qt(0.975, I - 2) * robust_ses_corr_avg[sim, model_idx]
      robust_coverage_corr_avg[sim, model_idx] <- ifelse(mean(delta[2:5]) > robust_corr_lower_avg & mean(delta[2:5]) < robust_corr_upper_avg, 1, 0) * 100
    }
    
    for (model_type in c("e", "ne", "dtd")) {
      temp <- rbind(temp, data.frame(
        simulation = sim,
        model = model_type,
        treatment_effect_1 = treatment_effects_1[sim, model_type],
        treatment_effect_2 = treatment_effects_2[sim, model_type],
        treatment_effect_3 = treatment_effects_3[sim, model_type],
        treatment_effect_4 = treatment_effects_4[sim, model_type],
        treatment_effect_avg = treatment_effects_avg[sim, model_type],
        Abias_1 = Abias_1[sim, model_type],
        Abias_2 = Abias_2[sim, model_type],
        Abias_3 = Abias_3[sim, model_type],
        Abias_4 = Abias_4[sim, model_type],
        Abias_avg = Abias_avg[sim, model_type],
        naive_se_1 = naive_ses_1[sim, model_type],
        naive_se_2 = naive_ses_2[sim, model_type],
        naive_se_3 = naive_ses_3[sim, model_type],
        naive_se_4 = naive_ses_4[sim, model_type],
        naive_se_avg = naive_ses_avg[sim, model_type],
        robust_se_1 = robust_ses_1[sim, model_type],
        robust_se_2 = robust_ses_2[sim, model_type],
        robust_se_3 = robust_ses_3[sim, model_type],
        robust_se_4 = robust_ses_4[sim, model_type],
        robust_se_avg = robust_ses_avg[sim, model_type],
        robust_se_corr_1 = robust_ses_corr_1[sim, model_type],
        robust_se_corr_2 = robust_ses_corr_2[sim, model_type],
        robust_se_corr_3 = robust_ses_corr_3[sim, model_type],
        robust_se_corr_4 = robust_ses_corr_4[sim, model_type],
        robust_se_corr_avg = robust_ses_corr_avg[sim, model_type],
        naive_coverage_1 = naive_coverage_1[sim, model_type],
        naive_coverage_2 = naive_coverage_2[sim, model_type],
        naive_coverage_3 = naive_coverage_3[sim, model_type],
        naive_coverage_4 = naive_coverage_4[sim, model_type],
        naive_coverage_avg = naive_coverage_avg[sim, model_type],
        robust_coverage_1 = robust_coverage_1[sim, model_type],
        robust_coverage_2 = robust_coverage_2[sim, model_type],
        robust_coverage_3 = robust_coverage_3[sim, model_type],
        robust_coverage_4 = robust_coverage_4[sim, model_type],
        robust_coverage_avg = robust_coverage_avg[sim, model_type],
        robust_coverage_corr_1 = robust_coverage_corr_1[sim, model_type],
        robust_coverage_corr_2 = robust_coverage_corr_2[sim, model_type],
        robust_coverage_corr_3 = robust_coverage_corr_3[sim, model_type],
        robust_coverage_corr_4 = robust_coverage_corr_4[sim, model_type],
        robust_coverage_corr_avg = robust_coverage_corr_avg[sim, model_type],
        convergence = convergence[sim, model_type]
      ))
    }
    
    if (sim %% batch_size == 0) {
      file_name <- sprintf("simulation_%04d_seed_%04d.csv", 
                           sim, seeds[seed_count])
      write.csv(temp, file_name, row.names = FALSE)
      temp <- data.frame()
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