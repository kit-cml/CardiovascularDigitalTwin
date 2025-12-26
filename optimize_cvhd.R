library(Rcpp)
library(pracma)
library(deSolve)
library(cmaes)
library(minpack.lm)

options(warn=1)

# modeldir <- "modules/cvhd/cvhd.cpp"
modeldir <- "modules/cvhd/cvhd_tilt.cpp"


sourceCpp(paste0(modeldir))
# source("dir.R")

library(optparse)

parser<-OptionParser()
parser<-add_option(parser, c("-d", "--dir"), type="character", help="Directory where csv data is store\n Make sure the csv name and the direcroy name is same\n Use / as path separator and not add / in the end")
parser<-add_option(parser, c("-s", "--scen"), type="character", help="Scenario number")
args<-parse_args(parser)

if(is.null(args$dir)) stop("Missing dir argument!")
dir<-args$dir
scen<-args$scen

if (!dir.exists(dir)) {
  stop(paste("Directory does not exist:", dir))
}

source("dir.R")


# This section is used when using ANS data 
file_name <- tail(strsplit(dir, "/")[[1]],1)
data_dir <- tail(strsplit(dir, "data/ans/")[[1]],1)
work_dir <- paste0("result/RC_ans/", data_dir)
# file_path <- paste0(dir, "/", file_name, "_trimmed.csv")
wave_path <- paste0(dir, "/onebeat_ep01.csv")
script_dir <- getwd()


params_bound <- read.csv(paste0(script_dir, '/bin/cvhd_params_bound.csv'))

initial_list <- as.list(setNames(params_bound$initial, params_bound$parameter))
lower_bound <- as.list(setNames(params_bound$lower, params_bound$parameter))
upper_bound <- as.list(setNames(params_bound$upper, params_bound$parameter))
param_names <- names(initial_list)

# CV_ichaa(1,1,2, 72,20)  # r,c,emax, heart_rate, paces

print(work_dir)
# abp_exp <- read.csv(file_path)
# names(abp_exp) <- c("time", "value")

sampling_rate <- 125

abp_exp_wave <- read.csv(wave_path)
names(abp_exp_wave) <- c("time", "value")
abp_exp_wave$time <- abp_exp_wave$time - min(abp_exp_wave$time)

bcl <- max(abp_exp_wave$time)
heart_rate <- 60. / bcl
paces <- 20

extract_sim_wave <- function(abp_sim, beats_keep = 5, shift_early = 10) {
  stopifnot(is.data.frame(abp_sim), all(c("time","value") %in% names(abp_sim)))
  stopifnot(is.data.frame(abp_exp_wave), all(c("time","value") %in% names(abp_exp_wave)))

  N <- nrow(abp_exp_wave)
  if (N == 0) {
    return(data.frame(time = numeric(0), value = numeric(0)))
  }

  # Bersihkan & urutkan
  d <- abp_sim
  d <- d[is.finite(d$time) & is.finite(d$value), , drop = FALSE]
  d <- d[order(d$time), , drop = FALSE]
  d <- d[!duplicated(d$time), , drop = FALSE]

  # Kalau kosong → langsung fallback
  if (nrow(d) == 0) {
    return(data.frame(time = abp_exp_wave$time, value = rep(0, N)))
  }

  # Ambil segmen terakhir beats_keep beat
  t0 <- max(0, (paces - beats_keep) * bcl)
  d1 <- d[d$time > t0, , drop = FALSE]
  if (nrow(d1) < 2) d1 <- d  # fallback

  # Titik terendah (valley) pada segmen
  idx_min <- which.min(d1$value)
  t_min   <- d1$time[idx_min]

  # Coba N titik setelah valley (eksklusif)
  after_start <- idx_min + 1
  after_end   <- min(nrow(d1), idx_min + N)
  after <- if (after_start <= after_end) d1[seq.int(after_start, after_end), , drop = FALSE] else d1[0, , drop = FALSE]

  if (nrow(after) == N) {
    sel <- after
  } else {
    # Ambil N titik sepenuhnya sebelum valley
    before_all <- d[d$time < t_min, , drop = FALSE]
    if (nrow(before_all) >= N) {
      sel <- utils::tail(before_all, N)
    } else if (nrow(before_all) >= 1) {
      need <- N - nrow(before_all)
      pad  <- before_all[rep(nrow(before_all), need), , drop = FALSE]
      sel  <- rbind(before_all, pad)
    } else {
      # Tetap fallback kalau benar-benar tidak ada data
      sel <- data.frame(time = rep(t_min, N), value = rep(0, N))
    }
  }

  # Geser window: tambah shift_early di awal, buang shift_early di akhir
  if (shift_early > 0 && nrow(sel) >= 1) {
    pre <- d[d$time < sel$time[1], , drop = FALSE]
    if (nrow(pre) >= shift_early) {
      pre <- utils::tail(pre, shift_early)
    } else if (nrow(pre) >= 1) {
      need <- shift_early - nrow(pre)
      pad  <- pre[rep(nrow(pre), need), , drop = FALSE]
      pre  <- rbind(pre, pad)
    } else {
      pre <- sel[rep(1, shift_early), , drop = FALSE]
    }
    tmp <- rbind(pre, sel)
    sel <- utils::head(tmp, N)
  }

  # Pastikan panjang tetap sama
  if (nrow(sel) < N) {
    need <- N - nrow(sel)
    pad <- sel[rep(nrow(sel), need), , drop = FALSE]
    sel <- rbind(sel, pad)
  } else if (nrow(sel) > N) {
    sel <- utils::tail(sel, N)
  }

  # Samakan time dengan abp_exp_wave
  sel$time <- abp_exp_wave$time
  rownames(sel) <- NULL
  sel
}

cvhd_objective_function <- function(param_vec) {
  current_params <- vector_to_list(param_vec, initial_list)
  
  rsa <- as.numeric(current_params$rsa)
  csa <- as.numeric(current_params$csa)
  emax <- as.numeric(current_params$emax)
  # emax <- 2.5
  
  # Panggil fungsi C++ benccirc
  CV_ichaa(rsa, csa, emax, heart_rate, paces)
  file_path <- "pressure.csv"  # Ganti dengan path file Anda
  abp_sim <- read.csv(file_path)
  names(abp_sim) <- c("time", "value")

  sim_wave <- extract_sim_wave(abp_sim)

  # 1. RMSE (global error)
  rmse <- sqrt(mean((sim_wave$value - abp_exp_wave$value)^2))

  # 2. Morphology/Curvature loss (difference in 2nd derivatives)
  curvature_loss <- sqrt(mean((diff(diff(sim_wave$value)) - diff(diff(abp_exp_wave$value)))^2))
  gradient_loss <- sqrt(mean((diff(sim_wave$value) - diff(abp_exp_wave$value))^2))


  # diff(diff(sim_wave$value)
  # 3. SBP point penalties
  sbp_penalty <- (max(sim_wave$value) - max(abp_exp_wave$value))^2

  # Cari index maksimum (SBP)
  sim_sbp_idx <- which.max(sim_wave$value)
  exp_sbp_idx <- which.max(abp_exp_wave$value)

  # Cari minimum sebelum maksimum (DBP)
  sim_dbp_val <- min(sim_wave$value[1:sim_sbp_idx])
  exp_dbp_val <- min(abp_exp_wave$value[1:exp_sbp_idx])

  dbp_penalty <- (sim_dbp_val - exp_dbp_val)^2
  # dbp_penalty <- (min(sim_wave$value) - min(abp_exp_wave$value))^2
  # sbp_penalty <- sbp_penalty / (max(abp_exp_wave$value)^2)
  # dbp_penalty <- dbp_penalty / (max(abp_exp_wave$value)^2)

  # Normalized 
  # rmse <- rmse / sd(abp_exp_wave$value)

  # sbp_penalty <- abs(max(sim_wave$value) - max(abp_exp_wave$value)) / max(abp_exp_wave$value)
  # dbp_penalty <- abs(min(sim_wave$value) - min(abp_exp_wave$value)) / max(abp_exp_wave$value)

  # gradient_loss <- gradient_loss / sd(diff(abp_exp_wave$value))
  # curvature_loss <- curvature_loss / sd(diff(diff(abp_exp_wave$value)))
  
  # =================================

  total_loss <-  
              #  rmse +  
               sbp_penalty + 
               dbp_penalty + 
              #  gradient_loss + 
              #  3 * curvature_loss +
              0

  error <- total_loss

    cat(as.character(Sys.time()), 
  "\terror:", error, 
  "\trmse:", rmse, 
  "\tsbp:", sbp_penalty,
  "\tdbp:", dbp_penalty, 
  "\tcurv:", curvature_loss, 
  "\n")
  
  return(error)
}


# source("helperFunction.R")
# work_dir <- paste0("result/RC_without_emax_scale/", data_dir)
if (!dir.exists(work_dir)) {
  dir.create(work_dir, recursive = TRUE)
}
setwd(work_dir)


# Initialize result collector and counter
all_results <- data.frame()
successful_runs <- 0
max_runs <- 3

start_time <- Sys.time()

while (successful_runs < max_runs) {
  cat(Sys.time(), "\t Attempting optimization run", successful_runs + 1, "\n")
  
  result <- cma_es(
    par = list_to_vector(initial_list),
    fn = cvhd_objective_function,
    lower = list_to_vector(lower_bound),
    upper = list_to_vector(upper_bound)
  )

  if (length(result$par) == length(param_names) && !is.null(result$value)) {
    successful_runs <- successful_runs + 1
    
    # Combine parameters and error into one named vector
    param_vector <- setNames(result$par, param_names)
    param_vector <- c(iteration = successful_runs, param_vector, error = result$value)
    
    # Append to data frame
    all_results <- rbind(all_results, as.data.frame(t(param_vector)))
    
    cat(Sys.time(), "\t Run", successful_runs, "successful with error:", result$value, "\n") 
  } else {
    cat(Sys.time(), "\t Optimization failed. Retrying...\n")
  }
}

end_time <- Sys.time()
elapsed <- end_time - start_time

print(paste("Time elapsed: ", as.numeric(elapsed, units = "mins") ," minutes"))
# print(work_dir)


# Save to CSV
write.csv(all_results, file = "optimization_summary.csv", row.names = FALSE)

# Find the row with the least error
best_row <- all_results[which.min(all_results$error), ]

# Create a named list for run best combination
optimized_param_list <- setNames(as.list(as.numeric(best_row[param_names])), param_names)

rsa <- as.numeric(optimized_param_list$rsa)
csa <- as.numeric(optimized_param_list$csa)
emax <- 2.5
# emax <- as.numeric(optimized_param_list$emax)

# Panggil fungsi C++ 
CV_ichaa(rsa, csa, emax, heart_rate, paces)

file_path <- "pressure.csv"  # Ganti dengan path file Anda
abp_sim <- read.csv(file_path)
names(abp_sim) <- c("time", "value")

sim_wave <- extract_sim_wave(abp_sim)

write.csv(sim_wave, file = "simulation_wave.csv", row.names = FALSE)
write.csv(abp_exp_wave, file = "experiment_wave.csv", row.names = FALSE)

optimized_param_df <- data.frame(
  parameter = param_names,
  value = unlist(optimized_param_list)
)

write.csv(optimized_param_df, file = "optimized_parameters.csv", row.names = FALSE)