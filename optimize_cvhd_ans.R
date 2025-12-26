# =======================
# ANS Optimization Script
# =======================
suppressPackageStartupMessages({
  library(Rcpp)
  library(pracma)
  library(signal)   
  library(cmaes)
  library(optparse)
})

options(warn = 1, scipen = 999)

# -----------------------
# CLI & paths (compatible)
# -----------------------
parser <- OptionParser()
parser <- add_option(parser, c("-d", "--dir"),  type="character",
                     help="Folder data (csv). Sama seperti sebelumnya.")
parser <- add_option(parser, c("-s", "--scen"), type="character", default=1,
                     help="Nomor skenario (opsional).")
parser <- add_option(parser, "--rccsv", type="character", default=NA,
                     help="Path optimized_parameters.csv dari tahap-1 (opsional).")
parser <- add_option(parser, "--paces", type="integer", default=60,
                     help="Jumlah beat yang disimulasikan (default 60; reflex aktif setelah beat ke-20).")
args <- parse_args(parser)

if (is.null(args$dir)) stop("Missing --dir")
dir <- args$dir
scen     <- args$scen 

# Lokasi model C++
modeldir <- "modules/cvhd/cvhd_tilt.cpp"
sourceCpp(modeldir)  

# Helper kecil supaya %||%
`%||%` <- function(a,b) if(is.null(a) || is.na(a)) b else a

# -----------------------
# Helper konversi list<->vector 
# -----------------------
list_to_vector   <- function(lst)   as.numeric(unlist(lst[names(lst)]))
vector_to_list   <- function(v, tmpl) { out <- as.list(setNames(as.numeric(v), names(tmpl))); out }

# -----------------------
# Baca data ABP
# -----------------------
source("dir.R")  # diasumsikan sama seperti script RC (mengatur script_dir, file_path, wave_path)

params_bound <- read.csv(paste0(script_dir, '/bin/ans_params_bound.csv'))

initial_list <- as.list(setNames(params_bound$initial, params_bound$parameter))
lower_bound <- as.list(setNames(params_bound$lower, params_bound$parameter))
upper_bound <- as.list(setNames(params_bound$upper, params_bound$parameter))
param_names <- names(initial_list)


abp_exp <- read.csv(file_path);    names(abp_exp)      <- c("time","value")
abp_exp_wave <- read.csv(wave_path); names(abp_exp_wave) <- c("time","value")

# Sampling rate dari data panjang (dipakai untuk filter/PSD)
fs <- {
  dt <- median(diff(abp_exp$time))
  if (!is.finite(dt) || dt <= 0) 125 else round(1/dt)
}

# -----------------------
# Param RC & Emax (tahap-1)
# -----------------------
get_rc_emax <- function(sample_no) {

  optimized_params_file_path <- paste0("result/RC_ans/", sample_no, "/optimized_parameters.csv")
  df <- read.csv(optimized_params_file_path)

  if (!is.null(df)) {
    # dukung nama kolom umum
    rn <- tolower(df$parameter %||% names(df))
    pick <- function(key, default) {
      if ("parameter" %in% names(df) && key %in% tolower(df$parameter)) {
        as.numeric(df$value[match(key, tolower(df$parameter))])
      } else if (key %in% tolower(names(df))) {
        as.numeric(df[[which(tolower(names(df))==key)[1]]][1])
      } else default
    }
    r <- pick("rsa", 1.0)
    c <- pick("csa", 1.0)
    e <- pick("emax", 2.5)
    return(list(r_scale=r, c_scale=c, emax=e))
  }
  # fallback aman
  list(r_scale=1.0, c_scale=1.0, emax=2.5)
}



# ===== util dasar =====
lin_interp_cpp <- function(t_knots, y_knots, t_out) {
  n <- length(t_knots)
  if (n < 2 || n != length(y_knots)) return(rep(NA_real_, length(t_out)))
  y_out <- numeric(length(t_out)); j <- 1L
  for (i in seq_along(t_out)) {
    tt <- t_out[i]
    if (tt <= t_knots[1L]) { y_out[i] <- y_knots[1L]; next }
    if (tt >= t_knots[n])  { y_out[i] <- y_knots[n];  next }
    while ((j + 1L) <= n && t_knots[j + 1L] < tt) j <- j + 1L
    t0 <- t_knots[j]; t1 <- t_knots[j + 1L]
    y0 <- y_knots[j]; y1 <- y_knots[j + 1L]
    y_out[i] <- y0 + (tt - t0) * (y1 - y0) / (t1 - t0)
  }
  y_out
}

# smooth moving-average (lebar dalam sample, otomatis berdasar dt & window detik)
ma_smooth <- function(x, n) {
  n <- max(3L, as.integer(n) | 1L)
  k <- rep(1/n, n)
  pad <- floor(n/2)
  xp <- c(rep(x[1], pad), x, rep(x[length(x)], pad))
  as.numeric(stats::filter(xp, k, sides = 2))[ (pad+1):(length(xp)-pad) ]
}

# ===== onset detection berbasis slope (foot of upstroke) =====
detect_onsets_slope <- function(t, p,
                                smooth_win_s = 0.02,  # smoothing ~20 ms
                                k_mad = 4.0,          # ambang adaptif: median(dP/dt)+k*MAD
                                refractory_s = 0.33   # >= ~0.33 s (≤ ~180 bpm)
) {
  o <- order(t); t <- as.numeric(t[o]); p <- as.numeric(p[o])
  dt <- stats::median(diff(t), na.rm = TRUE)
  if (!is.finite(dt) || dt <= 0) stop("Time vector tidak valid.")

  # smoothing ringan utk kurangi noise derivatif
  n_smooth <- max(3L, round(smooth_win_s / dt))
  ps <- ma_smooth(p, n_smooth)

  # turunan 1 (central diff sederhana)
  dp <- c(NA, diff(ps)) / dt
  dp[1] <- dp[2]; dp[!is.finite(dp)] <- 0

  # ambang adaptif untuk upstroke (positif)
  med <- stats::median(dp[dp > 0], na.rm = TRUE); mad <- stats::mad(dp[dp > 0], na.rm = TRUE)
  thr <- med + k_mad * mad
  if (!is.finite(thr) || thr <= 0) thr <- quantile(dp[dp > 0], 0.9, na.rm = TRUE)

  # kandidat: crossing dp > thr & dp lag <= thr
  cand <- which(dp[-1] > thr & dp[-length(dp)] <= thr) + 1L
  if (!length(cand)) return(numeric(0))

  # refine foot: cari local-min (DAP) dalam jendela kecil sebelum kandidat (mis. 60 ms)
  back_win <- max(1L, round(0.06 / dt))
  onset_idx <- integer(0)
  last_onset_time <- -Inf
  for (ci in cand) {
    i0 <- max(1L, ci - back_win); i1 <- ci
    win <- i0:i1
    ii <- win[ which.min(p[win]) ]  # titik foot terdekat (min tekanan sebelum upstroke)
    # refractory
    if (t[ii] - last_onset_time >= refractory_s) {
      onset_idx <- c(onset_idx, ii)
      last_onset_time <- t[ii]
    }
  }
  unique(t[onset_idx])
}

# ===== hitung SAP/DAP/MAP per beat dari kolom beat =====
cycle_stats_from_beats <- function(df, t_col="time", p_col="pressure", beat_col="beat") {
  df <- df[order(df[[t_col]]), ]
  t <- as.numeric(df[[t_col]]); p <- as.numeric(df[[p_col]]); b <- df[[beat_col]]
  ok <- !is.na(b); t <- t[ok]; p <- p[ok]; b <- b[ok]
  r <- rle(b); ends <- cumsum(r$lengths); starts <- c(1L, head(ends, -1L) + 1L)
  
  t_ref <- numeric(0); t_on <- numeric(0)
  SAP <- DAP <- MAP <- HR <- numeric(0)
  
  for (k in seq_along(starts)) {
    s <- starts[k]; e <- ends[k]
    tt <- t[s:e]; yy <- p[s:e]
    if (length(tt) < 2L) next
    dur <- tt[length(tt)] - tt[1L]; if (dur <= 0) next
    
    # time-weighted avg (MAP), max (SAP), min (DAP)
    map <- sum((yy[-1] + yy[-length(yy)]) * diff(tt)) / (2 * dur)
    sap <- max(yy); dap <- min(yy)
    
    t_ref <- c(t_ref, 0.5 * (tt[1L] + tt[length(tt)]))  # mid-beat
    t_on  <- c(t_on, tt[1L])                           # waktu awal beat
    SAP   <- c(SAP, sap); DAP <- c(DAP, dap); MAP <- c(MAP, map)
    HR    <- c(HR, 60 / dur)
  }
  
  data.frame(t_on=t_on, t_ref=t_ref, SAP=SAP, MAP=MAP, DAP=DAP, HR=HR)
}

# ===== pipeline unified =====
resample_SAP_MAP_DAP_2hz_unified <- function(
  df,
  t_col="time", p_col="pressure", beat_col="beat",
  out_file = "resampled_pressure.csv",
  smooth_win_s = 0.02,   # smoothing utk deteksi onset
  k_mad = 4.0,           # sensitivitas ambang slope
  refractory_s = 0.33    # jarak minimal antar-beat
) {
  stopifnot(all(c(t_col, p_col) %in% names(df)))
  df <- df[order(df[[t_col]]), ]

  has_beats <- beat_col %in% names(df) && any(!is.na(df[[beat_col]]))
  if (!has_beats) {
    t <- as.numeric(df[[t_col]]); p <- as.numeric(df[[p_col]])
    t_on <- detect_onsets_slope(t, p,
                                smooth_win_s=smooth_win_s,
                                k_mad=k_mad,
                                refractory_s=refractory_s)
    if (length(t_on) < 2) stop("Onset (beat starts) tidak cukup terdeteksi.")
    # label beat dari interval onset→onset berikutnya
    beat <- rep(NA_integer_, nrow(df))
    for (k in seq_len(length(t_on)-1L)) {
      m <- (df[[t_col]] >= t_on[k]) & (df[[t_col]] < t_on[k+1L])
      beat[m] <- k - 1L
    }
    df[[beat_col]] <- beat
  }

  # beat-by-beat stats (sudah ada kolom t_on di cycle_stats_from_beats)
  ca <- cycle_stats_from_beats(df, t_col=t_col, p_col=p_col, beat_col=beat_col)
  ca <- ca[is.finite(ca$MAP) & is.finite(ca$SAP) & is.finite(ca$DAP), , drop=FALSE]
  if (nrow(ca) < 2) stop("Beat-by-beat stats kurang untuk interpolasi.")

  # grid 2 Hz ala C++ (tt += 0.5)
  t_all <- as.numeric(df[[t_col]])
  t0 <- min(t_all, na.rm=TRUE); t1 <- max(t_all, na.rm=TRUE)
  n  <- floor((t1 - t0) / 0.5 + 1e-12)
  tgrid <- t0 + 0.5 * seq.int(0L, n)

  # interpolasi linear (clamp) SAP/MAP/DAP
  SAP_i <- lin_interp_cpp(ca$t_ref, ca$SAP, tgrid)
  MAP_i <- lin_interp_cpp(ca$t_ref, ca$MAP, tgrid)
  DAP_i <- lin_interp_cpp(ca$t_ref, ca$DAP, tgrid)
  HR_i  <- lin_interp_cpp(ca$t_ref, ca$HR, tgrid)

  out <- data.frame(t = tgrid, SAP = SAP_i, MAP = MAP_i, DAP = DAP_i, HR = HR_i)
  utils::write.csv(out, file.path(out_file), row.names = FALSE)

  # tambahan: simpan juga beat-by-beat dengan t_on
  utils::write.csv(ca, file.path(sub(".csv$", "_beatstats.csv", out_file)), row.names = FALSE)

  message("✔ saved: ", file.path(out_file),
          "  (", nrow(out), " rows)")
  message("✔ saved beat stats (with t_on): ",
          file.path(sub('.csv$', '_beatstats.csv', out_file)),
          "  (", nrow(ca), " rows)")

  invisible(list(with_beats=df, beat_stats=ca, resampled=out))
}

# ==== Run pipelines ====
run_once_and_resample <- function(r_scale, c_scale, emax, hr, paces, gains, tones) {

    # print(gains)
    # print(tones)
  # panggil langsung fungsi C
  set_ans_gains(
    alpha  = gains$alpha,
    alphaV = gains$alphaV,
    beta  = gains$beta,
    para  = gains$para
  )

  set_ans_tones(
    alphaTone   = tones$alphaTone,
    betaTone    = tones$betaTone,

    paraTone    = tones$paraTone,
    aSetpoint   = tones$aSetpoint,
    aSetpoint2  = tones$aSetpoint2
  )

  # gate reflex
  set_reflex_gate_beats(20)

  # jalankan simulasi -> menghasilkan pressure.csv di 
  CV_ichaa(r_scale, c_scale, emax, hr, paces)

  # baca hasil dan resample
  df_in <- read.csv(file.path("pressure.csv"))

  resampled <- resample_SAP_MAP_DAP_2hz_unified(
    df_in,
    out_file = file.path("MAP_beat_wise_rapid.csv")
  )
  return(resampled$resampled)
}

# ---- Bentuk vektor output y (dikonkatenasi), dan juga pisahkan per variabel untuk ringkasan ----
compose_y <- function(df_ts) {
  # urutan y = [MAP_series, HR_series, (opsional SBP), (opsional DBP)]
  y_list <- list(MAP = df_ts$MAP, HR = df_ts$HR)
  if ("SBP" %in% names(df_ts)) y_list$SBP <- df_ts$SBP
  if ("DBP" %in% names(df_ts)) y_list$DBP <- df_ts$DBP
  y <- unlist(y_list, use.names = FALSE)
  list(y = y, parts = y_list)
}

# ---- Sensi termormalisasi: S_ij = (∂y_i/∂θ_j) * (θ_j / y_i) ----
# Catatan: jika θ_j = 0, pakai skala max(|θ_j|, h_abs); jika y_i mendekati nol, S = NA
normalized_sensitivity <- function(y0, y_plus, y_minus, theta_j, delta) {
  dy_dtheta <- (y_plus - y_minus) / (2 * delta)
  scale_theta <- if (abs(theta_j) > 0) theta_j else delta
  S <- dy_dtheta * (scale_theta / y0)
  # Hindari pembagian dgn 0
  S[!is.finite(S)] <- NA_real_
  S
}

# ---- Pipeline LSA ----
do_lsa_ans <- function(r_scale, c_scale, emax, hr, paces, theta_gains0, theta_tones0, h_frac = 0.05, h_abs = 1e-3) 
{
  # 1) y0 pada theta0
  base_ts <- run_once_and_resample(r_scale, c_scale, emax, hr, paces, theta_gains0, theta_tones0)

  y0_pack <- compose_y(base_ts)
  y0      <- y0_pack$y
  parts0  <- y0_pack$parts
  idx_slices <- list()  # index potongan untuk tiap variabel (untuk ringkasan)
  offset <- 0
  for (nm in names(parts0)) {
    len <- length(parts0[[nm]])
    idx_slices[[nm]] <- seq.int(offset + 1L, offset + len)
    offset <- offset + len
  }

  # 2) daftar parameter yang dianalisis: gabungan gains + tones
  param_all <- c(ans_gains_names, ans_tones_names)
  # theta gabungan
  theta0 <- c(unlist(theta_gains0[ans_gains_names]), unlist(theta_tones0[ans_tones_names]))
  names(theta0) <- param_all

  # 3) loop parameter → two-sided FD
  S_mat <- matrix(NA_real_, nrow = length(y0), ncol = length(param_all),
                  dimnames = list(NULL, param_all))

  # Helper untuk membangun list gains/tones dari vektor theta
  unpack_theta <- function(theta_vec) {
    list(
      gains = as.list(theta_vec[ans_gains_names]),
      tones = as.list(theta_vec[ans_tones_names])
    )
  }

  for (j in seq_along(param_all)) {
    pname <- param_all[j]
    theta_plus <- theta0; theta_minus <- theta0
    step <- max(h_frac * abs(theta0[j]), h_abs)
    theta_plus[j]  <- theta0[j] + step
    theta_minus[j] <- theta0[j] - step

    # y_plus
    ut <- unpack_theta(theta_plus)
    ts_plus <- run_once_and_resample(r_scale, c_scale, emax, hr, paces, ut$gains, ut$tones)
    y_plus_pack <- compose_y(ts_plus); y_plus <- y_plus_pack$y

    # y_minus
    utm <- unpack_theta(theta_minus)
    ts_minus <- run_once_and_resample(r_scale, c_scale, emax, hr, paces, utm$gains, utm$tones)
    y_minus_pack <- compose_y(ts_minus); y_minus <- y_minus_pack$y

    # S normalized
    S_mat[, j] <- normalized_sensitivity(y0, y_plus, y_minus, theta0[j], step)
  }

  # 4) ringkasan per variabel: mean|S|, max|S|
  make_summary <- function(idx) {
    S_sub <- S_mat[idx, , drop = FALSE]
    data.frame(
      param = colnames(S_sub),
      mean_abs = colMeans(abs(S_sub), na.rm = TRUE),
      max_abs = apply(abs(S_sub), 2, max, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
  summaries <- lapply(idx_slices, make_summary)

  # 5) gabungan summary (dengan label variabel)
  summary_all <- do.call(rbind, Map(function(df, nm) transform(df, output = nm), summaries, names(summaries)))
  rownames(summary_all) <- NULL

  # 6) simpan hasil
  write.csv(S_mat, file = file.path("lsa_timeseries_normalized.csv"), row.names = FALSE)
  write.csv(summary_all, file = file.path("lsa_summary_normalized.csv"), row.names = FALSE)

  list(
    base_ts = base_ts,
    S_mat = S_mat,
    summary = summary_all,
    slices = idx_slices
  )
}



# ====== User knobs ======
h_frac <- 0.05      # langkah relatif default (5% dari nilai nominal)
h_abs  <- 1e-3      # langkah minimum absolut bila nilai nominal = 0
topK   <- 8         # berapa besar ranking ditampilkan di plot

# ====== Parameter & helper: set/get ======
ans_gains_names <- c("alphaR","alphaV","betaHR","betaL","betaR","paraHR","alphaR2","alphaV2")
ans_tones_names <- c("alphaTone","betaTone","paraTone","aSetpoint","aSetpoint2")

sample_no <- 12726
alpha <- 0.12
alphaV <- 55.05

# Baca CSV
episode_summary <- read.csv(paste0("bin/data/ans/", sample_no, "/episodes_summary.csv"))

# Ambil nilai untuk episode ke-2
vals <- episode_summary[episode_summary$episode_idx == 2, c("start", "T_tilt", "end")]


# Simpan ke variabel
tilt_start_duration <- vals$start
tilt_duration <- vals$T_tilt
tilt_end_duration <- vals$end


rcemax <- get_rc_emax(sample_no)

message(sprintf("Sample No: %f", sample_no))
message(sprintf("R\t= %.4f, \nC\t= %.4f, \nemax\t= %.3f", rcemax$r_scale, rcemax$c_scale, rcemax$emax))

rsa <- rcemax$r_scale
csa <- rcemax$c_scale
emax <- rcemax$emax

# Coba pakai heart rate dari average saat tilt 
exp_data <- read.csv(paste0("bin/data/ans/", sample_no, "/beats_rapid.csv"))
hr   <- mean(exp_data$HR)
setpoint <- mean((exp_data$SAP - exp_data$DAP) / 3 + exp_data$DAP)

paces <- 1000

work_dir <- paste0("result/RC_ans/", sample_no, "/tilt/")
if (!dir.exists(work_dir)) {
  dir.create(work_dir, recursive = TRUE)
}

setwd(work_dir)


set_reflex_gate_beats(20)

# CV_ichaa(rcemax$r_scale, rcemax$c_scale, rcemax$emax, hr, paces)


# Nominal ANS tones (sesuai snippet Anda; sesuaikan jika nama argumen R wrapper perlu)
theta_tones0 <- list(
  alphaTone   = 0.0,
  betaTone    = 0.0,
  paraTone    = 0.0,
  aSetpoint   = setpoint + 4.1,
  aSetpoint2  = 4.1
)

# Isi nilai nominal ANS gains (silakan isi sesuai model Anda)
theta_gains0 <- list(
  # alpha = 0.666 * 1000,
  alpha = alpha * 1000,
  alphaV = alphaV,
  beta  = 9,
  para  = 9
)

set_reflex(1,1)
# set_tilt(time start, change duration, tilt duration, return duration, maximum degree)
# set_tilt(120, 48.736, 211.364, 47.268, 75) # Rapid Tilt
set_tilt(120, tilt_start_duration, tilt_duration, tilt_end_duration, 75) # Rapid Tilt
# set_tilt(120, 47.472, 189.224, 47.396 , 75) # Slow tilt


resmpled <- run_once_and_resample(rsa, csa, emax, hr, paces, theta_gains0, theta_tones0)

# df_in <- read.csv("pressure_tilt.csv")
# resampled <- resample_SAP_MAP_DAP_2hz_unified(
#   df_in,
#   out_file = file.path("MAP_beat_wise_tilt.csv")
# )
# Jalankan LSA
# lsa_out <- do_lsa_ans(
#   r_scale = rsa, c_scale = csa, emax = emax,
#   hr = hr, paces = paces,
#   theta_gains0 = theta_gains0,
#   theta_tones0 = theta_tones0,
#   h_frac = h_frac, h_abs = h_abs
# )

# ==== contoh pakai ====
# df_in <- read.csv("tilt_ep_01_t897.7-1080.2_plateau_75deg.csv")  # harus punya kolom t, ABP
# names(df_in)[names(df_in)=="t"]   <- "time"
# names(df_in)[names(df_in)=="ABP"] <- "pressure"
# resampled <- resample_SAP_MAP_DAP_2hz_unified(df_in, out_file = "episode1_resampled_2hz.csv")


# df_in <- read.csv("pressure.csv")  # harus punya kolom t, ABP
# # names(df_in)      <- c("t","ABP", "flow", "volume", "beat")
# resampled <- resample_SAP_MAP_DAP_2hz_unified(df_in, out_file = "resampled_pressure_R.csv")