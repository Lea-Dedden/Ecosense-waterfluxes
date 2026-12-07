
# QUALITY CRITERIA #
# =====================================================================
# SOIL MOISTURE QC PIPELINE  (following ISMN; Dorigo et al. 2013)
# =====================================================================

library(dplyr)
library(zoo)
library(signal)


# flag criteria - flag added to qflag column if crtieria are met
# names = ['C01', 'C02', 'C03', 'D01', 'D02', 'D03', 'D04', 'D05', 'D06', 'D07', 'D08', 'D09', 'D10', 'G']

# C01 soil moisture < threshold
# C02 soil moisture > threshold
# C03 soil moisture > saturation point
# D01 negative soil temperature( in situ)
# D04 rise in soil moisture without precipitation( in situ)
# D06 spikes
# D07 negative breaks(drops)
# D08 positive breaks(jumps)
# D09.1 constant values following negative break
# D09.2 saturated plateaus
# G good

# ---------------------------------------------------------------------
# 1) CONFIGURATION: site-specific
# ---------------------------------------------------------------------
cfg <- list(
  # Savitzky-Golay derivatives (as flagit: window 3, polynomial 2)
  deriv_p        = 2,
  deriv_n        = 3,

  # point tests
  c01_max        = 0.5,   # C01: SM below this (% vol)            [flagit: 0]
  c03_sat        = 60,    # C03: SM above this (% vol)            [flagit C02: 60]
  d01_temp_max   = 1,     # D01: soil temperature below this (°C) [flagit: 0]
  d01_temp_valid = c(-40, 60), # D01: only temperatures in this range are used;
                               # NA or values outside (error codes) -> no D01

  # D04: SM rise without precipitation
  d04_rise15     = 1,     # rise over one step > this (% vol)     [flagit: rise over 1 h > 0]
  d04_rise_h     = 24,    # rise compared with value this many hours earlier
  d04_sm_win_h   = 25,    # window for 2 x sd of SM (h)
  d04_precip_max = 0.1,   # rain (that day + previous day, mm) below this = "no rain" [flagit: 0.2]
  rain_day_offset_h = 0,  # hours after 00:00 UTC at which a DWD precipitation day starts

  # D06: spikes
  d06_eq4_lo     = 0.96,  # SM(t)/SM(t-1) below this ...          [15-min; flagit: 0.85]
  d06_eq4_hi     = 1.04,  # ... or above this                     [15-min; flagit: 1.15]
  d06_eq5_lo     = 0.5,   # |d2(t-1)/d2(t+1)| within ...          [flagit: 0.8]
  d06_eq5_hi     = 1.5,   # ...                                   [flagit: 1.2]
  d06_var_win_h  = 25,    # relative variance window (h, centered)

  # D07: breaks
  d07_rel_change = 0.1,   # |change| / SM above this
  d07_abs_change = 1,     # |change| above this (% vol)
  d07_mean_win_h = 25,    # window for mean of 1st derivative (h, centered)
  d07_eq8_abs    = FALSE, # FALSE = signed mean as in flagit; TRUE = mean of |d1| (stricter)
  d07_eq9b_min   = 10,    # |d2(t) / d2(t+1)| above this          [flagit: d2(t)/d2(t+2)]

  # D09.1 / D09.2: plateaus of identical values (custom, not the ISMN D09)
  d09_1_min_h    = 12,
  d09_2_min_h    = 48
)


# =============================================================================
# 2) TIME-GRID HELPERS (gap-aware)
# =============================================================================

# most common time step in SECONDS
# (numeric first: diff() on POSIXct would return minutes for a 15-min grid)
ts_step <- function(times) {
  d <- diff(as.numeric(sort(unique(times))))
  d <- d[d > 0]
  if (!length(d)) return(NA_real_)
  tab <- table(d)
  as.numeric(names(tab)[which.max(tab)])
}

# window length in steps for a duration in hours (odd = can be centered)
win_steps <- function(hours, step, odd = FALSE) {
  w <- max(1L, as.integer(round(hours * 3600 / step)))
  if (odd && w %% 2 == 0) w <- w + 1L
  w
}

# value k steps earlier / later; NA unless exactly that timestamp exists
lag_ts <- function(values, times, k, step = ts_step(times)) {
  values[match(as.numeric(times) - k * step, as.numeric(times))]
}
lead_ts <- function(values, times, k, step = ts_step(times)) {
  values[match(as.numeric(times) + k * step, as.numeric(times))]
}

# fast, gap-aware rolling statistics
# The series is placed on a complete regular grid (missing timestamps -> NA).
# data.table::frollsum returns NA for any window that contains an NA, so a
# window only gets a value if it is unbroken AND complete -- the same rule as
# before, but computed in C instead of one R call per timestamp.
make_grid <- function(times, step) {
  t  <- as.numeric(times)
  on <- (t %% step) == 0                            # off-grid timestamps -> no value
  if (!any(on)) on <- ((t - min(t)) %% step) == 0   # grid not aligned to the clock
  t0 <- min(t[on])
  gi <- as.integer(round((t[on] - t0) / step)) + 1L
  list(on = on, gi = gi, G = max(gi), n = length(t))
}
to_grid   <- function(x, g) { v <- rep(NA_real_, g$G); v[g$gi] <- x[g$on]; v }
from_grid <- function(v, g) { out <- rep(NA_real_, g$n); out[g$on] <- v[g$gi]; out }

fsum <- function(v, w, align) data.table::frollsum(v, w, align = align, algo = "exact")

# rolling mean
g_mean <- function(v, w, align = "right") fsum(v, w, align) / w

# rolling sample standard deviation
g_sd <- function(v, w, align = "right") {
  s1 <- fsum(v, w, align); s2 <- fsum(v^2, w, align)
  sqrt(pmax((s2 - s1^2 / w) / (w - 1), 0))
}

# centered window WITHOUT its middle value: list(var = ..., mean = ...)
g_var_mean_excl <- function(v, w) {
  s1 <- fsum(v, w, "center") - v
  s2 <- fsum(v^2, w, "center") - v^2
  n  <- w - 1
  list(var = pmax((s2 - s1^2 / n) / (n - 1), 0), mean = s1 / n)
}

# peak shape (as flagit), vectorized: 0 = none, 1 = 1-step peak, 2 = 2-step flat top
# uses x(t-1), x(t), x(t+1), x(t+2) on the grid (NA across gaps -> 0)
g_peak <- function(v) {
  G  <- length(v)
  xm <- c(NA, v[-G]); x1 <- c(v[-1], NA); x2 <- c(v[-(1:2)], NA, NA)
  p1 <- (xm < v & v > x1) | (xm > v & v < x1)
  p2 <- (xm < v & v == x1 & x1 > x2) | (xm > v & v == x1 & x1 < x2)
  out <- ifelse(p1 %in% TRUE, 1, ifelse(p2 %in% TRUE, 2, 0))
  out[is.na(v)] <- 0
  out
}

# coverage overview per sensor: time step, regularity, unbroken segments
segment_summary <- function(df) {
  step <- ts_step(df$TIMESTAMP)
  t    <- as.numeric(df$TIMESTAMP[!is.na(df$SoilMoisture)])
  if (length(t) < 2 || is.na(step)) return(data.frame(step_min = NA))
  t_all <- as.numeric(df$TIMESTAMP)
  len_h <- as.numeric(table(cumsum(c(TRUE, diff(t) != step)))) * step / 3600
  data.frame(
    step_min    = step / 60,
    pct_regular = round(100 * mean(diff(t_all) == step), 1),  # intervals == step
    n_off_grid  = sum(t_all %% step != 0),                    # e.g. 10:14:59
    segments    = length(len_h),
    longest_h   = round(max(len_h), 1),
    n_ge_12h    = sum(len_h >= 12),
    n_ge_24h    = sum(len_h >= 24),
    n_ge_48h    = sum(len_h >= 48),
    pct_data_in_ge_25h = round(100 * sum(len_h[len_h >= 25]) / sum(len_h), 1)
  )
}

# ---------------------------------------------------------------------
# 3) HELPERS
# ---------------------------------------------------------------------
tag_pattern <- function(tag) paste0("(^|,)", gsub(".", "\\.", tag, fixed = TRUE), "(,|$)")

# add `tag` to qflag where condition is TRUE (NA counts as FALSE)
add_flag <- function(df, condition, tag) {
  if (!"qflag" %in% names(df)) df$qflag <- NA_character_
  idx <- which(condition)
  if (!length(idx)) return(df)
  idx <- idx[is.na(df$qflag[idx]) | !grepl(tag_pattern(tag), df$qflag[idx])]
  df$qflag[idx] <- ifelse(is.na(df$qflag[idx]), tag, paste(df$qflag[idx], tag, sep = ","))
  df
}

# Savitzky-Golay derivative m of SoilMoisture, computed per unbroken segment
add_savgol_deriv <- function(df, m, step, p = cfg$deriv_p, n = cfg$deriv_n) {
  out_col <- paste0("savgol", m)
  df[[out_col]] <- NA_real_
  valid <- which(!is.na(df$SoilMoisture))
  if (length(valid) < n) return(df)
  runs <- split(valid, cumsum(c(TRUE, diff(as.numeric(df$TIMESTAMP[valid])) != step)))
  for (r in runs) {
    if (length(r) >= n)
      df[[out_col]][r] <- signal::sgolayfilt(df$SoilMoisture[r], p = p, n = n, m = m)
  }
  df
}

count_flag <- function(list_of_df, tag) {
  sum(vapply(list_of_df, function(df) sum(grepl(tag_pattern(tag), df$qflag)), integer(1)))
}

# =============================================================================
# 4) QC
# =============================================================================
qc_sensor <- function(df, rain = NULL) {
  if (is.null(df) || !nrow(df)) return(NULL)
  if (!"SoilMoisture" %in% names(df) || all(is.na(df$SoilMoisture))) {
    message("  sensor ", df$ID[1], ": no SoilMoisture data -> skipped")
    return(NULL)
  }
  df$qflag <- NA_character_
  TS   <- df$TIMESTAMP
  SM   <- df$SoilMoisture
  step <- ts_step(TS)
  if (is.na(step)) { df$qflag <- "G"; return(df) }

  w_d04_sd   <- win_steps(cfg$d04_sm_win_h,   step)
  w_d04_rise <- win_steps(cfg$d04_rise_h,     step)
  w_d06_var  <- win_steps(cfg$d06_var_win_h,  step, odd = TRUE)
  w_d07_mean <- win_steps(cfg$d07_mean_win_h, step, odd = TRUE)
  w_d09_1    <- win_steps(cfg$d09_1_min_h,    step)
  w_d09_2    <- win_steps(cfg$d09_2_min_h,    step)

  g <- make_grid(TS, step)          # regular grid for fast rolling windows
  SMg <- to_grid(SM, g)

  # derivatives (per unbroken segment)
  df <- add_savgol_deriv(df, m = 1, step = step)
  df <- add_savgol_deriv(df, m = 2, step = step)
  d1 <- df$savgol1
  d2 <- df$savgol2

  # changes between grid-adjacent values
  df$abs_change <- SM - lag_ts(SM, TS, 1, step)
  df$rel_change <- abs(df$abs_change) / ifelse(SM > 0, SM, NA_real_)

  # C01 / C03 / D01
  df <- add_flag(df, SM < cfg$c01_max, "C01")
  df <- add_flag(df, SM > cfg$c03_sat, "C03")
  # D01 only where a valid soil temperature exists: missing values (NA) and
  # logger error codes (e.g. -9999, outside the plausible range) are skipped
  if ("SoilTemp" %in% names(df)) {
    ts_valid <- !is.na(df$SoilTemp) &
                df$SoilTemp >= cfg$d01_temp_valid[1] &
                df$SoilTemp <= cfg$d01_temp_valid[2]
    df <- add_flag(df, ts_valid & df$SoilTemp < cfg$d01_temp_max, "D01")
  }

  # D04: SM rise without precipitation (daily DWD totals)
  # no rain = (that day + previous day) below threshold; missing rain -> no flag
  if (!is.null(rain)) {
    day     <- as.Date(lubridate::with_tz(TS, "UTC") - cfg$rain_day_offset_h * 3600,
                       tz = "UTC")
    p_today <- rain$precip[match(day,     rain$date)]
    p_yday  <- rain$precip[match(day - 1, rain$date)]

    df$precip    <- p_today
    df$precip2   <- p_today + p_yday
    df$std_x2    <- from_grid(g_sd(SMg, w_d04_sd, "right") * 2, g)
    df$rise24h   <- SM - lag_ts(SM, TS, w_d04_rise, step)
    df$rise15min <- df$abs_change

    df <- add_flag(df,
      df$rise15min > cfg$d04_rise15 &
      df$rise24h   > df$std_x2 &
      df$precip2   < cfg$d04_precip_max,
      "D04")
  }

  # D06: spikes (Dorigo eq. 4-6)
  df$eq4  <- round(SM / lag_ts(SM, TS, 1, step), 3)                                 # SM(t)/SM(t-1)
  df$eq5  <- round(abs(lag_ts(d2, TS, 1, step) / lead_ts(d2, TS, 1, step)), 3)      # d2(t-1)/d2(t+1)
  vm      <- g_var_mean_excl(SMg, w_d06_var)          # 25 h, centered, excl. t
  df$eq6  <- abs(from_grid(vm$var / vm$mean, g))
  df$peak <- from_grid(g_peak(SMg), g)
  df$peak[is.na(df$peak)] <- 0
  df$spike_2h <- lag_ts(df$peak, TS, 1, step) > 1   # previous step was a flat-top peak

  spike <- is.finite(df$eq4) & is.finite(df$eq5) & is.finite(df$eq6) &
    ((df$eq4 > cfg$d06_eq4_hi | df$eq4 < cfg$d06_eq4_lo) | df$spike_2h %in% TRUE) &
    df$eq5 > cfg$d06_eq5_lo & df$eq5 < cfg$d06_eq5_hi &
    df$eq6 < 1 & df$peak > 0
  df$spike <- spike
  df <- add_flag(df,
    spike | (lag_ts(spike, TS, 1, step) %in% TRUE & df$spike_2h %in% TRUE),
    "D06")

  # D07: breaks (Dorigo eq. 7-9)
  # eq8: 10 x mean of the 1st derivative over the window. flagit averages the
  # SIGNED derivative; set cfg$d07_eq8_abs = TRUE to average |d1| instead.
  d1_for_mean <- if (isTRUE(cfg$d07_eq8_abs)) abs(d1) else d1
  df$eq8  <- abs(from_grid(g_mean(to_grid(d1_for_mean, g), w_d07_mean, "center"), g) * 10)
  df$eq9a <- round(abs(d2 / lag_ts(d2, TS, 1, step)), 1)
  df$eq9b <- abs(d2 / lead_ts(d2, TS, 1, step))

  df <- add_flag(df,
    df$rel_change > cfg$d07_rel_change &
    abs(df$abs_change) > cfg$d07_abs_change &
    abs(d1) > df$eq8 & abs(abs(d1) - df$eq8) > 1e-2 &
    abs(df$eq9a - 1) <= 1e-2 &
    df$eq9b > cfg$d07_eq9b_min,
    "D07")

  # D09.1 / D09.2: plateaus of identical values
  # (custom test, not the ISMN D09). A plateau = consecutive grid timestamps
  # with exactly the same value; it ends at a value change, a missing value
  # or a time gap. The ENTIRE plateau is flagged once it lasts long enough.
  n_row     <- nrow(df)
  sm_chr    <- as.character(SM)
  gap_break <- c(TRUE, diff(as.numeric(TS)) != step)
  val_break <- c(TRUE, sm_chr[-1] != sm_chr[-n_row])
  val_break[is.na(val_break)] <- TRUE
  run_id    <- cumsum(gap_break | val_break)
  run_len   <- as.integer(ave(rep(1L, n_row), run_id, FUN = length))
  run_len[is.na(SM)] <- 0L
  df$plateau_h <- run_len * step / 3600

  df <- add_flag(df, run_len >= w_d09_1, "D09.1")
  df <- add_flag(df, run_len >= w_d09_2, "D09.2")

  # G: good, no flag
  df$qflag_aqua <- dplyr::case_when(
    is.na(df$qflag) ~ "11",                    # missing SM: poor
    grepl("(^|,)(C01|C03|D01|D09\\.2)(,|$)", df$qflag) ~ "11",
    grepl("(^|,)(D04|D06|D07|D09\\.1)(,|$)", df$qflag) ~ "21",
    TRUE ~ "31")

# ---------------------------------------------------------------------
# 5) RUN
# ---------------------------------------------------------------------
list_flagged <- purrr::compact(purrr::map(list_SM_5, qc_sensor, rain = rain_daily,
                                          .progress = "QC"))
stopifnot(length(list_flagged) > 0)
stopifnot(all(vapply(list_flagged, function(df)
  all(c("TIMESTAMP", "SoilMoisture", "qflag") %in% names(df)) && !anyNA(df$qflag),
  logical(1))))

# summary
TAGS <- c("C01", "C03", "D01", "D04", "D06", "D07", "D09.1", "D09.2")
flag_summary <- sapply(TAGS, count_flag, list_of_df = list_flagged)
print(flag_summary)
print(sort(table(unlist(lapply(list_flagged, `[[`, "qflag"))), decreasing = TRUE))

# ---------------------------------------------------------------------
# 6) EXPORT
# ---------------------------------------------------------------------
for (id in names(list_flagged)) {
  df <- list_flagged[[id]]
  df$qflag_aqua <- dplyr::case_when(
    grepl("(^|,)(C01|C03|D01|D09\\.2)(,|$)", df$qflag) ~ "11",
    grepl("(^|,)(D04|D06|D07|D09\\.1)(,|$)", df$qflag) ~ "21",
    TRUE ~ "31")
  df <- as.data.frame(dplyr::select(df, dplyr::any_of(c(
    "TIMESTAMP", "SoilMoisture", "ID", "qflag", "qflag_aqua",
    "SoilTemp", "Permittivity", "precip"))))
  df$TIMESTAMP <- format(df$TIMESTAMP, "%Y-%m-%d %H:%M:%S")   # CET, no DST
  write.csv(df, file.path(OUT_DIR, paste0(id, ".csv")), row.names = FALSE)
}
message("Saved ", length(list_flagged), " sensor files to ", OUT_DIR)


