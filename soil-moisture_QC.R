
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
  tz            = "CET",  # timezone for date conversion (e.g., for daily precip)
  deriv_p       = 2,     # SG polynomial degree
  deriv_n       = 3,     # SG window (n = p+1 -> pure derivative, no smoothing)
  c01_max       = 0.5,  # SM below this (%)
  c03_sat       = 60,   # SM above saturation point (%)
  d01_temp_max  = 1,     # negative soil temperature 
  d04_rise15    = 1,   # 15-min rise threshold
  d04_precip_win= 96,    # 24h precip window (15-min steps)
  d04_sm_win    = 100,   # SM sd window
  d04_precip_max= 0.1,   # max precip in window for "no rain"
  d06_var_win   = 25,    # 25h variance window (center)
  d06_peak_win  = 4,     # peak detection window
  d07_mean_win  = 100,   # eq8 rolling mean window
  d09_12h       = 48,    # 12h in 15-min steps
  d09_24h       = 96,
  d09_48h       = 192
)


# =====================================================================
# TIMESTAMP-GRID HELPERS
#
# Every window / lag / lead / run in the QC is built on the timestamp
# grid: an operation only "sees" rows whose timestamps are contiguous
# on the regular logger grid. Across a gap -> NA, so no QC test can
# fire on values that are not truly separated by the nominal interval.
# =====================================================================

# modal spacing of the timestamp grid, in seconds
ts_step <- function(times) {
  d <- as.numeric(diff(sort(unique(times))))
  d <- d[d > 0]
  if (!length(d)) return(NA_real_)
  tab <- table(d)
  as.numeric(names(tab)[which.max(tab)])
}

# drop-in replacement for rollapply/rollapplyr:
# FUN only runs when the rows zoo selected are step-contiguous in time
roll_ts <- function(values, times, width, FUN, align = "right",
                    fill = NA, partial = FALSE, ...) {
  stopifnot(length(values) == length(times))
  step <- ts_step(times)
  if (is.na(step)) return(rep(fill, length(values)))

  wrapped <- function(m, ...) {
    if (all(diff(m[, 2]) == step)) FUN(m[, 1], ...) else fill
  }

  zoo::rollapply(
    cbind(values, as.numeric(times)),
    width = width, FUN = wrapped, align = align,
    fill = fill, partial = partial, by.column = FALSE, ...
  )
}

# timestamp-aware lag/lead: NA unless the exact target timestamp
# (t -/+ k*step) exists on the grid
lag_ts <- function(values, times, k) {
  step <- ts_step(times)
  idx  <- match(times - k * step, times)
  out  <- values[idx]
  out[is.na(idx)] <- NA_real_
  out
}
lead_ts <- function(values, times, k) {
  step <- ts_step(times)
  idx  <- match(times + k * step, times)
  out  <- values[idx]
  out[is.na(idx)] <- NA_real_
  out
}

# ---------------------------------------------------------------------
# 5) HELPERS
# ---------------------------------------------------------------------
# anchored pattern for a tag (avoids partial matches like "D1" in "D10")
tag_pattern <- function(tag) paste0("(^|,)", tag, "(,|$)")

# flag appender:  add_flag(df, <logical vector>, "TAG")
add_flag <- function(df, condition, tag) {
  if (is.null(df)) return(df)
  if (!"qflag" %in% names(df)) df$qflag <- NA_character_

  idx <- which(condition)                      # treats NA as FALSE
  if (length(idx) == 0) return(df)

  existing <- df$qflag[idx]
  has_tag  <- !is.na(existing) &
              grepl(paste0("(^|,)", tag, "(,|$)"), existing)
  new_idx  <- idx[!has_tag]

  df$qflag[new_idx] <- ifelse(
    is.na(df$qflag[new_idx]),
    tag,
    paste(df$qflag[new_idx], tag, sep = ",")
  )
  df
}

# 1 & 2 derivatives of soil moisture (Savitzky-Golay filter following Dorigo et al. 2013)
add_savgol_deriv <- function(df, col = "SoilMoisture", m = 1,
                             p = cfg$deriv_p, n = cfg$deriv_n) {
  if (is.null(df) || !col %in% names(df) ||
      !"TIMESTAMP" %in% names(df)) return(df)

  out_col <- paste0("savgol", m)
  df[[out_col]] <- NA_real_

  valid_idx <- which(!is.na(df[[col]]))
  if (length(valid_idx) < n) return(df)

  step <- ts_step(df$TIMESTAMP)
  if (is.na(step)) {
    # no resolvable grid (< 2 distinct timestamps): fall back to
    # row-contiguity, matching the old behavior
    brk <- c(TRUE, diff(valid_idx) > 1L)
  } else {
    brk <- c(TRUE, diff(as.numeric(df$TIMESTAMP[valid_idx])) != step)
  }
  runs <- split(valid_idx, cumsum(brk))

  for (r in runs) {
    if (length(r) >= n) {
      df[[out_col]][r] <- signal::sgolayfilt(df[[col]][r], p = p, n = n, m = m)
    }
  }
  df
}

# variance / mean over 25h window excluding current value
rolling_var_excl <- function(x) {
  if (length(x) <= 1) return(NA_real_)
  var(x[-(length(x) %/% 2 + 1)])
}
rolling_mean_excl <- function(x) {
  if (length(x) <= 1) return(NA_real_)
  mean(x[-(length(x) %/% 2 + 1)])
}

# peak detector: 0 = none, 1 = 1-step peak, 2 = 2-step (flat-top) peak
peak_D06 <- function(x) {
  if (anyNA(x)) return(0L)
  if (length(x) == 3) {
    if ((x[1] > x[2] & x[2] < x[3]) |
        (x[1] < x[2] & x[2] > x[3])) return(1L)
  } else if (length(x) > 3) {
    if ((x[1] > x[2] & x[2] == x[3] & x[3] < x[4]) |
        (x[1] < x[2] & x[2] == x[3] & x[3] > x[4])) return(2L)
  }
  0L
}

count_flag <- function(list_of_df, tag) {
  sum(vapply(list_of_df, function(df) {
    if (is.null(df) || !"qflag" %in% names(df)) return(0L)
    sum(grepl(tag_pattern(tag), df$qflag), na.rm = TRUE)
  }, integer(1)))
}

# ---------------------------------------------------------------------
# 6) QC FUNCTIONS
# ---------------------------------------------------------------------
qc_plot <- function(df, rain = NULL) {
  if (is.null(df) || nrow(df) == 0) return(df)

  if (!"qflag" %in% names(df)) df$qflag <- NA_character_
  ts <- df$TIMESTAMP   # shorthand; assumes sorted+deduped (guaranteed upstream)

  # derivatives (gap-aware runs)
  df <- add_savgol_deriv(df, m = 1)
  df <- add_savgol_deriv(df, m = 2)

  # C01 / C03 / D01 (point tests, no windows)
  df <- add_flag(df, df$SoilMoisture < cfg$c01_max, "C01")
  df <- add_flag(df, df$SoilMoisture > cfg$c03_sat, "C03")
  if ("SoilTemp" %in% names(df)) {
    df <- add_flag(df, df$SoilTemp < cfg$d01_temp_max, "D01")
  }

  # ------------------------------------------------------------------
  # D04: SM rise without precipitation
  # ------------------------------------------------------------------
  if (!is.null(rain) && "TIMESTAMP" %in% names(df)) {

    if (anyDuplicated(rain$TIMESTAMP)) {
      warning("D04: duplicate timestamps in rain table -- aggregating with sum()")
      rain <- stats::aggregate(precip ~ TIMESTAMP, data = rain, FUN = sum)
    }

    df <- dplyr::left_join(df, rain, by = "TIMESTAMP")
    if (!"precip" %in% names(df)) {
      stop("D04: rain table has no 'precip' column -- check the join.")
    }
    df$precip[is.na(df$precip)] <- 0   # NOTE: "no data" == "no rain"

    df <- df %>% mutate(
      precip2   = roll_ts(precip, TIMESTAMP, cfg$d04_precip_win,
                          sum, align = "right"),
      std_x2    = roll_ts(SoilMoisture, TIMESTAMP, cfg$d04_sm_win,
                          function(x) sd(x, na.rm = FALSE) * 2,
                          align = "right"),
      rise24h   = lag_ts(SoilMoisture, TIMESTAMP, cfg$d04_precip_win),
      rise15min = lag_ts(SoilMoisture, TIMESTAMP, 1)
    )
    df <- add_flag(df,
      !is.na(df$rise15min) & !is.na(df$rise24h) & !is.na(df$std_x2) &
      !is.na(df$precip2) &
      df$rise15min > cfg$d04_rise15 &
      df$rise24h   > df$std_x2 &
      df$precip2 < cfg$d04_precip_max,
      "D04")
  }

  # D06: spikes
  df <- df %>% mutate(
    # FIX: lag/lead now grid-aware -- ratios are only formed between
    # values exactly 1 (eq4, eq9a, eq9b) or 2 (eq5) steps apart
    eq4 = suppressWarnings(round(
      SoilMoisture / lag_ts(SoilMoisture, TIMESTAMP, 1), 3)),
    eq5 = lag_ts(
      round(abs(savgol2 / lead_ts(savgol2, TIMESTAMP, 2)), 3),
      TIMESTAMP, 1),
    eq6_I   = suppressWarnings(abs(
                roll_ts(SoilMoisture, TIMESTAMP, cfg$d06_var_win,
                        rolling_var_excl,  align = "center") /
                roll_ts(SoilMoisture, TIMESTAMP, cfg$d06_var_win,
                        rolling_mean_excl, align = "center"))),
    eq6_II  = roll_ts(SoilMoisture, TIMESTAMP, cfg$d06_peak_win,
                      peak_D06, align = "center", fill = 0L, partial = TRUE),
    eq6_spike2h = as.numeric(lag_ts(eq6_II, TIMESTAMP, 1) > 1),
    eq6_spike = as.numeric(
      !is.na(eq4) & is.finite(eq4) &
      !is.na(eq5) & !is.na(eq6_I) & is.finite(eq6_I) &
      !is.na(eq6_spike2h) &
      ((eq4 > 1.04 | eq4 < 0.96) | eq6_spike2h > 0) &
      eq5 > 0.5 & eq5 < 1.5 &
      eq6_I < 1 & eq6_II > 0
    )
  )
  # FIX: the "carry flag to next timestamp" lag is grid-aware too
  df <- add_flag(df,
    df$eq6_spike > 0 |
      (lag_ts(df$eq6_spike, df$TIMESTAMP, 1) > 0 & df$eq6_spike2h > 0),
    "D06")

  # D07 (drops) / D08 (jumps)
 df <- df %>% mutate(
    # FIX: abs_change was c(NA, diff(SM)) -- row-based, so across a gap
    # it measured the change over an arbitrary span. Now defined only
    # between grid-adjacent timestamps.
    abs_change = SoilMoisture - lag_ts(SoilMoisture, TIMESTAMP, 1),
    rel_change = abs(abs_change) /
                 dplyr::if_else(SoilMoisture > 0, SoilMoisture, NA_real_),
    eq8  = abs(roll_ts(savgol1, TIMESTAMP, cfg$d07_mean_win,
                       mean, na.rm = TRUE, align = "center") * 10),
    eq9a = round(abs(savgol2 / lag_ts(savgol2, TIMESTAMP, 1)), 1),
    eq9b = suppressWarnings(abs(savgol2 / lead_ts(savgol2, TIMESTAMP, 1)))
  )
  df <- add_flag(df,
    !is.na(df$rel_change) &
    df$rel_change > 0.1 &
    abs(df$abs_change) > 1 &
    abs(df$savgol1) > abs(df$eq8) &
    abs(df$savgol1 - df$eq8) > 1e-2 &
    abs(df$eq9a - 1) <= 1e-2 &
    !is.na(df$eq9b) & df$eq9b > 10,
    "D07")

  # D09.1: invariant values for >= 12h
df$abs_var_12h <- roll_ts(df$SoilMoisture, df$TIMESTAMP, cfg$d09_12h,
                            var, align = "right")
  df$abs_var_24h <- roll_ts(df$SoilMoisture, df$TIMESTAMP, cfg$d09_24h,
                            var, align = "right")
  df <- add_flag(df,
    !is.na(df$abs_var_12h) &
    df$abs_var_12h == 0 & df$rel_change == 0,
    "D09.1")

  # ------------------------------------------------------------------
  # D09.2: exact same value for 48h
  # FIX: run-length now breaks at timestamp gaps -- a constant value
  # interrupted by a missing hour no longer counts as one 48h run
  # ------------------------------------------------------------------
  if (nrow(df) >= cfg$d09_48h) {
    step   <- ts_step(df$TIMESTAMP)
    sm_chr <- ifelse(is.na(df$SoilMoisture), "__NA__", as.character(df$SoilMoisture))

    if (is.na(step)) {
      gap_break <- rep(FALSE, nrow(df))
    } else {
      gap_break <- c(TRUE, diff(as.numeric(df$TIMESTAMP)) != step)
    }
    val_break <- c(TRUE, sm_chr[-1] != sm_chr[-length(sm_chr)])

    run_id <- cumsum(gap_break | val_break)
    df$const48_run <- as.integer(ave(rep(1L, nrow(df)), run_id, FUN = sum))

    df <- add_flag(df,
      df$const48_run >= cfg$d09_48h & !is.na(df$rel_change) & df$rel_change == 0,
      "D09.2")
  } else {
    df$const48_run <- NA_integer_
  }

  df$qflag[is.na(df$qflag)] <- "G"
  df
}

# ---------------------------------------------------------------------
# 7) RUN
# ---------------------------------------------------------------------
list_flagged <- lapply(list_SM_5, qc_plot, rain = df_rain_47m_15min)

# ---------------------------------------------------------------------
# 8) SANITY CHECKS
# ---------------------------------------------------------------------

stopifnot(all(vapply(list_flagged, function(df)
  !any(grepl("(^|,)NA(,|$)", df$qflag), na.rm = TRUE), logical(1))))

# every frame has the essential columns
stopifnot(all(vapply(list_flagged, function(df)
  all(c("TIMESTAMP", "SoilMoisture", "qflag") %in% names(df)), logical(1))))

# ---------------------------------------------------------------------
# 9) SUMMARY
# ---------------------------------------------------------------------
tags <- c("C01", "C03", "D01", "D04", "D06", "D07", "D09.1", "D09.2")
flag_summary <- sapply(tags, count_flag, list_of_df = list_flagged)
print(flag_summary)

# flag-combination distribution across all plot
print(sort(table(unlist(lapply(list_flagged, function(df) df$qflag))),
           decreasing = TRUE))

# ---------------------------------------------------------------------
# 10) EXPORT
# ---------------------------------------------------------------------
list_flagged <- lapply(list_flagged, function(df) {
  df <- df %>%
    mutate(
      qflag_aqua = case_when(
        grepl("(^|,)(C01|C03|D01|D09\\.2)(,|$)", qflag) ~ "11",
        grepl("(^|,)(D04|D06|D07|D09\\.1)(,|$)", qflag) ~ "21",
        TRUE ~ "31"
      )
    ) %>%
    dplyr::select(dplyr::any_of(c("TIMESTAMP", "SoilMoisture", "ID",
                                  "qflag", "qflag_aqua",
                                  "SoilTemp", "Permittivity", "precip")))
  df
})

                 if (exists("list_flagged_2")) {
  all_ids <- union(names(list_flagged), names(list_flagged_2))
  list_flagged_all <- lapply(all_ids, function(id) {
    df1 <- list_flagged[[id]]; df2 <- list_flagged_2[[id]]
    out <- dplyr::bind_rows(df1, df2)
    if ("TIMESTAMP" %in% names(out)) out <- dplyr::arrange(out, TIMESTAMP)
    out
  })
  names(list_flagged_all) <- all_ids
}

dir.create(OUT_DIR, showWarnings = FALSE)

export_list <- if (exists("list_flagged_all")) list_flagged_all else list_flagged

invisible(purrr::imap(export_list, function(df, id) {
  if (is.null(df) || nrow(df) == 0) return(NULL)
  df$TIMESTAMP <- format(df$TIMESTAMP, "%Y-%m-%d %H:%M:%S")
  readr::write_csv(df, file.path(OUT_DIR, paste0(id, ".csv")))
  }))

