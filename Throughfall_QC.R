# =============================================================================
# =============================================================================
# Throughfall (TF) & stemflow (STEM) tipping-bucket QC
#
# Flags suspicious 15-min tipping-bucket series (qflag codes), converts tips
# to water depth, and assigns Aquarius quality flags:
#   31 = good | 21 = fair | 11 = poor 

library(dplyr)
library(tidyr)
library(zoo)    
library(tibble)

# -----------------------------------------------------------------------------
# Constants & calibration
# ----------------------------------------------------------------------------- 
bucket_gutter_area_cm2 <- 3214

calibration_TF <- tibble::tribble(
  ~ID,    ~calibrationfactor,
  60781,  5.6,
  60782,  5.3,
  60783,  5.3,
  60784,  5.3,
  60785,  6.3
)

calibration_STEM <- tibble::tribble(
  ~ID,    ~calibrationfactor,
  60786,  14.3,
  60787,  6.7,
  60788,  7.1,
  60789,  5.6,
  60790,  5.6,
  60791,  20,
  60792,  8.3,
  60793,  12.5,
  60794,  7.1,
  60795,  5.6,
  60796,  5.6,
  60797,  5.6,
  60798,  5.6
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

# Append `tag` to qflag where `cond` is TRUE. NA conditions never flag --
# this prevents missing data at series edges from wiping existing flags.
add_flag <- function(qflag, cond, tag) {
  ifelse(!is.na(cond) & cond,
         ifelse(is.na(qflag) | qflag == "", tag, paste(qflag, tag, sep = ",")),
         qflag)
}

# -----------------------------------------------------------------------------
# 1. Interval-level flags
# -----------------------------------------------------------------------------
flag_tip_series <- function(df,
                            interval_min      = 15,
                            upper_boundary    = 450,  # C02
                            pre_window_h      = 12,   # D01A dry-before window
                            post_window_h     = 4,    # D01A dry-after window
                            prev1h_h          = 1,    # D01B lookback for a rain burst
                            next_dry_h        = 2,    # D01B dry lookahead after the burst
                            precip_event_mm   = 5,    # D01B rain depth that should produce tips
                            single_tip_half_h = 8,    # D02 isolated-tip half-window
                            snow_temp_c       = 2,    # D03A/B threshold
                            low_intensity_mmh = 1,    # F01 "low intensity"
                            min_stuck_run     = 2) 
# -----------------------------------------------------------------------------
# 2. Event segmentation (minimum inter-event time) + event-level flags
# -----------------------------------------------------------------------------

# New event starts at a wet timestep if the gap since the previous wet
# timestep is >= mit_hours
  
build_rain_events <- function(df, mit_hours = 6) {
  df %>%
    group_by(TIMESTAMP) %>%
    summarise(precip = if (all(is.na(precip))) NA_real_ else max(precip, na.rm = TRUE),
              .groups = "drop") %>%
    arrange(TIMESTAMP) %>%
    mutate(wet = !is.na(precip) & precip > 0) %>%
    mutate(last_wet_time = if_else(wet, TIMESTAMP, as.POSIXct(NA))) %>%
    tidyr::fill(last_wet_time, .direction = "down") %>%
    mutate(
      gap_h     = as.numeric(difftime(TIMESTAMP, lag(last_wet_time), units = "hours")),
      new_event = wet & (is.na(gap_h) | gap_h >= mit_hours)
    ) %>%
    mutate(event_id_qc = cumsum(replace_na(new_event, FALSE))) %>%
    mutate(event_id_qc = na_if(event_id_qc, 0)) %>%
    select(TIMESTAMP, event_id_qc)
}

# G01: event with real rainfall but zero tips
add_event_no_tips_flag <- function(df, rain_events, precip_event_mm = 5) {
  event_flags <- df %>%
    left_join(rain_events, by = "TIMESTAMP") %>%
    filter(!is.na(event_id_qc)) %>%
    group_by(ID, event_id_qc) %>%
    summarise(
      event_precip = if (all(is.na(precip))) NA_real_ else sum(precip, na.rm = TRUE),
      event_tips   = if (all(is.na(tips)))   NA_real_ else sum(tips, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(G01 = !is.na(event_precip) & !is.na(event_tips) &
                  event_precip >= precip_event_mm & event_tips == 0)

  df %>%
    left_join(event_flags %>% select(ID, event_id_qc, G01),
              by = c("ID", "event_id_qc")) %>%
    mutate(qflag = add_flag(qflag, G01, "G01")) %>%
    select(-G01)
}

# G02: event depth/precip ratio implausibly high
add_event_ratio_flag <- function(df_depth, ratio_max = 1.5, precip_event_mm = 5) {
  event_ratio <- df_depth %>%
    filter(!is.na(event_id_qc)) %>%
    group_by(ID, event_id_qc) %>%
    summarise(
      event_precip = if (all(is.na(precip)))   NA_real_ else sum(precip, na.rm = TRUE),
      event_depth  = if (all(is.na(depth_raw))) NA_real_ else sum(depth_raw, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      ratio = ifelse(!is.na(event_precip) & event_precip >= precip_event_mm,
                     event_depth / event_precip, NA_real_),
      G02   = !is.na(ratio) & ratio > ratio_max
    )

  df_depth %>%
    left_join(event_ratio %>% select(ID, event_id_qc, G02),
              by = c("ID", "event_id_qc")) %>%
    mutate(qflag = add_flag(qflag, G02, "G02")) %>%
    select(-G02)
}


# -----------------------------------------------------------------------------
# 3. Depth conversion + tiering
# -----------------------------------------------------------------------------

finalize_depth <- function(df, calibration_table, catch_area_cm2) {
  df <- df %>%
    mutate(ID = as.numeric(ID)) %>%
    left_join(calibration_table, by = "ID")

  missing_cal <- unique(df$ID[is.na(df$calibrationfactor)])
  if (length(missing_cal) > 0)
    stop("finalize_depth(): no calibration factor for ID: ",
         paste(missing_cal, collapse = ", "))

  df %>%
    mutate(
      # tips * factor [mL] / catch area [cm2] -> mL/cm2; * 10 -> mm
      depth_raw = round(tips * calibrationfactor / catch_area_cm2 * 10, 2),
      date      = as.Date(TIMESTAMP)
    )
}

apply_tiers <- function(df) {
  df %>%
    mutate(
      aqua_flag = case_when(
        grepl("C02|D03A|D03B|E01|G01|G02", qflag) ~ 21,  # fair
        grepl("D01A|D01B|D02", qflag)             ~ 11,  # poor
        TRUE                                      ~ 31   # good
      ),
      depth = if_else(aqua_flag == 31, depth_raw, NA_real_)
    )
}
# -----------------------------------------------------------------------------
# 4. Pipeline wrapper
# -----------------------------------------------------------------------------

      
