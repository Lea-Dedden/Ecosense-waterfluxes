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
