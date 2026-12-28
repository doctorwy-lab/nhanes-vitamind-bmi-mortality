###############################################################################
# Project : Vitamin D deficiency x Obesity comorbidity (Direction 3)
# Script  : nhanes_dir3_baseline.R
# Purpose : Batch-read NHANES 2007-2018 (6 cycles) XPT files, reconstruct
#           6-cycle MEC weights and unique pseudo-strata, derive the 4-level
#           joint exposure phenotype, link 2019 Public-use LMF, and produce
#           weighted baseline characteristics (Table 1) + flow counts.
# Data    : CDC official endpoints (see download_nhanes.py)
#           - XPT : https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/<YYYY>/DataFiles/
#           - LMF : https://ftp.cdc.gov/pub/health_statistics/nchs/datalinkage/linked_mortality/
# Run     : Rscript nhanes_dir3_baseline.R
#           (or set DOWNLOAD_IF_MISSING <- TRUE to fetch data automatically)
# Output  : output/flow_counts.csv
#           output/table1_baseline.csv
#           output/analysis_df.rds      (ready for Cox / RERI / RCS scripts)
#           output/baseline_log.txt
# Caveats : Weighted estimates use WTMEC6YR = WTMEC2YR / 6.
#           Pseudo-strata are made unique across cycles by adding
#           (cycle_index - 1) * 15 to SDMVSTRA; SDMVPSU stays within cycle.
###############################################################################

## =============================================================================
## 0. Configuration
## =============================================================================
BASE_DIR   <- getwd()                       # run from this script's directory
DATA_DIR   <- file.path(BASE_DIR, "data")
NHANES_DIR <- file.path(DATA_DIR, "nhanes")
LMF_DIR    <- file.path(DATA_DIR, "lmf")
OUT_DIR    <- file.path(BASE_DIR, "output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

DOWNLOAD_IF_MISSING <- FALSE                # set TRUE to auto-download from CDC
CYCLES <- data.frame(
  start_year = c(2007L, 2009L, 2011L, 2013L, 2015L, 2017L),
  suffix     = c("E",    "F",    "G",    "H",    "I",    "J"),
  cycle_idx  = 1:6,
  stringsAsFactors = FALSE
)
N_CYCLES <- nrow(CYCLES)

# Definition of the joint exposure phenotype
VITD_CUTOFF  <- 50     # nmol/L, 25(OH)D < 50 = deficiency
BMI_CUTOFF   <- 30     # kg/m^2, BMI >= 30 = obesity
AGE_MIN      <- 20     # adults only (LMF public-use covers >=18)

# File -> variables required for the baseline analysis
# Missing variables are reported explicitly instead of failing silently.
# Verified against CDC codebooks for all 6 cycles (see output/baseline_log.txt).
# Key corrections from the protocol draft:
#   - MECMONTH is NOT in public DEMO files; RIDEXMON (Nov-Apr / May-Oct) is the
#     only season proxy available in public data.
#   - CRP: CRP_E/F (LBXCRP) for 2007-2010, HSCRP_I/J (LBXHSCRP) for 2015-2018;
#     no CRP measurement in 2011-2014.
#   - Alcohol: ALQ101 for 2007-2016, ALQ111 for 2017-2018; ALQ130 all cycles.
#   - Liver enzymes in BIOPRO: LBXSATSI (ALT), LBXSASSI (AST), LBXSGTSI (GGT).
FILE_VARS <- list(
  DEMO   = c("SEQN", "RIDAGEYR", "RIAGENDR", "RIDRETH1", "RIDEXPRG",
             "DMDEDUC2", "INDFMPIR", "RIDEXMON", "WTMEC2YR",
             "SDMVSTRA", "SDMVPSU", "SDDSRVYR"),
  VID    = c("SEQN", "LBXVIDMS", "LBXVD2MS", "LBXVD3MS"),
  BMX    = c("SEQN", "BMXBMI", "BMXWAIST", "BMXHT", "BMXWT"),
  BPX    = c("SEQN", "BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4",
             "BPXDI1", "BPXDI2", "BPXDI3", "BPXDI4"),
  TCHOL  = c("SEQN", "LBXTC"),
  TRIGLY = c("SEQN", "LBXTR", "WTSAF2YR"),
  HDL    = c("SEQN", "LBDHDD"),
  GLU    = c("SEQN", "LBXGLU"),
  GHB    = c("SEQN", "LBXGH"),
  SMQ    = c("SEQN", "SMQ020", "SMQ040"),
  ALQ    = c("SEQN", "ALQ101", "ALQ111", "ALQ130"),
  PAQ    = c("SEQN", "PAQ605", "PAQ610", "PAQ620",
             "PAQ635", "PAQ640", "PAQ650", "PAQ665"),
  DIQ    = c("SEQN", "DIQ010"),
  BPQ    = c("SEQN", "BPQ020", "BPQ040A"),
  MCQ    = c("SEQN", "MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"),
  BIOPRO = c("SEQN", "LBXSCR", "LBXSCA", "LBXSAL", "LBXSPH",
             "LBXSATSI", "LBXSASSI", "LBXSGTSI"),
  ALB_CR = c("SEQN", "URXUMA", "URXUCR"),
  CRP    = c("SEQN", "LBXCRP"),             # CRP_E / CRP_F
  HSCRP  = c("SEQN", "LBXHSCRP"),           # HSCRP_I / HSCRP_J
  LUX    = c("SEQN", "LUXCAPM", "LUXCPIQR", "LUXSMED", "LUAXSTAT")
)

log_lines <- character(0)
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  log_lines <<- c(log_lines, msg)
}
flush_log <- function() writeLines(log_lines, file.path(OUT_DIR, "baseline_log.txt"))

## =============================================================================
## 1. Package check
## =============================================================================
required_pkgs <- c("haven", "survey", "dplyr", "tidyr", "readr")
missing_pkgs  <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing packages: ", paste(missing_pkgs, collapse = ", "),
       "\nInstall with: install.packages(c('", paste(missing_pkgs, collapse = "', '"), "'))")
}
suppressPackageStartupMessages({
  library(haven); library(survey); library(dplyr); library(tidyr); library(readr)
})
say("=== NHANES Direction 3: baseline pipeline ===")
say("R version: ", R.version.string)
say("Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

## =============================================================================
## 2. Download helper (CDC official endpoints)
## =============================================================================
xpt_path <- function(year, stem, suffix) {
  file.path(NHANES_DIR, as.character(year), paste0(stem, "_", suffix, ".xpt"))
}
crp_path <- function(year, suffix) {
  p1 <- file.path(NHANES_DIR, as.character(year), paste0("HSCRP_", suffix, ".xpt"))
  p2 <- file.path(NHANES_DIR, as.character(year), paste0("CRP_", suffix, ".xpt"))
  if (file.exists(p1)) return(p1)
  if (file.exists(p2)) return(p2)
  p1
}
download_xpt <- function(year, stem, suffix) {
  dest <- xpt_path(year, stem, suffix)
  if (!file.exists(dest)) {
    url <- sprintf("https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/%d/DataFiles/%s_%s.xpt",
                   year, stem, suffix)
    dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
    say("  downloading ", basename(dest))
    utils::download.file(url, dest, mode = "wb", quiet = TRUE)
  }
  dest
}

## =============================================================================
## 3. Batch-read + merge 6 cycles
## =============================================================================
read_one <- function(path, wanted) {
  if (!file.exists(path)) return(NULL)
  x <- haven::read_xpt(path)
  names(x) <- toupper(names(x))
  keep <- intersect(wanted, names(x))
  miss <- setdiff(wanted, names(x))
  if (length(miss)) say("  [WARN] ", basename(path), " missing: ", paste(miss, collapse = ", "))
  x <- x[, keep, drop = FALSE]
  x <- x[!duplicated(x$SEQN), , drop = FALSE]
  x
}

say("\n--- Step 1: reading 6 cycles ---")
cycle_tables <- vector("list", N_CYCLES)
for (i in seq_len(N_CYCLES)) {
  yr  <- CYCLES$start_year[i]
  suf <- CYCLES$suffix[i]
  say(sprintf("Cycle %d: %d-%d (%s)", i, yr, yr + 1, suf))

  stems <- setdiff(names(FILE_VARS), "LUX")
  keep_paths <- c(); keep_keys <- c()
  for (st in stems) {
    stem_file <- st
    key <- st
    if (st %in% c("CRP", "HSCRP")) {
      stem_file <- if (yr %in% c(2007L, 2009L)) "CRP" else "HSCRP"
      key <- stem_file
    }
    p <- xpt_path(yr, stem_file, suf)
    if (DOWNLOAD_IF_MISSING && !file.exists(p)) p <- download_xpt(yr, stem_file, suf)
    if (file.exists(p) && !(p %in% keep_paths)) {
      keep_paths <- c(keep_paths, p)
      keep_keys  <- c(keep_keys, key)
    }
  }
  if (yr == 2017L) {
    p_lux <- xpt_path(yr, "LUX", suf)
    if (DOWNLOAD_IF_MISSING && !file.exists(p_lux)) p_lux <- download_xpt(yr, "LUX", suf)
    if (file.exists(p_lux)) {
      keep_paths <- c(keep_paths, p_lux)
      keep_keys  <- c(keep_keys, "LUX")
    }
  }

  df_cycle <- NULL
  for (j in seq_along(keep_paths)) {
    one <- read_one(keep_paths[j], c("SEQN", FILE_VARS[[keep_keys[j]]]))
    if (is.null(one)) next
    df_cycle <- if (is.null(df_cycle)) one else left_join(df_cycle, one, by = "SEQN")
  }
  if (is.null(df_cycle) || !"SEQN" %in% names(df_cycle)) stop("No DEMO data for ", yr)
  df_cycle$cycle_start <- yr
  df_cycle$cycle_idx   <- i
  say(sprintf("  n = %d, columns = %d", nrow(df_cycle), ncol(df_cycle)))
  cycle_tables[[i]] <- df_cycle
}

dat <- bind_rows(cycle_tables)
say("\nTotal pooled rows (before exclusions): ", nrow(dat))

## =============================================================================
## 4. Reconstruct 6-cycle design variables
## =============================================================================
# Weight: each 2-year MEC weight divided by number of pooled cycles
dat$WTMEC6YR <- dat$WTMEC2YR / N_CYCLES
# Pseudo-strata: NHANES strata IDs restart each cycle (1..15); make unique
dat$SDMVSTRA_6yr <- as.integer(dat$SDMVSTRA) + (dat$cycle_idx - 1L) * 15L
# Note: SDMVPSU is nested within (cycle, stratum); nest=TRUE in svydesign

## =============================================================================
## 5. Link 2019 Public-use Linked Mortality File (fixed-width .dat)
## =============================================================================
# Column positions from CDC SAS_ReadInProgramAllSurveys.sas (NHANES version, LRECL=61):
# SEQN 1-6, ELIGSTAT 15, MORTSTAT 16, UCOD_LEADING 17-19, DIABETES 20,
# HYPERTEN 21, PERMTH_INT 43-45, PERMTH_EXM 46-48.
# NOTE: public-use LMF contains NO eligibility-adjusted weights; use WTMEC6YR.
read_lmf_2019 <- function() {
  files <- list.files(LMF_DIR, pattern = "^NHANES_[0-9]{4}_[0-9]{4}_MORT_2019_PUBLIC\\.dat$",
                      full.names = TRUE)
  if (!length(files)) {
    say("[WARN] 2019 LMF .dat not found; mortality endpoints will be NA")
    return(NULL)
  }
  out <- lapply(files, function(f) {
    readr::read_fwf(
      f,
      col_positions = readr::fwf_positions(
        start = c(1, 15, 16, 17, 20, 21, 43, 46),
        end   = c(6, 15, 16, 19, 20, 21, 45, 48),
        col_names = c("SEQN", "ELIGSTAT", "MORTSTAT", "UCOD_LEADING",
                      "DIABETES", "HYPERTEN", "PERMTH_INT", "PERMTH_EXM")
      ),
      col_types = readr::cols(.default = readr::col_character())
    )
  })
  bind_rows(out) %>%
    mutate(across(everything(), ~ suppressWarnings(as.numeric(trimws(.)))))
}

lmf <- read_lmf_2019()
if (!is.null(lmf)) {
  dat <- left_join(dat, lmf, by = "SEQN")
  say("Linked 2019 LMF; ELIGSTAT=1: ", sum(dat$ELIGSTAT == 1, na.rm = TRUE))
}

## =============================================================================
## 6. Exclusion flow + derived variables
## =============================================================================
flow <- tibble(step = character(), n = integer())
add_flow <- function(label, n) flow <<- bind_rows(flow, tibble(step = label, n = as.integer(n)))

add_flow("0. Pooled NHANES 2007-2018 rows", nrow(dat))
d0 <- filter(dat, !is.na(RIDAGEYR), RIDAGEYR >= AGE_MIN)
add_flow("1. Age >= 20 years", nrow(d0))
d1 <- filter(d0, is.na(RIDEXPRG) | RIDEXPRG != 1)
add_flow("2. Exclude pregnant at MEC", nrow(d1))
if ("ELIGSTAT" %in% names(d1)) {
  d2 <- filter(d1, !is.na(ELIGSTAT), ELIGSTAT == 1)
  add_flow("3. Mortality-linkage eligible (ELIGSTAT=1)", nrow(d2))
} else d2 <- d1
d3 <- filter(d2, !is.na(LBXVIDMS), LBXVIDMS >= 0, !is.na(BMXBMI), BMXBMI > 0,
             !is.na(WTMEC6YR), WTMEC6YR > 0, !is.na(SDMVPSU), !is.na(SDMVSTRA_6yr))
add_flow("4. Complete 25(OH)D, BMI and valid design/weight", nrow(d3))
dat_an <- d3

# Strip haven_labelled class from numeric analysis variables (keeps values)
num_cols <- intersect(c("RIDAGEYR", "RIAGENDR", "RIDRETH1", "RIDEXPRG", "DMDEDUC2",
                        "INDFMPIR", "RIDEXMON", "WTMEC2YR", "WTMEC6YR", "WTSAF2YR", "SDMVPSU",
                        "SDMVSTRA", "SDMVSTRA_6yr", "LBXVIDMS", "LBXVD2MS", "LBXVD3MS",
                        "BMXBMI", "BMXWAIST", "BMXHT", "BMXWT", "BPXSY1", "BPXSY2",
                        "BPXSY3", "BPXSY4", "BPXDI1", "BPXDI2", "BPXDI3", "BPXDI4",
                        "LBXTC", "LBXTR", "LBDHDD", "LBXGLU", "LBXGH", "LBXSCR",
                        "LBXSCA", "LBXSAL", "LBXSPH", "LBXSATSI", "LBXSASSI",
                        "LBXSGTSI", "URXUMA", "URXUCR", "LBXCRP", "LBXHSCRP",
                        "SMQ020", "SMQ040", "ALQ101", "ALQ111", "ALQ130",
                        "PAQ605", "PAQ610", "PAQ620", "PAQ635", "PAQ640",
                        "PAQ650", "PAQ665",
                        "DIQ010", "BPQ020", "BPQ040A", "MCQ160B", "MCQ160C",
                        "MCQ160D", "MCQ160E", "MCQ160F", "ELIGSTAT", "MORTSTAT",
                        "UCOD_LEADING", "PERMTH_INT", "PERMTH_EXM"), names(dat_an))
dat_an[num_cols] <- lapply(dat_an[num_cols], as.numeric)

# Primary 4-level joint phenotype
dat_an$vitd_def <- ifelse(dat_an$LBXVIDMS < VITD_CUTOFF, 1L, 0L)
dat_an$obese    <- ifelse(dat_an$BMXBMI  >= BMI_CUTOFF, 1L, 0L)
dat_an$pheno <- factor(
  paste0("D", dat_an$vitd_def, "O", dat_an$obese),
  levels = c("D0O0", "D1O0", "D0O1", "D1O1"),
  labels = c("D0O0: VitD sufficient / Non-obese",
             "D1O0: VitD deficient / Non-obese",
             "D0O1: VitD sufficient / Obese",
             "D1O1: VitD deficient / Obese (comorbidity)")
)
dat_an$pheno_short <- factor(paste0("D", dat_an$vitd_def, "O", dat_an$obese),
                             levels = c("D0O0", "D1O0", "D0O1", "D1O1"))

# Demographics
dat_an$sex <- factor(dat_an$RIAGENDR, levels = c(1, 2), labels = c("Male", "Female"))
dat_an$race <- factor(dat_an$RIDRETH1,
                      levels = c(1, 2, 3, 4, 5),
                      labels = c("Mexican American", "Other Hispanic", "Non-Hispanic White",
                                 "Non-Hispanic Black", "Other Race / Multiracial"))
dat_an$age_grp <- cut(dat_an$RIDAGEYR, breaks = c(19, 39, 59, 79, Inf),
                      labels = c("20-39", "40-59", "60-79", ">=80"), right = TRUE)
dat_an$edu <- factor(dat_an$DMDEDUC2, levels = 1:5,
                     labels = c("<9th grade", "9-11th grade", "High school/GED",
                                "Some college/AA", "College graduate+"))
dat_an$pir_grp <- cut(dat_an$INDFMPIR, breaks = c(-Inf, 1, 2, 3, Inf),
                      labels = c("<1.0", "1.0-1.9", "2.0-2.9", ">=3.0"), right = FALSE)
# Season proxy: RIDEXMON (public DEMO has no MECMONTH)
# 1 = November 1 - April 30 (low UV / winter-spring), 2 = May 1 - October 31
dat_an$season <- factor(dat_an$RIDEXMON, levels = 1:2,
                        labels = c("Nov-Apr (low UV)", "May-Oct (high UV)"))

# Smoking
dat_an$smoke <- NA_character_
if ("SMQ020" %in% names(dat_an)) {
  dat_an$smoke <- ifelse(dat_an$SMQ020 == 1,
                         ifelse(dat_an$SMQ040 == 1, "Current", "Former"), "Never")
  dat_an$smoke[is.na(dat_an$SMQ020)] <- NA_character_
  dat_an$smoke <- factor(dat_an$smoke, levels = c("Never", "Former", "Current"))
}

# Alcohol: >=12 drinks in past year (ALQ101 in 2007-2016, ALQ111 in 2017-2018)
alq_any <- ifelse(!is.na(dat_an$ALQ101), dat_an$ALQ101, dat_an$ALQ111)
dat_an$alcohol_user <- ifelse(is.na(alq_any), NA_integer_, as.integer(alq_any == 1))

# Physical activity: PAQ605/PAQ635/PAQ665 are Yes(1)/No(2) across all cycles,
# while PAQ620/PAQ650 are categorical intensity codes (1/2), NOT continuous
# minutes. A 150 min/week variable is therefore not defensible from public XPT.
# Conservative proxy: any reported moderate/vigorous work or leisure activity.
pa_any <- dat_an$PAQ605 == 1 | dat_an$PAQ635 == 1 | dat_an$PAQ665 == 1
pa_avail <- !is.na(dat_an$PAQ605) | !is.na(dat_an$PAQ635) | !is.na(dat_an$PAQ665)
dat_an$pa_any <- ifelse(pa_avail, as.integer(pa_any %in% TRUE), NA_integer_)

# Blood pressure: mean of available valid readings, plus hypertension
bp_sys <- as.matrix(dat_an[, intersect(c("BPXSY1", "BPXSY2", "BPXSY3", "BPXSY4"), names(dat_an))])
bp_dia <- as.matrix(dat_an[, intersect(c("BPXDI1", "BPXDI2", "BPXDI3", "BPXDI4"), names(dat_an))])
storage.mode(bp_sys) <- "double"; storage.mode(bp_dia) <- "double"
bp_sys[bp_sys <= 0 | bp_sys >= 500] <- NA
bp_dia[bp_dia <= 0 | bp_dia >= 300] <- NA
dat_an$sbp <- if (ncol(bp_sys)) rowMeans(bp_sys, na.rm = TRUE) else NA_real_
dat_an$dbp <- if (ncol(bp_dia)) rowMeans(bp_dia, na.rm = TRUE) else NA_real_
dat_an$sbp[is.nan(dat_an$sbp)] <- NA_real_
dat_an$dbp[is.nan(dat_an$dbp)] <- NA_real_
htn_items <- cbind(dat_an$sbp >= 140, dat_an$dbp >= 90,
                   dat_an$BPQ020 == 1, dat_an$BPQ040A == 1)
htn_avail <- rowSums(!is.na(htn_items), na.rm = TRUE) > 0
dat_an$htn <- ifelse(htn_avail,
                     as.integer(rowSums(htn_items, na.rm = TRUE) > 0),
                     NA_integer_)

# Diabetes: self-report OR fasting glucose >=126 mg/dL OR HbA1c >=6.5%
dm_criterion <- dat_an$DIQ010 == 1 | dat_an$LBXGLU >= 126 | dat_an$LBXGH >= 6.5
dm_avail <- !is.na(dat_an$DIQ010) | !is.na(dat_an$LBXGLU) | !is.na(dat_an$LBXGH)
dat_an$dm <- ifelse(!dm_avail, NA_integer_, as.integer(dm_criterion %in% TRUE))

# CVD history (self-reported)
cvd_cols <- intersect(c("MCQ160B", "MCQ160C", "MCQ160D", "MCQ160E", "MCQ160F"), names(dat_an))
if (length(cvd_cols)) {
  m <- as.matrix(dat_an[, cvd_cols]); storage.mode(m) <- "double"
  any_valid <- rowSums(!is.na(m), na.rm = TRUE) > 0
  any_yes   <- rowSums(m == 1, na.rm = TRUE) > 0
  dat_an$cvd <- ifelse(any_valid, as.integer(any_yes), NA_integer_)
}

# Lipids & inflammation
dat_an$high_tg <- as.integer(dat_an$LBXTR  >= 150)
dat_an$low_hdl <- as.integer(dat_an$LBDHDD < ifelse(dat_an$sex == "Male", 40, 50))
# CRP available only in 2007-2010 (LBXCRP) and 2015-2018 (LBXHSCRP)
dat_an$crp_mgL <- ifelse(!is.na(dat_an$LBXCRP), dat_an$LBXCRP, dat_an$LBXHSCRP)
dat_an$high_crp <- NA_integer_
dat_an$high_crp[!is.na(dat_an$crp_mgL) & dat_an$crp_mgL <= 10] <-
  as.integer(dat_an$crp_mgL[!is.na(dat_an$crp_mgL) & dat_an$crp_mgL <= 10] > 3)

# eGFR (CKD-EPI 2021, race-free) and CKD
scr <- pmax(dat_an$LBXSCR, 0.1, na.rm = TRUE)
a   <- ifelse(dat_an$sex == "Female", 0.7, 0.9)
b   <- ifelse(dat_an$sex == "Female", -0.241, -0.302)
k   <- ifelse(dat_an$sex == "Female", 0.8, 0.9)
dat_an$egfr <- 142 * pmin(scr / a, 1)^b * pmax(scr / a, 1)^(-1.200) * 0.9938^dat_an$RIDAGEYR *
  ifelse(dat_an$sex == "Female", 1.012, 1)
# URXUMA in mg/L, URXUCR in mg/dL -> UACR (mg/g) = 100 * URXUMA / URXUCR
dat_an$uacr <- 100 * dat_an$URXUMA / dat_an$URXUCR
dat_an$ckd <- as.integer(dat_an$egfr < 60 | dat_an$uacr >= 30)
dat_an$ckd[is.na(dat_an$egfr) & is.na(dat_an$uacr)] <- NA_integer_

# Abdominal obesity (sensitivity)
dat_an$abdo_obese <- as.integer(dat_an$BMXWAIST >= ifelse(dat_an$sex == "Male", 102, 88))
dat_an$whtr <- dat_an$BMXWAIST / (dat_an$BMXHT * 100)

# Outcomes (mortality)
if ("MORTSTAT" %in% names(dat_an)) {
  dat_an$all_cause_death <- dat_an$MORTSTAT
  dat_an$heart_death <- as.integer(dat_an$MORTSTAT == 1 & dat_an$UCOD_LEADING == 1L)
  dat_an$followup_months <- dat_an$PERMTH_INT
}

say("\n=== Step 2: analytic sample ===")
say("Final n = ", nrow(dat_an))
say("Design: WTMEC6YR = WTMEC2YR/6; strata = SDMVSTRA_6yr; PSU = SDMVPSU (nest=TRUE)")
say("Weighted population (sum WTMEC6YR) = ", round(sum(dat_an$WTMEC6YR), 0))
say("Phenotype counts (unweighted):")
print(table(dat_an$pheno_short))
write_csv(flow, file.path(OUT_DIR, "flow_counts.csv"))

## =============================================================================
## 7. Complex survey design
## =============================================================================
des <- svydesign(
  id       = ~SDMVPSU,
  strata   = ~SDMVSTRA_6yr,
  weights  = ~WTMEC6YR,
  nest     = TRUE,
  data     = dat_an
)

## =============================================================================
## 8. Weighted baseline characteristics (Table 1)
## =============================================================================
CONT_VARS <- c("RIDAGEYR", "LBXVIDMS", "BMXBMI", "BMXWAIST", "sbp", "dbp",
               "LBXGLU", "LBXGH", "LBXTC", "LBXTR", "LBDHDD", "crp_mgL",
               "egfr", "uacr", "INDFMPIR")
CAT_VARS  <- c("sex", "age_grp", "race", "edu", "pir_grp", "season", "smoke",
               "alcohol_user", "pa_any", "htn", "dm", "cvd", "high_tg",
               "low_hdl", "ckd", "abdo_obese", "pheno_short")

fmt_cont <- function(v, d) {
  m <- svymean(as.formula(paste("~", v)), d, na.rm = TRUE)
  sprintf("%.2f (%.2f)", coef(m)[1], SE(m)[1])
}
p_cont <- function(v, d) {
  f <- as.formula(paste(v, "~ pheno_short"))
  dd <- subset(d, !is.na(get(v)) & !is.na(pheno_short))
  if (length(unique(dd$variables$pheno_short)) < 2) return(NA_real_)
  fit <- svyglm(f, design = dd, na.action = na.omit)
  b <- coef(fit)[grepl("^pheno_short", names(coef(fit)))]
  V <- vcov(fit)[names(b), names(b), drop = FALSE]
  q <- as.numeric(t(b) %*% solve(V) %*% b)
  as.numeric(pchisq(q, df = length(b), lower.tail = FALSE))
}
p_cat <- function(v, d) {
  if (v == "pheno_short") return(NA_real_)
  dd <- subset(d, !is.na(get(v)) & !is.na(pheno_short))
  if (!is.factor(dd$variables[[v]])) dd$variables[[v]] <- factor(dd$variables[[v]])
  dd$variables[[v]] <- droplevels(dd$variables[[v]])
  dd$variables$pheno_short <- droplevels(dd$variables$pheno_short)
  if (nlevels(dd$variables[[v]]) < 2 || nlevels(dd$variables$pheno_short) < 2) return(NA_real_)
  as.numeric(suppressWarnings(svychisq(reformulate(c("pheno_short", v)), dd, statistic = "Wald")$p.value))
}
# Percentages use the non-missing subpopulation of each variable as denominator
group_subsets <- function(d) c(list(Overall = d), setNames(
  lapply(groups[-1], function(g) subset(d, pheno_short == g)), groups[-1]))

say("\n--- Step 3: weighted baseline table ---")
res <- tibble()
groups <- c("Overall", levels(dat_an$pheno_short))
des_list <- c(list(Overall = des), setNames(lapply(groups[-1], function(g)
  subset(des, pheno_short == g)), groups[-1]))

for (v in intersect(CONT_VARS, names(dat_an))) {
  vals  <- vapply(des_list, function(d) fmt_cont(v, d), character(1))
  pv    <- p_cont(v, des)
  res <- bind_rows(res, tibble(
    section = "Continuous", variable = v, level = "mean (SE)",
    Overall = vals["Overall"], D0O0 = vals["D0O0"], D1O0 = vals["D1O0"],
    D0O1 = vals["D0O1"], D1O1 = vals["D1O1"], p_value = pv
  ))
  say(sprintf("  %-14s %s | P=%.4g", v, vals["Overall"], pv))
}
for (v in intersect(CAT_VARS, names(dat_an))) {
  dd <- subset(des, !is.na(get(v)))
  if (!is.factor(dd$variables[[v]])) dd$variables[[v]] <- factor(dd$variables[[v]])
  lv <- levels(dd$variables[[v]])
  pv <- p_cat(v, dd)
  des_sub_list <- group_subsets(dd)
  for (L in lv) {
    vals <- vapply(des_sub_list, function(d) {
      tmp <- paste0("tmp_ind_", v)
      d$variables[[tmp]] <- as.numeric(d$variables[[v]] == L)
      m <- svymean(as.formula(paste0("~ ", tmp)), d, na.rm = TRUE)
      sprintf("%.2f", 100 * coef(m)[1])
    }, character(1))
    res <- bind_rows(res, tibble(
      section = "Categorical", variable = v, level = L,
      Overall = vals["Overall"], D0O0 = vals["D0O0"], D1O0 = vals["D1O0"],
      D0O1 = vals["D0O1"], D1O1 = vals["D1O1"], p_value = pv
    ))
  }
  say(sprintf("  %-14s (%d levels) | P=%.4g", v, length(lv), pv))
}

write_csv(res, file.path(OUT_DIR, "table1_baseline.csv"))
saveRDS(dat_an, file.path(OUT_DIR, "analysis_df.rds"))
say("\nSaved: table1_baseline.csv, flow_counts.csv, analysis_df.rds")
flush_log()
