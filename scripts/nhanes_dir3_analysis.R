###############################################################################
# Project : Vitamin D deficiency x Obesity comorbidity (Direction 3)
# Script  : nhanes_dir3_analysis.R
# Purpose : Formal weighted analysis on NHANES 2007-2018 + 2019 Public-use LMF
#           - Table 2: survey-weighted Cox models (3 models) for all-cause and
#                      heart disease mortality
#           - Table 3: additive interaction (RERI, AP, S) via delta method
#           - Table 4: secondary outcomes (CKD, MASLD-like)
#           - Table 5: sensitivity analyses
#           - Table 6: subgroup analyses
#           - Figures : weighted KM curves, 2D RCS surface, forest plot
# Run     : Rscript nhanes_dir3_analysis.R   (from ASCII working directory)
# Input   : output/analysis_df.rds (produced by nhanes_dir3_baseline.R)
###############################################################################

suppressPackageStartupMessages({
  library(survey); library(dplyr); library(tidyr); library(readr)
  library(splines); library(ggplot2); library(grDevices)
})

BASE_DIR <- getwd()
OUT_DIR  <- file.path(BASE_DIR, "output")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
options(survey.lonely.psu = "adjust")

LOG <- character(0)
say <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", sep = "")
  LOG <<- c(LOG, msg)
}
save_log <- function() writeLines(LOG, file.path(OUT_DIR, "analysis_log.txt"))

say("=== Direction 3: formal weighted analysis ===")
say("R version: ", R.version.string)
say("Date: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

## -----------------------------------------------------------------------------
## 1. Load analytic data & prepare modelling variables
## -----------------------------------------------------------------------------
dat <- readRDS(file.path(OUT_DIR, "analysis_df.rds"))
say("Loaded analysis_df.rds: n = ", nrow(dat))

dat <- dat %>%
  mutate(
    cycle = factor(cycle_start),
    race  = factor(RIDRETH1, levels = 1:5,
                   labels = c("Mexican American", "Other Hispanic", "Non-Hispanic White",
                              "Non-Hispanic Black", "Other Race / Multiracial")),
    sex   = factor(sex),
    # DMDEDUC2: 1-5 are valid education levels; 7=Refused, 9=Don't know
    edu   = factor(ifelse(DMDEDUC2 %in% 1:5, DMDEDUC2, NA_real_)),
    edu3  = cut(ifelse(DMDEDUC2 %in% 1:5, DMDEDUC2, NA_real_),
                breaks = c(0, 2, 3, 5), labels = c("Low", "Mid", "High")),
    race3 = factor(ifelse(RIDRETH1 == 3, "NHW", ifelse(RIDRETH1 == 4, "NHB", "Other"))),
    smoke = factor(smoke, levels = c("Never", "Former", "Current")),
    season = factor(RIDEXMON, levels = 1:2, labels = c("Nov-Apr", "May-Oct")),
    pheno_short = factor(pheno_short, levels = c("D0O0", "D1O0", "D0O1", "D1O1")),
    vitd_def = as.integer(LBXVIDMS < 50),
    obese    = as.integer(BMXBMI >= 30),
    abdo_def = as.integer(BMXWAIST >= ifelse(RIAGENDR == 1, 102, 88)),
    time_yr  = PERMTH_INT / 12,
    surv_all = Surv(time_yr, all_cause_death),
    surv_heart = Surv(time_yr, heart_death)
  )

# Complete-case covariates for main models (fasting triglycerides excluded:
# 52.4% missing because TRIGLY is measured in the fasting subsample only)
COV_CORE   <- c("RIDAGEYR", "sex", "race", "cycle")
COV_BEHAV  <- c("edu", "INDFMPIR", "smoke", "alcohol_user", "pa_any", "season")
COV_CLIN   <- c("htn", "dm", "cvd", "low_hdl", "egfr")
COV_ALL    <- c(COV_CORE, COV_BEHAV, COV_CLIN)
dat$cc_main <- as.integer(complete.cases(dat[, COV_ALL]))
dat$cc_m2   <- as.integer(complete.cases(dat[, c(COV_CORE, COV_BEHAV)]))
say("Complete cases (Model 3 covariates): n = ", sum(dat$cc_main),
    " | all-cause deaths = ", sum(dat$all_cause_death[dat$cc_main == 1], na.rm = TRUE),
    " | heart deaths = ", sum(dat$heart_death[dat$cc_main == 1], na.rm = TRUE))

dm_full <- filter(dat, cc_main == 1)
des_full <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA_6yr,
                      weights = ~WTMEC6YR, nest = TRUE, data = dm_full)

# Follow-up summary (weighted person-years)
py_all <- sum(weights(des_full) * dm_full$time_yr)
say("Weighted person-years (Model 3 sample): ", round(py_all, 0))
say("Unweighted median follow-up (months): ", median(dm_full$PERMTH_INT))

## -----------------------------------------------------------------------------
## 2. Helper functions
## -----------------------------------------------------------------------------
fmt_est <- function(est, lo, hi, dig = 2) {
  if (any(!is.finite(c(est, lo, hi)))) return("NA")
  sprintf(paste0("%.", dig, "f (%.", dig, "f-%.", dig, "f)"), est, lo, hi)
}
fmt_p <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.0001) return("<0.0001")
  sprintf("%.4f", p)
}
wald_p <- function(fit, term) {
  b <- coef(fit)[grep(term, names(coef(fit)), fixed = TRUE)]
  V <- vcov(fit)[names(b), names(b), drop = FALSE]
  q <- as.numeric(t(b) %*% solve(V) %*% b)
  as.numeric(pchisq(q, df = length(b), lower.tail = FALSE))
}
wald_p_terms <- function(fit, pattern) {
  b <- coef(fit)[grep(pattern, names(coef(fit)))]
  if (!length(b)) return(NA_real_)
  V <- vcov(fit)[names(b), names(b), drop = FALSE]
  q <- as.numeric(t(b) %*% solve(V) %*% b)
  as.numeric(pchisq(q, df = length(b), lower.tail = FALSE))
}

# Delta-method additive interaction for (D, O, D*O) log-effect coefficients
# Returns RERI = HR11 - HR10 - HR01 + 1, AP = RERI/HR11,
#         S  = (HR11 - 1) / [(HR10 - 1) + (HR01 - 1)]
additive_metrics <- function(fit, d_name = "vitd_def", o_name = "obese",
                             i_name = "vitd_def:obese") {
  cn <- names(coef(fit))
  idx <- match(c(d_name, o_name, i_name), cn)
  if (any(is.na(idx))) {
    # interaction specification may use vitd_def*obese -> "vitd_def:obese"
    stop("Interaction terms not found: ", paste(c(d_name, o_name, i_name), collapse = ", "),
         "; available: ", paste(cn, collapse = ", "))
  }
  b <- as.numeric(coef(fit)[idx])
  V <- as.matrix(vcov(fit))[idx, idx, drop = FALSE]
  hr10 <- exp(b[1]); hr01 <- exp(b[2]); hr11 <- exp(sum(b))
  reri <- hr11 - hr10 - hr01 + 1
  ap   <- reri / hr11
  den  <- (hr10 - 1) + (hr01 - 1)
  S    <- if (abs(den) > 1e-8) (hr11 - 1) / den else NA_real_

  g_reri <- c(hr11 - hr10, hr11 - hr01, hr11)
  g_ap   <- c((hr01 - 1) / hr11, (hr10 - 1) / hr11, (hr10 + hr01 - 1) / hr11)
  g_S    <- if (is.na(S)) c(0, 0, 0) else {
    D <- den; N <- hr11 - 1
    c((hr11 * D - N * hr10) / D^2,
      (hr11 * D - N * hr01) / D^2,
      hr11 / D)
  }
  se_of <- function(g) sqrt(as.numeric(t(g) %*% V %*% g))
  se_reri <- se_of(g_reri); se_ap <- se_of(g_ap); se_S <- se_of(g_S)
  z <- function(x, s) if (is.na(s) || s <= 0) NA_real_ else 2 * pnorm(-abs(x / s))
  ci <- function(x, s) if (is.na(s)) c(NA_real_, NA_real_) else c(x - 1.96 * s, x + 1.96 * s)
  list(
    hr10 = hr10, hr01 = hr01, hr11 = hr11,
    p_inter = as.numeric(pnorm(-2 * abs(b[3] / sqrt(V[3, 3])))),
    reri = reri, reri_se = se_reri, reri_ci = ci(reri, se_reri), reri_p = z(reri, se_reri),
    ap   = ap,   ap_se   = se_ap,   ap_ci   = ci(ap, se_ap),     ap_p   = z(ap, se_ap),
    S    = S,    S_se    = se_S,    S_ci    = ci(S, se_S),       S_p    = z(S, se_S)
  )
}

evalue <- function(hr, lo, hi) {
  f <- function(x) if (!is.finite(x)) NA_real_ else {
    y <- if (x < 1) 1 / x else x
    y + sqrt(y * (y - 1))
  }
  c(point = f(hr), bound = f(if (hr >= 1) lo else hi))
}

fit_cox <- function(formula, design) {
  svycoxph(formula, design = design, x = TRUE, y = TRUE,
           control = coxph.control(iter.max = 100))
}
cox_row <- function(fit, term, label, model, outcome, n, events) {
  b <- coef(fit)[term]; V <- vcov(fit)[term, term]
  hr <- exp(b); se_log <- sqrt(V)
  lo <- exp(b - 1.96 * se_log); hi <- exp(b + 1.96 * se_log)
  p  <- 2 * pnorm(-abs(b / se_log))
  data.frame(outcome = outcome, model = model, n = n, events = events,
             term = term, label = label,
             HR = round(hr, 3), ci_low = round(lo, 3), ci_high = round(hi, 3),
             estimate = fmt_est(hr, lo, hi), p_value = signif(p, 4),
             stringsAsFactors = FALSE)
}

## -----------------------------------------------------------------------------
## 3. Table 2: weighted Cox models for all-cause & heart-disease mortality
## -----------------------------------------------------------------------------
say("\n--- Table 2: weighted Cox models ---")
f1 <- surv_all ~ pheno_short + RIDAGEYR + sex + race + cycle
f2 <- update(f1, . ~ . + edu + INDFMPIR + smoke + alcohol_user + pa_any + season)
f3 <- update(f2, . ~ . + htn + dm + cvd + low_hdl + egfr)

f1h <- surv_heart ~ pheno_short + RIDAGEYR + sex + race + cycle
f2h <- update(f1h, . ~ . + edu + INDFMPIR + smoke + alcohol_user + pa_any + season)
f3h <- update(f2h, . ~ . + htn + dm + cvd + low_hdl + egfr)

n_fit  <- nrow(dm_full)
ev_all <- sum(dm_full$all_cause_death)
ev_hrt <- sum(dm_full$heart_death)

fit_m1 <- fit_cox(f1, des_full); say("  All-cause Model 1 fitted")
fit_m2 <- fit_cox(f2, des_full); say("  All-cause Model 2 fitted")
fit_m3 <- fit_cox(f3, des_full); say("  All-cause Model 3 fitted")
fit_h1 <- fit_cox(f1h, des_full)
fit_h2 <- fit_cox(f2h, des_full)
fit_h3 <- fit_cox(f3h, des_full)
say("  Heart-disease mortality models fitted")

PHENO_TERMS <- c("pheno_shortD1O0", "pheno_shortD0O1", "pheno_shortD1O1")
PHENO_LABS  <- c("D1O0: VitD deficient only", "D0O1: Obesity only",
                 "D1O1: VitD deficient + Obesity (comorbidity)")

tab2 <- bind_rows(unname(c(
  mapply(function(t, l) cox_row(fit_m1, t, l, "Model 1", "All-cause mortality", n_fit, ev_all),
         PHENO_TERMS, PHENO_LABS, SIMPLIFY = FALSE),
  mapply(function(t, l) cox_row(fit_m2, t, l, "Model 2", "All-cause mortality", n_fit, ev_all),
         PHENO_TERMS, PHENO_LABS, SIMPLIFY = FALSE),
  mapply(function(t, l) cox_row(fit_m3, t, l, "Model 3", "All-cause mortality", n_fit, ev_all),
         PHENO_TERMS, PHENO_LABS, SIMPLIFY = FALSE),
  mapply(function(t, l) cox_row(fit_h1, t, l, "Model 1", "Heart disease mortality", n_fit, ev_hrt),
         PHENO_TERMS, PHENO_LABS, SIMPLIFY = FALSE),
  mapply(function(t, l) cox_row(fit_h2, t, l, "Model 2", "Heart disease mortality", n_fit, ev_hrt),
         PHENO_TERMS, PHENO_LABS, SIMPLIFY = FALSE),
  mapply(function(t, l) cox_row(fit_h3, t, l, "Model 3", "Heart disease mortality", n_fit, ev_hrt),
         PHENO_TERMS, PHENO_LABS, SIMPLIFY = FALSE)
)))
write_csv(tab2, file.path(OUT_DIR, "table2_cox_models.csv"))
for (r in seq_len(nrow(tab2))) {
  say(sprintf("  %-24s %-8s %-44s %s P=%s",
              tab2$outcome[r], tab2$model[r], tab2$label[r], tab2$estimate[r], fmt_p(tab2$p_value[r])))
}

## -----------------------------------------------------------------------------
## 4. Table 3: additive interaction (RERI / AP / S), Model 3 specification
## -----------------------------------------------------------------------------
say("\n--- Table 3: additive interaction ---")
fa3 <- update(f3, . ~ . + vitd_def * obese - pheno_short)
fh3 <- update(f3h, . ~ . + vitd_def * obese - pheno_short)
fit_a3 <- fit_cox(fa3, des_full)
fit_ah3 <- fit_cox(fh3, des_full)

for (o in c("All-cause mortality", "Heart disease mortality")) {
  fit_x <- if (o == "All-cause mortality") fit_a3 else fit_ah3
  m <- additive_metrics(fit_x)
  say(sprintf("  %s: HR10=%.3f HR01=%.3f HR11=%.3f | RERI=%.3f (%.3f, %.3f) AP=%.3f S=%.3f P_int=%.4g",
              o, m$hr10, m$hr01, m$hr11, m$reri, m$reri_ci[1], m$reri_ci[2],
              m$ap, m$S, m$p_inter))
}

additive_row <- function(outcome, fit) {
  m <- additive_metrics(fit)
  data.frame(
    outcome = outcome,
    HR10 = round(m$hr10, 3), HR01 = round(m$hr01, 3), HR11 = round(m$hr11, 3),
    p_inter_multiplicative = signif(m$p_inter, 4),
    RERI = round(m$reri, 3), RERI_low = round(m$reri_ci[1], 3),
    RERI_high = round(m$reri_ci[2], 3), RERI_p = signif(m$reri_p, 4),
    AP = round(m$ap, 3), AP_low = round(m$ap_ci[1], 3), AP_high = round(m$ap_ci[2], 3),
    AP_p = signif(m$ap_p, 4),
    S = round(m$S, 3), S_low = round(m$S_ci[1], 3), S_high = round(m$S_ci[2], 3),
    S_p = signif(m$S_p, 4), stringsAsFactors = FALSE
  )
}
tab3 <- bind_rows(additive_row("All-cause mortality", fit_a3),
                  additive_row("Heart disease mortality", fit_ah3))
write_csv(tab3, file.path(OUT_DIR, "table3_additive_interaction.csv"))

ev_all_d3 <- evalue(tab2$HR[tab2$model == "Model 3" & tab2$term == "pheno_shortD1O1"][1],
                    tab2$ci_low[tab2$model == "Model 3" & tab2$term == "pheno_shortD1O1"][1],
                    tab2$ci_high[tab2$model == "Model 3" & tab2$term == "pheno_shortD1O1"][1])
say(sprintf("  E-value (D1O1 vs D0O0, all-cause): point=%.2f, CI bound=%.2f",
            ev_all_d3["point"], ev_all_d3["bound"]))

## -----------------------------------------------------------------------------
## 5. Table 4: secondary outcomes (CKD; MASLD-like in 2017-2018)
## -----------------------------------------------------------------------------
say("\n--- Table 4: secondary outcomes ---")
f_ckd <- ckd ~ pheno_short + RIDAGEYR + sex + race + cycle + edu + INDFMPIR +
  smoke + alcohol_user + pa_any + season + htn + dm + cvd + low_hdl
fit_ckd <- svyglm(f_ckd, design = des_full, family = quasibinomial())
ckd_rows <- lapply(seq_along(PHENO_TERMS), function(j) {
  t <- PHENO_TERMS[j]
  b <- coef(fit_ckd)[t]; s <- sqrt(vcov(fit_ckd)[t, t])
  or <- exp(b); lo <- exp(b - 1.96 * s); hi <- exp(b + 1.96 * s)
  data.frame(outcome = "CKD (eGFR<60 or UACR>=30)", model = "Model 3 (logistic)",
             n = n_fit, events = sum(dm_full$ckd == 1, na.rm = TRUE),
             term = t, label = PHENO_LABS[j], HR = round(or, 3),
             ci_low = round(lo, 3), ci_high = round(hi, 3),
             estimate = fmt_est(or, lo, hi), p_value = signif(2 * pnorm(-abs(b / s)), 4))
})

# MASLD-like: 2017-2018 VCTE CAP >=248 dB/m + >=1 cardiometabolic risk factor;
# exclude heavy alcohol (>30 g/day men, >20 g/day women by ALQ130 approx.)
d17 <- filter(dat, cc_main == 1, cycle_start == 2017L, !is.na(LUXCAPM), !is.na(LUAXSTAT))
d17$met_rf <- rowSums(cbind(
  d17$BMXWAIST >= ifelse(d17$sex == "Male", 102, 88),
  d17$LBXTR >= 150,
  d17$LBDHDD < ifelse(d17$sex == "Male", 40, 50),
  d17$htn == 1,
  d17$LBXGLU >= 100 | d17$dm == 1
), na.rm = TRUE) >= 1
alcohol_g <- d17$ALQ130 * 14   # ~14 g per standard drink
heavy <- !is.na(alcohol_g) & ((d17$sex == "Male" & alcohol_g > 30) |
                                (d17$sex == "Female" & alcohol_g > 20))
d17$masld <- as.integer(d17$LUXCAPM >= 248 & d17$met_rf & !heavy)
des17 <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~WTMEC2YR,
                   nest = TRUE, data = d17)
f_masld <- masld ~ pheno_short + RIDAGEYR + sex + race + edu + INDFMPIR +
  smoke + pa_any + season + htn + dm + low_hdl
fit_masld <- svyglm(f_masld, design = des17, family = quasibinomial())
masld_rows <- lapply(seq_along(PHENO_TERMS), function(j) {
  t <- PHENO_TERMS[j]
  b <- coef(fit_masld)[t]; s <- sqrt(vcov(fit_masld)[t, t])
  or <- exp(b); lo <- exp(b - 1.96 * s); hi <- exp(b + 1.96 * s)
  data.frame(outcome = "MASLD-like (CAP>=248 + >=1 metabolic RF)", model = "2017-2018 logistic",
             n = nrow(d17), events = sum(d17$masld == 1, na.rm = TRUE),
             term = t, label = PHENO_LABS[j], HR = round(or, 3),
             ci_low = round(lo, 3), ci_high = round(hi, 3),
             estimate = fmt_est(or, lo, hi), p_value = signif(2 * pnorm(-abs(b / s)), 4))
})
tab4 <- bind_rows(unname(c(ckd_rows, masld_rows)))
write_csv(tab4, file.path(OUT_DIR, "table4_secondary_outcomes.csv"))
for (r in seq_len(nrow(tab4))) {
  say(sprintf("  %-46s %-44s %s P=%s", tab4$outcome[r], tab4$label[r],
              tab4$estimate[r], fmt_p(tab4$p_value[r])))
}

## -----------------------------------------------------------------------------
## 6. Table 5: sensitivity analyses (all-cause mortality, Model 3 adjustment)
## -----------------------------------------------------------------------------
say("\n--- Table 5: sensitivity analyses ---")
SENS <- list()
run_sens <- function(name, dsub, exposure_expr, des_override = NULL,
                     extra_formula = "", surv_var = "surv_all", cutoff_note = "",
                     drop_cycle = FALSE) {
  dsub <- dsub
  des <- if (is.null(des_override)) svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA_6yr,
                                              weights = ~WTMEC6YR, nest = TRUE, data = dsub) else des_override
  adj <- if (drop_cycle) "RIDAGEYR + sex + race +" else "RIDAGEYR + sex + race + cycle +"
  base_f <- as.formula(paste(surv_var, "~", exposure_expr, "+", adj,
                             "edu + INDFMPIR + smoke + alcohol_user + pa_any + season +",
                             "htn + dm + cvd + low_hdl + egfr", extra_formula))
  fit <- tryCatch(fit_cox(base_f, des), error = function(e) { say("  [FAIL] ", name, ": ", conditionMessage(e)); NULL })
  if (is.null(fit)) return(invisible(NULL))
  terms <- grep(exposure_expr, names(coef(fit)), value = TRUE)
  for (t in terms) {
    b <- coef(fit)[t]; s <- sqrt(vcov(fit)[t, t])
    SENS[[length(SENS) + 1]] <<- data.frame(
      analysis = name, note = cutoff_note, term = t,
      n = nrow(dsub), events = sum(dsub$all_cause_death, na.rm = TRUE),
      HR = round(exp(b), 3), ci_low = round(exp(b - 1.96 * s), 3),
      ci_high = round(exp(b + 1.96 * s), 3),
      estimate = fmt_est(exp(b), exp(b - 1.96 * s), exp(b + 1.96 * s)),
      p_value = signif(2 * pnorm(-abs(b / s)), 4), stringsAsFactors = FALSE)
  }
  invisible(NULL)
}

# S1-S3: alternative 25(OH)D thresholds
d_a <- dm_full %>% mutate(ph25 = factor(paste0("D", as.integer(LBXVIDMS < 25), "O", obese),
                                        levels = c("D0O0", "D1O0", "D0O1", "D1O1")),
                          ph75 = factor(paste0("D", as.integer(LBXVIDMS < 75), "O", obese),
                                        levels = c("D0O0", "D1O0", "D0O1", "D1O1")))
run_sens("S1: VitD <25 nmol/L", d_a, "ph25", cutoff_note = "VitD deficiency <25 nmol/L")
run_sens("S2: VitD <75 nmol/L", d_a, "ph75", cutoff_note = "VitD deficiency <75 nmol/L")

# S4: abdominal obesity instead of BMI obesity
d_ab <- dm_full %>% mutate(phab = factor(paste0("D", vitd_def, "O", abdo_def),
                                         levels = c("D0O0", "D1O0", "D0O1", "D1O1")))
run_sens("S3: Waist-based obesity", d_ab, "phab", cutoff_note = "Waist >=102 cm (M) / >=88 cm (F)")

# S5: BMI >=25 instead of >=30
d_ow <- dm_full %>% mutate(phow = factor(paste0("D", vitd_def, "O", as.integer(BMXBMI >= 25)),
                                        levels = c("D0O0", "D1O0", "D0O1", "D1O1")))
run_sens("S4: BMI >=25 kg/m2", d_ow, "phow", cutoff_note = "Overweight/obesity cutoff")

# S6: exclude deaths within first 24 months (reverse causation)
d_lag <- filter(dm_full, PERMTH_INT > 24 | all_cause_death == 0) %>%
  mutate(time_yr = (PERMTH_INT - 24) / 12,
         surv_all = Surv(pmax(time_yr, 0.01), all_cause_death))
des_lag <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA_6yr,
                     weights = ~WTMEC6YR, nest = TRUE, data = d_lag)
run_sens("S5: Exclude first 24 months", d_lag, "pheno_short", des_override = des_lag,
         cutoff_note = "Left-truncation by 24 months")

# S7: additional CRP adjustment (CRP measured 2007-2010 & 2015-2018 only)
d_crp <- filter(dm_full, !is.na(crp_mgL), crp_mgL <= 10)
run_sens("S6: + CRP<=10 mg/L", d_crp, "pheno_short", extra_formula = "+ log(crp_mgL)",
         cutoff_note = "CRP subsample (2007-10 & 2015-18; cycle term omitted)",
         drop_cycle = TRUE)

# S8: fasting subsample with triglycerides adjustment (WTSAF2YR)
d_fas <- filter(dm_full, !is.na(LBXTR), !is.na(WTSAF2YR), WTSAF2YR > 0) %>%
  mutate(WTSAF6YR = WTSAF2YR / 6)
des_fas <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA_6yr,
                     weights = ~WTSAF6YR, nest = TRUE, data = d_fas)
run_sens("S7: + Triglycerides (fasting)", d_fas, "pheno_short", des_override = des_fas,
         extra_formula = "+ LBXTR", cutoff_note = "Fasting subsample, WTSAF2YR")

# S9: Model 2 (without clinical covariates)
f_s9 <- update(f2, . ~ . + vitd_def * obese - pheno_short)
fit_s9 <- fit_cox(f_s9, des_full)
m_s9 <- additive_metrics(fit_s9)

tab5 <- bind_rows(SENS)
write_csv(tab5, file.path(OUT_DIR, "table5_sensitivity.csv"))
for (r in seq_len(nrow(tab5))) {
  say(sprintf("  %-34s %-14s %s P=%s", tab5$analysis[r], tab5$term[r],
              tab5$estimate[r], fmt_p(tab5$p_value[r])))
}
say(sprintf("  S8 (Model 2 additive): RERI=%.3f AP=%.3f S=%.3f", m_s9$reri, m_s9$ap, m_s9$S))

## -----------------------------------------------------------------------------
## 7. Table 6: subgroup analyses + multiplicative interaction P
## -----------------------------------------------------------------------------
say("\n--- Table 6: subgroup analyses ---")
SUB <- list()
COV_SUB_ADJ <- c("RIDAGEYR", "sex", "race3", "cycle", "edu3", "INDFMPIR", "smoke",
                 "alcohol_user", "pa_any", "season", "htn", "dm", "cvd", "egfr")
run_subgroup <- function(name, subset_expr) {
  ds <- filter(dm_full, !!rlang::enquo(subset_expr))
  if (nrow(ds) < 500) return(invisible(NULL))
  # Drop covariates that are constant within the subgroup (avoid singular fits)
  n_uniq <- vapply(ds[COV_SUB_ADJ], function(z) length(unique(z[!is.na(z)])), integer(1))
  adj <- setdiff(COV_SUB_ADJ, names(n_uniq)[n_uniq <= 1])
  fs <- as.formula(paste("surv_all ~ vitd_def * obese +", paste(adj, collapse = " + ")))
  des <- svydesign(id = ~SDMVPSU, strata = ~SDMVSTRA_6yr,
                   weights = ~WTMEC6YR, nest = TRUE, data = ds)
  ft <- tryCatch(fit_cox(fs, des), error = function(e) NULL)
  if (is.null(ft)) {
    # fallback: parsimonious adjustment if singularity persists
    adj2 <- setdiff(c("RIDAGEYR", "sex", "race3", "cycle", "INDFMPIR",
                      "smoke", "alcohol_user", "pa_any", "season", "htn", "dm", "cvd", "egfr"),
                    names(n_uniq)[n_uniq <= 1])
    fs2 <- as.formula(paste("surv_all ~ vitd_def * obese +", paste(adj2, collapse = " + ")))
    ft <- tryCatch(fit_cox(fs2, des), error = function(e) {
      say("  [WARN] subgroup ", name, " failed: ", conditionMessage(e)); NULL })
  }
  if (is.null(ft)) return(invisible(NULL))
  m <- additive_metrics(ft)
  SUB[[length(SUB) + 1]] <<- data.frame(
    subgroup = name, n = nrow(ds), events = sum(ds$all_cause_death, na.rm = TRUE),
    HR10 = round(m$hr10, 3), HR01 = round(m$hr01, 3), HR11 = round(m$hr11, 3),
    RERI = round(m$reri, 3), AP = round(m$ap, 3), S = round(m$S, 3),
    p_inter_multiplicative = signif(m$p_inter, 4), stringsAsFactors = FALSE)
  invisible(NULL)
}
run_subgroup("Sex: Male", sex == "Male")
run_subgroup("Sex: Female", sex == "Female")
run_subgroup("Age: 20-59", RIDAGEYR < 60)
run_subgroup("Age: >=60", RIDAGEYR >= 60)
run_subgroup("Race: Non-Hispanic White", RIDRETH1 == 3)
run_subgroup("Race: Non-Hispanic Black", RIDRETH1 == 4)
run_subgroup("Race: Other", !(RIDRETH1 %in% c(3, 4)))
run_subgroup("Diabetes: No", dm == 0)
run_subgroup("Diabetes: Yes", dm == 1)
run_subgroup("Smoking: Never", smoke == "Never")
run_subgroup("Smoking: Ever", smoke != "Never")

tab6 <- bind_rows(SUB)
write_csv(tab6, file.path(OUT_DIR, "table6_subgroups.csv"))
print(tab6)

## -----------------------------------------------------------------------------
## 8. Figures: weighted KM, 2D RCS surface, forest plot
## -----------------------------------------------------------------------------
say("\n--- Figures ---")
# 8.1 Weighted Kaplan-Meier by joint phenotype
km <- svykm(surv_all ~ pheno_short, design = des_full)
km_df <- do.call(rbind, lapply(names(km), function(g) {
  x <- km[[g]]
  data.frame(pheno = g, time = as.numeric(x$time), surv = as.numeric(x$surv),
             stringsAsFactors = FALSE)
}))
p_km <- ggplot(km_df, aes(time, surv, color = pheno)) +
  geom_line(linewidth = 1) +
  scale_color_manual(values = c("D0O0" = "#2b7bba", "D1O0" = "#f0a202",
                                "D0O1" = "#d55e00", "D1O1" = "#b2182b")) +
  labs(x = "Follow-up (years)", y = "Weighted survival probability",
       color = "Joint phenotype", title = "Weighted Kaplan-Meier curves by 25(OH)D x Obesity") +
  theme_bw(base_size = 12)
ggsave(file.path(OUT_DIR, "fig1_weighted_km.png"), p_km, width = 8, height = 5.5, dpi = 200)

# 8.2 Two-dimensional restricted cubic spline surface (25(OH)D x BMI)
fit_rcs <- tryCatch(
  fit_cox(surv_all ~ ns(LBXVIDMS, df = 3) * ns(BMXBMI, df = 3) +
            RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke +
            alcohol_user + pa_any + season + htn + dm + cvd + low_hdl + egfr,
          des_full),
  error = function(e) { say("  [WARN] RCS fit failed: ", conditionMessage(e)); NULL })
if (!is.null(fit_rcs)) {
  p_rcs_int <- wald_p_terms(fit_rcs, "^ns\\(LBXVIDMS")
  say(sprintf("  2D RCS interaction Wald P = %.4g", p_rcs_int))
  g_vit <- seq(25, 110, by = 5)
  g_bmi <- seq(20, 45, by = 1.25)
  grid <- expand.grid(LBXVIDMS = g_vit, BMXBMI = g_bmi,
                      RIDAGEYR = 48, sex = factor("Male", levels = levels(dm_full$sex)),
                      race = factor("Non-Hispanic White", levels = levels(dm_full$race)),
                      cycle = factor("2017", levels = levels(dm_full$cycle)),
                      edu = factor(levels(dm_full$edu)[4], levels = levels(dm_full$edu)),
                      INDFMPIR = 3.0, smoke = factor("Never", levels = levels(dm_full$smoke)),
                      alcohol_user = 1, pa_any = 1,
                      season = factor("Nov-Apr", levels = levels(dm_full$season)),
                      htn = 0, dm = 0, cvd = 0, low_hdl = 0, egfr = 95)
  lp <- suppressWarnings(as.numeric(predict(fit_rcs, newdata = grid, type = "lp")))
  ref_idx <- which.min(abs(grid$LBXVIDMS - 80) + abs(grid$BMXBMI - 22))
  grid$HR <- exp(lp - lp[ref_idx])
  p_surf <- ggplot(grid, aes(LBXVIDMS, BMXBMI, fill = HR)) +
    geom_tile() +
    geom_contour(aes(z = HR, fill = NULL), color = "white", linewidth = 0.35, alpha = 0.7) +
    scale_fill_viridis_c(option = "plasma", limits = c(0.4, 3), oob = scales::squish,
                         name = "HR vs\n25(OH)D=80, BMI=21.25") +
    labs(x = "Total 25(OH)D (nmol/L)", y = "BMI (kg/m2)",
         title = sprintf("Joint 25(OH)D x BMI spline surface (P_interaction = %.3g)", p_rcs_int)) +
    theme_bw(base_size = 12)
  ggsave(file.path(OUT_DIR, "fig2_rcs_surface.png"), p_surf, width = 8, height = 6, dpi = 200)
}

# 8.3 Forest plot for Model 3 of both mortality outcomes
p_forest <- ggplot(filter(tab2, model == "Model 3"),
                   aes(x = HR, y = interaction(outcome, label), color = outcome)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.2) +
  geom_point(size = 3) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 2.5)) +
  labs(x = "Hazard ratio (log scale)", y = NULL,
       title = "Model 3: joint 25(OH)D deficiency x obesity phenotype",
       color = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "fig3_forest.png"), p_forest, width = 9, height = 4.5, dpi = 200)

say("\nSaved: table2-table6 CSVs, fig1-fig3 PNGs, analysis_log.txt")
save_log()
