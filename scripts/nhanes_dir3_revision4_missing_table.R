###############################################################################
# Revision 4: per-variable missing-data table (STROBE item 14b)
#  unweighted and survey-weighted missingness for every variable used in the
#  exposure, outcome, Model 1/2/3 covariate sets and the sensitivity analyses
###############################################################################
suppressPackageStartupMessages({library(dplyr);library(readr)})
OUT <- file.path(getwd(),"output","revision2")
D  <- readRDS(file.path(OUT,"revision2_analysis_df.rds"))
D6 <- D %>% filter(BMXBMI>=18.5)

vars <- list(
  c("LBXVIDMS","Serum 25(OH)D (LBXVIDMS), nmol/L","Exposure"),
  c("BMXBMI","Body mass index (BMXBMI), kg/m2","Exposure"),
  c("BMXWAIST","Waist circumference (BMXWAIST), cm","Exposure (abdominal-obesity analysis)"),
  c("all_cause_death","All-cause death (MORTSTAT)","Outcome"),
  c("heart_death","Heart disease death (UCOD_LEADING = 001)","Outcome"),
  c("PERMTH_EXM","Follow-up from examination (PERMTH_EXM), months","Outcome"),
  c("RIDAGEYR","Age (RIDAGEYR), years","Model 1"),
  c("sex","Sex (RIAGENDR)","Model 1"),
  c("race","Race/ethnicity (RIDRETH1)","Model 1"),
  c("cycle","Survey cycle","Model 1"),
  c("edu","Educational attainment (DMDEDUC2)","Model 2"),
  c("INDFMPIR","Poverty income ratio (INDFMPIR)","Model 2"),
  c("smoke","Smoking status (SMQ020/SMQ040)","Model 2"),
  c("alcohol_freq","Past-year drinking frequency (ALQ120Q/ALQ120U)","Model 2"),
  c("pa_any","Any moderate/vigorous physical activity (PAQ605-PAQ665)","Model 2"),
  c("season","Season of examination (RIDEXMON)","Model 2"),
  c("htn","Hypertension (blood pressure, diagnosis, medication)","Model 3"),
  c("dm","Diabetes (diagnosis, fasting glucose, HbA1c)","Model 3"),
  c("cvd","Self-reported cardiovascular disease (MCQ160B-F)","Model 3"),
  c("low_hdl","Low HDL cholesterol (LBDHDD)","Model 3"),
  c("egfr","Estimated glomerular filtration rate (LBXSCR, CKD-EPI 2021)","Model 3"),
  c("LBXTR","Fasting triglycerides (LBXTR), fasting subsample","Sensitivity analysis"),
  c("WTSAF2YR","Fasting subsample weight (WTSAF2YR)","Sensitivity analysis")
)

tab <- bind_rows(lapply(vars,function(v){
  one <- function(d,setlab){
    x <- d[[v[1]]]
    miss <- is.na(x)
    data.frame(analysis_set=setlab, variable=v[2], role=v[3],
               n=nrow(d), n_missing=sum(miss),
               pct_missing_unweighted=round(100*mean(miss),2),
               pct_missing_weighted=round(100*sum(d$WTMEC6YR[miss])/sum(d$WTMEC6YR),2),
               stringsAsFactors=FALSE)
  }
  bind_rows(one(D,"Full cohort (n = 30,059)"), one(D6,"Six-category set (n = 29,584)"))
}))
write_csv(tab,file.path(OUT,"r4_table_missing_by_variable.csv"))
print(tab %>% filter(analysis_set=="Six-category set (n = 29,584)") %>%
        select(role,variable,n_missing,pct_missing_unweighted,pct_missing_weighted),row.names=FALSE)

## complete-case counts by covariate set
cat("\nComplete-case counts:\n")
cat("Model 1:",sum(D6$cc_m1==1),"| Model 2:",sum(D6$cc_m2==1),"| Model 3:",sum(D6$cc_m3==1),"\n")
cat("Full cohort Model 2:",sum(D$cc_m2==1),"\n")
cat("\nRevision 4 missing-by-variable table written.\n")
