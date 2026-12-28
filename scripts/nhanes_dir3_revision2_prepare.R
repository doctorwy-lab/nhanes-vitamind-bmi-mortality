###############################################################################
# Revision 2 data preparation: assay audit, harmonized alcohol, MEC follow-up,
# and BMI-specific joint exposure groups.
###############################################################################
suppressPackageStartupMessages({library(haven); library(dplyr); library(readr)})
BASE_DIR <- getwd()
OUT_DIR <- file.path(BASE_DIR, "output", "revision2")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
CYCLES <- data.frame(start_year=c(2007L,2009L,2011L,2013L,2015L,2017L),
                     suffix=c("E","F","G","H","I","J"))

d <- readRDS(file.path(BASE_DIR,"output","analysis_df.rds"))
alc_list <- list(); assay_list <- list(); audit_list <- list()
for (i in seq_len(nrow(CYCLES))) {
  yr <- CYCLES$start_year[i]; sf <- CYCLES$suffix[i]
  apath <- file.path(BASE_DIR,"data","nhanes",as.character(yr),paste0("ALQ_",sf,".xpt"))
  vpath <- file.path(BASE_DIR,"data","nhanes",as.character(yr),paste0("VID_",sf,".xpt"))
  a <- read_xpt(apath) %>% mutate(across(everything(), as.numeric))
  a$cycle_start <- yr
  alc_list[[i]] <- a[,c("SEQN","cycle_start",intersect(c("ALQ101","ALQ110","ALQ111","ALQ120Q","ALQ120U","ALQ121","ALQ130"),names(a)))]
  v <- read_xpt(vpath)
  num <- v[,c("LBXVIDMS","LBXVD2MS","LBXVD3MS","LBXVE3MS")]
  num <- as.data.frame(lapply(num, as.numeric))
  assay_list[[i]] <- data.frame(SEQN=as.numeric(v$SEQN),cycle_start=yr,
                                LBXVIDMS_raw=num$LBXVIDMS,
                                LBXVD2MS_raw=num$LBXVD2MS,
                                LBXVD3MS_raw=num$LBXVD3MS,
                                LBXVE3MS_raw=num$LBXVE3MS)
  delta <- num$LBXVIDMS-num$LBXVD2MS-num$LBXVD3MS
  audit_list[[i]] <- data.frame(
    cycle_start=yr,n=nrow(v),total_label=attr(v$LBXVIDMS,"label"),
    d2_label=attr(v$LBXVD2MS,"label"),d3_label=attr(v$LBXVD3MS,"label"),
    epimer_label=attr(v$LBXVE3MS,"label"),
    total_min=min(num$LBXVIDMS,na.rm=TRUE),total_max=max(num$LBXVIDMS,na.rm=TRUE),
    median_abs_total_minus_d2d3=median(abs(delta),na.rm=TRUE),
    max_abs_total_minus_d2d3=max(abs(delta),na.rm=TRUE),
    total_matches_d2d3_within_0.02=mean(abs(delta)<=0.0201,na.rm=TRUE),
    epimer_not_used=1L,stringsAsFactors=FALSE)
}
alc <- bind_rows(alc_list)
assay <- bind_rows(assay_list)
assay_audit <- bind_rows(audit_list)
write_csv(assay_audit,file.path(OUT_DIR,"audit_vitamind_assay_by_cycle.csv"))

# Verify that the analytic exposure is exactly the released LBXVIDMS variable.
chk <- d %>% select(SEQN,cycle_start,LBXVIDMS) %>% left_join(assay,by=c("SEQN","cycle_start"))
stopifnot(max(abs(chk$LBXVIDMS-chk$LBXVIDMS_raw),na.rm=TRUE)<1e-8)
write_csv(data.frame(check=c("analytic_exposure_is_LBXVIDMS","epimer_used_in_exposure","unit"),
                     value=c("PASS","NO","nmol/L")),
          file.path(OUT_DIR,"audit_exposure_source.csv"))

# Merge all alcohol fields without overwriting ALQ130 already present.
d <- d %>% select(-any_of(c("ALQ101","ALQ111","ALQ130"))) %>% left_join(alc,by=c("SEQN","cycle_start"))

# Drinking days/year from cycle-specific but conceptually equivalent questions.
days_old <- rep(NA_real_,nrow(d))
q <- d$ALQ120Q; u <- d$ALQ120U
valid_q <- !is.na(q) & q>=0 & q<=365
zero_q <- valid_q & q==0
pos_q <- valid_q & q>0 & u %in% 1:3
days_old[zero_q] <- 0
days_old[pos_q] <- pmin(365,q[pos_q]*c(52,12,1)[u[pos_q]])
# Lifetime abstainers who skipped ALQ120 are valid past-year abstainers.
life_no_old <- d$cycle_start<2017 & d$ALQ101==2 & d$ALQ110==2
days_old[life_no_old %in% TRUE] <- 0

map121 <- c(`0`=0,`1`=365,`2`=330,`3`=182,`4`=104,`5`=52,
            `6`=30,`7`=12,`8`=9,`9`=4.5,`10`=1.5)
days_new <- unname(map121[as.character(d$ALQ121)])
life_no_new <- d$cycle_start==2017 & d$ALQ111==2
days_new[life_no_new %in% TRUE] <- 0

d$alcohol_days_year <- ifelse(d$cycle_start<2017,days_old,days_new)
d$alcohol_current <- ifelse(is.na(d$alcohol_days_year),NA_integer_,as.integer(d$alcohol_days_year>0))
d$alcohol_freq <- cut(d$alcohol_days_year,breaks=c(-Inf,0,51.999,207.999,Inf),
                      labels=c("None","<1 day/week","1-3 days/week",">=4 days/week"))
d$alcohol_freq <- factor(d$alcohol_freq,levels=c("None","<1 day/week","1-3 days/week",">=4 days/week"),ordered=TRUE)
d$alcohol_freq_code <- as.integer(d$alcohol_freq)-1L
d$alcohol_logdays <- log1p(d$alcohol_days_year)
d$ALQ130_clean <- ifelse(!is.na(d$ALQ130) & d$ALQ130>=1 & d$ALQ130<=95,d$ALQ130,NA_real_)
d$alcohol_drinks_week <- ifelse(d$alcohol_days_year==0,0,
                                d$alcohol_days_year*d$ALQ130_clean/52)

# Follow-up must begin at MEC examination, matching 25(OH)D and anthropometry.
d$followup_months <- d$PERMTH_EXM
d$time_yr <- d$PERMTH_EXM/12
# Six records have zero completed months; use the mid-month convention.
d$time_yr_model <- pmax(d$PERMTH_EXM,0.5)/12
d$followup_zero <- as.integer(d$PERMTH_EXM==0)

# Vitamin D x four BMI categories; normal weight + vitamin D sufficiency is reference.
d$vitd_def <- as.integer(d$LBXVIDMS<50)
d$bmi4 <- cut(d$BMXBMI,breaks=c(-Inf,18.5,25,30,Inf),right=FALSE,
              labels=c("Underweight","Normal weight","Overweight","Obesity"))
d$joint8 <- factor(paste0("D",d$vitd_def,"_",d$bmi4),
  levels=c("D0_Normal weight","D1_Normal weight","D0_Overweight","D1_Overweight",
           "D0_Obesity","D1_Obesity","D0_Underweight","D1_Underweight"))
# Put the small underweight groups last for presentation while retaining them in models.
d$joint8 <- factor(d$joint8,levels=c("D0_Normal weight","D1_Normal weight",
  "D0_Overweight","D1_Overweight","D0_Obesity","D1_Obesity","D0_Underweight","D1_Underweight"))
d$bmi3_noUW <- ifelse(d$BMXBMI<18.5,NA_character_,as.character(d$bmi4))
d$joint6_noUW <- factor(paste0("D",d$vitd_def,"_",d$bmi3_noUW),
  levels=c("D0_Normal weight","D1_Normal weight","D0_Overweight","D1_Overweight","D0_Obesity","D1_Obesity"))
# Normal-weight vs obesity subset for binary additive interaction.
d$interaction_subset <- as.integer(d$bmi4 %in% c("Normal weight","Obesity"))
d$obese_normalref <- ifelse(d$bmi4=="Normal weight",0L,ifelse(d$bmi4=="Obesity",1L,NA_integer_))
d$abdo_def <- as.integer(d$BMXWAIST>=ifelse(d$RIAGENDR==1,102,88))
d$joint_abdo <- factor(paste0("D",d$vitd_def,"A",d$abdo_def),levels=c("D0A0","D1A0","D0A1","D1A1"))
# Legacy four-group variable retained only for secondary comparability, excluding underweight.
d$pheno_noUW <- ifelse(d$BMXBMI<18.5,NA_character_,paste0("D",d$vitd_def,"O",as.integer(d$BMXBMI>=30)))
d$pheno_noUW <- factor(d$pheno_noUW,levels=c("D0O0","D1O0","D0O1","D1O1"))

# Standard model variables.
d$cycle <- factor(d$cycle_start)
d$race <- factor(d$RIDRETH1,levels=1:5,labels=c("Mexican American","Other Hispanic",
  "Non-Hispanic White","Non-Hispanic Black","Other Race / Multiracial"))
d$sex <- factor(d$sex)
d$edu <- factor(ifelse(d$DMDEDUC2 %in% 1:5,d$DMDEDUC2,NA_real_),levels=1:5)
d$smoke <- factor(d$smoke,levels=c("Never","Former","Current"))
d$season <- factor(d$RIDEXMON,levels=1:2,labels=c("Nov-Apr","May-Oct"))
d$status <- ifelse(d$heart_death==1,1L,ifelse(d$all_cause_death==1,2L,0L))

COV_M1 <- c("RIDAGEYR","sex","race","cycle")
COV_M2 <- c(COV_M1,"edu","INDFMPIR","smoke","alcohol_freq","pa_any","season")
COV_M3 <- c(COV_M2,"htn","dm","cvd","low_hdl","egfr")
d$cc_m1 <- as.integer(complete.cases(d[,COV_M1]))
d$cc_m2 <- as.integer(complete.cases(d[,COV_M2]))
d$cc_m3 <- as.integer(complete.cases(d[,COV_M3]))

# Audits of follow-up and alcohol derivations.
followup_audit <- d %>% group_by(cycle_start) %>% summarise(n=n(),
  permth_exm_missing=sum(is.na(PERMTH_EXM)),zero_exm=sum(PERMTH_EXM==0),
  mean_int_minus_exm=mean(PERMTH_INT-PERMTH_EXM,na.rm=TRUE),
  median_int_minus_exm=median(PERMTH_INT-PERMTH_EXM,na.rm=TRUE),.groups="drop")
write_csv(followup_audit,file.path(OUT_DIR,"audit_followup_by_cycle.csv"))
alcohol_audit <- d %>% group_by(cycle_start) %>% summarise(n=n(),
  missing_days=sum(is.na(alcohol_days_year)),pct_missing=100*mean(is.na(alcohol_days_year)),
  abstainer_pct_unweighted=100*mean(alcohol_days_year==0,na.rm=TRUE),
  mean_days_observed=mean(alcohol_days_year,na.rm=TRUE),
  drinks_week_missing=sum(is.na(alcohol_drinks_week)),.groups="drop")
write_csv(alcohol_audit,file.path(OUT_DIR,"audit_alcohol_by_cycle.csv"))
flow <- data.frame(measure=c("Full cohort","Complete Model 1","Complete Model 2 (primary)","Complete Model 3",
                             "All-cause deaths in Model 2 sample","Heart deaths in Model 2 sample",
                             "Underweight n","Zero MEC follow-up n"),
                   value=c(nrow(d),sum(d$cc_m1),sum(d$cc_m2),sum(d$cc_m3),
                           sum(d$all_cause_death[d$cc_m2==1]),sum(d$heart_death[d$cc_m2==1]),
                           sum(d$bmi4=="Underweight"),sum(d$followup_zero)))
write_csv(flow,file.path(OUT_DIR,"analysis_sample_summary.csv"))
saveRDS(d,file.path(OUT_DIR,"revision2_analysis_df.rds"))
writeLines(capture.output(print(flow,row.names=FALSE),print(alcohol_audit,row.names=FALSE),
                          print(assay_audit,row.names=FALSE)),
           file.path(OUT_DIR,"revision2_prepare_log.txt"))
cat("Revision 2 data prepared:",nrow(d),"participants\n")
print(flow,row.names=FALSE)
print(alcohol_audit,row.names=FALSE)
