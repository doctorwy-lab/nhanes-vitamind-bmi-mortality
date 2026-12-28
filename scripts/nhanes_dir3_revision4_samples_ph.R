###############################################################################
# Revision 4: analysis-set accounting and PH-violation sensitivity analyses
#  - exact unweighted n and weighted population for every analysis set
#  - locate the covariates driving the global PH test and re-estimate the
#    exposure associations under stratified / time-varying specifications
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust")
OUT <- file.path(getwd(),"output","revision2")
D <- readRDS(file.path(OUT,"revision2_analysis_df.rds")) %>%
  mutate(surv_all=Surv(time_yr_model,all_cause_death), surv_heart=Surv(time_yr_model,heart_death))
D6 <- D %>% filter(BMXBMI>=18.5)
M2 <- D6 %>% filter(cc_m2==1); M3 <- D6 %>% filter(cc_m3==1)
COV2 <- "RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
make_des <- function(d) svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=d)
G6 <- levels(M2$joint6_noUW)

## ---------------------------------------------------------------------------
## 1. Analysis sets: unweighted n, weighted population, deaths
## ---------------------------------------------------------------------------
sets <- list(
  "Full cohort (valid 25(OH)D, BMI, weights, design)" = D,
  "Underweight (BMI <18.5 kg/m2), excluded from six-category analysis" = D %>% filter(BMXBMI<18.5),
  "Six-category analysis set (BMI >=18.5 kg/m2)" = D6,
  "Six-category set with complete Model 2 covariates" = D6 %>% filter(cc_m2==1),
  "Full cohort with complete Model 2 covariates" = D %>% filter(cc_m2==1),
  "Model 2 primary complete-case analysis set" = M2,
  "Model 3 further-adjusted complete-case analysis set" = M3,
  "Underweight with complete Model 2 covariates" = D %>% filter(BMXBMI<18.5,cc_m2==1)
)
AS <- bind_rows(lapply(names(sets),function(nm){
  d <- sets[[nm]]
  data.frame(analysis_set=nm,n=nrow(d),weighted_population=round(sum(d$WTMEC6YR),0),
             all_cause_deaths=sum(d$all_cause_death),heart_disease_deaths=sum(d$heart_death))
}))
write_csv(AS,file.path(OUT,"r4_table_analysis_sets.csv"))
print(AS)

## prevalence denominator check: Table 1 / Table S1 are computed on D6
prev <- svymean(~joint6_noUW,design=make_des(D6))
cat("\nWeighted six-category prevalence on D6 (n =",nrow(D6),"):\n"); print(round(100*prev,2))
cat("Sum of weighted prevalences:",round(sum(100*prev),4),"\n")

## ---------------------------------------------------------------------------
## 2. PH violation: which covariates, and do exposure estimates change?
## ---------------------------------------------------------------------------
fit <- function(f,d) svycoxph(f,design=make_des(d),control=coxph.control(iter.max=100))
grab <- function(fit,label){
  b <- coef(fit); s <- sqrt(diag(as.matrix(vcov(fit))))
  terms <- paste0("joint6_noUW",G6[-1])
  data.frame(specification=label,group=G6[-1],
             HR=exp(b[terms]),ci_low=exp(b[terms]-1.96*s[terms]),ci_high=exp(b[terms]+1.96*s[terms]),
             estimate=sprintf("%.2f (%.2f, %.2f)",exp(b[terms]),exp(b[terms]-1.96*s[terms]),exp(b[terms]+1.96*s[terms])))
}
base <- fit(as.formula(paste("surv_all ~ joint6_noUW +",COV2)),M2)
res <- grab(base,"Model 2 (primary)")

M2s <- M2 %>% mutate(age60=factor(ifelse(RIDAGEYR>=60,"60+","<60"),levels=c("<60","60+")),
                     cycle_f=factor(cycle))
## NB: a stratifying factor must be dropped from the covariate list, otherwise the
## model is unidentifiable (stratum-specific baseline hazards absorb its main effect)
COV2_nocycle <- gsub("cycle + ","",COV2,fixed=TRUE)
COV2_nocycle <- gsub(" + cycle","",COV2_nocycle,fixed=TRUE)
safe <- function(expr,label){
  out <- tryCatch(expr,error=function(e){cat("FAILED:",label,conditionMessage(e),"\n");NULL})
  if(is.null(out)) NULL else grab(out,label)
}
res <- bind_rows(res,safe(fit(as.formula(paste("surv_all ~ joint6_noUW +",COV2_nocycle,"+ strata(cycle_f)")),M2s),
                          "Model 2 + strata(survey cycle)"))
res <- bind_rows(res,safe(fit(as.formula(paste("surv_all ~ joint6_noUW +",COV2,"+ strata(age60)")),M2s),
                          "Model 2 + strata(age <60 / >=60 years)"))
res <- bind_rows(res,safe(fit(as.formula(paste("surv_all ~ joint6_noUW +",COV2_nocycle,"+ strata(cycle_f) + strata(age60)")),M2s),
                          "Model 2 + strata(cycle) + strata(age)"))

## time-varying coefficients for the covariates that violate PH (age, cycle, pa_any)
## split the follow-up at 5 years and add covariate x post-5-year interactions
split5 <- function(d){
  cross <- d$time_yr_model>5
  a <- d[cross,]; b <- d[cross,]
  a$time_stop <- 5; a$event <- 0L
  b$time_start <- 5; b$event <- b$all_cause_death
  a$time_start <- 0
  rest <- d[!cross,]; rest$time_start <- 0; rest$time_stop <- rest$time_yr_model; rest$event <- rest$all_cause_death
  a$time_stop <- 5
  b$time_stop <- b$time_yr_model
  sp <- bind_rows(rest,a,b)
  sp$post <- as.integer(sp$time_start>=5)
  sp
}
sp <- split5(M2s)
sp$surv_split <- Surv(sp$time_start,sp$time_stop,sp$event)
tv <- safe(fit(as.formula(paste("surv_split ~ joint6_noUW +",COV2_nocycle,
                           "+ RIDAGEYR:post + pa_any:post + strata(cycle_f)")),sp),
           "Model 2 + age/physical-activity x time (>5 y) + strata(cycle)")
res <- bind_rows(res,tv)
write_csv(res,file.path(OUT,"r4_table_ph_sensitivity.csv"))

## age-stratified subgroup estimates (effect of age non-proportionality on exposure contrasts)
age_sub <- bind_rows(lapply(c("<60","60+"),function(g){
  d <- M2s %>% filter(age60==g)
  safe(fit(as.formula(paste("surv_all ~ joint6_noUW +",COV2)),d),paste0("Age-stratified model: ",g," years"))
}))
write_csv(age_sub,file.path(OUT,"r4_table_age_stratified.csv"))
cat("\nPH sensitivity specifications:\n"); print(res[,c("specification","group","estimate")])
cat("\nAge-stratified:\n"); print(age_sub[,c("specification","group","estimate")])
cat("\nRevision 4 analysis-set and PH sensitivity outputs written.\n")
