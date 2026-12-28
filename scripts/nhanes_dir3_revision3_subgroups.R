###############################################################################
# Revision 3 (E/F): subgroup analyses with full confidence intervals and
# multiplicity correction, plus additional exposure-definition sensitivities
# (BMI >= 25 dichotomy, waist circumference, fasting subsample).
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust")
OUT <- file.path(getwd(),"output","revision2")
LOG <- character(0); say <- function(...){m<-paste0(...);cat(m,"\n",sep="");LOG<<-c(LOG,m)}
D <- readRDS(file.path(OUT,"revision2_analysis_df.rds")) %>%
  mutate(surv_all=Surv(time_yr_model,all_cause_death), surv_heart=Surv(time_yr_model,heart_death))
M2 <- D %>% filter(BMXBMI>=18.5, cc_m2==1)
COV2 <- "RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
make_des <- function(d,w="WTMEC6YR") svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=as.formula(paste0("~",w)),nest=TRUE,data=d)
fmt <- function(x,lo,hi,dig=2) sprintf(paste0("%.",dig,"f (%.",dig,"f, %.",dig,"f)"),x,lo,hi)

## Additive interaction metrics from a vitd_def * obese_normalref model.
add_metrics <- function(fit){
  idx <- match(c("vitd_def","obese_normalref","vitd_def:obese_normalref"),names(coef(fit)))
  b <- as.numeric(coef(fit)[idx]); V <- as.matrix(vcov(fit))[idx,idx]
  h10 <- exp(b[1]); h01 <- exp(b[2]); h11 <- exp(sum(b))
  se11 <- sqrt(as.numeric(c(1,1,1)%*%V%*%c(1,1,1)))
  reri <- h11-h10-h01+1
  gr <- c(h11-h10,h11-h01,h11); se_r <- sqrt(as.numeric(t(gr)%*%V%*%gr))
  den <- (h10-1)+(h01-1); S <- (h11-1)/den
  gs <- c((h11*den-(h11-1)*h10)/den^2,(h11*den-(h11-1)*h01)/den^2,h11/den); se_s <- sqrt(as.numeric(t(gs)%*%V%*%gs))
  list(HR10=h10,HR10_ci=c(exp(b[1]-1.96*sqrt(V[1,1])),exp(b[1]+1.96*sqrt(V[1,1]))),
       HR01=h01,HR01_ci=c(exp(b[2]-1.96*sqrt(V[2,2])),exp(b[2]+1.96*sqrt(V[2,2]))),
       HR11=h11,HR11_ci=c(exp(sum(b)-1.96*se11),exp(sum(b)+1.96*se11)),
       RERI=reri,RERI_ci=c(reri-1.96*se_r,reri+1.96*se_r),RERI_p=2*pnorm(-abs(reri/se_r)),
       S=S,S_ci=c(S-1.96*se_s,S+1.96*se_s),
       p_mult=2*pnorm(-abs(b[3]/sqrt(V[3,3]))))
}

## ---------------------------------------------------------------------------
## 1. Subgroup analyses (normal weight vs obesity subset, four categories)
## ---------------------------------------------------------------------------
M2$race3 <- ifelse(M2$race=="Non-Hispanic White","Non-Hispanic White",
             ifelse(M2$race=="Non-Hispanic Black","Non-Hispanic Black","Other"))
M2$age_grp2 <- ifelse(M2$RIDAGEYR<60,"<60 years",">=60 years")
M2$pir_grp2 <- ifelse(M2$INDFMPIR<1.3,"PIR <1.3","PIR >=1.3")
M2$smoke2 <- ifelse(M2$smoke=="Never","Never smoker","Former or current smoker")
M2$dm2 <- ifelse(M2$dm==1,"Diabetes","No diabetes")
SUBGROUPS <- list(
  list(name="Sex",var="sex",drop="sex"),
  list(name="Age",var="age_grp2",drop=NULL),
  list(name="Race/ethnicity",var="race3",drop="race"),
  list(name="Poverty income ratio",var="pir_grp2",drop="INDFMPIR"),
  list(name="Smoking",var="smoke2",drop="smoke"),
  list(name="Diabetes",var="dm2",drop=NULL))
rows <- list()
for(sg in SUBGROUPS){
  levs <- if(sg$var=="sex") c("Male","Female") else if(sg$var=="age_grp2") c("<60 years",">=60 years") else
          if(sg$var=="race3") c("Non-Hispanic White","Non-Hispanic Black","Other") else
          if(sg$var=="pir_grp2") c("PIR <1.3","PIR >=1.3") else if(sg$var=="smoke2") c("Never smoker","Former or current smoker") else
          c("No diabetes","Diabetes")
  for(lv in levs){
    ds <- M2 %>% filter(interaction_subset==1, .data[[sg$var]]==lv)
    cov <- if(is.null(sg$drop)) COV2 else gsub(paste0(" \\+ ",sg$drop),"",COV2)
    cov <- if(is.null(sg$drop)) COV2 else paste(setdiff(strsplit(COV2," \\+ ")[[1]],sg$drop),collapse=" + ")
    for(oc in c("all","heart")){
      yy <- ifelse(oc=="all","surv_all","surv_heart"); outlab <- ifelse(oc=="all","All-cause mortality","Heart disease mortality")
      ev <- ifelse(oc=="all","all_cause_death","heart_death")
      ft <- tryCatch(svycoxph(as.formula(paste(yy,"~ vitd_def * obese_normalref +",cov)),design=make_des(ds),control=coxph.control(iter.max=100)),
                     error=function(e){say("  subgroup failed: ",sg$name," ",lv," ",outlab,": ",conditionMessage(e));NULL})
      if(is.null(ft)) next
      mm <- add_metrics(ft)
      rows[[length(rows)+1]] <- data.frame(subgroup=sg$name,level=lv,outcome=outlab,n=nrow(ds),events=sum(ds[[ev]]),
        HR10=fmt(mm$HR10,mm$HR10_ci[1],mm$HR10_ci[2]),HR01=fmt(mm$HR01,mm$HR01_ci[1],mm$HR01_ci[2]),
        HR11=fmt(mm$HR11,mm$HR11_ci[1],mm$HR11_ci[2]),
        RERI=fmt(mm$RERI,mm$RERI_ci[1],mm$RERI_ci[2],3),RERI_p=mm$RERI_p,
        S=fmt(mm$S,mm$S_ci[1],mm$S_ci[2],3),p_multiplicative=mm$p_mult,stringsAsFactors=FALSE)
    }
  }
}
SG <- bind_rows(rows)
## Multiplicity correction across subgroup interaction tests, within outcome.
SG <- SG %>% group_by(outcome) %>% mutate(p_fdr_bh=p.adjust(p_multiplicative,method="BH"),
                                          p_bonferroni=p.adjust(p_multiplicative,method="bonferroni")) %>% ungroup()
write_csv(SG,file.path(OUT,"r3_table_subgroups.csv"))
say("Subgroup analyses:"); print(SG %>% select(subgroup,level,outcome,n,events,HR10,HR01,HR11,RERI,p_multiplicative,p_fdr_bh),row.names=FALSE)

## ---------------------------------------------------------------------------
## 2. Additional exposure-definition sensitivities (six-category phenotype)
## ---------------------------------------------------------------------------
sens <- list()
run_sens <- function(name,ds,exposure,groups,cov=COV2,outcome="all",w="WTMEC6YR"){
  yy <- ifelse(outcome=="all","surv_all","surv_heart"); outlab <- ifelse(outcome=="all","All-cause mortality","Heart disease mortality")
  ev <- ifelse(outcome=="all","all_cause_death","heart_death")
  ft <- tryCatch(svycoxph(as.formula(paste(yy,"~",exposure,"+",cov)),design=make_des(ds,w),control=coxph.control(iter.max=100)),
                 error=function(e){say("  sensitivity failed: ",name,": ",conditionMessage(e));NULL})
  if(is.null(ft)) return(invisible(NULL))
  for(g in groups[-1]){
    term <- paste0(exposure,g); b <- as.numeric(coef(ft)[term]); s <- sqrt(as.matrix(vcov(ft))[term,term])
    sens[[length(sens)+1]] <<- data.frame(analysis=name,outcome=outlab,n=nrow(ds),events=sum(ds[[ev]]),group=g,
      est=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),estimate=fmt(exp(b),exp(b-1.96*s),exp(b+1.96*s)),
      p_value=2*pnorm(-abs(b/s)),stringsAsFactors=FALSE)
  }
}
G6 <- levels(M2$joint6_noUW)
## BMI >= 25 dichotomy (overweight and obesity pooled)
M2$pheno_bmi25 <- factor(paste0("D",M2$vitd_def,"_",ifelse(M2$BMXBMI>=25,"BMI>=25","BMI<25")),
                         levels=c("D0_BMI<25","D1_BMI<25","D0_BMI>=25","D1_BMI>=25"))
for(oc in c("all","heart")) run_sens("BMI >= 25 kg/m2 dichotomy",M2,"pheno_bmi25",levels(M2$pheno_bmi25),outcome=oc)
## Waist-circumference definition
GA <- levels(M2$joint_abdo)
for(oc in c("all","heart")) run_sens("Abdominal obesity (waist circumference)",M2,"joint_abdo",GA,outcome=oc)
## Fasting subsample with triglycerides
FS <- M2 %>% filter(!is.na(WTSAF2YR), WTSAF2YR>0, !is.na(LBXTR)) %>% mutate(log_tg=log(LBXTR), WTSAF6YR=WTSAF2YR/6)
say("Fasting subsample n=",nrow(FS)," (",round(100*nrow(FS)/nrow(M2),1),"% of the Model 2 sample)")
for(oc in c("all","heart")) run_sens("Fasting subsample, triglycerides added",FS,"joint6_noUW",G6,cov=paste(COV2,"+ log_tg"),outcome=oc,w="WTSAF6YR")
SS <- bind_rows(sens); write_csv(SS,file.path(OUT,"r3_table_definition_sensitivity.csv"))
say("\nDefinition sensitivities:"); print(SS %>% select(analysis,outcome,group,estimate,p_value),row.names=FALSE)

writeLines(LOG,file.path(OUT,"r3_subgroup_log.txt"))
cat("\nRevision 3 subgroup module complete.\n")
