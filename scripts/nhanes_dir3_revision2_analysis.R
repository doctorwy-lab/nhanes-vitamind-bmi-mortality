###############################################################################
# Revision 2 primary and secondary survey-weighted mortality analyses.
# Primary estimand: total association (Model 2), normal-weight reference,
# BMI <18.5 excluded; Model 3 is further adjustment for potential mediators.
###############################################################################
suppressPackageStartupMessages({
  library(survey); library(dplyr); library(tidyr); library(readr)
  library(survival); library(splines)
})
options(survey.lonely.psu="adjust")
BASE_DIR <- getwd(); OUT_DIR <- file.path(BASE_DIR,"output","revision2")
dir.create(OUT_DIR,showWarnings=FALSE,recursive=TRUE)
LOG <- character(0); say <- function(...){m<-paste0(...);cat(m,"\n",sep="");LOG<<-c(LOG,m)}
D <- readRDS(file.path(OUT_DIR,"revision2_analysis_df.rds"))
D <- D %>% mutate(surv_all=Surv(time_yr_model,all_cause_death),
                  surv_heart=Surv(time_yr_model,heart_death))
D6 <- D %>% filter(BMXBMI>=18.5)
M2 <- D6 %>% filter(cc_m2==1)
M3 <- D6 %>% filter(cc_m3==1)
make_des <- function(d,weight="WTMEC6YR") {
  f <- as.formula(paste0("~",weight))
  svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=f,nest=TRUE,data=d)
}
fit_cox <- function(f,d) svycoxph(f,design=make_des(d),x=TRUE,y=TRUE,
                                  control=coxph.control(iter.max=100))
fmt <- function(x,lo,hi,dig=2) sprintf(paste0("%.",dig,"f (%.",dig,"f, %.",dig,"f)"),x,lo,hi)
fmtp <- function(p) ifelse(is.na(p),"NA",ifelse(p<0.0001,"<0.0001",sprintf("%.4f",p)))
row_est <- function(fit,term,outcome,model,n,events,label=NULL){
  b<-as.numeric(coef(fit)[term]);s<-sqrt(as.matrix(vcov(fit))[term,term]);
  data.frame(outcome=outcome,model=model,n=n,events=events,term=term,
             group=ifelse(is.null(label),term,label),HR=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),
             estimate=fmt(exp(b),exp(b-1.96*s),exp(b+1.96*s)),p_value=2*pnorm(-abs(b/s)),stringsAsFactors=FALSE)
}
extract_groups <- function(fit,var,lev,outcome,model,n,events){
  bind_rows(lapply(lev[-1],function(g) row_est(fit,paste0(var,g),outcome,model,n,events,g)))
}
G6 <- levels(D6$joint6_noUW)
COV1 <- "RIDAGEYR + sex + race + cycle"
COV2 <- paste(COV1,"+ edu + INDFMPIR + smoke + alcohol_freq + pa_any + season")
COV3 <- paste(COV2,"+ htn + dm + cvd + low_hdl + egfr")

## Primary Cox models: M1/M2 share the M2 complete-case sample; M3 uses its own CC sample.
say("Primary sample: n=",nrow(M2),", all deaths=",sum(M2$all_cause_death),", heart deaths=",sum(M2$heart_death))
tab2 <- list(); fits2 <- list(); fits3 <- list()
for(oc in c("all","heart")){
  yy <- ifelse(oc=="all","surv_all","surv_heart"); outlab <- ifelse(oc=="all","All-cause mortality","Heart disease mortality")
  f1 <- as.formula(paste(yy,"~ joint6_noUW +",COV1)); f2 <- as.formula(paste(yy,"~ joint6_noUW +",COV2)); f3 <- as.formula(paste(yy,"~ joint6_noUW +",COV3))
  a1<-fit_cox(f1,M2);a2<-fit_cox(f2,M2);a3<-fit_cox(f3,M3)
  fits2[[oc]]<-a2;fits3[[oc]]<-a3
  tab2[[paste0(oc,"1")]]<-extract_groups(a1,"joint6_noUW",G6,outlab,"Model 1",nrow(M2),sum(M2[[ifelse(oc=="all","all_cause_death","heart_death")]]))
  tab2[[paste0(oc,"2")]]<-extract_groups(a2,"joint6_noUW",G6,outlab,"Model 2 (primary)",nrow(M2),sum(M2[[ifelse(oc=="all","all_cause_death","heart_death")]]))
  tab2[[paste0(oc,"3")]]<-extract_groups(a3,"joint6_noUW",G6,outlab,"Model 3 (further adjusted)",nrow(M3),sum(M3[[ifelse(oc=="all","all_cause_death","heart_death")]]))
}
T2 <- bind_rows(tab2)
write_csv(T2,file.path(OUT_DIR,"r2_table2_cox_joint6.csv"))
say("\nPRIMARY MODEL 2");print(T2%>%filter(model=="Model 2 (primary)")%>%select(outcome,group,estimate,p_value),row.names=FALSE)

## Follow-up summary.
follow <- data.frame(sample=c("Model 2 primary","Model 3 further adjusted"),
  n=c(nrow(M2),nrow(M3)),all_deaths=c(sum(M2$all_cause_death),sum(M3$all_cause_death)),
  heart_deaths=c(sum(M2$heart_death),sum(M3$heart_death)),
  median_months=c(median(M2$PERMTH_EXM),median(M3$PERMTH_EXM)),
  max_years=c(max(M2$time_yr_model),max(M3$time_yr_model)),
  weighted_person_years=c(sum(M2$WTMEC6YR*M2$time_yr_model),sum(M3$WTMEC6YR*M3$time_yr_model)))
write_csv(follow,file.path(OUT_DIR,"r2_followup_summary.csv"))

## Weighted baseline table by six joint groups.
baseline_vars <- c("RIDAGEYR","LBXVIDMS","BMXBMI","BMXWAIST","crp_mgL","LBXGH","uacr","egfr","INDFMPIR","alcohol_days_year")
cat_vars <- c("sex","race","season","smoke","alcohol_freq","dm","low_hdl","htn")
D6$joint6_noUW <- factor(D6$joint6_noUW,levels=G6)
des6 <- make_des(D6)
base_rows <- list()
for(v in baseline_vars){
  means<-svyby(as.formula(paste0("~",v)),~joint6_noUW,des6,svymean,na.rm=TRUE,vartype=c("se","ci"),keep.names=FALSE)
  overall<-svymean(as.formula(paste0("~",v)),des6,na.rm=TRUE)
  vals<-setNames(sprintf("%.2f (%.2f)",means[[v]],means$se),means$joint6_noUW)
  base_rows[[length(base_rows)+1]]<-data.frame(variable=v,level="Mean (SE)",Overall=sprintf("%.2f (%.2f)",coef(overall)[1],SE(overall)[1]),as.list(vals),check.names=FALSE)
}
for(v in cat_vars){
  for(l in levels(D6[[v]])){
    tmp<-D6;tmp$ind<-as.integer(tmp[[v]]==l);dd<-make_des(tmp)
    means<-svyby(~ind,~joint6_noUW,dd,svymean,na.rm=TRUE,vartype="se",keep.names=FALSE)
    overall<-svymean(~ind,dd,na.rm=TRUE)
    vals<-setNames(sprintf("%.2f",100*means$ind),means$joint6_noUW)
    base_rows[[length(base_rows)+1]]<-data.frame(variable=v,level=l,Overall=sprintf("%.2f",100*coef(overall)[1]),as.list(vals),check.names=FALSE)
  }
}
T1<-bind_rows(base_rows)
write_csv(T1,file.path(OUT_DIR,"r2_table1_baseline_joint6.csv"))
# Weighted phenotype prevalence.
prev<-svymean(~joint6_noUW,des6)
prev_df<-data.frame(group=names(coef(prev)),weighted_pct=100*as.numeric(coef(prev)),se_pct=100*as.numeric(SE(prev)))
write_csv(prev_df,file.path(OUT_DIR,"r2_joint6_weighted_prevalence.csv"))

## Additive interaction: normal weight vs obesity only (overweight/underweight excluded).
additive_metrics <- function(fit,d_name="vitd_def",o_name="obese_normalref",i_name="vitd_def:obese_normalref"){
  idx<-match(c(d_name,o_name,i_name),names(coef(fit)));b<-as.numeric(coef(fit)[idx]);V<-as.matrix(vcov(fit))[idx,idx]
  h10<-exp(b[1]);h01<-exp(b[2]);h11<-exp(sum(b));reri<-h11-h10-h01+1;ap<-reri/h11;den<-(h10-1)+(h01-1);S<-(h11-1)/den
  gr<-c(h11-h10,h11-h01,h11);ga<-c((h01-1)/h11,(h10-1)/h11,(h10+h01-1)/h11)
  gs<-c((h11*den-(h11-1)*h10)/den^2,(h11*den-(h11-1)*h01)/den^2,h11/den)
  se<-function(g)sqrt(as.numeric(t(g)%*%V%*%g));ci<-function(x,s)c(x-1.96*s,x+1.96*s);z<-function(x,s)2*pnorm(-abs(x/s))
  list(hr10=h10,hr01=h01,hr11=h11,reri=reri,reri_ci=ci(reri,se(gr)),reri_p=z(reri,se(gr)),
       ap=ap,ap_ci=ci(ap,se(ga)),S=S,S_ci=ci(S,se(gs)),p_mult=2*pnorm(-abs(b[3]/sqrt(V[3,3]))))
}
int_rows<-list(); int_fits<-list()
for(oc in c("all","heart")){
  yy<-ifelse(oc=="all","surv_all","surv_heart");outlab<-ifelse(oc=="all","All-cause mortality","Heart disease mortality")
  for(m in c(2,3)){
    ds<-D%>%filter(interaction_subset==1,(if(m==2)cc_m2 else cc_m3)==1)
    ff<-as.formula(paste(yy,"~ vitd_def * obese_normalref +",if(m==2)COV2 else COV3))
    ft<-fit_cox(ff,ds);mm<-additive_metrics(ft);int_fits[[paste(oc,m)]]<-ft
    int_rows[[length(int_rows)+1]]<-data.frame(outcome=outlab,model=paste0("Model ",m),n=nrow(ds),
      HR10=mm$hr10,HR01=mm$hr01,HR11=mm$hr11,RERI=mm$reri,RERI_low=mm$reri_ci[1],RERI_high=mm$reri_ci[2],
      RERI_p=mm$reri_p,AP=mm$ap,AP_low=mm$ap_ci[1],AP_high=mm$ap_ci[2],S=mm$S,S_low=mm$S_ci[1],S_high=mm$S_ci[2],
      p_multiplicative=mm$p_mult,estimate_RERI=fmt(mm$reri,mm$reri_ci[1],mm$reri_ci[2],3))
  }
}
T3<-bind_rows(int_rows);write_csv(T3,file.path(OUT_DIR,"r2_table3_additive_normal_vs_obesity.csv"))
say("\nADDITIVE INTERACTION");print(T3%>%select(outcome,model,estimate_RERI,RERI_p,p_multiplicative),row.names=FALSE)

## Parallel abdominal obesity analysis (main secondary exposure).
ab_rows<-list();ab_fits<-list();GA<-levels(D$joint_abdo)
for(oc in c("all","heart")){
  yy<-ifelse(oc=="all","surv_all","surv_heart");outlab<-ifelse(oc=="all","All-cause mortality","Heart disease mortality")
  for(m in c(2,3)){
    ds<-D%>%filter((if(m==2)cc_m2 else cc_m3)==1)
    ff<-as.formula(paste(yy,"~ joint_abdo +",if(m==2)COV2 else COV3));ft<-fit_cox(ff,ds)
    ab_fits[[paste(oc,m)]]<-ft
    ab_rows[[length(ab_rows)+1]]<-extract_groups(ft,"joint_abdo",GA,outlab,paste0("Model ",m),nrow(ds),sum(ds[[ifelse(oc=="all","all_cause_death","heart_death")]]))
  }
}
TAB<-bind_rows(ab_rows);write_csv(TAB,file.path(OUT_DIR,"r2_table4_abdominal_obesity_models.csv"))

## Fine-Gray subdistribution hazards for six joint BMI groups.
Tmax<-max(M2$time_yr_model)
M2<-M2%>%mutate(fg_time=ifelse(status==2,Tmax,time_yr_model),fg_event=as.integer(status==1),fg_surv=Surv(fg_time,fg_event))
M3<-M3%>%mutate(fg_time=ifelse(status==2,Tmax,time_yr_model),fg_event=as.integer(status==1),fg_surv=Surv(fg_time,fg_event))
fg2<-fit_cox(as.formula(paste("fg_surv ~ joint6_noUW +",COV2)),M2)
fg3<-fit_cox(as.formula(paste("fg_surv ~ joint6_noUW +",COV3)),M3)
FG<-bind_rows(extract_groups(fg2,"joint6_noUW",G6,"Heart disease mortality (Fine-Gray)","Model 2 (primary)",nrow(M2),sum(M2$heart_death)),
              extract_groups(fg3,"joint6_noUW",G6,"Heart disease mortality (Fine-Gray)","Model 3 (further adjusted)",nrow(M3),sum(M3$heart_death)))
FG<-FG%>%rename(sHR=HR);write_csv(FG,file.path(OUT_DIR,"r2_table5_finegray_joint6.csv"))

## Weighted Aalen-Johansen CIFs, six groups, with 200 PSU bootstrap replicates.
aj_cif<-function(tm,st,w,grid){
  et<-sort(unique(tm[st%in%c(1L,2L)]));nt<-vapply(et,function(tt)sum(w[tm>=tt]),numeric(1));
  d1<-vapply(et,function(tt)sum(w[tm==tt&st==1L]),numeric(1));d2<-vapply(et,function(tt)sum(w[tm==tt&st==2L]),numeric(1));
  p<-cumprod(1-(d1+d2)/nt);pl<-c(1,head(p,-1));c1<-cumsum(pl*d1/nt);c2<-cumsum(pl*d2/nt);
  idx<-vapply(grid,function(g){k<-which(et<=g);if(length(k))max(k)else 0L},integer(1));
  list(c1=ifelse(idx>0,c1[pmax(idx,1)],0),c2=ifelse(idx>0,c2[pmax(idx,1)],0))
}
GRID<-seq(0,13,0.1);w0<-M2$WTMEC6YR
cif_est<-setNames(lapply(G6,function(g){k<-which(M2$joint6_noUW==g);aj_cif(M2$time_yr_model[k],M2$status[k],w0[k],GRID)}),G6)
set.seed(20261226);B<-200;strata_u<-unique(M2$SDMVSTRA_6yr)
psu_map<-setNames(lapply(strata_u,function(s)unique(M2$SDMVPSU[M2$SDMVSTRA_6yr==s])),as.character(strata_u))
boot1<-array(NA_real_,c(B,length(GRID),length(G6)));boot2<-boot1
for(b in seq_len(B)){
  wb<-numeric(nrow(M2))
  for(s in as.character(strata_u)){
    pu<-psu_map[[s]];pick<-sample(pu,length(pu),replace=TRUE);mult<-table(pick);idx<-which(M2$SDMVSTRA_6yr==as.numeric(s));
    mv<-as.numeric(mult[as.character(M2$SDMVPSU[idx])]);mv[is.na(mv)]<-0;wb[idx]<-w0[idx]*mv
  }
  for(gi in seq_along(G6)){k<-which(M2$joint6_noUW==G6[gi]);cc<-aj_cif(M2$time_yr_model[k],M2$status[k],wb[k],GRID);boot1[b,,gi]<-cc$c1;boot2[b,,gi]<-cc$c2}
}
cif_long<-bind_rows(lapply(seq_along(G6),function(gi)bind_rows(
  data.frame(years=GRID,group=G6[gi],event="Heart disease death",CIF=100*cif_est[[G6[gi]]]$c1),
  data.frame(years=GRID,group=G6[gi],event="Other-cause death",CIF=100*cif_est[[G6[gi]]]$c2))))
write_csv(cif_long,file.path(OUT_DIR,"r2_cif_curves_joint6.csv"))
cif_rows<-list()
for(gi in seq_along(G6))for(tp in c(5,10))for(ev in 1:2){
  j<-which.min(abs(GRID-tp));pt<-if(ev==1)cif_est[[G6[gi]]]$c1[j]else cif_est[[G6[gi]]]$c2[j];bs<-if(ev==1)boot1[,j,gi]else boot2[,j,gi]
  lo<-quantile(bs,.025,na.rm=TRUE);hi<-quantile(bs,.975,na.rm=TRUE)
  cif_rows[[length(cif_rows)+1]]<-data.frame(years=tp,group=G6[gi],event=ifelse(ev==1,"Heart disease death","Other-cause death"),
    CIF_pct=100*pt,ci_low_pct=100*lo,ci_high_pct=100*hi,estimate=fmt(100*pt,100*lo,100*hi))
}
TCIF<-bind_rows(cif_rows);write_csv(TCIF,file.path(OUT_DIR,"r2_table6_cif_joint6.csv"))

## Weighted Kaplan-Meier data and two-dimensional RCS surface, primary Model 2.
km<-svykm(surv_all~joint6_noUW,design=make_des(M2))
km_df<-bind_rows(lapply(names(km),function(g){x<-km[[g]];data.frame(group=g,time=as.numeric(x$time),surv=as.numeric(x$surv))}))
write_csv(km_df,file.path(OUT_DIR,"r2_weighted_km_joint6.csv"))
rcs_fit<-fit_cox(as.formula(paste("surv_all ~ ns(LBXVIDMS,df=3)*ns(BMXBMI,df=3) +",COV2)),M2)
saveRDS(list(cox_m2=fits2,cox_m3=fits3,fg_m2=fg2,fg_m3=fg3,rcs=rcs_fit,abdominal=ab_fits),file.path(OUT_DIR,"r2_model_fits.rds"))
grid<-expand.grid(LBXVIDMS=seq(25,110,5),BMXBMI=seq(18.5,45,1.25))
grid$RIDAGEYR<-48;grid$sex<-factor("Male",levels=levels(M2$sex));grid$race<-factor("Non-Hispanic White",levels=levels(M2$race));grid$cycle<-factor("2017",levels=levels(M2$cycle));
grid$edu<-factor("4",levels=levels(M2$edu));grid$INDFMPIR<-3;grid$smoke<-factor("Never",levels=levels(M2$smoke));grid$alcohol_freq<-factor("<1 day/week",levels=levels(M2$alcohol_freq),ordered=TRUE);grid$pa_any<-1;grid$season<-factor("Nov-Apr",levels=levels(M2$season))
lp<-suppressWarnings(as.numeric(predict(rcs_fit,newdata=grid,type="lp")));ref<-which.min(abs(grid$LBXVIDMS-80)+abs(grid$BMXBMI-22.5));grid$HR<-exp(lp-lp[ref])
write_csv(grid%>%select(LBXVIDMS,BMXBMI,HR),file.path(OUT_DIR,"r2_rcs_surface_model2.csv"))

## E-values for the combined vitamin D deficiency + obesity group in Model 2.
evalue<-function(hr,lo){f<-function(x){y<-ifelse(x<1,1/x,x);y+sqrt(y*(y-1))};c(point=f(hr),bound=f(ifelse(hr>=1,lo,1/lo)))}
hrrow<-T2%>%filter(outcome=="All-cause mortality",model=="Model 2 (primary)",group=="D1_Obesity")
EV<-evalue(hrrow$HR,hrrow$ci_low);write_csv(data.frame(measure=names(EV),value=EV),file.path(OUT_DIR,"r2_evalue_combined_obesity.csv"))

## Sensitivity analyses: underweight retained separately, alcohol parameterization,
## quantity, zero-follow-up exclusion, 24-month lag, alternative cutoffs, and cycle robustness.
sens_rows<-list()
run_sens<-function(name,ds,exposure="joint6_noUW",cov=COV2,groups=NULL,outcome="all"){
  yy<-ifelse(outcome=="all","surv_all","surv_heart");outlab<-ifelse(outcome=="all","All-cause mortality","Heart disease mortality")
  if(is.null(groups))groups<-levels(ds[[exposure]])
  ft<-tryCatch(fit_cox(as.formula(paste(yy,"~",exposure,"+",cov)),ds),error=function(e){say("FAIL ",name,": ",conditionMessage(e));NULL})
  if(is.null(ft))return(NULL)
  z<-extract_groups(ft,exposure,groups,outlab,name,nrow(ds),sum(ds[[ifelse(outcome=="all","all_cause_death","heart_death")]]));sens_rows[[length(sens_rows)+1]]<<-z
}
# Underweight retained as distinct groups (all-cause only).
D8<-D%>%filter(cc_m2==1);run_sens("Underweight retained separately",D8,"joint8",COV2,levels(D8$joint8),"all")
# Legacy binary obesity contrast after excluding underweight.
D6$pheno_noUW<-factor(D6$pheno_noUW,levels=c("D0O0","D1O0","D0O1","D1O1"));run_sens("Legacy four groups, underweight excluded",D6%>%filter(cc_m2==1),"pheno_noUW",COV2,c("D0O0","D1O0","D0O1","D1O1"),"all")
# Continuous log drinking days and weekly drink quantity alternatives.
run_sens("Continuous log drinking days",M2,"joint6_noUW",gsub("alcohol_freq","alcohol_logdays",COV2,fixed=TRUE),G6,"all")
Mq<-M2%>%filter(!is.na(alcohol_drinks_week))%>%mutate(log_drinks_week=log1p(alcohol_drinks_week));run_sens("Weekly drinks instead of frequency",Mq,"joint6_noUW",gsub("alcohol_freq","log_drinks_week",COV2,fixed=TRUE),G6,"all")
run_sens("Exclude zero-month MEC follow-up",M2%>%filter(followup_zero==0),"joint6_noUW",COV2,G6,"all")
# 24-month landmark.
Lag<-M2%>%filter(PERMTH_EXM>24|all_cause_death==0)%>%mutate(time_lag=pmax(PERMTH_EXM-24,0.5)/12,surv_all=Surv(time_lag,all_cause_death));run_sens("Exclude first 24 months",Lag,"joint6_noUW",COV2,G6,"all")
# Alternative vitamin D cutoffs.
for(cut in c(25,75)){
  ds<-M2%>%mutate(joint_alt=factor(paste0("D",as.integer(LBXVIDMS<cut),"_",bmi4),levels=paste0(rep(c("D0","D1"),each=3),"_",rep(c("Normal weight","Overweight","Obesity"),2))))
  run_sens(paste0("25(OH)D cutoff ",cut," nmol/L"),ds,"joint_alt",COV2,levels(ds$joint_alt),"all")
}
# Restrict to 2007-2016 (same ALQ120Q/U questionnaire) and leave-one-cycle-out.
run_sens("2007-2016 only (ALQ120Q/U)",M2%>%filter(cycle_start<2017),"joint6_noUW",COV2,G6,"all")
for(cy in sort(unique(M2$cycle_start)))run_sens(paste0("Leave out cycle ",cy),M2%>%filter(cycle_start!=cy),"joint6_noUW",COV2,G6,"all")
TS<-bind_rows(sens_rows);write_csv(TS,file.path(OUT_DIR,"r2_table7_sensitivity.csv"))

## Secondary nonmortality outcomes, updated for corrected alcohol variable.
# CKD model uses Model 2 behavioral covariates (eGFR is part of outcome and not a predictor).
ckd_fit<-svyglm(as.formula(paste("ckd ~ joint6_noUW +",COV2)),design=make_des(M2),family=quasibinomial())
CKD<-bind_rows(lapply(G6[-1],function(g){term<-paste0("joint6_noUW",g);b<-coef(ckd_fit)[term];s<-sqrt(vcov(ckd_fit)[term,term]);data.frame(outcome="CKD",group=g,OR=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),p_value=2*pnorm(-abs(b/s)))}))
write_csv(CKD,file.path(OUT_DIR,"r2_table8_ckd_secondary.csv"))

writeLines(LOG,file.path(OUT_DIR,"r2_analysis_log.txt"))
say("Revision 2 analysis complete. Outputs in ",OUT_DIR)
