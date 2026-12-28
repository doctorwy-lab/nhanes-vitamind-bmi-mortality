suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust")
OUT_DIR<-file.path(getwd(),"output","revision2")
D<-readRDS(file.path(OUT_DIR,"revision2_analysis_df.rds"))%>%filter(BMXBMI>=18.5,cc_m2==1)%>%mutate(surv_all=Surv(time_yr_model,all_cause_death))
G6<-levels(D$joint6_noUW)
COV2<-"RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
rows<-list()
for(cy in c(2007,2009,2011,2013,2015,2017,"2007-2016 only")){
  ds<-if(cy=="2007-2016 only")filter(D,cycle_start<2017)else filter(D,cycle_start!=cy)
  ds<-droplevels(ds)
  ft<-svycoxph(as.formula(paste("surv_all ~ joint6_noUW +",COV2)),design=svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=ds),control=coxph.control(iter.max=100))
  for(g in G6[-1]){term<-paste0("joint6_noUW",g);b<-coef(ft)[term];s<-sqrt(vcov(ft)[term,term]);rows[[length(rows)+1]]<-data.frame(analysis=ifelse(cy=="2007-2016 only",cy,paste0("Leave out cycle ",cy)),n=nrow(ds),events=sum(ds$all_cause_death),group=g,HR=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),estimate=sprintf("%.2f (%.2f, %.2f)",exp(b),exp(b-1.96*s),exp(b+1.96*s)),p_value=2*pnorm(-abs(b/s)))}
}
T<-bind_rows(rows);write_csv(T,file.path(OUT_DIR,"r2_table7b_cycle_sensitivity.csv"));print(T%>%filter(group%in%c("D1_Normal weight","D1_Obesity"))%>%select(analysis,group,estimate,p_value),row.names=FALSE)
