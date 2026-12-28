###############################################################################
# Revision 2 missingness diagnostics for PIR and harmonized alcohol frequency.
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust")
BASE<-getwd();OUT<-file.path(BASE,"output","revision2")
R<-readRDS(file.path(OUT,"revision2_analysis_df.rds"))
P<-read_csv(file.path(BASE,"output","proxy_merged.csv"),show_col_types=FALSE)
keep<-R%>%select(SEQN,alcohol_days_year,alcohol_freq,alcohol_freq_code,alcohol_current,ALQ121,time_yr_model,joint6_noUW,PERMTH_EXM)
d<-P%>%left_join(keep,by="SEQN")%>%mutate(m_pir=as.integer(is.na(INDFMPIR)),m_alc=as.integer(is.na(alcohol_freq_code)),
  cycle=factor(cycle_start),sex=factor(sex),race=factor(RIDRETH1,levels=1:5,labels=c("Mexican American","Other Hispanic","Non-Hispanic White","Non-Hispanic Black","Other Race / Multiracial")),
  edu=factor(ifelse(DMDEDUC2%in%1:5,DMDEDUC2,NA_real_)),smoke=factor(smoke,levels=c("Never","Former","Current")),season=factor(RIDEXMON,levels=1:2,labels=c("Nov-Apr","May-Oct")),
  poor_health=as.integer(HUQ010%in%c(4,5)),no_insurance=as.integer(HIQ011==2),no_routine_care=as.integer(HUQ020==2),no_visit_12m=as.integer(HUQ071==2),unreliable_diet=as.integer(DR1DRSTZ==2),
  time_yr=time_yr_model,DR1TKCAL_100=DR1TKCAL/100,DR1TFIBE_5=DR1TFIBE/5,DR1TALCO_10=DR1TALCO/10,crp_mgL_2=crp_mgL/2,LBXSGTSI_10=LBXSGTSI/10,BMXWAIST_5=BMXWAIST/5)
sf<-survfit(Surv(d$time_yr,d$all_cause_death)~1);d$cumhaz_all<-approx(sf$time,sf$cumhaz,xout=d$time_yr,rule=2)$y;d$cumhaz_all_10<-10*d$cumhaz_all
write_csv(d,file.path(OUT,"r2_proxy_merged.csv"))
cat("n=",nrow(d)," PIR missing=",sum(d$m_pir)," alcohol frequency missing=",sum(d$m_alc),"\n")
# Missingness by cycle.
cyc<-bind_rows(lapply(sort(unique(d$cycle_start)),function(cy){s<-filter(d,cycle_start==cy);bind_rows(lapply(c("m_pir","m_alc"),function(v){des<-svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=s);data.frame(variable=v,cycle_start=cy,n=nrow(s),n_missing=sum(s[[v]]),pct_unweighted=100*mean(s[[v]]),pct_weighted=100*coef(svymean(as.formula(paste0("~",v)),des))[1])}))}))
write_csv(cyc,file.path(OUT,"r2_table12_missing_by_cycle.csv"))
# Weighted SMD.
wms<-function(x,w){ok<-is.finite(as.numeric(x))&is.finite(w);x<-as.numeric(x)[ok];w<-w[ok];m<-weighted.mean(x,w);s<-sqrt(weighted.mean((x-m)^2,w));c(mean=m,sd=s,n=sum(ok))}
smd_one<-function(var,miss,w){a<-wms(d[[var]][miss==1],w[miss==1]);b<-wms(d[[var]][miss==0],w[miss==0]);den<-sqrt((a["sd"]^2+b["sd"]^2)/2);data.frame(variable=var,n_miss=a["n"],n_obs=b["n"],weighted_miss=a["mean"],weighted_obs=b["mean"],smd=ifelse(den>0,(a["mean"]-b["mean"])/den,NA_real_))}
PROX<-c("HUQ010","poor_health","no_insurance","no_routine_care","no_visit_12m","unreliable_diet","DR1TKCAL","DR1TFIBE","DR1TSFAT","DR1TVD","DR1TCALC","DR1TALCO","DR1TSODI","ALQ130","ALQ120Q","ALQ121","crp_mgL","LBXSATSI","LBXSASSI","LBXSGTSI","LBXGH","egfr","uacr","BMXWAIST","LBXVIDMS","BMXBMI","RIDAGEYR","INDFMPIR","alcohol_days_year")
SMD<-bind_rows(lapply(c("m_pir","m_alc"),function(m){x<-bind_rows(lapply(PROX,function(v)smd_one(v,d[[m]],d$WTMEC6YR)));x$missing_indicator<-m;x}))
write_csv(SMD,file.path(OUT,"r2_table13_proxy_smd.csv"))
# Missingness models and AUC.
w_auc<-function(y,p,w){o<-order(p);y<-y[o];p<-p[o];w<-w[o];cw<-cumsum(w);r<-cw-.5*w;r<-ave(r,p,FUN=mean);sum(w[y==1]*r[y==1])/(sum(w[y==1])*sum(w[y==0]))}
PROXY_COV<-c("poor_health","no_insurance","unreliable_diet","DR1TKCAL_100","DR1TFIBE_5","DR1TALCO_10","crp_mgL_2","LBXSGTSI_10","LBXGH","BMXWAIST_5")
LR<-list();AR<-list()
for(m in c("m_pir","m_alc"))for(spec in c("core","proxies","proxies_outcome")){
  rhs<-"RIDAGEYR + sex + race + cycle + edu + smoke + pa_any + season + htn + dm + cvd + egfr + BMXBMI + LBXVIDMS"
  if(spec!="core")rhs<-paste(rhs,"+",paste(PROXY_COV,collapse=" + "))
  if(spec=="proxies_outcome")rhs<-paste(rhs,"+ all_cause_death + cumhaz_all_10")
  f<-as.formula(paste(m,"~",rhs));mf<-model.frame(f,data=d,na.action=na.pass);keepcc<-complete.cases(mf);sub<-d[keepcc,];des<-svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=sub)
  ft<-svyglm(f,design=des,family=quasibinomial());ph<-as.numeric(predict(ft,type="response"));sm<-summary(ft)$coefficients
  AR[[length(AR)+1]]<-data.frame(missing_indicator=m,model=spec,n=nrow(sub),n_events=sum(sub[[m]]),weighted_auc=w_auc(sub[[m]],ph,sub$WTMEC6YR))
  for(tm in rownames(sm))if(tm!="(Intercept)")LR[[length(LR)+1]]<-data.frame(missing_indicator=m,model=spec,n=nrow(sub),term=tm,OR=exp(sm[tm,1]),ci_low=exp(sm[tm,1]-1.96*sm[tm,2]),ci_high=exp(sm[tm,1]+1.96*sm[tm,2]),p_value=sm[tm,4])
}
write_csv(bind_rows(LR),file.path(OUT,"r2_table14_missing_logit.csv"));write_csv(bind_rows(AR),file.path(OUT,"r2_table14_missing_auc.csv"))
print(bind_rows(AR),row.names=FALSE)
