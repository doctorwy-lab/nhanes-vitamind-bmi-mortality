###############################################################################
# Revision 2 MICE: corrected past-year alcohol frequency and PERMTH_EXM.
# Primary Model 2; further-adjusted Model 3 and Fine-Gray are secondary.
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(mice);library(survival)})
options(survey.lonely.psu="adjust")
ARGS<-commandArgs(trailingOnly=TRUE);M_IMP<-if(length(ARGS)>=1)as.integer(ARGS[1])else 20L;MAXIT<-if(length(ARGS)>=2)as.integer(ARGS[2])else 10L;SEED<-20261226L
OUT_DIR<-file.path(getwd(),"output","revision2")
D<-readRDS(file.path(OUT_DIR,"revision2_analysis_df.rds"))%>%filter(BMXBMI>=18.5)
D$low_hdl<-factor(D$low_hdl,levels=0:1);D$alcohol_freq<-ordered(D$alcohol_freq,levels=c("None","<1 day/week","1-3 days/week",">=4 days/week"))
D$time_yr<-D$time_yr_model
sf<-survfit(Surv(D$time_yr,D$all_cause_death)~1);D$cumhaz_all<-approx(sf$time,sf$cumhaz,xout=D$time_yr,rule=2)$y
D$log_wt<-log(D$WTMEC6YR);D$status_fg<-D$status
IMPUTE<-c("edu","INDFMPIR","alcohol_freq","low_hdl")
PRED<-unique(c(IMPUTE,"RIDAGEYR","sex","race","cycle","smoke","pa_any","season","htn","dm","cvd","egfr","LBXVIDMS","BMXBMI","all_cause_death","heart_death","cumhaz_all","time_yr","log_wt","SDMVPSU"))
stopifnot(all(!is.na(D[,setdiff(PRED,IMPUTE)])))
pm<-matrix(0L,length(PRED),length(PRED),dimnames=list(PRED,PRED));for(v in IMPUTE)pm[v,setdiff(PRED,v)]<-1L
meth<-setNames(rep("",length(PRED)),PRED);meth[c("edu","INDFMPIR")]<-"pmm";meth["alcohol_freq"]<-"polr";meth["low_hdl"]<-"logreg"
cat("Running MICE m=",M_IMP," maxit=",MAXIT," n=",nrow(D),"\n")
imp<-mice(D[,PRED],m=M_IMP,maxit=MAXIT,method=meth,predictorMatrix=pm,seed=SEED,printFlag=FALSE)
imp_list<-complete(imp,"all")
DIAG<-data.frame(variable=IMPUTE,n_missing=sapply(IMPUTE,function(v)sum(is.na(D[[v]]))),pct_missing=sapply(IMPUTE,function(v)100*mean(is.na(D[[v]]))),method=meth[IMPUTE])
write_csv(DIAG,file.path(OUT_DIR,"r2_table9_mi_diagnostics.csv"))

COV2<-"RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
COV3<-paste(COV2,"+ htn + dm + cvd + low_hdl + egfr")
G6<-levels(D$joint6_noUW);TERMS<-paste0("joint6_noUW",G6[-1]);Tmax<-max(D$time_yr)
prepare<-function(patch=NULL){d<-D;if(!is.null(patch))for(v in IMPUTE)d[[v]]<-patch[[v]];d%>%mutate(edu=factor(edu,levels=1:5),low_hdl=as.integer(as.character(low_hdl)),surv_all=Surv(time_yr,all_cause_death),surv_heart=Surv(time_yr,heart_death),fg_surv=Surv(ifelse(status_fg==2,Tmax,time_yr),as.integer(status_fg==1)))}
make_des<-function(d)svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=d)
fit<-function(f,d)svycoxph(f,design=make_des(d),control=coxph.control(iter.max=100))
FORMS<-list(all2=as.formula(paste("surv_all ~ joint6_noUW +",COV2)),heart2=as.formula(paste("surv_heart ~ joint6_noUW +",COV2)),fg2=as.formula(paste("fg_surv ~ joint6_noUW +",COV2)),all3=as.formula(paste("surv_all ~ joint6_noUW +",COV3)),heart3=as.formula(paste("surv_heart ~ joint6_noUW +",COV3)),fg3=as.formula(paste("fg_surv ~ joint6_noUW +",COV3)))
CC2<-prepare()%>%filter(cc_m2==1);CC3<-prepare()%>%filter(cc_m3==1)
fit_cc<-list();for(nm in names(FORMS))fit_cc[[nm]]<-fit(FORMS[[nm]],if(grepl("2$",nm))CC2 else CC3)
BETAS<-list();VS<-list()
for(k in seq_len(M_IMP)){dk<-prepare(imp_list[[k]]);for(nm in names(FORMS)){ft<-fit(FORMS[[nm]],dk);BETAS[[nm]][[k]]<-coef(ft);VS[[nm]][[k]]<-vcov(ft)};cat(" imputation",k,"done\n")}
pool<-function(bs,vs){m<-length(bs);q<-Reduce(`+`,bs)/m;u<-Reduce(`+`,vs)/m;b<-cov(do.call(rbind,bs));list(beta=q,V=u+(1+1/m)*b,U=u,B=b,m=m)}
POOL<-lapply(names(BETAS),function(nm)pool(BETAS[[nm]],VS[[nm]]));names(POOL)<-names(BETAS)
fmt<-function(b,s)sprintf("%.2f (%.2f, %.2f)",exp(b),exp(b-1.96*s),exp(b+1.96*s))
cc_rows<-function(ft,nm){cc<-if(grepl("2$",nm))CC2 else CC3;out<-switch(nm,all2="All-cause mortality",heart2="Heart disease mortality",fg2="Heart disease (Fine-Gray)",all3="All-cause mortality",heart3="Heart disease mortality",fg3="Heart disease (Fine-Gray)");bind_rows(lapply(TERMS,function(t){b<-coef(ft)[t];s<-sqrt(vcov(ft)[t,t]);data.frame(outcome=out,model=ifelse(grepl("2$",nm),"Model 2 (primary)","Model 3 (further adjusted)"),method="Complete case",n=nrow(cc),term=t,group=sub("joint6_noUW","",t),est=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),estimate=fmt(b,s),p_value=2*pnorm(-abs(b/s)))}))}
mi_rows<-function(p,nm){out<-switch(nm,all2="All-cause mortality",heart2="Heart disease mortality",fg2="Heart disease (Fine-Gray)",all3="All-cause mortality",heart3="Heart disease mortality",fg3="Heart disease (Fine-Gray)");bind_rows(lapply(TERMS,function(t){b<-p$beta[t];s<-sqrt(p$V[t,t]);data.frame(outcome=out,model=ifelse(grepl("2$",nm),"Model 2 (primary)","Model 3 (further adjusted)"),method=paste0("Multiple imputation (m=",M_IMP,")"),n=nrow(D),term=t,group=sub("joint6_noUW","",t),est=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),estimate=fmt(b,s),p_value=2*pnorm(-abs(b/s)))}))}
T12<-bind_rows(lapply(names(FORMS),function(nm)bind_rows(cc_rows(fit_cc[[nm]],nm),mi_rows(POOL[[nm]],nm))))
T12<-T12%>%group_by(outcome,model,term)%>%mutate(pct_change_HR=ifelse(method=="Complete case",NA_real_,100*(est/lag(est)-1)))%>%ungroup()
write_csv(T12,file.path(OUT_DIR,"r2_table10_mi_comparison.csv"))
FMI<-bind_rows(lapply(names(POOL),function(nm){p<-POOL[[nm]];data.frame(model=nm,term=TERMS,fmi=pmax(0,(1+1/p$m)*diag(p$B)[TERMS]/diag(p$V)[TERMS]))}))
write_csv(FMI,file.path(OUT_DIR,"r2_table11_mi_fmi.csv"))
saveRDS(list(imputation_diagnostics=DIAG,mi_comparison=T12,fmi=FMI),file.path(OUT_DIR,"r2_mice_results.rds"))
cat("PRIMARY M2 CC vs MI\n");print(T12%>%filter(model=="Model 2 (primary)")%>%select(outcome,method,group,estimate,pct_change_HR),row.names=FALSE)
cat("Max absolute percent change primary:",max(abs(T12$pct_change_HR[T12$model=="Model 2 (primary)"]),na.rm=TRUE),"\n")
