###############################################################################
# Revision 2 extended MICE, missingness indicators, and MNAR sensitivity.
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(mice);library(survival)})
options(survey.lonely.psu="adjust");options(warn=1)
ARGS<-commandArgs(trailingOnly=TRUE);M_IMP<-if(length(ARGS)>=1)as.integer(ARGS[1])else 20L;MAXIT<-if(length(ARGS)>=2)as.integer(ARGS[2])else 10L;SEED<-20261227L
OUT<-file.path(getwd(),"output","revision2")
d<-read_csv(file.path(OUT,"r2_proxy_merged.csv"),show_col_types=FALSE)%>%filter(BMXBMI>=18.5)%>%mutate(
 m_pir=as.integer(is.na(INDFMPIR)),m_alc=as.integer(is.na(alcohol_freq_code)),cycle=factor(cycle_start),race=factor(RIDRETH1,levels=1:5,labels=c("Mexican American","Other Hispanic","Non-Hispanic White","Non-Hispanic Black","Other Race / Multiracial")),sex=factor(sex),edu=factor(ifelse(DMDEDUC2%in%1:5,DMDEDUC2,NA_real_),levels=1:5),
 alcohol_freq=ordered(alcohol_freq,levels=c("None","<1 day/week","1-3 days/week",">=4 days/week")),low_hdl=factor(low_hdl,levels=0:1),smoke=factor(smoke,levels=c("Never","Former","Current")),season=factor(RIDEXMON,levels=1:2,labels=c("Nov-Apr","May-Oct")),
 heart_death=as.integer(!is.na(UCOD_LEADING)&UCOD_LEADING==1),poor_health=as.integer(HUQ010%in%c(4,5)),no_insurance=as.integer(!is.na(HIQ011)&HIQ011==2),unreliable_diet=as.integer(DR1DRSTZ==2),DR1TKCAL_100=DR1TKCAL/100,DR1TFIBE_5=DR1TFIBE/5,DR1TALCO_10=DR1TALCO/10,BMXWAIST_5=BMXWAIST/5,LBXSGTSI_10=LBXSGTSI/10,LBXGH_sc=LBXGH,time_yr=time_yr_model,
 joint6_noUW=factor(joint6_noUW,levels=c("D0_Normal weight","D1_Normal weight","D0_Overweight","D1_Overweight","D0_Obesity","D1_Obesity")))
sf<-survfit(Surv(d$time_yr,d$all_cause_death)~1);d$cumhaz_all<-approx(sf$time,sf$cumhaz,xout=d$time_yr,rule=2)$y;d$log_wt<-log(d$WTMEC6YR);d$status_fg<-ifelse(d$heart_death==1,1L,ifelse(d$all_cause_death==1,2L,0L));Tmax<-max(d$time_yr)
IMPUTE<-c("edu","INDFMPIR","alcohol_freq","low_hdl");EXTRA<-c("DR1TKCAL_100","DR1TFIBE_5","DR1TALCO_10","BMXWAIST_5","LBXSGTSI_10","LBXGH_sc","egfr");PROXY<-c("poor_health","no_insurance","unreliable_diet")
PRED<-unique(c(IMPUTE,EXTRA,PROXY,"RIDAGEYR","sex","race","cycle","smoke","pa_any","season","htn","dm","cvd","LBXVIDMS","BMXBMI","all_cause_death","heart_death","cumhaz_all","time_yr","log_wt","SDMVPSU"))
stopifnot(all(!is.na(d[,setdiff(PRED,c(IMPUTE,EXTRA))])))
pm<-matrix(0L,length(PRED),length(PRED),dimnames=list(PRED,PRED));for(v in c(IMPUTE,EXTRA))pm[v,setdiff(PRED,v)]<-1L;pm[PROXY,]<-0L
meth<-setNames(rep("",length(PRED)),PRED);meth[c("edu","INDFMPIR")]<-"pmm";meth["alcohol_freq"]<-"polr";meth["low_hdl"]<-"logreg";meth[EXTRA]<-"pmm"
cat("Extended MICE n=",nrow(d)," m=",M_IMP,"\n");CACHE<-file.path(OUT,"r2_extended_imp_list.rds")
if(file.exists(CACHE)){imp_list<-readRDS(CACHE);cat("loaded cached imputations\n")}else{imp<-mice(d[,PRED],m=M_IMP,maxit=MAXIT,method=meth,predictorMatrix=pm,seed=SEED,printFlag=FALSE);imp_list<-complete(imp,"all");saveRDS(imp_list,CACHE)}
COV2<-"RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
F_ALL<-as.formula(paste("surv_all ~ joint6_noUW +",COV2));F_HEART<-as.formula(paste("surv_heart ~ joint6_noUW +",COV2));F_FG<-as.formula(paste("fg_surv ~ joint6_noUW +",COV2));F_ALL_M<-as.formula(paste("surv_all ~ joint6_noUW +",COV2,"+ m_pir + m_alc"));F_HEART_M<-as.formula(paste("surv_heart ~ joint6_noUW +",COV2,"+ m_pir + m_alc"))
prepare<-function(patch=NULL,delta_pir=0,alc_level=NULL){x<-d;if(!is.null(patch))for(v in c(IMPUTE,EXTRA))x[[v]]<-patch[[v]];if(delta_pir!=0)x$INDFMPIR[x$m_pir==1]<-x$INDFMPIR[x$m_pir==1]+delta_pir;if(!is.null(alc_level))x$alcohol_freq[x$m_alc==1]<-alc_level;x%>%mutate(edu=factor(edu,levels=1:5),low_hdl=as.integer(as.character(low_hdl)),surv_all=Surv(time_yr,all_cause_death),surv_heart=Surv(time_yr,heart_death),fg_surv=Surv(ifelse(status_fg==2,Tmax,time_yr),as.integer(status_fg==1)))}
make_des<-function(x)svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=x);fit<-function(f,x)svycoxph(f,design=make_des(x),control=coxph.control(iter.max=100))
pool<-function(bs,vs){m<-length(bs);q<-Reduce(`+`,bs)/m;u<-Reduce(`+`,vs)/m;b<-cov(do.call(rbind,bs));list(beta=q,V=u+(1+1/m)*b,U=u,B=b,m=m)}
G6<-levels(d$joint6_noUW);TERMS<-paste0("joint6_noUW",G6[-1])
extract<-function(p,terms=TERMS){bind_rows(lapply(terms,function(t){z<-tryCatch(c(unname(p$beta[t]),sqrt(unname(p$V[t,t]))),error=function(e)c(NA_real_,NA_real_));b<-z[1];s<-z[2];if(is.na(b)||is.na(s))return(NULL);data.frame(term=t,group=sub("joint6_noUW","",t),est=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),estimate=sprintf("%.2f (%.2f, %.2f)",exp(b),exp(b-1.96*s),exp(b+1.96*s)),p_value=2*pnorm(-abs(b/s)))}))}
FORMS<-list(all=F_ALL,heart=F_HEART,fg=F_FG);B<-list();V<-list();BM<-list();VM<-list()
for(k in seq_len(M_IMP)){x<-prepare(imp_list[[k]]);for(nm in names(FORMS)){ft<-fit(FORMS[[nm]],x);B[[nm]][[k]]<-coef(ft);V[[nm]][[k]]<-vcov(ft)};for(nm in c("all","heart")){ft<-fit(if(nm=="all")F_ALL_M else F_HEART_M,x);BM[[nm]][[k]]<-coef(ft);VM[[nm]][[k]]<-vcov(ft)};cat(" extended imputation",k,"done\n")}
P<-lapply(names(B),function(nm)pool(B[[nm]],V[[nm]]));names(P)<-names(B);PM<-lapply(names(BM),function(nm)pool(BM[[nm]],VM[[nm]]));names(PM)<-names(BM)
# Extended vs base MI.
base<-read_csv(file.path(OUT,"r2_table10_mi_comparison.csv"),show_col_types=FALSE)%>%filter(model=="Model 2 (primary)")
rows15<-list();for(nm in names(P)){out<-switch(nm,all="All-cause mortality",heart="Heart disease mortality",fg="Heart disease (Fine-Gray)");z<-extract(P[[nm]]);for(g in z$group){bb<-base%>%filter(outcome==out,group==g,method=="Multiple imputation (m=20)");cc<-base%>%filter(outcome==out,group==g,method=="Complete case");zz<-z%>%filter(group==g);rows15[[length(rows15)+1]]<-data.frame(outcome=out,group=g,complete_case=cc$estimate[1],base_mi=bb$estimate[1],extended_mi=zz$estimate[1],ext_vs_base_pct=100*(zz$est/bb$est-1),ext_p=zz$p_value[1])}}
T15<-bind_rows(rows15);write_csv(T15,file.path(OUT,"r2_table15_extended_mi_comparison.csv"))
T16<-bind_rows(lapply(c("all","heart"),function(nm){z<-extract(PM[[nm]],c("m_pir","m_alc"));z$outcome<-ifelse(nm=="all","All-cause mortality","Heart disease mortality");z}));write_csv(T16,file.path(OUT,"r2_table16_missing_indicator_outcome.csv"))
# Tipping-point scan on heart disease mortality, D1 normal weight vs D0 normal weight.
TP<-list();for(typ in c("Both missing indicators","Alcohol missing only","PIR missing only"))for(g in c(0,0.4,0.8,1.0)){gp<-ifelse(typ=="Alcohol missing only",0,g);ga<-ifelse(typ=="PIR missing only",0,g);ff<-as.formula(paste("surv_heart ~ joint6_noUW +",COV2,"+ offset(",gp,"*m_pir +",ga,"*m_alc)"));bs<-vs<-vector("list",M_IMP);for(k in seq_len(M_IMP)){ft<-fit(ff,prepare(imp_list[[k]]));bs[[k]]<-coef(ft);vs[[k]]<-vcov(ft)};z<-extract(pool(bs,vs),"joint6_noUWD1_Normal weight");TP[[length(TP)+1]]<-data.frame(offset_type=typ,gamma_logHR=g,risk_multiplier=exp(g),outcome="Heart disease mortality",group="D1_Normal weight",est=z$est,ci_low=z$ci_low,ci_high=z$ci_high,estimate=z$estimate,p_value=z$p_value);cat(" tipping",typ,g,"done\n")}
T17<-bind_rows(TP);write_csv(T17,file.path(OUT,"r2_table17_mnar_tipping_point.csv"))
# Extreme covariate delta scenarios.
SC<-list(list("MAR reference",0,NULL),list("PIR -0.5 among missing",-0.5,NULL),list("PIR -1.0 among missing",-1,NULL),list("Alcohol missing set to none",0,"None"),list("Alcohol missing set to >=4 days/week",0,">=4 days/week"))
DD<-list();for(sc in SC){bs<-vs<-vector("list",M_IMP);for(k in seq_len(M_IMP)){ft<-fit(F_HEART,prepare(imp_list[[k]],delta_pir=sc[[2]],alc_level=sc[[3]]));bs[[k]]<-coef(ft);vs[[k]]<-vcov(ft)};z<-extract(pool(bs,vs));z$scenario<-sc[[1]];DD[[length(DD)+1]]<-z}
T18<-bind_rows(DD);write_csv(T18,file.path(OUT,"r2_table18_delta_covariate.csv"))
cat("Extended MICE and MNAR complete\n");print(T15,row.names=FALSE);print(T16,row.names=FALSE)
