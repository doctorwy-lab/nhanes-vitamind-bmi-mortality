###############################################################################
# Revision 3 (D/F): multiple-imputation pooling of the censoring-weighted
# Fine-Gray model and verification of Rubin's variance components / fraction of
# missing information (FMI) for exposure terms and for the imputed covariates
# themselves.
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust"); options(warn=1)
OUT <- file.path(getwd(),"output","revision2")
LOG <- character(0); say <- function(...){m<-paste0(...);cat(m,"\n",sep="");LOG<<-c(LOG,m)}
M_IMP <- 20L
d <- read_csv(file.path(OUT,"r2_proxy_merged.csv"),show_col_types=FALSE) %>% filter(BMXBMI>=18.5) %>% mutate(
  m_pir=as.integer(is.na(INDFMPIR)), m_alc=as.integer(is.na(alcohol_freq_code)),
  cycle=factor(cycle_start),
  race=factor(RIDRETH1,levels=1:5,labels=c("Mexican American","Other Hispanic","Non-Hispanic White","Non-Hispanic Black","Other Race / Multiracial")),
  sex=factor(sex), edu=factor(ifelse(DMDEDUC2%in%1:5,DMDEDUC2,NA_real_),levels=1:5),
  alcohol_freq=ordered(alcohol_freq,levels=c("None","<1 day/week","1-3 days/week",">=4 days/week")),
  low_hdl=factor(low_hdl,levels=0:1), smoke=factor(smoke,levels=c("Never","Former","Current")),
  season=factor(RIDEXMON,levels=1:2,labels=c("Nov-Apr","May-Oct")),
  heart_death=as.integer(!is.na(UCOD_LEADING)&UCOD_LEADING==1),
  time_yr=time_yr_model,
  status_fg=ifelse(heart_death==1,1L,ifelse(all_cause_death==1,2L,0L)),
  joint6_noUW=factor(joint6_noUW,levels=c("D0_Normal weight","D1_Normal weight","D0_Overweight","D1_Overweight","D0_Obesity","D1_Obesity")))
IMPUTE <- c("edu","INDFMPIR","alcohol_freq","low_hdl")
EXTRA <- c("DR1TKCAL_100","DR1TFIBE_5","DR1TALCO_10","BMXWAIST_5","LBXSGTSI_10","LBXGH_sc","egfr")
COV2 <- "RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
G6 <- levels(d$joint6_noUW); TERMS <- paste0("joint6_noUW",G6[-1])
imp_list <- readRDS(file.path(OUT,"r2_extended_imp_list.rds"))
say("Loaded ",length(imp_list)," cached extended imputations; n=",nrow(d))

prep <- function(patch){
  x <- d
  for(v in c(IMPUTE,EXTRA)) x[[v]] <- patch[[v]]
  x %>% mutate(edu=factor(edu,levels=1:5), low_hdl=as.integer(as.character(low_hdl)),
    surv_all=Surv(time_yr,all_cause_death), surv_heart=Surv(time_yr,heart_death),
    statusf=factor(status_fg,levels=0:2,labels=c("censored","heart","other")))
}
make_des <- function(x) svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=x)
build_fg <- function(dat){
  keep <- c("SEQN","WTMEC6YR","SDMVPSU","SDMVSTRA_6yr","joint6_noUW","cycle","time_yr","statusf",
            "RIDAGEYR","sex","race","edu","INDFMPIR","smoke","alcohol_freq","pa_any","season")
  dat <- dat[,intersect(keep,names(dat))]
  parts <- lapply(split(dat,dat$cycle),function(dc){
    if(length(unique(dc$statusf))<3) return(NULL)
    tryCatch(finegray(Surv(time_yr,statusf)~.,data=dc,etype="heart"),error=function(e) NULL)
  })
  fg <- bind_rows(Filter(Negate(is.null),parts)); fg$w_comb <- fg$fgwt*fg$WTMEC6YR; fg
}
pool <- function(bs,vs){
  m <- length(bs); q <- Reduce(`+`,bs)/m; u <- Reduce(`+`,vs)/m; b <- cov(do.call(rbind,bs))
  list(beta=q,V=u+(1+1/m)*b,U=u,B=b,m=m)
}
## Rubin diagnostics for every coefficient of a pooled fit.
rubin_diag <- function(p,terms,model){
  m <- p$m
  bind_rows(lapply(terms,function(t){
    if(!t %in% names(p$beta)) return(NULL)
    U <- p$U[t,t]; B <- p$B[t,t]; Tt <- p$V[t,t]
    lambda <- (1+1/m)*B/Tt                      # proportion of variance due to missingness
    riv <- (1+1/m)*B/U                          # relative increase in variance
    nu <- if(lambda>0) (m-1)/lambda^2 else Inf  # Rubin df
    fmi <- if(is.finite(nu)) (lambda+2/(nu+3))/(1+lambda) else lambda
    data.frame(model=model,term=t,estimate=exp(p$beta[t]),se=sqrt(Tt),
               within_var=U,between_var=B,total_var=Tt,lambda=lambda,riv=riv,df=nu,fmi=fmi,stringsAsFactors=FALSE)
  }))
}

B <- list(all=list(),heart=list(),fg=list()); V <- list(all=list(),heart=list(),fg=list())
for(k in seq_len(M_IMP)){
  x <- prep(imp_list[[k]])
  fa <- svycoxph(as.formula(paste("surv_all ~ joint6_noUW +",COV2)),design=make_des(x),control=coxph.control(iter.max=100))
  fh <- svycoxph(as.formula(paste("surv_heart ~ joint6_noUW +",COV2)),design=make_des(x),control=coxph.control(iter.max=100))
  fgdat <- build_fg(x)
  desfg <- svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~w_comb,nest=TRUE,data=fgdat)
  ff <- svycoxph(as.formula(paste("Surv(fgstart,fgstop,fgstatus) ~ joint6_noUW +",COV2)),design=desfg,control=coxph.control(iter.max=100))
  B$all[[k]] <- coef(fa); V$all[[k]] <- vcov(fa)
  B$heart[[k]] <- coef(fh); V$heart[[k]] <- vcov(fh)
  B$fg[[k]] <- coef(ff); V$fg[[k]] <- vcov(ff)
  cat(" imputation",k,"done\n")
}
P <- lapply(names(B),function(nm) pool(B[[nm]],V[[nm]])); names(P) <- names(B)

## Pooled estimates for the exposure terms.
est_rows <- list()
for(nm in names(P)){
  out <- switch(nm,all="All-cause mortality",heart="Heart disease mortality",fg="Heart disease death (Fine-Gray, censoring-weighted)")
  for(t in TERMS){
    b <- P[[nm]]$beta[t]; s <- sqrt(P[[nm]]$V[t,t])
    est_rows[[length(est_rows)+1]] <- data.frame(outcome=out,term=t,group=sub("joint6_noUW","",t),
      est=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),
      estimate=sprintf("%.2f (%.2f, %.2f)",exp(b),exp(b-1.96*s),exp(b+1.96*s)),p_value=2*pnorm(-abs(b/s)),stringsAsFactors=FALSE)
  }
}
EST <- bind_rows(est_rows); write_csv(EST,file.path(OUT,"r3_table_mi_pooled.csv"))
say("\nPooled estimates (extended imputation, m=20):"); print(EST,row.names=FALSE)

## Rubin variance components / FMI for exposure terms and imputed covariates.
allterms <- unique(c(TERMS,names(P$all$beta)))
DIAG <- bind_rows(rubin_diag(P$all,allterms,"All-cause mortality (Model 2)"),
                  rubin_diag(P$heart,unique(c(TERMS,names(P$heart$beta))),"Heart disease mortality (Model 2)"),
                  rubin_diag(P$fg,TERMS,"Heart disease death (Fine-Gray, censoring-weighted)"))
write_csv(DIAG,file.path(OUT,"r3_table_fmi_check.csv"))
say("\nFMI check - exposure terms (all-cause):"); print(DIAG %>% filter(model=="All-cause mortality (Model 2)", term %in% TERMS) %>% select(term,lambda,riv,fmi),row.names=FALSE)
say("\nFMI check - imputed covariate terms (all-cause):")
print(DIAG %>% filter(model=="All-cause mortality (Model 2)", grepl("INDFMPIR|alcohol_freq|edu",term)) %>% select(term,lambda,riv,fmi),row.names=FALSE)

writeLines(LOG,file.path(OUT,"r3_mi_log.txt"))
cat("\nRevision 3 MI/FMI module complete.\n")
