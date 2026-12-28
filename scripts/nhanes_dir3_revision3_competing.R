###############################################################################
# Revision 3 (D): competing-risk technical details.
#  - censoring distribution (administrative, cycle-dependent)
#  - Fine-Gray with censoring-based risk-set weights (survival::finegray,
#    estimated within survey cycle) combined with NHANES sampling weights
#  - comparison with the naive risk-set extension used in revision 2
#  - proportional hazards / proportional subdistribution hazards tests
#  - numbers at risk for the cumulative incidence figure
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust")
OUT <- file.path(getwd(),"output","revision2"); dir.create(OUT,showWarnings=FALSE,recursive=TRUE)
LOG <- character(0); say <- function(...){m<-paste0(...);cat(m,"\n",sep="");LOG<<-c(LOG,m)}
D <- readRDS(file.path(OUT,"revision2_analysis_df.rds"))
D <- D %>% mutate(surv_all=Surv(time_yr_model,all_cause_death),
                  surv_heart=Surv(time_yr_model,heart_death),
                  statusf=factor(status,levels=0:2,labels=c("censored","heart","other")))
D6 <- D %>% filter(BMXBMI>=18.5)
M2 <- D6 %>% filter(cc_m2==1); M3 <- D6 %>% filter(cc_m3==1)
G6 <- levels(M2$joint6_noUW)
COV2 <- "RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
COV3 <- paste(COV2,"+ htn + dm + cvd + low_hdl + egfr")
fmt  <- function(x,lo,hi,dig=2) sprintf(paste0("%.",dig,"f (%.",dig,"f, %.",dig,"f)"),x,lo,hi)
fmtp <- function(p) ifelse(is.na(p),"NA",ifelse(p<0.0001,"<0.0001",sprintf("%.4f",p)))
make_des <- function(d,w="WTMEC6YR") svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=as.formula(paste0("~",w)),nest=TRUE,data=d)
row_est <- function(fit,term,outcome,model,n,events,label=NULL){
  b<-as.numeric(coef(fit)[term]); s<-sqrt(as.matrix(vcov(fit))[term,term])
  data.frame(outcome=outcome,model=model,n=n,events=events,term=term,
             group=ifelse(is.null(label),term,label),est=exp(b),ci_low=exp(b-1.96*s),ci_high=exp(b+1.96*s),
             estimate=fmt(exp(b),exp(b-1.96*s),exp(b+1.96*s)),p_value=2*pnorm(-abs(b/s)),stringsAsFactors=FALSE)
}
extract_groups <- function(fit,var,lev,outcome,model,n,events)
  bind_rows(lapply(lev[-1],function(g) row_est(fit,paste0(var,g),outcome,model,n,events,g)))

## ---------------------------------------------------------------------------
## 1. Censoring distribution
## ---------------------------------------------------------------------------
cens_cycle <- M2 %>% group_by(cycle_start) %>% summarise(
  n=n(), heart_deaths=sum(status==1), other_deaths=sum(status==2),
  censored=sum(status==0), pct_censored=100*mean(status==0),
  median_followup_months=median(PERMTH_EXM), max_followup_years=max(time_yr_model),
  median_censor_time_years=median(time_yr_model[status==0]), .groups="drop")
write_csv(cens_cycle,file.path(OUT,"r3_table_censoring_by_cycle.csv"))
## Weighted Kaplan-Meier of the censoring distribution (reverse KM).
rc <- survfit(Surv(time_yr_model, as.integer(status==0)) ~ 1, data=M2, weights=M2$WTMEC6YR)
rc_at <- function(t) 1 - summary(rc,times=t,extend=TRUE)$surv
cens_overall <- data.frame(
  measure=c("n","censored","percent censored","median follow-up (months)","maximum follow-up (years)",
            "weighted proportion still uncensored at 5 years","weighted proportion still uncensored at 10 years",
            "censoring events before 12 months","censoring events before 24 months"),
  value=c(nrow(M2),sum(M2$status==0),round(100*mean(M2$status==0),2),median(M2$PERMTH_EXM),
          round(max(M2$time_yr_model),2),round(rc_at(5),4),round(rc_at(10),4),
          sum(M2$status==0 & M2$time_yr_model<1),sum(M2$status==0 & M2$time_yr_model<2)))
write_csv(cens_overall,file.path(OUT,"r3_table_censoring_overall.csv"))
say("Censoring: ",sum(M2$status==0)," censored of ",nrow(M2))

## ---------------------------------------------------------------------------
## 2. Fine-Gray with censoring-based weights (cycle-specific censoring distribution)
## ---------------------------------------------------------------------------
build_fg <- function(dat){
  keep <- c("SEQN","WTMEC6YR","SDMVPSU","SDMVSTRA_6yr","joint6_noUW","cycle","time_yr_model","statusf",
            "RIDAGEYR","sex","race","edu","INDFMPIR","smoke","alcohol_freq","pa_any","season",
            "htn","dm","cvd","low_hdl","egfr")
  dat <- dat[,intersect(keep,names(dat))]
  diag_rows <- list()
  parts <- lapply(split(dat,dat$cycle),function(dc){
    if(length(unique(dc$statusf))<3) return(NULL)
    out <- tryCatch(finegray(Surv(time_yr_model,statusf)~.,data=dc,etype="heart"),
                    error=function(e){say("  finegray failed for cycle ",unique(dc$cycle),": ",conditionMessage(e));NULL})
    if(!is.null(out))
      diag_rows[[length(diag_rows)+1]] <<- data.frame(cycle=as.character(unique(dc$cycle)),subjects=nrow(dc),
        expanded_rows=nrow(out),rows_weighted_below_1=sum(out$fgwt<1),
        min_weight=min(out$fgwt),median_weight=median(out$fgwt),stringsAsFactors=FALSE)
    out
  })
  parts <- Filter(Negate(is.null),parts)
  fg <- bind_rows(parts)
  fg$w_comb <- fg$fgwt*fg$WTMEC6YR
  attr(fg,"diag") <- bind_rows(diag_rows)
  fg
}
say("Building finegray risk sets ...")
FG2 <- build_fg(M2); FG3 <- build_fg(M3)
write_csv(attr(FG2,"diag"),file.path(OUT,"r3_table_fg_weights.csv"))
say("  expanded rows: M2=",nrow(FG2)," (from ",nrow(M2),"); M3=",nrow(FG3))
des_fg2 <- svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~w_comb,nest=TRUE,data=FG2)
des_fg3 <- svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~w_comb,nest=TRUE,data=FG3)
fit_fg2 <- svycoxph(as.formula(paste("Surv(fgstart,fgstop,fgstatus) ~ joint6_noUW +",COV2)),design=des_fg2,control=coxph.control(iter.max=100))
fit_fg3 <- svycoxph(as.formula(paste("Surv(fgstart,fgstop,fgstatus) ~ joint6_noUW +",COV3)),design=des_fg3,control=coxph.control(iter.max=100))
FGprop <- bind_rows(
  extract_groups(fit_fg2,"joint6_noUW",G6,"Heart disease death (Fine-Gray, censoring-weighted)","Model 2 (primary)",nrow(M2),sum(M2$heart_death)),
  extract_groups(fit_fg3,"joint6_noUW",G6,"Heart disease death (Fine-Gray, censoring-weighted)","Model 3 (further adjusted)",nrow(M3),sum(M3$heart_death)))
write_csv(FGprop,file.path(OUT,"r3_table_fg_proper.csv"))

## Naive risk-set extension (revision 2) for comparison.
Tmax <- max(M2$time_yr_model)
M2n <- M2 %>% mutate(fg_time=ifelse(status==2,Tmax,time_yr_model),fg_event=as.integer(status==1),fg_surv=Surv(fg_time,fg_event))
M3n <- M3 %>% mutate(fg_time=ifelse(status==2,Tmax,time_yr_model),fg_event=as.integer(status==1),fg_surv=Surv(fg_time,fg_event))
fg_naive2 <- svycoxph(as.formula(paste("fg_surv ~ joint6_noUW +",COV2)),design=make_des(M2n),control=coxph.control(iter.max=100))
FGnaive <- extract_groups(fg_naive2,"joint6_noUW",G6,"Heart disease death (Fine-Gray, naive extension)","Model 2 (primary)",nrow(M2),sum(M2$heart_death))
cmp <- FGprop %>% filter(model=="Model 2 (primary)") %>% select(group,proper=estimate,proper_est=est) %>%
  left_join(FGnaive %>% select(group,naive=estimate,naive_est=est),by="group") %>%
  mutate(pct_difference=100*(proper_est/naive_est-1))
write_csv(cmp,file.path(OUT,"r3_table_fg_comparison.csv"))
say("\nFine-Gray comparison (Model 2):");print(cmp,row.names=FALSE)

## ---------------------------------------------------------------------------
## 3. Proportional hazards / proportional subdistribution hazards tests
##    (a) Schoenfeld-residual tests with survey weights normalised to mean 1
##        (cox.zph is not scale invariant in the weights; the test is
##        approximate because it ignores clustering)
##    (b) design-based tests of time-varying exposure effects (survey-weighted
##        Cox models with an exposure x [time > 5 years] interaction)
## ---------------------------------------------------------------------------
ph_rows <- list()
add_ph <- function(fit,label){
  z <- tryCatch(cox.zph(fit,transform="km"),error=function(e){say("  cox.zph failed for ",label,": ",conditionMessage(e));NULL})
  if(is.null(z)) return(invisible(NULL))
  tb <- as.data.frame(z$table); tb$term <- rownames(z$table); tb$model <- label
  ph_rows[[length(ph_rows)+1]] <<- tb
}
w2 <- M2$WTMEC6YR/mean(M2$WTMEC6YR)
add_ph(coxph(as.formula(paste("Surv(time_yr_model,all_cause_death) ~ joint6_noUW +",COV2)),data=M2,weights=w2),"All-cause mortality (Cox, survey-weighted)")
add_ph(coxph(as.formula(paste("Surv(time_yr_model,heart_death) ~ joint6_noUW +",COV2)),data=M2,weights=w2),"Heart disease death (cause-specific Cox, survey-weighted)")
wfg <- FG2$w_comb/mean(FG2$w_comb)
add_ph(coxph(as.formula(paste("Surv(fgstart,fgstop,fgstatus) ~ joint6_noUW +",COV2)),data=FG2,weights=wfg),"Heart disease death (Fine-Gray, censoring-weighted)")
if(length(ph_rows)){
  PH <- bind_rows(ph_rows) %>% select(model,term,chisq,df,p) %>% rename(p_value=p)
  write_csv(PH,file.path(OUT,"r3_table_ph_tests.csv"))
  say("\nPH/PSD tests (global rows):");print(PH %>% filter(term=="GLOBAL"),row.names=FALSE)
  say("\nExposure terms:");print(PH %>% filter(grepl("joint6",term)),row.names=FALSE)
}

## Design-based time-varying effect tests (cut at 5 years).
## A time-only covariate is not identifiable from the baseline hazard, so only
## the exposure x [time > 5 years] interaction terms are added (explicit
## numeric interaction variables, one per non-reference phenotype).
tv_rows <- list()
tv_test <- function(dat,cov,label,eventvar=NULL,startvar=NULL){
  if(is.null(startvar)){
    sp <- survSplit(as.formula(paste0("Surv(time_yr_model,",eventvar,") ~ .")),data=dat,cut=5,episode="ep")
    sp$post <- as.integer(sp$ep==2); wname <- "WTMEC6YR"
  } else {
    ## split the Fine-Gray counting-process intervals at the cut point so that
    ## the post-period indicator is defined on the correct risk interval
    cross <- dat$fgstart < 5 & dat$fgstop > 5
    a <- dat[cross,]; b <- dat[cross,]
    a$fgstop <- 5; a$fgstatus <- 0L
    b$fgstart <- 5
    sp <- bind_rows(dat[!cross,],a,b)
    sp$post <- as.integer(sp$fgstart >= 5); wname <- "w_comb"
  }
  sp$post[is.na(sp$post)] <- 0L
  ints <- character(0)
  for(i in seq_along(G6[-1])){
    g <- G6[-1][i]; nm <- paste0("int",i)
    sp[[nm]] <- as.integer(sp$joint6_noUW==g)*sp$post; ints <- c(ints,nm)
  }
  des <- svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=as.formula(paste0("~",wname)),nest=TRUE,data=sp)
  if(is.null(startvar)) ff <- as.formula(paste0("Surv(tstart,time_yr_model,",eventvar,") ~ joint6_noUW + ",paste(ints,collapse=" + ")," + ",cov))
  else ff <- as.formula(paste0("Surv(fgstart,fgstop,fgstatus) ~ joint6_noUW + ",paste(ints,collapse=" + ")," + ",cov))
  ft <- tryCatch(svycoxph(ff,design=des,control=coxph.control(iter.max=100)),error=function(e){say("  tv test failed for ",label,": ",conditionMessage(e));NULL})
  if(is.null(ft)) return(invisible(NULL))
  terms <- intersect(ints,names(coef(ft)))
  b <- as.numeric(coef(ft)[terms]); V <- as.matrix(vcov(ft))[terms,terms]
  ch <- as.numeric(t(b)%*%solve(V)%*%b); p <- pchisq(ch,df=length(terms),lower.tail=FALSE)
  tv_rows[[length(tv_rows)+1]] <<- data.frame(model=label,terms=paste(terms,collapse="; "),df=length(terms),chisq=ch,p_value=p,stringsAsFactors=FALSE)
}
tv_test(M2,COV2,"All-cause mortality (survey-weighted Cox)",eventvar="all_cause_death")
tv_test(M2,COV2,"Heart disease death (survey-weighted cause-specific Cox)",eventvar="heart_death")
tv_test(FG2,COV2,"Heart disease death (Fine-Gray, censoring-weighted)",startvar="fgstart")
if(length(tv_rows)){ TV <- bind_rows(tv_rows); write_csv(TV,file.path(OUT,"r3_table_time_varying_tests.csv")); say("\nDesign-based time-varying effect tests:");print(TV %>% select(model,df,chisq,p_value),row.names=FALSE) }

## ---------------------------------------------------------------------------
## 4. Numbers at risk for the cumulative incidence figure
## ---------------------------------------------------------------------------
times <- c(0,2,4,6,8,10,12)
rs <- bind_rows(lapply(G6,function(g){
  k <- which(M2$joint6_noUW==g)
  bind_rows(lapply(times,function(t) data.frame(
    group=g,years=t,
    n_at_risk=sum(M2$time_yr_model[k]>=t),
    weighted_at_risk=sum(M2$WTMEC6YR[k][M2$time_yr_model[k]>=t]),
    cumulative_heart_deaths=sum(M2$time_yr_model[k]<=t & M2$status[k]==1),
    cumulative_other_deaths=sum(M2$time_yr_model[k]<=t & M2$status[k]==2))))
}))
write_csv(rs,file.path(OUT,"r3_table_risk_set.csv"))

## ---------------------------------------------------------------------------
## 5. Design information used for variance estimation
## ---------------------------------------------------------------------------
design_info <- data.frame(
  item=c("primary sample size","strata (6-year pseudo-strata)","primary sampling units",
         "lone PSU handling","variance method","Fine-Gray risk-set weights",
         "combined weight","censoring distribution","number of expanded rows (Model 2)"),
  value=c(nrow(M2),length(unique(M2$SDMVSTRA_6yr)),length(unique(paste(M2$SDMVSTRA_6yr,M2$SDMVPSU))),
          "options(survey.lonely.psu='adjust')","Taylor series linearization on the combined-weight design",
          "survival::finegray censoring weights estimated within survey cycle",
          "WTMEC6YR x fgwt","Kaplan-Meier of administrative censoring, cycle-specific",
          nrow(FG2)))
write_csv(design_info,file.path(OUT,"r3_design_info.csv"))

saveRDS(list(fg2=fit_fg2,fg3=fit_fg3,fg_naive2=fg_naive2),file.path(OUT,"r3_fg_fits.rds"))
writeLines(LOG,file.path(OUT,"r3_competing_log.txt"))
cat("\nRevision 3 competing-risk module complete.\n")
