###############################################################################
# Revision 3 (C): interaction tests and absolute-risk quantification.
#  - pure multiplicative interaction tests (interaction terms only), reported
#    separately from the joint test of the main effect plus interaction
#  - outcome rarity to justify using HRs as approximations to risk ratios
#  - standardized 5- and 10-year absolute risks (g-computation with survey-
#    weighted cause-specific Cox models), risk differences vs the reference,
#    and additive interaction on the absolute-risk and risk-ratio scales
###############################################################################
suppressPackageStartupMessages({library(survey);library(dplyr);library(readr);library(survival)})
options(survey.lonely.psu="adjust")
OUT <- file.path(getwd(),"output","revision2")
LOG <- character(0); say <- function(...){m<-paste0(...);cat(m,"\n",sep="");LOG<<-c(LOG,m)}
ARGS <- commandArgs(trailingOnly=TRUE); B <- if(length(ARGS)>=1) as.integer(ARGS[1]) else 200L
D <- readRDS(file.path(OUT,"revision2_analysis_df.rds")) %>%
  mutate(surv_all=Surv(time_yr_model,all_cause_death), surv_heart=Surv(time_yr_model,heart_death))
D6 <- D %>% filter(BMXBMI>=18.5)
M2 <- D6 %>% filter(cc_m2==1); M3 <- D6 %>% filter(cc_m3==1)
G6 <- levels(M2$joint6_noUW)
COV2 <- "RIDAGEYR + sex + race + cycle + edu + INDFMPIR + smoke + alcohol_freq + pa_any + season"
COV3 <- paste(COV2,"+ htn + dm + cvd + low_hdl + egfr")
make_des <- function(d) svydesign(id=~SDMVPSU,strata=~SDMVSTRA_6yr,weights=~WTMEC6YR,nest=TRUE,data=d)
wald <- function(fit,terms){
  terms <- intersect(terms,names(coef(fit)))
  b <- as.numeric(coef(fit)[terms]); V <- as.matrix(vcov(fit))[terms,terms]
  ch <- as.numeric(t(b)%*%solve(V)%*%b)
  list(terms=terms,df=length(terms),chisq=ch,p=pchisq(ch,df=length(terms),lower.tail=FALSE))
}

## ---------------------------------------------------------------------------
## 1. Pure multiplicative interaction tests
## ---------------------------------------------------------------------------
M2$bmi3 <- factor(M2$bmi3_noUW,levels=c("Normal weight","Overweight","Obesity")); M2$vitd_f <- factor(M2$vitd_def,levels=c(0,1))
M3$bmi3 <- factor(M3$bmi3_noUW,levels=c("Normal weight","Overweight","Obesity")); M3$vitd_f <- factor(M3$vitd_def,levels=c(0,1))
rows <- list()
for(oc in c("all","heart")) for(m in c(2,3)){
  dat <- if(m==2) M2 else M3; cov <- if(m==2) COV2 else COV3
  yy <- ifelse(oc=="all","surv_all","surv_heart"); outlab <- ifelse(oc=="all","All-cause mortality","Heart disease mortality")
  ft <- svycoxph(as.formula(paste(yy,"~ vitd_f * bmi3 +",cov)),design=make_des(dat),control=coxph.control(iter.max=100))
  it <- grep("vitd_f1:bmi3",names(coef(ft)),value=TRUE)
  a <- wald(ft,it); b <- wald(ft,c("vitd_f1",it))
  rows[[length(rows)+1]] <- data.frame(outcome=outlab,model=paste0("Model ",m),
    test="Interaction terms only (deficiency x BMI category)",terms=paste(a$terms,collapse="; "),df=a$df,chisq=a$chisq,p_value=a$p,stringsAsFactors=FALSE)
  rows[[length(rows)+1]] <- data.frame(outcome=outlab,model=paste0("Model ",m),
    test="Joint test of deficiency main effect plus interaction (not an interaction test)",terms=paste(b$terms,collapse="; "),df=b$df,chisq=b$chisq,p_value=b$p,stringsAsFactors=FALSE)
  ## 1-df test in the normal-weight versus obesity subset
  sub <- dat %>% filter(interaction_subset==1)
  fs <- svycoxph(as.formula(paste(yy,"~ vitd_def * obese_normalref +",cov)),design=make_des(sub),control=coxph.control(iter.max=100))
  c1 <- wald(fs,"vitd_def:obese_normalref")
  rows[[length(rows)+1]] <- data.frame(outcome=outlab,model=paste0("Model ",m),
    test="Interaction term only, normal weight versus obesity subset",terms=paste(c1$terms,collapse="; "),df=c1$df,chisq=c1$chisq,p_value=c1$p,stringsAsFactors=FALSE)
}
INT <- bind_rows(rows); write_csv(INT,file.path(OUT,"r3_table_interaction_tests.csv"))
say("Interaction tests:"); print(INT %>% select(outcome,model,test,df,chisq,p_value),row.names=FALSE)

## ---------------------------------------------------------------------------
## 2. Outcome rarity (justification for using HRs as risk-ratio approximations)
## ---------------------------------------------------------------------------
rar <- list()
for(g in c("Overall",G6)){
  k <- if(g=="Overall") rep(TRUE,nrow(M2)) else M2$joint6_noUW==g
  sf <- survfit(Surv(time_yr_model,all_cause_death)~1,data=M2[k,],weights=M2$WTMEC6YR[k])
  r5 <- 1-summary(sf,times=5,extend=TRUE)$surv; r10 <- 1-summary(sf,times=10,extend=TRUE)$surv
  sf2 <- survfit(Surv(time_yr_model,heart_death)~1,data=M2[k,],weights=M2$WTMEC6YR[k])
  h5 <- 1-summary(sf2,times=5,extend=TRUE)$surv; h10 <- 1-summary(sf2,times=10,extend=TRUE)$surv
  rar[[length(rar)+1]] <- data.frame(group=g,n=sum(k),all_cause_risk_5y=100*r5,all_cause_risk_10y=100*r10,
                                     heart_risk_5y=100*h5,heart_risk_10y=100*h10,stringsAsFactors=FALSE)
}
RAR <- bind_rows(rar); write_csv(RAR,file.path(OUT,"r3_table_outcome_rarity.csv"))
say("\nOutcome rarity (weighted cumulative risk, %):"); print(RAR,row.names=FALSE)

## ---------------------------------------------------------------------------
## 3. Standardized absolute risks (g-computation, cause-specific Cox models)
## ---------------------------------------------------------------------------
GRID <- seq(0,10,by=0.1); K5 <- which.min(abs(GRID-5)); K10 <- length(GRID)
bh_grid <- function(fit,grid){
  bh <- basehaz(fit,centered=FALSE); agg <- tapply(bh$hazard,bh$time,max)
  tt <- as.numeric(names(agg)); hh <- as.numeric(agg); idx <- findInterval(grid,tt)
  ifelse(idx==0,0,hh[pmax(idx,1)])
}
std_risks <- function(fit1,fit2,groups,ref,w){
  X <- model.matrix(fit1); ph <- grep("^joint6_noUW",colnames(X),value=TRUE)
  oth <- setdiff(colnames(X),ph); b1 <- coef(fit1); b2 <- coef(fit2)
  lp1c <- as.vector(X[,oth,drop=FALSE]%*%b1[oth]); lp2c <- as.vector(X[,oth,drop=FALSE]%*%b2[oth])
  H1 <- bh_grid(fit1,GRID); H2 <- bh_grid(fit2,GRID)
  out <- list()
  for(g in groups){
    dv <- if(g==ref) rep(0,length(ph)) else as.numeric(ph==paste0("joint6_noUW",g))
    e1 <- exp(lp1c+sum(b1[ph]*dv)); e2 <- exp(lp2c+sum(b2[ph]*dv))
    F1 <- numeric(nrow(X)); F2 <- numeric(nrow(X)); p1 <- 0; p2 <- 0; snap <- list()
    for(k in seq_along(GRID)){
      S <- exp(-(p1*e1+p2*e2)); F1 <- F1+S*(H1[k]-p1)*e1; F2 <- F2+S*(H2[k]-p2)*e2
      p1 <- H1[k]; p2 <- H2[k]
      if(k==K5) snap[["5"]] <- c(heart=sum(w*F1)/sum(w),other=sum(w*F2)/sum(w))
      if(k==K10) snap[["10"]] <- c(heart=sum(w*F1)/sum(w),other=sum(w*F2)/sum(w))
    }
    out[[g]] <- snap
  }
  out
}
fit_causes <- function(dat,w,cov,exposure="joint6_noUW"){
  f1 <- coxph(as.formula(paste("Surv(time_yr_model,status==1) ~",exposure,"+",cov)),data=dat,weights=w)
  f2 <- coxph(as.formula(paste("Surv(time_yr_model,status==2) ~",exposure,"+",cov)),data=dat,weights=w)
  list(f1=f1,f2=f2)
}
## Point estimates: full Model 2 sample (six phenotypes) and interaction subset (four phenotypes).
w0 <- M2$WTMEC6YR
fc <- fit_causes(M2,w0,COV2)
PT <- std_risks(fc$f1,fc$f2,G6,G6[1],w0)
SUB <- M2 %>% filter(interaction_subset==1) %>% mutate(joint6_noUW=droplevels(joint6_noUW))
GS <- levels(SUB$joint6_noUW); wS <- SUB$WTMEC6YR
fcs <- fit_causes(SUB,wS,COV2)
PTS <- std_risks(fcs$f1,fcs$f2,GS,GS[1],wS)

## PSU bootstrap
strata_u <- unique(M2$SDMVSTRA_6yr)
psu_map <- setNames(lapply(strata_u,function(s) unique(M2$SDMVPSU[M2$SDMVSTRA_6yr==s])),as.character(strata_u))
set.seed(20261228)
boot_full <- list(); boot_sub <- list(); nfail <- 0L
for(b in seq_len(B)){
  mult <- numeric(nrow(M2))
  for(s in as.character(strata_u)){
    pu <- psu_map[[s]]; pick <- sample(pu,length(pu),replace=TRUE); tb <- table(pick)
    idx <- which(M2$SDMVSTRA_6yr==as.numeric(s)); mv <- as.numeric(tb[as.character(M2$SDMVPSU[idx])]); mv[is.na(mv)] <- 0
    mult[idx] <- mv
  }
  ## bootstrap sample = PSUs resampled with replacement; zero-multiplicity
  ## PSUs are dropped and duplicated PSUs carry integer multiplicity weights
  keep <- mult > 0
  res <- tryCatch({
    Mb <- M2[keep,]; wb <- w0[keep]*mult[keep]
    fcb <- fit_causes(Mb,wb,COV2)
    if(any(is.na(coef(fcb$f1)))||any(is.na(coef(fcb$f2)))) stop("missing coefficients")
    pf <- std_risks(fcb$f1,fcb$f2,G6,G6[1],wb)
    ks <- keep & M2$interaction_subset==1
    sb <- M2[ks,] %>% mutate(joint6_noUW=droplevels(joint6_noUW)); wsb <- w0[ks]*mult[ks]
    fcb2 <- fit_causes(sb,wsb,COV2)
    if(any(is.na(coef(fcb2$f1)))||any(is.na(coef(fcb2$f2)))) stop("missing coefficients (subset)")
    ps <- std_risks(fcb2$f1,fcb2$f2,GS,GS[1],wsb)
    list(full=pf,sub=ps)
  },error=function(e){nfail<<-nfail+1L;say("  replicate failed: ",conditionMessage(e));NULL})
  if(is.null(res)) next
  boot_full[[length(boot_full)+1]] <- res$full; boot_sub[[length(boot_sub)+1]] <- res$sub
  if(b%%25==0) cat("  bootstrap replicate",b,"\n")
}
say("\nBootstrap replicates used: ",length(boot_full)," (failed: ",nfail,")")

## Assemble standardized risk table.
mk_rows <- function(pt,boots,groups,times=c("5","10")){
  rows <- list()
  for(g in groups) for(tt in times) for(ev in c("heart","other")){
    val <- 100*pt[[g]][[tt]][[ev]]
    bs <- vapply(boots,function(x) 100*x[[g]][[tt]][[ev]],numeric(1))
    rows[[length(rows)+1]] <- data.frame(group=g,years=as.numeric(tt),event=ifelse(ev=="heart","Heart disease death","Other-cause death"),
      risk_pct=val,ci_low=quantile(bs,.025,na.rm=TRUE),ci_high=quantile(bs,.975,na.rm=TRUE),stringsAsFactors=FALSE)
  }
  for(g in groups) for(tt in times){
    val <- 100*(pt[[g]][[tt]][["heart"]]+pt[[g]][[tt]][["other"]])
    bs <- vapply(boots,function(x) 100*(x[[g]][[tt]][["heart"]]+x[[g]][[tt]][["other"]]),numeric(1))
    rows[[length(rows)+1]] <- data.frame(group=g,years=as.numeric(tt),event="All-cause death",
      risk_pct=val,ci_low=quantile(bs,.025,na.rm=TRUE),ci_high=quantile(bs,.975,na.rm=TRUE),stringsAsFactors=FALSE)
  }
  bind_rows(rows)
}
SR <- mk_rows(PT,boot_full,G6) %>% arrange(event,years,group)
write_csv(SR,file.path(OUT,"r3_table_std_risks.csv"))
## Risk differences versus the reference group.
RD <- SR %>% filter(group!=G6[1]) %>%
  left_join(SR %>% filter(group==G6[1]) %>% select(event,years,ref_risk=risk_pct),by=c("event","years")) %>%
  mutate(rd_pp=risk_pct-ref_risk)
rd_boot <- list()
for(g in G6[-1]) for(tt in c("5","10")) for(ev in c("heart","other","all")){
  f <- function(x){ if(ev=="all") 100*(x[[g]][[tt]][["heart"]]+x[[g]][[tt]][["other"]]-x[[G6[1]]][[tt]][["heart"]]-x[[G6[1]]][[tt]][["other"]])
                    else 100*(x[[g]][[tt]][[ev]]-x[[G6[1]]][[tt]][[ev]]) }
  bs <- vapply(boot_full,f,numeric(1))
  rd_boot[[length(rd_boot)+1]] <- data.frame(group=g,years=as.numeric(tt),
    event=ifelse(ev=="all","All-cause death",ifelse(ev=="heart","Heart disease death","Other-cause death")),
    rd_low=quantile(bs,.025,na.rm=TRUE),rd_high=quantile(bs,.975,na.rm=TRUE),stringsAsFactors=FALSE)
}
RD <- RD %>% left_join(bind_rows(rd_boot),by=c("group","years","event")) %>%
  mutate(estimate=sprintf("%.2f (%.2f, %.2f)",rd_pp,rd_low,rd_high))
write_csv(RD,file.path(OUT,"r3_table_std_risk_differences.csv"))
say("\nStandardized risks (Model 2):"); print(SR %>% mutate(est=sprintf("%.2f (%.2f, %.2f)",risk_pct,ci_low,ci_high)) %>% select(event,years,group,est),row.names=FALSE)

## Additive interaction on the absolute-risk and risk-ratio scales.
ai_rows <- list()
for(tt in c("5","10")) for(ev in c("heart","other","all")){
  getv <- function(x,g){ if(ev=="all") x[[g]][[tt]][["heart"]]+x[[g]][[tt]][["other"]] else x[[g]][[tt]][[ev]] }
  r00 <- getv(PTS,GS[1]); r10 <- getv(PTS,GS[2]); r01 <- getv(PTS,GS[3]); r11 <- getv(PTS,GS[4])
  ai <- r11-r10-r01+r00; rr_reri <- r11/r00-r10/r00-r01/r00+1
  bs_ai <- vapply(boot_sub,function(x) getv(x,GS[4])-getv(x,GS[2])-getv(x,GS[3])+getv(x,GS[1]),numeric(1))
  bs_rr <- vapply(boot_sub,function(x){ a<-getv(x,GS[4]); b<-getv(x,GS[2]); c<-getv(x,GS[3]); d<-getv(x,GS[1]); a/d-b/d-c/d+1 },numeric(1))
  ai_rows[[length(ai_rows)+1]] <- data.frame(years=as.numeric(tt),
    event=ifelse(ev=="all","All-cause death",ifelse(ev=="heart","Heart disease death","Other-cause death")),
    R00=100*r00,R10=100*r10,R01=100*r01,R11=100*r11,
    absolute_interaction_pp=100*ai,ai_low=100*quantile(bs_ai,.025,na.rm=TRUE),ai_high=100*quantile(bs_ai,.975,na.rm=TRUE),
    risk_ratio_RERI=rr_reri,rr_reri_low=quantile(bs_rr,.025,na.rm=TRUE),rr_reri_high=quantile(bs_rr,.975,na.rm=TRUE),
    stringsAsFactors=FALSE)
}
AI <- bind_rows(ai_rows); write_csv(AI,file.path(OUT,"r3_table_risk_scale_interaction.csv"))
say("\nAdditive interaction on absolute and risk-ratio scales (normal weight vs obesity subset):")
print(AI %>% mutate(across(where(is.numeric),~round(.,3))),row.names=FALSE)

writeLines(LOG,file.path(OUT,"r3_interaction_log.txt"))
cat("\nRevision 3 interaction module complete.\n")
