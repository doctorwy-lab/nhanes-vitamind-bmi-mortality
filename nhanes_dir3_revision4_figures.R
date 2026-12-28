###############################################################################
# Revision 4 figure corrections
#  - Fig. 1 DAG: force an opaque white background (previous PNG had an alpha
#    channel and rendered with a black background in some Word/PDF viewers)
#    and strengthen arrow contrast; check all edge directions.
#  - Fig. S3: plot ordinary (0-1) weighted SMDs only, excluding the
#    questionnaire items that constitute drinking frequency itself (their
#    "standardized" differences are not on the same scale), so that the figure
#    matches the values reported in Table S6 / the main text.
###############################################################################
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(readr);library(grid)})
source(file.path(getwd(),"nhanes_dir3_ajcn_theme.R"))
OUT<-file.path(getwd(),"output","revision2");FIG<-file.path(OUT,"figures")

save4<-function(p,stem,h){
  ggsave(file.path(FIG,paste0(stem,".png")),p,width=7.2,height=h,dpi=600,device=ragg::agg_png,bg="white")
  ggsave(file.path(FIG,paste0(stem,".tiff")),p,width=7.2,height=h,dpi=600,device=ragg::agg_tiff,compression="lzw",bg="white")
  ggsave(file.path(FIG,paste0(stem,".pdf")),p,width=7.2,height=h,device=cairo_pdf,bg="white")
  ggsave(file.path(FIG,paste0(stem,".eps")),p,width=7.2,height=h,device=cairo_ps,bg="white")
  ggsave(file.path(getwd(),"output",paste0(stem,".png")),p,width=7.2,height=h,dpi=600,device=ragg::agg_png,bg="white")
  cat("saved",stem,"\n")
}

## ---------------------------------------------------------------------------
## Fig. 1: DAG with opaque white background and dark arrows
## ---------------------------------------------------------------------------
nodes<-data.frame(x=c(0.7,2.7,2.7,4.1,5.6),y=c(2,2.75,1.35,0.55,2),
                  label=c("C: demographic, socioeconomic,\nbehavioral and survey-cycle factors",
                          "25(OH)D status","Adiposity",
                          "M: hypertension, diabetes,\nCVD, HDL and eGFR","Mortality"))
# direction check (x,y) -> (xend,yend):
#  C -> 25(OH)D; C -> Adiposity; C -> Mortality; Adiposity -> 25(OH)D;
#  25(OH)D -> Mortality; Adiposity -> M; M -> Mortality (two paths shown)
edges<-data.frame(x=c(1.35,1.35,1.35,2.95,3.15,3.15,4.55,4.55),
                  y=c(2.15,2,1.85,1.48,2.62,1.2,0.72,0.55),
                  xend=c(2.35,2.35,5.15,2.55,5.15,3.75,5.25,5.25),
                  yend=c(2.65,1.45,2,2.58,2,0.65,1.9,1.75))
p1<-ggplot()+
  geom_segment(data=edges,aes(x=x,y=y,xend=xend,yend=yend),
               arrow=arrow(length=unit(0.18,"cm"),type="closed"),
               linewidth=.7,color="#111111",lineend="round")+
  geom_label(data=nodes,aes(x=x,y=y,label=label),size=2.25,family="Arial",lineheight=1.05,
             label.padding=unit(.15,"lines"),label.size=.4,color="black",fill="white")+
  annotate("text",x=2.85,y=3.35,label="Model 2: total association (adjust C)",
           family="Arial",fontface="bold",size=2.6,color="black")+
  annotate("text",x=3.9,y=0.02,label="Model 3: further adjustment for potential mediators (C + M)",
           family="Arial",size=2.35,color="black")+
  coord_cartesian(xlim=c(0,6.25),ylim=c(-0.2,3.65),clip="off")+
  theme_void(base_family="Arial")+
  theme(plot.margin=margin(6,6,6,6),
        plot.background=element_rect(fill="white",colour=NA),
        panel.background=element_rect(fill="white",colour=NA))
save4(p1,"r2_fig1_dag",3.4)

## ---------------------------------------------------------------------------
## Fig. S3: ordinary weighted SMD (0-1 scale), matching Table S6
## ---------------------------------------------------------------------------
smd<-read_csv(file.path(OUT,"r2_table13_proxy_smd.csv"),show_col_types=FALSE)
LABV<-c(no_insurance="No health insurance",unreliable_diet="Unreliable diet recall",
        DR1TKCAL="Dietary energy (kcal)",DR1TCALC="Dietary calcium (mg)",
        DR1TSFAT="Dietary saturated fat (g)",DR1TSODI="Dietary sodium (mg)",
        DR1TALCO="Dietary alcohol (g)",DR1TFIBE="Dietary fiber (g)",
        DR1TVD="Dietary vitamin D (mcg)",ALQ130="Drinks per drinking day",
        ALQ120Q="Drinking frequency quantity",ALQ121="Drinking frequency category",
        LBXGH="HbA1c (%)",egfr="eGFR",uacr="UACR",BMXWAIST="Waist circumference (cm)",
        LBXVIDMS="25(OH)D (nmol/L)",BMXBMI="BMI (kg/m2)",RIDAGEYR="Age (years)",
        INDFMPIR="PIR",alcohol_days_year="Drinking days/year",HUQ010="Self-rated health",
        poor_health="Poor/fair self-rated health",no_routine_care="No routine care",
        no_visit_12m="No visit in past year",crp_mgL="C-reactive protein",
        LBXSATSI="ALT",LBXSASSI="AST",LBXSGTSI="GGT")
# ALQ121 / ALQ120Q / ALQ130 are the questionnaire items from which drinking
# frequency is derived; their differences are structural, not comparable SMDs.
drop<-c("ALQ121","ALQ120Q","ALQ130","alcohol_days_year")
d7<-bind_rows(lapply(c("m_alc","m_pir"),function(m){
  x<-smd%>%filter(missing_indicator==m,!(variable%in%drop),!is.na(smd),abs(smd)<1)%>%
    arrange(desc(abs(smd)))%>%head(10)
  x$panel<-ifelse(m=="m_alc","A: Alcohol frequency missing","B: PIR missing")
  x$lab<-factor(ifelse(is.na(LABV[x$variable]),x$variable,LABV[x$variable]),
                levels=rev(ifelse(is.na(LABV[x$variable]),x$variable,LABV[x$variable])))
  x
}))
d7$panel<-factor(d7$panel,levels=c("A: Alcohol frequency missing","B: PIR missing"))
cat("Fig. S3 SMD range:",sprintf("%.3f to %.3f",min(d7$smd),max(d7$smd)),"\n")
print(d7[,c("panel","variable","smd")])
p7<-ggplot(d7,aes(smd,lab))+
  geom_vline(xintercept=0,linetype="dashed",color="black",linewidth=.45)+
  geom_vline(xintercept=c(-.1,.1),linetype="dotted",color="black",linewidth=.35)+
  geom_point(size=1.7,color="#0072B2")+
  facet_wrap(~panel,ncol=2,scales="free_y")+
  scale_x_continuous(limits=c(-.30,.30),breaks=seq(-.3,.3,.1),labels=sprintf("%.1f",seq(-.3,.3,.1)))+
  labs(x="Weighted standardized mean difference (missing - observed)",y=NULL)+
  theme_ajcn()+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
save4(p7,"r2_fig7_missingness_smd",4.7)
cat("Revision 4 figure corrections complete.\n")
