###############################################################################
# Revision 3 figures:
#  - Fig. 4: weighted Aalen-Johansen CIFs with numbers at risk beneath
#  - Fig. S5: standardized (g-computation) 5- and 10-year absolute risks
###############################################################################
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(readr);library(grid);library(gridExtra);library(cowplot)})
source(file.path(getwd(),"nhanes_dir3_ajcn_theme.R"))
OUT <- file.path(getwd(),"output","revision2"); FIG <- file.path(OUT,"figures"); dir.create(FIG,showWarnings=FALSE,recursive=TRUE)
save_r3 <- function(p,stem,h){
  ggsave(file.path(FIG,paste0(stem,".png")),p,width=7.2,height=h,dpi=600,device=ragg::agg_png,bg="white")
  ggsave(file.path(FIG,paste0(stem,".tiff")),p,width=7.2,height=h,dpi=600,device=ragg::agg_tiff,compression="lzw",bg="white")
  ggsave(file.path(FIG,paste0(stem,".pdf")),p,width=7.2,height=h,device=cairo_pdf,bg="white")
  ggsave(file.path(FIG,paste0(stem,".eps")),p,width=7.2,height=h,device=cairo_ps,bg="white")
  ggsave(file.path(getwd(),"output",paste0(stem,".png")),p,width=7.2,height=h,dpi=600,device=ragg::agg_png,bg="white")
  cat("saved",stem,"\n")
}
G6 <- c("D0_Normal weight","D1_Normal weight","D0_Overweight","D1_Overweight","D0_Obesity","D1_Obesity")
LAB <- c("D0_Normal weight"="Sufficient / normal","D1_Normal weight"="Deficient / normal","D0_Overweight"="Sufficient / overweight","D1_Overweight"="Deficient / overweight","D0_Obesity"="Sufficient / obesity","D1_Obesity"="Deficient / obesity")
## compact labels used in Fig. 4, where the legend has to fit on a single row
LAB2 <- c("D0_Normal weight"="Sufficient/normal","D1_Normal weight"="Deficient/normal","D0_Overweight"="Sufficient/overweight","D1_Overweight"="Deficient/overweight","D0_Obesity"="Sufficient/obesity","D1_Obesity"="Deficient/obesity")
PAL <- c("D0_Normal weight"="#000000","D1_Normal weight"="#D55E00","D0_Overweight"="#0072B2","D1_Overweight"="#E69F00","D0_Obesity"="#009E73","D1_Obesity"="#CC79A7")

## ---------------------------------------------------------------------------
## Fig. 4: weighted CIFs + numbers at risk
## ---------------------------------------------------------------------------
cif <- read_csv(file.path(OUT,"r2_cif_curves_joint6.csv"),show_col_types=FALSE) %>%
  mutate(group=factor(group,levels=G6),event=factor(event,levels=c("Heart disease death","Other-cause death")))
TAG_SIZE <- 3.2   # geom_text size (mm) -> ~9.1 pt, same weight as the panel titles
p4 <- ggplot(cif,aes(years,CIF,color=group))+geom_line(linewidth=.6)+
  facet_wrap(~event,ncol=2,scales="free_y")+scale_color_manual(values=PAL,labels=LAB2,name="25(OH)D / BMI group")+
  scale_x_continuous(breaks=seq(0,13,2),expand=c(.01,0))+
  labs(x="Years since MEC examination",y="Cumulative incidence (%)")+theme_ajcn()+
  theme(legend.position="bottom",legend.direction="horizontal",legend.title.position="top",
        legend.title=element_text(size=6.6),legend.text=element_text(size=6.0),
        legend.key.width=unit(11,"pt"),legend.key.height=unit(6,"pt"),
        legend.spacing.x=unit(1.5,"pt"),legend.margin=margin(2,2,2,2))+
  guides(color=guide_legend(nrow=1,byrow=TRUE))

## measure the strip band of the built plot so that the A/B tags sit exactly
## level with the panel titles, directly above the top of the y axis
tmpf <- tempfile(fileext=".png"); ragg::agg_png(tmpf,width=7.2,height=5.9,units="in",res=600); grid.newpage()
g <- ggplotGrob(p4); li <- g$layout
hpt <- convertHeight(g$heights,"pt",valueOnly=TRUE)
sc <- which(grepl("^strip",li$name))[1]
pc <- which(grepl("^panel",li$name))[1]
strip_off <- sum(hpt[seq_len(li$t[pc]-1)]) - (sum(hpt[seq_len(li$t[sc]-1)]) + hpt[li$t[sc]]/2)
tag_g <- textGrob("A",gp=gpar(fontsize=TAG_SIZE*ggplot2:::.pt,fontface="bold",fontfamily="Arial"))
tag_h <- convertHeight(grobHeight(tag_g),"pt",valueOnly=TRUE)
dev.off(); unlink(tmpf)
VJ <- 0.5 - strip_off/tag_h
cat("strip band above panel top (pt):",round(strip_off,2),
    " tag text height (pt):",round(tag_h,2)," -> vjust:",round(VJ,3),"\n")

tags4 <- data.frame(event=factor(c("Heart disease death","Other-cause death"),levels=levels(cif$event)),
                    x=-Inf,y=Inf,label=c("A","B"))
p4 <- p4 + geom_text(data=tags4,aes(x=x,y=y,label=label),inherit.aes=FALSE,
                     hjust=0,vjust=VJ,size=TAG_SIZE,fontface="bold",family="Arial",color="black")+
  coord_cartesian(clip="off")

rs <- read_csv(file.path(OUT,"r3_table_risk_set.csv"),show_col_types=FALSE)
times <- c(0,2,4,6,8,10,12)
rs$group_f <- factor(rs$group,levels=rev(G6))
p_rs <- ggplot(rs,aes(x=years,y=group_f,label=n_at_risk))+
  geom_text(size=2.15,family="Arial",color="black")+
  annotate("text",x=-0.4,y=6.75,label="No. at risk",hjust=0,fontface="bold",size=2.3,family="Arial",color="black")+
  scale_x_continuous(breaks=times,limits=c(-0.6,12.6),expand=c(0.01,0))+
  scale_y_discrete(labels=LAB2,expand=expansion(add=c(0.55,1.25)))+
  labs(x=NULL,y=NULL)+theme_ajcn()+
  theme(axis.line=element_blank(),axis.ticks=element_blank(),
        axis.text.x=element_text(size=6.5,color="black"),
        axis.text.y=element_text(size=6.5,color="black",hjust=0),
        plot.margin=margin(2,6,2,6))
fig4 <- plot_grid(p4,p_rs,ncol=1,rel_heights=c(1,0.32),align="v",axis="lr")
save_r3(fig4,"r2_fig4_cif",5.9)

## ---------------------------------------------------------------------------
## Fig. S5: standardized absolute risks at 5 and 10 years
## ---------------------------------------------------------------------------
sr <- read_csv(file.path(OUT,"r3_table_std_risks.csv"),show_col_types=FALSE) %>%
  mutate(group=factor(group,levels=rev(G6)),
         event=factor(event,levels=c("All-cause death","Heart disease death","Other-cause death")),
         years=factor(paste0(years," years"),levels=c("5 years","10 years")))
p9 <- ggplot(sr,aes(x=risk_pct,y=group,color=event))+
  geom_errorbarh(aes(xmin=ci_low,xmax=ci_high),height=.18,linewidth=.5)+
  geom_point(size=1.6)+facet_grid(event~years,scales="free_x")+
  scale_y_discrete(labels=LAB)+scale_color_manual(values=c("#000000","#D55E00","#0072B2"),guide="none")+
  labs(x="Standardized absolute risk (%)",y=NULL)+theme_ajcn()+
  theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
save_r3(p9,"r3_fig9_std_risks",5.6)
cat("Revision 3 figures complete.\n")
