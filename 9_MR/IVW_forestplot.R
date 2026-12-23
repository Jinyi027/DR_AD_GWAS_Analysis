library(data.table)
library(ggplot2)
library(readr)
library(dplyr)
library(forestplot)
library(grid)

setwd("F:/13_MR/9_plot")

df <- fread("IVW_result.csv")
df[, `:=`(
  Sig = factor(ifelse(pval<0.05,"Sig","Nosig"), levels=c("Sig","Nosig")),
  Traits = factor(Exposure, levels=rev(unique(Exposure))),
  Down = as.numeric(CI_lower), Up = as.numeric(CI_upper), OR = as.numeric(OR),
  MR = factor(1, labels="Diabetic Retinopathy (DR) as outcome")
)]

p <- ggplot(df, aes(x=Traits, y=OR, ymin=Down, ymax=Up, color=Sig)) +
  geom_pointrange(linewidth=0.8) + geom_hline(yintercept=1, linetype=2) +
  geom_errorbar(aes(ymin=Down, ymax=Up), width=0.3, linewidth=1) +
  scale_colour_manual(values=c("Sig"="#BB4247","Nosig"="#507B9E")) +
  facet_grid(.~MR, scales="free") + coord_flip() +
  labs(x="", y="Odds Ratio (95% Confidence Interval)") +
  theme_bw() + theme(
    legend.position="none",
    panel.grid.major=element_line(colour="gray80",linetype="dotted"),
    panel.grid.minor=element_line(colour="gray90",linetype="dotted"),
    axis.text=element_text(size=16), axis.title=element_text(size=16),
    strip.text.x=element_text(margin=margin(b=7),size=16),
    axis.title.x=element_text(margin=margin(t=10)))
ggsave("MR_IVW.pdf", p, width=9, height=7, dpi=300)


df2 <- read_csv("forest.csv") %>%
  mutate(
    Exposure = factor(Exposure, levels=c("MS","GD","PSO","SjS","RA")),
    Method = factor(Method, levels=c("Inverse variance weighted","MR Egger (Slope)",
                                      "Weighted median","Maximum likelihood")),
    OR_label = sprintf("%.3f (%.3f, %.3f)", OR, CI_lower, CI_upper),
    P_label = ifelse(grepl("<",pval), pval, sprintf("%.3f",parse_number(as.character(pval))))
  ) %>% arrange(Exposure, Method)

tabletext <- cbind(
  c("Exposure", as.character(df2$Exposure)),
  c("Outcome", df2$Outcome),
  c("Method", as.character(df2$Method)),
  c("OR (95% CI)", df2$OR_label),
  c("", rep("",nrow(df2))),
  c("P value", df2$P_label))

pdf("MR_forestplot.pdf", width=10, height=6.5)
print(forestplot(
  labeltext=tabletext, mean=c(NA,df2$OR), lower=c(NA,df2$CI_lower), upper=c(NA,df2$CI_upper),
  is.summary=c(TRUE, is.na(df2$OR)), zero=1, xlog=FALSE, clip=c(0,2),
  boxsize=0.2, graph.pos=5, col=fpColors(box="#507C9E",line="#507C9E",summary="black"),
  lineheight=unit(6,"mm"), colgap=unit(6,"mm"), lwd.ci=1,
  txt_gp=fpTxtGp(label=gpar(cex=0.8),ticks=gpar(cex=0.75),xlab=gpar(cex=0.9),title=gpar(cex=1.0)),
  xlab="Odds Ratio (95% Confidence Intervals)"))
dev.off()



