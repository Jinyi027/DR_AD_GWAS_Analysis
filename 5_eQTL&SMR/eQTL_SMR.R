library(ggplot2)
library(reshape2)
library(RColorBrewer)
library(dplyr)

setwd("F:/11_SMR")
df = read.csv("MAGMA_eQTL_SMR_heatmap.csv", header = TRUE, check.names = FALSE)
colnames(df) = gsub("_", " ", sub(")SMR", ") SMR", colnames(df), fixed = TRUE))
colnames(df)[2] = "PLACO"
colnames(df)[1] = "SYMBOL"
ee = df 
ff = melt(ee, id.vars = c("SYMBOL"))
ee$SYMBOL = factor(ee$SYMBOL, levels = unique(ee$SYMBOL))
ff$variable = factor(ff$variable, levels = colnames(ee)[-1])
label_text = ee$SYMBOL
theme_change <- theme(
    plot.background = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    panel.background = element_blank(),
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.text.x  = element_text(margin = margin(t = 5), size = 10, colour="black", angle = 45, hjust = 1),
    axis.text.y  = element_text(margin = margin(r = 5), size = 10, colour="black"),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.size=unit(0.5,'cm')
)
my_colors <- c(
  "0" = "#FFFFFF",
  "1" = "#D1DCE5",
  "2" = "#83A5C9",
  "3" = "#3C5488",
  "4" = "#24355D"
)
F1 = ggplot(ff, aes(y = SYMBOL, x = variable, fill = factor(value))) +
  geom_tile(color = "grey", linewidth = 0.3) + 
  scale_fill_manual(
    values = my_colors, 
    labels = c("0", "1", "2", "3", "4") 
  ) +
  theme_change +
  scale_y_discrete(limits = rev(levels(ee$SYMBOL)), position = "left") +
  guides(fill = guide_legend(title="Score"))

print(F1)
ggsave("heatmap.pdf", F1, width = 8, height = 5, dpi = 300)



