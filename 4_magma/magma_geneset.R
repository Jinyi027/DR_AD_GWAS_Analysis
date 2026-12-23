library(ggplot2)
setwd("F:/7_MAGMA/magma_geneset")
RES <- read.csv("geneset_top8.csv")
colnames(RES) <- c("exp", "P", "Pathway")

dd <- RES
group_levels <- c("AOA", "GD", "HT", "MCTD", "MS", "PSO", "RA", "UC")
dd$exp <- factor(dd$exp, levels = group_levels)
dd$logP <- -log10(dd$P)
dd$Pathway <- factor(dd$Pathway, levels = rev(unique(dd$Pathway)))

tests <- data.frame(exp = factor(group_levels, levels = group_levels),
                    n = c(17000, 17002, 17002, 17001, 17001, 17002, 17001, 17001))
p <- ggplot(data = dd, aes(x = Pathway, y = logP)) +
  geom_bar(stat = "identity", color = "gray90", fill = "#277DA1") +
  xlab('Pathways') +
  ylab("-log10(P value)") +
  facet_grid(exp ~ ., scales = "free_y", space = "free_y") +
  geom_hline(yintercept = 1.30103, linetype = "dashed", color = "blue") +
  geom_hline(data = tests, aes(yintercept = -log10(0.05/n)), linetype = "dashed", color = "red") +
  theme_bw() +
  theme(
    legend.position = "none",
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_line(colour = "gray80", linetype = "dotted"),
    panel.grid.minor = element_line(colour = "gray90", linetype = "dotted"),
    axis.text.y = element_text(size = 10),
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 14),
    strip.text.y = element_text(size = 12, angle = 270),
    strip.background = element_rect(fill = "#D8D8D8", colour = "black")
  ) +  
  coord_flip()

p
ggsave("Pathways_Plot.pdf", p, width = 15, height = 12, dpi = 600)



