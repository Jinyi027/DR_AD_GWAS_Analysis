library(ggplot2)
setwd("F:/7_MAGMA/magma_tissue")
RES <- read.csv("all_tissue_sig.csv")
colnames(RES) <- c("exp", "P", "Tissue")

dd <- RES
group_levels <- c("AOA", "GD", "HT", "MCTD", "MS", "PSO", "RA", "UC")
dd$exp <- factor(dd$exp, levels = group_levels)
dd$logP <- -log10(dd$P)
dd$Tissue <- factor(dd$Tissue, levels = rev(unique(dd$Tissue)))

p <- ggplot(data = dd, aes(x = Tissue, y = logP)) +
  geom_bar(stat = "identity", width = 0.8, color = "gray90", fill = "#277DA1") +
  xlab('Tissues') + 
  ylab("-log10(P value)") +
  facet_grid(exp ~ ., scales = "free_y", space = "free_y") +
  geom_hline(yintercept = 1.30103, linetype = "dashed", color = "blue") +
  geom_hline(yintercept = 3.033424, linetype = "dashed", color = "red") +
  theme_bw() + 
  theme(
    legend.position = "none",
    panel.background = element_rect(fill = "white"),
    panel.grid.major = element_line(colour = "gray80", linetype = "dotted"),
    panel.grid.minor = element_line(colour = "gray90", linetype = "dotted"),
    axis.text.y = element_text(size = 12),
    axis.text.x = element_text(size = 12),
    axis.title = element_text(size = 14),
    strip.text.y = element_text(size = 12, angle = 270),
    strip.background = element_rect(fill = "#D8D8D8", colour = "black")
  ) +  
  
  coord_flip()

p
ggsave("Tissues_Plot.pdf", p, width = 7, height =9, dpi = 600)


