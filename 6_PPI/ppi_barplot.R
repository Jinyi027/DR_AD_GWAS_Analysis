setwd("F:/8_metascape/")
library(tidyverse)
enrich_data_raw <- read.csv("mcode.csv")
enrich_data_processed <- enrich_data_raw %>%
  rename(LogP = Log10.P.) %>%
  mutate(
    negLog10P = -LogP,
    Description_ordered = factor(Description, levels = rev(unique(Description)))
  )
custom_colors_named <- c(MCODE_1 = "#BC4248", MCODE_2 = "#507C9E", MCODE_4 = "#E0B558")

p <- ggplot(enrich_data_processed, aes(x = negLog10P, y = Description_ordered, fill = MCODE)) +
  geom_col(color = "gray90", linewidth = 1) +
  scale_fill_manual(values = custom_colors_named) +
  labs(
    x = "-Log10(P value)",
    y = ""
  ) +
  theme_minimal(base_size = 12) +
  theme(
     panel.background = element_rect(fill = "white"),
     panel.grid.major = element_line(colour = "gray80", linetype = "dotted"),
     panel.grid.minor = element_line(colour = "gray90", linetype = "dotted"),
     plot.title = element_text(face = "bold", size = 16),
     axis.text.y = element_text(size = 11, hjust = 1),
     axis.ticks = element_line(color = "black"), 
     panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
     legend.position = "none"
  )
print(p)
ggsave(
  filename = "ppi_barplot.pdf",
  plot = p,
  width = 9,
  height = 2.5
)






