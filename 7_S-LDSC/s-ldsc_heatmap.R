library(dplyr)
library(ggplot2)
library(stringr)
setwd("F:/9_S-LDSC")

df <- read.csv("s-ldsc_plot.csv")
all_traits <- unique(df$Trait)
other_traits <- setdiff(all_traits, "DR")
custom_x_order <- c(sort(other_traits), "DR")

df_processed <- df %>%
  mutate(cell_type_clean = if_else(str_detect(cell_type, "Multi|Mu1"), "Multi_tissue", "ImmGen")) %>%
  mutate(Trait = factor(Trait, levels = custom_x_order)) %>%
  mutate(significance_level = case_when(
    P_value < 0.01 ~ "P < 0.01",
    P_value < 0.05 ~ "P < 0.05",
    TRUE           ~ "ns"
  )) %>%
  arrange(cell_type_clean, Name) %>%
  mutate(
    Name = factor(Name, levels = unique(Name)),
    significance_level = factor(significance_level, levels = c("ns", "P < 0.05", "P < 0.01"))
  )

p <- ggplot(df_processed, aes(x = Trait, y = Name, fill = significance_level)) +
  geom_tile(color = "white", lwd = 0.5, linetype = 1) +
  scale_fill_manual(
    name = "Significance",
    values = c(
      "ns" = "#F5F5F5",
      "P < 0.05" = "#94cce8",
      "P < 0.01" = "#2165aa"
    ),
    drop = FALSE 
  ) +
  labs(
    title = "S-LDSC Analysis of DR and Autoimmune Disorders",
    x = "Traits",
    y = "Cell Phenotypes / Tissues"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    panel.grid = element_blank(),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16)
  )

print(p)
ggsave(
  filename = "s-ldsc_heatmap.pdf",
  plot = p, 
  width = 7,
  height = 7,
  units = "in", 
  device = "pdf"
)


