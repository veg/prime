library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(gridExtra)

# Read Data
data <- read.csv("mammalian120/genome_wide_summary.csv", stringsAsFactors=FALSE)

# --- Comparison 1: Cadherin vs. NR ---
data_1 <- data %>%
  mutate(Family = case_when(
    str_detect(Gene, regex("^(NR[0-9][A-Z]|RXR|PPAR|RAR[ABG]|THR[AB]|ESR[12]|PGR|AR$|VDR|NR3C)", ignore_case = TRUE)) ~ "Nuclear Receptor",
    str_detect(Gene, regex("CDH|PCDH", ignore_case = TRUE)) ~ "Cadherin",
    TRUE ~ "Other"
  )) %>%
  filter(Family != "Other")

df_1 <- data_1 %>%
  select(Gene, Family, Lambda_Hydrophobicity, Lambda_Volume, Lambda_Isoelectric, Lambda_AlphaHelix, Lambda_BetaSheet) %>%
  gather(key = "Property", value = "Lambda", -Gene, -Family) %>%
  mutate(Property = factor(Property, 
                           levels = c("Lambda_Hydrophobicity", "Lambda_Volume", "Lambda_Isoelectric", "Lambda_AlphaHelix", "Lambda_BetaSheet"),
                           labels = c("Hydrophobicity", "Volume", "Isoelectric Pt", "Alpha-Helix", "Beta-Sheet")))

stats_1 <- df_1 %>%
  group_by(Property) %>%
  summarise(p_val = wilcox.test(Lambda ~ Family)$p.value) %>%
  mutate(
    label = case_when(
      p_val < 0.001 ~ "p < 0.001",
      p_val < 0.01 ~ "p < 0.01",
      p_val < 0.05 ~ "p < 0.05",
      TRUE ~ "ns"
    ),
    y_pos = 1.6
  )

p1 <- ggplot(df_1, aes(x = Family, y = Lambda)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, fill = "grey80", width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 0.3) +
  geom_text(data = stats_1, aes(x = 1.5, y = y_pos, label = label), inherit.aes = FALSE, size = 2.5) +
  facet_wrap(~Property, scales = "free_y", nrow = 1) +
  theme_bw(base_size = 9) +
  labs(y = "Selective Pressure (lambda)", x = "") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color="black"),
    axis.text.y = element_text(color="black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(2, 2, 2, 2)
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth=0.3) +
  coord_cartesian(ylim = c(-1.2, 1.8))

# --- Comparison 2: Defensin vs. Ribosomal ---
data_2 <- data %>%
  mutate(Family = case_when(
    str_detect(Gene, regex("^DEF[AB]", ignore_case = TRUE)) ~ "Defensin",
    str_detect(Gene, regex("^(RPL|RPS)[0-9]+", ignore_case = TRUE)) ~ "Ribosomal",
    TRUE ~ "Other"
  )) %>%
  filter(Family != "Other")

df_2 <- data_2 %>%
  select(Gene, Family, Lambda_Hydrophobicity, Lambda_Volume, Lambda_Isoelectric, Lambda_AlphaHelix, Lambda_BetaSheet) %>%
  gather(key = "Property", value = "Lambda", -Gene, -Family) %>%
  mutate(Property = factor(Property, 
                           levels = c("Lambda_Hydrophobicity", "Lambda_Volume", "Lambda_Isoelectric", "Lambda_AlphaHelix", "Lambda_BetaSheet"),
                           labels = c("Hydrophobicity", "Volume", "Isoelectric Pt", "Alpha-Helix", "Beta-Sheet")))

stats_2 <- df_2 %>%
  group_by(Property) %>%
  summarise(p_val = wilcox.test(Lambda ~ Family)$p.value) %>%
  mutate(
    label = case_when(
      p_val < 0.001 ~ "p < 0.001",
      p_val < 0.01 ~ "p < 0.01",
      p_val < 0.05 ~ "p < 0.05",
      TRUE ~ "ns"
    ),
    y_pos = 1.6
  )

p2 <- ggplot(df_2, aes(x = Family, y = Lambda)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, fill = "grey80", width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 0.3) +
  geom_text(data = stats_2, aes(x = 1.5, y = y_pos, label = label), inherit.aes = FALSE, size = 2.5) +
  facet_wrap(~Property, scales = "free_y", nrow = 1) +
  theme_bw(base_size = 9) +
  labs(y = "Selective Pressure (lambda)", x = "") +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color="black"),
    axis.text.y = element_text(color="black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(2, 2, 2, 2)
  ) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth=0.3) +
  coord_cartesian(ylim = c(-1.2, 1.8))

# Combine
pdf("paper/case_studies.pdf", width = 7, height = 5)
grid.arrange(p1, p2, ncol = 1)
dev.off()
