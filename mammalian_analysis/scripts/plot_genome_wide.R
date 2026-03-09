library(ggplot2)
library(tidyr)
library(dplyr)
library(grid)

data <- read.csv("data/genome_wide_summary.csv")

# Colors
color_mean <- "#00796B"   # Deep Teal
color_median <- "#424242" # Dark Grey

# Output PDF
pdf("../verification/genome_wide_summary.pdf", width = 8, height = 8)

# --- Panel A: AIC Comparisons ---
df_aic <- data.frame(
  DeltaAIC = c(data$Delta_PRIME_MG94, data$Delta_PRIME_CORA, data$Delta_CORA_MG94),
  Comparison = rep(c("PRIME vs MG94", "PRIME vs CORA", "CORA vs MG94"), each = nrow(data))
)
df_aic <- na.omit(df_aic)
df_aic$Comparison <- factor(df_aic$Comparison, levels = c("PRIME vs MG94", "PRIME vs CORA", "CORA vs MG94"))

# Stats (Before clamping)
stats_aic <- df_aic %>%
  group_by(Comparison) %>%
  summarise(
    Mean = mean(DeltaAIC),
    Median = median(DeltaAIC),
    UpperLimit = if_else(first(Comparison) == "CORA vs MG94", 100, 1000)
  ) %>%
  mutate(
    PlotMean = pmax(pmin(Mean, UpperLimit), -25),
    PlotMedian = pmax(pmin(Median, UpperLimit), -25),
    MeanLabel = paste0("Mean: ", round(Mean, 1)),
    MedianLabel = paste0("Median: ", round(Median, 1))
  )

# Clamping per comparison for HISTOGRAM
df_aic <- df_aic %>%
  mutate(PlotDeltaAIC = case_when(
    Comparison == "CORA vs MG94" ~ pmax(pmin(DeltaAIC, 100), -25),
    TRUE ~ pmax(pmin(DeltaAIC, 1000), -25)
  ))

# Unique titles for geom_text
title_aic <- unique(df_aic[, "Comparison", drop=FALSE])

p1 <- ggplot(df_aic, aes(x = PlotDeltaAIC)) +
  geom_histogram(bins = 60, color = "black", fill = "grey90", linewidth=0.2) +
  # Lines
  geom_vline(data = stats_aic, aes(xintercept = PlotMean), color=color_mean, linewidth=0.6) +
  geom_vline(data = stats_aic, aes(xintercept = PlotMedian), color=color_median, linetype="dotted", linewidth=0.6) +
  # Text
  geom_text(data = stats_aic, aes(x = PlotMean, y = Inf, label = MeanLabel), 
            hjust = -0.1, vjust = 2.2, size = 2.5, color=color_mean, fontface="bold") +
  geom_text(data = stats_aic, aes(x = PlotMedian, y = Inf, label = MedianLabel), 
            hjust = -0.1, vjust = 3.8, size = 2.5, color=color_median, fontface="bold") +
  
  facet_wrap(~Comparison, ncol=1, scales="free") +
  theme_bw() +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(x = expression(Delta * "AICc (Positive favors first model)"), y = "Genes") +
  # Title (using unique data)
  geom_text(data = title_aic, aes(x = -Inf, y = Inf, label = Comparison), 
            hjust = -0.05, vjust = 1.5, size = 3.5, fontface = "plain", inherit.aes = FALSE)

# --- Panel B: Lambdas ---
df_lambda <- gather(data, key="Property", value="Value", 
                    Lambda_AlphaHelix, Lambda_BetaSheet, Lambda_Hydrophobicity, Lambda_Isoelectric, Lambda_Volume)

df_lambda$Property <- factor(df_lambda$Property,
                             levels = c("Lambda_AlphaHelix", "Lambda_BetaSheet", "Lambda_Hydrophobicity", "Lambda_Isoelectric", "Lambda_Volume"),
                             labels = c("Alpha Helix", "Beta Sheet", "Hydrophobicity", "Isoelectric Pt", "Volume"))

# Stats
stats_lambda <- df_lambda %>%
  group_by(Property) %>%
  summarise(
    Mean = mean(Value, na.rm=TRUE),
    Median = median(Value, na.rm=TRUE)
  ) %>%
  mutate(
    PlotMean = pmax(pmin(Mean, 1.5), -1.5),
    PlotMedian = pmax(pmin(Median, 1.5), -1.5),
    MeanLabel = paste0("Mean: ", round(Mean, 2)),
    MedianLabel = paste0("Median: ", round(Median, 2))
  )

# Clamping
df_lambda$Value <- pmax(pmin(df_lambda$Value, 1.5), -1.5)

# Unique titles
title_lambda <- unique(df_lambda[, "Property", drop=FALSE])

p2 <- ggplot(df_lambda, aes(x = Value)) +
  geom_histogram(bins = 60, color = "black", fill = "grey90", linewidth=0.2) +
  xlim(-1.6, 1.6) + 
  # Lines
  geom_vline(data = stats_lambda, aes(xintercept = PlotMean), color=color_mean, linewidth=0.6) +
  geom_vline(data = stats_lambda, aes(xintercept = PlotMedian), color=color_median, linetype="dotted", linewidth=0.6) +
  # Text
  geom_text(data = stats_lambda, aes(x = PlotMean, y = Inf, label = MeanLabel), 
            hjust = -0.1, vjust = 2.2, size = 2.5, color=color_mean, fontface="bold") +
  geom_text(data = stats_lambda, aes(x = PlotMedian, y = Inf, label = MedianLabel), 
            hjust = -0.1, vjust = 3.8, size = 2.5, color=color_median, fontface="bold") +
  
  facet_wrap(~Property, ncol=2, scales="free_y") +
  theme_bw() +
  theme(
    strip.text = element_blank(),
    strip.background = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(x = expression(lambda ~ paste("[", phantom(0) %<-% " Diversifying", " | ", "Conserved " %->% phantom(0), "]")), 
       y = "Genes") +
  # Title (using unique data)
  geom_text(data = title_lambda, aes(x = -Inf, y = Inf, label = Property), 
            hjust = -0.05, vjust = 1.5, size = 3.5, fontface = "plain", inherit.aes = FALSE)

# Layout
grid.newpage()
pushViewport(viewport(layout = grid.layout(2, 1, heights = unit(c(1, 1), "null"))))

pushViewport(viewport(layout.pos.row = 1, layout.pos.col = 1))
print(p1, newpage = FALSE)
grid.text("A", x = unit(0.01, "npc"), y = unit(0.99, "npc"), just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 18))
popViewport()

pushViewport(viewport(layout.pos.row = 2, layout.pos.col = 1))
print(p2, newpage = FALSE)
grid.text("B", x = unit(0.01, "npc"), y = unit(0.99, "npc"), just = c("left", "top"), gp = gpar(fontface = "bold", fontsize = 18))
popViewport()

dev.off()