library(ggplot2)
library(dplyr)

data <- read.csv("mammalian120/interaction_info.csv")

# Clamp extreme values for visualization (though most are negative)
# Let's look at the distribution range first
summary(data$InteractionInfo)

# Clamp to reasonable range for histogram, e.g., -500 to 100
# But let's verify with percentiles
q <- quantile(data$InteractionInfo, probs = c(0.01, 0.99))
low <- min(-200, q[1])
high <- max(50, q[2])

data <- data %>%
  mutate(PlotI = pmax(pmin(InteractionInfo, high), low))

# Stats
mean_val <- mean(data$InteractionInfo)
median_val <- median(data$InteractionInfo)
prop_syn <- mean(data$InteractionInfo < 0)

p <- ggplot(data, aes(x = PlotI)) +
  geom_histogram(aes(y = ..density..), bins = 60, fill = "grey80", color = "white") +
  geom_density(color = "#00796B", linewidth = 1) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "red", linewidth = 0.8) +
  geom_vline(xintercept = median_val, linetype = "dotted", color = "#00796B", linewidth = 0.8) +
  
  annotate("text", x = 0, y = Inf, label = "Synergy < 0", hjust = 1.1, vjust = 2, color = "#00796B", fontface = "italic") +
  annotate("text", x = 0, y = Inf, label = "Redundancy > 0", hjust = -0.1, vjust = 2, color = "grey50", fontface = "italic") +
  
  labs(title = "Distribution of Interaction Information",
       subtitle = paste0("Mean: ", round(mean_val, 1), " | Synergy: ", round(prop_syn*100, 1), "% of genes"),
       x = "Interaction Information (AIC units)",
       y = "Density") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold"))

ggsave("paper/interaction_distribution.pdf", p, width = 7, height = 5)
