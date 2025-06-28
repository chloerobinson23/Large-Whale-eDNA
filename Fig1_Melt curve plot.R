# Melt curve derivative plots
# June 7, 2025
# Dr. Chloe V. Robinson

# Load required packages
library(tidyverse)
library(ggplot2)
library(tidyr)
library(dplyr)

# Read and reshape data
df <- read_csv("melt_derivative_data.csv")  # Replace with actual filename

# Reshape to long format
df_long <- pivot_longer(df, -Species, names_to = "Temperature", values_to = "Derivative") %>%
  mutate(Temperature = as.numeric(Temperature))

df_long$Species <- factor(df_long$Species,
                          levels = c("BW", "FW", "SW"),
                          labels = c("Blue whale", "Fin whale", "Sei whale"))

# Estimate maximum Y for label placement (add more padding)
max_y <- max(df_long$Derivative, na.rm = TRUE)

# Define x positions for lines and corresponding label y positions staggered
vline_x <- c(81.7, 78.3, 79.5)
label_y <- c(95000, 105000, 100000)  # staggered vertically

# Corresponding colors for lines and labels
vline_colors <- c("#440154FF", "#3B528B", "#21908CFF")
label_text <- as.character(vline_x)

melt_plot <- ggplot(df_long, aes(x = Temperature, y = Derivative, color = Species)) +
  geom_line(size = 1.2) +
  # Add vertical lines with colors from vector
  geom_vline(xintercept = vline_x[1], linetype = "dotted", color = vline_colors[1], linewidth = 1) +
  geom_vline(xintercept = vline_x[2], linetype = "dotted", color = vline_colors[2], linewidth = 1) +
  geom_vline(xintercept = vline_x[3], linetype = "dotted", color = vline_colors[3], linewidth = 1) +
  # Add staggered labels using a loop
  annotate("text", x = vline_x[1], y = label_y[1], label = label_text[1], angle =0,
           hjust = 0, vjust = 0, color = "black", size = 3) +
  annotate("text", x = vline_x[2], y = label_y[2], label = label_text[2], angle = 0,
           hjust = 0, vjust = 0, color = "black", size = 3) +
  annotate("text", x = vline_x[3], y = label_y[3], label = label_text[3], angle = 0,
           hjust = 0, vjust = 0, color = "black", size = 3) +
  scale_color_manual(
    values = c("Blue whale" = "#440154FF", "Fin whale" = "#3B528B", "Sei whale" = "#21908CFF")
  ) +
  labs(
    x = "Temperature (°C)",
    y = "Derivative Fluorescence (-dF/dT)",
    color = "Species"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    panel.background = element_blank(),
    axis.line = element_line(color = "black", size = 0.7),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size = 13),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 13)
  )

print(melt_plot)

# Save again
ggsave("Figure 1_Species melt curves.png", melt_plot, width = 18, height = 12, units = "cm", dpi = 400)

