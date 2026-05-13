## Copy number stats
## May 1st, 2025
## Chloe V. Robinson

library(tidyverse)
library(ggpubr)
library(rstatix)
library(dplyr)
library(patchwork)
library(cowplot)
library(ggplot2)
library(grid)

###read in data (station)
data <- read_csv("DNA copy number_FW_station.csv")

#convert "station" and "replicate" cols to factors

data$station <- as.factor(data$station)
data$replicate <- as.factor(data$replicate)
str(data)

#compute summary statistics

data %>%
  group_by(station) %>%
  get_summary_stats(copy, type = "mean_sd")

#1 S1      copy         1  4.6  NA   
#2 S11     copy         3 44.4  25.2 
#3 S12     copy         1  1.3  NA   
#4 S13     copy         3  3.33  2.94
#5 S17     copy         1  1.5  NA   
#6 S18     copy         1  9.9  NA   
#7 S3      copy         1  1    NA  


data <- data[data$copy > 0, ]

# Reorder factor levels
data$station <- factor(data$station, levels = c("S1", "S3", "S11", "S12", "S13", "S17", "S18"),
                   labels = c("1", "3", "11", "12", "13", "17", "18"))


# create box plot for species
bxp1 <- ggplot(data) +
  geom_boxplot(aes(x = station, y = copy), fill = "#0072B2") +
  # Horizontal lines
  geom_hline(yintercept = 8, color = "red", linetype = "solid", size = 1) +
  geom_hline(yintercept = 46, color = "black", linetype = "dotted", size = 1) +
  # Labels sitting on the lines
  annotate("text", x = length(unique(data$station)) - 0.2, y = 2.7, label = "LOD", color = "red", hjust = 0, vjust = -0.2, size = 5) +
  annotate("text", x = length(unique(data$station)) - 0.2, y = 46, label = "LOQ", color = "black", hjust = 0, vjust = -0.2, size = 5) +
  ggtitle("") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold")) +
  scale_x_discrete(name = "Station Number") +
  scale_y_log10(name = "DNA copies/reaction")

bxp1


###read in data (flukeprint)
data2 <- read_csv("DNA copy number_FW_FP.csv")

#convert "FP" and "replicate" cols to factors

data2$FP <- as.factor(data2$FP)
data2$replicate <- as.factor(data2$replicate)
str(data2)

#compute summary statistics

data2 %>%
  group_by(FP) %>%
  get_summary_stats(copy, type = "mean_sd")

#FW1-1  copy         3   9.67   1.70 
#2 FW10-1 copy         3 107.   174.   
#3 FW2-1  copy         3  91.1   23.5  
#4 FW3-1  copy         3  31.6    6.52 
#5 FW4-1  copy         3 253.    26.2  
#6 FW5-1  copy         3  44.3   17.9  
#7 FW6-1  copy         3 202.    41.9  
#8 FW7-2  copy         3   4.67   1.29 
#9 FW8-1  copy         2   0.9    0.141
#10 FW9-1  copy         2   3.35   2.33 


data2 <- data2[data2$copy > 0, ]


# Reorder factor levels
data2$FP <- factor(data2$FP, levels = c("FW1-1", "FW2-1", "FW3-1", "FW4-1", "FW5-1", "FW6-1", "FW7-2", "FW8-1", "FW9-1", "FW10-1"),
                   labels = c("FW1", "FW2", "FW3", "FW4", "FW5", "FW6", "FW7", "FW8", "FW9", "FW10"))


# create box plot for species
bxp2 <- ggplot(data2) +
  geom_boxplot(aes(x = FP, y = copy), fill = "skyblue") +
  # Horizontal lines
  geom_hline(yintercept = 8, color = "red", linetype = "solid", size = 1) +
  geom_hline(yintercept = 46, color = "black", linetype = "dotted", size = 1) +
  # Labels sitting on the lines
  annotate("text", x = length(unique(data2$FP)) - 0.2, y = 2.7, label = "LOD", color = "red", hjust = 0, vjust = -0.2, size = 5) +
  annotate("text", x = length(unique(data2$FP)) - 0.2, y = 46, label = "LOQ", color = "black", hjust = 0, vjust = -0.2, size = 5) +
  ggtitle("") +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(colour = "black"),
        legend.position = "none",
        axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold")) +
  scale_x_discrete(name = "Whale ID") +
  scale_y_log10(name = "DNA copies/reaction")

bxp2



# Remove individual y-axis labels
bxp1_mod <- bxp1 + theme(axis.title.y = element_blank())
bxp2_mod <- bxp2 + theme(axis.title.y = element_blank())

# Stack the plots and label them as "A" and "B"
stacked_plots <- plot_grid(bxp1_mod, bxp2_mod,
                           ncol = 1,
                           labels = c("A", "B"),
                           label_size = 14,
                           label_fontface = "bold",
                           label_x = 0.01,  # left alignment
                           label_y = 1)     # top of each plot

# Create shared y-axis label as a text grob
shared_y <- textGrob("DNA copies/reaction",
                     rot = 90,
                     gp = gpar(fontsize = 14, fontface = "bold"))

# Combine with shared label
final_plot <- plot_grid(shared_y, stacked_plots,
                        ncol = 2,
                        rel_widths = c(0.06, 0.94))

# Save the final plot
save_plot("Figure 3_DNA_copy_FW.png",
          final_plot,
          base_width = 20, base_height = 30, units = "cm", dpi = 300)

### END ###


