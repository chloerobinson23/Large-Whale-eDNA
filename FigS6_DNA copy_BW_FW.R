## Copy number stats
## 6th June 2025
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

#1 S1      copy         3  30.7    3.51
#2 S11     copy         3  73.3   43.3 
#3 S12     copy         3   7.67   2.52
#4 S13     copy         3 158.    53.8 
#5 S18     copy         3  63     17.4 
#6 S21     copy         3   8     13.9 


data <- data[data$copy > 0, ]

# Reorder factor levels
data$station <- factor(data$station, levels = c("S1", "S11", "S12", "S13", "S18", "S21"),
                   labels = c("1", "11", "12", "13", "18", "21"))


# create box plot for species
bxp1 <- ggplot(data) +
  geom_boxplot(aes(x = station, y = copy), fill = "#0072B2") +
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
  scale_y_log10(name = "DNA Copy Number (molecules/L)")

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

#1 F10   copy         3  21     14.9  
#2 F2    copy         3 355.   109.   
#3 F3    copy         3  40.7    9.45 
#4 F4    copy         3 160    139.   
#5 F5    copy         3 373    646.   
#6 F6    copy         3 167.    27.8  
#7 F7-1  copy         3 750    189.   
#8 F8    copy         3   1.67   0.577
#9 F9    copy         3   5      4.36 


data2 <- data2[data2$copy > 0, ]


# Reorder factor levels
data2$FP <- factor(data2$FP, levels = c("F2", "F3", "F4", "F5", "F6", "F7-1", "F8", "F9", "F10"),
                   labels = c("FW2", "FW3", "FW4", "FW5", "FW6", "FW7", "FW8", "FW9", "FW10"))


# create box plot for species
bxp2 <- ggplot(data2) +
  geom_boxplot(aes(x = FP, y = copy), fill = "skyblue") +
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
  scale_y_log10(name = "DNA Copy Number (molecules/L)")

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
shared_y <- textGrob("DNA Copy Number (molecules/L)",
                     rot = 90,
                     gp = gpar(fontsize = 14, fontface = "bold"))

# Combine with shared label
final_plot <- plot_grid(shared_y, stacked_plots,
                        ncol = 2,
                        rel_widths = c(0.06, 0.94))

# Save the final plot
save_plot("Figure S6_DNA_copy_FW.png",
          final_plot,
          base_width = 20, base_height = 30, units = "cm", dpi = 300)

### END ###


