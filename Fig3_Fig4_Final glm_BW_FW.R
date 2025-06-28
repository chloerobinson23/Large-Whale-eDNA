# Large whale eDNA model
# 06 June 2025
# Amy Migneault & Dr. Chloe Robinson

library(tidyverse)
library(binom)
library(irr)
library(caret)
library(pROC)
library(MASS)


# Load the data
data <- read.csv("Final large whale data.csv") 

# removing sei whales from data 
data <- subset(data, species != "Sei whale")
View(data)

long_data <- data %>%
  pivot_longer(cols = c(visual, eDNA), names_to = "method", values_to = "detection")

# convert visual to Visual
long_data <- long_data %>%
  mutate(method = ifelse(tolower(method) == "visual", "Visual", method))

# generate summary data using 95% wilson confidence interval
summary_data <- long_data %>%
  mutate(detection = as.numeric(as.character(detection))) %>%
  group_by(species, method) %>%
  summarise(
    n          = n(),                       # total sampling occasions
    successes  = sum(detection, na.rm = TRUE),
    mean_detection = 100 * successes / n,   # % detections
    # Wilson 95 % CI on the proportion, multiplied by 100 for %
    conf_low   = 100 * binom.confint(successes, n, method = "wilson")$lower,
    conf_high  = 100 * binom.confint(successes, n, method = "wilson")$upper,
    .groups = "drop"
  )

plot <- ggplot(summary_data,
               aes(x = species, y = mean_detection, fill = method)) +
  geom_bar(stat = "identity",
           position = position_dodge(0.9), width = 0.7) +
  geom_errorbar(aes(ymin = pmax(conf_low, 0), ymax = conf_high),
                position = position_dodge(0.9), width = 0.2) +
  labs(y = "Detection Frequency (%)",
       x = "Species",
       fill = "Method") +
  scale_fill_manual(values = c("Visual" = "#FCA636FF",
                               "eDNA"   = "#B12A90FF")) +
  theme_minimal(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.line  = element_line(colour = "black"),
        axis.ticks = element_line(colour = "black"),
        legend.position = "right",
        legend.key = element_blank(),
        text = element_text(family = "sans"),
        plot.title = element_text(face = "bold", size = 18, hjust = 0.5))

plot


# Save at 400 DPI
ggsave("Figure 3_eDNA_boxplot.png", plot = plot, width = 6, height = 4.5, dpi = 400)

#Do stats

# Convert variables to factors
data$species <- as.factor(data$species)
data$visual <- as.factor(data$visual)
data$eDNA <- as.factor(data$eDNA)

# removing sei whales from data 
data <- subset(data, species != "Sei whale")

# testing the overall agreement between visual and eDNA by species
kappa_results <- data %>%
  group_by(species) %>%
  summarize(
    Kappa = kappa2(data.frame(visual, eDNA), "unweighted")$value,
    Method_agreement = kappa2(data.frame(visual, eDNA), "unweighted")$agree
  )
print(kappa_results)

#   species       Kappa
#<fct>         <dbl>
#1 Blue whale  -0.0615
# 2 Fin whale    0.358 

#Kappa near 1: strong agreement; near 0: little to no agreement.

# Chi-square or Fisher's test for independence (visual vs eDNA)

chisq_summary <- data %>%
  group_by(species) %>%
  do({
    tbl <- table(.$visual, .$eDNA)
    test <- if(min(tbl) < 5) fisher.test(tbl) else chisq.test(tbl)
    tibble(p_value = test$p.value, statistic = test$statistic)
  })
print(chisq_summary)

## Groups:   species [3]
#species    p_value
#<fct>        <dbl>
#1 Blue whale  1     
#2 Fin whale   0.0593
  

# Chi-squared/Fisher p-value: > 0.05 means visual and eDNA detections are independent.


# Logistic regression: Predicting eDNA detection

# Use species and visual detection as predictors
model1 <- glm(eDNA ~ visual + species, data = data, family = binomial)
summary(model1)

#Coefficients:
                  #Estimate Std. Error z value Pr(>|z|)   
#(Intercept)        -3.657      1.207  -3.030  0.00245 **
#speciesFin whale    2.350      1.260   1.865  0.06224 . 
#visual1             2.482      1.362   1.823  0.06836 . 
#---
#Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 39.234  on 45  degrees of freedom
#Residual deviance: 31.053  on 43  degrees of freedom
#AIC: 37.053

#Evaluate the performance the binary classification model
roc_obj <- roc(data$eDNA, fitted(model1))
auc(roc_obj)
#Area under the curve: 0.7399
plot(roc_obj)

# Stepwise model selection to find best model based on AIC
step_model <- stepAIC(model1, direction = "both")
summary(step_model)

#         Df Deviance    AIC
#<none>         31.053 37.053
#- visual   1   34.629 38.629
#- species  1   36.207 40.207

#Best model (lowest AIC):The model with both species and visual included 
#has the lowest AIC (38.629).This is the final selected model.

# Model performance evaluation

# Confusion matrix
pred <- predict(step_model, type = "response")
data$predicted <- ifelse(pred > 0.5, 1, 0)
conf_matrix <- confusionMatrix(as.factor(data$predicted), data$eDNA)
print(conf_matrix)

#Model is very good at predicting absence of eDNA, but performs poorly at detecting eDNA presence.

#Accuracy	0.8913	~89% of predictions were correct.
#Kappa	0.34041	Fair agreement; better than chance but not strong.
#Sensitivity (class 0)	1.0000	The model always correctly predicts absence of eDNA.
#Specificity (class 0)	0.29	Poor ability to correctly identify presence of eDNA.
#Positive Predictive Value	0.8864	When model predicts 0 (no eDNA), it's right ~86% of the time.
#Negative Predictive Value	1.0000	When model predicts 1 (eDNA), it's always correct.
#Balanced Accuracy	0.643	Adjusted average of Sensitivity and Specificity.
#Mcnemar's Test p-value	0.07364	Suggests non-significant imbalance in prediction errors — model is not biased toward predicting 0.


# Change from addition to interaction
model2 <- glm(eDNA ~ visual * species, data = data, family = binomial)
summary(model2)

#Coefficients:
                          #Estimate Std. Error z value Pr(>|z|)   
#(Intercept)                -2.996      1.025  -2.924  0.00346 **
#speciesFin whale            1.549      1.166   1.329  0.18396   
#visual1                   -15.570   4612.202  -0.003  0.99731   
#speciesFin whale:visual1   35.583   6522.639   0.005  0.99565   
#---
#Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

#(Dispersion parameter for binomial family taken to be 1)

#Null deviance: 39.234  on 45  degrees of freedom
#Residual deviance: 28.491  on 42  degrees of freedom
#AIC: 36.491
#Number of Fisher Scoring iterations: 17

#Evaluate the performance the binary classification model
roc_obj <- roc(data$eDNA, fitted(model2))
auc(roc_obj)
#Area under the curve: 0.7766
plot(roc_obj)

# slightly better predictive ability than model 1

#Stepwise model selection to find best model based on AIC
step_model <-stepAIC(model2, direction = "both")
summary(step_model)

#         Df Deviance    AIC
#<none>                28.491 36.491
#species:visual  1   31.053 37.053

# Model performance evaluation

# Confusion matrix
pred <-predict(step_model, type = "response")
data$predicted <- ifelse(pred > 0.5, 1, 0)
conf_matrix <- confusionMatrix(as.factor(data$predicted), data$eDNA)
print(conf_matrix)

#Model is very good at predicting absence of eDNA, but performs poorly at detecting eDNA presence.

#Accuracy	0.8913	~89% of predictions were correct.
#Kappa	0.4041	Fair agreement; better than chance but not strong.
#Sensitivity (class 0)	1.0000	The model always correctly predicts absence of eDNA.
#Specificity (class 0)	0.29	Poor ability to correctly identify presence of eDNA.
#Positive Predictive Value	0.8864	When model predicts 0 (no eDNA), it's right ~86% of the time.
#Negative Predictive Value	1.0000	When model predicts 1 (eDNA), it's always correct.
#Balanced Accuracy	0.643	Adjusted average of Sensitivity and Specificity.
#Mcnemar's Test p-value	0.279	Suggests non-significant imbalance in prediction errors — model is not biased toward predicting 0.

# Compare AICs

AIC(model1, model2)
#df      AIC
#model1  3 37.05282
#model2  4 36.49099

#Model 2 is lower AIC 
#Model 2 (with interaction) performs slightly better 
#(AUC = 0.7766 vs 0.7399), indicating some interaction effect, 
#but the interaction terms themselves had very high SE and 
#nonsignificant p-values. - stick with model 1


# Plot model1

# Get predicted values
data_filtered$predicted <- predict(model1, type = "response")

p <- ggplot(data_filtered, aes(x = factor(visual), y = predicted, color = species)) +
  geom_jitter(width = 0.1, height = 0, alpha = 0.7, size = 2) +
  stat_summary(fun = mean, geom = "line", aes(group = species), linewidth = 1.2) +
  labs(
    x = "Visual Detection (0 = No, 1 = Yes)",
    y = "Predicted Probability of eDNA Detection",
    color = "Species"
  ) +
  scale_color_manual(values = c(
    "Blue whale" = "#440154FF",
    "Fin whale" = "#3B528B"
  )) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.line = element_line(color = "black"),
    axis.ticks = element_line(color = "black"),
    legend.position = "right",
    legend.key = element_blank(),
    text = element_text(family = "sans"),
    plot.title = element_text(face = "bold", size = 18, hjust = 0.5)
  )

p

# Save at 400 DPI
ggsave("Figure 4_eDNA_prediction_plot.png", plot = p, width = 6, height = 4.5, dpi = 400)


####### END ########

