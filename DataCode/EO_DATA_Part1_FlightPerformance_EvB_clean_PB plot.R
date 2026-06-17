# Clean workspace
rm(list = ls(all = TRUE))

# Load required packages
library(lme4)        
library(glmmTMB)     
library(emmeans)     
library(ggplot2)     
library(ggbeeswarm)  
library(DHARMa)      
library(performance) 
library(dplyr)       
library(car) 
library(MuMIn)       

# ------------------------------------------------------------
# PART 1: Data import and preprocessing
# ------------------------------------------------------------

# Load data
EO1 <- read.csv("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Data/EO_Part1_FlightData.csv", sep = ";")
summary(EO1)

# Convert variables to factors
EO1$Sex <- factor(EO1$Sex)
EO1$State <- factor(EO1$State)
EO1$Food <- factor(EO1$Food, levels = c("Banana+Water", "Banana+Alcohol"),
                   labels = c("control diet", "experimental diet"))
EO1$Block <- factor(EO1$Block)
EO1$UniqueBlock <- factor(paste(EO1$Block, EO1$Sex))

# Remove 'Stock' individuals (N=200 after filtering)
EO1 <- EO1[EO1$State != "Stock", ]

# Confirm sample sizes
EO1 %>%
  group_by(Sex, Food, State, UniqueBlock) %>%
  summarise(count = n())

# Scale Flight taps to [0,1] and invert so low values = poor flight
EO1$Flight.test.taps.minute_scaled <- 1 - EO1$Flight.test.taps.minute. / 60

# Remove NAs
EO1 <- EO1 %>% filter(!is.na(Flight.test.taps.minute_scaled))

# Replace 0 values with 0.001 to avoid issues with beta regression
EO1$Flight.test.taps.minute_scaled[EO1$Flight.test.taps.minute_scaled == 0] <- 0.001

# ------------------------------------------------------------
# PART 2: Model building and selection
# ------------------------------------------------------------

# Fit full beta regression model with 3-way interaction
modelFlight1 <- glmmTMB(Flight.test.taps.minute_scaled ~ Sex * State * Food + (1 | Block) + (1 | Observer),
                        family = beta_family(), data = EO1)

# Stepwise model reduction removing interactions
modelFlight2 <- update(modelFlight1, . ~ . - Sex:State:Food)
modelFlight3 <- update(modelFlight2, . ~ . - State:Food)
modelFlight4 <- update(modelFlight3, . ~ . - Sex:State)
modelFlight5 <- update(modelFlight4, . ~ . - Sex:Food)

# Final model without interactions but with main effects
modelFlight5 <- glmmTMB(Flight.test.taps.minute_scaled ~ Sex + State + Food + (1 | Block) + (1 | Observer),
                        family = beta_family(), data = EO1)

# ------------------------------------------------------------
# PART 3: Model evaluation
# ------------------------------------------------------------

# Summary and ANOVA on final model
summary(modelFlight5)
Anova(modelFlight5, type = "III")

# Residual diagnostics
res <- simulateResiduals(modelFlight5)
plot(res)

# Test residual assumptions
testUniformity(res)
testDispersion(res)
testOutliers(res)
check_overdispersion(modelFlight5)

# ------------------------------------------------------------
# PART 4: Estimated marginal means and effect size calculations
# ------------------------------------------------------------

# Estimated marginal means for Sex
modelFlight5_Sex <- as.data.frame(emmeans(modelFlight5, ~ Sex), type = "response")

# Calculate mean flight bout duration per Sex
meanTapsF <- (1 - modelFlight5_Sex$response[1]) * 60
meanFlightBoutF <- 60 / meanTapsF

meanTapsM <- (1 - modelFlight5_Sex$response[2]) * 60
meanFlightBoutM <- 60 / meanTapsM

# Relative flight bout duration difference
meanFlightBoutM / meanFlightBoutF

# Estimated marginal means for Food
modelFlight5_Food <- as.data.frame(emmeans(modelFlight5, ~ Food), type = "response")

# Calculate mean flight bout duration per Food type
meanTapsA <- (1 - modelFlight5_Food$response[1]) * 60
meanFlightBoutA <- 60 / meanTapsA

meanTapsB <- (1 - modelFlight5_Food$response[2]) * 60
meanFlightBoutB <- 60 / meanTapsB

# Relative difference in flight bout duration for Alcohol diet
1 - (meanFlightBoutA / meanFlightBoutB)

# ------------------------------------------------------------
# PART 5: Plotting model predictions
# ------------------------------------------------------------

# Extract estimated marginal means for plotting (with interaction)
emm <- as.data.frame(emmeans(modelFlight5, ~ Sex + State + Food, type = "response"))
emm$FoodState <- interaction(emm$Food, emm$State)
EO1$FoodState <- interaction(EO1$Food, EO1$State)
d <- -0.35

Flight5_plot <- ggplot(emm, aes(x = Food, y = response, group = interaction(Sex, State))) +
  geom_quasirandom(data = EO1, aes(x = Food, y = Flight.test.taps.minute_scaled, 
                   fill=FoodState, shape=Sex, color = Food),
                   width = 0.05, size = 1.5, alpha = 0.2, dodge.width = d) +
  geom_line(position = position_dodge(d), color = "gray40") +
  geom_errorbar(aes(color = Food, ymin = asymp.LCL, ymax = asymp.UCL),
                width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
  geom_point(aes(fill = FoodState, color = Food, shape = Sex),
             position = position_dodge(d), size = 4, #FFDF96) +
  facet_wrap(~Sex, ncol = 2) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_shape_manual(values = c(21, 22)) +
  scale_fill_manual(values = c(
    "control diet.Mated" = "#5AAFB0",
    "control diet.Unmated" = "#A8D3D4",
    "experimental diet.Mated" = "#ffbf72",
    "experimental diet.Unmated" = "#FFDF96"
  )) +
  scale_color_manual(values = c(
    "control diet" = "#298c8c",
    "experimental diet" = "#f1a226"
  )) +
  ylab("Flight performance (scaled)") +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = "grey10"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    aspect.ratio = 1.5
  )

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Flight5_plot.jpeg",
       plot = Flight5_plot, width = 7, height = 5, units = "in", dpi = 1000)


Medium teal: #5AAFB0 | Light teal: #A8D3D4

Medium gold: #FFC97C | Light gold: #FFDF96

# Simpler plot averaging over State (non-significant)
emm_noState <- as.data.frame(emmeans(modelFlight5, ~ Sex + Food, type = "response"))

Flight5_plot2 <- ggplot(emm_noState, aes(x = Food, y = response, group = Sex)) +
  geom_quasirandom(data = EO1, aes(x = Food, y = Flight.test.taps.minute_scaled, color = Food),
                   width = 0.03, size = 1, alpha = 0.15, dodge.width = d) +
  geom_errorbar(aes(color = Food, ymin = asymp.LCL, ymax = asymp.UCL),
                width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
  geom_line(position = position_dodge(d), color = "gray40") +
  geom_point(aes(fill = Food, color = Food, shape = Sex),
             position = position_dodge(d), size = 3) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  scale_shape_manual(values = c(21, 23)) +
  scale_fill_manual(values = c(
    "control diet" = "#A6A6FF",
    "experimental diet" = "#D898B0"
  )) +
  scale_color_manual(values = c(
    "control diet" = "#4D4DFF",
    "experimental diet" = "#B03060"
  )) +
  ylab("Flight performance (scaled)") +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = "grey10"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    aspect.ratio = 1.5
  )

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Flight5_plot_no_state.jpeg",
       plot = Flight5_plot2, width = 7, height = 5, units = "in", dpi = 300)

# ------------------------------------------------------------
# PART 6: Model comparison table (AICc and BIC)
# ------------------------------------------------------------

model_list <- list(
  modelFlight1 = modelFlight1,
  modelFlight2 = modelFlight2,
  modelFlight3 = modelFlight3,
  modelFlight4 = modelFlight4,
  modelFlight5 = modelFlight5
)

# Model selection table using AICc
aic_table <- model.sel(model_list)

# Calculate BIC values and weights
bic_values <- sapply(model_list[rownames(aic_table)], BIC)
delta_bic <- bic_values - min(bic_values)
bic_weights <- exp(-0.5 * delta_bic) / sum(exp(-0.5 * delta_bic))

# Compile final comparison table
final_table <- data.frame(
  model = rownames(aic_table),
  df = aic_table$df,
  logLik = round(aic_table$logLik, 3),
  AICc = round(aic_table$AICc, 3),
  delta_AICc = round(aic_table$delta, 3),
  AICc_weight = round(aic_table$weight, 3),
  BIC = round(bic_values, 3),
  delta_BIC = round(delta_bic, 3),
  BIC_weight = round(bic_weights, 3)
)

# Order table by BIC
final_table <- final_table[order(final_table$BIC), ]

# View final comparison
print(final_table)
