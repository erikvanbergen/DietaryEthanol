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

# Convert variables to factors
EO1$Sex <- factor(EO1$Sex)
EO1$State <- factor(EO1$State)
EO1$Food <- factor(EO1$Food, levels = c("Banana+Water", "Banana+Alcohol"), 
                   labels = c("control diet", "experimental diet"))
EO1$Block <- factor(EO1$Block)
EO1$UniqueBlock <- factor(paste(EO1$Block, EO1$Sex))

# Remove 'Stock' individuals (N = 200 after filtering)
EO1 <- EO1[EO1$State != "Stock", ]

# Summarize sample sizes
EO1 %>%
  group_by(Sex, Food, State, UniqueBlock) %>%
  summarise(count = n())

# ------------------------------------------------------------
# PART 2: Model building and selection
# ------------------------------------------------------------

# Fit full model with 3-way interaction
modelFeed1 <- glmmTMB(
  Total.Feeding.Time..s. ~ Sex * State * Food + (1 | Block) + (1 | Observer), 
  family = Gamma(link = "log"), data = EO1
)

# Stepwise model reduction
modelFeed2 <- update(modelFeed1, . ~ . - Sex:State:Food)
modelFeed3 <- update(modelFeed2, . ~ . - Sex:Food)
modelFeed4 <- update(modelFeed3, . ~ . - State:Food)
modelFeed5 <- update(modelFeed4, . ~ . - Sex:State)

# Final model without interactions
modelFeed5 <- glmmTMB(
  Total.Feeding.Time..s. ~ Sex + State + Food + (1 | Block) + (1 | Observer), 
  family = Gamma(link = "log"), data = EO1
)

# ------------------------------------------------------------
# PART 3: Model evaluation
# ------------------------------------------------------------

# Summary and ANOVA
summary(modelFeed5)
Anova(modelFeed5, type = "III")

# Residual diagnostics
res <- simulateResiduals(modelFeed5)
plot(res)
check_overdispersion(modelFeed5)

# ------------------------------------------------------------
# PART 4: Estimated marginal means
# ------------------------------------------------------------

# By Sex
modelFeed5_Sex <- as.data.frame(emmeans(modelFeed5, ~ Sex), type = "response")

# By Food
modelFeed5_Food <- as.data.frame(emmeans(modelFeed5, ~ Food), type = "response")

# ------------------------------------------------------------
# PART 5: Plotting model predictions
# ------------------------------------------------------------

# Estimated means for interaction plot
emm <- as.data.frame(emmeans(modelFeed5, ~ Sex + State + Food))
emm$FoodState <- interaction(emm$Food, emm$State)
EO1$FoodState <- interaction(EO1$Food, EO1$State)
d <- 0.35

Food5_plot <- ggplot(emm, aes(x = Food, y = emmean, group = interaction(Sex, State))) + 
  geom_quasirandom(data = EO1, 
                   aes(x = Food, y = log(Total.Feeding.Time..s.), 
                   fill=FoodState, shape=Sex, color = Food),
                   width = 0.05, size = 1.5, alpha = 0.2, dodge.width = d) +
  geom_line(position = position_dodge(d), color = "gray40") + 
  geom_errorbar(aes(color = Food, ymin = asymp.LCL, ymax = asymp.UCL), 
                width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
  geom_point(aes(fill = FoodState, color = Food, shape = Sex), 
             position = position_dodge(d), size = 4, stroke = 0.75) +
  facet_wrap(~Sex, ncol = 2) + 
  scale_y_continuous(limits = c(6, 10), breaks = seq(6, 10, 1)) +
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
  ylab("Feeding time (log-transformed, s)") +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = "grey10"),
    panel.grid = element_blank(),
    legend.position = "none",
    aspect.ratio = 1.5
  )

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Food5_plot.jpeg", 
       plot = Food5_plot, width = 7, height = 5, units = "in", dpi = 1000)

# Simpler plot averaging over State (non-significant)
emm <- as.data.frame(emmeans(modelFeed5, ~ Sex + Food))

Food5_plot <- ggplot(emm, aes(x = Food, y = emmean, group = Sex)) + 
  geom_quasirandom(data = EO1, 
                   aes(x = Food, y = log(Total.Feeding.Time..s.), color = Food), 
                   width = 0.03, size = 1, alpha = 0.15, dodge.width = d) +
  geom_errorbar(aes(color = Food, ymin = asymp.LCL, ymax = asymp.UCL), 
                width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
  geom_line(position = position_dodge(d), color = "gray40") + 
  geom_point(aes(fill = Food, color = Food, shape = Sex), 
             position = position_dodge(d), size = 3) +
  scale_y_continuous(limits = c(6, 10), breaks = seq(6, 10, 1)) +
  scale_shape_manual(values = c(21, 23)) +
  scale_color_manual(values = c(
    "control diet" = "#4D4DFF",
    "experimental diet" = "#B03060"
  )) +
  scale_fill_manual(values = c(
    "control diet" = "#A6A6FF",
    "experimental diet" = "#D898B0"
  )) +
  ylab("Feeding time (log-transformed, s)") +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = "grey10"),
    panel.grid = element_blank(),
    legend.position = "none",
    aspect.ratio = 1.5
  )

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Food5_plot_no_state.jpeg", 
       plot = Food5_plot, width = 7, height = 5, units = "in", dpi = 300)

# ------------------------------------------------------------
# PART 6: Model comparison table (AICc and BIC)
# ------------------------------------------------------------

model_list <- list(
  modelFeed1 = modelFeed1,
  modelFeed2 = modelFeed2,
  modelFeed3 = modelFeed3,
  modelFeed4 = modelFeed4,
  modelFeed5 = modelFeed5
)

aic_table <- model.sel(model_list)
bic_values <- sapply(model_list[rownames(aic_table)], BIC)
delta_bic <- bic_values - min(bic_values)
bic_weights <- exp(-0.5 * delta_bic) / sum(exp(-0.5 * delta_bic))

# Combine into final table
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

# Sort and print
final_table <- final_table
