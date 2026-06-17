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

# ------------------------------------------------------------
# PART 1: Data import and preprocessing
# ------------------------------------------------------------

# Load data
EO1 <- read.csv("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Data/EO_Part1_FlightData.csv", sep = ";")

# Convert variables to factors
EO1$Sex <- factor(EO1$Sex)
EO1$State <- factor(EO1$State)
EO1$Food <- factor(EO1$Food, 
                   levels = c("Banana+Water", "Banana+Alcohol"),
                   labels = c("control diet", "experimental diet"))
EO1$Block <- factor(EO1$Block)
EO1$UniqueBlock <- factor(paste(EO1$Block, EO1$Sex))

# Remove 'Stock' individuals (N = 200 after filtering)
EO1 <- EO1[EO1$State != "Stock", ]

# Summarize sample sizes
EO1 %>%
  group_by(Sex, Food, State) %>%
  summarise(count = n())

# ------------------------------------------------------------
# PART 2: Data transformation
# ------------------------------------------------------------

# Feeding latency variable (log-transform due to skewed distribution)
hist(EO1$Feeding.Latency..s.)
EO1$Feeding.Latency..s. <- log(EO1$Feeding.Latency..s.)
hist(EO1$Feeding.Latency..s.)

# ------------------------------------------------------------
# PART 3: Model building and selection
# ------------------------------------------------------------

# Fit full model with 3-way interaction
modelLat1 <- glmmTMB(
  Feeding.Latency..s. ~ Sex * State * Food + (1 | Block) + (1 | Observer),
  family = gaussian, data = EO1
)

# Stepwise model reduction
modelLat2 <- update(modelLat1, . ~ . - Sex:State:Food)
modelLat3 <- update(modelLat2, . ~ . - Sex:State)
modelLat4 <- update(modelLat3, . ~ . - Sex:Food)
modelLat5 <- update(modelLat4, . ~ . - State:Food)

# Final model without interactions
modelLat5 <- glmmTMB(
  Feeding.Latency..s. ~ Sex + State + Food + (1 | Block) + (1 | Observer),
  family = gaussian, data = EO1
)

# ------------------------------------------------------------
# PART 4: Model evaluation
# ------------------------------------------------------------

# Summary and ANOVA
summary(modelLat5)
Anova(modelLat5, type = "III")

# Residual diagnostics
res <- simulateResiduals(modelLat5)
plot(res)
check_overdispersion(modelLat5)

# ------------------------------------------------------------
# PART 5: Estimated marginal means
# ------------------------------------------------------------

# Effect of Sex
modelLat5_Sex <- as.data.frame(emmeans(modelLat5, ~ Sex))
modelLat5_Sex$emmean_in_sec <- exp(modelLat5_Sex$emmean)
modelLat5_Sex$lower.CL__in_sec <- exp(modelLat5_Sex$lower.CL)
modelLat5_Sex$upper.CL__in_sec <- exp(modelLat5_Sex$upper.CL)

# Effect of State
modelLat5_State <- as.data.frame(emmeans(modelLat5, ~ State))
modelLat5_State$emmean_in_sec <- exp(modelLat5_State$emmean)
modelLat5_State$lower.CL__in_sec <- exp(modelLat5_State$lower.CL)
modelLat5_State$upper.CL__in_sec <- exp(modelLat5_State$upper.CL)

# Effect of Food
modelLat5_Food <- as.data.frame(emmeans(modelLat5, ~ Food))
modelLat5_Food$emmean_in_sec <- exp(modelLat5_Food$emmean)
modelLat5_Food$lower.CL__in_sec <- exp(modelLat5_Food$lower.CL)
modelLat5_Food$upper.CL__in_sec <- exp(modelLat5_Food$upper.CL)

# ------------------------------------------------------------
# PART 6: Plotting model predictions
# ------------------------------------------------------------

emm <- as.data.frame(emmeans(modelLat5, ~ Sex + State + Food))
emm$FoodState <- interaction(emm$Food, emm$State)
EO1$FoodState <- interaction(EO1$Food, EO1$State)
d <- 0.35

Lat5_plot <- ggplot(emm, aes(x = Food, y = emmean, group = interaction(Sex, State))) + 
  geom_quasirandom(data = EO1, 
                   aes(x = Food, y = Feeding.Latency..s., 
                   fill=FoodState, shape=Sex, color = Food),
                   width = 0.05, size = 1.5, alpha = 0.2, dodge.width = d) +
  geom_line(position = position_dodge(d), color = "gray40") + 
  geom_errorbar(aes(color = Food, ymin = lower.CL, ymax = upper.CL), 
                width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
  geom_point(aes(fill = FoodState, color = Food, shape = Sex), 
             position = position_dodge(d), size = 4, stroke = 0.75) +
  facet_wrap(~Sex, ncol = 2) + 
  scale_y_continuous(limits = c(2, 10), breaks = seq(2, 10, 2)) +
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
  ylab("Feeding latency (log-transformed, s)") +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = "grey10"),
    panel.grid = element_blank(),
    legend.position = "none",
    aspect.ratio = 1.5
  )

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Lat5_plot.jpeg", 
       plot = Lat5_plot, width = 7, height = 5, units = "in", dpi = 1000)


# ------------------------------------------------------------
# PART 7: Model comparison table (AICc and BIC)
# ------------------------------------------------------------

model_list <- list(
  modelLat1 = modelLat1,
  modelLat2 = modelLat2,
  modelLat3 = modelLat3,
  modelLat4 = modelLat4,
  modelLat5 = modelLat5
)

aic_table <- model.sel(model_list)
bic_values <- sapply(model_list[rownames(aic_table)], BIC)
delta_bic <- bic_values - min(bic_values)
bic_weights <- exp(-0.5 * delta_bic) / sum(exp(-0.5 * delta_bic))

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

final_table <- final_table[order(final_table$BIC), ]
final_table
