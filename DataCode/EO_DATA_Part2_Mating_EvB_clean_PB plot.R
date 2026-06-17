rm(list = ls(all = TRUE))
library(lme4)        # for mixed models
library(glmmTMB)     # for more stable mixed models
library(emmeans)     # for estimated marginal means and post hoc
library(ggplot2)     # plotting
library(ggbeeswarm)  # plotting
library(DHARMa)      # testing if models are OK
library(performance) # testing if models are OK
library(dplyr)       # data frame wrangling
library(car)         # Anova testing
library(MuMIn)

#PART1: effect of alcohol on flight
EO2 <- read.csv("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Data/EO_Part2_MatingData.csv", sep = ";")

#convert categorical variables into factors
EO2$Sex <- factor(EO2$Sex)
EO2$State <- factor(EO2$State)
EO2$Block <- factor(EO2$Block)
EO2$Food <- factor(EO2$Food ,
                   levels = c("Banana+Water", "Banana+Alcohol"),     # order
                   labels = c("control diet", "experimental diet")) 
# DROP STOCK, now N=200
EO2 = EO2[EO2$State != "Dead", ]
# Confirm N per treatment => correct
EO2 %>% group_by(Food) %>% summarise(count = n())
EO2 %>% summarise(count = n())

# Convert to 1 (mated) and 0 (unmated)
EO2$State <- ifelse(EO2$State == "Mated", 1, 0)
colnames(EO2)[6] = "Time"
colnames(EO2)[7] = "Age"
EO2$Age = as.numeric(gsub(",", ".", EO2$Age))
EO2$Age 
EO2$Food <- factor(EO2$Food)
EO2$Time = as.numeric(EO2$Time*60) # in seconds

# Correct for time is 120
A = 120*60 # in seconds
EO2 <- EO2 %>% mutate(Time = ifelse(is.na(Time) | Time > A, A, Time))
EO2 <- EO2 %>% mutate(State = ifelse(is.na(Time) | Time > (A-0.01), 0, State))

# New observer variable
EO2 <- EO2 %>% group_by(Block) %>%  mutate(
    Observer_combined = ifelse(n_distinct(Observer) > 1, "both", as.character(Observer))) %>% ungroup()
# Check
EO2 %>% summarise(count = sum(!is.na(ID)))

# Linear mixed model (with Block and Observer as a random effect) - you start with a full model with all interactions between fixed factors. 
modelSuccess1 <- glmmTMB(State ~ Age * Food + (1 | Block)  + (1 | Observer_combined), family = binomial, data = EO2)
Anova(modelSuccess1, type = "III")


# Check residuals
res <- simulateResiduals(modelSuccess1)
plot(res)
# Check overdispersion if you have a family that is NOT gaussian.
testDispersion(res)      # over- or underdispersion
testZeroInflation(res) 

# Get emmeans and contrast for Age=4 and Age=10
emm <- emmeans(modelSuccess1, ~ Food | Age, at = list(Age = c(4,10)), type = "response")
temp = as.data.frame(contrast(emm, method = "pairwise"))
temp
emm = as.data.frame(emm)

# Get predicted curves for total range of ages used. 
age_seq <- seq(4, 10, length.out = 100)  # smooth line over age
food_levels <- unique(EO2$Food)
newdata <- expand.grid(Age = age_seq,Food = food_levels)
preds <- predict(modelSuccess1, newdata = newdata, type = "link", se.fit = TRUE, re.form = NA)
# Add predicted probabilities and confidence intervals
newdata$fit <- plogis(preds$fit)
newdata$lower <- plogis(preds$fit - 1.96 * preds$se.fit)
newdata$upper <- plogis(preds$fit + 1.96 * preds$se.fit)

# Jitter state values for plotting.
EO2 <- EO2 %>% mutate(State_jittered = State + ifelse(Food == "control diet", -0.015, 0.015))

d = -0.5
ggplot(emm, aes(x = Age, y = prob, color = Food, fill = Food)) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL),
                  width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
  geom_line(data = newdata, aes(x = Age, y = fit, color = Food), position = position_dodge(d), width = 0.4, size = 0.75, alpha = 0.5) + 
  geom_quasirandom(data = EO2, aes(x = Age, y = State_jittered, color = Food), width = 0.4, size = 2, alpha = 0.2, shape = 22) +
  # Main summary dots: fill by Food:State, color by Food
  geom_point(aes(fill = Food, color = Food), position = position_dodge(d), stroke = 0.75, size = 4, shape = 22) +
  
  #  geom_point(position = position_dodge(d), size = 2) +
#  geom_line(size = 1) +
  geom_ribbon(data = newdata, aes(x = Age, y = fit, ymin = lower, ymax = upper), position = position_dodge(d), alpha = 0.2, color = NA) +
#  theme_minimal() +
  # Color outline by Food (2 values)
  scale_color_manual(values = c(
    "control diet" = "#298c8c",
    "experimental diet" = "#f1a226"
  )) +
  scale_fill_manual(values = c(
    "control diet" = "#A8D3D4",
    "experimental diet" = "#FFDF96"
  )) +
  ylab("Probability of mating (in 2h)") +
  xlab("The error bars include variability introduced by random effects in the model.") +
  scale_x_continuous(limits = c(3.5,10.5), breaks=seq(4, 10, 1)) +
  scale_y_continuous(limits = c(-0.02,1.02), breaks=seq(0, 1, 0.2)) +
  theme(aspect.ratio = 0.8) + 
#  theme(axis.title.x = element_blank()) +
#  theme(strip.background = element_rect(fill = "white", colour = NA)) +  
  theme(panel.background = element_rect(fill = "white", colour = "grey10")) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  theme(legend.position = "bottom")

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Success1_plot.jpeg", width = 7, height = 5, units = "in", dpi = 1000)


#--------------------------------

EO2_success <- EO2 %>% filter(State == 1)
hist(EO2_success$Time)
# Linear mixed model (with Block and Observer as a random effect) - you start with a full model with all interactions between fixed factors. 
modelTime1 <- glmmTMB(Time ~ Age * Food + (1 | Block)  + (1 | Observer_combined), family = Gamma(link = "log"), data = EO2_success)
modelTime2 <- glmmTMB(Time ~ Age + Food + (1 | Block)  + (1 | Observer_combined), family = Gamma(link = "log"), data = EO2_success)

Anova(modelTime2, type = "III")
summary(modelTime2)

# Check residuals
res <- simulateResiduals(modelTime2)
plot(res)


modelTime2_Food = as.data.frame(emmeans(modelTime2, ~ Food), type = "response")
(modelTime2_Food$response[2] - modelTime2_Food$response[1]) / 60 # difference in mean mating latency in minutes


# To make a plot of the model output
emm <- emmeans(modelTime2, ~ Age + Food)
emm <- as.data.frame(emm)


Time_plot <- ggplot(emm, aes(x = Food, y = emmean)) + 
  # Raw data: color by Food only
  geom_line(aes(group = 1), color = "gray40") + 
  geom_quasirandom(data = EO2_success, 
                   aes(x = Food, y =log(Time), color = Food, fill=Food), 
                   width = 0.06, size = 1.5, alpha = 0.2, dodge.width = d, shape =22) +
    # Error bars
  geom_errorbar(aes(color = Food, ymin = asymp.LCL, ymax = asymp.UCL), 
                width = 0.01, linewidth = 0.75, position = position_dodge(d)) +
 # Lines
 # geom_line(position = position_dodge(d), color = "gray40") + 
  
  # Main summary dots: fill by Food:State, color by Food
  geom_point(aes(fill = Food, color = Food), 
             position = position_dodge(d), shape = 22, size = 4, stroke = 0.75) +
  
  # Facet and theme
  scale_y_continuous(limits = c(6,9), breaks=seq(6, 9, 1)) +
  theme(aspect.ratio = 1.5) +
  scale_fill_manual(values = c(
    "control diet" = "#A8D3D4",
    "experimental diet" = "#FFDF96"
  )) +
  scale_color_manual(values = c(
    "control diet" = "#298c8c",
    "experimental diet" = "#f1a226"
  )) +
  ylab("Mating latency (log-transformed, s)") +
  theme(
    axis.title.x = element_blank(),
    strip.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = "grey10"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  )

Time_plot

ggsave("D:/Dropbox/_C3EC Lisboa/VDS Beldade/BSc EO/Behavioural Ecology manuscript/Figures/Time_plot.jpeg", plot = Time_plot, width = 7, height = 5, units = "in", dpi = 1000)
