## R code to accompany "An evaluation of the distance at which direct ecological effects of released pheasants extend beyond their release sites"
## Base code for analysis of ecological effects of released gamebirds at different distances from pens based on GWCT data 
## Latest version 14 October 2025

install.packages("lme4")
install.packages("Matrix")
install.packages("car")
install.packages("lattice")
install.packages("emmeans")
install.packages("ggplot2")
install.packages("glmmTMB")
install.packages("DHARMa")
install.packages("knitr")
install.packages("kableExtra")

library(lme4)
library(car)
library(lattice)
library(Matrix)
library(emmeans)
library(ggplot2)
library(glmmTMB)
library(DHARMa)
library(knitr)
library(kableExtra)

citation("DHARMa")
citation("glmmTMB")
citation("emmeans")
citation()




setwd("C:\\Users\\jrm208\\OneDrive - University of Exeter\\NE_GWCT")


## Q1 1)	Do the numbers of gamebirds detected differ depending on distance from release sites?


master1<-read.csv("pheasant_presence_surveys.csv")


levels(master1$all_season_point)
is.factor(master1$all_season_point)
master1$all_season_point<-factor(master1$all_season_point, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))

levels(master1$season)
is.factor(master1$season)
master1$season<-factor(master1$season, labels = c("Winter", "Summer")) 

master1

model1<-glmmTMB(pheas_count_noNA ~ all_season_point * season + (1|all_season_site), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = nbinom2(link = "log"),
                data = master1)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")


# EMM for Distance Categories

# Get the estimated marginal means for the interaction
emm <- emmeans(model1, ~ all_season_point * season, type = "response")
emm
# Convert the emmeans object to a data frame for plotting
emm_df <- as.data.frame(emm)

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ all_season_point, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

#Figure 1
# Create the bar and whisker plot


ggplot(emm_df, aes(x = all_season_point, y = response, fill = season)) +
  geom_bar(stat = "identity", position = position_dodge()) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), 
                position = position_dodge(0.9), width = 0.25) +
  geom_hline(yintercept = 0, color = "black") +  # Draw x-axis at y = 0
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +  # Remove extra space below bars
  labs(x = "Distance from release pen", y = "Estimated mean number of \n pheasants counted") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_line(),
    axis.line = element_line(),
    axis.title.x = element_text(size = 36),  # Increase x-axis label font size
    axis.title.y = element_text(size = 36),
    axis.text.x = element_text(size = 24),   # Tick label font size
    axis.text.y = element_text(size = 24)
  )


######################## 2) Soil Nutrient Analyses ###############################
master <- read.csv("soil_nutrients.csv")
levels(master$dist_cat)
is.factor(master$dist_cat)
master$dist_cat<-factor(master$dist_cat, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))
masterN <- master [ -c(1,2)]

#expolore how raw nutrient data is intercorrelated
master.corr <- cor(masterN, use = "pairwise.complete.obs")
library(corrplot)

corrplot(master.corr)

## So only need to use single NO3, P & K measure 

# 2a) NITRATES

## NO3 ## GOOD MODEL
##model2<-glmmTMB(NO3 ~ dist_cat +(dist_cat|site), 
##                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
##                family = gaussian(link = "identity"),
##                data = master)

model1<-glmmTMB(NO3 ~ dist_cat +(1|site), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = gaussian(link = "identity"),
                data = master)

##anova(model1,model2) ## Including random slopes DOESN'T improve model fit

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ dist_cat, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ dist_cat, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


# Exploratory Figure

# Create the plot
ggplot(emm_df, aes(x = dist_cat, y = emmean)) +
  geom_point(size = 10) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  labs(       x = "Distance from pen",
              y = "Estimated marginal mean nitrate \nsample extracted (mg/l)") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  # Removed gridlines
    axis.ticks = element_line(),   # Added tick marks
    axis.line = element_line()     # Added axes borders
  )


# 2b) PHOSPHATES

## P_cont_in_soil ## GOOD MODEL
model1<-glmmTMB(P_cont_in_soil ~ dist_cat +(1|site), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = gaussian(link = "identity"),
                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ dist_cat, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ dist_cat, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


# EXploratory Figure 

# Create the plot
ggplot(emm_df, aes(x = dist_cat, y = emmean)) +
  geom_point(size = 10) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  labs(       x = "Distance from pen",
              y = "Estimated marginal mean phosphate \n content in soil (mg/g)") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  # Removed gridlines
    axis.ticks = element_line(),   # Added tick marks
    axis.line = element_line()     # Added axes borders
  )


# 2c) POTASSIUM

## K_cont ## GOOD MODEL
model1<-glmmTMB(K_cont ~ dist_cat +(1|site), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = gaussian(link = "identity"),
                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ dist_cat, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ dist_cat, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


# EXploratory Figure
# Create the plot
ggplot(emm_df, aes(x = dist_cat, y = emmean)) +
  geom_point(size = 10) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
  labs(       x = "Distance from pen",
              y = "Estimated marginal mean potassium \n content in soil (mg/g)") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  # Removed gridlines
    axis.ticks = element_line(),   # Added tick marks
    axis.line = element_line()     # Added axes borders
  )




##########################  Physical Damage Analysis  ############################

# 3) IS there more bare ground

master<-read.csv("ground_flora_surveys.csv")
master

##veg_structure_sum - DV of interest. Sum of all 0-2 assessments at 5 different height bands. Count data
##tot_dead_wood - DV of interest. Conversion of DAFOR score for dead wood abundance. Count data
##sum of decay - DV of interest. Sum of all 1-5 decay scores on up t 3 pieces of wood. Count data
##count_pecked - DV of interest. NUmber of pieces of dead wood pecked 0-3. Count data
##bare_ground - DV of interest. Conversion of DAFOR scores for bare ground in 1m quadrats
##AWI_score - DV of interest. Conversion and summation of DAFOR scores for species found in 1m quadrats described as Ancient Woodland Indicators by Rufus in email of 16/12/24  
##weed_score- DV of interest. Conversion and summation of DAFOR scores for species founbd in quadrats described as weeds by Rufus in email of 16/12/24

##Trans_Dist - Ordinal Fixed factor of interest A-E with 1 being closest, 5 being "control"
##Cat_Trans_Dist - Categorical Fixed factor of interest A-E with A being closest, E being "control"

##Site - Random factor - survey site ID
##sample_point - Random factor - 1 of 5 sample plots at each transect point - included as a repeated measure at each site

levels(master$Cat_Trans_Dist)
is.factor(master$Cat_Trans_Dist)
master$Cat_Trans_Dist<-factor(master$Cat_Trans_Dist, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))

# bare_ground ##GOOD MODEL
model1<-glmmTMB(bare_ground ~Cat_Trans_Dist + (1|Site), 
                ziformula = ~Cat_Trans_Dist,  # if zero-inflated, set as ziformual = ., otherwise set to 0
                #ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = nbinom2(link = "log"),
                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ Cat_Trans_Dist, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ Cat_Trans_Dist, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


# Exploratory Figure
# Create the plot
ggplot(emm_df, aes(x = Cat_Trans_Dist, y = response)) +
  geom_point(size = 10) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  labs(       x = "Distance from pen",
              y = "Coverage of quadrat by bare ground") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  # Removed gridlines
    axis.ticks = element_line(),   # Added tick marks
    axis.line = element_line()     # Added axes borders
  )

## 4)	Does the presence of germinating seedlings and saplings differ depending on distance from release sites?

master<-read.csv("ground_flora_CSRN_quadrat_level.csv")

#Site_Code = Site ID
#Survey_Point = distance from pen
#Sample_Point = quadrat number
#Sapling_Presence = were any "saplings" present in the quadrat Y/N
#N_Score = Ellenberg's N score

levels(master$Survey_Point)
is.factor(master$Survey_Point)
master$Survey_Point<-factor(master$Survey_Point, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))

# Sapling_Presence #GOOD MODEL
model1<-glmmTMB(Sapling_Presence ~ Survey_Point +(1|Site_Code), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = binomial(link = "logit"),
                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ Survey_Point, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ Survey_Point, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


# Figure 2

# Create the plot

ggplot(emm_df, aes(x = Survey_Point, y = prob)) +
  geom_point(size = 10) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +  # avoid padding below 0
  labs(
    x = "Distance from pen",
    y = "Probability of detecting germinating \nseedlings or saplings in a quadrat"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),
    axis.ticks = element_line(),
    axis.line = element_line(),
    axis.title.x = element_text(size = 36),  # Increase x-axis label font size
    axis.title.y = element_text(size = 36),
    axis.text.x = element_text(size = 24),   # Tick label font size
    axis.text.y = element_text(size = 24)
  )

## 5)	Does the availability of decayed wood differ depending on distance from release sites?
  
  master<-read.csv("ground_flora_surveys.csv")
  master
  
  ##veg_structure_sum - DV of interest. Sum of all 0-2 assessments at 5 different height bands. Count data
  ##tot_dead_wood - DV of interest. Conversion of DAFOR score for dead wood abundance. Count data
  ##sum of decay - DV of interest. Sum of all 1-5 decay scores on up t 3 pieces of wood. Count data
  ##count_pecked - DV of interest. NUmber of pieces of dead wood pecked 0-3. Count data
  ##bare_ground - DV of interest. Conversion of DAFOR scores for bare ground in 1m quadrats
  ##AWI_score - DV of interest. Conversion and summation of DAFOR scores for species found in 1m quadrats described as Ancient Woodland Indicators by Rufus in email of 16/12/24  
  ##weed_score- DV of interest. Conversion and summation of DAFOR scores for species founbd in quadrats described as weeds by Rufus in email of 16/12/24
  
  ##Trans_Dist - Ordinal Fixed factor of interest A-E with 1 being closest, 5 being "control"
  ##Cat_Trans_Dist - Categorical Fixed factor of interest A-E with A being closest, E being "control"
  
  ##Site - Random factor - survey site ID
  ##sample_point - Random factor - 1 of 5 sample plots at each transect point - included as a repeated measure at each site
  
  levels(master$Cat_Trans_Dist)
  is.factor(master$Cat_Trans_Dist)
  master$Cat_Trans_Dist<-factor(master$Cat_Trans_Dist, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))
  
  # Can't fit a Gamma distribution to measures including zeros so add small +ve value
  master$vol_of_decay1 <- master$vol_of_decay + 1
  
  
  #vol_of_decay ## GOOD MODEL
  model1<-glmmTMB(vol_of_decay1 ~Cat_Trans_Dist + (1|Site), 
                  ziformula = ~Cat_Trans_Dist,  # if zero-inflated, set as ziformual = ., otherwise set to 0
                  #ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                  family = Gamma(link = "log"),
                  #family = nbinom2(link = "log"),
                  data = master)
  
  # test for zero-inflation using DHARMa
  simulationOutput <- simulateResiduals(fittedModel = model1)
  
  # testing zero inflation
  testZeroInflation(simulationOutput)
  
  # Dispersion test - for details see ?testDispersion
  testDispersion(simulationOutput) # tests under and overdispersion
  
  # Visual inspection of model
  # i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
  plot(simulationOutput, quantreg = TRUE)
  
  summary(model1)
  car::Anova(model1)
  coef(model1)
  drop1(model1, test = "Chi")
  
  # Get the summary of the model
  model_summary <- summary(model1)
  
  # Extract coefficients and their statistics
  mod1 <- as.data.frame(model_summary$coefficients$cond)
  colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  mod1
  
  # Create a formatted table
  kable((mod1), format = "markdown", digits = 2) %>%
    kable_styling(latex_options = "scale_down")
  
  # EMM for Distance Categories
  
  # Perform pairwise comparisons: Adjust p-values using the Tukey method
  emmeans_result_adjusted <- emmeans(model1, pairwise ~ Cat_Trans_Dist, adjust = "tukey")
  
  # Display the adjusted pairwise comparisons
  emmeans_result_adjusted$contrasts
  
  # Calculate and display EMMs
  emms <- emmeans(model1, ~ Cat_Trans_Dist, type = "response")
  summary(emms)
  
  # Extract data for plotting
  emm_df <- as.data.frame(emms)
  
  
  # Figure 3
  
  # Create the plot
  
  ggplot(emm_df, aes(x = Cat_Trans_Dist, y = response)) +
    geom_point(size = 10) +
    geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
    geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +  # avoid padding below 0
    labs(
      x = "Distance from pen",
      y = "Availability of more decayed wood \n(level of decay x abundance score)"
    ) +
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),
      axis.ticks = element_line(),
      axis.line = element_line(),
      axis.title.x = element_text(size = 36),  # Increase x-axis label font size
      axis.title.y = element_text(size = 36),
      axis.text.x = element_text(size = 24),   # Tick label font size
      axis.text.y = element_text(size = 24)
    )
  

  ## 4)	Does the average plant community N sensitivity in a quadrat differ depending on distance from release sites?
  
  master<-read.csv("ground_flora_CSRN_quadrat_level.csv")
  
  #Site_Code = Site ID
  #Survey_Point = distance from pen
  #Sample_Point = quadrat number
  #Sapling_Presence = were any "saplings" present in the quadrat Y/N
  #N_Score = Ellenberg's N score
  
  levels(master$Survey_Point)
  is.factor(master$Survey_Point)
  master$Survey_Point<-factor(master$Survey_Point, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))
  
  
  # N_Score ##GOOD MODEL
  model1<-glmmTMB(N_Score ~ Survey_Point +(1|Site_Code), 
                  ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                  family = gaussian(link = "identity"),
                  data = master)
  
  
  # test for zero-inflation using DHARMa
  simulationOutput <- simulateResiduals(fittedModel = model1)
  
  # testing zero inflation
  testZeroInflation(simulationOutput)
  
  # Dispersion test - for details see ?testDispersion
  testDispersion(simulationOutput) # tests under and overdispersion
  
  # Visual inspection of model
  # i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
  plot(simulationOutput, quantreg = TRUE)
  
  summary(model1)
  car::Anova(model1)
  coef(model1)
  drop1(model1, test = "Chi")
  
  # Get the summary of the model
  model_summary <- summary(model1)
  
  # Extract coefficients and their statistics
  mod1 <- as.data.frame(model_summary$coefficients$cond)
  colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  mod1
  
  # Create a formatted table
  kable((mod1), format = "markdown", digits = 2) %>%
    kable_styling(latex_options = "scale_down")
  
  # EMM for Distance Categories
  
  # Perform pairwise comparisons: Adjust p-values using the Tukey method
  emmeans_result_adjusted <- emmeans(model1, pairwise ~ Survey_Point, adjust = "tukey")
  
  # Display the adjusted pairwise comparisons
  emmeans_result_adjusted$contrasts
  
  # Calculate and display EMMs
  emms <- emmeans(model1, ~ Survey_Point, type = "response")
  summary(emms)
  
  # Extract data for plotting
  emm_df <- as.data.frame(emms)
  
  
  # Figure 4
  
  # Create the plot
  ggplot(emm_df, aes(x = Survey_Point, y = emmean)) +
    geom_point(size = 10) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.2) +
    geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + 
    
    labs(       x = "Distance from pen",
                y = "Mean Ellenberg's N \nscore for plants in a quadrat") +
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),  # Removed gridlines
      axis.ticks = element_line(),   # Added tick marks
      axis.line = element_line(),
      axis.title.x = element_text(size = 36),  # Increase x-axis label font size
      axis.title.y = element_text(size = 36),
      axis.text.x = element_text(size = 24),   # Tick label font size
      axis.text.y = element_text(size = 24)# Added axes borders
    )
  
  ## 7)	Does the coverage of Ancient Woodland Indicator species differ with distance from pen?
  
  
  master<-read.csv("ground_flora_surveys.csv")
  master
  
  ##AWI_score - DV of interest. Conversion and summation of DAFOR scores for species found in 1m quadrats described as Ancient Woodland Indicators by Rufus in email of 16/12/24  
  ##weed_score- DV of interest. Conversion and summation of DAFOR scores for species founbd in quadrats described as weeds by Rufus in email of 16/12/24
  
  ##Trans_Dist - Ordinal Fixed factor of interest A-E with 1 being closest, 5 being "control"
  ##Cat_Trans_Dist - Categorical Fixed factor of interest A-E with A being closest, E being "control"
  
  ##Site - Random factor - survey site ID
  ##sample_point - Random factor - 1 of 5 sample plots at each transect point - included as a repeated measure at each site
  
  levels(master$Cat_Trans_Dist)
  is.factor(master$Cat_Trans_Dist)
  master$Cat_Trans_Dist<-factor(master$Cat_Trans_Dist, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))
  
  # AWI_score ##GOOD MODEL
  model1<-glmmTMB(AWI_score ~Cat_Trans_Dist + (1|Site), 
                  ziformula = ~Cat_Trans_Dist,  # if zero-inflated, set as ziformual = ., otherwise set to 0
                  #ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                  family = nbinom2(link = "log"),
                  data = master)
  
  
  # test for zero-inflation using DHARMa
  simulationOutput <- simulateResiduals(fittedModel = model1)
  
  # testing zero inflation
  testZeroInflation(simulationOutput)
  
  # Dispersion test - for details see ?testDispersion
  testDispersion(simulationOutput) # tests under and overdispersion
  
  # Visual inspection of model
  # i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
  plot(simulationOutput, quantreg = TRUE)
  
  summary(model1)
  car::Anova(model1)
  coef(model1)
  drop1(model1, test = "Chi")
  
  # Get the summary of the model
  model_summary <- summary(model1)
  
  # Extract coefficients and their statistics
  mod1 <- as.data.frame(model_summary$coefficients$cond)
  colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  mod1
  
  # Create a formatted table
  kable((mod1), format = "markdown", digits = 2) %>%
    kable_styling(latex_options = "scale_down")
  
  # EMM for Distance Categories
  
  # Perform pairwise comparisons: Adjust p-values using the Tukey method
  emmeans_result_adjusted <- emmeans(model1, pairwise ~ Cat_Trans_Dist, adjust = "tukey")
  
  # Display the adjusted pairwise comparisons
  emmeans_result_adjusted$contrasts
  
  # Calculate and display EMMs
  emms <- emmeans(model1, ~ Cat_Trans_Dist, type = "response")
  summary(emms)
  
  # Extract data for plotting
  emm_df <- as.data.frame(emms)
  
  
  # Exploratory Figure 
  
  # Create the plot
  ggplot(emm_df, aes(x = Cat_Trans_Dist, y = response)) +
    geom_point(size = 10) +
    geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
    labs(       x = "Distance from pen",
                y = "Abundance score for AWI species \nrecorded in a quadrat") +
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),  # Removed gridlines
      axis.ticks = element_line(),   # Added tick marks
      axis.line = element_line()     # Added axes borders
    )
  
  
  # 8)	Does the abundance of weed species plants differ with distance from pen?
  
  # Weed_score ##GOOD MODEL
  model1<-glmmTMB(weed_score ~Cat_Trans_Dist + (1|Site), 
                  #ziformula = ~Cat_Trans_Dist,  # if zero-inflated, set as ziformual = ., otherwise set to 0
                  ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                  #family = gaussian(link = "identity"),
                  family = nbinom2(link = "log"),
                  data = master)
  
  # test for zero-inflation using DHARMa
  simulationOutput <- simulateResiduals(fittedModel = model1)
  
  # testing zero inflation
  testZeroInflation(simulationOutput)
  
  # Dispersion test - for details see ?testDispersion
  testDispersion(simulationOutput) # tests under and overdispersion
  
  # Visual inspection of model
  # i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
  plot(simulationOutput, quantreg = TRUE)
  
  summary(model1)
  car::Anova(model1)
  coef(model1)
  drop1(model1, test = "Chi")
  
  # Get the summary of the model
  model_summary <- summary(model1)
  
  # Extract coefficients and their statistics
  mod1 <- as.data.frame(model_summary$coefficients$cond)
  colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  mod1
  
  # Create a formatted table
  kable((mod1), format = "markdown", digits = 2) %>%
    kable_styling(latex_options = "scale_down")
  
  # EMM for Distance Categories
  
  # Perform pairwise comparisons: Adjust p-values using the Tukey method
  emmeans_result_adjusted <- emmeans(model1, pairwise ~ Cat_Trans_Dist, adjust = "tukey")
  
  # Display the adjusted pairwise comparisons
  emmeans_result_adjusted$contrasts
  
  # Calculate and display EMMs
  emms <- emmeans(model1, ~ Cat_Trans_Dist, type = "response")
  summary(emms)
  
  # Extract data for plotting
  emm_df <- as.data.frame(emms)
  
  
  # Figure 5
  
  # Create the plot
  ggplot(emm_df, aes(x = Cat_Trans_Dist, y = response)) +
    geom_point(size = 10) +
    geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
    geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    
    labs(       x = "Distance from pen",
                y = "Abundance score for weed species \nrecorded in a quadrat") +
    theme_minimal(base_size = 20) +
    theme(
      panel.grid = element_blank(),  # Removed gridlines
      axis.ticks = element_line(),   # Added tick marks
      axis.line = element_line(),     # Added axes borders
      axis.title.x = element_text(size = 36),  # Increase x-axis label font size
      axis.title.y = element_text(size = 36),
      axis.text.x = element_text(size = 24),   # Tick label font size
      axis.text.y = element_text(size = 24)
    )
  

## Q9)	Does the total number of species of vascular plants differ with distance from pen?
master<-read.csv("ground_flora_CSRN_quadrat_level.csv")

#Site_Code = Site ID
#Survey_Point = distance from pen
#Sample_Point = quadrat number
#Sapling_Presence = were any "saplings" present in the quadrat Y/N
#N_Score = Ellenberg's N score

levels(master$Survey_Point)
is.factor(master$Survey_Point)
master$Survey_Point<-factor(master$Survey_Point, labels = c("10m", "100m", "250m", "500m", "1000m (Control)"))


# Unique_Species_Count ##GOOD MODEL
model1<-glmmTMB(Unique_Species_Count ~ Survey_Point +(1|Site_Code), 
                ziformula = ~0,  # if zero-inflated, set as ziformual = ., otherwise set to 0 
                family = poisson(link = "log"),
                data = master)

# test for zero-inflation using DHARMa
simulationOutput <- simulateResiduals(fittedModel = model1)

# testing zero inflation
testZeroInflation(simulationOutput)

# Dispersion test - for details see ?testDispersion
testDispersion(simulationOutput) # tests under and overdispersion

# Visual inspection of model
# i) KS test ii) Dispersion test iii) Outlier test iv) quantile test
plot(simulationOutput, quantreg = TRUE)

summary(model1)
car::Anova(model1)
coef(model1)
drop1(model1, test = "Chi")

# Get the summary of the model
model_summary <- summary(model1)

# Extract coefficients and their statistics
mod1 <- as.data.frame(model_summary$coefficients$cond)
colnames(mod1) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
mod1

# Create a formatted table
kable((mod1), format = "markdown", digits = 2) %>%
  kable_styling(latex_options = "scale_down")

# EMM for Distance Categories

# Perform pairwise comparisons: Adjust p-values using the Tukey method
emmeans_result_adjusted <- emmeans(model1, pairwise ~ Survey_Point, adjust = "tukey")

# Display the adjusted pairwise comparisons
emmeans_result_adjusted$contrasts

# Calculate and display EMMs
emms <- emmeans(model1, ~ Survey_Point, type = "response")
summary(emms)

# Extract data for plotting
emm_df <- as.data.frame(emms)


# Figure 6

# Create the plot
ggplot(emm_df, aes(x = Survey_Point, y = rate)) +
  geom_point(size = 10) +
  geom_errorbar(aes(ymin = asymp.LCL, ymax = asymp.UCL), width = 0.2) +
  geom_hline(yintercept = 0, color = "black") +  # x-axis at y = 0
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) + 
  
  labs(       x = "Distance from pen",
              y = "Number of species in a quadrat") +
  theme_minimal(base_size = 20) +
  theme(
    panel.grid = element_blank(),  # Removed gridlines
    axis.ticks = element_line(),   # Added tick marks
    axis.line = element_line(),
    axis.title.x = element_text(size = 36),  # Increase x-axis label font size
    axis.title.y = element_text(size = 36),
    axis.text.x = element_text(size = 24),   # Tick label font size
    axis.text.y = element_text(size = 24) # Added axes borders
  )

