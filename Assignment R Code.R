################################################################################
######################## ACTL3141 Assignment R Code ############################
########################### Yi Yao Wang z5478775 ################################
# Installing packages and setting up data
install.packages("survival", dependencies = TRUE)
install.packages("KMsurv", dependencies = TRUE)
library(ggplot2)
library(dplyr)
library("survival")
library("KMsurv")
library(MASS)

covid_data <- read.csv("dataBrasilCovid.csv")
influenza_data <- read.csv("dataBrasilInfluenza.csv")

######################### DATA CLEANING & TRANSFORMING #########################
covid_data$disease <- "COVID-19"
influenza_data$disease <- "Influenza"

# Converting to date format
covid_data$dateBirth <- as.Date(covid_data$dateBirth, format="%Y-%m-%d")
covid_data$dateHosp <- as.Date(covid_data$dateHosp, format="%Y-%m-%d")
covid_data$dateEndObs <- as.Date(covid_data$dateEndObs, format="%Y-%m-%d")
influenza_data$dateBirth <- as.Date(influenza_data$dateBirth, format="%Y-%m-%d")
influenza_data$dateHosp <- as.Date(influenza_data$dateHosp, format="%Y-%m-%d")
influenza_data$dateEndObs <- as.Date(influenza_data$dateEndObs, format="%Y-%m-%d")

# Creating new admission age variable (years and not rounded)
covid_data$admissionAge <- as.numeric(covid_data$dateHosp - covid_data$dateBirth) / 365
influenza_data$admissionAge <- as.numeric(influenza_data$dateHosp - influenza_data$dateBirth) / 365

influenza_data <- influenza_data %>%
  filter(admissionAge >= 0, admissionAge <= 120)

# Creating new hospital duration stay variable (days)
covid_data$hospDuration <- as.numeric(covid_data$dateEndObs - covid_data$dateHosp)
influenza_data$hospDuration <- as.numeric(influenza_data$dateEndObs - influenza_data$dateHosp)

# Creating vaccination status variable (e.g. if received no vacc, both vacc, or one of either)
covid_data <- covid_data %>%
  mutate(vaccineStatus = case_when(
    covidVacine == "Yes" & influenzaVacine == "Yes" ~ "Both",
    covidVacine == "Yes" & influenzaVacine == "No" ~ "COVID Only",
    covidVacine == "No" & influenzaVacine == "Yes" ~ "Influenza Only",
    TRUE ~ "None"
  ))

influenza_data <- influenza_data %>%
  mutate(vaccineStatus = case_when(
    covidVacine == "Yes" & influenzaVacine == "Yes" ~ "Both",
    covidVacine == "Yes" & influenzaVacine == "No" ~ "COVID Only",
    covidVacine == "No" & influenzaVacine == "Yes" ~ "Influenza Only",
    TRUE ~ "None"
  ))

# Changing brazilian names to english for readability
covid_data <- covid_data %>%
  mutate(race = case_when(
    race == "Amarela" ~ "Asian",
    race == "Branca" ~ "White",
    race == "Indígena" ~ "Indigenous",
    race == "Parda" ~ "Mixed-race",
    race == "Preta" ~ "Black"
  ))

influenza_data <- influenza_data %>%
  mutate(race = case_when(
    race == "Amarela" ~ "Asian",
    race == "Branca" ~ "White",
    race == "Indígena" ~ "Indigenous",
    race == "Parda" ~ "Mixed-race",
    race == "Preta" ~ "Black"
  ))

covid_data$ageGroup <- cut(covid_data$admissionAge, 
                            breaks = seq(0, 120, by = 20), 
                            right = FALSE, 
                            labels = c("0-20", "20-40", "40-60",  
                                       "60-80", "80-100", "100-120"))

influenza_data$ageGroup <- cut(influenza_data$admissionAge, 
                                breaks = seq(0, 120, by = 20), 
                                right = FALSE, 
                                labels = c("0-20", "20-40", "40-60",  
                                           "60-80", "80-100", "100-120"))

combined_data <- rbind(covid_data, influenza_data)

################################################################################
######################## 1. Descriptive Analysis ###############################
# Overlayed density curve of age distribution (covid and influenza patients)
ggplot(combined_data, aes(x = admissionAge, fill = disease)) +
  geom_density(alpha = 0.3) + 
  labs(title = "Age Distribution of COVID-19 vs Influenza patients", 
       x = "Age", y = "Density") +
  scale_fill_manual(values = c("COVID-19" = "blue", "Influenza" = "green")) +
  theme_minimal()

# Summary stats for comorbidities and vaccine status
covid_data %>%
  summarise(
    cardio_rate = mean(cardio, na.rm = TRUE),
    pneumopathy_rate = mean(pneumopathy, na.rm = TRUE),
    immuno_rate = mean(immuno, na.rm = TRUE),
    renal_rate = mean(renal, na.rm = TRUE),
    both_vaccine_rate = mean(vaccineStatus == "Both", na.rm = TRUE),
    none_vaccine_rate = mean(vaccineStatus == "None", na.rm = TRUE),
    covid_only_vaccine_rate = mean(vaccineStatus == "COVID Only", na.rm = TRUE),
    influenza_only_vaccine_rate = mean(vaccineStatus == "Influenza Only", na.rm = TRUE)
  )

influenza_data %>%
  summarise(
    cardio_rate = mean(cardio, na.rm = TRUE),
    pneumopathy_rate = mean(pneumopathy, na.rm = TRUE),
    immuno_rate = mean(immuno, na.rm = TRUE),
    renal_rate = mean(renal, na.rm = TRUE), 
    both_vaccine_rate = mean(vaccineStatus == "Both", na.rm = TRUE),
    none_vaccine_rate = mean(vaccineStatus == "None", na.rm = TRUE),
    covid_only_vaccine_rate = mean(vaccineStatus == "COVID Only", na.rm = TRUE),
    influenza_only_vaccine_rate = mean(vaccineStatus == "Influenza Only", na.rm = TRUE)
  )

########################### 2. Survival Analysis ###############################
######### KM ESTIMATION
influenza_surv <- Surv(time = influenza_data$hospDuration, event = influenza_data$death)

# Age
age_km_fit <- survfit(influenza_surv ~ influenza_data$ageGroup, conf.int = 0.95, conf.type = "log")
plot(age_km_fit, col = rainbow(length(age_km_fit$strata)), lty = 1,
     main = "Influenza KM estimate by Age Groups",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(influenza_data$ageGroup)), 
       col = rainbow(length(age_km_fit$strata)), lty = 1)
logrank_age <- survdiff(influenza_surv ~ influenza_data$ageGroup, rho = 0)
logrank_age

# Race
race_km_fit <- survfit(influenza_surv ~ influenza_data$race, conf.int = 0.95, conf.type = "log")
plot(race_km_fit, col = rainbow(length(race_km_fit$strata)), lty = 1,
     main = "Influenza KM estimate by Race",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(influenza_data$race)), 
       col = rainbow(length(race_km_fit$strata)), lty = 1)
logrank_race <- survdiff(influenza_surv ~ influenza_data$race, rho = 0)
logrank_race

# Obesity
obesity_km_fit <- survfit(influenza_surv ~ influenza_data$obesity, conf.int = 0.95, conf.type = "log")
plot(obesity_km_fit, col = rainbow(length(obesity_km_fit$strata)), lty = 1, main = "Influenza KM estimate by Obesity", xlab = "Time (Days)",
     ylab = "S(x)")
legend("topright", legend = levels(factor(influenza_data$obesity)),
       col = rainbow(length(obesity_km_fit$strata)), lty = 1)
logrank_obesity <- survdiff(influenza_surv ~ influenza_data$obesity, rho = 0)
logrank_obesity

# Vaccination status
influenza_km_fit <- survfit(influenza_surv ~ influenza_data$influenzaVacine, conf.int = 0.95, conf.type = "log")
plot(influenza_km_fit, col = rainbow(length(influenza_km_fit$strata)), lty = 1,
     main = "Influenza KM Estimate by influenzaVaccine Status",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(influenza_data$influenzaVacine)),
       col = rainbow(length(influenza_km_fit$strata)), lty = 1)
logrank_influenza_vaccine <- survdiff(influenza_surv ~ influenza_data$influenzaVacine, rho = 0)
logrank_influenza_vaccine

# Cardio
cardio_km_fit <- survfit(influenza_surv ~ influenza_data$cardio, conf.int = 0.95, conf.type = "log")
plot(cardio_km_fit, col = rainbow(length(cardio_km_fit$strata)), lty = 1, 
     main = "Influenza KM estimate by Cardio status", 
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(influenza_data$cardio)),
       col = rainbow(length(cardio_km_fit$strata)), lty = 1)

logrank_cardio_status <- survdiff(influenza_surv ~ influenza_data$cardio, rho = 0)
logrank_cardio_status

######### COX REGRESSION
influenza_data$influenzaVacine <- as.character(influenza_data$influenzaVacine)
influenza_data$covidVacine <- as.character(influenza_data$covidVacine)
influenza_data$influenzaVacine[is.na(influenza_data$influenzaVacine)] <- "Unknown"
influenza_data$covidVacine[is.na(influenza_data$covidVacine)] <- "Unknown"

full_cox_reg_fit <- coxph(influenza_surv ~ as.factor(ageGroup) + as.factor(race) + 
                            as.factor(obesity) + as.factor(influenzaVacine) + as.factor(covidVacine) + 
                            as.factor(immuno) + as.factor(cardio) + as.factor(renal) + as.factor(pneumopathy), 
                          method = "breslow", data = influenza_data)
summary(full_cox_reg_fit)
forward_selected <- stepAIC(full_cox_reg_fit,
                            direction = "backward")
summary(forward_selected)
improved_model <- coxph(influenza_surv ~ 
                          as.factor(ageGroup) + 
                          as.factor(race) + 
                          as.factor(obesity) + 
                          as.factor(influenzaVacine) + as.factor(covidVacine) +
                          as.factor(cardio), method = "breslow",
                        data = influenza_data)
summary(improved_model)

# Anova test to check for significance of the "renal variable removed"
anova(improved_model, forward_selected, test = "Chisq")

###################### 3. Survival Analysis for COVID-19 #######################
covid_surv <- Surv(time = covid_data$hospDuration, event = covid_data$death)

# Age
age_km_fit_covid <- survfit(covid_surv ~ covid_data$ageGroup, conf.int = 0.95, conf.type = "log")
plot(age_km_fit_covid, col = rainbow(length(age_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Age Group",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$ageGroup)), 
       col = rainbow(length(age_km_fit_covid$strata)), lty = 1)
logrank_age_covid <- survdiff(covid_surv ~ covid_data$ageGroup, rho = 0)
logrank_age_covid

# Race
race_km_fit_covid <- survfit(covid_surv ~ covid_data$race, conf.int = 0.95, conf.type = "log")
plot(race_km_fit_covid, col = rainbow(length(race_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Race",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$race)), 
       col = rainbow(length(race_km_fit_covid$strata)), lty = 1)
logrank_race_covid <- survdiff(covid_surv ~ covid_data$race, rho = 0)
logrank_race_covid

# Obesity
obesity_km_fit_covid <- survfit(covid_surv ~ covid_data$obesity, conf.int = 0.95, conf.type = "log")
plot(obesity_km_fit_covid, col = rainbow(length(obesity_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Obesity",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$obesity)), 
       col = rainbow(length(obesity_km_fit_covid$strata)), lty = 1)
logrank_obesity_covid <- survdiff(covid_surv ~ covid_data$obesity, rho = 0)
logrank_obesity_covid

# COVID-19 Vacine Status
vaccine_km_fit_covid <- survfit(covid_surv ~ covid_data$covidVacine, conf.int = 0.95, conf.type = "log")
plot(vaccine_km_fit_covid, col = rainbow(length(vaccine_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by COVID Vacine Status",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$covidVacine)), 
       col = rainbow(length(vaccine_km_fit_covid$strata)), lty = 1)
logrank_covid_vacine <- survdiff(covid_surv ~ covid_data$covidVacine, rho = 0)
logrank_covid_vacine

# Immuno
immuno_km_fit_covid <- survfit(covid_surv ~ covid_data$immuno, conf.int = 0.95, conf.type = "log")
plot(immuno_km_fit_covid, col = rainbow(length(immuno_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Immuno status",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$immuno)), 
       col = rainbow(length(immuno_km_fit_covid$strata)), lty = 1)
logrank_immuno_covid <- survdiff(covid_surv ~ covid_data$immuno, rho = 0)
logrank_immuno_covid

# Cardio
cardio_km_fit_covid <- survfit(covid_surv ~ covid_data$cardio, conf.int = 0.95, conf.type = "log")
plot(cardio_km_fit_covid, col = rainbow(length(cardio_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Cardio Status",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$cardio)), 
       col = rainbow(length(cardio_km_fit_covid$strata)), lty = 1)
logrank_cardio_covid <- survdiff(covid_surv ~ covid_data$cardio, rho = 0)
logrank_cardio_covid

# Renal
renal_km_fit_covid <- survfit(covid_surv ~ covid_data$renal, conf.int = 0.95, conf.type = "log")
plot(renal_km_fit_covid, col = rainbow(length(renal_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Renal Disease Status",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$renal)), 
       col = rainbow(length(renal_km_fit_covid$strata)), lty = 1)
logrank_renal_covid <- survdiff(covid_surv ~ covid_data$renal, rho = 0)
logrank_renal_covid

# Pneumopathy
pneumo_km_fit_covid <- survfit(covid_surv ~ covid_data$pneumopathy, conf.int = 0.95, conf.type = "log")
plot(pneumo_km_fit_covid, col = rainbow(length(pneumo_km_fit_covid$strata)), lty = 1,
     main = "COVID-19 KM Estimate by Pneumopathy Status",
     xlab = "Time (Days)", ylab = "S(x)")
legend("topright", legend = levels(factor(covid_data$pneumopathy)), 
       col = rainbow(length(pneumo_km_fit_covid$strata)), lty = 1)
logrank_pneumo_covid <- survdiff(covid_surv ~ covid_data$pneumopathy, rho = 0)
logrank_pneumo_covid

########## Cox regression
covid_data$influenzaVacine <- as.character(covid_data$influenzaVacine)
covid_data$covidVacine <- as.character(covid_data$covidVacine)

covid_data$influenzaVacine[is.na(covid_data$influenzaVacine)] <- "Unknown"
covid_data$covidVacine[is.na(covid_data$covidVacine)] <- "Unknown"

full_cox_reg_fit_covid <- coxph(covid_surv ~ as.factor(ageGroup) + as.factor(race) + as.factor(obesity) + 
                                  as.factor(influenzaVacine) + as.factor(covidVacine) + as.factor(immuno) + 
                                  as.factor(cardio) + as.factor(renal) + as.factor(pneumopathy), 
                                method = "breslow", data = covid_data)
summary(full_cox_reg_fit_covid)
forward_selected_covid <- stepAIC(full_cox_reg_fit_covid,
                            direction = "backward")
summary(forward_selected_covid)

anova(forward_selected_covid, full_cox_reg_fit_covid, test = "Chisq")
