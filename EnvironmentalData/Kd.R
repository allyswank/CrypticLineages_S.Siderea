# Kd analysis!

library(tidyverse)
library(readr)
library(dplyr)
library(gplots)  
library(vegan)                    
library(ggplot2)                 
library(ggrepel) 
library(ggtext)
library(ggpubr)
library(reshape2)
library(lubridate)
library(ggpubr)
library(plotly)
library(readxl)
library(patchwork)
library(NatParksPalettes)



setwd("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Kd")

data <- read_csv("Kd _HP&SP_19Feb2025.csv")
head(data)


#Hospital Point
HP_data <- data %>% filter(Site == "HP")
HP_data <- HP_data %>% filter(PAR > 0) #Remove points where PAR = 0

#only keep columns Date, Time, PAR, Depth, Site, Measure
HP_data <- HP_data %>% select(Date, Time, PAR, Depth, Site, Measure)

plot(HP_data$Depth, HP_data$PAR, xlab="Depth (m)", ylab="PAR")
ggplot(HP_data, aes(x=Depth, y=PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("HP PAR") + theme_minimal()

# make a new column that takes the average par across depth
HP_data <- HP_data %>% group_by(Depth) %>% mutate(avg_PAR = mean(PAR, na.rm = TRUE))
plot(HP_data$Depth, HP_data$avg_PAR, xlab="Depth (m)", ylab="PAR")
ggplot(HP_data, aes(x=Depth, y=avg_PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("Kd - Hospital Point") + theme_minimal()


#STRI Point
SP_data <- data %>% filter(Site == "SP")
SP_data <- SP_data %>% filter(PAR > 0) #Remove points where PAR = 0

# Only keep columns Date, Time, PAR, Depth, Site, Measure
SP_data <- SP_data %>% select(Date, Time, PAR, Depth, Site, Measure)

plot(SP_data$Depth, SP_data$PAR, xlab="Depth (m)", ylab="PAR")
ggplot(SP_data, aes(x=Depth, y=PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("SP PAR") + theme_minimal()

# make a new column that takes the average par across depth
SP_data <- SP_data %>% group_by(Depth) %>% mutate(avg_PAR = mean(PAR, na.rm = TRUE))
plot(SP_data$Depth, SP_data$avg_PAR, xlab="Depth (m)", ylab="PAR")
ggplot(SP_data, aes(x=Depth, y=avg_PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("Kd - STRI Point") + theme_minimal()


data <- read.csv("Kd_PC&PD_21Feb2025.csv")
head(data)

#Punta Caracol
PC_data <- data %>% filter(Site == "PC")
PC_data <- PC_data %>% filter(PAR > 0) #Remove points where PAR = 0
PC_data$Measure <- as.factor(PC_data$Number)

# only keep columns Date, Time, PAR, Depth, Site, Measure
PC_data <- PC_data %>% select(Date, Time, PAR, Depth, Site, Measure)


plot(PC_data$Depth, PC_data$PAR, xlab="Depth (m)", ylab="PAR")
ggplot(PC_data, aes(x=Depth, y=PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("PC PAR") + theme_minimal()

# make a new column that takes the average par across depth
PC_data <- PC_data %>% group_by(Depth) %>% mutate(avg_PAR = mean(PAR, na.rm = TRUE))
plot(PC_data$Depth, PC_data$avg_PAR, xlab="Depth (m)", ylab="PAR")
ggplot(PC_data, aes(x=Depth, y=avg_PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("Kd - Punta Caracol") + theme_minimal()


#Punta Donato
PD_data <- data %>% filter(Site == "PD")
PD_data <- PD_data %>% filter(PAR > 0) #Remove points where PAR = 0
PD_data$Measure <- as.factor(PD_data$Number)

# only keep columns Date, Time, PAR, Depth, Site, Measure
PD_data <- PD_data %>% select(Date, Time, PAR, Depth, Site, Measure)


plot(PD_data$Depth, PD_data$PAR, xlab="Depth (m)", ylab="PAR")
ggplot(PD_data, aes(x=Depth, y=PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("PD PAR") + theme_minimal()

# make a new column that takes the average par across depth
PD_data <- PD_data %>% group_by(Depth) %>% mutate(avg_PAR = mean(PAR, na.rm = TRUE))
plot(PD_data$Depth, PD_data$avg_PAR, xlab="Depth (m)", ylab="PAR")
ggplot(PD_data, aes(x=Depth, y=avg_PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("Kd - Punta Donato") + theme_minimal()



data <- read.csv("Kd_SC&CI_20Feb2025.csv")
head(data)


#Sid City
SC_data <- data %>% filter(Site == "SC")
SC_data <- SC_data %>% filter(PAR > 0) #Remove points where PAR = 0
SC_data$Measure <- as.factor(SC_data$Number)

# only keep columns Date, Time, PAR, Depth, Site, Measure
SC_data <- SC_data %>% select(Date, Time, PAR, Depth, Site, Measure)

plot(SC_data$Depth, SC_data$PAR, xlab="Depth (m)", ylab="PAR")
ggplot(SC_data, aes(x=Depth, y=PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("SC PAR") + theme_minimal()

# make a new column that takes the average par across depth
SC_data <- SC_data %>% group_by(Depth) %>% mutate(avg_PAR = mean(PAR, na.rm = TRUE))
plot(SC_data$Depth, SC_data$avg_PAR, xlab="Depth (m)", ylab="PAR")
ggplot(SC_data, aes(x=Depth, y=avg_PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("Kd - Sid City") + theme_minimal()



#Cristobal Island
CI_data <- data %>% filter(Site == "CI")
CI_data <- CI_data %>% filter(PAR > 0) #Remove points where PAR = 0
CI_data$Measure <- as.factor(CI_data$Number)

# only keep columns Date, Time, PAR, Depth, Site, Measure
CI_data <- CI_data %>% select(Date, Time, PAR, Depth, Site, Measure)

plot(CI_data$Depth, CI_data$PAR, xlab="Depth (m)", ylab="PAR")
ggplot(CI_data, aes(x=Depth, y=PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("CI PAR") + theme_minimal()

# make a new column that takes the average par across depth
CI_data <- CI_data %>% group_by(Depth) %>% mutate(avg_PAR = mean(PAR, na.rm = TRUE))
plot(CI_data$Depth, CI_data$avg_PAR, xlab="Depth (m)", ylab="PAR")
ggplot(CI_data, aes(x=Depth, y=avg_PAR)) + geom_point() + geom_smooth() + xlab("Depth (m)") + ylab("PAR") + ggtitle("Kd - Cristobal Island") + theme_minimal()


# Plot all sites together
HP_data$Time <- as.POSIXct(HP_data$Time, format = "%H:%M:%S")
SP_data$Time <- as.POSIXct(SP_data$Time, format = "%H:%M:%S")
PC_data$Time <- as.POSIXct(PC_data$Time, format = "%H:%M:%S")
PD_data$Time <- as.POSIXct(PD_data$Time, format = "%H:%M:%S")
SC_data$Time <- as.POSIXct(SC_data$Time, format = "%H:%M:%S")
CI_data$Time <- as.POSIXct(CI_data$Time, format = "%H:%M:%S")

#make measure a factor in all data frames
HP_data$Measure <- as.factor(HP_data$Measure)
SP_data$Measure <- as.factor(SP_data$Measure)
PC_data$Measure <- as.factor(PC_data$Measure)
PD_data$Measure <- as.factor(PD_data$Measure)
SC_data$Measure <- as.factor(SC_data$Measure)
CI_data$Measure <- as.factor(CI_data$Measure)


all_data <- rbind(HP_data, SP_data, PC_data, PD_data, SC_data, CI_data)
all_data$Site <- as.factor(all_data$Site)
all_data$Measure <- as.factor(all_data$Measure)

ggplot(all_data, aes(x=Depth, y=avg_PAR, color=Site)) + 
  geom_point() + 
  geom_smooth() + 
  scale_color_viridis_d(option = "viridis") +  # Options: "viridis", "magma", "plasma", "cividis", "mako"
  xlab("Depth (m)") + ylab("PAR") + 
  ggtitle("Kd - All Sites") + 
  theme_minimal()

# make a summary table with max and min depth of kd recorded at each site, with the number of points collected at each site
summary_table <- all_data %>%
  group_by(Site) %>%
  dplyr::summarise(
    max_depth = max(Depth, na.rm = TRUE),
    min_depth = min(Depth, na.rm = TRUE),
    num_points = n()
  )
summary_table
head(all_data)

# Add depth of tagged colonies as a density plot
sample_data <- read.csv("Site_Lineage_Depth.csv", header = TRUE)
sample_data$Site <- as.factor(sample_data$Site)
sample_data$lineage <- as.factor(sample_data$lineage)
sample_data$Depth_m <- as.numeric(sample_data$Depth_m)

HP_sample_data <- sample_data %>% filter(Site == "Hospital Point")
CI_sample_data <- sample_data %>% filter(Site == "Cristobal Island")
SP_sample_data <- sample_data %>% filter(Site == "STRI point")
PD_sample_data <- sample_data %>% filter(Site == "Punta Donato")

HP <- ggplot(HP_data, aes(x = Depth, y = avg_PAR)) + 
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Hospital Point") + 
  geom_density(data = HP_sample_data, aes(x = Depth_m, 
        y = after_stat(scaled) * max(HP_data$avg_PAR), 
        fill = as.factor(lineage)), 
        alpha = 0.7) +
  scale_fill_manual(values = c("#00798C", "#D1495B", "#EDAE49"), name = "Lineage") +
  geom_point(color = "black") + 
  geom_smooth(color = "black") +
  theme_minimal()
HP

CI <- ggplot(CI_data, aes(x = Depth, y = avg_PAR)) + 
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Cristobal Island") + 
  geom_density(data = CI_sample_data, aes(x = Depth_m, 
        y = after_stat(scaled) * max(CI_data$avg_PAR), 
        fill = as.factor(lineage)), 
        alpha = 0.7) +
  scale_fill_manual(values = c("#00798C", "#D1495B", "#EDAE49"), name = "Lineage") +
  geom_point(color = "black") + 
  geom_smooth(color = "black") +
  theme_minimal()
CI

SP <- ggplot(SP_data, aes(x = Depth, y = avg_PAR)) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("STRI Point") + 
  geom_density(data = SP_sample_data, aes(x = Depth_m, 
        y = after_stat(scaled) * max(SP_data$avg_PAR), 
        fill = as.factor(lineage)), 
        alpha = 0.7) +
  scale_fill_manual(values = c("#D1495B", "#EDAE49"), name = "Lineage") +
  geom_point(color = "black") + 
  geom_smooth(color = "black") +
  theme_minimal()
SP

PD <- ggplot(PD_data, aes(x = Depth, y = avg_PAR)) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Punta Donato") + 
  geom_density(data = PD_sample_data, aes(x = Depth_m, 
        y = after_stat(scaled) * max(PD_data$avg_PAR), 
        fill = as.factor(lineage)), 
        alpha = 0.7) +
  scale_fill_manual(values = c("#D1495B"), name = "Lineage") +
  geom_point(color = "black") + 
  geom_smooth(color = "black") +
  theme_minimal()
PD

# Arrange in a 2x2 grid
(HP | CI) / (SP | PD)



##################################################################
#### Fitting Light Attenuation Using Exponential Decay Models ####
##################################################################

# Function to fit the model and return K
get_k <- function(df) {
  tryCatch({
    # We use nls on each subset of data
    fit <- nls(PAR ~ E0 * exp(-k * Depth), 
               data = df, 
               start = list(E0 = 1100, k = 0.3))
    coef(fit)["k"]
  }, error = function(e) return(NA)) # Returns NA if the dive data is too messy to fit
}

# remove SC and PC sites from all_data
all_data <- all_data %>% filter(Site != "SC" & Site != "PC")


# Apply to your full dataset 
kd_results <- all_data %>%
  group_by(Site, Measure) %>%
  nest() %>%
  mutate(Kd = map_dbl(data, get_k)) %>%
  filter(!is.na(Kd)) # Remove any dives that failed to fit

# Plot kd variation across the dives at each site
ggplot(kd_results, aes(x = Site, y = Kd, fill = Site)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.1) +
  theme_minimal() +
  labs(y = "Kd (m-¹)")

# Barplot of Kd with error bars across dives at each site
kd_summary <- kd_results %>%
  group_by(Site) %>%
  summarise(mean_Kd = mean(Kd), sd_Kd = sd(Kd))

colors <- c("HP" = "#719FA6", "CI" = "#4F759B", 
            "PD" = "#5D5179", "SP" = "#571F4E")
kd_summary$Site <- factor(kd_summary$Site, 
                                 levels = c("PD", "SP", "HP", "CI"))

ggplot(kd_summary, aes(x = Site, y = mean_Kd, fill = Site)) +
  geom_bar(stat = "identity", fill = "grey", color = "black", alpha = 0.8) +
  geom_errorbar(aes(ymin = mean_Kd - sd_Kd, ymax = mean_Kd + sd_Kd), width = 0.2) +
  theme_minimal() +
  theme(legend.position = 'none',
        axis.title.x = element_blank(),
        axis.title.y = element_text(size=7, color = "black"),
        panel.grid = element_blank(),
        axis.text.x = element_text(size = 5, color = "black"),
        axis.text.y = element_text(size = 5, color = "black"),
        panel.border = element_blank(), 
        axis.line = element_line(colour = "black", linewidth = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank()) +
  labs(y = "Kd (m-¹)")
ggsave("Kd_Barplot.pdf", width = 2, height = 2)

aov1<- aov(Kd ~ Site, data = kd_results)
summary(aov1)


## Punta Donato
head(PD_data)
PDfit <- nls(avg_PAR ~ E0 * exp(-k * Depth), data = PD_data,
             start = list(E0 = 1100, k = 2.5))
summary(PDfit)

# Predict irradiance on a clear day using E0 of 1800 PAR at surface
# Restricting to depths of 0-15m
depths <- seq(0, 15, by = 0.1)
E0_clear <- 1800
PD_k_fitted <- coef(PDfit)["k"]

PD_Kd_clear <- E0_clear * exp(-PD_k_fitted * depths)

# Create a dataframe for plotting
PD_model_data <- data.frame(
  Depth = depths,
  PAR = PD_Kd_clear,
  Site = "Punta Donato"
)

# Pull the variables for the equation from model
E0 <- coef(PDfit)["E0"]
k <- coef(PDfit)["k"]
# Create the equation label for the plot
eq_label <- sprintf("E(z) == %.0f*e^{%.2f*-z}", E0, k)

ggplot(PD_model_data, aes(x = PAR, y = Depth)) +
  geom_line(color = "blue") +
  scale_x_reverse() +
  scale_y_reverse() +
  labs(title = "Light Attenuation - Punta Donato",
       x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
       y = "Depth (m)") +
  theme_minimal() +
  annotate("text", x = 1000, y = -12, hjust = 0, label = eq_label, parse = TRUE, size = 5)

## Hospital Point
HPfit <- nls(avg_PAR ~ E0 * exp(-k * Depth), data = HP_data,
             start = list(E0 = 800, k = 2.5))
summary(HPfit)

# Predict irradiance on a clear day using E0 of 1800 PAR at surface
# Restricting to depths of 0-15m
depths <- seq(0, 15, by = 0.1)
E0_clear <- 1800
HP_k_fitted <- coef(HPfit)["k"]
HP_Kd_clear <- E0_clear * exp(-HP_k_fitted * depths)

# Create a dataframe for plotting
HP_model_data <- data.frame(
  Depth = depths, 
  PAR = HP_Kd_clear,
  Site = "Hospital Point"
)
# Pull the variables for the equation from model
E0 <- coef(HPfit)["E0"]
k <- coef(HPfit)["k"]

# Create the equation label for the plot
eq_label <- sprintf("E(z) == %.0f*e^{%.2f*-z}", E0, k)

ggplot(HP_model_data, aes(x = PAR, y = Depth)) +
  geom_line(color = "blue") +
  scale_x_reverse() +
  scale_y_reverse() +
  labs(title = "Light Attenuation - Hospital Point",
       x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
       y = "Depth (m)") +
  theme_minimal() +
  annotate("text", x = 1000, y = -12, hjust = 0, label = eq_label, parse = TRUE, size = 5)

## Cristobal Island
CIfit <- nls(avg_PAR ~ E0 * exp(-k * Depth), data = CI_data,
             start = list(E0 = 350, k = 2.5))
summary(CIfit)

# Predict irradiance on a clear day using E0 of 1800 PAR at surface
# Restricting to depths of 0-15m
depths <- seq(0, 15, by = 0.1)
E0_clear <- 1800
CI_k_fitted <- coef(CIfit)["k"]
CI_Kd_clear <- E0_clear * exp(-CI_k_fitted * depths)

# Create a dataframe for plotting
CI_model_data <- data.frame(
  Depth = depths,  
  PAR = CI_Kd_clear,
  Site = "Cristobal Island"
)
# Pull the variables for the equation from model
E0 <- coef(CIfit)["E0"]
k <- coef(CIfit)["k"]

# Create the equation label for the plot
eq_label <- sprintf("E(z) == %.0f*e^{%.2f*-z}", E0, k)

ggplot(CI_model_data, aes(x = PAR, y = Depth)) +
  geom_line(color = "blue") +
  scale_x_reverse() +
  scale_y_reverse() +
  labs(title = "Light Attenuation - Cristobal Island",
       x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
       y = "Depth (m)") +
  theme_minimal() +
  annotate("text", x = 1500, y = -12, hjust = 0, label = eq_label, parse = TRUE, size = 5)

## STRI Point
SPfit <- nls(avg_PAR ~ E0 * exp(-k * Depth), data = SP_data,
             start = list(E0 = 1800, k = 2.5))
summary(SPfit)

# Predict irradiance on a clear day using E0 of 1800 PAR at surface
# Restricting to depths of 0-15m
depths <- seq(0, 15, by = 0.1)
E0_clear <- 1800
SP_k_fitted <- coef(SPfit)["k"]
SP_Kd_clear <- E0_clear * exp(-SP_k_fitted * depths)

# Create a dataframe for plotting
SP_model_data <- data.frame(
  Depth = depths,  
  PAR = SP_Kd_clear,
  Site = "STRI point"
)

# Pull the variables for the equation from model
E0 <- coef(SPfit)["E0"]
k <- coef(SPfit)["k"]
# Create the equation label for the plot
eq_label <- sprintf("E(z) == %.0f*e^{%.2f*-z}", E0, k)

ggplot(SP_model_data, aes(x = PAR, y = Depth)) +
  geom_line(color = "blue") +
  scale_x_reverse() +
  scale_y_reverse() +
  labs(title = "Light Attenuation - STRI Point",
       x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
       y = "Depth (m)") +
  theme_minimal() +
  annotate("text", x = 1000, y = -12, hjust = 0, label = eq_label, parse = TRUE, size = 5)

## Punta Caracol
PCfit <- nls(avg_PAR ~ E0 * exp(-k * Depth), data = PC_data,
             start = list(E0 = 1800, k = 2.5))
summary(PCfit)

# Predict irradiance on a clear day using E0 of 1800 PAR at surface
# Restricting to depths of 0-15m
depths <- seq(0, 15, by = 0.1)
E0_clear <- 1800
PC_k_fitted <- coef(PCfit)["k"]
PC_Kd_clear <- E0_clear * exp(-PC_k_fitted * depths)

# Create a dataframe for plotting
PC_model_data <- data.frame(
  Depth = depths,  
  PAR = PC_Kd_clear,
  Site = "Punta Caracol"
)

# Pull the variables for the equation from model
E0 <- coef(PCfit)["E0"]
k <- coef(PCfit)["k"]
# Create the equation label for the plot
eq_label <- sprintf("E(z) == %.0f*e^{%.2f*-z}", E0, k)
ggplot(model_data, aes(x = PAR, y = Depth)) +
  geom_line(color = "blue") +
  scale_x_reverse() +
  scale_y_reverse() +
  labs(title = "Light Attenuation - Punta Caracol",
       x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
       y = "Depth (m)") +
  theme_minimal() +
  annotate("text", x = 1000, y = -12, hjust = 0, label = eq_label, parse = TRUE, size = 5)

## Sid City
SCfit <- nls(avg_PAR ~ E0 * exp(-k * Depth), data = SC_data,
             start = list(E0 = 1800, k = 2.5))
summary(SCfit)

# Predict irradiance on a clear day using E0 of 1800 PAR at surface
# Restricting to depths of 0-15m
depths <- seq(0, 15, by = 0.1)
E0_clear <- 1800
SC_k_fitted <- coef(SCfit)["k"]
SC_Kd_clear <- E0_clear * exp(-SC_k_fitted * depths)

# Create a dataframe for plotting
SC_model_data <- data.frame(
  Depth = depths,  
  PAR = SC_Kd_clear,
  Site = "Sid City"
)

# Pull the variables for the equation from model
E0 <- coef(SCfit)["E0"]
k <- coef(SCfit)["k"]
# Create the equation label for the plot
eq_label <- sprintf("E(z) == %.0f*e^{%.2f*-z}", E0, k)

ggplot(model_data, aes(x = PAR, y = Depth)) +
  geom_line(color = "blue") +
  scale_x_reverse() +
  scale_y_reverse() +
  labs(title = "Light Attenuation - Sid City",
       x = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
       y = "Depth (m)") +
  theme_minimal() +
  annotate("text", x = 1000, y = -12, hjust = 0, label = eq_label, parse = TRUE, size = 5)

## compare Kd values across sites
Kd_values <- data.frame(
  Site = c("Hospital Point", "Cristobal Island", "STRI Point", "Punta Donato"),#, "Sid City", "Punta Caracol"),
  Kd = c(HP_k_fitted, CI_k_fitted, SP_k_fitted, PD_k_fitted)#, SC_k_fitted, PC_k_fitted)
)
Kd_values


#cols_lineages <- c("#3f007d", "#807dba", "#bcbddc")
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")

colors <- c("Hospital Point" = "#363537", "Cristobal Island" = "#0CCE6B", 
            "Punta Donato" = "#DCED31", "STRI point" = "#EF2D56")



### Combine all sites into one figure
combined_model <- bind_rows(CI_model_data, HP_model_data, PD_model_data, SP_model_data)#, PC_model_data, SC_model_data)
# save as csv
#write.csv(combined_model, "Kd_modeled.csv", row.names = FALSE)

ggplot(combined_model, aes(x = Depth, y = PAR, color = Site)) +
  geom_line(size = 0.4, alpha = 0.8) +
  scale_color_manual(values = colors) +
  labs(
    x = "Depth (m)",
    y = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
    color = "Site") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "NONE",
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank(),
        panel.grid.major.y = element_blank(),
        axis.title.y = element_text(size = 8),
        axis.title.x = element_text(size = 8),
        axis.text.x = element_text(size = 7, color = "black"),
        axis.text.y = element_text(size = 7, color = "black"))
ggsave("Kd_combined.pdf", width = 3, height = 2)

# add a line at L1,L2,and L3 mean depths for only CI and HP
sample_data_HP <- sample_data %>% filter(Site == "Hospital Point")
sample_data_CI <- sample_data %>% filter(Site == "Cristobal Island")
sample_data_PD <- sample_data %>% filter(Site == "Punta Donato")
sample_data_SP <- sample_data %>% filter(Site == "STRI point")

sample_data_2 <- rbind(sample_data_HP, sample_data_CI, sample_data_PD, sample_data_SP)

mean_depths <- sample_data_2 %>%
  group_by(lineage) %>%
  summarize(mean_depth = mean(Depth_m, na.rm = TRUE))
mean_depths

cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")

colors <- c("Hospital Point" = "#719FA6", "Cristobal Island" = "#4F759B", 
            "Punta Donato" = "#5D5179", "STRI point" = "#571F4E")

ggplot(combined_model, aes(x = Depth, y = PAR, color = Site)) +
  geom_line(size = 1.2, alpha = 0.9) +
  scale_color_manual(values = colors) +
  labs(
    x = "Depth (m)",
    y = expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"),
    color = "Site"
  ) +
  theme_minimal(base_size = 16) +
  
  # dashed lines for mean depths of each lineage
  geom_vline(
    data = mean_depths,
    aes(xintercept = mean_depth),
    linetype = "dashed",
    size = 1,
    color = cols_lineages[mean_depths$lineage]
  )


colors <- c("Hospital Point" = "#719FA6", "Cristobal Island" = "#4F759B", 
            "Punta Donato" = "#5D5179", "STRI Point" = "#571F4E")
ggplot(Kd_values, aes(x = Site, y = Kd, fill = Site)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = colors) +
  labs(
    x = "Site",
    y = expression("Kd ("*m^-1*")")
  ) +
  theme_minimal(base_size = 16)


p1 <- ggplot(data=sample_data_2, aes(x=Depth_m, group=lineage, fill=lineage)) +
  geom_density(adjust=1.5, alpha=.8) +
  theme_bw() +
  scale_fill_manual(values=cols_lineages) +
  scale_colour_manual(values=cols_lineages) +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 12, colour = "black"),
        axis.title = element_text(size = 15, colour = "black"),
        legend.text = element_text(size = 15, colour = "black")) +
  labs(x="Depth (m)", y="Density", fill="Lineage")
p1 <- p1 + facet_wrap(~Site)
plot(p1)


#### now combine datasets to plot samples by PAR rather than by depth
# Cristobal Island
CI_model_data$Depth_round <- round(CI_model_data$Depth, 1)
CI_sample_data$Depth_round <- round(CI_sample_data$Depth_m, 1)

CI_sample_data_with_PAR <- left_join(CI_sample_data, CI_model_data, 
                                     by = c("Depth_round" = "Depth_round"))
head(CI_sample_data_with_PAR)


CI_PAR_density <- ggplot(CI_sample_data_with_PAR, aes(x = PAR, 
                                                      y = after_stat(scaled), 
                                                      fill = as.factor(lineage)),alpha = 0.7) +
  geom_density(alpha = 0.7) +
  scale_fill_manual(values = colors) +
  xlab("PAR") +
  ylab("Density of Samples") +
  ggtitle("Cristobal Island - Sample Density by PAR") +
  theme_minimal() +
  xlim(0, 1800)
CI_PAR_density

CI <- ggplot() + 
  geom_smooth(data = CI_model_data, aes(x = Depth, y = PAR), 
              color = "#B5B5B2", se = FALSE, size = 1) +
  geom_density(data = CI_sample_data, aes(x = Depth_m, 
                                          y = after_stat(scaled) * max(CI_data$avg_PAR), 
                                          fill = as.factor(lineage)),alpha = 0.7) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Cristobal Island") +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  theme_minimal()+
  theme(legend.position = "none")
CI

# Hospital Point
HP_model_data$Depth_round <- round(HP_model_data$Depth, 1)
HP_sample_data$Depth_round <- round(HP_sample_data$Depth_m, 1)

HP_sample_data_with_PAR <- left_join(HP_sample_data, HP_model_data, 
                                      by = c("Depth_round" = "Depth_round"))
head(HP_sample_data_with_PAR)

HP_PAR_density <- ggplot(HP_sample_data_with_PAR, aes(x = PAR, fill = as.factor(lineage))) +
  geom_density(alpha = 0.7) +
  scale_fill_manual(values = colors) +
  xlab("PAR") +
  ylab("Density of Samples") +
  ggtitle("Hospital Point - Sample Density by PAR") +
  theme_minimal() +
  xlim(0, 1800)
HP_PAR_density

HP <- ggplot() + 
  geom_smooth(data = HP_model_data, aes(x = Depth, y = PAR), 
              color = "#386EC2", se = FALSE, size = 1) +
  geom_density(data = HP_sample_data, aes(x = Depth_m, 
                                          y = after_stat(scaled) * max(HP_data$avg_PAR), 
                                          fill = as.factor(lineage)),alpha = 0.7) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Hospital Point") +
  scale_color_manual(values = colors) +
  scale_fill_manual(values = colors) +
  theme_minimal()+
  theme(legend.position = "none")
HP

# STRI Point
SP_model_data$Depth_round <- round(SP_model_data$Depth, 1)
SP_sample_data$Depth_round <- round(SP_sample_data$Depth_m, 1)

SP_sample_data_with_PAR <- left_join(SP_sample_data, SP_model_data, 
                                      by = c("Depth_round" = "Depth_round"))
head(SP_sample_data_with_PAR)

SP_PAR_density <- ggplot(SP_sample_data_with_PAR, aes(x = PAR, fill = as.factor(lineage))) +
  geom_density(alpha = 0.7) +
  scale_fill_manual(values = c("#1E547D", "#79668C")) +
  xlab("PAR") +
  ylab("Density of Samples") +
  ggtitle("STRI Point - Sample Density by PAR") +
  theme_minimal() +
  xlim(0, 1800)
SP_PAR_density

SP <- ggplot() + 
  geom_smooth(data = SP_model_data, aes(x = Depth, y = PAR), 
              color = "#990006", se = FALSE, size = 1) +
  geom_density(data = SP_sample_data, aes(x = Depth_m, 
                                          y = after_stat(scaled) * max(HP_data$avg_PAR), 
                                          fill = as.factor(lineage)),alpha = 0.7) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("STRI Point") +
  scale_color_manual(values = c("#1E547D", "#79668C")) +
  scale_fill_manual(values = c("#1E547D", "#79668C")) +
  theme_minimal()+
  theme(legend.position = "none")
SP

# Punta Donato
PD_model_data$Depth_round <- round(PD_model_data$Depth, 1)
PD_sample_data$Depth_round <- round(PD_sample_data$Depth_m, 1)

PD_sample_data_with_PAR <- left_join(PD_sample_data, PD_model_data, 
                                      by = c("Depth_round" = "Depth_round"))
head(PD_sample_data_with_PAR)

PD_PAR_density <- ggplot(PD_sample_data_with_PAR, aes(x = PAR, fill = as.factor(lineage))) +
  geom_density(alpha = 0.7) +
  scale_fill_manual(values = c("#1E547D")) +
  xlab("PAR") +
  ylab("Density of Samples") +
  ggtitle("Punta Donato - Sample Density by PAR") +
  theme_minimal() +
  xlim(0, 1800)
PD_PAR_density

PD <- ggplot() + 
  geom_smooth(data = PD_model_data, aes(x = Depth, y = PAR), 
              color = "#625D0A", se = FALSE, size = 1) +
  geom_point(data = PD_sample_data_with_PAR, 
             aes(x = Depth_m, y = PAR, color = as.factor(lineage)), 
             position = position_jitter(width = 0.2 , height = 10),
             size = 3, alpha = 0.8) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Punta Donato") +
  scale_color_manual(values = c("#1E547D")) +
  theme_minimal()+
  theme(legend.position = "none")
PD

PD <- ggplot() + 
  geom_smooth(data = PD_model_data, aes(x = Depth, y = PAR), 
              color = "#625D0A", se = FALSE, size = 1) +
  geom_density(data = PD_sample_data, aes(x = Depth_m, 
                                          y = after_stat(scaled) * max(PD_data$avg_PAR), 
                                          fill = as.factor(lineage)),alpha = 0.7) +
  xlab("Depth (m)") + 
  ylab("PAR") + 
  ggtitle("Punta Donato") +
  scale_color_manual(values = c("#1E547D")) +
  scale_fill_manual(values = c("#1E547D")) +
  theme_minimal()+
  theme(legend.position = "none")
PD

# Arrange in a 2x2 grid
(HP | CI) / (SP | PD)


# load conds file
path = "/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids"
conds <- read.csv(file.path(path, "Site_Lineage_Depth.csv"))
conds <- conds %>% filter(!is.na(Depth_m))
head(conds)
conds <- conds %>%
  mutate(Depth_round = round(Depth_m, 1))
combined_model$Depth_round <- round(combined_model$Depth, 1)

conds <- conds %>%
  left_join(
    combined_model %>% select(Depth_round, PAR, Site),
    by = c("Depth_round", "Site")
  )
conds$lineage <- as.factor(conds$lineage)

#save conds with par
#write.csv(conds, "Site_Lineage_Depth_PAR.csv", row.names = FALSE)

colors <- c("#00798C", "#D1495B", "#EDAE49")
#density plot of lineage by PAR
p1 <- ggplot(data=conds, aes(x=PAR, group=lineage, fill=lineage)) +
  geom_density(adjust=1.5, alpha=.8, size = 0.2) +
  theme_bw() +
  scale_fill_manual(values=cols_lineages) +
  scale_colour_manual(values=cols_lineages) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, 1600), breaks = c(400, 800, 1200, 1500)) +
  theme(panel.border = element_rect(colour = "black", linewidth = 0.5),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(), 
        axis.line = element_line(colour = "black", linewidth = 0.5),
        axis.ticks = element_line(colour = "black", linewidth = 0.3),
        axis.text = element_text(size = 6, colour = "black"),
        axis.title = element_text(size = 7, colour = "black"),
        legend.position = "NONE",
        strip.text.x = element_text(margin = margin(t = 1, b = 1))) +
  labs(x=expression("Irradiance ("*mu*"mol quanta m"^-2*" s"^-1*")"), y="Density", fill="Lineage")
p1 <- p1 #+ facet_wrap(~Site)
plot(p1)

ggsave("PAR_density_plot.pdf", width = 3, height = 2)


#### STATS for lineage x par ####
library(emmeans)
PAR <- lmer(PAR ~ lineage + (1|Site), data = conds)
summary(PAR)
emmeans(PAR, pairwise ~ lineage)
emmeans(PAR, pairwise ~ lineage, adjust = "tukey")
#reorder lineage so that 2 is the ref
PAR <- lmer(PAR~ relevel(lineage, ref = "2") + (1|Site), data = conds)
summary(PAR)


#make a summary table of min and max depth points for kd at each site, and the total number of points collecteed at each site
summary_table <- conds %>%
  group_by(Site) %>%
  dplyr::summarize(
    min_depth = min(Depth_m, na.rm = TRUE),
    max_depth = max(Depth_m, na.rm = TRUE),
    total_points = n()
  )
summary_table

#### Morhpology by PAR ####
#setwd("/Users/allyswank/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids")

# Add in polyp density data
polyp_data <- read.csv("polyp_density_GROW.csv")
polyp_data <- polyp_data %>%
  select(-Site) #remove site from polyp data for merge
conds <- read.csv("Site_Lineage_Depth.csv")

# add polyp data to conds by sampleID
conds <- merge(conds, polyp_data, by = "SampleID", all.y = TRUE)
#remove rows with NAs
conds <- conds[!is.na(conds$lineage), ]

#get mean polyp density from anna and maia
head(conds)
conds$polyp_dens <- rowMeans(conds[, c("Count1", "Count2")])

conds$SampleID <- as.character(conds$SampleID)
conds$lineage <- as.factor(conds$lineage)
conds$Depth <- as.numeric(conds$Depth_m)
conds$polyp_dens <- as.integer(conds$polyp_dens)

head(conds) 

#Merge in PAM data associated with each site and depth of each colony
conds$PAR <- NA
for (i in 1:nrow(conds)) {
  site <- conds$Site[i]
  depth <- conds$Depth_m[i]
  # Find the corresponding PAR value from the combined_model dataframe
  par_value <- combined_model %>%
    filter(Site == site, Depth_round == round(depth, 1)) %>%
    select(PAR) %>%
    pull()
  conds$PAR[i] <- par_value
}


# plot polyp_dens across PAR and color by lineage
cols_lineages <- c("1" = "#00798C", "2" = "#D1495B", "3" = "#EDAE49")
p1 <- ggplot(data=conds, aes(x=PAR, y=polyp_dens, color=lineage)) +
  geom_point(size = 3) +
  theme_bw() +
  scale_color_manual(values=cols_lineages) +
  #facet_wrap(~Site) +
  theme(panel.border = element_rect(colour = "black"),
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 15, colour = "black"),
        axis.title = element_text(size = 18, colour = "black"),
        legend.text = element_text(size = 14, colour = "black")) +
  labs(x="PAR", y="Polyp Density per 16mm Diameter", color="Lineage")
p1

#### Spectral Data ####
spec <- read.csv("Spectral_Mar2026.csv")

#remove X from beginning of colname in spec
colnames(spec) <- gsub("X", "", colnames(spec))

#make headers 6-261 numeric
colnames(spec)[6:261] <- as.numeric(colnames(spec)[6:261])
colnames(spec)[1:5] <- as.character(colnames(spec)[1:5])
head(spec)

#remove columns 1,3,4,5
spec <- spec[, -c(1,3,4,5)]
head(spec)

#make long format for plotting
spec_long <- spec %>%
  pivot_longer(cols = -c(Site), names_to = "Wavelength", values_to = "Reflectance")
spec_long$Wavelength <- as.numeric(spec_long$Wavelength)
head(spec_long)

#plot spectral data color by site
ggplot(spec_long, aes(x = Wavelength, y = Reflectance, color = Site)) +
  geom_line(size = 1) +
  theme_bw() +
  labs(x = "Wavelength (nm)", y = "Reflectance", color = "Site") +
  theme(panel.border = element_rect(colour = "black"),
        axis.line = element_line(colour = "black"), 
        axis.text = element_text(size = 15, colour = "black"),
        axis.title = element_text(size = 18, colour = "black"),
        legend.text = element_text(size = 14, colour = "black"))
