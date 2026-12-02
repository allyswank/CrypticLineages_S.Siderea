setwd("~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/TempData")

#load these packages, install if necessary
library(ggplot2)
library (Rmisc)
library(tidyverse)
library(dplyr)
library(gplots)
library(cowplot)
library(shiny)
library(plotly)
library(plyr)
library(dplyr)
library(reshape2)
library(zoo)
library(scales)
library(ggpubr)
library(data.table)
library(Rmisc)
library(multcompView)


# read in the csv files
CI_shallow = read.csv("CI_Shallow_21273215.csv")
colnames(CI_shallow) = c("X","Date_Time","Temp_C")

CI_deep = read.csv("CI_Deep_21273212.csv")
colnames(CI_deep) = c("X","Date_Time","Temp_F")

HP_deep = read.csv("HP_Deep_21273216.csv")
colnames(HP_deep) = c("X","Date_Time","Temp_C")

HP_shallow = read.csv("Lucey_HPshallow.csv")
colnames(HP_shallow) = c("X","Date_Time","Temp_C")

SP_deep = read.csv("SP_Deep_21273210.csv")
colnames(SP_deep) = c("X","Date_Time","Temp_C")

SP_shallow = read.csv("SP_Shallow_21273213.csv")
colnames(SP_shallow) = c("X","Date_Time","Temp_C")

PD_shallow = read.csv("PD_21114099.csv", skip=1)
colnames(PD_shallow) = c("X","Date_Time","Temp_C")
PD_shallow <- PD_shallow[ , -4] #remove empty 4th column

# format date time for each of the files
CI_shallow$Date_Time = strptime(CI_shallow$Date_Time, format="%m/%d/%Y %H:%M:%S")
CI_shallow$DateTime_ct = as.POSIXct(CI_shallow$Date_Time, format="%Y-%m-%dT%H:%M:%S")
CI_shallow$Day = format(CI_shallow$Date_Time,"%D")
CI_shallow$Day<-as.POSIXct(CI_shallow$Day, format="%m/%d/%y")
CI_shallow$Site = factor("CI_shallow")
str(CI_shallow)

CI_deep$Date_Time = strptime(CI_deep$Date_Time, format="%m/%d/%Y %H:%M:%S")
CI_deep$DateTime_ct = as.POSIXct(CI_deep$Date_Time, format="%Y-%m-%dT%H:%M:%S")
CI_deep$Day = format(CI_deep$Date_Time,"%D")
CI_deep$Day<-as.POSIXct(CI_deep$Day, format="%m/%d/%y")
CI_deep$Site = factor("CI_deep")
str(CI_deep)

HP_deep$Date_Time = strptime(HP_deep$Date_Time, format="%m/%d/%Y %H:%M:%S")
HP_deep$DateTime_ct = as.POSIXct(HP_deep$Date_Time, format="%Y-%m-%dT%H:%M:%S")
HP_deep$Day = format(HP_deep$Date_Time,"%D")
HP_deep$Day<-as.POSIXct(HP_deep$Day, format="%m/%d/%y")
HP_deep$Site = factor("HP_deep")
str(HP_deep)

HP_shallow$Date_Time <- strptime(HP_shallow$Date_Time, format = "%m/%d/%y %H:%M")
HP_shallow$DateTime_ct <- as.POSIXct(HP_shallow$Date_Time)
HP_shallow$Day <- format(HP_shallow$Date_Time, "%D")
HP_shallow$Day <- as.POSIXct(HP_shallow$Day, format = "%m/%d/%y")
HP_shallow$Site <- factor("HP_shallow")
str(HP_shallow)

SP_deep$Date_Time = strptime(SP_deep$Date_Time, format="%m/%d/%Y %H:%M:%S")
SP_deep$DateTime_ct = as.POSIXct(SP_deep$Date_Time, format="%Y-%m-%dT%H:%M:%S")
SP_deep$Day = format(SP_deep$Date_Time,"%D")
SP_deep$Day<-as.POSIXct(SP_deep$Day, format="%m/%d/%y")
SP_deep$Site = factor("SP_deep")
str(SP_deep)

SP_shallow$Date_Time = strptime(SP_shallow$Date_Time, format="%m/%d/%Y %H:%M:%S")
SP_shallow$DateTime_ct = as.POSIXct(SP_shallow$Date_Time, format="%Y-%m-%dT%H:%M:%S")
SP_shallow$Day = format(SP_shallow$Date_Time,"%D")
SP_shallow$Day<-as.POSIXct(SP_shallow$Day, format="%m/%d/%y")
SP_shallow$Site = factor("SP_shallow")
str(SP_shallow)

PD_shallow$Date_Time <- as.POSIXct(PD_shallow$Date_Time, format="%m/%d/%Y %H:%M")
PD_shallow$DateTime_ct <- PD_shallow$Date_Time
PD_shallow$Day <- as.Date(PD_shallow$Date_Time)
PD_shallow$Site <- factor("PD_shallow")
str(PD_shallow)

# filter data to remove temperatures before and after deployment ()
CI_shallow_filter = CI_shallow %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  select(-X)

CI_deep_filter = CI_deep %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  select(-X)

HP_deep_filter = HP_deep %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  select(-X)

HP_shallow_filter = HP_shallow %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  select(-X)

SP_deep_filter = SP_deep %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  select(-X)

SP_shallow_filter = SP_shallow %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  select(-X)

PD_shallow_filter = PD_shallow %>%
  dplyr::filter(Day > "2022-05-10" & Day < "2023-08-23") %>%
  dplyr::filter(Temp_C < 45 & Temp_C > 15) %>% # remove some weird outliers
  select(-X)

# convert CI deep temp to C and remove F column
head(CI_deep_filter)
CI_deep_filter = CI_deep_filter %>%
  mutate(Temp_C = ((Temp_F-32)*5)/9) %>%
  select(Date_Time, Temp_C, DateTime_ct, Day, Site)

# combine all data
all_loggers = rbind(CI_shallow_filter, CI_deep_filter, HP_shallow_filter, HP_deep_filter, SP_deep_filter, SP_shallow_filter, PD_shallow_filter)
str(all_loggers)

# plot temperature data through time
cols_site <- c("HP_deep" = "#719FA6", "CI_shallow" = "#4F759B", "CI_deep" = "#364F69", 
                        "PD_shallow" = "#5D5179", "SP_deep" = "#571F4E", "SP_shallow" = "#B6B8D6")

all_logger_timecourse =
  all_loggers %>%
  ggplot(aes(x = DateTime_ct, y = Temp_C, color = Site, group = Site))+
  theme_bw()+
  geom_line(lwd = 1, alpha = 0.6)+
  scale_color_manual(name = "Site",
                     labels = c("CI_Shallow","CI_Deep","HP_Shallow", "HP_Deep","SP_Deep","SP_Shallow", "PD_shallow"),
                     values = cols_site) +
  xlab("Date") +
  ylab("Temperature (°C)") +
  scale_y_continuous(limits = c(27, 33), breaks = seq(27,33, by = 1))+
  scale_x_datetime(breaks = date_breaks("months"))+
  theme(axis.text.x = element_text(angle = 45, vjust=0.7, hjust=.6))
all_logger_timecourse
ggsave(all_logger_timecourse, filename = "~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/TempData/Timecourse.pdf", width=10, height=4, units=c("in"), useDingbats=FALSE)


# calculate daily temperature stats
CI_shallow_daily = data.frame("DayRange"=tapply(CI_shallow_filter$Temp_C, CI_shallow_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(CI_shallow_filter$Temp_C, CI_shallow_filter$Day, min),"DayMax"=tapply(CI_shallow_filter$Temp_C, CI_shallow_filter$Day, max), "DayMean"=tapply(CI_shallow_filter$Temp_C, CI_shallow_filter$Day, mean))
CI_shallow_daily <- tibble::rownames_to_column(CI_shallow_daily, "Date")
CI_shallow_daily$Site <- "CI_shallow"

CI_deep_daily = data.frame("DayRange"=tapply(CI_deep_filter$Temp_C, CI_deep_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(CI_deep_filter$Temp_C, CI_deep_filter$Day, min),"DayMax"=tapply(CI_deep_filter$Temp_C, CI_deep_filter$Day, max), "DayMean"=tapply(CI_deep_filter$Temp_C, CI_deep_filter$Day, mean))
CI_deep_daily <- tibble::rownames_to_column(CI_deep_daily, "Date")
CI_deep_daily$Site <- "CI_deep"

HP_shallow_daily = data.frame("DayRange"=tapply(HP_shallow_filter$Temp_C, HP_shallow_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(HP_shallow_filter$Temp_C, HP_shallow_filter$Day, min),"DayMax"=tapply(HP_shallow_filter$Temp_C, HP_shallow_filter$Day, max), "DayMean"=tapply(HP_shallow_filter$Temp_C, HP_shallow_filter$Day, mean))
HP_shallow_daily <- tibble::rownames_to_column(HP_shallow_daily, "Date")
HP_shallow_daily$Site <- "HP_shallow"

HP_deep_daily = data.frame("DayRange"=tapply(HP_deep_filter$Temp_C, HP_deep_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(HP_deep_filter$Temp_C, HP_deep_filter$Day, min),"DayMax"=tapply(HP_deep_filter$Temp_C, HP_deep_filter$Day, max), "DayMean"=tapply(HP_deep_filter$Temp_C, HP_deep_filter$Day, mean))
HP_deep_daily <- tibble::rownames_to_column(HP_deep_daily, "Date")
HP_deep_daily$Site <- "HP_deep"

SP_deep_daily = data.frame("DayRange"=tapply(SP_deep_filter$Temp_C, SP_deep_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(SP_deep_filter$Temp_C, SP_deep_filter$Day, min),"DayMax"=tapply(SP_deep_filter$Temp_C, SP_deep_filter$Day, max), "DayMean"=tapply(SP_deep_filter$Temp_C, SP_deep_filter$Day, mean))
SP_deep_daily <- tibble::rownames_to_column(SP_deep_daily, "Date")
SP_deep_daily$Site <- "SP_deep"

SP_shallow_daily = data.frame("DayRange"=tapply(SP_shallow_filter$Temp_C, SP_shallow_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(SP_shallow_filter$Temp_C, SP_shallow_filter$Day, min),"DayMax"=tapply(SP_shallow_filter$Temp_C, SP_shallow_filter$Day, max), "DayMean"=tapply(SP_shallow_filter$Temp_C, SP_shallow_filter$Day, mean))
SP_shallow_daily <- tibble::rownames_to_column(SP_shallow_daily, "Date")
SP_shallow_daily$Site <- "SP_shallow"

PD_shallow_daily = data.frame("DayRange"=tapply(PD_shallow_filter$Temp_C, PD_shallow_filter$Day, function(x) range(x)[2]-range(x)[1]),"DayMin"=tapply(PD_shallow_filter$Temp_C, PD_shallow_filter$Day, min),"DayMax"=tapply(PD_shallow_filter$Temp_C, PD_shallow_filter$Day, max), "DayMean"=tapply(PD_shallow_filter$Temp_C, PD_shallow_filter$Day, mean))
PD_shallow_daily <- tibble::rownames_to_column(PD_shallow_daily, "Date")
PD_shallow_daily$Site <- "PD_shallow"

all_loggers_daily = rbind(CI_shallow_daily, CI_deep_daily, HP_shallow_daily, HP_deep_daily, SP_deep_daily, SP_shallow_daily, PD_shallow_daily)
all_loggers_daily$Site = as.factor(all_loggers_daily$Site)

#summary table with each site mean and daily range
summary_table = all_loggers_daily %>%
  group_by(Site) %>%
  summarise(Mean_DayRange = mean(DayRange), Mean_DayMean = mean(DayMean), Mean_DayMin = mean(DayMin), Mean_DayMax = mean(DayMax))

#add an empty HP_shallow
all_loggers_daily$Site <- factor(all_loggers_daily$Site, 
                                 levels = c("PD_shallow", "SP_shallow", "SP_deep",
                                            "HP_shallow", "HP_deep", 
                                            "CI_shallow", "CI_deep"))
#add depth as a factor
all_loggers_daily$Depth <- ifelse(grepl("shallow", all_loggers_daily$Site), "Shallow", "Deep")
all_loggers_daily$SiteName <- ifelse(grepl("PD_shallow", all_loggers_daily$Site), "PD", 
                                  ifelse(grepl("SP", all_loggers_daily$Site), "SP",
                                         ifelse(grepl("HP", all_loggers_daily$Site), "HP",
                                                ifelse(grepl("CI", all_loggers_daily$Site), "CI", NA)))) 
#remove outliers in PD daily data
all_loggers_daily = all_loggers_daily %>%
  dplyr::filter(!(Site == "PD_shallow" & DayRange > 5)) # remove days with range >5C at PD

day_range_plot =
  all_loggers_daily %>%
  ggplot(aes(x=Site, y=DayRange, fill=Site)) +
  theme_bw() +
  geom_boxplot(fill = "grey", color = "black", alpha = 0.8, outlier.shape = NA) +  # Add this parameter
  geom_jitter(aes(color = Site, fill = Site), shape=16, position=position_jitter(0.2), color = "black", alpha=0.06, size = 1) +
  scale_x_discrete(drop = FALSE) + 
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
  labs(y="Temperature Range (°C)")
day_range_plot 

#add stats to figure
aov1 <- aov(DayRange ~ Site, data = all_loggers_daily)
tukey <- TukeyHSD(aov1)

tukey_letters <- multcompLetters4(aov1, tukey)
letters_df <- as.data.frame.list(tukey_letters$Site)
letters_df$Site <- rownames(letters_df)
colnames(letters_df)[1] <- "Letters"

letters_df <- all_loggers_daily %>%
  group_by(Site) %>%
  summarise(y_pos = max(DayRange, na.rm = TRUE)) %>%
  left_join(letters_df, by = "Site")
letters_df$y_pos = letters_df$y_pos + 0.5 # add a small offset to position the letters above the points

day_range_plot +
  geom_text(data = letters_df,
            aes(x = Site, y = y_pos, label = Letters),
            size = 2.5,
            color = "black")
ggsave("temp_range_plot.pdf", width = 3.8, height = 1.8, units = "in", useDingbats = FALSE)

day_mean_plot =
  all_loggers_daily %>%
  ggplot(aes(x=Site, y=DayMean, fill=Site)) +
  theme_bw() +
  geom_boxplot(fill = "grey", color = "black", alpha = 0.8) +
  geom_jitter(aes(color = Site, fill = Site), shape=16, position=position_jitter(0.2), color = "black", alpha=0.06, size = 1) +
  scale_x_discrete(drop = FALSE) + 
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
  labs(y="Mean Temperature (°C)")
day_mean_plot

#add stats to figure
aov1 <- aov(DayMean ~ Site, data = all_loggers_daily)
tukey <- TukeyHSD(aov1)

tukey_letters <- multcompLetters4(aov1, tukey)
letters_df <- as.data.frame.list(tukey_letters$Site)
letters_df$Site <- rownames(letters_df)
colnames(letters_df)[1] <- "Letters"

letters_df <- all_loggers_daily %>%
  group_by(Site) %>%
  summarise(y_pos = max(DayMean, na.rm = TRUE)) %>%
  left_join(letters_df, by = "Site")
letters_df$y_pos = letters_df$y_pos + 0.5 # add a small offset to position the letters above the points

day_mean_plot +
  geom_text(data = letters_df,
            aes(x = Site, y = y_pos, label = Letters),
            size = 2.5,
            color = "black")
ggsave("temp_mean_plot.pdf", width = 3.8, height = 1.8, units = "in", useDingbats = FALSE)


day_min_plot =
  all_loggers_daily %>%
  ggplot(aes(x=Site, y=DayMin, fill=Site)) +
  theme_bw() +
  geom_boxplot(fill = "grey", color = "black", alpha = 0.8) +
  geom_jitter(aes(color = Site, fill = Site), shape=16, position=position_jitter(0.2), color = "black", alpha=0.06, size = 1) +
  scale_x_discrete(drop = FALSE) + 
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
  labs(y="Minimum Temperature (°C)")
day_min_plot

#add stats to figure
aov1 <- aov(DayMin ~ Site, data = all_loggers_daily)
tukey <- TukeyHSD(aov1)

tukey_letters <- multcompLetters4(aov1, tukey)
letters_df <- as.data.frame.list(tukey_letters$Site)
letters_df$Site <- rownames(letters_df)
colnames(letters_df)[1] <- "Letters"

letters_df <- all_loggers_daily %>%
  group_by(Site) %>%
  summarise(y_pos = max(DayMin, na.rm = TRUE)) %>%
  left_join(letters_df, by = "Site")
letters_df$y_pos = letters_df$y_pos + 0.5 # add a small offset to position the letters above the points

day_min_plot +
  geom_text(data = letters_df,
            aes(x = Site, y = y_pos, label = Letters),
            size = 2.5,
            color = "black")
ggsave("temp_min_plot.pdf", width = 3.8, height = 1.8, units = "in", useDingbats = FALSE)

day_max_plot =
  all_loggers_daily %>%
  ggplot(aes(x=Site, y=DayMax, fill=Site)) +
  theme_bw() +
  geom_boxplot(fill = "grey", color = "black", alpha = 0.8) +
  geom_jitter(aes(color = Site, fill = Site), shape=16, position=position_jitter(0.2), color = "black", alpha=0.06, size = 1) +
  scale_x_discrete(drop = FALSE) + 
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
  labs(y="Maximum Temperature (°C)")
day_max_plot

#add stats to figure
aov1 <- aov(DayMax ~ Site, data = all_loggers_daily)
tukey <- TukeyHSD(aov1)

tukey_letters <- multcompLetters4(aov1, tukey)
letters_df <- as.data.frame.list(tukey_letters$Site)
letters_df$Site <- rownames(letters_df)
colnames(letters_df)[1] <- "Letters"

letters_df <- all_loggers_daily %>%
  group_by(Site) %>%
  summarise(y_pos = max(DayMax, na.rm = TRUE)) %>%
  left_join(letters_df, by = "Site")
letters_df$y_pos = letters_df$y_pos + 0.5 # add a small offset to position the letters above the points

day_max_plot +
  geom_text(data = letters_df,
            aes(x = Site, y = y_pos, label = Letters),
            size = 2.5,
            color = "black")
ggsave("temp_max_plot.pdf", width = 3.8, height = 1.8, units = "in", useDingbats = FALSE)

all_daily_plots = ggarrange(day_range_plot, day_mean_plot, day_min_plot, day_max_plot, ncol = 2, nrow = 2)
all_daily_plots

ggsave(all_daily_plots, filename = "~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/TempData/DailyTempPlots.pdf", width=8, height=8, units=c("in"), useDingbats=FALSE)



# test for differences in temperature parameters
all_loggers_daily$Depth <- as.factor(all_loggers_daily$Depth)
aov1 = aov(DayMean ~ SiteName * Depth, data = all_loggers_daily)
summary(aov1)
TukeyHSD(aov1)

aov2 = aov(DayRange ~ SiteName * Depth, data = all_loggers_daily)
summary(aov2)
TukeyHSD(aov2)


#summarize mean, min, max, and range for each site
summary_table = all_loggers_daily %>%
  group_by(SiteName) %>%
  summarise(Mean_DayRange = mean(DayRange), Mean_DayMean = mean(DayMean), Mean_DayMin = mean(DayMin), Mean_DayMax = mean(DayMax))
#save table as csv
write.csv(summary_table, "temp_data_summary.csv")

