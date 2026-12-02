###### Stairway Plots for S. siderea cryptics ######

setwd("~/Library/CloudStorage/GoogleDrive-allyswank12@gmail.com/My Drive/PhD LOL/Davies-Lab/Dissertation/Sids_Bocas/Panama2022/Analysis/Sids/demo")

library(ggplot2)

L1 <- read.table("L1.final.summary", header=TRUE)
L2 <- read.table("L2.final.summary", header=TRUE)
L3 <- read.table("L3.final.summary", header=TRUE)

L1$Ne_median  <- L1$Ne_median / 1000
L1$Ne_2.5.    <- L1$Ne_2.5. / 1000
L1$Ne_97.5.   <- L1$Ne_97.5. / 1000
L1$Ne_12.5.   <- L1$Ne_12.5. / 1000
L1$Ne_87.5.   <- L1$Ne_87.5. / 1000

L1$year_kya <- L1$year / 1000

L2$Ne_median  <- L2$Ne_median / 1000
L2$Ne_2.5.    <- L2$Ne_2.5 / 1000
L2$Ne_97.5.   <- L2$Ne_97.5 / 1000
L2$Ne_12.5.   <- L2$Ne_12.5 / 1000
L2$Ne_87.5.   <- L2$Ne_87.5 / 1000

L2$year_kya <- L2$year / 1000

L3$Ne_median  <- L3$Ne_median / 1000
L3$Ne_2.5.    <- L3$Ne_2.5 / 1000
L3$Ne_97.5.   <- L3$Ne_97.5 / 1000
L3$Ne_12.5.   <- L3$Ne_12.5 / 1000
L3$Ne_87.5.   <- L3$Ne_87.5 / 1000

L3$year_kya <- L3$year / 1000


#remove rows where year = 0
#L1 <- L1[L1$year > 5000, ]
#L2 <- L2[L2$year > 5000, ]
#L3 <- L3[L3$year > 5000, ]


# Plotting Effective Population Size (Ne) over time for each lineage
p1 <- ggplot(L1, aes(x = year)) +
  #geom_ribbon(aes(ymin = Ne_2.5., ymax = Ne_97.5.), 
  #            fill = "#00798C", alpha = 0.1) +
  geom_ribbon(aes(ymin = Ne_12.5., ymax = Ne_87.5.), 
              fill = "#00798C", alpha = 0.15) +
  geom_line(aes(y = Ne_median), color = "#00798C", size = 1) +
  labs(title = "Effective Population Size (Ne) Over Time",
       x = "Year",
       y = "Ne Median") +
  theme_minimal()+
  xlim(0, 600000)
p1

p2 <- ggplot(L2, aes(x = year)) +
  #geom_ribbon(aes(ymin = Ne_2.5., ymax = Ne_97.5.), 
  #            fill = "#D1495B", alpha = 0.1) +
  geom_ribbon(aes(ymin = Ne_12.5., ymax = Ne_87.5.), 
              fill = "#D1495B", alpha = 0.15) +
  geom_line(aes(y = Ne_median), color = "#D1495B", size = 1) +
  labs(title = "Effective Population Size (Ne) Over Time",
       x = "Year",
       y = "Ne Median") +
  theme_minimal() +
  xlim(0, 600000)
p2

p3 <- ggplot(L3, aes(x = year)) +
  #geom_ribbon(aes(ymin = Ne_2.5., ymax = Ne_97.5.), 
  #            fill = "#EDAE49", alpha = 0.1) +
  geom_ribbon(aes(ymin = Ne_12.5., ymax = Ne_87.5.), 
              fill = "#EDAE49", alpha = 0.15) +
  geom_line(aes(y = Ne_median), color = "#EDAE49", size = 1) +
  labs(title = "Effective Population Size (Ne) Over Time",
       x = "Year",
       y = "Ne Median") +
  theme_minimal() +
  xlim(0, 600000)
p3

# Overlap the plots
p_combined <- ggplot() +
  #geom_ribbon(data = L1, aes(x = year_kya, ymin = Ne_2.5., ymax = Ne_97.5.), 
   #           fill = "#00798C", alpha = 0.1) +
  geom_ribbon(data = L1, aes(x = year_kya, ymin = Ne_12.5., ymax = Ne_87.5.), 
              fill = "#00798C", alpha = 0.15) +
  geom_line(data = L1, aes(x = year_kya, y = Ne_median), color = "#00798C", size = 1) +
  
  #geom_ribbon(data = L2, aes(x = year_kya, ymin = Ne_2.5., ymax = Ne_97.5.), 
   #           fill = "#D1495B", alpha = 0.1) +
  geom_ribbon(data = L2, aes(x = year_kya, ymin = Ne_12.5., ymax = Ne_87.5.), 
              fill = "#D1495B", alpha = 0.15) +
  geom_line(data = L2, aes(x = year_kya, y = Ne_median), color = "#D1495B", size = 1) +
  
  #geom_ribbon(data = L3, aes(x = year_kya, ymin = Ne_2.5., ymax = Ne_97.5.), 
   #           fill = "#EDAE49", alpha = 0.1) +
  geom_ribbon(data = L3, aes(x = year_kya, ymin = Ne_12.5., ymax = Ne_87.5.), 
            fill = "#EDAE49", alpha = 0.15) +
  geom_line(data = L3, aes(x = year_kya, y = Ne_median), color = "#EDAE49", size = 1) +
  theme_bw() +
  theme(panel.border = element_rect(colour = "black"),
        panel.grid.major = element_blank(), 
        axis.text = element_text(size = 8, colour = "black"),
        axis.title = element_text(size = 8, colour = "black"),
        axis.ticks = element_line(linewidth = 0.3),
        axis.ticks.length = unit(2, "pt"),
        legend.position = "NONE") +
  xlim(0, 600) + 
  labs(x = "Time (KYA)", y = expression(Ne~(x10^3)))
p_combined
ggsave("stairs_CI.pdf", plot = p_combined, width = 3, height = 1.5, units = "in", dpi = 300)




# select a time point on the figure
p_combined + geom_vline(xintercept = 250000, linetype = "dashed", color = "black") +
  annotate("text", x = 250000, y = max(L1$Ne_median, L2$Ne_median, L3$Ne_median), 
           label = "90,000 years ago", vjust = -1, hjust = 0.5)

