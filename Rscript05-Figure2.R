################################################################################
#        1         2         3         4         5          6        7         8                   
#2345678901234567890123456789012345678901234567890123456789012345678901234567890
################################################################################
# Offsetting and sensitive habitat & species
#-------------------------------------------------------------------------------

# clear work space
rm(list = ls())

# load packages
pacman::p_load(ggplot2)
pacman::p_load(ggpubr)
pacman::p_load(mgcv)
pacman::p_load(tidyverse)
pacman::p_load(ggborderline)
pacman::p_load(multcompView)
pacman::p_load(mgcv)
pacman::p_load(gtable)
pacman::p_load(cowplot)
pacman::p_load(grid)
pacman::p_load(gridExtra)

# Set working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#-------------------------------------------------------------------------------

theme_mine <- 
  theme(panel.border = element_rect(color = "black", linewidth = 0.5, fill = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank(),
        axis.text = element_text(color = "black"))

#-------------------------------------------------------------------------------
# DATA 
#-------------------------------------------------------------------------------

# load simulations where the r value was 0.35
good_df_all <- read.csv("results/r value 0.35 ind pop sims.csv")

# fix the resistance values to be logged
good_df_all$logR <- log(good_df_all$R)

#calculate the log of population resistance
good_df_all$pp <- log(1/(1-good_df_all$rel.min.K))

#calculate how much lower the probability of NNL was for sensitive vs not sensitive
#for habitats
median(good_df_all[good_df_all$logR > 1.5,]$percent_no_net_loss)
median(good_df_all[good_df_all$logR < 1.5,]$percent_no_net_loss)
((0.93 - 0.61) / 0.93) * 100

# calculate the difference in range size for sensitive populations
summary(good_df_all[good_df_all$pp > 1.5 ,]$end.abund)
range_not_sens = 1 - 0.7770 

summary(good_df_all[good_df_all$pp < 1.5,]$end.abund)
range_sens = 1 - 0.050

range_sens / range_not_sens
((range_sens - range_not_sens) / range_sens) * 100

# download data for pop. growth rate boxplots
r <- seq(0.1,1.3,0.25) #all r values tested


# read in first dataset
r1 <- read.csv("results/r value 0.1 ind pop sims.csv")

for(i in 2:length(r)){
  name<-paste0("results/r value ",r[i]," ind pop sims.csv")
  
  temp<-read.csv(name)
  
  
  r1<-rbind(r1,temp)
  rm(temp)
  gc()
  print(i)
}

r1$r_value <- sprintf("%.2f", r1$r_value) |> as.factor()

#how much smaller is median prob. on NNL
temp <- aggregate(percent_no_net_loss~r_value,
                  data=r1,
                  FUN = median)

temp
((0.75-0.51)/0.75)*100 #30% smaller

#how much smaller is the range?
temp<-aggregate(percent_no_net_loss~r_value,
                data=r1,
                FUN = function(x){quantile(x,0)})
temp


temp1<-aggregate(percent_no_net_loss~r_value,
                 data=r1,
                 FUN = function(x){quantile(x,1)})
temp1

range_small_grower = 1 - 0
range_large_grower = 1 - 0.36

((range_small_grower-range_large_grower)/range_small_grower)*100 #~40% larger

#-------------------------------------------------------------------------------
# PLOT
#-------------------------------------------------------------------------------

# panel A: habitat resistance
resis <- ggplot()+
  geom_point(data = good_df_all,
             aes(x = log(R),
                 y = percent_no_net_loss), alpha = 0.2)+
  ylab("Probability of Achieving NNL") +
  xlab(expression(italic("log(R"["H"]~")")))+
  theme(axis.title.y = element_text(size = 10),
        plot.title = element_text(size = 12)) +
  theme_mine

# panel B: final pop abundance vs population resistance
rel.min_and_C <- ggplot()+
  geom_point(data = good_df_all,
             aes(x = pp, y = end.abund, col = C),
             alpha = 0.5)+
  scale_color_continuous(expression(italic("C")))+
  ylab("Final Abundnace")+
  xlab(expression(italic("log(R"["Pop"]~")")))+
  theme(legend.position = c(0.8,0.5),
        legend.key = element_blank(),
        legend.direction = "vertical",
        legend.key.size = unit(0.45, 'cm'),
        axis.title.y = element_text(size = 10),
        plot.title = element_text(size = 12)) +
  theme_mine

# panel C: probability of NNL plot, 
prob <- ggplot()+
  geom_boxplot(data = r1,
               aes(x = r_value,
                   y = percent_no_net_loss),
               fill = "grey",
               outlier.shape = NA)+
  
  ylab("Probability of Achieving NNL")+
  xlab(expression(italic("r")))+
  theme(legend.position = "none",
        axis.title.y = element_text(size=10),
        plot.title=element_text(size=12)) +
  theme_mine

#panel D: final abundance plot, 
final <- ggplot()+
  geom_boxplot(data = r1,
               aes(x = r_value,
                   y = end.abund),          
               fill = "grey",
               outlier.shape = NA)+
  coord_cartesian(ylim = c(0.825, 1.0)) +
  ylab("Final Abundance") +
  xlab(expression(italic("r"))) +
  theme(legend.position = "none",
        axis.title.y = element_text(size = 10),
        plot.title = element_text(size = 12)) +
  theme_mine


# Combined Plot
full_plot <- ggarrange(resis,
                       rel.min_and_C,
                       prob,
                       final,
                       labels = c("A", 
                                  "B",
                                  "C",
                                  "D"),
                        ncol = 2,
                        nrow=2)

#png("figures/Figure2.png", width= 2400, height= 1600, units="px", res = 300)
full_plot
#dev.off()

################################################################################