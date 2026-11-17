################################################################################
#        1         2         3         4         5          6        7         8                   
#2345678901234567890123456789012345678901234567890123456789012345678901234567890
################################################################################
# Offsetting and sensitive habitat & species
#-------------------------------------------------------------------------------

# clear work space
rm(list = ls())

# Set working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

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

#-------------------------------------------------------------------------------
# FUNCTIONS
#-------------------------------------------------------------------------------

# ggplot theme
theme_mine <- 
  theme(panel.border = element_rect(color = "black", linewidth = 0.5, fill = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank(),
        axis.text = element_text(color = "black"))

# function to put simulations into classes based on their 
# habitat and population resistance values
define_sensivity <- function(data, thres = 1.5){
  
  # set the column to define sensitivity
  data$sensitivity <- 0 
  
  # df where data will be saved to
  save_data <- NULL
  
  #define the variables used to define sensitivity
  data$pp <- log(1 / (1 - data$rel.min.K))
  data$log_R <- log(1 / (1 - data$Hi))
  
  #sort the data into the bins based on their sensitivity
  for(i in 1:nrow(data)) {
    data.temp <- data[i,]
    if(data.temp$log_R <= thres & data.temp$pp <= thres){
      data.temp$sensitivity = "both sens"
    } else if(data.temp$log_R <= thres & data.temp$pp > thres){
      data.temp$sensitivity = "habitat sens"
    }else if(data.temp$log_R > thres & data.temp$pp <= thres){
      data.temp$sensitivity = "pop sens"
    }else if(data.temp$log_R > thres & data.temp$pp > thres){
      data.temp$sensitivity = "neither sens"
    }
    save_data <- rbind(save_data, data.temp)
    
  }
  save_data$sensitivity <- factor(save_data$sensitivity)
  return(save_data)
}

#-------------------------------------------------------------------------------
# DATA
#-------------------------------------------------------------------------------

# load data
# sims without multipliers
noCR <- read.csv("results/no CR dataframe.csv")

# sims with multipliers
bothCR <- read.csv("results/both CR dataframe.csv")

# subset needed values: r = 0.35m CV = 0.5, q = 0.2
default.noCR <- noCR[noCR$r_value == 0.35 &
                     noCR$offset.sd.value == 0.5 &
                     noCR$threshold == 0.8,]
default.CR <- bothCR[bothCR$r_value == 0.35 &
                     bothCR$offset.sd.value == 0.5 &
                     bothCR$threshold == 0.8,]

# classify data into the sensitivity bins
c.default.noCR <- define_sensivity(default.noCR)
c.default.noCR$sensitivity <- factor(c.default.noCR$sensitivity,
                                     levels = c("habitat sens",
                                                "pop sens",
                                                "both sens",
                                                "neither sens"),
                                     labels = c("Habtiat Sensitive",
                                                "Population Sensitive",
                                                "Both Sensitive",
                                                "Neither Sensitive")
)

c.default.CR <- define_sensivity(default.CR)
c.default.CR$sensitivity <- factor(c.default.CR$sensitivity,
                                   levels = c("habitat sens",
                                              "pop sens",
                                              "both sens",
                                              "neither sens"),
                                   labels = c("Habtiat Sensitive",
                                              "Population Sensitive",
                                              "Both Sensitive",
                                              "Neither Sensitive")
)

# update raw data and consolidate in one df to all be plotted together
# need to have 1 abundnace variable to be plotted, so seperate out
# the minimum and cumulative final abundnacnes
c.default.CR$CR_use <- "With Multipliers"
c.default.noCR$CR_use <- "Without Multipliers"


c.default.CR_min <- c.default.CR
c.default.CR_final <- c.default.CR

c.default.noCR_min <- c.default.noCR
c.default.noCR_final <- c.default.noCR

c.default.noCR_min$abund <- c.default.noCR_min$min.abund
c.default.noCR_final$abund <- c.default.noCR_final$max_rel_to_no_disturb

c.default.CR_min$abund <- c.default.CR_min$min.abund
c.default.CR_final$abund <- c.default.CR_final$max_rel_to_no_disturb

c.default.CR_min$abundance_type <- "Minimum Population Abundance"
c.default.noCR_min$abundance_type <- "Minimum Population Abundance"

c.default.CR_final$abundance_type <- "Relative Cumulative Abundance"
c.default.noCR_final$abundance_type <- "Relative Cumulative Abundance"

# recombine data back together
points_data = rbind(c.default.CR_min,
                    c.default.noCR_min,
                    c.default.CR_final,
                    c.default.noCR_final)


# fix order of factors
points_data$CR_use <- factor(points_data$CR_use,
                             c("Without Multipliers",
                               "With Multipliers"))
points_data$abundance_type <- factor(points_data$abundance_type,
                                     levels = 
                                       c("Relative Cumulative Abundance",
                                         "Minimum Population Abundance"))



#-------------------------------------------------------------------------------
# PLOT
#-------------------------------------------------------------------------------

test = ggplot(data = points_data,
              aes(x = ratio,
                  y = abund,
                  group = sensitivity))+
  geom_vline(aes(xintercept = -0.5), linetype = 2)+
  geom_point(aes(colour = sensitivity), alpha = 0.25) +
  ggfx::with_outer_glow(
    geom_smooth(aes(colour = sensitivity), se = FALSE),
    colour = "black",
    sigma = 0, expand = 5)+
  facet_grid(abundance_type~CR_use,scales = "free_y")+
  labs(x = "Relative Offset Timing", y = "Population Abundance", colour = NULL)+
  theme(legend.position = "bottom",
        legend.key = element_blank(),
        legend.title = element_text(hjust = 0.5))+
  theme_mine +
  geom_blank(
    data = data.frame(
      Metric = "Minimum Population Abundance",
      Multiplier = c("Without Multipliers", "With Multipliers"),
      x = 0,
      y = 0
    ),
    aes(x = x, y = y),
    inherit.aes = FALSE
  )

#png("figures/Figure3.png.png", width= 2400, height= 1800, units="px", res = 300)
test
#dev.off()

################################################################################