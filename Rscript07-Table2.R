################################################################################
#        1         2         3         4         5          6        7         8                   
#2345678901234567890123456789012345678901234567890123456789012345678901234567890
################################################################################
# Offsetting and sensitive habitat & species
#-------------------------------------------------------------------------------

# clear work space
rm(list=ls())

# set working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# load packages
library(ggplot2)
library(ggpubr)
library(mgcv)
library(tidyverse)
library(ggborderline)
library(multcompView)
library(mgcv)
library(gtable)
library(cowplot)
library(grid)
library(gridExtra)

#-------------------------------------------------------------------------------

# load data
time <- read.csv("results/time CR dataframe.csv")

# specify values we need
default.time <- time[time$r_value == 0.35 &        # pop growth rate
                     time$offset.sd.value == 0.5 & # offset CV
                     time$threshold == 0.8,]       # equivalency threshold

# desired ROTs to investigate
ratios <- c(-2, -1, -0.5, 0, 0.5, 1, 2)

# data manipulations
sensitive <- default.time
sensitive$pp <- log(1 / (1 - sensitive$rel.min.K))
sensitive$log_R <- log(1 / (1 - sensitive$Hi))

sensitive <- sensitive[sensitive$log_R < 1.5 & sensitive$pp < 1.5,]

# empty data frame for results
dd <- data.frame(
  sensitivity = character(),
  ratio = numeric(),
  mean.min.abund = numeric(),
  final = character(),
  prob.reached.cumulative.1 = character(),
  total = character())

# for each ratio
for(i in 1:length(ratios)){
  
  # just get the data we want
  tset <- sensitive[sensitive$ratio == ratios[i], ]
  
  # save the number of final and cumulative final abundances
  # that made it to 1 or higher
  temp1 <- data.frame(
    sensitivity = "sensitive",
    ratio = ratios[i],
    mean.min.abund = mean(tset$min.abund),
    final = nrow(tset[tset$end.abund >= 1,]) / nrow(tset),
    prob.reached.cumulative.1 = nrow(tset[tset$max_rel_to_no_disturb >= 1,]) /
      nrow(tset),
    total = nrow(tset))
  
  # round values
  temp1[,3:5]<-signif(temp1[,3:5],2)
  
  #convert to percentages
  temp1[,4:5]<-paste0(temp1[,4:5]*100,"%")
  
  dd <- rbind(dd,temp1)
}

# calculate standard deviations to pair in table
sds <- aggregate(min.abund ~ ratio,
               data = t.good,
               FUN = sd)
sds <- sds[sds$ratio%in%ratios,]
sds$min.abund <- signif(sds$min.abund,2)

test <- paste0(dd[,3], " (",sds[,2],")")

dd$mean.min.abund< - test

# repeat for when all data was included
dd2 < -data.frame(
  sensitivity = character(),
  ratio = numeric(),
  mean.min.abund = numeric(),
  final = character(),
  prob.reached.cumulative.1 = character(),
  total = character())

# for each ratio
for(i in 1:length(ratios)){
  # just get the data we want
  tset <- default.time[default.time$ratio == ratios[i],]
  
  # save the number of final and cumulative final abundnances
  # that made it to 1 or higher
  temp1 <- data.frame(sensitivity = "all data",
                      ratio = ratios[i],
                      mean.min.abund = mean(tset$min.abund),
                      final = nrow(tset[tset$end.abund >= 1,]) / nrow(tset),
                      prob.reached.cumulative.1 = nrow(tset[tset$max_rel_to_no_disturb >= 1,]) / 
                        nrow(tset),
                      total = nrow(tset))
  #round values
  temp1[,3:5] <- signif(temp1[,3:5],2)
  
  #convert to percentages
  temp1[,4:5] <- paste0(temp1[,4:5] * 100, "%")
  
  dd2 <- rbind(dd2, temp1)
}


# calculate standard deviations to pair in table
sds <- aggregate(min.abund ~ ratio,
                 data = t.good,
                 FUN = sd)
sds <- sds[sds$ratio%in%ratios,]
sds$min.abund <- signif(sds$min.abund, 2)

test <- paste0(dd2[,3], " (", sds[,2], ")")

dd2$mean.min.abund <- test

# join into one table
good <- rbind(dd2, dd)

# Save CSV
write.csv(good,"tables/table 2 ROT.csv", row.names = F)

################################################################################