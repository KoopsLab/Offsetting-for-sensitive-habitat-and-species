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
library(tidyr)

#-------------------------------------------------------------------------------
# Load data

# uncertainty multiplier results
unc <- read.csv("results/unc CR dataframe.csv")

# No multipliers results
no <- read.csv("results/no CR dataframe.csv")

# extract only r = 0.35
default.unc <- unc[unc$r_value == 0.35,]
default.no <- no[no$r_value == 0.35 & no$offset_start == 1,]

#-------------------------------------------------------------------------------

# get all combinations of our thresholds and cvs
thres <- c("none", 0.8, 0.95, 0.99)
sd.offs <- c(0.25, 0.5, 0.75, 1)

# all parameter combinations
par1 <- crossing(thres,
                 sd.offs)

# initialize output
final.suc <- numeric(nrow(par1))

# calculate how many of our simulations achieved a final
# abundance of at least 1
for(i in 1:nrow(par1)){
  
  if(par1$thres[i]=="none"){
    # get just the data we need
    tset <- default.no[default.no$offset.sd.value == par1$sd.offs[i] ,]
    final.suc[i] <- signif(nrow(tset[tset$end.abund >= 1,]) / nrow(tset),2)
    
  } else {
    
    # get just the data we need
    tset <- default.unc[default.unc$threshold == par1$thres[i] &
                        default.unc$offset.sd.value == par1$sd.offs[i] ,]
    final.suc[i] <- signif(nrow(tset[tset$end.abund >= 1,]) / nrow(tset), 2)
    
  }
}

# get means for each abundance
default.no$threshold <- "none"
default.no$CR <- 0
good_df <- rbind(default.no, default.unc)

# aggregate across parameters - mean values

# Mean CR
summ <- aggregate(CR ~ threshold + CR_type + offset.sd.value,
                  data = good_df,
                  FUN = mean)

# Mean minimum abundance
summ$min.abund <- aggregate(min.abund ~ threshold + CR_type + offset.sd.value,
                            data = good_df,
                            FUN = mean)$min.abund

# mean final abundance
summ$end.abund <- aggregate(end.abund ~ threshold + CR_type + offset.sd.value,
                          data = good_df,
                          FUN = mean)$end.abund

# mean relative change
summ$cum_end.abund<-aggregate(max_rel_to_no_disturb ~ threshold + CR_type + offset.sd.value,
                              data = good_df,
                              FUN = mean)$max_rel_to_no_disturb
# round values
summ[,3:7] <- signif(summ[,3:7],2)

# make a column for the number of successes
summ$success <- 0

# fill in the success for each combination
for(k in 1:nrow(par1)){
  summ[summ$threshold == par1$thres[k] & 
         summ$offset.sd.value == par1$sd.offs[k],]$success <- 
    final.suc[k]
}

# aggregate across parameters - SD values
# minimum abundance SD
summ.sd <- aggregate(min.abund ~ threshold + CR_type + offset.sd.value,
                     data = good_df,
                     FUN = sd)

# final abundance SD
summ.sd$end.abund <- aggregate(end.abund~  threshold + CR_type + offset.sd.value,
                               data = good_df,
                               FUN = sd)$end.abund

# relative change SD
summ.sd$cum_end.abund <- aggregate(max_rel_to_no_disturb ~ threshold + CR_type + offset.sd.value,
                                   data = good_df,
                                   FUN = sd)$max_rel_to_no_disturb

# round
summ.sd[,3:6] <- signif(summ.sd[,3:6],2)

# combine the sds and means
test <- paste0(summ[,5:7], " (", summ.sd[,4:6],")")

summ.good <- summ
for(i in 5:7){
  summ.good[,i]<-paste0(summ[,i], " (",summ.sd[,i-1],")")
}

# add percent to successes
summ.good$success<-paste0(summ.good$success*100,"%")

#write.csv(summ.good,"results/CVs and thresholds.csv",row.names = F)

################################################################################