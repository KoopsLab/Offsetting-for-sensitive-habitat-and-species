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

# install and load packages
pacman::p_load(ggplot2)    # plotting
pacman::p_load(data.table) # data handling
pacman::p_load(deSolve)    # differential equation solver
pacman::p_load(parallel)   # parallel processing
pacman::p_load(tidyr)      
pacman::p_load(scales)
pacman::p_load(multcompView)

# source simulation functions
source("Rscript01-functions.R")

#-------------------------------------------------------------------------------
# MODEL PARAMETERIZATION
#-------------------------------------------------------------------------------
# Initialize model parameters

# Initial calc. of uncertainty multipliers

# Parameters
threshold <- c(0.8, 0.95, 0.99)    # equivalency thresholds
cv.offset <- c(0.25, 0.5, 0.75, 1) # possible offset variability - as cvs

#get possible combinations
par1 <- crossing(threshold,
                 cv.offset)

# to calculate the uncertainty CRs, just need a generic Hp 
Hp = 0.5

if(nrow(par1) >= detectCores()){
  no_cores <- detectCores()-1 
}else{
  no_cores <- nrow(par1)
}

cl <- makeCluster(no_cores) # create clusters
clusterExport(cl, list("par1", "Hp", "CRu.f")) # export variables & functions

CRs <- parSapply(cl, seq_len(nrow(par1)), function(i){
  
  # calculate values needed to do CR calculation
  loss <- (1-Hp)
  offset <- loss * 1
  loss.sd <- loss * 0 
  offset.sd <- offset*par1$cv.offset[i] 
  
  # calculate CR and impact and offset values
  mm <- CRu.f(
    mu.i = log(loss^2 / sqrt(loss.sd^2 + loss^2)), # Impact mean
    CV.i = 0,                # Impact CV - uncertainty in mean
    mu.o = log(offset^2 / sqrt(offset.sd^2 + offset^2)), # Offset mean
    CV.o = par1$cv.offset[i],# Offset CV - uncertainty in mean
    n = 1000000,             # number of draws
    p = par1$threshold[i]    # equivalency threshold
  )$CR
  
})
stopCluster(cl)

# Population growth rates values
r <- seq(0.1, 1.3, 0.25) 

# Offset multiplier scenarios
type_CR_option <- c("no CR","time CR","unc CR","both CR")

# in this case, recovery is always known
# even when using Unc multiplier, ideal recovery is known, so this value is F
vary_recov <- F 

# possible ranges of disturbance and offset starting years, and offset lengths
disturb_start <- seq(1, 5, 1)  # year of impact
offset_start <- seq(1, 5, 1)   # year offset begins
offset_length <- seq(1, 10, 1) # time taken for offset to become functional 

# number of replicates
trials <- 100 # total number of populations generated per simulation

#-------------------------------------------------------------------------------
# SIMULATIONS
#-------------------------------------------------------------------------------

# it takes too much memory to do all trials at once
# this loops over the 4 different CR options to do them all
for(m in 1:length(type_CR_option)){
  
  type_CR = type_CR_option[m]
  
  # set up all parameters
  params <- crossing(r,            # pop growth rate
                     type_CR,      # multiplier type used
                     threshold,    # equivalency threshold
                     vary_recov,   # recovery variability Boolean
                     cv.offset,    # variability in offset function
                     disturb_start,# year of impact
                     offset_start, # year offset began
                     offset_length)# time taken for offset function
  

  # remove trials where both offset and disturbance start in same year
  # if that year is not year 1
  params <- params[-which(params$offset_start == params$disturb_start &
                          params$offset_start != 1),]
  
  # remove trials where neither offset or the disturbance start in the first
  # year. i.e. one must start year 1 (offset cant start year 3 then disturb year 5)
  params <- params[-which(params$offset_start != 1 & params$disturb_start != 1),]
  
  # initialize multiplier
  params$CR <- 0
  
  # if only the UNC CR was used, it was assumed no time delay, so that
  # the offset start was always the first year
  if(type_CR=="unc CR"){
    params <- (params[-which(params$offset_start >
                             params$disturb_start),])
  }
  
  # set correct CR for each cv offset and threshold
  for(k in 1:nrow(par1)){
    params[params$threshold==
             par1$threshold[k] &
             params$cv.offset==par1$cv.offset[k],]$CR <- CRs[k]
    
  }
  # if only using Unc CR, only one growth rate value is needed
  if(type_CR=="unc CR"){
    params <- params[params$r == 0.35, ]
  }
  
  # if time CR is used, no need to vary the cv.offset and threshold
  # since those values aren't used
  if(type_CR=="time CR"){
    params <- params[params$threshold == 0.8 & 
                       params$cv.offset == 0.5 &
                       params$r == 0.35,]
  }
  
  # if no CR was used, only need to look at risk tolerance of 20%
  # and a growth rate of 0.35
  if(type_CR == "no CR"){
    params <- params[params$threshold == 0.8 & params$r == 0.35,]
  }
  
  #if both CR was used, only need to look at risk tolerance of 20%
  #and a growth rate of 0.35, and a provided offset cv of 0.5
  if(type_CR=="both CR"){
    params <- params[params$threshold == 0.8 & 
                       params$cv.offset == 0.5 &
                       params$r == 0.35,]
  }
  
  # SIMULATION
  if(nrow(params) >= detectCores()){
    no_cores <- detectCores()-1 
  }else{
    no_cores <- nrow(params)
  }
  
  cl <- makeCluster(no_cores) # create clusters
  clusterExport(cl, ls())     # export data
  
  # export libraries
  clusterEvalQ(cl, { 
    library(deSolve)
    library(tidyr)
    library(scales)
  })
  
  # simulation loop
  # call to full_simulation over parameters and replicates
  offset_sims <- parLapply(cl, 1:nrow(params), function(zzz){
    # set up simulation based on data in param table
    temp <- lapply(1:trials,                                     # replicates
                   FUN = full_simulation,                        # simulation function
                   time_series_length = 25,                      # time horizon
                   length_of_sim = 25,                           # time simulation runs
                   CR_value = params$CR[zzz],                    # offset multiplier
                   use_CR_timseries = params$type_CR[zzz],       # "no CR" "time CR" "unc CR"
                   unc_CR_threshold = params$threshold[zzz],     # equivalency threshold
                   offset.sd.value = params$cv.offset[zzz],      # offset uncertainty
                   mod_eqns.sim = mod.eqns,                      # the call to the differential equations
                   r.sim = params$r[zzz],                        # what is the r value
                   disturb_start_max = params$disturb_start[zzz],# time that pressure begins
                   offset_start_max = params$offset_start[zzz],  # time that offset starts
                   offset_length_max = params$offset_length[zzz],# how long the offset takes
                   force_max_K_over_1.sim = T,                   # do you force the lh to accommodate habitat values over 1
                   HQ_over_1.sim = T                            # can the habitat go over 1
    )                            
    
    gc()
    return(temp)
    
  })
  stopCluster(cl)

  #save the raw list results
  name <- paste0("simulations ",type_CR,".R")
  
  save(offset_sims,file=name)
  
  rm(offset_sims)
  print(m)
}

#-------------------------------------------------------------------------------
# OUTPUTS
#-------------------------------------------------------------------------------
# output results as CSV files

if(length(type_CR_option)>=detectCores()){
  no_cores <- detectCores()-1 
}else{
  no_cores <- length(type_CR_option)
}

cl <- makeCluster(no_cores) # create clusters
clusterExport(cl, ls())     # give only what it needs

# Loop over CR options - Load R data - covert to csv
csvs.for.saving <- parLapply(cl,1:length(type_CR_option),function(zzz){
  
  # open given simulation
  type_CR <- type_CR_option[zzz]
  name <- paste0("simulations ",type_CR,".R")
  load(name)
  
  # covert to a dataframe
  df <- offset_sims[[1]]
  dfr <- data.frame(matrix(unlist(df), nrow=length(df), byrow=TRUE))
  colnames(dfr) <- names(df[[1]])
  rm(df)
  gc()
  
  # convert rest of list to a dataframe
  for(i in 2:length(offset_sims)){
    df <- offset_sims[[i]]
    dfr2 <- data.frame(matrix(unlist(df), nrow=length(df), byrow=TRUE))
    colnames(dfr2) <- names(df[[1]])
    
    dfr <- rbind(dfr,dfr2)
    rm(df, dfr2)
    gc()
    
  }
  return(dfr)
})
stopCluster(cl)

#  save the new CSVs 
for(k in 1:length(type_CR_option)){
  type_CR <- type_CR_option[k]
  name <- paste0("results/",type_CR," dataframe.csv")
  test <- csvs.for.saving[[k]]
  write.csv(test, name, row.names = F)
  rm(test)
}

################################################################################