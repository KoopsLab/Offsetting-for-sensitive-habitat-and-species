################################################################################
#        1         2         3         4         5          6        7         8                   
#2345678901234567890123456789012345678901234567890123456789012345678901234567890
################################################################################
# Offsetting and sensitive habitat & species
# simulations that inform figure 2 box plots

# clear work space
rm(list = ls())

# Set working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# source functions
source("functions.R")

#-------------------------------------------------------------------------------
# FUNCTIONS
#-------------------------------------------------------------------------------
# some functions updated for these simulations
# originally we were testing the effects of different Hp values
# and proportional K minimums. We ended up simplifying these solutions

# But these legacy functions are still used in these simulations

# includes a full simulation from habitat generation to measuring
# and calculating population response
full_simulation <- function(
    i,                           # which simulation
    time_series_length = 25,     # length of disturbance cycle
    length_of_sim,               # length of sim
    use_CR_timseries = "time CR",# "no CR" "time CR" "unc CR" "both CR"
    proportion_min_K,            # min realtive  K impact
    mod_eqns.sim = mod.eqns,     # the call to the differential equations
    rep_K.sim = F,               # whether the K value is repeated
    r.sim = 0.2,                 # what is the r value
    min_K.sim = 500,             # minimum K value. if rep_K = F this is the smallest possible value
    max_K.sim = 10000,           # max K value. if rep_K=T this is the max possible value
    Hp_min,                      # set the minimum habitat value. if NA, its random
    Hr_proportion,               # recovery
    disturb_start_max = 5,       # time that pressure begins
    offset_start_max = 5,        # time that offset starts
    offset_length_max = 10,      # how long the offset takes
    force_max_K_over_1.sim = F,  # do you force the lh to accomodate habitat values over 1
    HQ_over_1.sim = F)           # return the population size time series? T or F
{
  
  # set the minimum habitat value reached
  if(is.na(Hp_min) == FALSE){
    Hp_s <- Hp_min
  }
  
  # get Hr as a proportion of Hp
  Hr_value <- runif(1,Hp_s,1)
  
  # set start of impact
  good_disturb_start=disturb_start_max
  
  #timing of the offset varies
  good_offset_start = offset_start_max
  good_offset_length = offset_length_max
  
  # see if the offset and impact start the same year and make that year 1
  if(good_offset_start == good_disturb_start){
    good_disturb_start = 1
    good_offset_start = 1
  }
  
  # generate habitat condition time series
  H_time_series <- habitat_gen_f(
    time_step = seq(0,time_series_length,length.out=time_series_length + 1), #length of time series
    Ho = 1,                             # initial habitat condition
    Hp = Hp_s,                          # habitat response to pressure
    Hr = Hr_value,                      # runif(1,Hp,1) recovery in habitat
    which_CR = "time",                  # time CR 
    CR_valu = CR_value,                 # value of CR
    loss.sd.valu = loss.sd.value,       # variance in disturbance
    offset.sd.valu = offset.sd.value,   # variance in offset
    threshold = unc_CR_threshold,       # uncertainty CR risk tolerance
    distrub_start = good_disturb_start, # time that pressure begins
    offset_start = good_offset_start,   # time that pressure stops
    offset_length = good_offset_length)
  
  # add post recovery years to match length of sim
  H_time_series$time_series <- 
    c(H_time_series$time_series,
      rep(tail(H_time_series$time_series, 1),
          (length_of_sim + 1) - (time_series_length + 1)))

  # generate the one population. only K can vary here
  lh_values <- gen_lh_values(r_value = r.sim,
                             rep_K = rep_K.sim,
                             min_K = min_K.sim,
                             proportion_min_K = proportion_min_K,
                             max_K = max_K.sim,
                             max_start_decline = 2,
                             force_max_K_over_1 = F,
                             HQ_over_1 = F,# can the habitat go over 1
                             sims = 1)     # only one unique population
  
  # set how long each time series runs for
  times <- seq(0, length_of_sim, 
               length.out=length_of_sim+1)
  
  #set initial parameters
  pars<-c(K=lh_values$max_K_values[1],
          r=r.sim) 
  
  if(use_CR_timseries == "no CR"){
    # generate the time series outputs for each habitat time series
    out_sims <- lapply(1:1,run_simulation,
                       habitat_timeseries = H_time_series,
                       use_CR = F,
                       mod_eqns = mod_eqns.sim,
                       lh_values = lh_values,
                       pars = pars,
                       times = times)
    time_ser <- H_time_series$time_series
  }

  # for each simulation, get
  # ending relative abundance
  # divided by starting K value to make all values relative and comparable
  end.abund <- sapply(out_sims, function(x){
                      x$N[length(times)] / x$N[1]
                    })
  #lowest pop size reached
  min.abund <- sapply(out_sims, function(x){
                      min(x$N) / x$N[1]
                    })
  
  # How K varies with habitat condition
  K_value <- var_habitat_effect(max_var = lh_values$max_K_values,
                                min_var = lh_values$min_K_values,
                                H_decline_begins = lh_values$start_K_decline,
                                H_decline_ends = lh_values$end_K_decline,
                                habitat_value = 1)
  
  # realtive distrubance level
  max_rel_to_no_disturb = signif(cumsum(c(as.numeric(
    sapply(out_sims, function(x){
      x$N
     })
    ))) / cumsum(rep(K_value, length_of_sim + 1)), 3)
  
  # Final habitat condition
  if(use_CR_timseries == "no CR"){
    final_habitat <- tail(H_time_series$time_series, 1)
  } else {
    final_habitat <- tail(H_time_series$time_series_CR, 1)
  }
  
  # the number of trial (i), the sim (1:sims)
  # habitat variables from H_time_series like R, C, L I,
  # and the pop variables from lh_values
  # like rel.min.K, slope.K.relation, slope.K.midpoint
  
  # RTO
  ratio <- signif(
    (H_time_series$offset_start+1-H_time_series$disturb_start) / 
      (H_time_series$offset_length),
    3)
  
  # output
  df <- data.frame(
    trial = i,
    distrub_start = H_time_series$disturb_start,
    offset_start = H_time_series$offset_start,
    offset_length = H_time_series$offset_length,
    ratio = ratio,
    max_rel_to_no_disturb = signif(max_rel_to_no_disturb[length_of_sim+1],3),
    r_value = lh_values$r_value,
    CR_type = use_CR_timseries,
    Hi = signif(H_time_series$Hp,3),
    Hr = signif(H_time_series$Hr,3),
    true_Hr = signif(final_habitat,3),
    tr = signif(H_time_series$tr,3),
    L = signif(H_time_series$L,3),
    C = signif(H_time_series$C,3),
    I = signif(H_time_series$I,3),
    R = signif(H_time_series$R,3),
    rel.min.K = signif(lh_values$rel.min.K,3),
    slope.K.relation = signif(lh_values$slope.K.relation,3),
    slope.K.midpoint = signif(lh_values$slope.K.midpoint,3),
    end.abund = signif(end.abund,3),
    min.abund = signif(min.abund,3))
  
  # clean up
  rm(lh_values,H_time_series,
     max_rel_to_no_disturb,
     K_value,out_sims)
  gc()
  
  return(df)

}

# generate the habitat time series of disturbance - offset
# based on which_CR, returns a time series with and without the CR applied
# and which_CR controls which type of multiplier is used
habitat_gen_f <- function(
    time_step = seq(0, 25, length.out = 26), # length of time series
    Ho,                                      # initial habitat condition
    Hp,                                      # habitat response to pressure
    Hr,                                      # recovery in habitat
    which_CR,                                # either time, unc, or both
    CR_valu,                                 # unc CR value
    loss.sd.valu = 0,                        # disturbance variability
    offset.sd.valu = 0.4,                    # offset variability
    threshold = 0.8,                         # CRu risk tolerance
    apply_scalar = F,                        #
    distrub_start,                           # time that pressure begins
    offset_start,                            # time that pressure stops
    offset_length){                          # how long offset takes
  
  # set these to 1, or the CR will be very inflated
  # with Unc CR, an HR of 1 means the goal is to recover
  if(which_CR == "unc" | which_CR == "both"){
    Hr = 1
  }
  
  offset_length_good = offset_length+1      # add one to account for 1 year lag
  offset_end = offset_start + offset_length # the year the offset will fully work
  offset_start_good = offset_start - 1      # subtract 1 year to account for 1 year lag
  # recover time series
  
  # time CR
  if(which_CR == "time") {
    
    # make the sequence of habitat values while the offset is occuring
    my_seq <- c(seq(Ho, 1 + (Hr-Hp),
                    length.out = offset_length_good), 
                1 + (Hr - Hp))
    
    # make empty vector 
    recov <- NULL
    
    # for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)) {
      # if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                    Ho, #default to initial value
                  
                    # if its past the time to start offsetting
                    # refer to the sequence of recovery
                    ifelse(time_step[i] > offset_start_good & time_step[i] < offset_end,
                         my_seq[time_step[i] - offset_start_good],
                         # otherwise, the maximum recovered values is achieved
                         1 + (Hr-Hp)))
      #save each timestep
      recov <- c(recov, new)
    }
    
    # for calculating the CR:
    cr_recov <- recov[-1] - 1
    
    # scale cr between 0 and Hr
    
    cr_recov <- rescale(cr_recov, to = c(0, 1))
    
    
    if(distrub_start > 1){
      cr_disturb <- c(rep(0, distrub_start - 1),
                      rep(1, length(time_step) - distrub_start))
    } else {
      cr_disturb <- rep(1, length(time_step) - 1)
    }
    
    CR.time <- sum(cr_disturb) / sum(cr_recov)
    
    # if the predicted CR is less than 1, change it to 1
    # unlikely to have a smaller ratio
    if(CR.time < 1){
      CR.time <- 1
    }
    
    # recalculate recov if the CR is used
    max.recov <- CR.time + (1 - (Hp * CR.time))
    
    my_seq_CR <- c(seq(Ho, max.recov,
                     length.out = offset_length_good), 
                   max.recov)
    
    # make empty vector 
    recov.CR <- NULL
    
    # for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)){
      # if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                    Ho, #default to initial value
                  
                    # if its past the time to start offsetting
                    # refer to the sequence of recovery
                    ifelse(time_step[i] > offset_start_good & time_step[i] < offset_end,
                           my_seq_CR[time_step[i]-offset_start_good],
                           #otherwise, the maximum recovered values is achieved
                           max.recov))
      #save each time step
      recov.CR <- c(recov.CR, new)
    }
    # end of time only cr ###
  } else {
    # CR is not only time CR
    
    loss <- (1-Hp)
    offse <- loss * Hr
    
    loss.sd <- loss * loss.sd.valu 
    
    offset.sd <- offset * offset.sd.valu #40% error
    
    # actuate CR and impact and offset values
    mm <- CRu.f(
      mu.i = log(loss^2 / sqrt(loss.sd^2 + loss^2)),      # Impact mean
      CV.i = loss.sd.valu,                                # Impact CV - uncertainty in mean
      mu.o = log(offset^2 / sqrt(offset.sd^2 + offset^2)),# Offset mean
      CV.o = offset.sd.valu,                              # Offset CV - uncertainty in mean
      n = 2,                                              # number of draws
      p = threshold                                       # equivalency threshold
    )
    
    CR.unc = CR_valu
    
    if(CR.unc < 1){
      CR.unc = 1
    }
    
    if(apply_scalar != F){
      CR.unc = CR.unc * apply_scalar
    }
    
    # set a new maximum recovery based on the off histogram
    new_recov <- mm$offset[1]
    
    # make the sequence of habitat values while the offset is occurring
    # this is without CR compensation
    
    my_seq <- c(seq(Ho, 1 + new_recov,
                    length.out = offset_length_good), 
                1 + new_recov)
    
    # make empty vector 
    recov <- NULL
    
    # for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)){
      # if its before the offset starts, the population hasn't changed yet
      new<-ifelse(time_step[i] <= offset_start_good, 
                  Ho, #default to initial value
                  
                  #if its past the time to start offsetting
                  #refer to the sequence of recovery
                  ifelse(time_step[i] > offset_start_good & time_step[i] < offset_end,
                         my_seq[time_step[i] - offset_start_good],
                         #otherwise, the maximum recovered values is achieved
                         1 + new_recov))
      # save each timestep
      recov <- c(recov,new)
    }
    
    if(which_CR == "both"){
      # for calculating the CR:
      cr_recov <- recov[-1] - 1
      
      # scale cr between 0 and Hr
      cr_recov <- rescale(cr_recov, to = c(0, 1))
      
      
      if(distrub_start > 1){
        cr_disturb <- c(rep(0, distrub_start - 1),
                        rep(1, length(time_step) - distrub_start))
      } else {
        cr_disturb <- rep(1, length(time_step) - 1)
      }
      
      CR.time <- sum(cr_disturb) /sum(cr_recov)
      
      if(CR.time<1){
        CR.time=1
      }
      
      cr_recov <- 1 + (new_recov * CR.unc * CR.time)
    } else {
      cr_recov <- 1 + (new_recov * CR.unc)
    }
    
    
    my_seq_CR <- c(seq(Ho,cr_recov,
                       length.out = offset_length_good),
                   cr_recov)
    
    
    # make empty vector 
    recov.CR <- NULL
    
    #for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)){
      #if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                  Ho, #default to initial value
                  #if its past the time to start offsetting
                  #refer to the sequence of recovery
                  ifelse(time_step[i] > offset_start_good & time_step[i] < offset_end,
                         my_seq_CR[time_step[i] - offset_start_good],
                         cr_recov))
      #save each time step
      recov.CR <- c(recov.CR, new)
    }
  }
  
  if(which_CR=="time"){
    # disturbance 
    # assume the distrubance is only one year
    disturb <- ifelse(time_step < distrub_start, #timestep less than pressure start
                      Ho, #default to initial value
                      Hp) #otherwise the disturbance has happened
    
  } else {
    #disturbance 
    #assume the distrubance is only one year
    disturb <- ifelse(time_step < distrub_start, # time step less than pressure start
                      Ho,                        # default to initial value
                      1 - mm$impact[1])          # otherwise the disturbance has happened
  }
  
  #the total habitat time series
  t_s <- (recov + disturb) - 1
  
  t_s.CR <- (recov.CR+disturb) - 1
  
  # calculate the sensitivity frameworks
  # first, scale the time to match the time horizon
  th = length(time_step) - 1 # minus q for the initial time
  
  # when the disturbance starts
  to <- distrub_start / th # all divided by the th to get the proportion
  
  # when the offsetting starts
  td <- offset_start / th
  
  # when the offsetting has reached its maximum value
  tr <- offset_end / th
  
  # calculations from Dey et al 2024
  td_hat <- (td - to) / (th - to)
  Hp_hat <- (Ho - Hp) / Ho 
  Hr_hat <- (Hr - Hp) / Ho
  tr_hat <- (tr - td) / (th - to)
  
  # resistance
  R = 1 / Hp_hat # assume pressure is 1
  
  # resilience
  L = Hr_hat / tr_hat
  
  #recoverability
  C = Hr_hat / Hp_hat
  
  #impact
  I = Hp_hat - Hr_hat + (Hr_hat*td_hat) + ((tr_hat*Hr_hat)/2)
  
  if(which_CR == "unc"){
    CR = CR.unc
  }else if(which_CR == "both"){
    CR = CR.unc * CR.time
  } else{
    CR = CR.time
  }
  
  # return list of values
  return(list(time_series = t_s,
              time_series_CR = t_s.CR,
              disturb_start = distrub_start,
              offset_start = offset_start,
              offset_length = offset_length,
              Ho = Ho, 
              Hp = Hp, 
              Hr = Hr, 
              to = to,
              td = td, 
              tr = tr,
              R = R,
              L = L,
              C = C,
              I = I,
              CR = CR))
}

# generates random life history sensitivity for a given simulation
gen_lh_values <- function(r_value,               # r value 
                          rep_K = F,             # does K value change
                          min_K,                 # min K value, 
                          max_K,                 # max K value
                          proportion_min_K,
                          HQ_over_1 = F,         # can the habitat go over 1
                          max_start_decline = 2,
                          force_max_K_over_1 = F,
                          duplicate = F,         # if false, each population is unique.
                          sims){                 # number of sims
  
  if(HQ_over_1 == F){ #if the habitat value cannot be over 1
    
    if(rep_K == T){
      #if the rep_K is true then the value is the same for all simuations
      min_K_values <- rep(min_K, length = sims)
      max_K_values <- rep(max_K, length = sims)
      
      # in this case, the decline starts immediately and continues to 0
      start_K_decline <- rep(1, sims)
      end_K_decline <- rep(0, sims)
      
    } else {
      # if rep_K is false, then each K value is random
      # the max K value is always 10000
      max_K_values <- round(sapply(1:sims, function(x) runif(1, max_K, max_K)), 0)
      
      # generate the minimum value, with an absolute minimum specified 
      # by the function
      if(is.numeric(proportion_min_K)) {
        min_K_values <- round(max_K * proportion_min_K, 0)
      } else {
        min_K_values <- round(runif(sims, min_K, max_K * 0.95), 0)
      }
      
      # when does the K value start declining
      start_K_decline <- runif(sims, 0.011, 1)
      end_K_decline <- sapply(1:sims, function(x) runif(1, 0.01, start_K_decline[x]))
      
    }
    
    # minimum K relative to maximum K
    rel.min.K <- min_K_values / max_K_values
    
    # slope of the K relationship. standardized to max K = 1
    slope.K.relation <- ((max_K_values-min_K_values) / max_K_values) /
                        (start_K_decline-end_K_decline)
    
    # where the midpoint of the slope occurs (relative to habitat
    # variable quality)
    slope.K.midpoint <- (start_K_decline + end_K_decline) / 2

    if(duplicate!= F){
      # if we are duplicating the data
      initial_list <- list(r_value = rep(r_value,duplicate),
                         min_K_values = rep(min_K_values,duplicate),
                         max_K_values = rep(max_K_values,duplicate),
                         start_K_decline = rep(start_K_decline,duplicate),
                         end_K_decline = rep(end_K_decline,duplicate),
                         rel.min.K = rep(rel.min.K,duplicate),
                         slope.K.relation = rep(slope.K.relation,duplicate),
                         slope.K.midpoint = rep(slope.K.midpoint,duplicate))

      return(initial_list)
      
    } else {
      # no duplication, good to return list
      return(list(r_value = r_value,
                  min_K_values = min_K_values,
                  max_K_values = max_K_values,
                  start_K_decline = start_K_decline,
                  end_K_decline = end_K_decline,
                  rel.min.K = rel.min.K,
                  slope.K.relation = slope.K.relation,
                  slope.K.midpoint = slope.K.midpoint))
    }
  }
}

#-------------------------------------------------------------------------------
# SIMULATIONS
#-------------------------------------------------------------------------------

# set up simulations####
r <- seq(0.1,1.3,0.25) #r values tested
type_CR_option <- c("no CR")  # assumed no CR for these simulations

disturb_start <- seq(1)       # disturbance is always the first year
offset_start <- seq(1, 5, 1)  # but offset start time can vary
offset_length <- seq(1, 10, 1)# offset length can vary
Hp<-seq(0.05, 0.95, 0.01)     # ensure the full range of Hps are tested

# set parameter combinations being examined
params <- crossing(
  offset_start,
  offset_length,
  Hp)           # proportion_min_K

# relicates - per parameter set
trials < -100 

# start simulation
for(mm in 1:length(r)){
  m <- Sys.time()
  if(nrow(params)>=detectCores()){
    no_cores <- detectCores()-1 
  }else{
    no_cores <- nrow(params)
  }
  
  cl <- makeCluster(no_cores) # create clusters
  clusterExport(cl, ls())     # give only what it needs
  
  clusterEvalQ(cl, { 
    library(deSolve)
    library(tidyr)
    library(scales)
  })
  
  offset_ind_sims<-parLapply(cl, 1:nrow(params), function(zzz){
    
    temp <- lapply(
      1:trials,
      FUN = full_simulation,
      time_series_length = 25,
      length_of_sim = 25,
      proportion_min_K = "random",                  # params$proportion_min_K[zzz],
      use_CR_timseries = "no CR",                   # "no CR" "time CR" "unc CR" "both CR"
      mod_eqns.sim = mod.eqns,                      # the call to the differential equations
      rep_K.sim = F,                                # whether the K value is repeated
      r.sim = r[mm],                                # what is the r value
      min_K.sim = 500,                              # minimum K value. if rep_K = F this is the smallest possible value
      max_K.sim = 10000,                            # max K value. if rep_K=T this is the max possible value
      Hp_min = params$Hp[zzz],                      # set the minimum habitat value. if NA its random
      Hr_proportion = params$Hr_proportion[zzz],
      disturb_start_max = 1,                        # time that pressure begins
      offset_start_max = params$offset_start[zzz],  # time that offset starts
      offset_length_max = params$offset_length[zzz],# how long the offset takes
      force_max_K_over_1.sim = F,                   # do you force the lh to accomodate habitat values over 1
      HQ_over_1.sim = F)                            # or T
    
    good_df <- do.call(rbind, temp)
    
    rm(temp)

    # calculte the percent of simulations that achieved NNL
    good_df$percent_no_net_loss <- nrow(good_df[good_df$end.abund >= 1,]) /
                                     nrow(good_df)
    return(good_df)
    
  })
  
  stopCluster(cl)
  
  m-Sys.time()
  
  # save data as csvs
  good_df_all <- do.call(rbind, offset_ind_sims)
  name <- paste0("results/r value ", r[mm], " ind pop sims.csv")

  # write CSV  
  write.csv(good_df_all, name, row.names=F)
  
}

################################################################################