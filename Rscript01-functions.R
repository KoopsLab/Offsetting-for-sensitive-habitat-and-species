################################################################################
#        1         2         3         4         5          6        7         8                   
#2345678901234567890123456789012345678901234567890123456789012345678901234567890
################################################################################
# Functions to support and execute simulations 
#-------------------------------------------------------------------------------

# Function to estimate the uncertainty compensation ratio
CRu.f <- function(
    mu.i = 0.5, # Impact mean
    CV.i = 0.5, # Impact CV - uncertainty in mean
    mu.o = 0.5, # Offset mean
    CV.o = 0.5, # Offset CV - uncertainty in mean
    n = 10000,  # number of draws
    p = 0.8     # equivalency threshold
) {

  # generate impact/offset distributions
  # Impact
  di = rlnorm(n, meanlog = mu.i, 
              sdlog = sqrt(log(CV.i^2+1)))
  # Offset
  do = rlnorm(n, meanlog =  mu.o, 
                sdlog =  sqrt(log(CV.o^2+1)))

  # Compensation multiplier distribution
  M = di/do # CR dist'n
  
  # Output
  list(
    CR = round(quantile(M, p) ,2),
    impact = di,
    offset = do,
    offset_CR = do*round(quantile(M, p) ,2)
  )
}

# generate the habitat time series of disturbance - offset
# based on which_CR, returns a time series with and without the CR applied
# and which_CR controls which type of multiplier is used
habitat_gen_f <- function(
    time_step = 0:25,    # length of time series
    Ho,                  # initial habitat condition
    Hp,                  # habitat response to pressure
    Hr,                  # recovery in habitat
    which_CR,            # either time, unc, or both
    CR_valu,             # if CR was calculated in advance, use this value
    loss.sd.valu = 0,    # CV for disturbance
    offset.sd.valu = 0.4,# CV for offset
    threshold = 0.8,     # equivalency threshold. 1 - risk tolerance
    distrub_start,       # time that pressure begins
    offset_start,        # time that pressure stops
    offset_length){      # how long offset takes
  
  # when setting uncertainty multiplier, the assumption is that the offset
  # will completely make up for the disturbance, so Hr must be set to 1
  if(which_CR=="unc" | which_CR=="both"){
    Hr = 1
  }
  
  # some values are adjusted for calculations so they match expected values
  offset_length_good = offset_length + 1    # add one to account for 1 year lag
  offset_end = offset_start + offset_length # the year the offset will fully work
  offset_start_good = offset_start - 1      # subtract 1 year to account for 1 year lag
  # recover time series
  
  # calculate time-lag CR
  if(which_CR == "time"){
    
    # make the sequence of habitat values while the offset is occurring
    # and increasing the habitat condition
    my_seq <- c(seq(Ho, 1 + (Hr - Hp), length.out = offset_length_good), 
                1 + (Hr - Hp))
    
    #  make empty vector to store the total habitat recovery if CR not used
    recov <- NULL
    
    # for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)) {
      # if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                    Ho, # default to initial value
                  
                    # if its past the time to start offsetting
                    # refer to the sequence of recovery
                    ifelse(time_step[i] > offset_start_good & 
                             time_step[i] < offset_end,
                         
                            my_seq[time_step[i] - offset_start_good],
                         
                            #otherwise, the maximum recovered values is achieved
                            1 + (Hr - Hp)))
      #save each timestep
      recov <- c(recov, new)
    }
    
    # for calculating the CR, modify the recovery regime slightly and rescale it
    cr_recov <- recov[-1]-1
    
    # scale cr between 0 and Hr
    cr_recov <- rescale(cr_recov, to = c(0, 1))
    
    # calculate the habitat damage (with 1 being the most damaged)
    # to 0 (not damaged yet) based on what year the disturbance starts
    if(distrub_start > 1){
      cr_disturb <- c(rep(0, distrub_start - 1),
                      rep(1, length(time_step) - distrub_start))
    } else {
      cr_disturb <- rep(1, length(time_step) - 1)
    }
    
    #calculate the time delay multiplier
    CR.time <- sum(cr_disturb) / sum(cr_recov)
    
    # if the predicted CR is less than 1, change it to 1
    CR.time <- max(CR.time, 1)

    # recalculate recov if the CR is used
    max.recov <- CR.time + (1 - (Hp * CR.time))
    
    # recovery sequence if CR is used
    my_seq_CR <- c(seq(Ho, max.recov,
                       length.out = offset_length_good),
                   max.recov)
    
    # make empty vector to store habitat recovery if CR is used
    recov.CR <- NULL
    
    # for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)) {
      
      # if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                    Ho, #default to initial value
                  
                  # if its past the time to start offsetting
                  # refer to the sequence of recovery
                  ifelse(time_step[i] > offset_start_good & 
                           time_step[i] < offset_end,
                         my_seq_CR[time_step[i] - offset_start_good],
                         
                         #otherwise, the maximum recovered values is achieved
                         max.recov))
      # save each timestep
      recov.CR <- c(recov.CR,new)
    }
    
    # end of time only cr###
  } else {
    # CR is not only time CR
    
    # calculate uncertainty multiplier/generate actual recovery
    loss <- (1 - Hp)
    
    offset <- loss * Hr
    
    loss.sd <- loss * loss.sd.valu 
    
    offset.sd <- offset * offset.sd.valu
    
    # calculate CR and impact and offset values
    mm <- CRu.f(
      mu.i = log(loss^2 / sqrt(loss.sd^2 + loss^2)),      # Impact mean
      CV.i = loss.sd.valu,                                # Impact CV - uncertainty in mean
      mu.o = log(offset^2 / sqrt(offset.sd^2 + offset^2)),# Offset mean
      CV.o = offset.sd.valu,                              # Offset CV - uncertainty in mean
      n = 2,                                              # number of draws
      p = threshold                                       # equivalency threshold
    )
    # actual CR being used is the provided CR
    CR.unc <- CR_valu
    
    # ensure > 1
    if(CR.unc < 1){
      CR.unc = 1
    }
    
    # set a new maximum recovery based on the offset histogram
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
      
      #if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                  Ho, # default to initial value
                  
                  # if its past the time to start offsetting
                  # refer to the sequence of recovery
                  ifelse(time_step[i] > offset_start_good & 
                           time_step[i] < offset_end,
                         my_seq[time_step[i] - offset_start_good],
                         # otherwise, the maximum recovered values is achieved
                         1 + new_recov))
      
      #save each time step
      recov <- c(recov, new)
    }
    
    # if time CR is also used, calculate that and calculate new recovery value
    # Otherwise, just scale recovery value by CR
    if(which_CR == "both"){
      
      #for calculating the CR:
      cr_recov <- recov[-1] - 1
      
      # scale cr between 0 and Hr
      cr_recov <- rescale(cr_recov, to = c(0, 1))
      
    
      if(distrub_start > 1){
        cr_disturb <- c(rep(0, distrub_start - 1),
                        rep(1, length(time_step) - distrub_start))
      } else{ 
        cr_disturb <- rep(1, length(time_step) - 1)
      }
      
      CR.time <- sum(cr_disturb) / sum(cr_recov)
      
      # ensure >= 1
      if(CR.time < 1) {
        CR.time = 1
      }
      
      cr_recov <- 1 + (new_recov * CR.unc * CR.time)
      
    } else {
      
      #multiply recovery value by just the CR for uncertainty
      cr_recov <- 1 + (new_recov * CR.unc)
      
    }
    
    # new recovery time series if the CR is used
    my_seq_CR <- c(seq(Ho, cr_recov, length.out = offset_length_good), cr_recov)
  
    # make empty vector for if the CR is used 
    recov.CR <- NULL
    
    # for each step in the time series, calculate the offsetting value
    for(i in 1:length(time_step)){
      #if its before the offset starts, the population hasn't changed yet
      new <- ifelse(time_step[i] <= offset_start_good, 
                    Ho, #default to initial value
                  
                    #if its past the time to start offsetting
                    #refer to the sequence of recovery
                    ifelse(time_step[i] > offset_start_good & 
                             time_step[i] < offset_end,
                           my_seq_CR[time_step[i] - offset_start_good],
                           #otherwise, the maximum recovered values is achieved
                           cr_recov))
      
      # save each time step
      recov.CR <- c(recov.CR, new)
    }
  }
  
  # calculate disturbance time series
  if(which_CR == "time"){
    # disturbance 
    # assume the distrubance is only one year
    disturb <- ifelse(time_step < distrub_start, # time step less than pressure start
                      Ho,                        # default to initial value
                      Hp)                        # otherwise the disturbance has happened
    
  } else {
    # disturbance 
    # assume the disturbance is only one year
    
    # disturbance cv is set to 0, so this is the same as 1-Hp for impact value
    disturb <- ifelse(time_step < distrub_start, # timestep less than pressure start
                      Ho,                        # default to initial value
                      1 - mm$impact[1])          # otherwise the disturbance has happened
  }
  
  # the total habitat time series
  t_s <- (recov + disturb) - 1
  
  #the total habitat time series if the CR is used
  t_s.CR <- (recov.CR + disturb)-1
  
  # calculate the sensitivity frameworks
  # first, scale the time to match the time horizon
  th <- length(time_step) - 1 #minus q for the initial time
  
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
  R <- Hp_hat # assume pressure is 1
  
  # resilience
  L <- Hr_hat / tr_hat
  
  # recoverability
  C <- Hr_hat / Hp_hat
  
  # Impact
  I = Hp_hat - Hr_hat + (Hr_hat * td_hat) + ((tr_hat * Hr_hat) / 2)
  
  # return the correct value of the total multiplier applied to the recovery
  if(which_CR == "unc"){
    CR = CR.unc
  }else if(which_CR=="both"){
    CR = CR.unc * CR.time
  } else{
    CR = CR.time
  }

  # return list of values
  return(list(time_series = t_s,            # time series without CR
              time_series_CR = t_s.CR,      # time series with CR
              disturb_start = distrub_start,# year disturbance started
              offset_start = offset_start,  # year offset started
              offset_length = offset_length,# length of offset
              Ho = Ho,                      # initial habitat condition
              Hp = Hp,                      # how bad habitat condition dropped
              Hr = Hr,                      # how much habitat recovered (before CR)
              to = to,                      # proportion when disturbance stared
              td = td,                      # proportional when offset started
              tr = tr,                      # proportional when recovery finished
              R = R,                        # habitat resistance
              L = L,                        # habitat resilience
              C = C,                        # habitat recoverability
              I = I,                        # total impact to habitat
              CR = CR))                     # CR used to make CR timeseries
}


# Function to generate how the variable reacts to a given habitat condition
var_habitat_effect <- function(
    max_var,         # variable before habitat changes
    min_var,         # variable at minimum habitat value
    H_decline_begins,# what value the decline starts
    H_decline_ends,  # what value the decline ends * must be smaller than decline begins*
    habitat_value){  # what is current habitat value
  
  # initial value continues until the decline begins
  # then the decline occurs, which then remains the minimum value
  
  # the decline is linear set to:
  df <- data.frame(var = c(max_var, min_var),
                   H_values = c(H_decline_begins,
                                H_decline_ends))
  
  # relationship between variable and habitat condition
  value <- lm(var ~ H_values, data = df)
  
  # if the habitat value is less than the start of the decline
  # it is just set to the max value
  var_value <- ifelse(habitat_value > H_decline_begins,
                      max_var,
                      #if the habitat value is in between values
                      ifelse(habitat_value <= H_decline_begins &
                             habitat_value >= H_decline_ends,
                           # then the regression is used to get the decline
                           predict(value,
                                   newdata = list(H_values=habitat_value)),
                           # otherwise, the value is the minimum value
                           min_var))
  
  return(var_value)
  
}

# generates random life history sensitivity for a given simulation
gen_lh_values <- function(
    r_value,               # r value 
    rep_K = F,             # does K-habitat relationship value change between simulations
    min_K,                 # min K value, 
    max_K,                 # the maximum K when habitat quality can go over 1
    HQ_over_1 = F,         # can the habitat go over 1
    max_start_decline = 2, # highest habitat condition habitat can be
    force_max_K_over_1 = F,# does K-habitat relationship have to overlap 1
    duplicate = F,         # if false, each population is unique. otherwise, 
                           # the number duplicate is corresponds to how many duplication
    sims){                 # number of sims
  
  # if the habitat value cannot be over 1
  if(HQ_over_1 == F){ 
    
    # if the rep_K is true then the value is the same for all simulations
    if(rep_K == T){
      
      min_K_values <- rep(min_K, length = sims)
      max_K_values <- rep(max_K, length = sims)
      
      #i n this case, the decline starts immediately and continues to 0
      start_K_decline <- rep(1, sims)
      end_K_decline <- rep(0, sims)
    
    # if rep_K is false, then each K value is random  
    } else {
      
      # the max K value is always 10000
      max_K_values <- round(sapply(1:sims, function(x){
         runif(1, max_K, max_K)
        }), 0)
      
      # generate the minimum value, with an absolute minimum specificed 
      # by the function
      min_K_values <- round(runif(sims, min_K, max_K * 0.95), 0)
      
      # when does the K value start declining
      start_K_decline <- runif(sims, 0.051, 1)
      end_K_decline <- sapply(1:sims, function(x) {
        runif(1, 0.01, start_K_decline [x])
      })
      
    }
  
    # calculate the minimum K relative to maximum K
    rel.min.K <- min_K_values / max_K_values
    
    # slope of the K relationship. standardized to max K = 1
    slope.K.relation <- ((max_K_values-min_K_values) / max_K_values) /
                        (start_K_decline - end_K_decline)
    
    # where the midpoint of the slope occurs (relative to habitat
    # variable quality)
    slope.K.midpoint <- (start_K_decline + end_K_decline) / 2

    if(duplicate != FALSE){
      # if we are duplicating the data
      initial_list <- list(r_value = rep(r_value, duplicate),
                           min_K_values = rep(min_K_values, duplicate),
                           max_K_values = rep(max_K_values, duplicate),
                           start_K_decline = rep(start_K_decline, duplicate),
                           end_K_decline = rep(end_K_decline, duplicate),
                           rel.min.K = rep(rel.min.K, duplicate),
                           slope.K.relation = rep(slope.K.relation, duplicate),
                           slope.K.midpoint = rep(slope.K.midpoint, duplicate))
      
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
  
  # if habitat and me > 1  
  } else {
    
    # if the rep_K is true then the value is the same for all simulations
    if(rep_K == TRUE){
      min_K_values <- rep(min_K, length = sims)
      max_K_values <- rep(max_K, length = sims)
      # K now starts declining when the habitat is at 2
      start_K_decline <- rep(max_start_decline, sims)
      end_K_decline <- rep(0, sims)
    
    # if rep_K is false, then each K value is random  
    } else {
      rel.min.K <- -1
      #ensure relative minimum K is within limits of 0.05 and 0.95
      while(rel.min.K < 0.05 |
            rel.min.K > 0.95){
        # the max K value is always 10000
        max_K_values <- round(
          sapply(1:sims,function(x){
            runif(1, max_K ,max_K)}), 
          0)
        
        #minimum K value
        min_K_values <- round(runif(sims,min_K,max_K*0.95), 0)
        
        # when does the K value start declining
        # if we want to force it to start increasing above 1
        if(force_max_K_over_1 == T){
          start_K_decline <- runif(sims, 1.05, max_start_decline)
          
        } else {
          # otherwise, the decline can start most places betwen 0-2
          start_K_decline <- runif(sims, 0.05, max_start_decline)
        }
        
        # the end of the decline must fall beneath 1, but be smaller than
        # the start of the decline
        end_K_decline <- numeric(1:sims)
        
        for(i in 1:sims){
          if(start_K_decline[i] >= 1) {
            # K must decline if the habitat is less than 1
            end_K_decline[i] <- runif(1, 0.05, 0.95)
          } else {
            #otherwise the max decline is when r starts declining
            end_K_decline[i] <- runif(1, 0.05, start_K_decline[i])
          }
        }
        
        # scale rel.min.K by the value when habitat condition is 1
        
        # generates how the variable reacts to a given habitat value
        K_at_1 = var_habitat_effect(
          max_var = max_K_values,            # variable before habitat changes
          min_var = min_K_values,            # variable at minimum habitat value
          H_decline_begins = start_K_decline,# what value the decline starts
          H_decline_ends = end_K_decline,    # what value the decline ends
                                             # *decline ends must be smaller than decline begins*
          habitat_value = 1)
        
        # calculate values minimum K relative to maximum K
        rel.min.K <- min_K_values / K_at_1
        
      }
      
      # slope of the K relationship. standardized to max K = 1
      slope.K.relation <- ((max_K_values-min_K_values) / max_K_values) /
                          (start_K_decline - end_K_decline)
      
      # where the midpoint of the slope occurs (relative to habitat
      # variable quality)
      slope.K.midpoint <- (start_K_decline + end_K_decline) / 2
      
      # output
      if(duplicate != F){
        
        # if the lh list is being duplicated for multiple habitat trials
        initial_list <- list(
          r_value = r_value,
          min_K_values = rep(min_K_values, duplicate),
          max_K_values = rep(max_K_values, duplicate),
          start_K_decline = rep(start_K_decline, duplicate),
          end_K_decline = rep(end_K_decline, duplicate),
          rel.min.K = rep(rel.min.K, duplicate),
          slope.K.relation = rep(slope.K.relation, duplicate),
          slope.K.midpoint = rep(slope.K.midpoint, duplicate))
        
        return(initial_list)
        
      } else {
       
        # no duplications, good to return list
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
}

# Function that perform actual time simulation
run_simulation <- function(
    i,                 # given trial
    use_CR,            # Boolean for if the CR time series is used for habitat
    habitat_timeseries,# list of habitat variables
    lh_values,         # list of r and K variables
    times,             # how long is simulation
    mod_eqns,          # function that describes the differential equations
    pars){             # parameter vector
  
  if(use_CR == F){
    # need to generate new K and r values for each sim i
    habitat_timeseries_sim <- c(habitat_timeseries$time_series)
    
  } else {
    habitat_timeseries_sim <- c(habitat_timeseries$time_series_CR)
  }
  
  # calcualte the K values over the length of the simulation
  K_value <- var_habitat_effect(max_var = lh_values$max_K_values[i],
                                min_var = lh_values$min_K_values[i],
                                H_decline_begins = lh_values$start_K_decline[i],
                                H_decline_ends = lh_values$end_K_decline[i],
                                habitat_value = habitat_timeseries_sim)
  
  # remake pars list to include the variable K values
  pars_list <- as.list(pars)
  
  # carrying capacity
  pars_list$K_value <- K_value
  
  # set initial K value to the first value
  yini <- c(N = K_value[1])
  
  # perform simulation
  out   <- ode(y = yini,          # initial values
               times = times,     # length of simulation
               func = mod_eqns,   # equations for each variable
               parms = pars_list) # parameters
  out <- as.data.frame(out)       # set as df
  
  # save which trial for future use
  out$trial <- i
  
  return(out)
}

# includes a full simulation from habitat generation to measuring
# and calculating population response
full_simulation <- function(
    i,                         # which simulation
    time_series_length = 25,   # offset time horizon
    length_of_sim,             # total length of time of simulation
    CR_value,                  # multiplier value
    use_CR_timseries = "no CR",# options for which CR to use: "no CR" "time CR" "unc CR" "both CR"
    unc_CR_threshold = 0.8,    # equivalency threshold (1-risk tolerance)
    loss.sd.value = 0,         # cv of impact to calculate CR
    offset.sd.value = 0.4,     # cv of offset to calculate CR
    mod_eqns.sim = mod.eqns,   # the call to the differential equations
    rep_K.sim = F,             # is K value static between simulations
    r.sim = 0.2,               # r value
    min_K.sim = 100,           # minimum K value. if rep_K = F this is the smallest possible value
    max_K.sim = 10000,         # max K value. if rep_K=T this is the max  value vary_recovery=F, #should the offset always work 100%?
    Hp_min = NA,               # set the minimum habitat value. if NA, its random
    disturb_start_min = 1,     # earliest disturbance year if random
    disturb_start_max = 5,     # time that disturbance begins
    vary_disturb_start = F,    # should the disturbance start vary
    offset_start_min = 1,      # earliest offset can start
    offset_start_max = 5,      # max time that offset starts
    offset_length_min = 3,     # fastest time to offset completion
    offset_length_max = 10,    # longest time to offset completion
    vary_offset = F,           # should offset start and length vary
    force_max_K_over_1.sim = F,# do you force the lh to accommodate habitat values over 1
    HQ_over_1.sim = F          # can the habitat go over 1
    ) 
{
  
  # set the minimum habitat value reached
  # if no value is given, randomly choose it
  if(is.na(Hp_min) == FALSE) {
    Hp_s <- Hp_min
  } else {
    Hp_s <- runif(1, 0.05, 0.95)
  }
  
  # if the timing of the disturbance varies, allow it to be random
  if(vary_disturb_start == T){
    good_disturb_start = round(runif(1, disturb_start_min,disturb_start_max), 0)
  # if rep_K is false, then each K value is random
  } else {
    good_disturb_start = disturb_start_max
  }
  
  # if the timing of the offset start and length time, allow to be random
  if(vary_offset){
    good_offset_start=round(runif(1, offset_start_min, offset_start_max), 0)
    good_offset_length = round(runif(1, offset_length_min, offset_length_max), 0)
  # other use chosen value  
  } else {
    good_offset_start = offset_start_max
    good_offset_length = offset_length_max
  }
  
  # see if the offset and impact start the same year
  # and make that year 1
  if(good_offset_start == good_disturb_start){
    good_disturb_start = 1
    good_offset_start = 1
  }
  
  # this series of if else statements calculates the habitat condition timeseries
  # either using the selected CR method, and accounting for if the recovery
  # should be "perfect" or imperfect
  
  # length of time series
  time_step.vec <- seq(0, time_series_length, length.out = time_series_length + 1)
  
  if(use_CR_timseries == "unc CR"){
    which_CR.val = "unc"
  } else if(use_CR_timseries=="both CR"){
    which_CR.val = "both"
  } else if (use_CR_timseries=="time CR"){
    which_CR.val = "time"
  } else if (use_CR_timseries=="no CR") { 
    which_CR.val = "unc"
  }
  
  H_time_series <- habitat_gen_f(
    time_step = time_step.vec, # length of time series
    Ho = 1,                                               # initial habitat condition
    Hp = Hp_s,                                            # habitat response to pressure
    Hr = 1,                                               # recovery in habitat
    which_CR = which_CR.val,                                     # CR used    
    CR_valu = CR_value,                                   # CR value
    loss.sd.valu = loss.sd.value,                         # CV for disturbance
    offset.sd.valu = offset.sd.value,                     # CV for offset
    threshold = unc_CR_threshold,                         # equivalency threshold. 1 - risk tolerance
    distrub_start = good_disturb_start,                   # time that pressure begins
    offset_start = good_offset_start,                     # time that pressure stops
    offset_length = good_offset_length)                   # how long offset takes
  
  # add post recovery years to match length of sim
  H_time_series$time_series <- 
    c(H_time_series$time_series,                   # disturbance-offset
      rep(tail(H_time_series$time_series,1),       # recovered years
          (length_of_sim + 1) - (time_series_length+1))
      )
      
  H_time_series$time_series_CR <- 
    c(H_time_series$time_series_CR,
      rep(tail(H_time_series$time_series_CR,1), 
          (length_of_sim+1) - (time_series_length+1)))
  
  
  # generate the one population. only K can vary here
  lh_values <- gen_lh_values(r_value = r.sim,
                           rep_K = rep_K.sim,
                           min_K = min_K.sim,
                           max_K = max_K.sim,
                           max_start_decline = 2,
                           force_max_K_over_1 = force_max_K_over_1.sim,
                           HQ_over_1 = HQ_over_1.sim,# can the habitat go over 1
                           sims = 1)                 # only one unique population

  # set how long each time series runs for
  times <- seq(0, length_of_sim, 
               length.out = length_of_sim+1)
  
  # set initial parameters
  pars <- c(K = lh_values$max_K_values[1], # carrying capacity
            r= r.sim)                      # pop growth rate
  
  if(use_CR_timseries == "no CR"){
    # generate the time series outputs for each habitat time series
    out_sims <- lapply(1:1, run_simulation,
                       habitat_timeseries=H_time_series,
                       use_CR = F,
                       mod_eqns = mod_eqns.sim,
                       lh_values = lh_values,
                       pars = pars,
                       times = times)
    time_ser <- H_time_series$time_series

  } else {
    # any CRs used
    out_sims <- lapply(1:1, run_simulation,
                     habitat_timeseries = H_time_series,
                     use_CR = T,
                     mod_eqns = mod_eqns.sim,
                     lh_values = lh_values,
                     pars = pars,
                     times = times)
    time_ser <- H_time_series$time_series_CR
  }
  
  # if the ode function could not converge on the equations, it may error
  # "save' the results as NAs to filter out later if it happened
  if(nrow(out_sims[[1]]) < length(times)){
    
    df <- data.frame(trial = i,
                     distrub_start = NA,
                     offset_start = NA,
                     offset_length = NA,
                     max_rel_to_no_disturb = NA,
                     r_value = NA,
                     CR_type = NA,
                     CR = NA,
                     threshold = NA,
                     vary_recovery = NA,
                     offset.sd.value = NA,
                     Hp = NA,
                     Hr = NA,
                     true_Hr = NA,
                     tr = NA,
                     R = NA,
                     L = NA,
                     C = NA,
                     I = NA,
                     min_K_value = NA,
                     max_K_value = NA,
                     start_K_decline = NA,
                     end_K_decline = NA,
                     rel.min.K = NA,
                     slope.K.relation = NA,
                     slope.K.midpoint = NA,
                     recov_time_diff = NA,
                     rate_recovery = NA,
                     end.abund = NA,
                     min.abund = NA)
    
    rm(lh_values, H_time_series, max_rel_to_no_disturb, K_value, 
       recov_time_diff, out_sims)
    gc()
    return(df)
  
  # if the ode function could DID converge on the equation 
  } else {
    
    # for each simulation, get
    # ending relative abundance
    # divided by starting K value to make all values relative and comparable
    end.abund <- sapply(out_sims,function(x){
                        x$N[length(times)]/x$N[1]
                      })
    
    # lowest pop size reached
    min.abund<-sapply(out_sims, function(x){
                        min(x$N)/x$N[1]
                      })
   
    # to get the times, the relative abundances are rounded to 0.01 decimals
    # the time recovery starts the minimum time
    # If multiple minimum values, the largest time value is taken
    # the time recovery finish is the earliest time the largest recovery is reached
    
    # finds the lateset value when pop was at its minimum
    end_dist_time <- sapply(1:length(out_sims), function(x,
                                                         simu = out_sims,
                                                         mini = min.abund){
                            # round the time series results
                            time <- round(simu[[x]]$N / simu[[x]]$N[1], 2)
                            # find which values are equal to the rounded
                            # minimum value
                            value <- which(time == round(mini[x], 2))
                            # return the largest value
                            # if equal to time horizon:
                            # population never recovered
                            return(max(value))
                          })
    
    # similar steps for finding when the population recovered
    end_recov_time <- sapply(1:length(out_sims), function(x,
                                                          simu = out_sims,
                                                          recov = end.abund){
                             # round the time series results
                             time <- round(simu[[x]]$N / simu[[x]]$N[1], 2)
                             # find which values are equal to the rounded
                             # recovery value
                             
                             # but must discount the first 2 years
                             # (before the disruption occured) in case
                             # the population completely recovers
                             # then add the two to the result
                             var = time == round(recov[x] ,2)
                             value <- length(time) - which.min(rev(var) == T) + 2
                             
                             # value<-which(time[-c(1:2)]==round(recov[x],2))+2
                             # return the smallest value
                             # if equal to 3, that means the population never
                             # decreased
                             if(min(value) == 3){
                               value = 1
                             }
                             return(min(value))
                           })
    
    # returns how steep the recovery line was
    rate_recovery <- (end.abund-min.abund)/ (end_recov_time - end_dist_time) 
    
    #compare the time the population took to recover to the time it took for the
    #habitat to recover
    h_recov <- sapply(1:1, function(x,
                                    tim_ser = H_time_series){
                        #get the time series
                        time <- tim_ser$time_series
                        # what is the smallest time value
                        # equal to the recovered amount
                        min_val <- time[length(time)]
                        
                        
                        value <- which(time == min_val)
                        # return the smallest value
                        # if equal to 3, that means the population never
                        # decreased
                        value <- value[-1]
                        
                        if(min(value) == 3 | min(value) == 1){
                          value = 1
                        }
                        
                        return(min(value))
                      })
    
    # recovery time difference: the amount of time it take
    # population to recover vs the habitat
    recov_time_diff <- end_recov_time - h_recov
    
    # note what the K value was before the disturbance
    K_value <- var_habitat_effect(max_var = lh_values$max_K_values,
                                  min_var = lh_values$min_K_values,
                                  H_decline_begins = lh_values$start_K_decline,
                                  H_decline_ends = lh_values$end_K_decline,
                                  habitat_value = 1)
    
    # calculates the population recovery relative to what it would have been
    # if there had been no disturbance
    max_rel_to_no_disturb = signif(cumsum(c(as.numeric(
      sapply(out_sims, function(x){
         x$N
      }))))/cumsum(rep(K_value,length_of_sim+1)),3)
    
    # save what the final value the habitat reached was
    if(use_CR_timseries == "no CR"){
      final_habitat <- tail(H_time_series$time_series, 1)
    } else {
      final_habitat <- tail(H_time_series$time_series_CR, 1)
    }
   
    
    # ratio is the ROT, relative offset timing
    # +1 is because of how the start of offset timing is calculated
    ratio <- signif(
      (H_time_series$offset_start + 1 - H_time_series$disturb_start) / 
        (H_time_series$offset_length), 
      3)
    
    # output
    df <- list(trial = i,
               distrub_start = H_time_series$disturb_start,
               offset_start = H_time_series$offset_start,
               offset_length = H_time_series$offset_length,
               ratio = ratio, #ROT value
               max_rel_to_no_disturb = signif(max_rel_to_no_disturb[length_of_sim+1],3),
               r_value = lh_values$r_value,
               CR_type = use_CR_timseries,
               CR = signif(H_time_series$CR,3),
               threshold = unc_CR_threshold,
               offset.sd.value = offset.sd.value,
               Hi = signif(H_time_series$Hp,3),
               Hr = signif(H_time_series$Hr,3),
               true_Hr = signif(final_habitat,3), #actual final habitat value reached
               tr = signif(H_time_series$tr,3),
               L = signif(H_time_series$L,3),
               C = signif(H_time_series$C,3),
               I = signif(H_time_series$I,3),
               min_K_value = signif(lh_values$min_K_values,3),
               max_K_value = signif(lh_values$max_K_values,3),
               start_K_decline = signif(lh_values$start_K_decline,3),
               end_K_decline = signif(lh_values$end_K_decline,3),
               rel.min.K = signif(lh_values$rel.min.K,3),
               slope.K.relation = signif(lh_values$slope.K.relation,3),
               slope.K.midpoint = signif(lh_values$slope.K.midpoint,3),
               end.abund = signif(end.abund,3),
               min.abund = signif(min.abund,3))
    
    # clena up
    rm(lh_values, H_time_series, max_rel_to_no_disturb, K_value, 
       recov_time_diff, out_sims)
    gc()
    return(df)
   }
}

# differential equations
mod.eqns <- function(Time, State, Pars) {
  with(as.list(c(State, Pars)), {
    # because K is going to be changing over time
    # make sure it is added correctly every time step
    
    #the K_value vector change based on the habitat variable
    
    #updates K every timestep
    K  <- K_value[floor(Time)  + 1]
    
    # calcaultes the pop size
    dN = r*N*(1-(N/K))
    
    # this should return as many variables as you are keeping track of
    # in our case, we are only tracking pop size, so only one variable
    return(list(c(dN)))
  })
}

################################################################################