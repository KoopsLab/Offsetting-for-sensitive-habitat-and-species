################################################################################
#        1         2         3         4         5          6        7         8                   
#2345678901234567890123456789012345678901234567890123456789012345678901234567890
################################################################################
# FIGURE 1 - Habitat and species sensitivity plot
# consists to two plots
# - habitat sensitivity
# - species sensitivity
#-------------------------------------------------------------------------------

# clear work space
rm(list = ls()) 

# Set working directory
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# install and load packages
pacman::p_load(ggplot2)
pacman::p_load(ggpubr)
pacman::p_load(tidyverse)
pacman::p_load(ggborderline)
pacman::p_load(multcompView)
pacman::p_load(gtable)
pacman::p_load(cowplot)
pacman::p_load(grid)
pacman::p_load(gridExtra)

#-------------------------------------------------------------------------------
# my ggplot theme

theme_mine <- 
  theme(panel.border = element_rect(color = "black",linewidth = 0.5,fill = NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        panel.background = element_blank(),
        axis.text=element_text(color = "black"))

#-------------------------------------------------------------------------------
# HABITAT SENSITIVITY PLOT
#-------------------------------------------------------------------------------

# habitat values
H0 = 1    # initial habitat state
Hp = 0.25 # habitat response to pressure
Hr = 0.9  # habitat recovery

# time values
th = 17# end of time horizon
tp = 1 # start of disruption #called t0 in Dey et al
td = 3 # offset/recovery starts
tr = 9 # habitat recovery efforts cease

# make the impact shaded polygon
polygon.coords <- data.frame(x=c(1, 1,  td, tr, 17, 17),
                             y=c(1, Hp ,Hp, Hr, Hr, 1))

# Habitat sensitivity plot
habitat_figure <- ggplot(df = data.frame()) + 
  ylab("Habitat Condition") +
  xlab("Time (years)") +
  coord_cartesian(xlim =c (0.5, 18),ylim = c(0, 1.1), clip = "off") + 
  # Reference labels and lines
  # time - impact
  geom_text(aes(y = -0.1, x = 1),
            label = expression(italic("t"["0"]))) +
  geom_segment(aes(x = 1,
                   xend = 1,
                   y = -0.05,
                   yend = 1), linetype = 2) +
  # time - offset start
  geom_text(aes(y = -0.1, x = 3),
            label = expression(italic("t"["d"]))) +
  geom_segment(aes(x = 3,
                   xend = 3,
                   y = -0.05,
                   yend = 1), linetype = 2) +
  # time - offset complete
  geom_text(aes(y = -0.1,x = tr),
            label = expression(italic("t"["r"]))) +
  geom_segment(aes(x = tr,
                   xend = tr,
                   y = -0.05,
                   yend = 1),linetype = 2) +
  # time - time horizon
  geom_text(aes(y = -0.1,x = th),
            label=expression(italic("t"["h"]))) +
  geom_segment(aes(x = th,
                   xend = th,
                   y = -0.05,
                   yend = 1), linetype = 2) +
  # habitat - pressure
  geom_text(aes(y = Hp,x = -0.9),
            label = expression(italic("H"["p"]))) +
  geom_hline(yintercept = Hp,linetype = 3)+
  # habitat - recovery
  geom_text(aes(y = Hr,x=-0.9),
            label = expression(italic("H"["r"]))) +
  geom_hline(yintercept = Hr,linetype = 3)+
  # habitat - initial condition
  geom_text(aes(y = H0,x = -0.9),
            label=  expression(italic("H"["0"]))) +
  geom_hline(yintercept = H0,linetype = 1) +
  # HABITAT CONDITION TREND
  # polygon of impact
  geom_polygon(data = polygon.coords, aes(x = x,y = y),
               fill = "grey", alpha = 1) +
  # add lines to show habitat changes more clearly
  geom_segment(aes(x = 0,
                   y = H0,
                   xend = tp,
                   yend = H0), 
               linewidth=1.5,
               lineend="round")+
  geom_segment(aes(x = tp,
                   y = H0,
                   xend = tp,
                   yend = Hp),
               linewidth = 1.5,
               lineend = "round")+
  geom_segment(aes(x = tp,
                   y = Hp,
                   xend = td,
                   yend = Hp),
               linewidth = 1.5,
               lineend = "round")+
  geom_segment(aes(x = td,
                   y = Hp,
                   xend = tr,
                   yend = Hr),
               linewidth = 1.5,
               lineend = "round")+
  geom_segment(aes(x = tr,
                   y = Hr,
                   xend = th,
                   yend = Hr),
               linewidth =1.5,
               lineend = "round") +
  # Theming
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), 
        axis.text.y = element_blank(),  
        axis.ticks.y = element_blank(), 
        axis.title.x = element_text(margin = margin(t = 20)),
        axis.title.y = element_text(margin = margin(r = 20))
  ) + theme_mine

png("figures/Figure1.png", width = 1600, height = 800, units="px", res = 300)
habitat_figure
dev.off()


#-------------------------------------------------------------------------------
# SPECIES SENSITIVITY PLOT
#-------------------------------------------------------------------------------
# Carrying capacity at habitat value

# decline begins and ends
dec_begin = 1.8
dec_end = 0.6

# K variables
max_var = 1
min_var = 0.2

# habitat condition values
d <- seq(0, 2, length.out = 100)

# Carrying capacity
K <- pmin(
  pmax(
    (min_var - max_var)/ (dec_end - dec_begin) * d - min_var, 
    min_var), 
  max_var)

# organize into data frame
df2 <- data.frame(time = d,
                  pop = K)

min(df2$time[df2$pop == max(df2$pop)])

# Find carrying capacity at initial habitat condition H = 1
K0 = (min_var - max_var)/ (dec_end - dec_begin) * 1 - min_var

# PLOT
pop2_figure <- ggplot() +
  geom_line(data = df2,
            aes(x = time,
                y = pop),
            linewidth = 2) +
  coord_cartesian(xlim = c(0, 2), ylim=c(0.1, 1.1), clip = "off") +
  scale_x_continuous(breaks = c(2, 1,0))+
  xlab("Habitat Condition") +
  ylab(expression("Proportional" ~ italic(" K ")~"value")) +
  # Reference lines and labels
  # H @ Kmax
  geom_text(aes(y = -0.01, x = dec_begin),
            label = expression(italic("H"["maxK"]))) +
  geom_segment(aes(x = dec_begin,
                   xend = dec_begin,
                   y = 0.05,
                   yend = 1),linetype = 2) + 
  # H @ Kmin
  geom_text(aes(y = -0.01, x = dec_end),
            label = expression(italic("H"["minK"]))) +
  geom_segment(aes(x = dec_end,
                   xend = dec_end,
                   y = 0.05,
                   yend = 0.2), linetype = 2) + 
  # Kmin
  geom_text(aes(x = -0.17,y = 0.2),
            label = expression(italic("K"["min"]))) +
  geom_hline(yintercept = 0.2, linetype = 3) +   
  # Kmax
  geom_text(aes(x = -0.17, y = 1),
            label = expression(italic("K"["max"]))) +
  geom_hline(yintercept = 1,linetype = 3) +  
  # K0 - undisturbed carrying capacity
  geom_text(aes(x = -0.17, y = K0),
            label = expression(italic("K"["0"]))) +
  geom_hline(yintercept =  K0, linetype = 3) +  
  # H0
  geom_text(aes(y=-0.01,x=1),
            label=expression(italic("H"["0"]))) + 
  geom_segment(aes(x = 1, xend = 1,
                   y = 0.05, yend = 0.0325)) +
  # Theming
  theme(axis.text.x=element_blank(), #remove x axis labels
        axis.ticks.x=element_blank(), #remove x axis ticks
        axis.text.y=element_blank(),  #remove y axis labels
        axis.ticks.y=element_blank(),  #remove y axis ticks
        axis.title.x = element_text(margin = margin(t = 20)),
        axis.title.y = element_text(margin = margin(r = 25))
  ) + theme_mine

#-------------------------------------------------------------------------------
# COMBINE PLOTS
#-------------------------------------------------------------------------------

full_plot <- ggarrange(habitat_figure,pop2_figure,
                       labels = c("A", "B"),
                       ncol = 1,nrow=2,
                       common.legend = T,
                       legend = "bottom")

#png("figures/Figure1.png", width = 2000, height = 1600, units="px", res = 300)
full_plot
#dev.off()

################################################################################