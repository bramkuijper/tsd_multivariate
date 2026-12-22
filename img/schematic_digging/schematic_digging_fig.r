library("tidyverse")
library("patchwork")

time <- seq(0,100,by=1)
max_t_season <- 50
threshold <- 5
time_perturb <- 40
ylim_set <- ylim(-2,1.5)
time_series_temp <- sin(2 * pi * time / max_t_season)
time_series_perturb <- sin(2 * pi * time / max_t_season) + 
    if_else(time > time_perturb, 0.2, 0)

data <- data.frame(t = time, 
                   temp = time_series_temp, 
                   temp_ptb = time_series_perturb)

# function to plot the male and female fitness curves
fitness_curve <- function(time, temp, t_opt, omega = 0.01) {
    fitness_value <- exp(-0.5*(t_opt - temp)^2/omega)
    fitness_value <- if_else(time %% max_t_season > threshold, fitness_value, 0)
    return(fitness_value)
}

temp_digging <- function(temp, dig_intercept = 0.1, dig_slope = 0.1) {
    depth <- dig_intercept + dig_slope * temp
    depth <- if_else(depth < 0, 0, depth)
    return(temp - depth)
}

### first we consider scenario where females develop at
### hotter temperatures
theta_m = 0.5
theta_f = 0.8 # higher theta is higher optimal temperature
dig_slope = 0.25

data <- data %>% mutate(
    dig = temp_digging(temp = temp_ptb, dig_intercept = 0.15, dig_slope = dig_slope),
    dig_static = temp_digging(temp = temp_ptb, dig_slope = 0),
    male_fitness = fitness_curve(time = t, temp = temp_ptb, t_opt = theta_m),
    female_fitness = fitness_curve(time = t, temp = temp_ptb,t_opt = theta_f),
    male_fitness2 = fitness_curve(time= t, temp = dig, t_opt = theta_m),
    female_fitness2 = fitness_curve(time = t,temp = dig,t_opt = theta_f),
    male_fitness3 = fitness_curve(time = t, temp = dig_static, t_opt = theta_m),
    female_fitness3 = fitness_curve(time = t, temp = dig_static,t_opt = theta_f)
)

no_digging <- ggplot(data = data,
                     mapping = aes(x = t, y = temp_ptb)) +
                 geom_line(linewidth = 1.5) +
    geom_vline(xintercept = c(threshold, max_t_season+threshold), 
               color="grey90") +
    geom_hline(yintercept = theta_m, colour = "lightblue") +
    geom_hline(yintercept = theta_f, colour = "lightpink") +
    geom_line(mapping = aes(x = t, y = male_fitness), color="blue") +
    geom_line(mapping = aes(x = t, y = female_fitness), color="deeppink") +
    theme_classic() +
    labs(title = "no digging") +
    xlim(0,100) +
    ylim_set

plastic <-ggplot(data = data,
       mapping = aes(x = t, y = temp_ptb)) +
    geom_vline(xintercept = c(threshold, max_t_season+threshold), 
               color="grey90") +
    geom_hline(yintercept = theta_m, colour = "lightblue") +
    geom_hline(yintercept = theta_f, colour = "lightpink") +
    geom_line(linewidth = 1.5) +
    geom_line(mapping = aes(x = t, y = male_fitness2), color="blue") +
    geom_line(mapping = aes(x = t, y = female_fitness2), color="deeppink") +
    geom_line(mapping = aes(x = t, y = dig), color="darkgreen") +
    theme_classic() +
    labs(title = "plastic digging") +
    xlim(0,100) +
    ylim_set

nonplastic <- ggplot(data = data,
       mapping = aes(x = t, y = temp_ptb)) +
    geom_vline(xintercept = c(threshold, max_t_season+threshold), 
               color="grey90") +
    geom_hline(yintercept = theta_m, colour = "lightblue") +
    geom_hline(yintercept = theta_f, colour = "lightpink") +
    geom_line(linewidth = 1.5) +
    geom_line(mapping = aes(x = t, y = male_fitness3), color="blue") +
    geom_line(mapping = aes(x = t, y = female_fitness3), color="deeppink") +
    geom_line(mapping = aes(x = t, y = dig_static), color="darkgreen") +
    theme_classic() +
    labs(title = "nonplastic digging") +
    xlim(0,100) +
    ylim_set

no_digging / nonplastic / plastic

ggsave("female_prefer_warmer_schematic.pdf")

theta_f = 0.5
theta_m = 0.8
dig_slope = 0.25

data <- data %>% mutate(
    dig = temp_digging(temp = temp_ptb, 
                       dig_intercept = 0.0, 
                       dig_slope = dig_slope),
    dig_static = temp_digging(temp = temp_ptb, dig_slope = 0),
    male_fitness = fitness_curve(time = t, temp = temp_ptb, t_opt =theta_m),
    female_fitness = fitness_curve(time = t, temp = temp_ptb,t_opt = theta_f),
    male_fitness2 = fitness_curve(time= t, temp = dig, t_opt = theta_m),
    female_fitness2 = fitness_curve(
        time = t,
        temp = dig,
        t_opt = theta_f, 
        omega = 0.01),
    male_fitness3 = fitness_curve(time = t, 
                                  temp = dig_static, 
                                  t_opt =theta_m),
    female_fitness3 = fitness_curve(time = t, 
                                    temp = dig_static,
                                    t_opt = theta_f, 
                                    omega = 0.01)
)

no_digging <- ggplot(data = data,
                     mapping = aes(x = t, y = temp_ptb)) +
                 geom_line(linewidth = 1.5) +
    geom_vline(xintercept = c(threshold, max_t_season+threshold), 
               color="grey90") +
    geom_hline(yintercept = theta_m, colour = "lightblue") +
    geom_hline(yintercept = theta_f, colour = "lightpink") +
    geom_line(mapping = aes(x = t, y = male_fitness), color="blue") +
    geom_line(mapping = aes(x = t, y = female_fitness), color="deeppink") +
    theme_classic() +
    labs(title = "no digging") +
    xlim(0,100) +
    ylim_set

plastic <-ggplot(data = data,
       mapping = aes(x = t, y = temp_ptb)) +
    geom_vline(xintercept = c(threshold, max_t_season+threshold), 
               color="grey90") +
    geom_hline(yintercept = theta_m, colour = "lightblue") +
    geom_hline(yintercept = theta_f, colour = "lightpink") +
    geom_line(linewidth = 1.5) +
    geom_line(mapping = aes(x = t, y = male_fitness2), color="blue") +
    geom_line(mapping = aes(x = t, y = female_fitness2), color="deeppink") +
    geom_line(mapping = aes(x = t, y = dig), color="orange") +
    theme_classic() +
    labs(title = "Plastic") +
    xlim(0,100) +
    ylim_set

nonplastic <- ggplot(data = data,
       mapping = aes(x = t, y = temp_ptb)) +
    geom_vline(xintercept = c(threshold, max_t_season+threshold), 
               color="grey90") +
    geom_hline(yintercept = theta_m, colour = "lightblue") +
    geom_hline(yintercept = theta_f, colour = "lightpink") +
    geom_line(linewidth = 1.5) +
    geom_line(mapping = aes(x = t, y = male_fitness3), color="blue") +
    geom_line(mapping = aes(x = t, y = female_fitness3), color="deeppink") +
    geom_line(mapping = aes(x = t, y = dig_static), color="orange") +
    theme_classic() +
    labs(title = "Non-plastic") +
    xlim(0,100) +
    ylim_set

no_digging / nonplastic / plastic

ggsave("male_prefer_warmer_schematic.pdf")