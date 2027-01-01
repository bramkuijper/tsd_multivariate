#!/usr/bin/env python3

import numpy as np
import socket
import datetime
import sys
import copy

# name of the executable
exe_name = "./tsd_seasonal.exe"

# get the timestamp to create output file names
# which will be passed as a command-line argument
date = datetime.datetime.now()
base_name = "sim_seasonal_tsd_" +\
        f"{date:%d}_{date:%m}_{date:%Y}_{date:%H}{date:%M}{date:%S}"

# auxiliary variable counting the number of simulations
# that need to be run 
ctr = 0

#  maximum duration the simulation is running
#max_simulation_time = int(3000)
max_simulation_time = int(5_000_000)

perturbation = False

# annual survival probability of female and male parents
sm = [ 0 ]
sf = [ 0 ]

# optimal temperature of females and males
t_opt_deltas = [0,0.1,0.2,0.3]

t_opt = []

for t_opt_delta_i in t_opt_deltas:
    t_opt += [[0.5,0.5 + t_opt_delta_i],[0.5+t_opt_delta_i, 0.5]]

# width of the selection function
omega = 0.01

# number of simulation replicates
nrep = 5

# how much temperature should change in a particular generation
temp_change = [0.0] #np.linspace(start = 0, stop=1.0,num=60)

# mutation rate of the threshold at which an individual should breed
mu_phenology_a = [0.02]

# mutation rate of the slope determining 
# sensitivity of when an indvidual should breed 
mu_phenology_b = [0.02]

# nest depth mutation rates
mu_depth = [0.0,0.02]
mu_depth_slope = [0.0,0.02]


init_threshold = None

# mutation rate of the threshold 
mu_threshold = None
temp_error =[0.0] #[0,0.01,0.05,0.5,1.0]
cue_error = [0.0] #[0,0.01,0.05,0.5,1.0]

synchronous_mating = 0

# aim for roughly 25000 lines
skip = max([int(round(max_simulation_time / 25000, 0)),1])

simulation_time_change = max_simulation_time + 1000

if perturbation:
    simulation_time_change = max_simulation_time - 1000

for mu_phenology_a_i in mu_phenology_a:
    for mu_phenology_b_i in mu_phenology_b:

        if mu_phenology_b_i > 0:
            init_threshold = 0
            mu_threshold_i = 0
        else:
            init_threshold = 7
            mu_threshold_i = 0.1

        for mu_depth_i in mu_depth:
            for mu_depth_slope_i in mu_depth_slope:

                if mu_depth_slope_i > 0 and mu_depth_i == 0:
                    continue


                for change_i in temp_change:
                    for rep_i in range(0,nrep):
                        for sm_i in sm:
                            for sf_i in sf:
                                if sf_i != sm_i:
                                    continue

                                for t_opt_i in t_opt:
                                    t_opt_fi = t_opt_i[0]
                                    t_opt_mi = t_opt_i[1]

                                    for temp_error_i in temp_error:
                                        for cue_error_i in cue_error:

                                            # get the basename
                                            ctr += 1
                                            base_name_i = base_name + "_" + str(ctr)

                                            print(f"{exe_name} {base_name_i} " \
                                                    f"{max_simulation_time} " \
                                                    f"{simulation_time_change} " \
                                                    f"{sm_i} " \
                                                    f"{sf_i} " \
                                                    f"{omega} " \
                                                    f"{omega} " \
                                                    f"{t_opt_mi} " \
                                                    f"{t_opt_fi} " \
                                                    f"{skip} " \
                                                    f"{change_i} " \
                                                    f"{mu_depth_i} " \
                                                    f"{mu_depth_slope_i} " \
                                                    f"{mu_phenology_a_i} " \
                                                    f"{mu_phenology_b_i} " \
                                                    f"{mu_threshold_i} " \
                                                    f"{temp_error_i} " \
                                                    f"{cue_error_i} " \
                                                    f"{init_threshold} " \
                                                    f"{synchronous_mating} " \
                                                  )
