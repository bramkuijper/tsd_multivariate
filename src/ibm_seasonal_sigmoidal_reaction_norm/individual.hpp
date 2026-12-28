#ifndef _INDIVIDUAL_HPP_
#define _INDIVIDUAL_HPP_

#include <random>
#include "parameters.hpp"

class Individual
{

    public:
        bool is_female{true}; // whether individual is female or not
        bool attempted_to_mate{false}; // whether individual has already mated or not
        double a{0.0}; // the sex allocation temperature intercept
        double b{0.0}; // the sex allocation temperature slope
        double phenology_a{0.0}; // inflection point re time of breeding and temperaturue
        double phenology_b{0.0}; // linear slope on temperature
        double depth{0.0};
        double depth_slope{0.0};
        double tmax{0.0}; // max to the per-timestep probability
        double time_threshold{0.0}; // max to the per-timestep probability
       
        Individual(Parameters const &pars, 
                bool const is_female);

        Individual(Individual const &other);

        Individual(Individual const &mom, 
                Individual const &dad,
                Parameters const &par,
                std::mt19937 &rng_r);

        void operator=(Individual const &other);

        double determine_sex(double const temperature);

        double prob_reproduce(double const temperature);

        double calculate_depth(double const temperature);
};


#endif 
