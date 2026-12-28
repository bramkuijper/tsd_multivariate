#include <algorithm>
#include <random>
#include <cmath>
#include "individual.hpp"
#include "parameters.hpp"

Individual::Individual(Parameters const &params, bool const is_female) :
    is_female{is_female},
    a{params.init_a}, // pivotal temp 
    b{params.init_b}, // temp sensitivity (sigmoidal)
    phenology_a{params.init_t}, // timing intercept
    phenology_b{params.init_tb}, // timing slope on perceived temp
    depth{params.init_depth}, //digging depth
    depth_slope{params.init_depth_slope}, // digging depth slope depending on temp
    tmax{params.init_tmax}, // asymptote to the probability of breeding
    time_threshold{params.init_time_threshold} // when probabilities should start to be applied
{}

// copy constructor
Individual::Individual(Individual const &other) :
    is_female{other.is_female},
    attempted_to_mate{other.attempted_to_mate},
    a{other.a},
    b{other.b},
    phenology_a{other.phenology_a},
    phenology_b{other.phenology_b},
    depth{other.depth},
    depth_slope{other.depth_slope},
    tmax{other.tmax},
    time_threshold{other.time_threshold}
{
}

// birth constructor
Individual::Individual(Individual const &mom,
        Individual const &dad,
        Parameters const &par,
        std::mt19937 &rng_r) :
    is_female{true} // by default individual is female until sex is determined
{
    std::uniform_real_distribution uniform{0.0,1.0};
    std::normal_distribution normal{0.0, par.sdmu};

    // inherit haploid traits
    a = uniform(rng_r) < 0.5 ? dad.a : mom.a; // pivotal temperature
    b = uniform(rng_r) < 0.5 ? dad.b : mom.b; // sex alloc slope on temperature
    phenology_a = uniform(rng_r) < 0.5 ? dad.phenology_a : mom.phenology_a; // timing of reproduction, intercept
    phenology_b = uniform(rng_r) < 0.5 ? dad.phenology_b : mom.phenology_b; // timing of reproduction, plasticity
    depth = uniform(rng_r) < 0.5 ? dad.depth : mom.depth;
    depth_slope = uniform(rng_r) < 0.5 ? dad.depth_slope : mom.depth_slope;
    tmax = uniform(rng_r) < 0.5 ? dad.tmax : mom.tmax; // timing of reproduction, max prob per timestep
    time_threshold = uniform(rng_r) < 0.5 ? dad.time_threshold : mom.time_threshold; // timing of threshold, probability after which things become nonzero

    // mutate the intercept
    if (uniform(rng_r) < par.mu_a)
    {
        a += par.sdmu * normal(rng_r);

        a = std::clamp(a, par.ab_range[0], par.ab_range[1]);
    }

    // mutate the threshold above which individuals develop as male
    if (uniform(rng_r) < par.mu_b)
    {
        b += par.sdmu * normal(rng_r);
        b = std::clamp(b, par.ab_range[0], par.ab_range[1]);
    }

    if (uniform(rng_r) < par.mu_depth)
    {
        depth += par.sdmu * normal(rng_r);

        if (depth < 0.0)
        {
            depth = 0.0;
        }
    }
    
    if (uniform(rng_r) < par.mu_depth_slope)
    {
        depth_slope += par.sdmu * normal(rng_r);
    }

    // mutate the threshold of the phenology function
    if (uniform(rng_r) < par.mu_phenology_a)
    {
        phenology_a += normal(rng_r);
        phenology_a = std::clamp(phenology_a, par.ab_range[0], par.ab_range[1]);
    }
    
    // mutate the slope of the phenology function
    if (uniform(rng_r) < par.mu_phenology_b)
    {
        phenology_b += normal(rng_r);
        phenology_b = std::clamp(phenology_b, par.ab_range[0], par.ab_range[1]);
    }
    
    if (uniform(rng_r) < par.mu_tmax)
    {
        tmax+=normal(rng_r);

        tmax = std::clamp(tmax, 0.0, 2.0);

    }
    
    if (uniform(rng_r) < par.mu_time_threshold)
    {
        time_threshold += uniform(rng_r) < 0.5 ? -1 : 1;

        double max_t_season_d = static_cast<double>(par.max_t_season);

        time_threshold = time_threshold < 0 ? 0 : (time_threshold > max_t_season_d ? 
                max_t_season_d : 
                time_threshold);
    }
} // end birth constructor


// assignment operator
void Individual::operator=(Individual const &other)
{
    is_female = other.is_female;
    a = other.a;
    b = other.b;
    phenology_a = other.phenology_a;
    phenology_b = other.phenology_b;
    tmax = other.tmax;
    attempted_to_mate = other.attempted_to_mate;
    time_threshold = other.time_threshold;
}

// determine sex of this individual
double Individual::determine_sex(double const temperature)
{
    double p_female = 1.0 / (1.0 + std::exp(-b *(temperature - a)));
    
    return(p_female);
} // end determine_sex

// calculate the depth of the nest
double Individual::calculate_depth(double const temperature)
{
    double nest_depth{depth + depth_slope * temperature};

    if (nest_depth < 0)
    {
        nest_depth = 0.0;
    }

    return(nest_depth);
}

double Individual::prob_reproduce(double const temperature)
{
    // will female reproduce during this time step yes no
    double prob_reproduce = tmax * 
        1.0 / 
        (1.0 + std::exp(
        - phenology_b * (
            temperature - phenology_a)
            )
         );

    return prob_reproduce;
}
