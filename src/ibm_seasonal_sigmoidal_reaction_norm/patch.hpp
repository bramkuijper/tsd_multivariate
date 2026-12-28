#ifndef _PATCH_HPP_
#define _PATCH_HPP_

#include <vector>
#include "individual.hpp"
#include "parameters.hpp"

class Patch
{

    public: 
        double temperature{0.0};
        std::vector <Individual> females{};
        std::vector <Individual> female_survivors{};
        std::vector <Individual> female_juveniles{};

        std::vector <Individual> males{};
        std::vector <Individual> male_survivors{};
        std::vector <Individual> male_juveniles{};
        std::vector <int> available_local_males{};

        Patch(Parameters const &par);


};

#endif
