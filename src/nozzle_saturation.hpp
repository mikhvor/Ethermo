#pragma once
#include "thermo.hpp"
#include "ps.hpp"

namespace ethermo {
// Caller owns the verified chamber throughout the nozzle search.
// A pure vapor can enter the two-phase region on cooling.
struct NozzleSaturation {
    const Result* chamber{};
    Result at_temperature(const Request& inlet,double t,const std::vector<Species>& data) const;
    PSResult at_pressure(const PSRequest&,const std::vector<Species>& data) const;
};
}
