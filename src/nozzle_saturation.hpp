#pragma once
#include "thermo.hpp"
#include "ps.hpp"

namespace ethermo {
// Caller owns the verified V,T chamber throughout the nozzle search.
// One pure liquid and its ideal vapor share the same element inventory.
struct NozzleSaturation {
    const Result* chamber{};
    Result at_temperature(const Request& inlet,double t,const std::vector<Species>& data) const;
    PSResult at_pressure(const PSRequest&,const std::vector<Species>& data) const;
};
}
