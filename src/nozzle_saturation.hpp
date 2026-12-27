#pragma once
#include "thermo.hpp"
#include "ps.hpp"

namespace ethermo {
// A requested pressure strictly inside a jump of the saturation curve.
// This is distinct from an unsuccessful search or an exhausted budget.
struct SaturationPressureGap final : InverseRootNotBracketed {
    double pressure_Pa;
    SaturationPressureGap(double pa,const std::string& message)
        : InverseRootNotBracketed(message), pressure_Pa(pa) {}
};

// Caller owns the verified chamber throughout the nozzle search.
// A pure vapor can enter the two-phase region on cooling.
struct NozzleSaturation {
    const Result* chamber{};
    Result at_temperature(const Request& inlet,double t,const std::vector<Species>& data) const;
    PSResult at_pressure(const PSRequest&,const std::vector<Species>& data) const;
};
}
