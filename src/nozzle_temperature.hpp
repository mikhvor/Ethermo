#pragma once
#include "nozzle.hpp"
#include <functional>

namespace ethermo {
// Owned by one DOS nozzle calculation, shared by its pressure probes.
struct FrozenSearch {
    std::vector<std::string>& warnings;
    void warn(std::string message);
    using Selection=std::function<std::vector<std::string>(double,double)>;
    HPResult chamber(const HPRequest&,const std::vector<Species>&,const Selection& select={});
    PSResult equilibrium(const PSRequest&,const std::vector<Species>&);
};
}
