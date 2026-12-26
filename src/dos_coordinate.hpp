#pragma once
#include <charconv>
#include <stdexcept>
#include <string>

namespace ethermo {
// Distinct inputs can be closer than twelve significant digits. Keep
// them distinguishable when the displayed value is copied back to an INP.
inline std::string report_coordinate(double value_in_units) {
    char buffer[64];
    const auto value=std::to_chars(buffer,buffer+sizeof(buffer),value_in_units,std::chars_format::general);
    if(value.ec!=std::errc{})throw std::runtime_error("Cannot format DOS coordinate");
    return {buffer,value.ptr};
}
}
