#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

namespace ethermo {
namespace {
constexpr std::size_t slots = 44, fields = 20, blocks = 120;
constexpr std::size_t field_bytes = slots * 4;
constexpr std::size_t block_bytes = fields * field_bytes;
constexpr std::uint32_t phase_unit = 100'000'000;

struct Gas {
    const char* name;
    std::uint32_t element_code, count_code;
    unsigned ranges;
};
// The two integer fields encode ordered atomic numbers and stoichiometric counts in decimal pairs.
// Only these gas identities and their interval counts were matched to the DOS catalog.
constexpr Gas gases[] = {
    {"He",2'00'00'00,1'00'00'00,1}, {"Ne",10'00'00'00,1'00'00'00,1},
    {"Ar",18'00'00'00,1'00'00'00,1}, {"Kr",36'00'00'00,1'00'00'00,1},
    {"Xe",54'00'00'00,1'00'00'00,1}, {"Xe2",54'00'00'00,2'00'00'00,2},
    {"H2O",1'08'00'00,2'01'00'00,1}, {"OH",8'01'00'00,1'01'00'00,2},
    {"H2",1'00'00'00,2'00'00'00,2}, {"O2",8'00'00'00,2'00'00'00,2},
    {"H",1'00'00'00,1'00'00'00,1}, {"O",8'00'00'00,1'00'00'00,1},
    {"HO2",1'08'00'00,1'02'00'00,1}, {"H2O2",1'08'00'00,2'02'00'00,2},
    {"O3",8'00'00'00,3'00'00'00,2},
};
std::uint32_t word(std::string_view bytes, std::size_t offset) {
    const auto* p = reinterpret_cast<const unsigned char*>(bytes.data()+offset);
    return std::uint32_t(p[0]) | (std::uint32_t(p[1]) << 8) | (std::uint32_t(p[2]) << 16) | (std::uint32_t(p[3]) << 24);
}
double real(std::string_view bytes, std::size_t offset) {
    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559, "ASTRA.BAS requires IEEE binary32");
    const auto bits = word(bytes,offset);
    float value;
    std::memcpy(&value,&bits,sizeof(value));
    return value;
}
bool compatible(std::uint32_t code, const std::array<bool,100>& active) {
    if (!code) return false;
    while (code) {
        const auto z = code % 100;
        if (z && !active[z]) return false;
        code /= 100;
    }
    return true;
}
}

std::vector<Species> read_astra_bas_gases(std::string_view bytes, const ElementVector& inventory) {
    if (bytes.size() != blocks * block_bytes) throw std::runtime_error("ASTRA.BAS: incorrect file size for this catalog layout");
    constexpr std::pair<std::string_view,unsigned> supported[] = {{"H",1},{"He",2},{"O",8},{"Ne",10},{"Ar",18},{"Kr",36},{"Xe",54}};
    std::array<bool,100> active{};
    for (std::size_t i=0; i<inventory.size(); ++i) {
        if (!std::isfinite(inventory[i]) || inventory[i]<0) throw std::runtime_error("ASTRA.BAS: invalid input element amount");
        if (inventory[i] == 0) continue;
        const auto it = std::find_if(std::begin(supported),std::end(supported),[&](const auto& entry){return entry.first == element_symbols[i];});
        if (it == std::end(supported)) throw std::runtime_error("ASTRA.BAS: unsupported input element");
        active[it->second] = true;
    }
    std::array<unsigned,std::size(gases)> counts{};
    std::array<double,std::size(gases)> last_upper{};
    std::vector<Species> result;
    for (std::size_t block=0; block<blocks; ++block) {
        for (std::size_t slot=0; slot<slots; ++slot) {
            const auto offset = block * block_bytes + slot * 4;
            const auto identity = word(bytes,offset + 18*field_bytes);
            const auto elements_code = identity % phase_unit;
            if (identity / phase_unit != 2 || !compatible(elements_code,active)) continue;
            const auto counts_code = word(bytes,offset + 19*field_bytes);
            const auto gas = std::find_if(std::begin(gases),std::end(gases),[&](const Gas& g){
                return g.element_code == elements_code && g.count_code == counts_code;
            });
            if (gas == std::end(gases)) throw std::runtime_error("ASTRA.BAS: unrecognized neutral gas for the input elements");
            const auto index = gas-std::begin(gases);
            std::array<double,10> values;
            for (std::size_t f=0; f<values.size(); ++f) values[f] = real(bytes,offset + f*field_bytes);
            if (counts[index] >= gas->ranges || (counts[index] && last_upper[index] != values[0]))
                throw std::runtime_error("ASTRA.BAS: duplicate, unordered or discontinuous gas intervals");
            result.push_back(astra_species_from_fields(gas->name,values,AstraRecordSource::binary_catalog));
            ++counts[index];
            last_upper[index] = values[1];
        }
    }
    for (std::size_t i=0; i<std::size(gases); ++i) {
        if (compatible(gases[i].element_code,active) && counts[i] != gases[i].ranges)
            throw std::runtime_error(std::string("ASTRA.BAS: missing gas intervals for ")+gases[i].name);
    }
    return result;
}
}
