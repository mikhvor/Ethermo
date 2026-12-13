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
unsigned astra_bas_atomic_number(std::string_view symbol) {
    constexpr std::pair<std::string_view,unsigned> supported[] = {
        {"H",1},{"He",2},{"C",6},{"N",7},{"O",8},{"Ne",10},{"Ar",18},{"Kr",36},{"Xe",54}
    };
    for (const auto& entry : supported) if (entry.first == symbol) return entry.second;
    return 0;
}

namespace {
constexpr std::size_t slots = 44, fields = 20, blocks = 120;
constexpr std::size_t field_bytes = slots * 4;
constexpr std::size_t block_bytes = fields * field_bytes;
constexpr std::uint32_t phase_unit = 100'000'000;

struct Gas {
    const char* name;
    std::uint32_t element_code, count_code;
    unsigned ranges, cation_ranges{}, anion_ranges{};
    bool repeated_fit{};
    unsigned intervals(unsigned phase) const {
        return phase==2 ? ranges : phase==3 ? cation_ranges : anion_ranges;
    }
    std::string label(unsigned phase) const {
        return std::string(name) + (phase==2 ? "" : phase==3 ? "+" : "-");
    }
};
// The two integer fields encode ordered atomic numbers and stoichiometric counts in decimal pairs.
// Only these gas identities and their interval counts were matched to the DOS catalog.
constexpr Gas gases[] = {
    {"He",2'00'00'00,1'00'00'00,1,1}, {"Ne",10'00'00'00,1'00'00'00,1,1},
    {"Ar",18'00'00'00,1'00'00'00,1,2}, {"Kr",36'00'00'00,1'00'00'00,1,1},
    {"Xe",54'00'00'00,1'00'00'00,1,2}, {"Xe2",54'00'00'00,2'00'00'00,2},
    {"XeO3",54'08'00'00,1'03'00'00,1}, {"XeO4",54'08'00'00,1'04'00'00,1},
    {"H2O",1'08'00'00,2'01'00'00,1,1}, {"OH",8'01'00'00,1'01'00'00,2,2,1},
    {"H2",1'00'00'00,2'00'00'00,2,2}, {"O2",8'00'00'00,2'00'00'00,2,2,1},
    {"H",1'00'00'00,1'00'00'00,1,1,1}, {"O",8'00'00'00,1'00'00'00,1,1,1},
    {"HO2",1'08'00'00,1'02'00'00,1,0,1}, {"H2O2",1'08'00'00,2'02'00'00,2},
    {"O3",8'00'00'00,3'00'00'00,2},
    {"N",7'00'00'00,1'00'00'00,2,1}, {"N2",7'00'00'00,2'00'00'00,2,2},
    {"N3",7'00'00'00,3'00'00'00,2}, {"NO",7'08'00'00,1'01'00'00,2,2},
    {"NO2",7'08'00'00,1'02'00'00,2,1,2}, {"N2O",7'08'00'00,2'01'00'00,2,1},
    {"N2O3",7'08'00'00,2'03'00'00,2}, {"N2O4",7'08'00'00,2'04'00'00,2},
    {"N2O5",7'08'00'00,2'05'00'00,2},
    {"NH",7'01'00'00,1'01'00'00,2,1}, {"NH2",7'01'00'00,1'02'00'00,1},
    {"NH3",7'01'00'00,1'03'00'00,2}, {"N2H2",7'01'00'00,2'02'00'00,2},
    {"N2H4",7'01'00'00,2'04'00'00,2}, {"HN3",1'07'00'00,1'03'00'00,1},
    {"HNO",1'07'08'00,1'01'01'00,1}, {"HNO2",1'07'08'00,1'01'02'00,2},
    {"HNO3",1'07'08'00,1'01'03'00,2}, {"NH3O",7'01'08'00,1'03'01'00,2},
    {"N2H2O2",7'01'08'00,2'02'02'00,2},
    // These identities only occur as ions. Zero neutral ranges never admit a neutral row.
    {"H3",1'00'00'00,3'00'00'00,0,1}, {"H3O",1'08'00'00,3'01'00'00,0,1},
    {"NH4",7'01'00'00,1'04'00'00,0,2}, {"NO3",7'08'00'00,1'03'00'00,0,0,2},
    {"C",6'00'00'00,1'00'00'00,1,1,1}, {"C2",6'00'00'00,2'00'00'00,2,1,1},
    {"C3",6'00'00'00,3'00'00'00,2}, {"C4",6'00'00'00,4'00'00'00,1},
    {"C5",6'00'00'00,5'00'00'00,1}, {"CO",6'08'00'00,1'01'00'00,2,2},
    {"CO2",6'08'00'00,1'02'00'00,2,1}, {"C2O",6'08'00'00,2'01'00'00,1},
    {"C3O2",6'08'00'00,3'02'00'00,2},
    {"CN",6'07'00'00,1'01'00'00,2,2,1}, {"CN2",6'07'00'00,1'02'00'00,1},
    // The catalog contains two C2N fits with identical bounds. INFO and ASTRA
    // use the first covering row. The neutral row API preserves both records.
    {"C2N",6'07'00'00,2'01'00'00,2,0,0,true},
    {"C2N2",6'07'00'00,2'02'00'00,2}, {"NCO",7'06'08'00,1'01'01'00,1},
    {"N2C",7'06'00'00,2'01'00'00,2},
    {"CH",6'01'00'00,1'01'00'00,2,2}, {"CH2",6'01'00'00,1'02'00'00,1},
    {"CH3",6'01'00'00,1'03'00'00,1}, {"CH4",6'01'00'00,1'04'00'00,2},
    {"C2H",6'01'00'00,2'01'00'00,1}, {"C2H2",6'01'00'00,2'02'00'00,2},
    {"C2H3",6'01'00'00,2'03'00'00,2}, {"C2H4",6'01'00'00,2'04'00'00,2},
    {"C2H5",6'01'00'00,2'05'00'00,2}, {"C2H6",6'01'00'00,2'06'00'00,2},
    {"C3H",6'01'00'00,3'01'00'00,2}, {"C3H4",6'01'00'00,3'04'00'00,3},
    {"C3H6",6'01'00'00,3'06'00'00,3}, {"C3H8",6'01'00'00,3'08'00'00,2},
    {"C4H",6'01'00'00,4'01'00'00,2}, {"C4H2",6'01'00'00,4'02'00'00,2},
    {"C4H4",6'01'00'00,4'04'00'00,3}, {"C4H6",6'01'00'00,4'06'00'00,3},
    {"C4H8",6'01'00'00,4'08'00'00,2}, {"C4H10",6'01'00'00,4'10'00'00,2},
    {"C5H6",6'01'00'00,5'06'00'00,3}, {"C5H8",6'01'00'00,5'08'00'00,2},
    {"C5H10",6'01'00'00,5'10'00'00,3}, {"C5H12",6'01'00'00,5'12'00'00,2},
    {"C6H6",6'01'00'00,6'06'00'00,3}, {"C6H8",6'01'00'00,6'08'00'00,3},
    {"C6H10",6'01'00'00,6'10'00'00,3}, {"C6H12",6'01'00'00,6'12'00'00,3},
    {"C6H14",6'01'00'00,6'14'00'00,2},
    {"CHO",6'01'08'00,1'01'01'00,2,1}, {"CHO2",6'01'08'00,1'01'02'00,2},
    {"CH2O",6'01'08'00,1'02'01'00,2}, {"CH2O2",6'01'08'00,1'02'02'00,2},
    // CH3O has two consecutive fits, each split into the same two intervals.
    {"CH3O",6'01'08'00,1'03'01'00,4,0,0,true}, {"CH4O",6'01'08'00,1'04'01'00,2},
    {"C2H4O2",6'01'08'00,2'04'02'00,2}, {"C2H6O",6'01'08'00,2'06'01'00,2},
    {"C3H6O",6'01'08'00,3'06'01'00,3}, {"C4H8O",6'01'08'00,4'08'01'00,2},
    {"C2H4O",6'01'08'00,2'04'01'00,2},
    {"HCN",1'06'07'00,1'01'01'00,1}, {"HNC",1'07'06'00,1'01'01'00,1},
    {"C2HN",6'01'07'00,2'01'01'00,1}, {"C3HN",6'01'07'00,3'01'01'00,2},
    {"C5HN",6'01'07'00,5'01'01'00,2}, {"C7HN",6'01'07'00,7'01'01'00,2},
    {"C9HN",6'01'07'00,9'01'01'00,2},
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
enum class CatalogUse { neutral_rows, neutral_mixtures, grouped_neutral_mixtures, ionized_noble_species, ionized_mixtures };
bool includes_ions(CatalogUse use) {
    return use == CatalogUse::ionized_noble_species || use == CatalogUse::ionized_mixtures;
}
struct RangeState {
    unsigned count{};
    double last_upper{};
    std::vector<std::pair<double,double>> first_fit;
    std::size_t species_index{};
};
auto catalog_filter(const std::vector<ElementVector>& inventories, CatalogUse use) {
    if (inventories.empty()) throw std::runtime_error("ASTRA.BAS: empty composition list");
    std::vector<std::array<bool,100>> active_inventories;
    active_inventories.reserve(inventories.size());
    for (const auto& inventory : inventories) {
        std::array<bool,100> active{};
        for (std::size_t i=0; i<inventory.size(); ++i) {
            if (!std::isfinite(inventory[i]) || inventory[i]<0) throw std::runtime_error("ASTRA.BAS: invalid input element amount");
            if (inventory[i] == 0) continue;
            const auto z = astra_bas_atomic_number(element_symbols[i]);
            if (!z) throw std::runtime_error("ASTRA.BAS: unsupported input element");
            if (use == CatalogUse::ionized_noble_species && z != 2 && z != 10 && z != 18 && z != 36 && z != 54)
                throw std::runtime_error("ASTRA.BAS: unsupported input element for noble gas ions");
            active[z] = true;
        }
        if (std::none_of(active.begin(),active.end(),[](bool present){return present;}))
            throw std::runtime_error("ASTRA.BAS: empty input element inventory");
        active_inventories.push_back(active);
    }
    return [sets=std::move(active_inventories)](std::uint32_t code) {
        return std::any_of(sets.begin(),sets.end(),[&](const auto& active) {
            return compatible(code,active);
        });
    };
}
std::vector<Species> read_catalog(std::string_view bytes, const std::vector<ElementVector>& inventories, CatalogUse use) {
    if (bytes.size() != blocks * block_bytes) throw std::runtime_error("ASTRA.BAS: incorrect file size for this catalog layout");
    const bool ionized = includes_ions(use);
    const bool grouped = ionized || use == CatalogUse::grouped_neutral_mixtures;
    const auto requested = catalog_filter(inventories,use);
    // Phase 2 is neutral, 3 is positive and 4 is negative. Bounds and
    // source indices are independent even for ions of the same formula.
    std::array<std::array<RangeState,std::size(gases)>,3> states{};
    const bool include_carbon = use != CatalogUse::neutral_rows && requested(6'00'00'00);
    RangeState carbon{};
    std::vector<Species> result;
    const auto append = [&](RangeState& state, Species row) {
        if (grouped && state.count) {
            result[state.species_index].intervals.push_back(row.intervals.front());
        } else {
            state.species_index = result.size();
            result.push_back(std::move(row));
        }
    };
    for (std::size_t block=0; block<blocks; ++block) {
        for (std::size_t slot=0; slot<slots; ++slot) {
            const auto offset = block * block_bytes + slot * 4;
            const auto identity = word(bytes,offset + 18*field_bytes);
            const auto elements_code = identity % phase_unit;
            const auto phase = identity / phase_unit;
            if (include_carbon && phase == 1 && elements_code == 6'00'00'00) {
                if (word(bytes,offset + 19*field_bytes) != 1'00'00'00)
                    throw std::runtime_error("ASTRA.BAS: invalid condensed carbon atom count");
                std::array<double,10> values;
                for (std::size_t f=0; f<values.size(); ++f) values[f] = real(bytes,offset + f*field_bytes);
                if (carbon.count >= astra_bas_carbon_intervals || (carbon.count && carbon.last_upper != values[0]))
                    throw std::runtime_error("ASTRA.BAS: duplicate or discontinuous condensed carbon intervals");
                append(carbon,astra_species_from_fields("C",values,AstraRecordSource::binary_condensed_carbon));
                ++carbon.count;
                carbon.last_upper = values[1];
                continue;
            }
            if (ionized && !elements_code && (phase == 3 || phase == 4))
                throw std::runtime_error("ASTRA.BAS: unexpected atom-free charged record");
            if (!requested(elements_code) || (phase != 2 && (!ionized || phase == 1))) continue;
            if (phase < 2 || phase > 4) throw std::runtime_error("ASTRA.BAS: unexpected gas phase or charge");
            const bool charged = phase != 2;
            const auto counts_code = word(bytes,offset + 19*field_bytes);
            if (charged && counts_code / phase_unit != 1)
                throw std::runtime_error("ASTRA.BAS: unsupported ion charge");
            const auto gas = std::find_if(std::begin(gases),std::end(gases),[&](const Gas& g){
                return g.element_code == elements_code && g.count_code + (charged ? phase_unit : 0) == counts_code;
            });
            if (gas == std::end(gases) || !gas->intervals(phase))
                throw std::runtime_error(charged ? "ASTRA.BAS: unrecognized ion charge or composition for the input elements" :
                                                    "ASTRA.BAS: unrecognized neutral gas for the input elements");
            auto& state = states[phase-2][gas-std::begin(gases)];
            std::array<double,10> values;
            for (std::size_t f=0; f<values.size(); ++f) values[f] = real(bytes,offset + f*field_bytes);
            const auto ranges = gas->intervals(phase);
            if (state.count >= ranges)
                throw std::runtime_error("ASTRA.BAS: duplicate gas intervals");
            const bool repeated = !charged && gas->repeated_fit;
            const auto bounds = std::pair{values[0],values[1]};
            const bool second_fit = repeated && state.count >= ranges/2;
            if (second_fit) {
                if (state.first_fit.at(state.count - ranges/2) != bounds)
                    throw std::runtime_error("ASTRA.BAS: discontinuous or mismatched repeated gas intervals");
            } else if (state.count && state.last_upper != values[0]) {
                throw std::runtime_error("ASTRA.BAS: duplicate, unordered or discontinuous gas intervals");
            } else if (repeated) {
                state.first_fit.push_back(bounds);
            }
            auto row = astra_species_from_fields(gas->name,values,AstraRecordSource::binary_catalog);
            if (charged) {
                row.name = gas->label(phase);
                row.charge = phase==3 ? 1 : -1;
            }
            // Validate even the repeated C2N and CH3O fits above. Only the
            // first is active in a snapshot with grouped intervals.
            if (!grouped || !second_fit) append(state,std::move(row));
            ++state.count;
            state.last_upper = values[1];
        }
    }
    for (std::size_t i=0; i<std::size(gases); ++i) {
        if (!requested(gases[i].element_code)) continue;
        for (unsigned phase=2; phase<=(ionized ? 4U : 2U); ++phase)
            if (states[phase-2][i].count != gases[i].intervals(phase))
                throw std::runtime_error("ASTRA.BAS: missing gas intervals for "+gases[i].label(phase));
    }
    if (include_carbon && carbon.count != astra_bas_carbon_intervals)
        throw std::runtime_error("ASTRA.BAS: missing intervals for condensed carbon");
    if (ionized) result.push_back(find_species(nasa_species(),"e-"));
    return result;
}
std::vector<std::string> mixture_names(const std::vector<ElementVector>& inventories, CatalogUse use) {
    const auto requested = catalog_filter(inventories,use);
    const bool ionized = includes_ions(use);
    std::vector<std::string> names;
    for (const auto& gas : gases) if (requested(gas.element_code)) {
        for (unsigned phase=2; phase<=(ionized ? 4U : 2U); ++phase)
            if (gas.intervals(phase)) names.push_back(gas.label(phase));
    }
    if (requested(6'00'00'00)) names.emplace_back("C(c)");
    if (ionized) names.emplace_back("e-");
    return names;
}
}
std::size_t astra_bas_neutral_row_limit() noexcept {
    std::size_t total = 0;
    for (const auto& gas : gases) total += gas.ranges;
    return total;
}
std::vector<Species> read_astra_bas_gases(std::string_view bytes, const ElementVector& inventory) {
    return read_astra_bas_gas_mixtures(bytes,{inventory});
}
std::vector<Species> read_astra_bas_gas_mixtures(std::string_view bytes, const std::vector<ElementVector>& inventories) {
    return read_catalog(bytes,inventories,CatalogUse::neutral_rows);
}
std::vector<Species> read_astra_bas_neutral_mixtures(std::string_view bytes, const std::vector<ElementVector>& inventories) {
    return read_catalog(bytes,inventories,CatalogUse::neutral_mixtures);
}
std::vector<Species> read_astra_bas_grouped_neutral_mixtures(std::string_view bytes, const std::vector<ElementVector>& inventories) {
    return read_catalog(bytes,inventories,CatalogUse::grouped_neutral_mixtures);
}
std::vector<std::string> astra_bas_neutral_names(const std::vector<ElementVector>& inventories) {
    return mixture_names(inventories,CatalogUse::grouped_neutral_mixtures);
}
std::vector<Species> read_astra_bas_ionized_mixtures(std::string_view bytes, const std::vector<ElementVector>& inventories) {
    return read_catalog(bytes,inventories,CatalogUse::ionized_mixtures);
}
std::vector<std::string> astra_bas_ionized_names(const std::vector<ElementVector>& inventories) {
    return mixture_names(inventories,CatalogUse::ionized_mixtures);
}
std::vector<Species> read_astra_bas_ionized_noble_gases(std::string_view bytes, const ElementVector& inventory) {
    return read_catalog(bytes,{inventory},CatalogUse::ionized_noble_species);
}
}
