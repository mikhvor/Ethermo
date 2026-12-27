#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace ethermo {
unsigned astra_bas_atomic_number(std::string_view symbol) {
    constexpr std::pair<std::string_view,unsigned> supported[] = {
        {"H",1},{"He",2},{"Li",3},{"C",6},{"N",7},{"O",8},{"Ne",10},
        {"Na",11},{"Mg",12},{"Cl",17},{"Ar",18},{"K",19},{"Ca",20},{"Kr",36},{"Xe",54}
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
    unsigned repeated_phase{}; // Two complete fits for this phase, or zero.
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
    {"C2N",6'07'00'00,2'01'00'00,2,0,0,2},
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
    {"CH3O",6'01'08'00,1'03'01'00,4,0,0,2}, {"CH4O",6'01'08'00,1'04'01'00,2},
    {"C2H4O2",6'01'08'00,2'04'02'00,2}, {"C2H6O",6'01'08'00,2'06'01'00,2},
    {"C3H6O",6'01'08'00,3'06'01'00,3}, {"C4H8O",6'01'08'00,4'08'01'00,2},
    {"C2H4O",6'01'08'00,2'04'01'00,2},
    {"HCN",1'06'07'00,1'01'01'00,1}, {"HNC",1'07'06'00,1'01'01'00,1},
    {"C2HN",6'01'07'00,2'01'01'00,1}, {"C3HN",6'01'07'00,3'01'01'00,2},
    {"C5HN",6'01'07'00,5'01'01'00,2}, {"C7HN",6'01'07'00,7'01'01'00,2},
    {"C9HN",6'01'07'00,9'01'01'00,2},
    // The alkali cations each have two sets of source rows. Li3 and K2
    // occur only as cations in this catalog.
    {"Cl",17'00'00'00,1'00'00'00,1,0,1}, {"Cl2",17'00'00'00,2'00'00'00,2},
    {"Li",3'00'00'00,1'00'00'00,2,2,0,3}, {"Li2",3'00'00'00,2'00'00'00,2,4,0,3},
    {"Li3",3'00'00'00,3'00'00'00,0,2,0,3},
    {"Na",11'00'00'00,1'00'00'00,2,2,0,3}, {"Na2",11'00'00'00,2'00'00'00,2},
    {"K",19'00'00'00,1'00'00'00,2,2,0,3}, {"K2",19'00'00'00,2'00'00'00,0,4,0,3},
    {"LiCl",3'17'00'00,1'01'00'00,2}, {"Li2Cl2",3'17'00'00,2'02'00'00,1},
    {"Li3Cl3",3'17'00'00,3'03'00'00,1},
    {"NaCl",11'17'00'00,1'01'00'00,2}, {"Na2Cl2",11'17'00'00,2'02'00'00,1},
    {"Na3Cl3",11'17'00'00,3'03'00'00,1},
    {"KCl",19'17'00'00,1'01'00'00,1}, {"K2Cl2",19'17'00'00,2'02'00'00,1},
    {"LiNa",3'11'00'00,1'01'00'00,2}, {"LiNaCl2",3'11'17'00,1'01'02'00,1},
    {"LiK",3'19'00'00,1'01'00'00,2}, {"LiKCl2",3'19'17'00,1'01'02'00,1},
    {"NaK",11'19'00'00,1'01'00'00,2}, {"NaKCl2",11'19'17'00,1'01'02'00,2},
    {"LiN",3'07'00'00,1'01'00'00,1}, {"NaN",11'07'00'00,1'01'00'00,1},
    {"KN",19'07'00'00,1'01'00'00,1},
    // Both atomic cations and CaCl+ have repeated fits. Unlike NASA9,
    // this catalog has no MgCl+ record.
    {"Mg",12'00'00'00,1'00'00'00,2,2,0,3}, {"Mg2",12'00'00'00,2'00'00'00,2},
    {"MgCl",12'17'00'00,1'01'00'00,1}, {"MgCl2",12'17'00'00,1'02'00'00,1},
    {"MgN",12'07'00'00,1'01'00'00,1},
    {"Ca",20'00'00'00,1'00'00'00,2,4,0,3}, {"Ca2",20'00'00'00,2'00'00'00,2},
    {"CaCl",20'17'00'00,1'01'00'00,1,2,0,3}, {"CaCl2",20'17'00'00,1'02'00'00,1},
};
struct Condensate {
    std::string_view name;
    std::uint32_t element_code, count_code;
    std::size_t ranges;
};
constexpr Condensate condensates[] = {
    {"C(c)",6'00'00'00,1'00'00'00,astra_bas_carbon_intervals},
    {"Li(c)",3'00'00'00,1'00'00'00,3}, {"Na(c)",11'00'00'00,1'00'00'00,3},
    {"K(c)",19'00'00'00,1'00'00'00,3},
    {"LiCl(c)",3'17'00'00,1'01'00'00,2}, {"NaCl(c)",11'17'00'00,1'01'00'00,2},
    {"KCl(c)",19'17'00'00,1'01'00'00,2},
    {"Li3N(c)",3'07'00'00,3'01'00'00,3},
    {"Mg(c)",12'00'00'00,1'00'00'00,2}, {"Ca(c)",20'00'00'00,1'00'00'00,3},
    {"MgCl2(c)",12'17'00'00,1'02'00'00,3}, {"CaCl2(c)",20'17'00'00,1'02'00'00,3},
    {"Mg3N2(c)",12'07'00'00,3'02'00'00,2}, {"Ca3N2(c)",20'07'00'00,3'02'00'00,2},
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
const char* inventory_error(const ElementVector& inventory, std::array<bool,100>& active, bool noble_only) {
    bool has_hco=false, salts=false, present=false;
    for (std::size_t i=0; i<inventory.size(); ++i) {
        if (!std::isfinite(inventory[i]) || inventory[i]<0) return "ASTRA.BAS: invalid input element amount";
        if (inventory[i]==0) continue;
        const auto z=astra_bas_atomic_number(element_symbols[i]);
        if (!z) return "ASTRA.BAS: unsupported input element";
        // Nitrogen is covered in both families, including the metal nitrides.
        if (z==1 || z==6 || z==8) has_hco=true;
        if (z==3 || z==11 || z==12 || z==17 || z==19 || z==20) salts=true;
        if (noble_only && (has_hco || z==7 || salts)) return "ASTRA.BAS: unsupported input element for noble gas ions";
        if (has_hco && salts) return "ASTRA.BAS: unsupported input element combination";
        active[z]=true;
        present=true;
    }
    return present ? nullptr : "ASTRA.BAS: empty input element inventory";
}
auto catalog_filter(const std::vector<ElementVector>& inventories, CatalogUse use) {
    if (inventories.empty()) throw std::runtime_error("ASTRA.BAS: empty composition list");
    std::vector<std::array<bool,100>> active_inventories;
    active_inventories.reserve(inventories.size());
    for (const auto& inventory : inventories) {
        std::array<bool,100> active{};
        if (const auto* error=inventory_error(inventory,active,use==CatalogUse::ionized_noble_species))
            throw std::runtime_error(error);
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
    const bool include_condensates = use != CatalogUse::neutral_rows;
    std::array<RangeState,std::size(condensates)> condensed{};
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
            if (include_condensates && phase == 1 && requested(elements_code)) {
                const auto item=std::find_if(std::begin(condensates),std::end(condensates),[&](const auto& c) {
                    return c.element_code==elements_code;
                });
                if (item==std::end(condensates)) continue;
                if (word(bytes,offset + 19*field_bytes) != item->count_code)
                    throw std::runtime_error("ASTRA.BAS: invalid condensed atom count for "+std::string(item->name));
                auto& state=condensed[item-std::begin(condensates)];
                std::array<double,10> values;
                for (std::size_t f=0; f<values.size(); ++f) values[f] = real(bytes,offset + f*field_bytes);
                if (state.count>=item->ranges || (state.count && state.last_upper!=values[0] &&
                    !(state.count==1 && astra_bas_rounding_gap(item->name,state.last_upper,values[0]))))
                    throw std::runtime_error("ASTRA.BAS: duplicate or discontinuous condensed intervals for "+std::string(item->name));
                const auto formula=std::string(item->name.substr(0,item->name.size()-3));
                append(state,astra_species_from_fields(formula,values,AstraRecordSource::binary_condensed));
                ++state.count;
                state.last_upper=values[1];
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
            const bool repeated = gas->repeated_phase==phase;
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
            // Validate even the repeated neutral and cation fits above. Only the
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
    if (include_condensates) for (std::size_t i=0;i<std::size(condensates);++i) {
        const auto& item=condensates[i];
        if (requested(item.element_code) && condensed[i].count!=item.ranges)
            throw std::runtime_error("ASTRA.BAS: missing intervals for condensed "+
                                     (item.name=="C(c)" ? "carbon" : std::string(item.name)));
    }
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
    for (const auto& item:condensates) if (requested(item.element_code)) names.emplace_back(item.name);
    if (ionized) names.emplace_back("e-");
    return names;
}
}
// In this edition each block uses 43 species slots and one control slot.
// Auxiliary tables follow record 4207. Do not interpret them as species.
namespace {
constexpr std::size_t directory_end=4208;
std::size_t directory_offset(std::size_t i) {
    return (i/slots)*block_bytes+(i%slots)*4;
}
std::string_view bas_symbol(unsigned z) {
    // The program's ElementVector starts with C,H,O,N rather than H,He,Li,Be.
    constexpr std::string_view first[]{"","H","He","Li","Be","B","C","N","O"};
    return z<std::size(first) ? first[z] : element_symbols[z-1];
}
struct IndexedIdentity {
    unsigned phase;
    std::string formula;
    std::vector<std::pair<std::size_t,unsigned>> atoms;
    std::string name() const {
        return formula+(phase==1 ? "(c)" : phase==3 ? "+" : phase==4 ? "-" : "");
    }
};
IndexedIdentity decode_identity(std::uint32_t code,std::uint32_t counts) {
    const unsigned phase=code/phase_unit;
    if(phase<1 || phase>4 || counts/phase_unit!=(phase>=3 ? 1u : 0u))
        throw std::runtime_error("ASTRA.BAS: invalid index phase or charge");
    IndexedIdentity id{phase,{},{}};
    bool end=false;
    for(unsigned div=1'00'00'00;div;div/=100) {
        const auto z=(code/div)%100,n=(counts/div)%100;
        if(!z && !n) {end=true;continue;}
        if(end || !z || !n)throw std::runtime_error("ASTRA.BAS: malformed indexed atom count");
        const auto symbol=bas_symbol(z);
        const auto e=*element_index(symbol);
        if(std::any_of(id.atoms.begin(),id.atoms.end(),[&](const auto& a){return a.first==e;}))
            throw std::runtime_error("ASTRA.BAS: repeated indexed element");
        id.atoms.emplace_back(e,n);
        id.formula+=symbol;
        if(n>1)id.formula+=std::to_string(n);
    }
    if(id.atoms.empty())throw std::runtime_error("ASTRA.BAS: empty indexed composition");
    return id;
}
}

// Check the complete directory independently of the fitted coefficients.
// This FNV-1a layout identifier includes both packed integer fields and both
// binary32 temperature bounds, in source order. A deleted record, shifted
// group, or changed interval must not silently narrow automatic selection.
bool matches_astra_bas_index(std::string_view bytes) {
    if(bytes.size()!=blocks*block_bytes)return false;
    std::uint64_t hash=14695981039346656037ull;
    for(std::size_t i=0;i<directory_end;++i) {
        if(i%slots==slots-1)continue;
        const auto offset=directory_offset(i);
        for(unsigned field:{18u,19u,0u,1u})for(unsigned j=0;j<4;++j) {
            hash^=static_cast<unsigned char>(bytes[offset+field*field_bytes+j]);
            hash*=1099511628211ull;
        }
    }
    return hash==0xfae699fa97ac0729ull;
}

// The directory hash deliberately omits the polynomial and enthalpy.
static std::uint64_t fit_hash(std::string_view bytes,std::size_t first,std::size_t count) {
    if(bytes.size()!=blocks*block_bytes)return 0;
    std::uint64_t hash=14695981039346656037ull;
    for(std::size_t slot=first;slot<first+count;++slot) {
        const auto offset=directory_offset(slot);
        for(unsigned field=2;field<10;++field)for(unsigned j=0;j<4;++j) {
            hash^=static_cast<unsigned char>(bytes[offset+field*field_bytes+j]);
            hash*=1099511628211ull;
        }
    }
    return hash;
}

namespace {
// These are sequences of adjacent polynomials verified against DOSBox.
// The directory identifies their names, order and exact temperature bounds.
struct FitRun {
    std::size_t first_slot,count;
    std::uint64_t hash;
    bool matches(std::string_view bytes) const {
        return !count || fit_hash(bytes,first_slot,count)==hash;
    }
};
struct TransitionFits {
    std::string_view name;
    FitRun first,second{}; // Ni(c) continues in a separate directory block.
    std::size_t size() const { return first.count+second.count; }
    std::size_t slot(std::size_t i) const {
        return i<first.count ? first.first_slot+i : second.first_slot+(i-first.count);
    }
    bool matches(std::string_view bytes) const {
        return first.matches(bytes) && second.matches(bytes);
    }
};
constexpr TransitionFits nitrate{"N2H4O3(c)",{236,5,0x5d165b6618549434ull}};
constexpr TransitionFits transitions[]{
    nitrate,
    {"Al2O3(c)",{1132,2,0x83395178547b6273ull}}, // 2327 K
    {"Fe2O3(c)",{1470,2,0xeecb41454de4f1e8ull}}, // 955 K
    {"Ba(c)",{3077,2,0x7ec07f892ee6a10aull}}, // 1000 K
    {"Cu(c)",{1398,2,0xc66af4dec364f77dull}},
    {"Ni(c)",{569,2,0x405c1a6fa3388a7bull},{1579,2,0x15d133643c89dc71ull}},
    {"Fe(c)",{1458,6,0x3869b1b32108edb5ull}},
    {"SiO2(c)",{803,4,0xc4ca2eee83935c8full}},
    {"Mn(c)",{1621,5,0x1c8e135fac427174ull}},
    {"Ag(c)",{1442,2,0x04da344770b0c430ull}}
};
}

bool matches_astra_bas_peroxide_fit(std::string_view bytes) {
    return fit_hash(bytes,10,1)==0xfcdb95df3912396aull;
}

bool matches_astra_bas_nitrate_fits(std::string_view bytes) {
    return nitrate.matches(bytes);
}

bool matches_astra_bas_nosol_fit(std::string_view bytes, std::string_view condensed_name) {
    if(bytes.size()!=blocks*block_bytes)return false;
    // The alkali subset reader also accepts partial installations. Check just
    // this condensed row, including its identity and bounds outside fit_hash.
    const auto matches=[&](std::size_t slot,std::uint32_t identity,double lower,std::uint64_t hash) {
        const auto offset=directory_offset(slot);
        return word(bytes,offset+18*field_bytes)==identity && word(bytes,offset+19*field_bytes)==1'00'00'00 &&
               real(bytes,offset)==lower && real(bytes,offset+field_bytes)==6000 && fit_hash(bytes,slot,1)==hash;
    };
    if(condensed_name=="Na(c)")return matches(4199,1'11'00'00'00,2300,0x44a365317e2f6708ull);
    if(condensed_name=="K(c)")return matches(4201,1'19'00'00'00,2200,0xecee449a0c7a89adull);
    return false;
}

std::size_t AstraBasIndex::condensed_intervals(const std::string& name) const {
    if(name.size()<=3 || name.compare(name.size()-3,3,"(c)")!=0)return 0;
    const auto it=intervals.find(name);
    return it==intervals.end() ? 0 : it->second;
}

std::vector<Species> astra_bas_exclusion_identities(std::string_view bytes,
        const std::vector<ElementVector>& formulas) {
    if(bytes.size()!=blocks*block_bytes)throw std::runtime_error("ASTRA.BAS: incorrect file size");
    // Read only the packed fields. An irrelevant exclusion must not
    // introduce polynomial or temperature coverage requirements.
    std::array<bool,100> possible{};
    for(unsigned z=1;z<possible.size();++z) {
        const auto e=*element_index(bas_symbol(z));
        possible[z]=std::any_of(formulas.begin(),formulas.end(),[&](const auto& f){return f[e]>0;});
    }
    std::set<std::pair<std::uint32_t,std::uint32_t>> seen;
    std::vector<Species> names;
    for(std::size_t i=0;i<directory_end;++i) {
        if(i%slots==slots-1)continue;
        const auto offset=directory_offset(i);
        const auto code=word(bytes,offset+18*field_bytes);
        if(!compatible(code%phase_unit,possible))continue;
        const auto counts=word(bytes,offset+19*field_bytes);
        if(!seen.emplace(code,counts).second)continue;
        const auto id=decode_identity(code,counts);
        Species row{};
        for(const auto& atom:id.atoms)row.atoms[atom.first]=atom.second;
        if(std::find(formulas.begin(),formulas.end(),row.atoms)==formulas.end())continue;
        row.name=id.name();
        row.condensed=id.phase==1;
        row.charge=id.phase==3 ? 1 : id.phase==4 ? -1 : 0;
        names.push_back(std::move(row));
    }
    return names;
}

IndexedBasCatalog decode_astra_bas_index(std::string_view bytes,
        const std::vector<ElementVector>& inventories,bool ionized,bool grouped,
        const std::vector<std::string>& omitted) {
    if(bytes.size()!=blocks*block_bytes || inventories.empty() || (ionized && !grouped))
        throw std::runtime_error("ASTRA.BAS: invalid indexed catalog request");
    std::array<bool,element_count> required{},covered{};
    for(const auto& feed:inventories) {
        bool any=false;
        for(std::size_t e=0;e<feed.size();++e) {
            if(!std::isfinite(feed[e]) || feed[e]<0)throw std::runtime_error("ASTRA.BAS: invalid input element amount");
            if(feed[e]>0)required[e]=any=true;
        }
        if(!any)throw std::runtime_error("ASTRA.BAS: empty input element inventory");
    }
    struct Group {
        IndexedIdentity identity;
        std::vector<std::size_t> offsets;
    };
    std::vector<Group> groups;
    std::map<std::pair<std::uint32_t,std::uint32_t>,std::size_t> by_code;
    for(std::size_t i=0;i<directory_end;++i) {
        if(i%slots==slots-1)continue;
        const auto offset=directory_offset(i);
        const auto code=word(bytes,offset+18*field_bytes),counts=word(bytes,offset+19*field_bytes);
        if((!code && !counts) || (!ionized && (code/phase_unit==3 || code/phase_unit==4)))continue;
        const auto key=std::make_pair(code,counts);
        const auto entry=by_code.emplace(key,groups.size());
        if(entry.second) {
            auto id=decode_identity(code,counts);
            const bool use=std::any_of(inventories.begin(),inventories.end(),[&](const auto& feed){
                return std::all_of(id.atoms.begin(),id.atoms.end(),[&](const auto& a){return feed[a.first]>0;});
            });
            if(!use)entry.first->second=directory_end;
            else groups.push_back({std::move(id),{}});
        }
        if(entry.first->second!=directory_end)groups[entry.first->second].offsets.push_back(offset);
    }
    IndexedBasCatalog result;
    std::optional<bool> complete;
    const auto original_directory=[&] {
        if(!complete)complete=matches_astra_bas_index(bytes);
        return *complete;
    };
    for(const auto& group:groups) {
        const auto& id=group.identity;
        const auto name=id.name();
        // Inactive phases need only their identity for DEL. Leave the raw
        // directory audit unrestricted when no filter is supplied.
        if(std::find(omitted.begin(),omitted.end(),name)!=omitted.end())continue;
        auto entry=result.index.intervals.emplace(name,group.offsets.size());
        if(!entry.second)throw std::runtime_error("ASTRA.BAS: conflicting indexed names for "+name);
        const auto start=result.species.size();
        double lower=0,previous=0,upper=0;
        bool repeated=false;
        for(const auto offset:group.offsets) {
            std::array<double,10> values;
            for(std::size_t j=0;j<values.size();++j)values[j]=real(bytes,offset+j*field_bytes);
            const auto source=id.phase==1 ? AstraRecordSource::binary_condensed : AstraRecordSource::binary_catalog;
            auto row=astra_species_from_fields(id.formula,values,source,&result.index);
            for(const auto& atom:id.atoms)if(row.atoms[atom.first]!=atom.second)
                throw std::runtime_error("ASTRA.BAS: ambiguous indexed formula "+name);
            row.name=name;
            row.charge=id.phase==3 ? 1 : id.phase==4 ? -1 : 0;
            if(!previous)lower=values[0];
            else if(values[0]==lower && id.phase!=1) {
                // Some complete fits repeat with a different subdivision.
                // Keep the first, but validate every later fit too.
                if(repeated && previous!=upper)throw std::runtime_error("ASTRA.BAS: incomplete repeated fit for "+name);
                upper=previous;
                repeated=true;
            } else if(values[0]!=previous && !astra_bas_rounding_gap(name,previous,values[0])) {
                throw std::runtime_error("ASTRA.BAS: discontinuous indexed intervals for "+name);
            }
            previous=values[1];
            if(!grouped || result.species.size()==start)result.species.push_back(std::move(row));
            else if(!repeated)result.species[start].intervals.push_back(row.intervals.front());
        }
        if(repeated && previous!=upper)throw std::runtime_error("ASTRA.BAS: mismatched repeated fit for "+name);
        if(grouped)entry.first->second=result.species[start].intervals.size();
        if(id.phase==1)for(const auto& transition:transitions) {
            if(name!=transition.name || !transition.matches(bytes) || !original_directory())continue;
            // Direct selection can retain just one row. Keep its verified
            // neighbours, but never activate an unrelated join of this phase.
            std::vector<Interval> fits;
            for(std::size_t i=0;i<group.offsets.size();++i) {
                if(group.offsets[i]!=directory_offset(transition.slot(fits.size())))continue;
                fits.push_back(grouped ? result.species[start].intervals.at(i) : result.species[start+i].intervals.front());
                if(fits.size()==transition.size())break;
            }
            if(fits.size()!=transition.size())throw std::runtime_error("ASTRA.BAS: missing transition fits for "+name);
            const auto joined=std::make_shared<const std::vector<Interval>>(std::move(fits));
            for(std::size_t i=start;i<result.species.size();++i)result.species[i].astra_transition_fits=joined;
            break;
        }
        if(id.phase==2 && id.atoms.size()==1 && id.atoms.front().second==1)
            covered[id.atoms.front().first]=true;
    }
    // Five elements in the complete ASTRA.4/pc directory have no neutral
    // monatomic gas. Their pure condensate is a carrier, and As also has
    // molecular vapor. Never accept a missing atom in a damaged directory.
    for(std::size_t e=0;e<required.size();++e)if(required[e] && !covered[e]) {
        const auto symbol=element_symbols[e];
        if(symbol=="As" || symbol=="Dy" || symbol=="Ho" || symbol=="Tm" || symbol=="Lu") {
            if(original_directory() && result.index.condensed_intervals(std::string(symbol)+"(c)")!=0)continue;
        }
        throw std::runtime_error("ASTRA.BAS: missing neutral atom "+std::string(element_symbols[e]));
    }
    if(ionized) {
        const auto& electron=find_species(nasa_species(),"e-");
        result.species.push_back(electron);
        result.index.intervals.emplace(electron.name,electron.intervals.size());
    }
    return result;
}

bool astra_bas_supports_inventory(const ElementVector& inventory) {
    std::array<bool,100> active{};
    return inventory_error(inventory,active,false)==nullptr;
}
std::size_t astra_bas_condensed_intervals(std::string_view canonical_name) noexcept {
    for (const auto& item:condensates) if (item.name==canonical_name) return item.ranges;
    return 0;
}
std::size_t astra_bas_condensed_row_limit() noexcept {
    std::size_t total=0;
    for (const auto& item:condensates) total+=item.ranges;
    return total;
}
bool astra_bas_rounding_gap(std::string_view canonical_name, double previous_max, double next_min) noexcept {
    // These are exact adjacent binary32 bounds, not a general tolerance.
    constexpr std::pair<std::string_view,float> gaps[]={
        {"XeF6(c)",322.63f},{"Bi(c)",791.15f},{"Sn(c)",505.12f},{"Pb(c)",600.65f},
        {"Ga(c)",302.92f},{"In(c)",429.78f},{"CrN(c)",304.26f},{"UF6(c)",337.21f},{"Rb(c)",312.47f}
    };
    for(const auto& gap:gaps)if(canonical_name==gap.first)
        return next_min==gap.second && previous_max==std::nextafter(gap.second,0.f);
    return (canonical_name=="Na(c)" && previous_max==371.009979248046875 && next_min==371.010009765625) ||
           (canonical_name=="Li(c)" && previous_max==453.689971923828125 && next_min==453.69000244140625);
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
