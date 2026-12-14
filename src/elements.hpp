#pragma once

#include <array>
#include <cstddef>
#include <optional>
#include <string_view>
#include <utility>

namespace ethermo {
// First four positions are the established public C,H,O,N order.
// Additional positions cover all modern chemical-element symbols, including
// every element listed in the local ASTRA.4 species inventory.
inline constexpr std::array<std::string_view,118> element_symbols{
    "C","H","O","N", "He","Li","Be","B","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar",
    "K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr",
    "Rb","Sr","Y","Zr","Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn","Sb","Te","I","Xe",
    "Cs","Ba","La","Ce","Pr","Nd","Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb","Lu",
    "Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg","Tl","Pb","Bi","Po","At","Rn","Fr","Ra","Ac",
    "Th","Pa","U","Np","Pu","Am","Cm","Bk","Cf","Es","Fm","Md","No","Lr","Rf","Db","Sg","Bh",
    "Hs","Mt","Ds","Rg","Cn","Nh","Fl","Mc","Lv","Ts","Og"
};
inline constexpr std::size_t element_count = element_symbols.size();
using ElementVector = std::array<double,element_count>;

inline std::optional<std::size_t> element_index(std::string_view symbol) {
    for (std::size_t i=0;i<element_count;++i) if(element_symbols[i]==symbol) return i;
    return std::nullopt;
}
inline std::optional<double> astra_supplemental_mass_g_mol(std::size_t index) {
    if(index>=element_count) return std::nullopt;
    static constexpr std::pair<std::string_view,float> astra_masses[]{
#include "astra_atomic_masses.inc"
    };
    for (const auto& entry:astra_masses) if(entry.first==element_symbols[index]) return entry.second;
    return std::nullopt;
}
// Neutral atomic masses (g/mol). Preserve the pinned NASA values for all
// existing inputs. ASTRA supplies only the remaining catalog elements.
// Radioactive masses refer to the specific source records.
inline std::optional<double> atomic_mass_g_mol(std::size_t index) {
    constexpr std::array<double,4> mass{12.0107,1.00794,15.9994,14.0067};
    if(index<mass.size()) return mass[index];
    if(index>=element_count) return std::nullopt;
    static constexpr std::pair<std::string_view,double> nasa_masses[]{
#include "atomic_masses.inc"
    };
    for (const auto& entry:nasa_masses) if(entry.first==element_symbols[index]) return entry.second;
    return astra_supplemental_mass_g_mol(index);
}
}
