#include "thermo.hpp"
#include "material.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace ethermo {
namespace {
struct Material { const char* name; ElementVector atoms; double h; bool has_h; };
const Material materials[] = {
    {"RG-1",{12.3,23.9,0,0},-1810,true}, {"T-1",{7.21,13.29,0,0},-1958.1,true},
    {"RP-1",{11.7,22.8,0,0},-1750,true}, {"SINTIN",{10,16,0,0},980,true},
    {"O2",{0,0,2,0},-398.3,true}, {"HNO3",{0,1,3,1},-2756,true},
    {"N2O4",{0,0,4,2},-212.5,true}, {"ETHANOL",{2,6,1,0},-6496,true},
    {"UDMH",{2,8,0,2},842,true}, {"H2",{0,2,0,0},-4353.9,true},
    {"CH4",{1,4,0,0},-5439,true}, {"NH3",{0,3,0,1},-4185,true},
    {"N2O",{0,0,1,2},0,false}
};
const Material& lookup(const std::string& n) {
    for (const auto& m : materials) if (n==m.name) return m;
    throw std::runtime_error("Unknown mass component: " + n);
}
void add(MassResult& out,const Material& m,double kg,bool use) {
    double molar=0; for (size_t i=0;i<element_count;i++) if(m.atoms[i]!=0) {
        const auto mass=atomic_mass_g_mol(i);
        if(!mass) throw std::runtime_error("Atomic mass unavailable for " + std::string(element_symbols[i]));
        molar+=m.atoms[i]*(*mass);
    }
    double mol=kg*1000/molar;
    for (size_t i=0;i<element_count;i++) { out.element_moles[i]+=mol*m.atoms[i]; if(!std::isfinite(out.element_moles[i])) throw std::runtime_error("Mass balance overflow"); }
    if(use) { if(!m.has_h) throw std::runtime_error("User enthalpy unavailable for " + std::string(m.name)); out.enthalpy_J+=kg*m.h*1000; if(!std::isfinite(out.enthalpy_J)) throw std::runtime_error("Enthalpy overflow"); }
}
}
const std::vector<MaterialCatalogEntry>& material_catalog() {
    static const std::vector<MaterialCatalogEntry> catalog = [] {
        std::vector<MaterialCatalogEntry> out;
        for (const auto& m : materials) {
            MaterialCatalogEntry entry{};
            entry.id = m.name;
            entry.mixture = false;
            entry.atoms = m.atoms;
            if (m.has_h) {
                entry.enthalpy_kJ_kg = m.h;
                const std::string id(m.name);
                entry.enthalpy_phase = (id == "O2" || id == "H2" || id == "CH4")
                    ? "liquid" : "unknown";
            }
            entry.phase = "unknown";
            entry.source = "User-supplied or stoichiometric composition; user-supplied enthalpy where present; unverified";
            entry.license = "unknown";
            out.push_back(std::move(entry));
        }
        MaterialCatalogEntry mix{};
        mix.id = "HNO3_70_N2O4_30";
        mix.mixture = true;
        mix.components = {{"HNO3", 0.7}, {"N2O4", 0.3}};
        mix.phase = "unknown";
        mix.source = "User-supplied mass mixture; unverified";
        mix.license = "unknown";
        out.push_back(std::move(mix));
        return out;
    }();
    return catalog;
}
MassResult mass_input(const std::vector<MassInput>& masses,bool use,bool acid) {
    if (masses.empty()) throw std::runtime_error("Mass input is empty");
    bool has_acid=false, has_hno3=false, has_n2o4=false; MassResult out;
    for(const auto& item:masses) {
        if(!std::isfinite(item.kg)||item.kg<=0) throw std::runtime_error("Mass must be finite and positive");
        const bool mixture=item.component=="HNO3_70_N2O4_30";
        MassComponentInfo info{};
        info.component=item.component; info.phase="unknown";
        info.source="User-supplied effective composition or stoichiometric formula; unverified";
        info.mass_kg=item.kg; info.mixture=mixture; info.user_enthalpy_used=use;
        if(!mixture) {
            const auto& formula=lookup(item.component).atoms;
            std::copy(formula.begin(),formula.end(),info.elemental_formula.begin());
        }
        out.components.push_back(info);
        if(item.component=="HNO3") has_hno3=true;
        if(item.component=="N2O4") has_n2o4=true;
        if(mixture) {
            has_acid=true;
            if(use&&!acid) throw std::runtime_error("Acid mixture enthalpy requires explicit additive assumption");
            add(out,lookup("HNO3"),item.kg*0.7,use); add(out,lookup("N2O4"),item.kg*0.3,use);
        } else add(out,lookup(item.component),item.kg,use);
    }
    if(acid&&(!use||!has_acid)) throw std::runtime_error("Additive acid option requires user enthalpies and acid mixture");
    out.warnings.push_back("Input composition is user-supplied or stoichiometric and unverified; input phase is unknown.");
    if(use) {
        out.enthalpy_provenance="user_table_unverified";
        out.warnings.push_back("User enthalpies have unknown conditions and unverified reference compatibility with NASA; physical applicability is unverified.");
        if(acid) out.warnings.push_back("Acid mixture additive enthalpy is assumed; heat of mixing is unknown.");
        if(has_hno3 && has_n2o4) out.warnings.push_back("HNO3 and N2O4 are treated as separate streams; heat of premixing is not included.");
    }
    return out;
}
}
