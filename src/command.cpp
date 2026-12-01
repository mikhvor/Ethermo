#include "command.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>
#include <iomanip>

namespace ethermo {
namespace {
double number(const std::string& value) {
    size_t end = 0;
    double n;
    try { n = std::stod(value, &end); }
    catch (const std::exception&) { throw std::runtime_error("Invalid numeric value: " + value); }
    if (end != value.size() || !std::isfinite(n)) throw std::runtime_error("Invalid numeric value: " + value);
    return n;
}

std::pair<std::string, double> assignment(const std::string& s) {
    const auto at = s.find('=');
    if (at == std::string::npos || at == 0 || at == s.size()-1)
        throw std::runtime_error("Expected NAME=MOLES, got: " + s);
    const double n = number(s.substr(at+1));
    if (n < 0) throw std::runtime_error("Input amount cannot be negative: " + s);
    return {s.substr(0, at), n};
}
}

std::string usage() {
    return "HP: --pressure-pa PA --enthalpy-j J|--use-user-enthalpies --t-min K --t-max K [--mass NAME=KG] --candidates NAMES.\n"
           "Mass components RG-1,T-1,RP-1,SINTIN,O2,HNO3,N2O4,HNO3_70_N2O4_30,ETHANOL,UDMH,H2,CH4,NH3,N2O.\n"
           "User enthalpies and reference compatibility with NASA are unverified; acid mixture requires --assume-additive-acid.\n"
           "Usage: ethermo --temperature K --pressure-pa PA "
           "[--species NAME=MOLES] [--element C|H|O|N=MOLES] "
           "--candidates NAME,NAME,...\n"
           "Repeat --species/--element to sum elemental amounts. "
           "The equilibrium is conditional on the explicit candidate set.\n"
           "Thermodynamic data: NASA CEA NASA9; standard pressure 1 bar (100000 Pa).\n"
           "Model: ideal gas, pure condensed phases with negligible volume; "
           "species temperature ranges apply, no extrapolation.\n"
           "Results are conditional on candidates and do not guarantee physical accuracy.\n"
           "Extensive H and G: J; S and frozen-composition Cp: J/K; ideal gas volume: m^3.\n"
           "NASA source: https://ntrs.nasa.gov/citations/20020085330\n";
}

static Request parse_tp(const std::vector<std::string>& args, const std::vector<Species>& data) {
    Request req{};
    bool has_t = false, has_p = false, has_candidates = false;
    bool has_input = false;
    for (size_t i = 0; i < args.size(); ++i) {
        const auto key = args[i];
        if (i+1 == args.size()) throw std::runtime_error("Missing value for " + key);
        const auto value = args[++i];
        if (key == "--temperature") {
            if (has_t) throw std::runtime_error("Duplicate temperature");
            has_t = true; req.temperature_K = number(value);
        } else if (key == "--pressure-pa") {
            if (has_p) throw std::runtime_error("Duplicate pressure");
            has_p = true; req.pressure_Pa = number(value);
        } else if (key == "--species") {
            has_input = true;
            const auto [name, amount] = assignment(value);
            const auto& species = find_species(data, name);
            for (size_t e = 0; e < 4; ++e) req.element_moles[e] += amount*species.atoms[e];
        } else if (key == "--element") {
            has_input = true;
            const auto [name, amount] = assignment(value);
            if (name.size() != 1) throw std::runtime_error("Unknown element: " + name);
            const auto it = std::find(elements.begin(), elements.end(), name[0]);
            if (it == elements.end()) throw std::runtime_error("Unknown element: " + name);
            req.element_moles[static_cast<size_t>(it-elements.begin())] += amount;
        } else if (key == "--candidates") {
            if (has_candidates) throw std::runtime_error("Duplicate candidate list");
            has_candidates = true;
            size_t start = 0;
            for (;;) {
                const auto end = value.find(',', start);
                const auto name = value.substr(start, end == std::string::npos ? end : end-start);
                if (name.empty()) throw std::runtime_error("Empty candidate name");
                req.candidates.push_back(name);
                if (end == std::string::npos) break;
                start = end+1;
            }
        } else throw std::runtime_error("Unknown option: " + key);
    }
    if (!has_t || !has_p || !has_candidates || !has_input)
        throw std::runtime_error("Temperature, pressure, input amounts and candidates are required");
    return req;
}
ParsedCommand parse_command(const std::vector<std::string>& args, const std::vector<Species>& data) {
    std::vector<std::string> tp_args; std::vector<MassInput> masses;
    bool direct=false, table=false, acid=false, min_set=false, max_set=false, temperature=false, other_input=false;
    double enthalpy=0, tmin=0, tmax=0;
    for(size_t i=0;i<args.size();++i) {
        const auto key=args[i];
        if(key=="--use-user-enthalpies" || key=="--assume-additive-acid") {
            bool& flag=key=="--use-user-enthalpies" ? table : acid;
            if(flag) throw std::runtime_error("Duplicate flag: "+key); flag=true; continue;
        }
        if(i+1==args.size()) throw std::runtime_error("Missing value for "+key);
        const auto value=args[++i];
        if(key=="--enthalpy-j") { if(direct) throw std::runtime_error("Duplicate enthalpy"); direct=true; enthalpy=number(value); }
        else if(key=="--t-min") { if(min_set) throw std::runtime_error("Duplicate t-min"); min_set=true; tmin=number(value); }
        else if(key=="--t-max") { if(max_set) throw std::runtime_error("Duplicate t-max"); max_set=true; tmax=number(value); }
        else if(key=="--mass") { auto [name,kg]=assignment(value); masses.push_back({name,kg}); }
        else { if(key=="--temperature") temperature=true; if(key=="--species"||key=="--element") other_input=true; tp_args.push_back(key); tp_args.push_back(value); }
    }
    const bool hp=direct||table||min_set||max_set||acid;
    if(hp && (temperature || direct==table || !min_set || !max_set)) throw std::runtime_error("HP requires one enthalpy source, t-min and t-max, and excludes temperature");
    if(table && (masses.empty()||other_input)) throw std::runtime_error("User enthalpies require exclusively mass inputs");
    if(acid && !table) throw std::runtime_error("Additive acid requires user enthalpies");
    MassResult mass{};
    if(!masses.empty()) {
        mass=mass_input(masses,table,acid);
        for(size_t i=0;i<elements.size();++i) if(mass.element_moles[i]>0) {
            std::ostringstream v; v << std::setprecision(17) << mass.element_moles[i]; tp_args.push_back("--element"); tp_args.push_back(std::string(1,elements[i])+"="+v.str());
        }
    } else if(acid) throw std::runtime_error("Additive acid requires acid mixture");
    if(hp) { tp_args.push_back("--temperature"); tp_args.push_back("1"); }
    auto req=parse_tp(tp_args,data); ParsedCommand out{}; out.hp=hp; out.tp=req;
    if(hp) out.hp_request={req.pressure_Pa,table?mass.enthalpy_J:enthalpy,tmin,tmax,req.element_moles,req.candidates,table?mass.enthalpy_provenance:"user_direct",mass.warnings};
    return out;
}
Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data) {
    auto parsed=parse_command(args,data); if(parsed.hp) throw std::runtime_error("HP input requires parse_command"); return parsed.tp;
}
} // namespace ethermo
