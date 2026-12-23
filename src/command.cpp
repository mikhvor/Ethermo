#include "command.hpp"
#include "relaxation.hpp"
#include "species_catalog.hpp"
#include "material.hpp"
#include "dos_parser.hpp"
#include <filesystem>
#include <locale>

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <sstream>
#include <iomanip>
#include <map>
#include <set>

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

ElementVector map_component(const std::string& value) {
    ElementVector out{};
    size_t pos=0, count=0;
    const bool named=value.find('=')!=std::string::npos;
    std::set<size_t> seen;
    for (;;) {
        const auto end=value.find(',',pos);
        const auto field=value.substr(pos,end==std::string::npos?end:end-pos);
        if (named) {
            const auto [symbol, amount]=assignment(field);
            const auto index=element_index(symbol);
            if (!index || !seen.insert(*index).second) throw std::runtime_error("Unknown or duplicate map element: "+symbol);
            out[*index]=amount;
        } else {
            if (count>=4) throw std::runtime_error("Map vector needs four elements");
            out[count]=number(field);
        }
        ++count;
        if(end==std::string::npos) break;
        pos=end+1;
    }
    if(!named && count!=4) throw std::runtime_error("Map vector needs four elements");
    return out;
}
}

std::string usage() {
    return "Catalog: --catalog [--thermo-file PATH]; materials: --materials.\n"
           "--thermo-file PATH is an explicit unverified NASA9 import for single TP/HP only; transport, relaxation, series and maps are unsupported.\n"
           "T-x grid: --binary-grid --map-a C,H,O,N|C=1,Ar=1 --map-b C,H,O,N|O=1 --map-x-start X --map-x-end X --map-count N --grid-t-start K --grid-t-end K --grid-t-count N --pressure-pa PA [--candidates NAMES] --phase-threshold-mol N.\n"
           "Conditional relaxation (not physical time): --relax --temperature K --pressure-pa PA --relax-tau TAU --relax-points N --relax-species NAME=MOLES --mobility NAME=K [--relax-rtol R].\n"
           "Transport for single TP/HP: --transport strict|estimate (dilute gas).\n"
           "Series: --series-axis tp-temperature|tp-pressure|hp-pressure --series-start VALUE --series-end VALUE --series-count N.\n"
           "Map: --binary-map --map-a C,H,O,N --map-b C,H,O,N --map-x-start X --map-x-end X --map-count N --phase-threshold-mol N.\n"
           "Map is a discrete fixed T,p section, not a complete phase diagram. Partial or failed points return exit 3.\n"
           "HP: --pressure-pa PA --enthalpy-j J|--use-user-enthalpies --t-min K --t-max K [--mass NAME=KG] [--candidates NAMES].\n"
           "Mass components RG-1,T-1,RP-1,SINTIN,O2,HNO3,N2O4,HNO3_70_N2O4_30,ETHANOL,UDMH,H2,CH4,NH3,N2O.\n"
           "User enthalpies and reference compatibility with NASA are unverified; acid mixture requires --assume-additive-acid.\n"
           "Usage: ethermo --temperature K --pressure-pa PA "
           "[--species NAME=MOLES] [--element SYMBOL=MOLES] "
           "[--candidates NAME,NAME,...]\n"
           "Repeat --species/--element to sum elemental amounts. "
           "Candidates are selected from available data when omitted; results depend on that set.\n"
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
            if (species.charge != 0) throw std::runtime_error("Charged input species require an ionized calculation: " + name);
            for (size_t e = 0; e < element_count; ++e) req.element_moles[e] += amount*species.atoms[e];
        } else if (key == "--element") {
            has_input = true;
            const auto [name, amount] = assignment(value);
            const auto index = element_index(name);
            if (!index) throw std::runtime_error("Unknown element: " + name);
            req.element_moles[*index] += amount;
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
    if (!has_t || !has_p || !has_input)
        throw std::runtime_error("Temperature, pressure and input amounts are required");
    return req;
}
static ParsedCommand parse_command_impl(const std::vector<std::string>& args, const std::vector<Species>& data, bool defer_candidates) {
    std::vector<std::string> tp_args; std::vector<MassInput> masses;
    bool direct=false, table=false, acid=false, min_set=false, max_set=false, temperature=false, other_input=false;
    double enthalpy=0, tmin=0, tmax=0;
    std::optional<TransportPairPolicy> transport;
    for(size_t i=0;i<args.size();++i) {
        const auto key=args[i];
        if(key=="--use-user-enthalpies" || key=="--assume-additive-acid") {
            bool& flag=key=="--use-user-enthalpies" ? table : acid;
            if(flag) throw std::runtime_error("Duplicate flag: "+key); flag=true; continue;
        }
        if(i+1==args.size()) throw std::runtime_error("Missing value for "+key);
        const auto value=args[++i];
        if(key=="--transport") { if(transport) throw std::runtime_error("Duplicate transport policy"); if(value=="strict") transport=TransportPairPolicy::strict; else if(value=="estimate") transport=TransportPairPolicy::estimate; else throw std::runtime_error("Unknown transport policy: "+value); }
        else if(key=="--enthalpy-j") { if(direct) throw std::runtime_error("Duplicate enthalpy"); direct=true; enthalpy=number(value); }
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
    auto req=parse_tp(tp_args,data);
    const bool automatic_hp=hp && req.candidates.empty();
    if(req.candidates.empty() && !defer_candidates) req.candidates=automatic_candidates(req.element_moles,hp?tmin:req.temperature_K,hp?tmax:req.temperature_K,false,data);
    ParsedCommand out{}; out.hp=hp; out.tp=req; out.has_mass=!masses.empty(); out.mass=mass; out.transport=transport;
    if(hp) {
        out.hp_request={req.pressure_Pa,table?mass.enthalpy_J:enthalpy,tmin,tmax,req.element_moles,req.candidates,table?mass.enthalpy_provenance:"user_direct",mass.warnings};
        out.hp_request.search_bracket=automatic_hp;
        if(automatic_hp) out.hp_request.warnings.push_back(automatic_hp_warning);
    }
    return out;
}
ParsedCommand parse_command(const std::vector<std::string>& args, const std::vector<Species>& data) {
    return parse_command_impl(args,data,false);
}
namespace {
std::string quoted(const std::string& value) {
    std::ostringstream o; o << '"';
    for (unsigned char c : value) {
        switch (c) {
        case '"': o << "\\\""; break;
        case '\\': o << "\\\\"; break;
        case '\n': o << "\\n"; break;
        case '\r': o << "\\r"; break;
        case '\t': o << "\\t"; break;
        default: if(c<0x20) o << "\\u00" << std::hex << std::setw(2) << std::setfill('0') << int(c) << std::dec; else o << char(c);
        }
    }
    o << '"'; return o.str();
}
void atom_json(std::ostringstream& out, const ElementVector& atoms) {
    out << '{'; bool first=true; for(size_t i=0;i<element_count;++i) { if(i>=4 && atoms[i]==0) continue; if(!first) out << ','; first=false; out << quoted(std::string(element_symbols[i])) << ':' << atoms[i]; } out << '}';
}
}
static std::string append_mass(const ParsedCommand& request, const std::string& output) {
    if(!request.has_mass) return output;
    std::ostringstream out; out << std::setprecision(17) << output.substr(0,output.size()-1) << ",\"mass_input\":{\"components\":[";
    for(size_t i=0;i<request.mass.components.size();++i) {
        if(i) out << ','; const auto& c=request.mass.components[i];
        out << "{\"component\":" << quoted(c.component) << ",\"mass_kg\":" << c.mass_kg
            << ",\"phase\":\"unknown\",\"user_enthalpy_phase\":";
        if(!c.user_enthalpy_used) out << "null";
        else if(c.component=="O2" || c.component=="H2" || c.component=="CH4") out << "\"liquid\"";
        else out << "\"unknown\"";
        out << ",\"composition_source\":" << quoted(c.source) << ",\"elemental_formula\":";
        if(c.mixture) out << "null"; else atom_json(out,c.elemental_formula);
        out << ",\"mixture_mass_fractions\":";
        if(c.mixture) out << "[{\"component\":\"HNO3\",\"mass_fraction\":0.7},{\"component\":\"N2O4\",\"mass_fraction\":0.3}]";
        else out << "[]";
        out << '}';
    }
    out << "],\"mass_element_moles\":"; atom_json(out,request.mass.element_moles);
    out << ",\"input_element_moles\":"; atom_json(out,request.tp.element_moles);
    out << ",\"element_amount_unit\":\"mol_atoms\",\"mass_unit\":\"kg\",\"atomic_mass_source\":\"NASA CEA thermo-subset.inp\",\"warnings\":[";
    for(size_t i=0;i<request.mass.warnings.size();++i) { if(i) out << ','; out << quoted(request.mass.warnings[i]); }
    out << "]}}"; return out.str();
}
static std::string transport_json(const TransportResult& t) {
    std::ostringstream o; o << std::setprecision(17);
    auto strings=[&](const auto& values) { o << '['; for(size_t i=0;i<values.size();++i) { if(i) o << ','; o << quoted(values[i]); } o << ']'; };
    auto property=[&](const TransportProperty& p, const char* unit) { o << "{\"status\":" << quoted(p.status) << ",\"" << unit << "\":"; if(p.value) o << *p.value; else o << "null"; o << ",\"reason\":"; if(p.reason.empty()) o << "null"; else o << quoted(p.reason); o << '}'; };
    o << "{\"model\":" << quoted(t.model) << ",\"temperature_K\":" << t.temperature_K << ",\"gas_total_mol\":" << t.gas_total_mol << ",\"pair_policy\":" << quoted(t.pair_policy==TransportPairPolicy::strict?"strict":"estimate") << ",\"viscosity\":";
    property(t.viscosity,"value_Pa_s"); o << ",\"frozen_thermal_conductivity\":"; property(t.frozen_thermal_conductivity,"value_W_m_K"); o << ",\"sources\":[";
    for(size_t i=0;i<t.sources.size();++i) { if(i) o << ','; const auto& s=t.sources[i]; o << "{\"species\":"; strings(s.species); o << ",\"property\":" << quoted(s.property) << ",\"reference\":" << quoted(s.reference) << ",\"source_url\":" << quoted(s.source_url) << ",\"license\":" << quoted(s.license) << ",\"revision\":" << quoted(s.revision) << ",\"sha256\":" << quoted(s.sha256) << ",\"temperature_range_K\":[" << s.temperature_range_K[0] << ',' << s.temperature_range_K[1] << "],\"input_unit\":" << quoted(s.input_unit) << '}'; }
    o << "],\"estimated_pairs\":["; for(size_t i=0;i<t.estimated_pairs.size();++i) { if(i) o << ','; const auto& e=t.estimated_pairs[i]; o << "{\"species\":"; strings(e.species); o << ",\"method\":" << quoted(e.method) << ",\"reason\":" << quoted(e.reason) << '}'; } o << "],\"warnings\":"; strings(t.warnings); o << '}'; return o.str();
}
std::optional<double> element_basis_kg(const ElementVector& atoms) {
    double mass = 0;
    for (size_t i = 0; i < atoms.size(); ++i) {
        if (!std::isfinite(atoms[i]) || atoms[i] < 0) return std::nullopt;
        if (atoms[i] == 0) continue;
        const auto weight = atomic_mass_g_mol(i);
        if (!weight) return std::nullopt;
        mass += atoms[i] * *weight / 1000.0;
    }
    if (!std::isfinite(mass) || mass <= 0) return std::nullopt;
    return mass;
}
CommandOutput execute_single_with_solvers(const ParsedCommand& request, const std::vector<Species>& data,
                                          const CommandSolvers& solvers) {
    SingleSnapshot single{}; single.request = request;
    std::string output;
    if (request.hp) {
        if (!solvers.hp) throw std::invalid_argument("Missing HP solver");
        single.hp_result = solvers.hp(request.hp_request, data);
        output = json(*single.hp_result);
    } else {
        if (!solvers.tp) throw std::invalid_argument("Missing TP solver");
        single.tp_result = solvers.tp(request.tp, data);
        output = json(*single.tp_result);
    }
    output = append_mass(request, output);
    const Result& tp = request.hp ? single.hp_result->tp_result : *single.tp_result;
    const bool condensed_present=std::any_of(tp.amounts.begin(),tp.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;});
    const bool gas_present=std::any_of(tp.amounts.begin(),tp.amounts.end(),[](const Amount& a){return !a.condensed && a.moles>0;});
    const bool volume_unknown=condensed_present && !gas_present && tp.properties.ideal_gas_volume_m3==0;
    if(volume_unknown) {
        output.pop_back(); output += ",\"volume_warning\":" + quoted(condensed_volume_warning) + "}";
    }
    if (request.transport) {
        single.transport = calculate_transport(tp.temperature_K, tp.amounts, *request.transport, nasa_transport_data(), data);
        output.pop_back(); output += ",\"transport\":" + transport_json(*single.transport) + "}";
    }
    CommandSnapshot snapshot{};
    snapshot.kind = request.hp ? "hp" : "tp"; snapshot.status = "complete";
    snapshot.basis_kg = element_basis_kg(request.hp ? request.hp_request.element_moles : request.tp.element_moles);
    snapshot.thermodynamic_data = data;
    if (request.has_mass) snapshot.warnings = request.mass.warnings;
    if (single.hp_result) snapshot.warnings.insert(snapshot.warnings.end(), single.hp_result->warnings.begin(), single.hp_result->warnings.end());
    if (single.transport) snapshot.warnings.insert(snapshot.warnings.end(), single.transport->warnings.begin(), single.transport->warnings.end());
    if(volume_unknown)
        snapshot.warnings.push_back(condensed_volume_warning);
    snapshot.result = std::move(single);
    CommandOutput result{std::move(output), 0}; result.snapshot = std::move(snapshot); return result;
}
CommandOutput execute_single(const ParsedCommand& request, const std::vector<Species>& data) {
    return execute_single_with_solvers(request, data, {solve, solve_hp});
}
std::string command_result(const ParsedCommand& request, const std::vector<Species>& data) {
    return execute_single(request, data).text;
}
namespace {
// This mode has its own strict option set so flags belonging to other modes cannot
// be consumed as values or silently ignored.
RelaxRequest parse_relaxation(const std::vector<std::string>& args) {
    RelaxRequest req{};
    bool mode=false, temperature=false, pressure=false, tau=false, points=false, rtol=false;
    std::vector<std::pair<std::string,double>> mobilities;
    for (size_t i=0; i<args.size(); ++i) {
        const auto& key=args[i];
        if (key=="--relax") {
            if (mode) throw std::runtime_error("Duplicate --relax");
            mode=true; continue;
        }
        if (key!="--temperature" && key!="--pressure-pa" && key!="--relax-tau" &&
            key!="--relax-points" && key!="--relax-rtol" && key!="--relax-species" && key!="--mobility")
            throw std::runtime_error("Option not allowed in conditional relaxation: " + key);
        if (i+1==args.size() || args[i+1].rfind("--",0)==0)
            throw std::runtime_error("Missing value for " + key);
        const auto& value=args[++i];
        if (key=="--temperature") { if(temperature) throw std::runtime_error("Duplicate temperature"); temperature=true; req.temperature_K=number(value); }
        else if (key=="--pressure-pa") { if(pressure) throw std::runtime_error("Duplicate pressure"); pressure=true; req.pressure_Pa=number(value); }
        else if (key=="--relax-tau") { if(tau) throw std::runtime_error("Duplicate relaxation coordinate"); tau=true; req.target_tau=number(value); }
        else if (key=="--relax-rtol") { if(rtol) throw std::runtime_error("Duplicate relaxation tolerance"); rtol=true; req.rtol=number(value); }
        else if (key=="--relax-points") {
            if(points) throw std::runtime_error("Duplicate relaxation points"); points=true;
            if(value.empty() || value.find_first_not_of("0123456789")!=std::string::npos)
                throw std::runtime_error("Invalid relaxation points");
            size_t pos=0; unsigned long n;
            try { n=std::stoul(value,&pos); } catch(const std::exception&) { throw std::runtime_error("Invalid relaxation points"); }
            if(pos!=value.size() || n<2 || n>101) throw std::runtime_error("Relaxation points must be 2..101");
            req.points=static_cast<unsigned>(n);
        } else if (key=="--relax-species") {
            const auto v=assignment(value);
            if(v.second<=0) throw std::runtime_error("Relaxation amounts must be positive");
            if(std::any_of(req.species.begin(),req.species.end(),[&](const auto& x){ return x.name==v.first; }))
                throw std::runtime_error("Duplicate relaxation species: " + v.first);
            req.species.push_back({v.first,v.second,0});
        } else {
            const auto v=assignment(value);
            if(std::any_of(mobilities.begin(),mobilities.end(),[&](const auto& x){ return x.first==v.first; }))
                throw std::runtime_error("Duplicate mobility: " + v.first);
            mobilities.push_back(v);
        }
    }
    if(!mode || !temperature || !pressure || !tau || !points || req.species.empty())
        throw std::runtime_error("Relaxation requires T, p, tau, points and species");
    if(mobilities.size()!=req.species.size()) throw std::runtime_error("Each relaxation species needs exactly one mobility");
    for(auto& species:req.species) {
        const auto it=std::find_if(mobilities.begin(),mobilities.end(),[&](const auto& x){return x.first==species.name;});
        if(it==mobilities.end()) throw std::runtime_error("Missing mobility for " + species.name);
        species.mobility=it->second;
    }
    return req;
}
std::string relaxation_json(const RelaxResult& r) {
    std::ostringstream o; o<<std::setprecision(17);
    o<<"{\"kind\":\"conditional_relaxation\",\"status\":"<<quoted(r.complete?"complete":"incomplete")
     <<",\"tau\":"<<r.tau<<",\"target_tau\":"<<r.target_tau<<",\"temperature_K\":"<<r.temperature_K
     <<",\"pressure_Pa\":"<<r.pressure_Pa<<",\"G_J\":"<<r.G_J<<",\"species\":[";
    for(size_t i=0;i<r.species.size();++i) { if(i)o<<','; const auto& s=r.species[i]; o<<"{\"name\":"<<quoted(s.name)<<",\"amount_mol\":"<<s.amount_mol<<",\"mobility\":"<<s.mobility<<'}'; }
    o<<"],\"element_residuals_mol\":"; atom_json(o,r.element_residuals_mol);
    o<<",\"diagnostics\":{\"accepted_steps\":"<<r.diagnostics.accepted_steps<<",\"rejected_steps\":"<<r.diagnostics.rejected_steps<<",\"reason\":";
    if(r.diagnostics.reason)o<<quoted(*r.diagnostics.reason);else o<<"null";
    o<<",\"linear_residual\":";if(r.diagnostics.linear_residual)o<<*r.diagnostics.linear_residual;else o<<"null";
    o<<"},\"warnings\":[";for(size_t i=0;i<r.warnings.size();++i){if(i)o<<',';o<<quoted(r.warnings[i]);}o<<"],\"trajectory\":[";
    for(size_t i=0;i<r.trajectory.size();++i){if(i)o<<',';const auto& p=r.trajectory[i];
        o<<"{\"index\":"<<p.index<<",\"tau\":"<<p.tau<<",\"status\":"<<quoted(p.reached?"ok":"unreached");
        if(p.reached){o<<",\"G_J\":"<<p.G_J<<",\"species\":[";for(size_t j=0;j<p.amounts.size();++j){if(j)o<<',';o<<"{\"name\":"<<quoted(r.species.at(j).name)<<",\"amount_mol\":"<<p.amounts[j]<<'}';}o<<"],\"element_residuals_mol\":";atom_json(o,p.element_residuals_mol);}
        o<<'}';
    }
    o<<"]}";return o.str();
}
}
namespace {
GridRequest parse_grid(const std::vector<std::string>& args) {
    const std::set<std::string> valid = {"--map-a", "--map-b", "--map-x-start", "--map-x-end", "--map-count", "--grid-t-start", "--grid-t-end", "--grid-t-count", "--pressure-pa", "--candidates", "--phase-threshold-mol"};
    std::map<std::string,std::string> values; bool mode=false;
    for(size_t i=0;i<args.size();++i) {
        const auto& key=args[i];
        if(key=="--binary-grid") { if(mode) throw std::runtime_error("Duplicate grid mode"); mode=true; continue; }
        if(!valid.count(key)) throw std::runtime_error("Option not allowed in binary grid: " + key);
        if(i+1==args.size() || args[i+1].rfind("--",0)==0) throw std::runtime_error("Missing value for " + key);
        const auto& value=args[++i];
        if(value.empty() || !values.emplace(key,value).second) throw std::runtime_error("Duplicate or empty grid parameter: " + key);
    }
    if(!mode || (values.size()!=valid.size() && !(values.size()+1==valid.size() && !values.count("--candidates")))) throw std::runtime_error("Binary grid requires all map, grid, pressure and threshold parameters");
    auto count=[](const std::string& value) {
        if(value.empty() || value.find_first_not_of("0123456789")!=std::string::npos) throw std::runtime_error("Invalid grid count");
        unsigned long parsed; size_t pos=0;
        try { parsed=std::stoul(value,&pos); } catch(const std::exception&) { throw std::runtime_error("Invalid grid count"); }
        if(pos!=value.size() || parsed==0 || parsed>64) throw std::runtime_error("Grid count must be 1..64");
        return static_cast<unsigned>(parsed);
    };
    GridRequest r{}; r.component_a_atom_mol=map_component(values.at("--map-a")); r.component_b_atom_mol=map_component(values.at("--map-b"));
    r.x_start=number(values.at("--map-x-start")); r.x_end=number(values.at("--map-x-end")); r.x_count=count(values.at("--map-count"));
    r.t_start_K=number(values.at("--grid-t-start")); r.t_end_K=number(values.at("--grid-t-end")); r.t_count=count(values.at("--grid-t-count"));
    r.pressure_Pa=number(values.at("--pressure-pa")); r.phase_threshold_mol=number(values.at("--phase-threshold-mol"));
    if(values.count("--candidates")) { const auto& names=values.at("--candidates"); size_t start=0;
    for(;;) { const auto end=names.find(',',start); auto name=names.substr(start,end==std::string::npos?end:end-start); if(name.empty()) throw std::runtime_error("Empty candidate name"); r.candidates.push_back(name); if(end==std::string::npos)break; start=end+1; } }
    return r;
}
std::string grid_json(const GridResult& r) {
    std::ostringstream o; o<<std::setprecision(17);
    auto array=[&](const auto& items) { o<<'['; for(size_t i=0;i<items.size();++i){if(i)o<<',';o<<items[i];} o<<']'; };
    o<<"{\"kind\":\"binary_phase_grid\",\"status\":"<<quoted(r.status)<<",\"basis_mol\":1,\"component_a_atom_mol\":[";
    for(size_t i=0;i<4;i++){if(i)o<<',';o<<r.request.component_a_atom_mol[i];} o<<']';
    o<<",\"component_b_atom_mol\":["; for(size_t i=0;i<4;i++){if(i)o<<',';o<<r.request.component_b_atom_mol[i];} o<<']';
    o<<",\"component_a_elements\":"; atom_json(o,r.request.component_a_atom_mol); o<<",\"component_b_elements\":"; atom_json(o,r.request.component_b_atom_mol);
    o<<",\"pressure_Pa\":"<<r.request.pressure_Pa<<",\"phase_threshold_mol\":"<<r.request.phase_threshold_mol<<",\"candidates\":[";
    for(size_t i=0;i<r.request.candidates.size();++i){if(i)o<<',';o<<quoted(r.request.candidates[i]);}
    o<<"],\"thermodynamic_data\":{\"kind\":"<<quoted(r.thermodynamic_data.kind)<<",\"revision\":";
    if(r.thermodynamic_data.revision)o<<quoted(*r.thermodynamic_data.revision);else o<<"null";
    o<<",\"upstream_sha256\":";if(r.thermodynamic_data.upstream_sha256)o<<quoted(*r.thermodynamic_data.upstream_sha256);else o<<"null";
    o<<",\"standard_pressure_Pa\":"<<r.thermodynamic_data.standard_pressure_Pa<<"},\"temperature_axis_K\":";array(r.temperature_axis_K);
    o<<",\"x_axis\":";array(r.x_axis);o<<",\"points\":[";
    for(size_t i=0;i<r.points.size();++i) {
        if(i)o<<',';const auto& point=r.points[i];const auto& p=point.analysis;
        o<<"{\"index\":"<<point.index<<",\"t_index\":"<<point.t_index<<",\"x_index\":"<<point.x_index<<",\"temperature_K\":"<<point.temperature_K<<",\"x\":"<<point.x<<",\"element_moles\":";atom_json(o,p.element_moles); o<<",\"candidates\":["; for(size_t j=0;j<p.candidates.size();++j){if(j)o<<',';o<<quoted(p.candidates[j]);} o<<']';
        if(p.tp_result) {
            o<<",\"status\":\"ok\",\"result\":"<<json(*p.tp_result)<<",\"gas_total_mol\":"<<p.gas_total_mol<<",\"gas_species\":[";
            for(size_t j=0;j<p.gas_species.size();++j){if(j)o<<',';const auto& g=p.gas_species[j];o<<"{\"name\":"<<quoted(g.name)<<",\"phase\":\"gas\",\"amount_mol\":"<<g.moles<<'}';}
            o<<"],\"phases\":[";for(size_t j=0;j<p.phases.size();++j){if(j)o<<',';const auto& f=p.phases[j];o<<"{\"name\":"<<quoted(f.name)<<",\"phase\":\"condensed\",\"amount_mol\":"<<f.amount_mol<<",\"presence\":"<<quoted(f.presence)<<'}';}o<<']';
        } else o<<",\"status\":\"error\",\"error\":"<<quoted(p.error);
        o<<'}';
    }
    o<<"]}";return o.str();
}
}

namespace {
constexpr const char* catalog_revision = "2f79a647e85737742fb08a127da00d1ea1d069da";
constexpr const char* catalog_url = "https://github.com/nasa/cea/blob/2f79a647e85737742fb08a127da00d1ea1d069da/data/thermo.inp";
const CatalogUnits catalog_units{};
std::string units_json(const CatalogUnits& u) {
    return "{\"temperature\":"+quoted(u.temperature)+",\"pressure\":"+quoted(u.pressure)+
           ",\"heat_capacity\":"+quoted(u.heat_capacity)+",\"enthalpy\":"+quoted(u.enthalpy)+
           ",\"entropy\":"+quoted(u.entropy)+",\"gibbs_energy\":"+quoted(u.gibbs_energy)+
           ",\"nasa9_basis\":"+quoted(u.nasa9_basis)+"}";
}
void intervals_json(std::ostringstream& o, const std::vector<std::array<double,2>>& ranges) {
    o << '['; for(size_t i=0;i<ranges.size();++i) { if(i)o << ','; o << '[' << ranges[i][0] << ',' << ranges[i][1] << ']'; } o << ']';
}
std::string import_json(const CatalogSnapshot& snap) {
    std::ostringstream o; o.imbue(std::locale::classic()); o << std::setprecision(17);
    o << "{\"kind\":\"user_supplied_unverified\",\"sha256\":" << quoted(snap.sha256()) << ",\"format\":\"ETHERMO_NASA9 1\",\"p0_Pa\":100000,\"units\":" << units_json(catalog_units) << ",\"records\":[";
    for(size_t i=0;i<snap.imports().size();++i) { if(i)o << ','; const auto& p=snap.imports()[i];
        o << "{\"id\":" << quoted(p.id) << ",\"phase\":\"gas\",\"neutral_assertion\":true,\"charge_assertion\":0,\"atoms\":"; atom_json(o,p.atoms);
        o << ",\"source\":" << quoted(p.source) << ",\"license\":" << quoted(p.license) << ",\"reference_state\":" << quoted(p.reference_state) << ",\"intervals_K\":"; intervals_json(o,p.intervals_K); o << '}';
    } o << "]}"; return o.str();
}
SpeciesCatalogResult make_species_catalog(const std::vector<Species>& data, const CatalogSnapshot* snap) {
    SpeciesCatalogResult result; result.species=data;
    for (const auto& species : data) {
        const ImportedProvenance* imported=nullptr;
        if (snap) for (const auto& p : snap->imports()) if (p.id==species.name) { imported=&p; break; }
        SpeciesCatalogEntry entry{};
        entry.id=species.name; entry.phase=species.condensed?"condensed":"gas"; entry.atoms=species.atoms; entry.charge=species.charge;
        for (const auto& interval : species.intervals) entry.intervals_K.push_back({interval.minimum_K,interval.maximum_K});
        entry.source=imported?imported->source:species.reference;
        if (!imported) { entry.source_url=catalog_url; entry.revision=catalog_revision; }
        entry.p0_Pa=standard_pressure; entry.units=catalog_units;
        entry.license=imported?imported->license:"NASA CEA Apache-2.0; see NOTICE-NASA.txt and original sources";
        entry.reference_state=imported?imported->reference_state:"unknown";
        entry.origin=imported?"user_supplied_unverified":"NASA9_pinned";
        result.entries.push_back(std::move(entry));
    }
    return result;
}
std::string catalog_json(const SpeciesCatalogResult& data, const CatalogSnapshot* snap) {
    std::ostringstream o; o.imbue(std::locale::classic()); o << std::setprecision(17) << "{\"kind\":\"species_catalog\",\"species\":[";
    for(size_t i=0;i<data.entries.size();++i) {
        if(i)o<<','; const auto& e=data.entries[i];
        o<<"{\"id\":"<<quoted(e.id)<<",\"phase\":"<<quoted(e.phase)<<",\"charge\":"<<e.charge<<",\"atoms\":"; atom_json(o,e.atoms);
        o<<",\"intervals_K\":"; intervals_json(o,e.intervals_K); o<<",\"source\":"<<quoted(e.source)<<",\"source_url\":";
        if(e.source_url)o<<quoted(*e.source_url);else o<<"null";
        o<<",\"revision\":"; if(e.revision)o<<quoted(*e.revision);else o<<"null";
        o<<",\"p0_Pa\":"<<e.p0_Pa<<",\"units\":"<<units_json(e.units)<<",\"license\":"<<quoted(e.license)<<",\"reference_state\":"<<quoted(e.reference_state)<<",\"origin\":"<<quoted(e.origin)<<'}';
    }
    o << ']'; if(snap)o<<",\"thermo_import\":"<<import_json(*snap)<<",\"warnings\":[\"User-supplied data and NASA standard-state compatibility are unverified; physical validity and rights are not established.\"]"; o << '}'; return o.str();
}
std::string materials_json() {
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(17)<<"{\"kind\":\"materials_catalog\",\"materials\":[";
    const auto& data=material_catalog(); for(size_t i=0;i<data.size();++i) { if(i)o<<','; const auto& m=data[i]; o<<"{\"id\":"<<quoted(m.id)<<",\"atoms_or_mixture\":";
        if(m.mixture) {o<<"{\"kind\":\"mass_mixture\",\"components\":[";for(size_t j=0;j<m.components.size();++j){if(j)o<<',';o<<"{\"id\":"<<quoted(m.components[j].id)<<",\"mass_fraction\":"<<m.components[j].mass_fraction<<'}';}o<<"]}";}
        else {o<<"{\"kind\":\"formula\",\"atoms\":";atom_json(o,m.atoms);o<<'}';}
        o<<",\"enthalpy_kJ_kg\":";if(m.enthalpy_kJ_kg)o<<*m.enthalpy_kJ_kg;else o<<"null";
        o<<",\"phase\":"<<quoted(m.phase)<<",\"enthalpy_phase\":";if(m.enthalpy_phase)o<<quoted(*m.enthalpy_phase);else o<<"null";
        o<<",\"source\":"<<quoted(m.source)<<",\"license\":"<<quoted(m.license)<<'}';
    } o<<"]}";return o.str();
}
}

static std::vector<std::string> hp_input_warnings(const HPRequest& request) {
    auto warnings=request.warnings;
    warnings.push_back(request.enthalpy_provenance=="user_direct"?
        "Direct enthalpy conditions and reference compatibility with the selected thermodynamic data are unverified; physical applicability is unverified.":
        "User table enthalpy conditions and reference compatibility with the selected thermodynamic data are unknown; physical applicability is unverified.");
    return warnings;
}
static CommandOutput execute_command_impl(const std::vector<std::string>& args, const std::vector<Species>& data) {
    bool catalog=false, materials=false, has_file=false; std::string path; std::vector<std::string> rest;
    for(size_t i=0;i<args.size();++i) {
        const auto& key=args[i];
        if(key=="--catalog") {if(catalog) throw std::runtime_error("Duplicate --catalog");catalog=true;}
        else if(key=="--materials") {if(materials) throw std::runtime_error("Duplicate --materials");materials=true;}
        else if(key=="--thermo-file") {if(has_file)throw std::runtime_error("Duplicate --thermo-file");has_file=true;if(i+1==args.size()||args[i+1].empty()||args[i+1].rfind("--",0)==0)throw std::runtime_error("Missing --thermo-file path");path=args[++i];}
        else rest.push_back(key);
    }
    if(catalog || materials || has_file) {
        if(catalog && materials) throw std::runtime_error("Catalog and materials modes conflict");
        if(materials) {if(has_file||!rest.empty())throw std::runtime_error("Materials mode excludes all other options"); CommandOutput out{materials_json(),0}; CommandSnapshot snap{}; snap.kind="materials_catalog"; snap.status="complete"; snap.result=MaterialsCatalogResult{material_catalog()}; out.snapshot=std::move(snap); return out;}
        if(catalog && !rest.empty())throw std::runtime_error("Catalog mode excludes calculation options");
        if(has_file) {
            const std::set<std::string> values={"--temperature","--pressure-pa","--species","--element","--candidates","--enthalpy-j","--t-min","--t-max","--mass"};
            for(size_t i=0;i<rest.size();++i) {
                const auto& a=rest[i];
                if(a=="--use-user-enthalpies" || a=="--assume-additive-acid") continue;
                if(!values.count(a)) throw std::runtime_error("Thermo import is supported only for single TP/HP: "+a);
                if(i+1==rest.size() || rest[i+1].rfind("--",0)==0) throw std::runtime_error("Missing value for "+a);
                ++i;
            }
        }
        if(!has_file) { auto entries=make_species_catalog(nasa_species(),nullptr); CommandOutput out{catalog_json(entries,nullptr),0}; CommandSnapshot result{}; result.kind="species_catalog"; result.status="complete"; result.thermodynamic_data=nasa_species(); result.result=std::move(entries); out.snapshot=std::move(result); return out; }
        const auto snap=[&]() {
            try { return import_catalog(std::filesystem::u8path(path)); }
            catch(const CatalogError& e) {
                std::string message=std::string(e.what())+" (line="+(e.line?std::to_string(*e.line):"null");
                if(!e.id.empty()) message+=", id="+e.id;
                throw std::runtime_error(message+")");
            }
        }();
        if(catalog) { auto entries=make_species_catalog(snap.species(),&snap); CommandOutput out{catalog_json(entries,&snap),0}; CommandSnapshot result{}; result.kind="species_catalog"; result.status="complete"; result.thermodynamic_data=snap.species(); result.imported_catalog=snap; result.warnings.push_back("User-supplied data and NASA standard-state compatibility are unverified; physical validity and rights are not established."); result.result=std::move(entries); out.snapshot=std::move(result); return out; }
        auto parsed=parse_command(rest,snap.species());
        if(parsed.hp) parsed.hp_request.warnings.push_back("Imported HP root is locally checked only; global uniqueness and physical validity are not established.");
        auto result=execute_single(parsed,snap.species()); result.text.pop_back();
        result.text+=",\"thermo_import\":"+import_json(snap)+",\"thermo_import_warnings\":[\"User-supplied data and NASA standard-state compatibility are unverified; physical validity and rights are not established.\"]}";
        result.snapshot->imported_catalog=snap;
        result.snapshot->warnings.push_back("User-supplied data and NASA standard-state compatibility are unverified; physical validity and rights are not established.");
        return result;
    }

    if(std::find(args.begin(),args.end(),"--binary-grid")!=args.end()) { auto result=calculate_binary_grid(parse_grid(args),data); auto text=grid_json(result); const int code=result.status=="complete"?0:3; CommandOutput out{std::move(text),code,result}; CommandSnapshot snapshot{}; snapshot.kind="binary_phase_grid"; snapshot.status=result.status; snapshot.thermodynamic_data=data; snapshot.result=std::move(result); out.snapshot=std::move(snapshot); return out; }
    // Recognize no-value flags before scanning value-bearing options.
    bool relax=false;
    for(size_t i=0;i<args.size();++i) {
        const auto& key=args[i];
        if(key=="--relax") { relax=true; continue; }
        if(key=="--binary-map" || key=="--use-user-enthalpies" || key=="--assume-additive-acid") continue;
        if(i+1<args.size()) ++i;
    }
    if(relax) { auto result=conditional_relaxation(parse_relaxation(args)); CommandOutput out{relaxation_json(result),result.complete?0:3}; CommandSnapshot snapshot{}; snapshot.kind="conditional_relaxation"; snapshot.status=result.complete?"complete":"partial"; snapshot.warnings=result.warnings; snapshot.thermodynamic_data=data; snapshot.result=std::move(result); out.snapshot=std::move(snapshot); return out; }
    bool map=false, has_series=false, series_flag=false, map_flag=false; std::string axis, start, end, count, a, b, threshold;
    bool ht=false,hp=false; std::vector<std::string> common, entries;
    auto once=[](std::string& field,const std::string& value){ if(!field.empty() || value.empty()) throw std::runtime_error("Duplicate or empty analysis parameter"); field=value; };
    for(size_t i=0;i<args.size();++i) {
        const auto key=args[i];
        if(key.rfind("--series-",0)==0) series_flag=true;
        if(key.rfind("--map-",0)==0 || key=="--phase-threshold-mol") map_flag=true;
        if(key=="--binary-map") { if(map) throw std::runtime_error("Duplicate map mode"); map=true; continue; }
        if(key=="--use-user-enthalpies" || key=="--assume-additive-acid") {common.push_back(key);continue;}
        if(i+1==args.size()) throw std::runtime_error("Missing value for "+key);
        const auto val=args[++i];
        if(key=="--series-axis") {has_series=true;once(axis,val);}
        else if(key=="--series-start"||key=="--map-x-start") once(start,val);
        else if(key=="--series-end"||key=="--map-x-end") once(end,val);
        else if(key=="--series-count"||key=="--map-count") once(count,val);
        else if(key=="--map-a") once(a,val);
        else if(key=="--map-b") once(b,val);
        else if(key=="--phase-threshold-mol") once(threshold,val);
        else {if(key=="--temperature")ht=true;if(key=="--pressure-pa")hp=true;common.push_back(key);common.push_back(val);if(key=="--species"||key=="--element"||key=="--mass") {entries.push_back(key);entries.push_back(val);}}
    }
    if(!map&&!has_series) {auto q=parse_command(args,data);return execute_single(q,data);}
    if(std::find(common.begin(),common.end(),"--transport")!=common.end()) throw std::runtime_error("Transport is not supported for series or maps");
    if(map==has_series || (map&&series_flag) || (has_series&&map_flag) || start.empty() || end.empty() || count.empty()) throw std::runtime_error("Invalid analysis mode");
    size_t pos=0; unsigned long n; try { n=std::stoul(count,&pos); } catch(...) { throw std::runtime_error("Invalid count"); }
    if(pos!=count.size() || n==0 || n>256) throw std::runtime_error("Invalid count");
    const double lo=number(start),hi=number(end); ParsedCommand base{}; BinaryMapRequest m{}; SeriesRequest sr{}; AnalysisResult ar;
    if(map) {
        if(a.empty()||b.empty()||threshold.empty()||!ht||!hp||!entries.empty()) throw std::runtime_error("Invalid map inputs");
        for(const auto& v:common) if(v=="--enthalpy-j"||v=="--use-user-enthalpies"||v=="--assume-additive-acid"||v=="--t-min"||v=="--t-max") throw std::runtime_error("Map excludes HP");
        m.component_a_atom_mol=map_component(a);m.component_b_atom_mol=map_component(b);m.start=lo;m.end=hi;m.count=unsigned(n);m.phase_threshold_mol=number(threshold);
        common.insert(common.end(),{"--element","C=1"});base=parse_command_impl(common,data,true);m.temperature_K=base.tp.temperature_K;m.pressure_Pa=base.tp.pressure_Pa;m.candidates=base.tp.candidates;
        ar=calculate_binary_map(m,data);
    } else {
        if(!a.empty()||!b.empty()||!threshold.empty()) throw std::runtime_error("Map flags in series");
        if(axis=="tp-temperature") {if(ht||!hp) throw std::runtime_error("Invalid temperature series flags");common.insert(common.end(),{"--temperature","1"});sr.axis=SeriesAxis::tp_temperature;}
        else if(axis=="tp-pressure") {if(!ht||hp) throw std::runtime_error("Invalid pressure series flags");common.insert(common.end(),{"--pressure-pa","1"});sr.axis=SeriesAxis::tp_pressure;}
        else if(axis=="hp-pressure") {if(ht||hp) throw std::runtime_error("Invalid HP series flags");common.insert(common.end(),{"--pressure-pa","1"});sr.axis=SeriesAxis::hp_pressure;}
        else throw std::runtime_error("Unknown series axis");
        base=parse_command_impl(common,data,true);
        if((sr.axis==SeriesAxis::hp_pressure)!=base.hp) throw std::runtime_error("Series mode conflicts with TP/HP flags");
        sr.start=lo;sr.end=hi;sr.count=unsigned(n);sr.tp=base.tp;sr.hp=base.hp_request;ar=calculate_series(sr,data);
    }
    std::ostringstream o;o<<std::setprecision(17)<<"{\"kind\":"<<quoted(map?"binary_phase_map":"series")<<",\"status\":"<<quoted(ar.status);
    if(map) {o<<",\"basis_mol\":1,\"component_a_atom_mol\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<m.component_a_atom_mol[i];}o<<"],\"component_b_atom_mol\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<m.component_b_atom_mol[i];}o<<"],\"component_a_elements\":";atom_json(o,m.component_a_atom_mol);o<<",\"component_b_elements\":";atom_json(o,m.component_b_atom_mol);o<<",\"phase_threshold_mol\":"<<m.phase_threshold_mol;}
    else o<<",\"axis\":"<<quoted(axis)<<",\"axis_unit\":"<<quoted(sr.axis==SeriesAxis::tp_temperature?"K":"Pa");
    o<<",\"request\":{\"start\":"<<lo<<",\"end\":"<<hi<<",\"count\":"<<n<<",\"candidates\":[";const auto& names=map?m.candidates:base.tp.candidates;for(size_t i=0;i<names.size();i++){if(i)o<<',';o<<quoted(names[i]);}o<<']';
    if(map) {o<<",\"component_a_atom_mol\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<m.component_a_atom_mol[i];}o<<"],\"component_b_atom_mol\":[";for(int i=0;i<4;i++){if(i)o<<',';o<<m.component_b_atom_mol[i];}o<<"],\"temperature_K\":"<<m.temperature_K<<",\"pressure_Pa\":"<<m.pressure_Pa;}
    else {
        o<<",\"element_moles\":";atom_json(o,base.tp.element_moles);o<<",\"input_entries\":[";for(size_t i=0;i<entries.size();i+=2){if(i)o<<',';auto x=assignment(entries[i+1]);o<<"{\"kind\":"<<quoted(entries[i].substr(2))<<",\"name\":"<<quoted(x.first)<<",\"amount\":"<<x.second<<",\"unit\":"<<quoted(entries[i]=="--mass"?"kg":"mol")<<",\"source\":"<<quoted(entries[i]=="--mass"?"user supplied, unverified":"user input")<<'}';}o<<']';
        if(sr.axis==SeriesAxis::tp_pressure)o<<",\"temperature_K\":"<<base.tp.temperature_K;
        if(sr.axis==SeriesAxis::tp_temperature)o<<",\"pressure_Pa\":"<<base.tp.pressure_Pa;
        if(base.hp){o<<",\"target_enthalpy_J\":"<<base.hp_request.enthalpy_J<<",\"temperature_bracket_K\":["<<base.hp_request.minimum_K<<','<<base.hp_request.maximum_K<<"],\"enthalpy_provenance\":"<<quoted(base.hp_request.enthalpy_provenance)<<",\"warnings\":[";auto warnings=hp_input_warnings(base.hp_request);for(size_t i=0;i<warnings.size();i++){if(i)o<<',';o<<quoted(warnings[i]);}o<<']';}
        if(base.has_mass){auto mass=append_mass(base,"{\"dummy\":0}");const auto at=mass.find(",\"mass_input\":");o<<mass.substr(at,mass.size()-at-1);}
    }
    o<<"},\"points\":[";for(size_t i=0;i<ar.points.size();++i){if(i)o<<',';const auto& p=ar.points[i];const bool ok=p.tp_result.has_value()||p.hp_result.has_value();o<<"{\"index\":"<<p.index<<",\"axis_value\":"<<p.axis_value<<",\"status\":"<<quoted(ok?"ok":"error");o<<",\"candidates\":[";for(size_t j=0;j<p.candidates.size();++j){if(j)o<<',';o<<quoted(p.candidates[j]);}o<<']';if(map){o<<",\"element_moles\":";atom_json(o,p.element_moles);}if(ok){std::string result=p.hp_result?json(*p.hp_result):json(*p.tp_result);if(!map)result=append_mass(base,result);o<<",\"result\":"<<result;if(map){o<<",\"gas_total_mol\":"<<p.gas_total_mol<<",\"gas_species\":[";for(size_t j=0;j<p.gas_species.size();j++){if(j)o<<',';const auto& g=p.gas_species[j];o<<"{\"name\":"<<quoted(g.name)<<",\"phase\":\"gas\",\"amount_mol\":"<<g.moles<<'}';}o<<"],\"phases\":[";for(size_t j=0;j<p.phases.size();j++){if(j)o<<',';const auto& f=p.phases[j];o<<"{\"name\":"<<quoted(f.name)<<",\"phase\":\"condensed\",\"amount_mol\":"<<f.amount_mol<<",\"presence\":"<<quoted(f.presence)<<'}';}o<<']';}}else o<<",\"error\":"<<quoted(p.error);o<<'}';}o<<"]}"; CommandOutput out{o.str(),ar.status=="complete"?0:3}; CommandSnapshot snapshot{}; snapshot.kind=map?"binary_phase_map":"series"; snapshot.status=ar.status; snapshot.thermodynamic_data=data; if(!map) snapshot.basis_kg=element_basis_kg(base.tp.element_moles); if(base.has_mass) snapshot.warnings=base.mass.warnings; if(base.hp) { auto warnings=hp_input_warnings(base.hp_request); snapshot.warnings.insert(snapshot.warnings.end(),warnings.begin(),warnings.end()); } AnalysisSnapshot analysis{}; analysis.request=base; if(map) analysis.map_request=m; else analysis.series_request=sr; analysis.result=std::move(ar); snapshot.result=std::move(analysis); out.snapshot=std::move(snapshot); return out;
}
CommandOutput execute_command(const std::vector<std::string>& args, const std::vector<Species>& data) {
    auto out = execute_command_impl(args, data);
    if (out.snapshot) out.snapshot->input_args = args;
    return out;
}
Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data) {
    auto parsed=parse_command(args,data); if(parsed.hp) throw std::runtime_error("HP input requires parse_command"); return parsed.tp;
}
} // namespace ethermo
