#include "command.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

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
    return "Usage: ethermo --temperature K --pressure-pa PA "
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

Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data) {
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
} // namespace ethermo
