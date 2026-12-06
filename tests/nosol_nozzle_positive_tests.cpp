#include "dos_report.hpp"
#include <iostream>
#include <stdexcept>
#include <vector>

int main() {
    try {
        using namespace ethermo;
        // Test-only catalog: move the liquid fit's lower boundary above the
        // working range while retaining the original NASA coefficients.
        // No production source records are altered.
        std::vector<Species> catalog;
        for (const char* name : {"K", "Na", "K2", "Na2", "KNa", "K(cr)", "Na(cr)", "K(L)", "Na(L)"}) {
            auto s = find_species(nasa_species(), name);
            if (s.name == "K(L)" || s.name == "Na(L)") s.intervals.at(0).minimum_K = 1100.;
            catalog.push_back(std::move(s));
        }
        auto job = parse_dos("<Noion<NoSol>P=.1,T=1010,PA=.099,[K]=1,[Na]=1;");
        DosOptions options; options.t_min=1008.9; options.t_max=1010.1;
        const auto result = execute_dos(job,options,catalog);
        if (result.status != "complete" || !result.no_sol || result.no_sol->extrapolations.size() != 2)
            throw std::runtime_error("NoSol nozzle did not complete with both continuations");
        for (const char* name : {"K(L)", "Na(L)"})
            if (find_species(catalog,name).intervals.at(0).minimum_K != 1100.)
                throw std::runtime_error("source catalog modified");
        if (find_species(nasa_species(), "K(L)").intervals.at(0).minimum_K != 336.86 ||
            find_species(nasa_species(), "Na(L)").intervals.at(0).minimum_K != 371.01)
            throw std::runtime_error("built-in catalog modified");
        std::cout << dos_json(result) << '\n';
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
