#include "nozzle_condensed_throat.hpp"
#include "command.hpp"
#include <chrono>
#include <iomanip>
#include <iostream>

int main() {
    using namespace ethermo;
    try {
        NozzleRequest request;
        request.chamber.temperature_K=3500; request.chamber.pressure_Pa=100000;
        request.chamber.element_moles[*element_index("Ar")]=.1;
        request.chamber.element_moles[*element_index("Zr")]=1;
        request.chamber.element_moles[*element_index("O")]=2;
        request.chamber.candidates={"Ar","Zr","O","O2","ZrO2","ZrO2(L)"};
        request.minimum_K=3100; request.maximum_K=3600;
        request.basis_kg=*element_basis_kg(request.chamber.element_moles);
        CalculationBudget budget(CalculationBudget::Clock::now()+std::chrono::seconds(30));
        request.budget=&budget;
        const auto result=solve_nozzle_condensed_throat(request,nasa_species());
        std::cout<<std::setprecision(17)<<"{\"basis_kg\":"<<request.basis_kg
            <<",\"chamber\":"<<json(result.state.chamber)
            <<",\"throat\":"<<json(result.state.exit.tp_result)
            <<",\"velocity_m_s\":"<<result.state.velocity_m_s
            <<",\"sound_speed_m_s\":"<<result.sound_speed_m_s.value()
            <<",\"mass_flux_kg_m2_s\":"<<result.state.mass_flux_kg_m2_s
            <<",\"warning_two_phase\":";
        bool warning=false;
        for(const auto& item:result.warnings)
            if(item.find("two-phase")!=std::string::npos && item.find("not validated")!=std::string::npos) warning=true;
        std::cout<<(warning?"true":"false")<<"}\n";
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
