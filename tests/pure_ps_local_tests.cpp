#include "pure_ps.hpp"
#include "pure_ps_local_test_hook.hpp"
#include "dos_parser.hpp"
#include "ion_ideal_equilibrium.hpp"
#include "nosol_data.hpp"
#include <chrono>
#include <cmath>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <type_traits>

using namespace ethermo;
namespace ethermo::testing {void set_pure_ps_local_before_ideal_hook(std::function<void(double)>);void set_pure_ps_local_before_fallback_hook(std::function<void(double)>);}
static_assert(std::is_base_of_v<std::runtime_error,TPSingularError>);
static_assert(!std::is_base_of_v<TPNumericalError,TPSingularError>);
namespace {
void require(bool v,const char* message){if(!v)throw std::runtime_error(message);}
struct ScopedAlternateHooks {
    ScopedAlternateHooks(std::function<void(double)> ideal,std::function<void(double)> fallback) {
        testing::set_pure_ps_local_before_ideal_hook(std::move(ideal));testing::set_pure_ps_local_before_fallback_hook(std::move(fallback));
    }
    ~ScopedAlternateHooks(){testing::set_pure_ps_local_before_ideal_hook({});testing::set_pure_ps_local_before_fallback_hook({});}
};
}
int main(){
 try {
    ElementVector atoms{};atoms[*element_index("Ar")]=1;
    PSRequest request{100000,100,300,400,atoms,{"Ar"},false};
    const auto& builtin=nasa_species();
    preflight_pure_ps(request,builtin);
    Request reference{352,100000,atoms,{"Ar"},false};
    const auto state=solve(reference,builtin);
    request.entropy_J_per_K=state.properties.entropy_J_per_K;
    const auto local=solve_pure_ps_local(request,builtin);
    require(std::abs(local.result.tp_result.temperature_K-352)<.01,"local P,S root");
    require(local.probes.size()==17 && local.local_temperature_K[0]<=352 && local.local_temperature_K[1]>=352,"local bracket metadata");
    require(local.probes.front().entropy_residual_J_per_K.has_value(),"successful probe residual missing");
    {
        bool fallback_called=false;
        ScopedAlternateHooks hooks([](double t){if(t==300)throw TPSingularError("primary singular");},[&](double){fallback_called=true;});
        LocalPSTrace trace;
        const auto result=solve_pure_ps_local(request,builtin,&trace);
        require(!result.probes[0].successful && result.probes[0].error=="primary singular" && result.probes[0].solver=="ideal_tp" &&
                trace.probes[0].status==LocalProbeStatus::error && trace.probes[0].solver==LocalProbeSolver::ideal &&
                !fallback_called,"neutral singular must not use alternate solver");
    }
    Request on_grid_reference{350,100000,atoms,{"Ar"},false};
    auto on_grid=solve(on_grid_reference,builtin);
    PSRequest grid_request=request;grid_request.entropy_J_per_K=on_grid.properties.entropy_J_per_K;
    const auto exact=solve_pure_ps_local(grid_request,builtin);
    require(std::abs(exact.result.tp_result.temperature_K-350)<.01,"sampled root must not create duplicate brackets");
    {
        testing::ScopedPurePSLocalProbe hook([](double t,Result* result){if(!result && t==300)throw TPSingularError("test singular");});
        const auto narrowed=solve_pure_ps_local(request,builtin);
        require(!narrowed.probes.front().successful && narrowed.probes.front().error=="test singular", "singular probe not reported");
        require(std::abs(narrowed.result.tp_result.temperature_K-352)<.01,"local root after singular probe");
    }
    {
        testing::ScopedPurePSLocalProbe hook([](double t,Result* result){if(!result && t==350)throw TPSingularError("test gap");});
        bool rejected=false;try{(void)solve_pure_ps_local(request,builtin);}catch(const PurePSLocalFailure& e){rejected=e.probes.size()==17 && !e.probes[8].successful && !e.probes[8].error.empty();}
        require(rejected,"local search crossed failed probe");
    }
    {
        testing::ScopedPurePSLocalProbe hook([](double t,Result* result){if(result && t==350)result->amounts.push_back({"test-phase",true,1});});
        bool rejected=false;try{(void)solve_pure_ps_local(request,builtin);}catch(const std::runtime_error&){rejected=true;}
        require(rejected,"local search crossed a phase change");
    }
    {
        const double target=request.entropy_J_per_K;
        testing::ScopedPurePSLocalProbe hook([target](double t,Result* result){if(result)result->properties.entropy_J_per_K=target+((t>=325 && t<337.5) || t>=350 ? 1 : -1);});
        bool rejected=false;try{(void)solve_pure_ps_local(request,builtin);}catch(const PurePSLocalFailure& e){rejected=std::string(e.what()).find("multiple")!=std::string::npos && e.probes.size()==17 && e.requested_temperature_K[0]==300;}
        require(rejected,"local search accepted multiple brackets");
    }
    {
        testing::ScopedPurePSLocalProbe hook([](double t,Result* result){if(!result && t==300)throw std::runtime_error("structural failure");});
        bool propagated=false;try{(void)solve_pure_ps_local(request,builtin);}catch(const std::runtime_error& e){propagated=std::string(e.what())=="structural failure";}
        require(propagated,"local search swallowed non-singular error");
    }
    {
        testing::ScopedPurePSLocalBeforeInverse hook([]{throw std::invalid_argument("final structural error");});
        bool retained=false;
        try{(void)solve_pure_ps_local(request,builtin);}catch(const PurePSLocalFailure& e){
            try{std::rethrow_if_nested(e);}catch(const std::invalid_argument& nested){retained=e.probes.size()==17 && std::string(nested.what())=="final structural error";}
        }
        require(retained,"final inverse error or scan trace not retained");
    }
    {
        testing::ScopedPurePSLocalBeforeInverse hook([]{throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
        bool propagated=false;try{(void)solve_pure_ps_local(request,builtin);}catch(const CalculationCancelled& e){propagated=e.reason()==CalculationCancelled::Reason::cancelled;}
        require(propagated,"local inverse cancellation was not propagated");
    }
    auto gas=find_species(builtin,"Ar");
    auto excessive=gas;excessive.intervals.resize(129,gas.intervals.front());
    bool limit_rejected=false;try{preflight_pure_ps(request,{excessive});}catch(const std::runtime_error& e){limit_rejected=std::string(e.what()).find("interval limit")!=std::string::npos;}
    require(limit_rejected,"preflight ignored interval limit");
    auto first=gas.intervals.front(),second=first;
    first.minimum_K=300;first.maximum_K=340;
    second.minimum_K=360;second.maximum_K=400;
    gas.intervals={first,second};
    bool rejected=false;
    try {preflight_pure_ps(request,{gas});}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"preflight accepted gap outside potential local bracket");
    second.minimum_K=330;gas.intervals={first,second};rejected=false;
    try {preflight_pure_ps(request,{gas});}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"preflight accepted overlapping intervals");
    CalculationBudget budget(CalculationBudget::Clock::now()-std::chrono::seconds(1));
    request.budget=&budget;bool cancelled=false;
    try {preflight_pure_ps(request,builtin);}catch(const CalculationCancelled&){cancelled=true;}
    require(cancelled,"preflight ignored cancelled budget");
    auto job=parse_dos("<Ion>P=1,T=1300,[K]=1,[Na]=1;");
    std::vector<std::string> candidates{"K","Na","K2","Na2","KNa","K+","Na+","K-","Na-","K2+","e-","K(L)","Na(L)"};
    IdealTPRequest ion_tp;ion_tp.temperature_K=1300;ion_tp.pressure_Pa=1000000;ion_tp.element_moles=job.elements;
    for(const auto& name:candidates){const auto& species=find_species(builtin,name);if(species.condensed)ion_tp.condensed_groups.push_back({name});else ion_tp.gas_species.push_back(name);}
    auto ion_reference=solve_ion_ideal_tp(ion_tp,builtin).result;
    PSRequest ion{1000000,ion_reference.properties.entropy_J_per_K,1298.9,1300.1,job.elements,candidates,true};
    const auto ion_local=solve_pure_ps_local(ion,builtin);
    {
        LocalPSTrace trace;
        const auto traced=solve_pure_ps_local(ion,builtin,&trace);
        require(trace.entered && trace.bracket_found && trace.inverse_started && trace.inverse_completed,"local trace completion");
        require(trace.probes[0].status==LocalProbeStatus::ok && trace.probes[0].has_residual && trace.probes[0].solver==LocalProbeSolver::ideal,"local trace successful probe");
        require(trace.bracket_K==traced.local_temperature_K,"local trace bracket");
    }
    {
        LocalPSTrace trace;
        testing::ScopedPurePSLocalProbe hook([](double,Result*){throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
        bool stopped=false;try{(void)solve_pure_ps_local(ion,builtin,&trace);}catch(const CalculationCancelled&){stopped=true;}
        require(stopped && trace.entered && trace.probes[0].status==LocalProbeStatus::cancelled && trace.probes[1].status==LocalProbeStatus::unstarted,"local trace cancellation");
    }
    {
        LocalPSTrace trace;
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPSingularError("primary singular");},[](double){throw TPNumericalError("alternate numerical error with a deliberately long string that must be truncated");});
        const auto result=solve_pure_ps_local(ion,builtin,&trace);
        require(trace.probes[0].status==LocalProbeStatus::error && trace.probes[0].solver==LocalProbeSolver::ideal && trace.truncated_strings>=1 &&
                result.probes[0].solver=="ideal_tp" && result.probes[0].primary_error=="primary singular" &&
                result.probes[0].error.find("alternate numerical error")==0,"local trace numerical failures");
    }
    {
        LocalPSTrace trace;
        testing::ScopedPurePSLocalProbe hook([](double,Result*){throw std::invalid_argument("bad state");});
        bool rejected=false;try{(void)solve_pure_ps_local(ion,builtin,&trace);}catch(const std::invalid_argument&){rejected=true;}
        require(rejected && trace.probes[0].status==LocalProbeStatus::error,"local structural error must propagate");
    }
    {
        bool fallback_called=false;
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPNumericalError("primary numerical");},[&](double){fallback_called=true;});
        bool propagated=false;try{(void)solve_pure_ps_local(ion,builtin);}catch(const TPNumericalError& e){propagated=std::string(e.what())=="primary numerical";}
        require(propagated && !fallback_called,"non-singular primary failure must not trigger alternate solver");
    }
    {
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPSingularError("primary singular");},{});
        LocalPSTrace trace;
        const auto result=solve_pure_ps_local(ion,builtin,&trace);
        require(result.probes[0].successful && result.probes[0].solver=="ordinary_tp" && trace.probes[0].solver==LocalProbeSolver::ordinary && result.probes[0].primary_error=="primary singular","ion alternate success provenance");
    }
    {
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPSingularError("primary singular");},[](double){throw TPNumericalError("alternate numerical");});
        const auto result=solve_pure_ps_local(ion,builtin);
        require(!result.probes[0].successful && result.probes[0].solver=="ideal_tp" && result.probes[0].primary_error=="primary singular" && result.probes[0].error=="alternate numerical","ion both failure reasons");
    }
    {
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPSingularError("primary singular");},[](double){throw std::invalid_argument("alternate structural");});
        bool propagated=false;try{(void)solve_pure_ps_local(ion,builtin);}catch(const std::invalid_argument& e){propagated=std::string(e.what())=="alternate structural";}
        require(propagated,"ion alternate structural error swallowed");
    }
    {
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPSingularError("primary singular");},[](double){throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
        bool propagated=false;try{(void)solve_pure_ps_local(ion,builtin);}catch(const CalculationCancelled& e){propagated=e.reason()==CalculationCancelled::Reason::cancelled;}
        require(propagated,"ion alternate cancellation swallowed");
    }
    {
        LocalPSTrace trace;
        ScopedAlternateHooks hooks([&](double t){if(t==ion.minimum_K)throw TPSingularError("primary singular");},[](double){throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
        bool stopped=false;try{(void)solve_pure_ps_local(ion,builtin,&trace);}catch(const CalculationCancelled&){stopped=true;}
        require(stopped && trace.probes[0].status==LocalProbeStatus::cancelled && trace.probes[0].solver==LocalProbeSolver::ideal &&
                std::string(trace.probes[0].primary_error.data())=="primary singular","cancelled fallback was falsely marked as started");
    }
    {
        ScopedAlternateHooks cleanup({},{});
        testing::ScopedPurePSLocalBeforeInverse hook([]{
            testing::set_pure_ps_local_before_ideal_hook([](double){throw TPSingularError("final primary singular");});
            testing::set_pure_ps_local_before_fallback_hook([](double){throw TPNumericalError("final alternate numerical");});
        });
        bool retained=false;
        try{(void)solve_pure_ps_local(ion,builtin);}catch(const PurePSLocalFailure& outer){
            try{std::rethrow_if_nested(outer);}catch(const PurePSAlternateFailure& both){
                try{std::rethrow_if_nested(both);}catch(const TPNumericalError& cause){
                    retained=outer.probes.size()==17 && both.primary_error=="final primary singular" && both.alternate_error=="final alternate numerical" && std::string(cause.what())=="final alternate numerical";
                }
            }
        }
        require(retained,"final inverse must preserve both errors and nested type");
    }
    {
        ScopedAlternateHooks cleanup({},{});
        testing::ScopedPurePSLocalBeforeInverse hook([]{
            testing::set_pure_ps_local_before_ideal_hook([](double){throw TPSingularError("final primary singular");});
            testing::set_pure_ps_local_before_fallback_hook([](double){throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
        });
        bool propagated=false;try{(void)solve_pure_ps_local(ion,builtin);}catch(const CalculationCancelled& e){propagated=e.reason()==CalculationCancelled::Reason::cancelled;}
        require(propagated,"final alternate cancellation must propagate");
    }
    require(std::abs(ion_local.result.tp_result.temperature_K-1300)<.1,"ion local temperature");
    double charge=0,gas_moles=0;bool liquid=false;
    ElementVector balance{};
    for(const auto& a:ion_local.result.tp_result.amounts){
        const auto& s=find_species(builtin,a.name);charge+=a.moles*a.charge;
        if(!a.condensed)gas_moles+=a.moles;
        if((a.name=="K(L)" || a.name=="Na(L)") && a.moles>0)liquid=true;
        for(size_t e=0;e<element_count;++e)balance[e]+=a.moles*s.atoms[e];
    }
    require(liquid && gas_moles>0 && std::abs(charge)<1e-8 && ion_local.result.tp_result.max_kkt_residual<=1e-8,"ion local phase/charge/KKT");
    for(size_t e=0;e<element_count;++e)if(job.elements[e]>0)require(std::abs(balance[e]/job.elements[e]-1)<1e-8,"ion local balance");
    const auto volume=gas_moles*gas_constant*ion_local.result.tp_result.temperature_K/ion_local.result.tp_result.pressure_Pa;
    require(std::abs(volume/ion_local.result.tp_result.properties.ideal_gas_volume_m3-1)<1e-8,"ion local EOS");
    auto example=parse_dos("<Ion>P=.03,S=9.37994247124788,(100%H23.874N14.925O24.48Cl1.277Al7.412C10.821);");
    auto transformed=make_nosol_data(example.elements,1000,builtin,NoSolCarbonOptions{true,4000});
    auto expanded=automatic_ion_candidates(example.elements,1000,4000,transformed.species);
    require(expanded.size()>=141,"EXAMPLE7 candidates missing");
    PSRequest ex{30000,9379.94247124788,1000,4000,example.elements,expanded,true};
    CalculationBudget ex_budget(CalculationBudget::Clock::now()+std::chrono::seconds(30));ex.budget=&ex_budget;
    auto answer=solve_pure_ps_local(ex,transformed.species);
    require(answer.result.tp_result.amounts.size()==expanded.size(),"EXAMPLE7 lost candidate species");
    require(std::abs(answer.result.tp_result.temperature_K-2233.53197)<.1,"EXAMPLE7 local temperature");
    require(answer.probes.size()==17 && std::any_of(answer.probes.begin(),answer.probes.end(),[](const PurePSLocalProbe& p){return p.solver=="ordinary_tp"&&!p.primary_error.empty();}),"EXAMPLE7 fallback provenance");
    double ex_charge=0,ex_gas=0;bool ex_liquid=false;ElementVector ex_balance{};
    for(const auto& a:answer.result.tp_result.amounts){const auto& species=find_species(transformed.species,a.name);ex_charge+=a.moles*a.charge;if(!a.condensed)ex_gas+=a.moles;if(a.name=="Al2O3(L)"&&a.moles>0)ex_liquid=true;for(size_t i=0;i<element_count;++i)ex_balance[i]+=a.moles*species.atoms[i];}
    require(ex_liquid && ex_gas>0 && std::abs(ex_charge)<1e-8 && answer.result.tp_result.max_kkt_residual<1e-8,"EXAMPLE7 liquid/charge/KKT");
    for(size_t i=0;i<element_count;++i)if(example.elements[i]>0)require(std::abs(ex_balance[i]/example.elements[i]-1)<1e-8,"EXAMPLE7 balance");
    require(std::abs(ex_gas*gas_constant*answer.result.tp_result.temperature_K/(30000*answer.result.tp_result.properties.ideal_gas_volume_m3)-1)<1e-8,"EXAMPLE7 EOS");
    std::cout<<"Pure P,S complete-range preflight passed\n";return 0;
 } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
