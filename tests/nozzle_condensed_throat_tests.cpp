#include "nozzle_condensed_throat.hpp"
#include "nozzle_condensed.hpp"
#include "command.hpp"
#include "mx_ps.hpp"
#include "pure_ps_local_test_hook.hpp"
#include <chrono>
#include <cmath>
#include <memory>
#include <iostream>
#include <stdexcept>

using namespace ethermo;
#ifndef ETHERMO_NOZZLE_CONDENSED_TESTING
#error Condensed nozzle hooks require the test-only library.
#endif
namespace ethermo::testing { void set_before_condensed_inverse(std::function<void()>); }
namespace {
struct ScopedInverseHook {
    explicit ScopedInverseHook(std::function<void()> f){testing::set_before_condensed_inverse(std::move(f));}
    ~ScopedInverseHook(){testing::set_before_condensed_inverse({});}
};
void check(bool value,const char* message) { if(!value)throw std::runtime_error(message); }
template<class F> void reject(F f) { try { f(); } catch(const std::runtime_error&) { return; } throw std::runtime_error("invalid request accepted"); }
}
int main() {
 try {
    Interval range{300,3000,{}}; range.coefficients[2]=2.5;
    ElementVector argon{},nitrogen{}; argon[*element_index("Ar")]=1; nitrogen[*element_index("N")]=2;
    Species gas{"Ar",argon,false,{range},false,0,"analytic"};
    Species liquid{"N2(L)",nitrogen,true,{range},false,0,"analytic"};
    liquid.intervals[0].coefficients[2]=4.0;
    std::vector<Species> data{gas,liquid};
    NozzleRequest request; request.chamber.temperature_K=2000; request.chamber.pressure_Pa=200000;
    request.chamber.element_moles=argon;
    for(size_t i=0;i<element_count;++i)request.chamber.element_moles[i]+=nitrogen[i];
    request.chamber.candidates={"Ar","N2(L)"};
    request.minimum_K=500;request.maximum_K=2200;request.basis_kg=*element_basis_kg(request.chamber.element_moles);
    const auto throat=solve_nozzle_condensed_throat(request,data);
    auto strict_trace=std::make_unique<ThroatTrace>();
    const auto strict=solve_nozzle_condensed_throat_strict(request,data,*strict_trace);
    check(strict_trace->count==52 && strict_trace->dropped==0,"strict pressure trace");
    check(std::abs(strict.state.exit.tp_result.pressure_Pa/throat.state.exit.tp_result.pressure_Pa-1)<1e-10,"strict throat result");
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls<=2)throw PSPhaseMismatch("MX P,S bracket changes active phases");});
        const auto result=solve_nozzle_condensed_throat_strict(request,data,*trace);
        check(trace->probes[0].status==ThroatProbeStatus::recoverable && trace->probes[1].status==ThroatProbeStatus::recoverable &&
              std::string(trace->probes[0].error.data())=="MX P,S bracket changes active phases" &&
              trace->probes[2].status==ThroatProbeStatus::ok && trace->count==52,
              "phase-mismatched edge probes must retain their reason");
        check(result.warnings[0].find("not physical boundaries")!=std::string::npos,"edge-probe warning missing");
    }
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls==4)throw PSPhaseMismatch("MX P,S bracket changes active phases");});
        bool rejected=false;
        try{(void)solve_nozzle_condensed_throat_strict(request,data,*trace);}catch(const std::runtime_error& e){rejected=std::string(e.what()).find("internal failed probe")!=std::string::npos;}
        check(rejected && trace->count==25 && trace->probes[3].status==ThroatProbeStatus::recoverable &&
              trace->probes[2].status==ThroatProbeStatus::ok && trace->probes[4].status==ThroatProbeStatus::ok,
              "internal phase mismatch must split scan");
    }
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls==2)throw std::runtime_error("unexpected balance failure");});
        bool rejected=false;
        try{(void)solve_nozzle_condensed_throat_strict(request,data,*trace);}catch(const std::runtime_error& e){rejected=std::string(e.what())=="unexpected balance failure";}
        check(rejected && trace->count==2 && trace->probes[1].status==ThroatProbeStatus::fatal,
              "unknown failure must remain fatal");
    }
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls==2)throw ThroatRecoverableError("untrusted recoverable error");});
        bool rejected=false;
        try{(void)solve_nozzle_condensed_throat_strict(request,data,*trace);}catch(const ThroatRecoverableError&){throw std::runtime_error("untrusted recoverable was not converted");}catch(const std::runtime_error& e){rejected=std::string(e.what())=="untrusted recoverable error";}
        check(rejected && trace->count==2 && trace->probes[1].status==ThroatProbeStatus::fatal,
              "unknown recoverable failure must remain fatal");
    }
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls==4)throw TPSingularError("forced full singular");});
        (void)solve_nozzle_condensed_throat_strict(request,data,*trace);
        check(trace->count==52 && trace->local_ps[3].entered && trace->local_ps[3].bracket_found &&
              trace->local_ps[3].inverse_completed && std::string(trace->local_ps[3].full_error.data())=="forced full singular",
              "strict fallback was not captured at the correct pressure");
        check(!trace->local_ps[2].entered && trace->probes[3].status==ThroatProbeStatus::ok,
              "strict fallback pressure index incorrect");
    }
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls==3)throw TPSingularError("forced full singular");});
        testing::ScopedPurePSLocalBeforeInverse before([]{throw std::invalid_argument("nested structural error");});
        bool retained=false;
        try{(void)solve_nozzle_condensed_throat_strict(request,data,*trace);}
        catch(const PurePSLocalFailure& e){try{std::rethrow_if_nested(e);}catch(const std::invalid_argument& cause){retained=std::string(cause.what())=="nested structural error";}}
        check(retained && trace->count==3 && trace->probes[2].status==ThroatProbeStatus::fatal &&
              trace->local_ps[2].inverse_started && !trace->local_ps[2].inverse_completed,
              "strict scan swallowed nested structural error");
    }
    {
        auto trace=std::make_unique<ThroatTrace>();unsigned calls=0;
        ScopedInverseHook hook([&]{if(++calls==2)throw TPSingularError("forced full singular");});
        testing::ScopedPurePSLocalProbe before([](double,Result*){throw CalculationCancelled(CalculationCancelled::Reason::cancelled);});
        bool stopped=false;try{(void)solve_nozzle_condensed_throat_strict(request,data,*trace);}catch(const CalculationCancelled&){stopped=true;}
        check(stopped && trace->interrupted && trace->count==2 && trace->probes[1].status==ThroatProbeStatus::cancelled &&
              trace->local_ps[1].probes[0].status==LocalProbeStatus::cancelled && trace->local_ps[1].probes[1].status==LocalProbeStatus::unstarted,
              "strict cancellation lost pressure or temperature probe");
    }
    // Cp_total=(2.5+4)R, gas moles=1. The isentropic relation is
    // T/T0=(P/P0)^(1/6.5); maximizing P sqrt(T0-T)/T gives T/T0=(2Cp/R-2)/(2Cp/R-1).
    const double ratio=11.0/12.0, expected_t=2000*ratio;
    const double expected_p=200000*std::pow(ratio,6.5);
    const double expected_w=std::sqrt(2*6.5*gas_constant*(2000-expected_t)/request.basis_kg);
    const auto& state=throat.state.exit.tp_result;
    check(std::abs(state.temperature_K/expected_t-1)<.002,"temperature");
    check(std::abs(state.pressure_Pa/expected_p-1)<.002,"pressure");
    check(std::abs(throat.state.velocity_m_s/expected_w-1)<.002,"velocity");
    check(std::abs(throat.sound_speed_m_s.value()/expected_w-1)<.002,"effective sound speed");
    check(std::abs(throat.state.exit.entropy_residual_J_per_K)<1e-5,"entropy residual");
    check(state.gas_only_condensed_volume_ignored && throat.state.chamber.gas_only_condensed_volume_ignored,"volume model");
    check(throat.warnings.at(0).find("two-phase")!=std::string::npos && throat.warnings.at(0).find("not validated")!=std::string::npos,"warning");
    for(size_t i=0;i<element_count;++i)check(std::abs(state.element_residuals_mol[i])<1e-8,"balance");
    auto invalid=request; invalid.basis_kg*=2;reject([&]{(void)solve_nozzle_condensed_throat(invalid,data);});
    invalid=request;invalid.chamber.candidates={"Ar"};reject([&]{(void)solve_nozzle_condensed_throat(invalid,data);});
    invalid=request;invalid.chamber.candidates={"N2(L)"};reject([&]{(void)solve_nozzle_condensed_throat(invalid,data);});
    CalculationBudget one,two;invalid=request;invalid.budget=&one;invalid.chamber.budget=&two;reject([&]{(void)solve_nozzle_condensed_throat(invalid,data);});
    one.cancel();invalid=request;invalid.budget=&one;bool cancelled=false;
    try {(void)solve_nozzle_condensed_throat(invalid,data);}catch(const CalculationCancelled&){cancelled=true;}
    check(cancelled,"cancellation");
    auto stopped_trace=std::make_unique<ThroatTrace>();cancelled=false;
    try {(void)solve_nozzle_condensed_throat_strict(invalid,data,*stopped_trace);}catch(const CalculationCancelled&){cancelled=true;}
    check(cancelled && stopped_trace->interrupted && stopped_trace->count==0,"strict pre-cancellation trace");
    auto broken=liquid;broken.intervals[0].maximum_K=1500;auto next=range;next.minimum_K=1500;next.coefficients[2]=4;next.coefficients[8]=10;broken.intervals.push_back(next);
    reject([&]{(void)solve_nozzle_condensed_throat(request,{gas,broken});});
    // Both nitrogen phases have the same Cp and enthalpy; the condensed
    // entropy offset sets a 0.4 bar saturation pressure at every temperature.
    // With equal Ar/N2 inventories N2(L) is active at 2 bar, but cannot be
    // active at 0.2 bar because the required N2 partial pressure exceeds P.
    auto nitrogen_gas=gas;nitrogen_gas.name="N2";nitrogen_gas.atoms=nitrogen;
    auto nitrogen_liquid=liquid;nitrogen_liquid.intervals[0].coefficients[2]=2.5;
    nitrogen_liquid.intervals[0].coefficients[8]=-std::log(.4);
    std::vector<Species> transitioning{gas,nitrogen_gas,nitrogen_liquid};
    auto transition=request;transition.chamber.candidates={"Ar","N2","N2(L)"};
    const auto initial=solve(transition.chamber,transitioning);
    auto low=transition.chamber;low.pressure_Pa=20000;low.temperature_K=800;
    const auto lower=solve(low,transitioning);
    const auto active_liquid=[](const Result& s){for(const auto& a:s.amounts)if(a.name=="N2(L)" && a.moles>1e-8)return true;return false;};
    check(active_liquid(initial) && !active_liquid(lower),"fixture does not cross a real phase transition");
    transition.exit_pressure_Pa=20000;
    bool phase_rejected=false;
    try {(void)solve_nozzle_pure_condensed(transition,transitioning);}
    catch(const std::runtime_error& e){phase_rejected=std::string(e.what()).find("active condensed phases differ")!=std::string::npos;}
    check(phase_rejected,"nozzle failed to reject disappearing liquid phase");
    const auto& nasa=nasa_species();NozzleRequest real;
    real.chamber.temperature_K=3500;real.chamber.pressure_Pa=100000;
    real.chamber.element_moles[*element_index("Ar")]=.1;
    real.chamber.element_moles[*element_index("Zr")]=1;
    real.chamber.element_moles[*element_index("O")]=2;
    real.chamber.candidates={"Ar","Zr","O","O2","ZrO2","ZrO2(L)"};
    real.minimum_K=3100;real.maximum_K=3600;real.basis_kg=*element_basis_kg(real.chamber.element_moles);
    CalculationBudget real_budget(CalculationBudget::Clock::now()+std::chrono::seconds(30));real.budget=&real_budget;
    const auto real_result=solve_nozzle_condensed_throat(real,nasa);
    check(real_result.state.exit.tp_result.temperature_K>3100 && real_result.state.exit.tp_result.temperature_K<3500,"NASA temperature");
    check(std::abs(real_result.sound_speed_m_s.value()/real_result.state.velocity_m_s-1)<.002,"NASA effective sound speed");
    bool active=false;for(const auto& amount:real_result.state.exit.tp_result.amounts)
        if(amount.name=="ZrO2(L)" && amount.moles>0)active=true;
    check(active,"NASA liquid ZrO2 missing");
    std::cout<<"Condensed throat tests passed\n";return 0;
 } catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
