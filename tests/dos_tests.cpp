#include "dos_parser.hpp"
#include "dos_report.hpp"
#include "mx_tv.hpp"
#include "json_test.hpp"
#include "test_sandbox.hpp"
#include "dos_cancel_test_hook.hpp"
#include "empirical_mx_inverse_test_hook.hpp"
#include "pure_ps_local_test_hook.hpp"
#ifndef ETHERMO_NOZZLE_CONDENSED_TESTING
#error Condensed nozzle hooks require the test-only library.
#endif
namespace ethermo::testing { void set_before_condensed_inverse(std::function<void()>); void set_after_condensed_local(std::function<void()>); }
struct ScopedCondensedInverseHook {
    explicit ScopedCondensedInverseHook(std::function<void()> f){ethermo::testing::set_before_condensed_inverse(std::move(f));}
    ~ScopedCondensedInverseHook(){ethermo::testing::set_before_condensed_inverse({});}
};
struct ScopedCondensedPostHook {
    explicit ScopedCondensedPostHook(std::function<void()> f){ethermo::testing::set_after_condensed_local(std::move(f));}
    ~ScopedCondensedPostHook(){ethermo::testing::set_after_condensed_local({});}
};

#include <chrono>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <locale>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <filesystem>
#include <fstream>

using namespace ethermo;

namespace {
void check(bool value, const std::string& message) {
    if (!value) throw std::runtime_error(message);
}
void near(double value, double expected, double tolerance, const std::string& message) {
    if (!std::isfinite(value) || std::abs(value - expected) > tolerance)
        throw std::runtime_error(message + ": expected " + std::to_string(expected) + ", got " + std::to_string(value));
}
void check_nozzle_area_retry() {
    struct Case { const char* text; std::size_t count; std::vector<double> areas; };
    // A zero in the expected list denotes the requested critical section.
    const Case jobs[]={
        {"<Noion<PrFull>P=.2,.3,T=2000,FOTH=KP,2,[Ar]=1;",2,{0,2}},
        {"<Noion<PrFull>P=.2,.3,T=2000,DOTH=KP,1.5,[Ar]=1;",2,{0,2.25}},
        {"<Noion<PrFull>P=.2,T=2000,FOTH=2,FOTH=3,[Ar]=1;",1,{2,3}},
        {"<Noion<PrFull>P=.2,T=2000,DOTH=1.5,DOTH=2,[Ar]=1;",1,{2.25,4}},
        {"<Noion<PrFull<PrM>P=.2,T=2000,(N0%N2),(N9%O2),N0=20,50,N9=80,50,DOTH=2;",2,{4}},
        {"<Noion<PrFull<PrM>P=.2,T=2000,(N0%N2),(N9%O2),N0=20,N9=80,N0=50,N9=50,DOTH=2;",2,{4}}
    };
    const auto warned=[](const DosPoint& p){
        return std::any_of(p.warnings.begin(),p.warnings.end(),[](const std::string& w){
            return w.find("FOTH/DOTH")!=w.npos && w.find("300 К")!=w.npos;
        });
    };
    for(const auto& item:jobs) {
        const auto result=execute_dos(parse_dos(item.text),{},nasa_species());
        check(result.points.size()==item.count,"area retry changed the number of chambers");
        for(const auto& p:result.points) {
            check(p.has_full_result() && warned(p) && p.nozzle_sections.size()==item.areas.size(),
                  std::string("area retry failed for ")+item.text+" "+p.error);
            for(std::size_t i=0;i<item.areas.size();++i) {
                const auto& section=p.nozzle_sections[i];
                near(section.state.chamber.temperature_K,2000,1e-8,"area retry changed the chamber");
                if(!item.areas[i]) {
                    check(section.sound_speed_m_s && !section.area_result,"lost KP during area retry");
                    continue;
                }
                check(section.area_result && section.state.exit.tp_result.temperature_K<1000,
                      "area retry lost the cold exit state");
                near(section.area_result->requested_area_ratio,item.areas[i],1e-12,"wrong repeated area or diameter");
                near(section.area_result->relative_residual,0,2e-5,"area retry residual");
            }
        }
    }
    const auto argon=parse_dos(jobs[2].text);
    DosOptions explicit_range;explicit_range.temperature_bounds_explicit=true;
    const auto blocked=execute_dos(argon,explicit_range,nasa_species());
    check(blocked.status=="failed" && blocked.points[0].nozzle_sections.empty() && !warned(blocked.points[0]),
          "explicit 1000 K bound was widened");
    explicit_range.t_min=300;
    const auto direct=execute_dos(argon,explicit_range,nasa_species());
    check(direct.status=="complete" && !warned(direct.points[0]),"unnecessary area retry");

    // The verified throat is above 1000 K. Keep it even when the
    // other outlets are below the explicit floor.
    const Case cold_throats[]={
        {"<Noion>P=.2,T=1200,FOTH=KP,2,4,(100%N2);",1,{0,2,4}},
        {"<Noion>P=.2,T=1200,DOTH=1,1.3,2,(100%N2);",1,{1,1.69,4}}
    };
    for(const auto& item:cold_throats) {
        const auto job=parse_dos(item.text);
        explicit_range.t_min=1000;
        const auto limited=execute_dos(job,explicit_range,nasa_species());
        check(limited.status=="partial" && limited.points.size()==1 && !warned(limited.points[0]) &&
              limited.points[0].nozzle_sections.size()==1 &&
              limited.points[0].nozzle_sections[0].state.exit.tp_result.temperature_K>1000 &&
              limited.points[0].nozzle_section_indices==std::vector<std::optional<size_t>>{0,std::nullopt,std::nullopt},
              "explicit bound widened or verified throat lost");
        explicit_range.t_min=300;
        const auto reference=execute_dos(job,explicit_range,nasa_species());
        const auto recovered=execute_dos(job,{},nasa_species());
        check(reference.status=="complete" && reference.points.size()==1 && !warned(reference.points[0]) &&
              reference.points[0].nozzle_sections.size()==item.areas.size(),"explicit 300 K throat reference failed");
        check(recovered.status=="complete" && recovered.points.size()==1 && warned(recovered.points[0]) &&
              recovered.points[0].nozzle_sections.size()==item.areas.size(),"cold throat retry lost sections");
        const auto& sections=recovered.points[0].nozzle_sections;
        check(sections[0].sound_speed_m_s && sections[0].state.exit.tp_result.temperature_K>1000 &&
              sections.back().state.exit.tp_result.temperature_K<1000,"cold throat regression no longer straddles 1000 K");
        for(std::size_t i=0;i<sections.size();++i) {
            const auto& section=sections[i];
            near(section.state.exit.tp_result.temperature_K,
                 reference.points[0].nozzle_sections[i].state.exit.tp_result.temperature_K,.01,"cold throat retry changed exit");
            check(bool(section.area_result)==(item.areas[i]!=0),"cold throat retry confused KP with ratio one");
            if(section.area_result)
                near(section.area_result->requested_area_ratio,item.areas[i],1e-12,"cold throat retry reordered areas");
        }
    }
    const auto low=parse_dos("<Noion>P=.2,T=950,1000,FOTH=KP,2,(100%N2);");
    const auto below=execute_dos(low,{},nasa_species());
    check(below.status=="complete" && below.points.size()==2,"cold chamber temperature floor");
    for(const auto& p:below.points)
        check(warned(p) && p.nozzle_sections.size()==2 &&
              p.nozzle_sections[1].state.exit.tp_result.temperature_K<1000,"missing cold outlet");
    explicit_range.t_min=1000;
    const auto bounded=execute_dos(low,explicit_range,nasa_species());
    check(bounded.status=="failed" && bounded.points.size()==2 &&
          !warned(bounded.points[0]) && !warned(bounded.points[1]),"cold chamber widened manual interval");
    const auto series=execute_dos(parse_dos("<Noion>P=.2,T=2000,1100,2000,FOTH=KP,2,(100%N2);"),{},nasa_species());
    check(series.status=="complete" && series.points.size()==3,"cold throat retry interrupted the chamber series");
    for(std::size_t i=0;i<series.points.size();++i) {
        const auto& p=series.points[i];
        check(p.nozzle_sections.size()==2 && warned(p)==(i==1),"throat retry leaked between chambers");
        near(p.nozzle_sections[0].state.chamber.temperature_K,i==1?1100:2000,1e-8,"throat retry changed chamber order");
    }

    // PA retains completed sections, reuses KP, and honors an explicit
    // temperature floor even when it equals the default.
    const auto pa_warning=[](const DosPoint& p) {
        return std::count_if(p.warnings.begin(),p.warnings.end(),[](const auto& w) {
            return w.find("PA:")!=w.npos && w.find("300 К")!=w.npos;
        });
    };
    // The HP inversion can fail before the pressure solver sees a
    // chamber. Retry only a lower-bound miss under the original budget.
    for(const std::string input:{"<Noion>P=.1,I=600,PA=.05,(80%N2),(20%O2);",
                                "<Noion<NoSol>P=.2,.3,I=850,900,PA=.1,(50%Ar[850]),(50%He);"}) {
        const auto job=parse_dos(input);
        auto reference_range=explicit_range;
        reference_range.t_min=300;
        const auto actual=execute_dos(job,{},nasa_species());
        const auto reference=execute_dos(job,reference_range,nasa_species());
        const auto bounded=execute_dos(job,explicit_range,nasa_species());
        check(actual.status=="complete" && reference.status=="complete" && bounded.status=="failed" &&
              actual.points.size()==reference.points.size() && actual.points.size()==bounded.points.size(),
              "cold chamber HP search lost the requested grid");
        for(size_t i=0;i<actual.points.size();++i) {
            const auto& point=actual.points[i];
            check(pa_warning(point)==1 && !pa_warning(bounded.points[i]) && point.nozzle_sections.size()==1,
                  "PA retry missing, repeated or active for explicit bounds");
            const auto& flow=point.nozzle_sections[0].state;
            check(flow.chamber.temperature_K<1000 && flow.exit.tp_result.temperature_K>300,
                  "wrong chamber temperature after cold HP search");
            near(flow.exit.tp_result.temperature_K,reference.points[i].nozzle_sections.at(0).state.exit.tp_result.temperature_K,
                 .0001,"HP retry changed the exit temperature");
        }
    }
    const auto cold_exit=parse_dos("<Noion>P=.2,I=420,FOTH=KP,4,(100%N2);");
    const auto floor=execute_dos(cold_exit,{},nasa_species());
    const auto& warnings=floor.points.at(0).warnings;
    check(floor.status=="partial" && floor.points[0].nozzle_sections.size()==1 &&
          floor.points[0].nozzle_sections[0].state.exit.tp_result.temperature_K>300 &&
          std::count_if(warnings.begin(),warnings.end(),[](const auto& w){return w.find("200–4000 К")!=w.npos;})==1 &&
          std::count_if(warnings.begin(),warnings.end(),[](const auto& w){return w.find("300 К")!=w.npos;})==1,
          "cold HP chamber must preserve the manual 200 K suggestion without repeating the 300 K search");
    auto manual_floor=explicit_range;
    manual_floor.t_min=200;
    const auto colder=execute_dos(cold_exit,manual_floor,nasa_species());
    check(colder.status=="complete" && colder.points.at(0).nozzle_sections.size()==2,"manual HP exit reference");
    near(colder.points[0].nozzle_sections.back().state.exit.tp_result.temperature_K,258.488,.01,"manual HP exit temperature");
    const auto hot=execute_dos(parse_dos("<Noion>P=.1,I=1000000,PA=.05,(100%N2);"),{},nasa_species());
    check(hot.status=="failed" && !pa_warning(hot.points.at(0)),"hot HP miss retried below the chamber floor");
    const auto critical=parse_dos("<Noion>P=.2,T=1200,PA=KP,(100%N2);");
    const auto recovered=execute_dos(critical,{},nasa_species());
    check(recovered.status=="complete" && recovered.points[0].nozzle_sections.size()==1 &&
          pa_warning(recovered.points[0])==1,"PA=KP did not retry the cold throat");
    near(recovered.points[0].nozzle_sections[0].state.exit.tp_result.temperature_K,1028.23,.02,
         "wrong PA=KP throat temperature");
    const auto no_retry=execute_dos(critical,explicit_range,nasa_species());
    check(no_retry.status=="complete" && no_retry.points[0].nozzle_sections.size()==1 &&
          !pa_warning(no_retry.points[0]),"PA=KP missed a peak within explicit bounds");
    near(no_retry.points[0].nozzle_sections[0].state.exit.tp_result.temperature_K,1028.18,.01,"manual nitrogen throat");
    const auto colder_peak=execute_dos(parse_dos("<Noion>P=.2,T=1100,PA=KP,(100%N2);"),explicit_range,nasa_species());
    check(colder_peak.status=="failed" && colder_peak.points[0].nozzle_sections.empty() &&
          !pa_warning(colder_peak.points[0]),"PA=KP widened explicit temperature bounds");
    // The peak or the exit can be inside the requested temperature
    // interval even if the previous log-pressure sample is too cold.
    // For monatomic He, T*/T0=3/4, A/A*=(M^2+3)^2/(16 M).
    struct Edge {const char* input;double lower_K;double exit_K;};
    for(const auto& item:std::vector<Edge>{
        {"P=.2,I=1500,DOTH=1.1",300,316.02511129},
        {"P=.25,T=700,FOTH=1.5",300,305.579915},
        {"P=.5,T=900,FOTH=2",300,308.017157},
        {"P=.3,T=420,PA=KP",300,315},
        {"P=.3,T=405,PA=KP",300,303.75},
        {"P=.4,T=1400,PA=KP",1000,1050},
        {"P=.4,T=1340,PA=KP",1000,1005},
        {"P=.17,T=1900,DOTH=1.1",1000,1022.924167},
        {"P=.6,T=3000,FOTH=2",1000,1026.723858}}) {
        const auto job=parse_dos(std::string("<Noion>")+item.input+",[He]=1;");
        DosOptions bounds;bounds.temperature_bounds_explicit=true;bounds.t_min=item.lower_K;bounds.t_max=4500;
        for(const auto& options:{bounds,DosOptions{}}){
            const auto solved=execute_dos(job,options,nasa_species());
            const auto& p=solved.points.at(0);
            check(p.has_full_result() && p.nozzle_sections.size()==1,std::string(item.input)+" "+p.error);
            if(options.temperature_bounds_explicit)
                check(!warned(p) && !pa_warning(p),"unexpected retry with explicit temperature range");
            const auto& nozzle=p.nozzle_sections[0].state;
            const auto& exit=nozzle.exit.tp_result;
            near(exit.temperature_K,item.exit_K,.008,"helium outlet T near cold probes");
            near(exit.pressure_Pa/nozzle.chamber.pressure_Pa,
                 std::pow(item.exit_K/nozzle.chamber.temperature_K,2.5),2e-5,"helium outlet pressure ratio");
        }
    }
    for(const std::string input:{"P=.3,T=399,PA=KP","P=.5,T=870,FOTH=2","P=.2,T=550,DOTH=1.1"}){
        const auto outside=execute_dos(parse_dos("<Noion>"+input+",[He]=1;"),{},nasa_species());
        check(outside.status=="failed" && outside.points.at(0).nozzle_sections.empty(),"accepted an exit below 300 K");
    }
    const auto multi=parse_dos("<Noion>P=.2,T=1200,PA=.15,.08,KP,KP,(100%N2);");
    const auto kept=execute_dos(multi,explicit_range,nasa_species());
    check(kept.status=="partial" && kept.points[0].nozzle_sections.size()==1 &&
          !pa_warning(kept.points[0]),"explicit PA did not preserve the first outlet");
    const auto retried=execute_dos(multi,{},nasa_species());
    const auto& outlets=retried.points[0].nozzle_sections;
    check(retried.status=="complete" && outlets.size()==4 && pa_warning(retried.points[0])==1 &&
          outlets[2].sound_speed_m_s && outlets[3].sound_speed_m_s,"PA retry lost or duplicated outlets");
    near(outlets[0].state.exit.tp_result.temperature_K,kept.points[0].nozzle_sections[0].state.exit.tp_result.temperature_K,
         1e-8,"PA retry changed an earlier outlet");
    near(outlets[1].state.exit.tp_result.temperature_K,953.14,.02,"numeric PA did not retry below 1000 K");
    near(outlets[2].state.exit.tp_result.temperature_K,outlets[3].state.exit.tp_result.temperature_K,
         1e-8,"repeated KP changed the throat");
    const auto cold_pa=execute_dos(parse_dos("<Noion>P=.2,T=950,2000,PA=.1,(100%N2);"),{},nasa_species());
    check(cold_pa.status=="complete" && pa_warning(cold_pa.points[0])==1 &&
          !pa_warning(cold_pa.points[1]),"PA retry leaked into the next chamber");

    const auto suggested=[](const DosPoint& p) {
        return std::any_of(p.warnings.begin(),p.warnings.end(),[](const auto& w) {
            return w.find("200–4000 К")!=w.npos;
        });
    };
    const auto cold_area=parse_dos("<Noion>P=.2,T=700,FOTH=KP,4,(100%N2);");
    const auto hint=execute_dos(cold_area,{},nasa_species());
    check(hint.status=="partial" && suggested(hint.points[0]) && hint.points[0].nozzle_sections.size()==1 &&
          hint.points[0].nozzle_sections[0].state.exit.tp_result.temperature_K>300,
          "a 200 K suggestion must not publish the colder solution");
    explicit_range.t_min=300;
    const auto limited_area=execute_dos(cold_area,explicit_range,nasa_species());
    check(limited_area.status=="partial" && limited_area.points[0].nozzle_sections.size()==1 &&
          !suggested(limited_area.points[0]),"expanded an explicit area interval");
    explicit_range.t_min=200;
    const auto at200=execute_dos(cold_area,explicit_range,nasa_species());
    check(at200.status=="complete" && at200.points[0].nozzle_sections.size()==2 &&
          at200.points[0].nozzle_sections[1].state.exit.tp_result.temperature_K<300,"unverified 200 K suggestion");
}
void check_condensed_uv(const DosResult& result, double expected_temperature, double expected_volume) {
    check(result.status=="complete" && result.points[0].uv_result, "condensed UV did not complete");
    const auto& uv=*result.points[0].uv_result;
    const auto& state=uv.tv_result;
    near(state.temperature_K,expected_temperature,.05,"condensed UV temperature");
    double gas=0,condensed=0;
    for(const auto& amount:state.amounts) (amount.condensed?condensed:gas)+=amount.moles;
    check(gas>0 && condensed>0,"UV expected positive gas and condensate");
    near(gas*gas_constant*state.temperature_K/state.pressure_Pa,expected_volume,1e-8*expected_volume,"UV gas equation of state");
    for(size_t i=0;i<element_count;++i)
        check(std::abs(state.element_residuals_mol[i])<=1e-8*std::max(1.0,state.input_element_moles[i]),"UV element balance");
    check(std::abs(uv.internal_energy_residual_J)<=1e-8*uv.energy_scale_J,"UV energy balance");
    check(state.gas_only_condensed_volume_ignored,"UV volume approximation marker");
    check(std::any_of(uv.warnings.begin(),uv.warnings.end(),[](const std::string& warning){return warning.find("volume is neglected")!=std::string::npos;}),"UV volume approximation warning");
    check(dos_json(result).find("gas_only_condensed_volume_ignored")!=std::string::npos,"UV volume model in JSON");
}
void rejected(const std::string& input, const std::string& message) {
    try { (void)parse_dos(input); }
    catch (const std::exception& e) {
        const std::string diagnostic = e.what();
        check(diagnostic.find("line ") != std::string::npos && diagnostic.find("column ") != std::string::npos,
              message + ": no position in " + diagnostic);
        return;
    }
    throw std::runtime_error(message + ": accepted");
}
void check_special_job_notes() {
    for(const std::string source:{
            "<Noion>P=.1,T=1000,[He]=1,FIX=He-.1;",
            "<Ion>V=1,T=1000,[He]=1,DEL=Ar;",
            "<Noion<NoSol>V=1,T=1200,(100%Na);",
            "P=.1,T=1000,FUEL=(H2),OX=(O2),ALPHA=1,2;",
            "<Noion>P=.1,T=1300,(50%NaCl),(50%K1Cl),MX1=k*NaCl,k*K1Cl,DEL=K;",
            "<Shock>P=.1,I=1,V=1,[N]=2,WS=1500;",
            "<Noion>P=.2,T=2000,[N]=2,PA=KP,.1;",
            "<Frex>P=1,T=3000,[N]=2,FOTH=2;"}) {
        const auto clean=parse_dos(source);
        auto warnings=clean.warnings;
        warnings.push_back("Задание заканчивается первой точкой с запятой. Следующий за ней текст пропущен.");
        for(const auto* note:{" примечание", "\r\nCALCULATION NOTES\r\nP=9,T=10; <Incomp>"}) {
            const auto annotated=parse_dos(source+note);
            check(annotated.source==source && annotated.warnings==warnings &&
                  annotated.elements==clean.elements && annotated.values==clean.values &&
                  annotated.fixed_species.size()==clean.fixed_species.size() &&
                  annotated.exclusions.size()==clean.exclusions.size() &&
                  annotated.mixtures.size()==clean.mixtures.size() && annotated.no_sol==clean.no_sol &&
                  annotated.fuel_points.size()==clean.fuel_points.size() &&
                  annotated.shock_velocity_m_s==clean.shock_velocity_m_s &&
                  annotated.nozzle_conditions_MPa==clean.nozzle_conditions_MPa &&
                  annotated.nozzle_ratio_conditions==clean.nozzle_ratio_conditions &&
                  annotated.frozen_nozzle==clean.frozen_nozzle,"text after ';' changed a DOS job: "+source);
        }
        check(parse_dos(source+" \t\r\n").warnings==clean.warnings,"padding reported as a note");
    }
    rejected("<Noion>P=.1,T=1000,[He]=1,FIX=He-; .1","incomplete FIX before a note");
    for(const auto* directive:{"Inbibl","Incomp"}) {
        bool missing_table=false;
        try{(void)parse_dos(std::string("<Noion<")+directive+">P=.1,T=1000,[He]=1;\r\nCALCULATION NOTES");}
        catch(const std::runtime_error&){missing_table=true;}
        check(missing_table,"text after ';' replaced an ASTRA table");
    }
    bool strict=false;
    try{(void)parse_dos("<Noion>P=.1,T=1000,[He]=1; note",DosFormulaSyntax::conventional);}
    catch(const std::runtime_error& e){strict=std::string(e.what()).find("trailing text")!=std::string::npos;}
    check(strict,"non-ASTRA syntax accepted a trailing note");
}
double report_number(const std::string& report, const std::string& prefix) {
    const auto offset = report.find(prefix);
    check(offset != std::string::npos, "report field missing: " + prefix);
    size_t read = 0;
    const auto value = std::stod(report.substr(offset + prefix.size()), &read);
    check(read != 0 && std::isfinite(value), "invalid report value: " + prefix);
    return value;
}
}

static void verify_fuel_series(const std::vector<Species>& data) {
        const auto rejects_shock=[&](const DosJob& input) {
            try {(void)execute_dos(input,{},data);}
            catch(const std::runtime_error&){return true;}
            return false;
        };
        auto grid=parse_dos("<Noion<Shock>P=.1,.15,I=600,700,V=2.5,PS=.3,(100%Ar);");
        auto replaced=parse_dos("<Noion<Shock>P=.1,.15,I=300,V=2.5,PS=.3,(100%Ar[600]);");
        replaced.enthalpy_kJ_kg=700;
        check(rejects_shock(replaced),"Shock accepted a changed initial enthalpy with all component energies");
        replaced.enthalpy_kJ_kg=600;
        replaced.axis2="V";
        replaced.values2={2.5,3};
        check(rejects_shock(replaced),"Shock accepted an inconsistent grid with both P and V varying");
        grid.values.front()=.12;
        check(rejects_shock(grid),"Shock accepted an inconsistent initial pressure");
        grid.values.front()=.1;
        grid.values2.back()=std::numeric_limits<double>::quiet_NaN();
        check(rejects_shock(grid),"Shock accepted nonfinite enthalpy in the second list");
        grid.values2.back()=700;
        grid.values.back()=.3;
        const auto mixed_ps=execute_dos(grid,{},data);
        check(mixed_ps.points.size()==4 && mixed_ps.points[0].shock_result && mixed_ps.points[1].shock_result &&
              mixed_ps.points[2].shock_input_error && mixed_ps.points[3].shock_input_error,
              "an invalid PS pair affected the wrong grid points");
        auto invalid_target=parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,3,PS=.3,.4,(100%Ar);");
        invalid_target.shock_targets[1]=std::numeric_limits<double>::quiet_NaN();
        check(rejects_shock(invalid_target),"Shock accepted nonfinite PS in a list");
        invalid_target.shock_targets[1]=.4;
        invalid_target.shock_third_values.front()=1.5;
        check(rejects_shock(invalid_target),"Shock accepted an inconsistent V in the third list");
        auto upstream=parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,PS=.3,(N0%C),(98%Ar),N0=2;");
        upstream.no_sol=true;
        const auto carbon=execute_dos(upstream,{},data);
        check(carbon.no_sol && carbon.no_sol->carbon_model && carbon.points.at(0).partial_shock,
              "NoSol Shock ignored carbon from an N row");
        upstream.no_sol=false;
        upstream.composition_points.front().energy_kJ_kg=700;
        check(rejects_shock(upstream),"Shock accepted an inconsistent N initial enthalpy");
        auto changed_row=parse_dos("<Noion<Shock>P=.1,I=600,700,V=2.5,PS=.3,(N0%Ar),N0=100;");
        changed_row.composition_points.front().components.front().enthalpy_kJ_kg=900;
        check(rejects_shock(changed_row),"Shock accepted new energy metadata only on the N row");
        auto changed_input=parse_dos("<Noion<Shock>P=.1,I=600,700,V=2.5,PS=.3,(N0%Ar[800]),N0=100;");
        changed_input.components.front().enthalpy_kJ_kg=900;
        check(rejects_shock(changed_input),"Shock accepted changed energy metadata after overriding I");
        auto mixed=parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,WS=500,FUEL=(H2[900]),OX=(O2[600]),ALPHA=.5,1;");
        mixed.fuel_points.back().energy_kJ_kg=mixed.fuel_points.front().energy_kJ_kg;
        check(rejects_shock(mixed),"Shock accepted an inconsistent second fuel enthalpy");
        const auto pure_ar=parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,PS=.3,(N0%Ar),N0=100;");
        const auto report=dos_report(execute_dos(pure_ar,{},data));
        const auto residuals=report.find("Невязки элементов");
        check(residuals!=std::string::npos && report.find("Ar=",residuals)<report.find('\n',residuals),
              "Shock N: omitted Ar from the element residuals");
        // A small positive component must not be rounded to zero or to a
        // different order of magnitude by direct-API consistency checks.
        auto trace=parse_dos("<Noion>P=.2,T=2000,PA=.1,FUEL=(H2N1e-20),OX=(O2),ALPHA=1;");
        const auto nitrogen=*element_index("N");
        check(trace.fuel_points[0].elements[nitrogen]>0 && trace.fuel_points[0].elements[nitrogen]<1e-14,"trace fuel setup");
        trace.fuel_points[0].elements[nitrogen]=0;
        bool rejected_trace=false;try{(void)execute_dos(trace,{},data);}catch(const std::runtime_error&){rejected_trace=true;}
        check(rejected_trace,"fuel nozzle accepted discarded trace element");
        auto small_ratio=parse_dos("<Noion>P=.2,T=2000,PA=.1,FUEL=(H2),OX=(O2),ALPHA=1e-16;");
        check(small_ratio.fuel_points[0].oxidizer_fuel_ratio<1e-14,"small fuel ratio setup");
        small_ratio.fuel_points[0].oxidizer_fuel_ratio*=.1;
        bool rejected_ratio=false;try{(void)execute_dos(small_ratio,{},data);}catch(const std::runtime_error&){rejected_ratio=true;}
        check(rejected_ratio,"fuel nozzle accepted modified trace oxidizer ratio");
        // Original EXAMPLE6: independently computed normalized CH/O mixtures.
        const auto fuel=parse_dos("<Ion>OX=(N53.91 O14.48 Ar0.32[.25]),FUEL=(C3.06 H8.05[-2318.8]),ALPHA=1.2,1.0,0.8,P=4,I=0;");
        check(fuel.fuel_points.size()==3 && fuel.axis=="ALPHA","fuel alpha list");
        near(fuel.fuel_points[0].oxidizer_fuel_ratio,18.73044424938489,1e-10,"fuel mass ratio");
        near(fuel.fuel_points[0].elements[*element_index("C")],3.4566931707082142,1e-10,"fuel carbon basis");
        near(fuel.fuel_points[0].elements[*element_index("N")],51.20041398574276,1e-9,"fuel nitrogen basis");
        near(*fuel.fuel_points[0].energy_kJ_kg,-117.28663377712836,1e-9,"fuel first enthalpy");
        near(*fuel.fuel_points[1].energy_kJ_kg,-139.37859859914494,1e-9,"fuel second enthalpy");
        near(*fuel.fuel_points[2].energy_kJ_kg,-171.69753397992068,1e-9,"fuel third enthalpy");
        DosOptions fuel_opts;fuel_opts.t_min=1800;fuel_opts.t_max=2600;
        const auto fuel_result=execute_dos(fuel,fuel_opts,data);
        check(fuel_result.status=="complete" && fuel_result.points.size()==3,"ionized EXAMPLE6 fuel series");
        const auto fuel_json=parse(dos_json(fuel_result));
        check(fuel_json.object.at("input").object.at("fuel").object.at("formula").text=="C3.06H8.05","fuel input JSON");
        for(size_t n=0;n<3;++n) {
            check(fuel_result.points[n].output && fuel_result.points[n].input_elements,"fuel point composition");
            const auto& hp=*std::get<SingleSnapshot>(fuel_result.points[n].output->snapshot->result).hp_result;
            near(hp.target_enthalpy_J,*fuel.fuel_points[n].energy_kJ_kg*1000,1e-6,"fuel HP point enthalpy");
            check(hp.tp_result.ionized && std::abs(hp.tp_result.charge_residual_mol)<1e-8,"fuel ion charge");
            const auto& point=fuel_json.object.at("points").array[n].object;
            near(point.at("element_moles").object.at("C").number,fuel.fuel_points[n].elements[*element_index("C")],1e-10,"fuel per point JSON");
        }
        check(dos_report(fuel_result).find("Окислитель/горючее по массе")!=std::string::npos,"fuel report composition");
        const auto fuel_te=parse_dos("<Noion<InTE>FUEL=(C1H4[-2]),OX=(O2[1]),ALPHA=1,P=1,I=0;");
        near(*fuel_te.fuel->energy_kJ_kg,-8.368,1e-12,"fuel technical energy units");
        near(fuel_te.pressure_MPa,.0980665,1e-12,"fuel technical pressure units");
        for(const auto* values:{"1e20],[1]", "1],[1e20]", "-1e20],[1]", "1],[-1e20]", "1e20],[-1]", "-1],[1e20]", "-1e20],[-1]", "-1],[-1e20]", "1e-323],[0]"}) {
            const std::string both(values); const auto comma=both.find(',');
            const auto fuel_energy=both.substr(0,comma-1), ox_energy=both.substr(comma+2,both.size()-comma-3);
            bool refused=false;
            try {parse_dos("<Noion>FUEL=(C1H4["+fuel_energy+"]),OX=(O2["+ox_energy+"]),ALPHA=1,P=1,I=0;");}
            catch(const std::exception& e){refused=std::string(e.what()).find("cannot be represented")!=std::string::npos;}
            check(refused,"fuel energy contribution lost without refusal");
        }
        for(const auto* input:{"<Noion>FUEL=(C1O1e-20),OX=(O2),ALPHA=1,P=1,T=3000;",
                               "<Noion>FUEL=(C1O1),OX=(O2),ALPHA=1e-20,P=1,T=3000;"}) {
            bool refused=false;try {parse_dos(input);} catch(const std::exception& e){refused=std::string(e.what()).find("cannot be represented")!=std::string::npos;}
            check(refused,"fuel atom contribution lost without refusal");
        }
        bool underflow_ox=false;
        try {parse_dos("<Noion>FUEL=(C1H4[0]),OX=(O2[1e-323]),ALPHA=.001,P=1,I=0;");}
        catch(const std::exception& e){underflow_ox=std::string(e.what()).find("cannot be represented")!=std::string::npos;}
        check(underflow_ox,"oxidizer energy underflow not rejected");
        const auto cancellation=parse_dos("<Noion>FUEL=(C[-31.9988]),OX=(O2[12.0107]),ALPHA=1,P=1,I=0;");
        near(*cancellation.fuel_points[0].energy_kJ_kg,0,1e-12,"fuel energy cancellation must be permitted");
        const auto both_zero=parse_dos("<Noion>FUEL=(C[0]),OX=(O2[0]),ALPHA=1,P=1,I=0;");
        near(*both_zero.fuel_points[0].energy_kJ_kg,0,0,"zero fuel energy contributions");
        const auto fuel_tp=parse_dos("<Noion>FUEL=(C1H4),OX=(O2),ALPHA=1,P=.1,T=1000;");
        check(!fuel_tp.fuel_points[0].energy_kJ_kg,"TP fuel must not invent enthalpy");
        const std::string alpha_head="<Noion>P=.1,T=2500,FUEL=(H2),OX=(O2),";
        const auto merged_alpha=parse_dos(alpha_head+"ALPHA=.8,.8,1.2;");
        const auto split_alpha=parse_dos("<Noion>ALPHA=.8,P=.1,T=2500,FU=(H2),OX=(O2),alpha=.8,1.2;");
        check(split_alpha.values==merged_alpha.values && split_alpha.fuel_points.size()==3,
              "repeated ALPHA lost a value or its order");
        for(size_t i=0;i<3;++i)
            check(split_alpha.fuel_points[i].elements==merged_alpha.fuel_points[i].elements,
                  "repeated ALPHA changed the composition");
        std::string alpha_limit=alpha_head+"ALPHA=.5";
        for(int i=1;i<20;++i)alpha_limit+=",ALPHA=1";
        check(parse_dos(alpha_limit+";").fuel_points.size()==20,"twenty ALPHA assignments refused");
        rejected(alpha_limit+",ALPHA=2;","twenty-first ALPHA assignment");
        rejected(alpha_limit+",2;","twenty-first ALPHA value");
        rejected(alpha_limit+",0;","twenty-first ALPHA value must count even if zero");
        const auto sparse=parse_dos(alpha_head+"ALPHA=0,.8,0,AL=.8,1.2,0;");
        check(sparse.values==merged_alpha.values && sparse.fuel_points.size()==3 &&
              sparse.elements==merged_alpha.elements && sparse.warnings.size()==merged_alpha.warnings.size()+1,
              "zero ALPHAs changed list order, first feed or warning count");
        for(size_t i=0;i<3;++i)
            check(sparse.fuel_points[i].elements==merged_alpha.fuel_points[i].elements,
                  "skipping zero ALPHAs shifted composition indices");
        rejected(alpha_head+"ALPHA=0,0;","no positive ALPHA values");
        rejected(alpha_head+"ALPHA=0,-1,.5;","negative ALPHA with zeros");
        rejected("<Noion>P=.1,T=1000,[He]=1,ALPHA=0;","orphan ALPHA=0");
        const auto dense=parse_dos("<Noion<InTE>P=1,T=2500,FU=(H2[-1000 $ 1]),OX=(O2[-4000 $ 2]),AL=1;");
        check(dense.fuel->density==1 && dense.oxidizer->density==2 &&
              dense.fuel->energy_kJ_kg==-4184 && dense.oxidizer->energy_kJ_kg==-16736,
              "technical input must only convert fuel energy");
        for(const auto* fields:{"-1000$-1","-1000$","$1","-1000$1$2","-1000$1e309"})
            rejected(std::string("<Noion>P=.1,T=2500,FU=(H2[")+fields+"]),OX=(O2),AL=1;",
                     "invalid FUEL density");
        auto invalid=*dense.fuel;
        invalid.density=std::numeric_limits<double>::quiet_NaN();
        bool invalid_rejected=false;
        try {(void)calculate_dos_fuel_point(invalid,*dense.oxidizer,1);}
        catch(const std::runtime_error&) {invalid_rejected=true;}
        check(invalid_rejected,"non-finite density in FUEL/OX API");
        rejected(alpha_head+"ALPHA=.8,ALPHA=;","empty repeated ALPHA");
        const auto neutral_fuel=execute_dos(parse_dos("<Noion>FUEL=(C1H4),OX=(O2),ALPHA=.8,1.2,P=.1,T=3000,DEL=C2;"),DosOptions{},data);
        check(neutral_fuel.status=="complete" && neutral_fuel.points.size()==2,"neutral fuel TP with DEL");
        for(const auto& pt:neutral_fuel.points) {
            check(std::find(pt.candidates.begin(),pt.candidates.end(),"C2")==pt.candidates.end(),"fuel DEL ignored");
            for(const auto& name:pt.candidates)check(find_species(data,name).charge==0,"neutral fuel included ion");
            const auto& result=*std::get<SingleSnapshot>(pt.output->snapshot->result).tp_result;
            check(!result.ionized && result.max_kkt_residual<1e-8,"neutral fuel solver result");
            for(const char* el:{"C","H","O"})check(std::abs(result.element_residuals_mol[*element_index(el)])<1e-7,"fuel element balance");
        }
        const auto fixed_fuel_job=parse_dos("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=.5,2,FIX=H2-10;");
        const auto fixed_fuel=execute_dos(fixed_fuel_job,DosOptions{},data);
        check(fixed_fuel.status=="complete" && fixed_fuel.points.size()==2,"FIX fuel TP series");
        for(size_t i=0;i<fixed_fuel.points.size();++i) {
            const auto& pt=fixed_fuel.points[i];const auto& result=*std::get<SingleSnapshot>(pt.output->snapshot->result).tp_result;
            bool found=false;for(const auto& amount:result.amounts)if(amount.name=="H2"){near(amount.moles,10,1e-12,"FIX fuel TP amount");found=true;}
            check(found && pt.input_elements && *pt.input_elements==fixed_fuel_job.fuel_points[i].elements,"FIX fuel TP point balance source");
            for(const char* el:{"C","H","O"})check(std::abs(result.element_residuals_mol[*element_index(el)])<1e-7,"FIX fuel TP element balance");
        }
        for(const auto* values:{".5,2","2,.5"}) {
            const auto partial=execute_dos(parse_dos(std::string("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=")+values+",FIX=H2-20;"),DosOptions{},data);
            check(partial.status=="partial" && partial.points.size()==2,"FIX fuel TP partial series");
            const size_t success=std::string(values)==".5,2"?0:1, failure=1-success;
            check(partial.points[success].output && !partial.points[failure].output && partial.points[failure].error.find("FIX exceeds")!=std::string::npos,"FIX per-ALPHA failure must not stop other point");
        }
        const auto fuel_tv_partial=execute_dos(parse_dos("<Noion>T=2500,V=1,FUEL=(H2),OX=(O2),ALPHA=2,.5,FIX=H2-40;"),DosOptions{},data);
        check(fuel_tv_partial.status=="partial" && fuel_tv_partial.points.size()==2 && !fuel_tv_partial.points[0].output && fuel_tv_partial.points[1].output &&
              fuel_tv_partial.points[0].error.find("FIX exceeds")!=std::string::npos,"FIX fuel VT partial series");
        bool fuel_tv_fixed=false;
        for(const auto& item:std::get<SingleSnapshot>(fuel_tv_partial.points[1].output->snapshot->result).tp_result->amounts)
            if(item.name=="H2"){near(item.moles,40,1e-12,"FIX fuel VT amount");fuel_tv_fixed=true;}
        check(fuel_tv_fixed,"FIX fuel VT fixed species missing");
        // V,U with direct mixture U: V and U are common to each ALPHA,
        // while the normalized elemental inventory and candidate set vary.
        DosOptions fuel_uv_opts;fuel_uv_opts.candidates={"H2","O2","H","O","OH","H2O"};
        fuel_uv_opts.t_min=2400;fuel_uv_opts.t_max=2600;
        const auto fuel_uv_reference=execute_dos(parse_dos("<Noion>P=.1,T=2500,FUEL=(H2),OX=(O2),ALPHA=.5,FIX=H2-40;"),fuel_uv_opts,data);
        check(fuel_uv_reference.status=="complete" && fuel_uv_reference.points[0].output,"fuel UV TP reference");
        const auto& fuel_uv_tp=*std::get<SingleSnapshot>(fuel_uv_reference.points[0].output->snapshot->result).tp_result;
        const auto num=[](double x){std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<x;return o.str();};
        const auto fuel_v=num(fuel_uv_tp.properties.ideal_gas_volume_m3);
        const auto fuel_u=num((fuel_uv_tp.properties.enthalpy_J-fuel_uv_tp.pressure_Pa*fuel_uv_tp.properties.ideal_gas_volume_m3)/1000);
        for(const auto* values:{"2,.5",".5,2"}) {
            const auto fuel_uv_job=parse_dos(std::string("<Noion>V=")+fuel_v+",U="+fuel_u+",FUEL=(H2),OX=(O2),ALPHA="+values+",FIX=H2-40;");
            check(fuel_uv_job.uv && !fuel_uv_job.fuel_points[0].energy_kJ_kg && fuel_uv_job.axis=="ALPHA","fuel UV direct U parsing");
            const auto fuel_uv=execute_dos(fuel_uv_job,fuel_uv_opts,data);
            const size_t success=std::string(values)==".5,2"?0:1, failure=1-success;
            check(fuel_uv.status=="partial" && fuel_uv.points.size()==2 && !fuel_uv.points[failure].uv_result &&
                  fuel_uv.points[failure].error.find("FIX exceeds")!=std::string::npos && fuel_uv.points[success].uv_result,"fuel UV partial series");
            const auto& uv=*fuel_uv.points[success].uv_result;
            near(uv.tv_result.temperature_K,2500,.05,"fuel UV temperature");
            near(uv.target_internal_energy_J,fuel_uv_job.internal_energy_kJ_kg*1000,1e-6,"fuel UV common energy");
            near(uv.tv_result.properties.ideal_gas_volume_m3,fuel_uv_job.volume_m3_kg,1e-9,"fuel UV common volume");
            check(std::any_of(uv.tv_result.amounts.begin(),uv.tv_result.amounts.end(),[](const Amount& a){return a.name=="H2" && a.moles==40;}),"fuel UV fixed gas");
            check(fuel_uv.points[success].input_elements && *fuel_uv.points[success].input_elements==fuel_uv_job.fuel_points[success].elements,"fuel UV per-point balance");
            const auto obj=parse(dos_json(fuel_uv));
            check(obj.object.at("input").object.at("internal_energy_unit").text=="kJ/kg" &&
                  obj.object.at("points").array[success].object.at("parameter").text=="ALPHA","fuel UV JSON units and axis");
        }
        const auto technical_uv=parse_dos("<Noion<InTE>V=1,U=-2,FUEL=(H2),OX=(O2),ALPHA=1;");
        near(technical_uv.internal_energy_kJ_kg,-8.368,1e-12,"fuel UV technical energy");
        DosOptions auto_uv_opts;auto_uv_opts.t_min=1000;auto_uv_opts.t_max=4000;
        const auto both_uv_job=parse_dos("<Noion>V=29.054749533834844,U=11772.264330651211,FUEL=(H2),OX=(O2),ALPHA=.5,2,FIX=H2-10;");
        const auto both_uv=execute_dos(both_uv_job,auto_uv_opts,data);
        check(both_uv.status=="complete" && both_uv.points.size()==2,"fuel UV two ALPHA points");
        for(size_t n=0;n<2;++n) {
            const auto& point=both_uv.points[n];const auto& state=*point.uv_result;
            near(state.target_internal_energy_J,both_uv_job.internal_energy_kJ_kg*1000,1e-6,"fuel UV same U");
            near(state.tv_result.properties.ideal_gas_volume_m3,both_uv_job.volume_m3_kg,1e-8,"fuel UV same V");
            check(point.input_elements && *point.input_elements==both_uv_job.fuel_points[n].elements && !point.candidates.empty(),"fuel UV automatic point selection");
            check(std::any_of(state.tv_result.amounts.begin(),state.tv_result.amounts.end(),[](const Amount& a){return a.name=="H2" && a.moles==10;}),"fuel UV fixed gas each point");
        }
        near(both_uv.points[0].uv_result->tv_result.temperature_K,2500,.05,"fuel UV first reference temperature");
        check(std::abs(both_uv.points[0].uv_result->tv_result.temperature_K-both_uv.points[1].uv_result->tv_result.temperature_K)>1,"fuel UV distinct mixture temperatures");
        // Independent Cantera 3.2 VCS with the same NASA9 gases. Cantera's
        // mass normalization was adjusted to the same molar inventory and
        // one-kilogram Ethermo basis; this is a model comparison, not data validation.
        DosOptions cantera_uv;cantera_uv.t_min=1000;cantera_uv.t_max=4000;
        cantera_uv.candidates={"O2","H2","H2O","H","O","OH","O3","H2O2","HO2"};
        const auto cantera_fuel=execute_dos(parse_dos("<Noion>V=1,U=-4000,FUEL=(H2),OX=(O2),ALPHA=.5,2;"),cantera_uv,data);
        check(cantera_fuel.status=="complete" && cantera_fuel.points.size()==2,"Cantera fuel UV reference");
        const double temperatures[]={2831.302760284779,2380.9422217685055};
        const double pressures[]={2371127.8108176547,878244.8633656185};
        const double expected_h2[]={49.47978127341657,.055366895396465006};
        const double expected_o2[]={.0025540399419356147,14.493829840077284};
        const double expected_h2o[]={49.4936779300649,28.939085412323035};
        for(size_t n=0;n<2;++n) {
            const auto& state=cantera_fuel.points[n].uv_result->tv_result;
            const auto amount=[&](const std::string& name){for(const auto& a:state.amounts)if(a.name==name)return a.moles;throw std::runtime_error("missing Cantera UV species "+name);};
            near(state.temperature_K,temperatures[n],.05,"Cantera fuel UV temperature");
            near(state.pressure_Pa,pressures[n],1,"Cantera fuel UV pressure");
            near(amount("H2"),expected_h2[n],1e-5,"Cantera fuel UV hydrogen");
            near(amount("O2"),expected_o2[n],1e-5,"Cantera fuel UV oxygen");
            near(amount("H2O"),expected_h2o[n],1e-5,"Cantera fuel UV water");
        }
        // Ionized FUEL/OX with neutral FIX and automatic species selection:
        // construct U and V from TP, then require a UV round trip.
        DosOptions ion_uv_opts;ion_uv_opts.t_min=3500;ion_uv_opts.t_max=4500;
        const auto ion_fuel_tp=execute_dos(parse_dos("<Ion>P=.1,T=4000,FUEL=(H2),OX=(O2),ALPHA=1,FIX=H2-10;"),ion_uv_opts,data);
        check(ion_fuel_tp.status=="complete" && ion_fuel_tp.points[0].output,"ionized fuel UV TP reference");
        const auto& ion_fuel_state=*std::get<SingleSnapshot>(ion_fuel_tp.points[0].output->snapshot->result).tp_result;
        const auto ion_v=num(ion_fuel_state.properties.ideal_gas_volume_m3);
        const auto ion_u=num((ion_fuel_state.properties.enthalpy_J-ion_fuel_state.pressure_Pa*ion_fuel_state.properties.ideal_gas_volume_m3)/1000);
        const auto ion_uv_job=parse_dos("<Ion>V="+ion_v+",U="+ion_u+",FUEL=(H2),OX=(O2),ALPHA=1,FIX=H2-10;");
        const auto ion_fuel_uv=execute_dos(ion_uv_job,ion_uv_opts,data);
        check(ion_fuel_uv.status=="complete" && ion_fuel_uv.points[0].uv_result,"ionized fuel UV FIX");
        const auto& ion_uv=*ion_fuel_uv.points[0].uv_result;
        near(ion_uv.tv_result.temperature_K,4000,.05,"ionized fuel UV temperature");
        near(ion_uv.tv_result.pressure_Pa,100000,.1,"ionized fuel UV pressure");
        near(ion_uv.target_internal_energy_J,ion_uv_job.internal_energy_kJ_kg*1000,1e-6,"ionized fuel UV target");
        double charge_pos=0,charge_neg=0;bool ion_fixed_found=false;
        for(const auto& a:ion_uv.tv_result.amounts) {
            if(a.charge>0)charge_pos+=a.charge*a.moles;
            if(a.charge<0)charge_neg-=a.charge*a.moles;
            if(a.name=="H2" && a.moles==10)ion_fixed_found=true;
        }
        check(ion_fixed_found && charge_pos>0 && charge_neg>0 &&
              std::abs(charge_pos-charge_neg)<=1e-9*std::max(charge_pos,charge_neg),"ionized fuel UV fixed gas and charge balance");
        // A gas-only target may have a condensed phase at a search probe.
        DosOptions carbon_opts;carbon_opts.candidates={"CO","CO2","O2","C(gr)"};
        const auto carbon_ref=execute_dos(parse_dos("<Noion>P=.1,T=2500,FUEL=(C),OX=(O2),ALPHA=.75,FIX=O2-.1;"),carbon_opts,data);
        check(carbon_ref.status=="complete" && carbon_ref.points[0].output,"fuel UV gas reference");
        const auto& carbon_state=*std::get<SingleSnapshot>(carbon_ref.points[0].output->snapshot->result).tp_result;
        check(std::none_of(carbon_state.amounts.begin(),carbon_state.amounts.end(),[](const Amount& a){return a.condensed&&a.moles>0;}),"fuel UV reference gas only");
        const auto carbon_v=num(carbon_state.properties.ideal_gas_volume_m3);
        const auto carbon_u=num((carbon_state.properties.enthalpy_J-carbon_state.pressure_Pa*carbon_state.properties.ideal_gas_volume_m3)/1000);
        const auto carbon_job=parse_dos("<Noion>V="+carbon_v+",U="+carbon_u+",FUEL=(C),OX=(O2),ALPHA=.75,FIX=O2-.1;");
        carbon_opts.t_min=900;carbon_opts.t_max=2600;
        const auto carbon_wide=execute_dos(carbon_job,carbon_opts,data);
        check(carbon_wide.status=="complete" && carbon_wide.points[0].uv_result,"fuel UV accepts condensed probe");
        near(carbon_wide.points[0].uv_result->tv_result.temperature_K,2500,.05,"fuel UV wide target");
        check(std::any_of(carbon_wide.points[0].uv_result->warnings.begin(),carbon_wide.points[0].uv_result->warnings.end(),[](const std::string& w){return w.find("UV search probe")!=std::string::npos;}),"fuel UV probe approximation warning");
        carbon_opts.t_min=2400;
        const auto carbon_narrow=execute_dos(carbon_job,carbon_opts,data);
        check(carbon_narrow.status=="complete" && carbon_narrow.points[0].uv_result,"fuel UV gas-only bracket");
        near(carbon_narrow.points[0].uv_result->tv_result.temperature_K,2500,.05,"fuel UV gas-only target");
        const auto fuel_energy_uv=parse_dos("<Noion>V=1,U=0,-4000,FUEL=(H2[-1000]),OX=(O2[-4000]),ALPHA=.5,1,2;");
        check(fuel_energy_uv.energy_series_override && fuel_energy_uv.energy_series_override->axis=="U" &&
              !fuel_energy_uv.energy_series_override->effective_value_kJ_kg &&
              fuel_energy_uv.energy_series_override->requested_values_kJ_kg==std::vector<double>({0,-4000}) &&
              fuel_energy_uv.fuel_thermal_axis.empty(),"fuel UV replaced list must retain both requested energies");
        const auto weighted_uv=execute_dos(fuel_energy_uv,auto_uv_opts,data);
        check(weighted_uv.status=="complete" && weighted_uv.points.size()==3,"fuel UV energy per ALPHA");
        const double dos_u[]={-3396.2,-3664.32,-3822.21};
        for(size_t i=0;i<weighted_uv.points.size();++i) {
            const auto& fp=fuel_energy_uv.fuel_points[i];
            const double ratio=.5*fp.alpha*31.9988/2.01588;
            const double energy=(-1000-4000*ratio)/(1+ratio);
            near(fp.energy_kJ_kg.value(),energy,1e-10,"fuel UV specific internal energy");
            near(energy,dos_u[i],.03,"fuel UV DOSBox rounded mixture energy");
            near(weighted_uv.points[i].uv_result->target_internal_energy_J,energy*1000,1e-6,
                 "fuel UV energy did not reach inverse calculation");
        }
        for(const auto* feed:{"FUEL=(H2[0]),OX=(O2)","FUEL=(H2),OX=(O2[0])"}) {
            const auto incomplete=parse_dos(std::string("<Noion>V=1,U=-4000,-3500,")+feed+",ALPHA=1;");
            check(!incomplete.energy_series_override && !incomplete.fuel_points[0].energy_kJ_kg &&
                  incomplete.fuel_thermal_axis=="U" && incomplete.fuel_thermal_values==std::vector<double>({-4000,-3500}),
                  "one fuel energy must preserve the explicit UV series");
        }
        const auto zero_fuel=parse_dos("<Noion>V=1,U=-4000,FUEL=(H2[0]),OX=(O2[0]),ALPHA=1;");
        check(zero_fuel.fuel_points[0].energy_kJ_kg==0,"zero fuel energies are present");
        rejected("<Noion>V=1,U=0,1e308,FUEL=(H2[0]),OX=(O2[0]),ALPHA=1;","overflow in overridden fuel U series");
        const auto fuel_partial_reference=execute_dos(parse_dos("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=.5,FIX=H2-20;"),DosOptions{},data);
        check(fuel_partial_reference.status=="complete" && fuel_partial_reference.points[0].output,"FIX fuel partial HP reference");
        const double partial_h=std::get<SingleSnapshot>(fuel_partial_reference.points[0].output->snapshot->result).tp_result->properties.enthalpy_J/1000;
        std::ostringstream fuel_partial_h;fuel_partial_h.imbue(std::locale::classic());fuel_partial_h<<std::setprecision(17)<<partial_h;
        const auto partial_hp_job=parse_dos("<Noion>P=.1,I=0,FUEL=(C1H4["+fuel_partial_h.str()+"]),OX=(O2["+fuel_partial_h.str()+"]),ALPHA=2,.5,FIX=H2-20;");
        DosOptions partial_hp_options;partial_hp_options.t_min=2400;partial_hp_options.t_max=2600;
        const auto partial_hp=execute_dos(partial_hp_job,partial_hp_options,data);
        check(partial_hp.status=="partial" && partial_hp.points.size()==2 && !partial_hp.points[0].output && partial_hp.points[1].output &&
              partial_hp.points[0].error.find("FIX exceeds")!=std::string::npos,"FIX fuel HP partial series after failure");
        const auto& partial_hp_result=*std::get<SingleSnapshot>(partial_hp.points[1].output->snapshot->result).hp_result;
        near(partial_hp_result.tp_result.temperature_K,2500,.05,"FIX fuel HP successful point temperature");
        near(partial_hp_result.target_enthalpy_J,*partial_hp_job.fuel_points[1].energy_kJ_kg*1000,1e-6,"FIX fuel HP partial point target");
        const double fixed_h2_all=fixed_fuel_job.fuel_points[1].elements[*element_index("H")]/2;
        std::ostringstream fuel_all_h;fuel_all_h.imbue(std::locale::classic());fuel_all_h<<std::setprecision(17)<<fixed_h2_all;
        const auto exhausted_fuel=execute_dos(parse_dos("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=.5,2,FIX=H2-"+fuel_all_h.str()+";"),DosOptions{},data);
        check(exhausted_fuel.status=="complete" && exhausted_fuel.points.size()==2,"FIX fuel exhausted element TP");
        const auto contains=[&](size_t i,const std::string& name){const auto& c=exhausted_fuel.points[i].candidates;return std::find(c.begin(),c.end(),name)!=c.end();};
        check(contains(0,"H2O") && !contains(1,"H2O") && exhausted_fuel.options.candidates.empty(),"fuel auto candidates selected independently after FIX");
        // Pick the two feed enthalpies so both HP targets reproduce the
        // independently solved TP points at 2500 K, despite differing ALPHA.
        const auto fuel_point_h=[&](size_t i){return std::get<SingleSnapshot>(exhausted_fuel.points[i].output->snapshot->result).tp_result->properties.enthalpy_J/1000;};
        const double ratio0=fixed_fuel_job.fuel_points[0].oxidizer_fuel_ratio,ratio1=fixed_fuel_job.fuel_points[1].oxidizer_fuel_ratio;
        const double wf0=1/(1+ratio0),wf1=1/(1+ratio1),wo0=ratio0/(1+ratio0),wo1=ratio1/(1+ratio1);
        const double determinant=wf0*wo1-wf1*wo0;
        const double hf=(fuel_point_h(0)*wo1-fuel_point_h(1)*wo0)/determinant;
        const double ho=(fuel_point_h(1)*wf0-fuel_point_h(0)*wf1)/determinant;
        std::ostringstream feed_f,feed_o;feed_f.imbue(std::locale::classic());feed_o.imbue(std::locale::classic());
        feed_f<<std::setprecision(17)<<hf;feed_o<<std::setprecision(17)<<ho;
        DosOptions exhausted_hp_options;exhausted_hp_options.t_min=2450;exhausted_hp_options.t_max=2550;
        const auto exhausted_hp=execute_dos(parse_dos("<Noion>P=.1,I=0,FUEL=(C1H4["+feed_f.str()+"]),OX=(O2["+feed_o.str()+"]),ALPHA=.5,2,FIX=H2-"+fuel_all_h.str()+";"),exhausted_hp_options,data);
        check(exhausted_hp.status=="complete" && exhausted_hp.points.size()==2 && exhausted_hp.options.candidates.empty(),"FIX fuel HP exhausted element points");
        for(const auto& pt:exhausted_hp.points)
            near(std::get<SingleSnapshot>(pt.output->snapshot->result).hp_result->tp_result.temperature_K,2500,.05,"FIX fuel HP exhausted element temperature");
        const auto& hp_candidates0=exhausted_hp.points[0].candidates;const auto& hp_candidates1=exhausted_hp.points[1].candidates;
        check(std::find(hp_candidates0.begin(),hp_candidates0.end(),"H2O")!=hp_candidates0.end() &&
              std::find(hp_candidates1.begin(),hp_candidates1.end(),"H2O")==hp_candidates1.end(),"FIX fuel HP candidates depend on per-ALPHA residual");
        try { (void)execute_dos(parse_dos("<Noion>P=.1,T=2500,FUEL=(C1H4),OX=(O2),ALPHA=1,FIX=H2-1,DEL=H2;"),DosOptions{},data);throw std::runtime_error("fuel FIX DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("also excluded")!=std::string::npos,"fuel FIX DEL conflict");}
        const auto fixed_fuel_hp_job=parse_dos("<Ion>OX=(N53.91 O14.48 Ar0.32[.25]),FUEL=(C3.06 H8.05[-2318.8]),ALPHA=1.2,1.0,0.8,P=4,I=0,FIX=H2-.1;");
        const auto fixed_fuel_hp=execute_dos(fixed_fuel_hp_job,fuel_opts,data);
        check(fixed_fuel_hp.status=="complete" && fixed_fuel_hp.points.size()==3,"ionized FIX fuel HP series");
        check(std::any_of(fixed_fuel_hp.warnings.begin(),fixed_fuel_hp.warnings.end(),[](const auto& w){return w.find("для каждой смеси на весь температурный интервал")!=std::string::npos;}),"FIX fuel HP candidate selection warning");
        for(size_t i=0;i<fixed_fuel_hp.points.size();++i) {
            const auto& pt=fixed_fuel_hp.points[i];
            const auto& hp=*std::get<SingleSnapshot>(pt.output->snapshot->result).hp_result;
            near(hp.target_enthalpy_J,*fixed_fuel_hp_job.fuel_points[i].energy_kJ_kg*1000,1e-6,"FIX fuel HP target enthalpy per ALPHA");
            check(hp.tp_result.ionized && std::abs(hp.enthalpy_residual_J)<=1.0001e-8*hp.energy_scale_J,"FIX fuel HP charge and energy");
            bool found=false;for(const auto& amount:hp.tp_result.amounts)if(amount.name=="H2"){near(amount.moles,.1,1e-12,"FIX fuel HP amount");found=true;}
            check(found && pt.input_elements && *pt.input_elements==fixed_fuel_hp_job.fuel_points[i].elements,"FIX fuel HP per-point composition");
        }
        const auto explicit_hp=parse_dos("<Noion>FUEL=(C1H4),OX=(O2),ALPHA=1,P=.1,I=0;");
        check(explicit_hp.hp && explicit_hp.enthalpy_kJ_kg==0 && !explicit_hp.energy_series_override &&
              explicit_hp.fuel_points.size()==1 && !explicit_hp.fuel_points[0].energy_kJ_kg,
              "FUEL without component energies must retain the specified enthalpy");
        for(const auto* bad:{"<Noion>FUEL=(C1H4),OX=(O2),ALPHA=0,P=.1,T=1000;",
                             "<Noion>FUEL=(C1H4[0]),OX=(O2[0]),ALPHA=1,P=.1,I=1000,1e308;",
                             "<Noion>FUEL=(S1O2),OX=(O2),ALPHA=1,P=.1,T=1000;",
                             "<Noion>FUEL=(C1H4),OX=(O2 H8),ALPHA=1,P=.1,T=1000;"}) rejected(bad,"invalid fuel input accepted");
        const auto fuels_hp=parse_dos("<Noion<Step>FUEL=(C1H4[0]),OX=(O2[0]),ALPHA=1,I=1000,2000,P=.1,.1,.3;");
        check(fuels_hp.energy_series_override && !fuels_hp.energy_series_override->effective_value_kJ_kg &&
              fuels_hp.energy_series_override->requested_values_kJ_kg==std::vector<double>({1000,2000}) &&
              fuels_hp.fuel_thermal_axis=="P" && fuels_hp.fuel_thermal_values==std::vector<double>({.1,.2,.3}) &&
              fuels_hp.fuel_points[0].energy_kJ_kg==0,"FUEL enthalpies override I but retain pressure Step");
        auto incomplete_hp=parse_dos("<Noion>FUEL=(H2[0]),OX=(O2[0]),ALPHA=1,P=.1,I=100,200;");
        incomplete_hp.fuel.reset();
        bool missing_fuel=false;
        try {(void)execute_dos(incomplete_hp,{},data);}catch(const std::runtime_error&){missing_fuel=true;}
        check(missing_fuel,"FUEL enthalpy override accepted a missing component");
        const auto fuel_thermal=parse_dos("<Noion>FUEL=(C1H4),OX=(O2),ALPHA=1,2,P=.1,T=1000,2000;");
        check(fuel_thermal.fuel_points.size()==2 && fuel_thermal.fuel_thermal_axis=="T" && fuel_thermal.fuel_thermal_values.size()==2,"ALPHA and temperature parse");
        const auto fuel_grid=parse_dos("<Noion>FUEL=(C1H4),OX=(O2),ALPHA=1,2,P=.1,.2,T=1000,2000;");
        check(fuel_grid.axis=="ALPHA" && fuel_grid.values==std::vector<double>({1,2}) &&
              fuel_grid.fuel_thermal_axis=="P" && fuel_grid.fuel_thermal_values==std::vector<double>({.1,.2}) &&
              fuel_grid.axis2=="T" && fuel_grid.values2==std::vector<double>({1000,2000}),"ALPHA/P/T grid parse");
        const auto singleton_thermal=parse_dos("<Noion<List>FUEL=(C1H4),OX=(O2),ALPHA=1,P=.1,T=1000,2000;");
        check(singleton_thermal.fuel_points.size()==1 && singleton_thermal.fuel_thermal_values.size()==2,"single ALPHA and temperature parse");

}

static void verify_astra_fuel_ratios() {
    // One printed ASTRA.4/pc stoichiometric mass ratio per supported element.
    // The pinned NASA masses differ slightly from the original atomic masses.
    struct Pair {const char *fuel,*oxidizer; double ratio;};
    const Pair samples[]={
        {"H","O2",7.937}, {"H2He","O2",2.65841}, {"Li","O2",1.15253}, {"Be","O2",1.77531},
        {"B","O2",2.22008}, {"C","O2",2.66412}, {"H2N","O2",0.998558}, {"H2","O2",7.937},
        {"H2","F2",18.8495}, {"H2Ne","O2",0.720863}, {"Na","O2",0.347968}, {"MgAr10","O2",0.0377536},
        {"AlAr10","O2",0.0562749}, {"Si","O2",1.13932}, {"P","O2",1.29137}, {"S","O2",0.998091},
        {"H2","Cl2",35.1751}, {"H2Ar","O2",0.381267}, {"K","O2",0.204606}, {"CaAr10","O2",0.0363987},
        {"Sc","O2",0.711782}, {"Ti1Ar","O2",0.364252}, {"V","O2",0.785187}, {"CrAr10","O2",0.053157},
        {"Mn","O2",1.01929}, {"Fe","O2",0.429729}, {"Co","O2",0.407225}, {"Ni","O2",0.408843},
        {"Cu","O2",0.251777}, {"Zn","O2",0.244714}, {"Ga","O2",0.344221}, {"Ge","O2",0.440816},
        {"As","O2",0.533871}, {"Se","O2",0.405253}, {"H2","Br2",79.2777}, {"H2Kr","O2",0.186439},
        {"Rb","O2",0.093599}, {"Sr","O2",0.1826}, {"Y1Ar10","O2",0.0491396}, {"ZrAr10","O2",0.0652105},
        {"NbAr10","O2",0.081234}, {"Mo","O2",0.500294}, {"Pd","O2",0.300741}, {"Ag","O2",0.0741619},
        {"Cd","O2",0.142343}, {"In","O2",0.209015}, {"Sn","O2",0.2696}, {"Sb","O2",0.262824},
        {"Te","O2",0.250774}, {"H2","I2",125.91}, {"H2Xe","O2",0.120011}, {"Cs","O2",0.0601909},
        {"BaAr10","O2",0.029804}, {"La","O2",0.172773}, {"Ce","O2",0.171275}, {"Pr","O2",0.170318},
        {"NdAr10","O2",0.0441387}, {"Pm","O2",0.165511}, {"SmAr10","O2",0.0436442}, {"EuAr10","O2",0.0435208},
        {"GdAr10","O2",0.0431072}, {"TbAr10","O2",0.0429779}, {"DyAr10","O2",0.0427045}, {"Ho","O2",0.14551},
        {"Er","O2",0.143484}, {"Tm","O2",0.142062}, {"Yb","O2",0.138691}, {"Lu","O2",0.137161},
        {"HfAr10","O2",0.0553641}, {"Ta","O2",0.22105}, {"W","O2",0.261073}, {"Hg","O2",0.0797617},
        {"Tl","O2",0.11743}, {"Pb","O2",0.154434}, {"Bi","O2",0.191398}, {"H2Rn","O2",0.0714209},
        {"ThAr10","O2",0.0380022}, {"U1Ar10","O2",0.0376451}, {"PuAr10","O2",0.0124319},
    };
    // A component may contain both positive and negative contributions.
    // D(AlCl)=1 and D(HF3)=-1 in oxygen equivalents.
    const auto mixed=parse_dos("<Noion>P=.1,I=0,FUEL=(Al1Cl[200]),OX=(H1F3[-100]),ALPHA=1;");
    const auto& mix=mixed.fuel_points.at(0);
    const auto al=mix.elements[*element_index("Al")];
    near(mix.elements[*element_index("Cl")],al,1e-12,"AlCl chlorine");
    near(mix.elements[*element_index("H")],al,1e-12,"HF3 hydrogen");
    near(mix.elements[*element_index("F")],3*al,1e-12,"HF3 fluorine");
    const double ratio=mix.oxidizer_fuel_ratio;
    near(mix.energy_kJ_kg.value(),(200-100*ratio)/(1+ratio),1e-10,"mixed valence energy");
    for(const auto& item:samples) {
        const auto src=std::string("<Noion>P=.1,T=3000,FUEL=(")+item.fuel+"),OX=("+
                       item.oxidizer+"),ALPHA=.5,1,1.25;";
        const auto job=parse_dos(src);
        check(job.fuel_points.size()==3,"missing ALPHA values for "+src);
        for(const auto& mix:job.fuel_points) {
            near(mix.oxidizer_fuel_ratio/(mix.alpha*item.ratio),1,.0007,"ASTRA mass ratio for "+src);
            double grams=0;
            for(size_t k=0;k<element_count;++k)
                if(mix.elements[k]>0)grams+=mix.elements[k]*atomic_mass_g_mol(k).value();
            near(grams,1000,1e-10,"ALPHA mass for "+src);
        }
    }
}

static void verify_chon_fuel(const std::vector<Species>& data) {
    const auto index=[](const char* name){return *element_index(name);};
    const auto ci=index("C"),hi=index("H"),ni=index("N"),oi=index("O");
    const auto number=[](double x){std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<x;return o.str();};
    DosOptions opts;opts.candidates={"N2","H2","O2","H2O","CO2","CO","NH3","NO","H","O","OH"};opts.t_min=2400;opts.t_max=2600;
    struct Mixture {std::string fuel,oxidizer; double c,h,n,o,oc,oh,on,oo,fmass,omass,ratio_formula;};
    const std::vector<Mixture> mixtures={
      {"C2H8N2","N2O4",2,8,2,0,0,0,2,4,60.09832,92.011,2},
      {"N1H3","N2O4",0,3,1,0,0,0,2,4,17.03052,92.011,.375},
      {"C1H4","H1N1O3",1,4,0,0,0,1,1,3,16.04246,63.01284,1.6},
      {"C2H8N2","H1N1O3",2,8,2,0,0,1,1,3,60.09832,63.01284,3.2}
    };
    for(const auto& m:mixtures) {
        const auto src="FUEL=("+m.fuel+"),OX=("+m.oxidizer+"),ALPHA=.5,1,2";
        const auto job=parse_dos("<Noion>P=1,T=2500,"+src+",FIX=N2-1;");
        check(job.fuel_points.size()==3 && std::any_of(job.warnings.begin(),job.warnings.end(),[](const std::string& w){return w.find("ASTRA.4/pc")!=std::string::npos;}),"CHON fuel warning");
        const auto result=execute_dos(job,opts,data);
        check(result.status=="complete" && result.points.size()==3,"CHON fuel TP series");
        for(size_t i=0;i<3;++i) {
            const double alpha=std::vector<double>{.5,1,2}[i], oxmol=alpha*m.ratio_formula;
            const double scale=1000/(m.fmass+oxmol*m.omass);
            const auto& mix=job.fuel_points[i];
            near(mix.oxidizer_fuel_ratio,oxmol*m.omass/m.fmass,1e-12,"CHON oxidizer mass ratio");
            near(mix.elements[ci],(m.c+oxmol*m.oc)*scale,1e-10,"CHON C basis");
            near(mix.elements[hi],(m.h+oxmol*m.oh)*scale,1e-10,"CHON H basis");
            near(mix.elements[ni],(m.n+oxmol*m.on)*scale,1e-10,"CHON N basis");
            near(mix.elements[oi],(m.o+oxmol*m.oo)*scale,1e-10,"CHON O basis");
            near(*element_basis_kg(mix.elements),1,1e-12,"CHON one kg basis");
            const auto& tp=*std::get<SingleSnapshot>(result.points[i].output->snapshot->result).tp_result;
            check(std::any_of(tp.amounts.begin(),tp.amounts.end(),[](const Amount& a){return a.name=="N2"&&a.moles==1;}),"CHON TP FIX");
            for(size_t e:{ci,hi,ni,oi})check(std::abs(tp.element_residuals_mol[e])<1e-7,"CHON TP element balance");
            // TP state supplies an independently chosen energy for each HP/UV
            // inversion; equal component enthalpies preserve the same target.
            const auto h=number(tp.properties.enthalpy_J/1000),v=number(tp.properties.ideal_gas_volume_m3);
            const auto u=number((tp.properties.enthalpy_J-tp.pressure_Pa*tp.properties.ideal_gas_volume_m3)/1000);
            const auto scalar="FUEL=("+m.fuel+"),OX=("+m.oxidizer+"),ALPHA="+number(alpha)+",FIX=N2-1;";
            const auto hp_source="<Noion>P=1,I=0,FUEL=("+m.fuel+"["+h+"]),OX=("+m.oxidizer+"["+h+"]),ALPHA="+number(alpha)+",FIX=N2-1;";
            const auto hp=execute_dos(parse_dos(hp_source),opts,data);
            check(hp.status=="complete" && hp.points[0].output,"CHON fuel HP");
            const auto& hpr=*std::get<SingleSnapshot>(hp.points[0].output->snapshot->result).hp_result;
            near(hpr.tp_result.temperature_K,2500,.02,"CHON HP T");
            near(hpr.target_enthalpy_J,tp.properties.enthalpy_J,1e-5,"CHON HP energy");
            check(std::any_of(hpr.tp_result.amounts.begin(),hpr.tp_result.amounts.end(),[](const Amount& a){return a.name=="N2"&&a.moles==1;}),"CHON HP FIX");
            const auto uv=execute_dos(parse_dos("<Noion>V="+v+",U="+u+","+scalar),opts,data);
            check(uv.status=="complete" && uv.points[0].uv_result,"CHON fuel UV");
            near(uv.points[0].uv_result->tv_result.temperature_K,2500,.02,"CHON UV T");
            near(uv.points[0].uv_result->target_internal_energy_J,(tp.properties.enthalpy_J-tp.pressure_Pa*tp.properties.ideal_gas_volume_m3),1e-5,"CHON UV energy");
            check(std::any_of(uv.points[0].uv_result->tv_result.amounts.begin(),uv.points[0].uv_result->tv_result.amounts.end(),[](const Amount& a){return a.name=="N2"&&a.moles==1;}),"CHON UV FIX");
        }
    }
    const auto ref=parse_dos("<Noion>P=1,I=0,FUEL=(C2H8N2[-2000]),OX=(N2O4[500]),ALPHA=1;");
    near(ref.fuel_points[0].oxidizer_fuel_ratio,3.062015710256127,1e-12,"UDMH independent mass ratio");
    near(ref.fuel_points[0].elements[ci],8.192681379411596,1e-10,"UDMH independent carbon");
    near(ref.fuel_points[0].elements[ni],24.578044138234787,1e-10,"UDMH independent nitrogen");
    near(*ref.fuel_points[0].energy_kJ_kg,-115.45798399739931,1e-9,"UDMH independent mixture enthalpy");
    const auto acid=parse_dos("<Noion>P=1,T=2500,FUEL=(C2H8N2),OX=(H1N1O3),ALPHA=1;");
    near(acid.fuel_points[0].oxidizer_fuel_ratio,3.3551867672840103,1e-12,"UDMH nitric acid mass ratio");
    near(acid.fuel_points[0].elements[hi],42.79065229642454,1e-10,"UDMH nitric acid hydrogen");
    const auto scaled=parse_dos("<Noion>P=1,T=2500,FUEL=(C4H16N4),OX=(H2N2O6),ALPHA=1;");
    for(size_t i=0;i<element_count;++i)near(scaled.fuel_points[0].elements[i],acid.fuel_points[0].elements[i],1e-10,"fuel formula scaling");
    near(scaled.fuel_points[0].oxidizer_fuel_ratio,acid.fuel_points[0].oxidizer_fuel_ratio,1e-12,"fuel ratio scaling");
    for(const auto* input:{"<Noion>P=.1,T=1000,FUEL=(N2),OX=(O2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(H2O),OX=(O2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(C1H4),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(H2O),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1O1.9999999999999998),OX=(O2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1O2),OX=(O2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1O2.0000000000000004),OX=(O2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(C1O1.9999999999999998),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(C1O2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(C1O2.0000000000000004),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(C1H4),OX=(N2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(S),OX=(Mg),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(H2),OX=(Na1Cl),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(H2),OX=(Al1F3.0000000000000004),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(Al1F2.9999999999999996),OX=(F2),ALPHA=1;",
                           "<Noion>P=.1,T=1000,FUEL=(H2),OX=(Rn),ALPHA=1;"})rejected(input,"invalid generalized ALPHA");
    DosOptions vcs;vcs.candidates={"O2","H2","H2O","H","O","OH","CO","CO2","CH4","N2","N","NO","NO2","NH3","N2O","HNO3","N2O4","C2H5OH","C","C2","C3","O3","H2O2","HO2","CH","CH2","CH3","C2H4","C2H6","HCO","CH3OH","HCN","CN","NH","NH2","N2H4","C2H5","HNO","HNO2","N2H2","NO3","N2O3","N2O5","C4","C5"};
    const auto reference=execute_dos(parse_dos("<Noion>P=1,T=2500,FUEL=(C2H8N2),OX=(N2O4),ALPHA=1;"),vcs,data);
    check(reference.status=="complete" && reference.points[0].output,"UDMH Cantera reference");
    const auto& ref_tp=*std::get<SingleSnapshot>(reference.points[0].output->snapshot->result).tp_result;
    for(const auto& wanted:std::vector<std::pair<std::string,double>>{{"H2O",15.9195751206},{"CO2",7.36930685514},{"CO",.823373700719},{"N2",12.2259160877}}) {
        const auto it=std::find_if(ref_tp.amounts.begin(),ref_tp.amounts.end(),[&](const Amount& x){return x.name==wanted.first;});
        check(it!=ref_tp.amounts.end(),"UDMH Cantera species missing");near(it->moles,wanted.second,1e-7,"UDMH Cantera VCS composition");
    }
}

static void verify_pr0_compatibility(const std::vector<Species>& data) {
    const auto base=parse_dos("<Noion<PrFull<PrR<PrDom>P=.1,T=180,300,[N]=2;");
    const auto compat=parse_dos("<Noion<PrFull<Pr0<PrR<Pr0<PrDom>P=.1,T=180,300,[N]=2;");
    check(base.print_mode==compat.print_mode && base.print_full_composition==compat.print_full_composition && base.ionized==compat.ionized && base.values==compat.values,"Pr0 changed neighboring directives");
    const auto found=std::count_if(compat.warnings.begin(),compat.warnings.end(),[](const std::string& w){return w.find("Pr0 распознана")!=std::string::npos && w.find("не применяется")!=std::string::npos && w.find("не гарантирована")!=std::string::npos;});
    check(found==1,"Pr0 warning missing or duplicated");
    DosOptions opts;opts.candidates={"N2"};
    const auto a=execute_dos(base,opts,data),b=execute_dos(compat,opts,data);
    check(a.status=="partial" && b.status=="partial" && a.points.size()==b.points.size(),"Pr0 partial series status");
    const auto aj=parse(dos_json(a)),bj=parse(dos_json(b));
    const auto& ap=aj.object.at("points").array;const auto& bp=bj.object.at("points").array;
    check(ap[0].object.at("error").text==bp[0].object.at("error").text &&
          comparable(ap[1].object.at("result"),bp[1].object.at("result")),"Pr0 changed calculation");
    const auto report=dos_report(b);
    check(report.find("Pr0 распознана")!=std::string::npos && report.find("не применяется")!=std::string::npos && report.find("не гарантирована")!=std::string::npos,"Pr0 text warning missing");
    check(dos_json(b).find("Pr0 распознана")!=std::string::npos,"Pr0 JSON warning missing");
    const auto full=parse_dos("<Noion<PrDom<Pr0<PrFull<PrM>P=.1,T=300,[N]=2;");
    check(full.print_full_composition && full.print_mode==DosPrintMode::molar,"Pr0 altered subsequent output switches");
    for(const auto* input:{"<Noion<PrO>P=.1,T=300,[N]=2;","<Noion<Pr00>P=.1,T=300,[N]=2;",
                           "<Noion<Pr1>P=.1,T=300,[N]=2;","<Noion<Pr0x>P=.1,T=300,[N]=2;",
                           "<Noion<XYZ>P=.1,T=300,[N]=2;"})rejected(input,"unknown directive accepted");
}

static void verify_axes(const std::vector<Species>& data) {
            // ASTRA List permits values after either parameter. This fixture
            // leaves only the first parameter variable and checks input order.
            DosOptions opts;opts.candidates={"N2"};opts.t_min=500;opts.t_max=1500;
            const auto one=execute_dos(parse_dos("<Noion>P=.1,T=1000,[N]=2;"),opts,data);
            check(one.status=="complete" && one.points[0].output,"first-axis reference");
            const auto& ref=*std::get<SingleSnapshot>(one.points[0].output->snapshot->result).tp_result;
            const auto second=execute_dos(parse_dos("<Noion>P=.1,T=1200,[N]=2;"),opts,data);
            const auto& ref2=*std::get<SingleSnapshot>(second.points[0].output->snapshot->result).tp_result;
            const auto number=[](double x){std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<x;return o.str();};
            const auto h1=number(ref.properties.enthalpy_J/1000),h2=number(ref2.properties.enthalpy_J/1000);
            const auto volume=number(ref.properties.ideal_gas_volume_m3);
            const auto u1=number((ref.properties.enthalpy_J-ref.pressure_Pa*ref.properties.ideal_gas_volume_m3)/1000);
            const auto u2=number((ref2.properties.enthalpy_J-ref2.pressure_Pa*ref2.properties.ideal_gas_volume_m3)/1000);
            const auto series=[&](const std::string& source,const std::string& axis) {
                const auto job=parse_dos(source);const auto result=execute_dos(job,opts,data);
                check(job.axis==axis && job.values.size()==2 && result.status=="complete" && result.points.size()==2,"first-axis " + axis);
                const auto out=parse(dos_json(result));
                for(size_t i=0;i<2;++i) {
                    check(result.points[i].value && *result.points[i].value==job.values[i],"first-axis value/order " + axis);
                    const auto& point=out.object.at("points").array[i].object;
                    check(point.at("parameter").text==axis && point.at("value").number==job.values[i],"first-axis JSON " + axis);
                }
                check(dos_report(result).find("  "+axis+" = ")!=std::string::npos,"first-axis report " + axis);
                return result;
            };
            const auto p=series("<Noion>P=.2,.1,T=1000,[N]=2;","P");
            near(std::get<SingleSnapshot>(p.points[0].output->snapshot->result).tp_result->pressure_Pa,200000,1e-6,"first P result");
            const auto t=series("<Noion>T=1000,1200,P=.1,[N]=2;","T");
            near(std::get<SingleSnapshot>(t.points[1].output->snapshot->result).tp_result->temperature_K,1200,1e-9,"first T result");
            const auto i=series("<Noion>I="+h1+","+h2+",P=.1,[N]=2;","I");
            near(std::get<SingleSnapshot>(i.points[1].output->snapshot->result).hp_result->tp_result.temperature_K,1200,.01,"first I result");
            const auto v=series("<Noion>V="+volume+","+number(2*ref.properties.ideal_gas_volume_m3)+",T=1000,[N]=2;","V");
            near(std::get<SingleSnapshot>(v.points[1].output->snapshot->result).tp_result->pressure_Pa,50000,.01,"first V result");
            const auto u=series("<Noion>U="+u1+","+u2+",V="+volume+",[N]=2;","U");
            near(u.points[1].uv_result->tv_result.temperature_K,1200,.01,"first U result");
            const auto technical=parse_dos("<Noion<InTE>P=1,2,T=1000,[N]=2;");
            near(technical.values[0],.0980665,1e-14,"first-axis pressure conversion");
            const auto tech_i=parse_dos("<Noion<InTE>I=1,2,P=1,[N]=2;");
            near(tech_i.values[1],8.368,1e-12,"first-axis enthalpy conversion");
            const auto tech_u=parse_dos("<Noion<InTE>U=-1,2,V=1,[N]=2;");
            near(tech_u.values[0],-4.184,1e-12,"first-axis internal energy conversion");
            const auto partial=execute_dos(parse_dos("<Noion>T=180,300,P=.1,[N]=2;"),opts,data);
            check(partial.status=="partial" && !partial.points[0].output && partial.points[1].output,"first-axis partial series");
            const auto auto_job=parse_dos("<Noion>T=200,300,P=.1,[H]=2,[O]=1;");
            const auto automatic=execute_dos(auto_job,DosOptions{},data);
            check(automatic.points.size()==2 && automatic.points[0].candidates==automatic_candidates(auto_job.elements,200,200,false,data) &&
                  automatic.points[1].candidates==automatic_candidates(auto_job.elements,300,300,false,data),"first temperature auto candidates per point");
            check(std::find(automatic.points[0].candidates.begin(),automatic.points[0].candidates.end(),"H2O2")==automatic.points[0].candidates.end() &&
                  std::find(automatic.points[1].candidates.begin(),automatic.points[1].candidates.end(),"H2O2")!=automatic.points[1].candidates.end(),"first temperature candidate range");
            const auto matrix=[&](const std::string& source,const std::string& a,const std::string& b) {
                const auto job=parse_dos(source);const auto result=execute_dos(job,opts,data);
                check(job.axis==a && job.axis2==b && job.values.size()==2 && job.values2.size()==2 &&
                      result.status=="complete" && result.points.size()==4,"two-axis "+a+"/"+b);
                const auto json_result=parse(dos_json(result));
                for(size_t n=0;n<4;++n) {
                    const auto& point=json_result.object.at("points").array[n].object;
                    check(point.at("parameter").type=='n' && point.at("value").type=='n',"two-axis legacy scalar fields");
                    const auto& coords=point.at("parameters").object;
                    near(coords.at(a).number,job.values[n/2],1e-10,"two-axis outer ordering");
                    near(coords.at(b).number,job.values2[n%2],1e-10,"two-axis inner ordering");
                    check(point.at("status").text=="ok","two-axis point status");
                    const auto separate=execute_dos(parse_dos("<Noion>"+a+"="+number(job.values[n/2])+","+b+"="+number(job.values2[n%2])+",[N]=2;"),opts,data);
                    check(separate.status=="complete" && separate.points.size()==1,"two-axis independent single point");
                    const auto state_of=[](const DosPoint& p)->const Result& {
                        if(p.uv_result)return p.uv_result->tv_result;
                        const auto& state=std::get<SingleSnapshot>(p.output->snapshot->result);
                        return state.hp_result?state.hp_result->tp_result:*state.tp_result;
                    };
                    const auto& actual=state_of(result.points[n]);const auto& reference=state_of(separate.points[0]);
                    near(actual.temperature_K,reference.temperature_K,1e-7,"two-axis single T");
                    near(actual.pressure_Pa,reference.pressure_Pa,1e-6,"two-axis single P");
                    near(actual.properties.enthalpy_J,reference.properties.enthalpy_J,1e-5,"two-axis single H");
                    near(actual.properties.ideal_gas_volume_m3,reference.properties.ideal_gas_volume_m3,1e-8,"two-axis single V");
                    check(actual.amounts.size()==reference.amounts.size(),"two-axis single species count");
                    for(size_t k=0;k<actual.amounts.size();++k) {
                        check(actual.amounts[k].name==reference.amounts[k].name && actual.amounts[k].condensed==reference.amounts[k].condensed,"two-axis single species identity");
                        near(actual.amounts[k].moles,reference.amounts[k].moles,1e-9,"two-axis single species amount");
                    }
                }
                const auto report=dos_report(result);
                check(report.find("  "+a+" = ")!=std::string::npos && report.find("  "+b+" = ")!=std::string::npos,"two-axis report coordinates");
                return result;
            };
            const auto pt_matrix=matrix("<Noion>P=.2,.1,T=1000,1200,[N]=2;","P","T");
            near(std::get<SingleSnapshot>(pt_matrix.points[3].output->snapshot->result).tp_result->temperature_K,1200,1e-9,"matrix TP T");
            near(std::get<SingleSnapshot>(pt_matrix.points[3].output->snapshot->result).tp_result->pressure_Pa,100000,1e-6,"matrix TP P");
            matrix("<Noion>T=1000,1200,P=.2,.1,[N]=2;","T","P");
            matrix("<Noion>P=.1,.2,I="+h1+","+h2+",[N]=2;","P","I");
            matrix("<Noion>I="+h1+","+h2+",P=.1,.2,[N]=2;","I","P");
            const auto volumes=volume+","+number(2*ref.properties.ideal_gas_volume_m3);
            matrix("<Noion>V="+volumes+",T=1000,1200,[N]=2;","V","T");
            matrix("<Noion>T=1000,1200,V="+volumes+",[N]=2;","T","V");
            matrix("<Noion>V="+volumes+",U="+u1+","+u2+",[N]=2;","V","U");
            matrix("<Noion>U="+u1+","+u2+",V="+volumes+",[N]=2;","U","V");
            const auto partial_matrix=execute_dos(parse_dos("<Noion>P=.1,.2,T=180,300,[N]=2;"),opts,data);
            check(partial_matrix.status=="partial" && partial_matrix.points.size()==4,"two-axis partial status");
            const auto partial_json=parse(dos_json(partial_matrix));
            for(size_t n=0;n<4;++n) {
                const auto& point=partial_json.object.at("points").array[n].object;
                check(point.at("parameters").object.count("P") && point.at("parameters").object.count("T"),"failed two-axis point coordinates");
                check(point.at("status").text==(n%2?"ok":"error"),"two-axis partial point order");
            }
            const auto te=parse_dos("<Noion<InTE<PrTE>P=1,2,T=1000,1200,[N]=2;");
            near(te.values[0],.0980665,1e-14,"matrix technical P first");
            const auto te_result=execute_dos(te,opts,data);const auto te_report=dos_report(te_result);
            check(te_report.find("P = 1 кгс/см²  T = 1000")!=std::string::npos,"matrix technical report units");
            const auto te_reverse=parse_dos("<Noion<InTE>I=1,2,P=3,4,[N]=2;");
            near(te_reverse.values[0],4.184,1e-12,"matrix technical I first");
            near(te_reverse.values2[1],.392266,1e-12,"matrix technical P second");
            rejected("<Noion>P=.1,.2,T=1000,-1,[N]=2;","matrix invalid second T");
            rejected("<Noion>P=.1,-.2,T=1000,1200,[N]=2;","matrix invalid first P");
            const auto pi=parse_dos("<Noion>P=.1,.2,I=1,2,(100%N2[0]);");
            const auto vu=parse_dos("<Noion>V=1,2,U=1,2,(100%N2[0]);");
            check(pi.axis=="P" && pi.values==std::vector<double>({.1,.2}) && pi.axis2.empty() &&
                  pi.energy_series_override && pi.energy_series_override->effective_value_kJ_kg==0,
                  "component enthalpy override lost the pressure axis");
            check(vu.axis=="V" && vu.values==std::vector<double>({1,2}) && vu.axis2.empty() &&
                  vu.energy_series_override && vu.energy_series_override->effective_value_kJ_kg==0,
                  "component energy override lost the volume axis");
            rejected("<Noion>P=.1,.2,I=1,1e308,(100%N2[0]);","discarded enthalpy must still be representable");
            std::string many="<Noion>P=1";for(int n=1;n<16;++n)many+=","+std::to_string(n+1);many+=",T=1000";
            for(int n=1;n<16;++n)many+=","+std::to_string(1000+n);many+=",[N]=2;";
            check(parse_dos(many).values.size()==16 && parse_dos(many).values2.size()==16,"matrix 256-point limit");
            many.insert(many.find(",[N]"),",1016");rejected(many,"matrix above 256 points");
            rejected("<Noion<Step>P=.1,.2,T=1000,[N]=2;","Step must describe second axis");
            const auto step=parse_dos("<Noion<Step>P=.1,T=1000,100,1200,[N]=2;");
            check(step.axis=="T" && step.values.size()==3 && step.values[1]==1100,"Step second axis regression");

}

static void verify_element_composition_series(const std::vector<Species>& data) {
    const std::string prefix="<Noion>P=.1,T=1000,";
    const std::string feed=prefix+"[He]=N0,[Ar]=N1,";
    const auto series=parse_dos(feed+"N0=1,2,N1=1,1;");
    const auto run=execute_dos(series,{},data);
    check(series.composition_points.size()==2 && run.status=="complete" && run.points.size()==2,
          "elemental N series must yield two states");
    const auto he=*element_index("He"),ar=*element_index("Ar");
    const auto state=[](const DosPoint& point) -> const Result& {
        return std::get<SingleSnapshot>(point.output.value().snapshot.value().result).tp_result.value();
    };
    for(size_t i=0;i<2;++i) {
        const auto single=parse_dos(prefix+"[He]="+std::to_string(i+1)+",[Ar]=1;");
        const auto reference=execute_dos(single,{},data);
        const auto& row=series.composition_points[i];
        check(row.variables[0]==static_cast<double>(i+1) && row.variables[1]==1 && row.elements && row.components.empty() &&
              !row.percentage_sum_available && run.points[i].composition_index==i,"elemental N row metadata");
        const auto& inventory=*row.elements;
        near(inventory[he]*4.002602+inventory[ar]*39.948,1000,1e-9,"elemental N row mass in grams");
        for(const auto e:{he,ar})
            near(inventory[e],single.elements[e],1e-12,"elemental N inventory differs from single input");
        near(state(run.points[i]).properties.ideal_gas_volume_m3,
             state(reference.points.at(0)).properties.ideal_gas_volume_m3,1e-10,"elemental N volume differs from single input");
    }
    const auto shorter=parse_dos(feed+"N0=1,2,N1=1,1,7;");
    check(shorter.warnings.size()>series.warnings.size() && shorter.composition_points.size()==2 &&
          shorter.composition_points.back().elements==series.composition_points.back().elements,
          "longer second elemental N column must end at the last complete row with a warning");
    const auto one=parse_dos("<Noion>V=1,T=1000,1500,[He]=N7,[Ar]=1,N7=2;");
    const auto constant=execute_dos(one,{},data);
    check(one.composition_points.size()==1 && one.composition_points[0].elements==series.composition_points[1].elements &&
          constant.status=="complete" && constant.points.size()==2 && constant.points[1].composition_index==0 &&
          parse(dos_json(constant)).object.at("input").object.at("composition_varies_by_point").type=='f',
          "singleton elemental N must keep the same composition across the temperature list");
    rejected(prefix+"[He]=N0;","undeclared elemental N");
    rejected(feed+"N0=1,2;","missing second elemental N column");
}

static void verify_zero_mass_portions() {
    for(const std::string mode:{"<Noion>","<Ion>",""}) {
        const auto prefix=mode+"V=1,T=1000,";
        const auto pure=parse_dos(prefix+"(100%Ar);");
        const auto indexed=parse_dos(prefix+"(0%Ar11),(100%Ar);");
        check(indexed.elements==pure.elements && indexed.components.size()==2 &&
              indexed.components.front().formula=="Ar11" && indexed.components.front().normalized_percent==0,
              "zero portion with a different atomic index");
        for(const std::string state:{"P=.1,T=3000","V=1,T=3000","P=.1,I=3000","V=1,U=1500",
                                     "P=.1,S=12.4","V=1,S=11.15"}) {
            const auto start=mode+state+",";
            const auto isolated=parse_dos(start+"(0%He),(100%Ar);");
            check(isolated.elements==pure.elements && isolated.ionized==(mode!="<Noion>") &&
                  isolated.components.size()==2 && isolated.components.front().formula=="He" &&
                  isolated.components.front().normalized_percent==0,"isolated zero portion changed "+start);
            check(parse_dos(start+"(0%He),(0%He),(100%Ar);").elements==pure.elements,
                  "repeated zero portions changed "+start);
            rejected(start+"(0%He),(0%Ar);","zero total mass in "+start);
        }
        const auto hp=parse_dos(mode+"P=.1,I=1000,(0%Ar),(100%Ar[800]);");
        const auto uv=parse_dos(mode+"V=1,U=800,(0%Ar),(100%Ar[600]);");
        near(hp.enthalpy_kJ_kg,1000,0,"missing zero-portion enthalpy must retain input I");
        near(uv.internal_energy_kJ_kg,800,0,"missing zero-portion energy must retain input U");
        for(const auto* job:{&hp,&uv})
            check(job->elements==pure.elements && !job->energy_series_override && !job->warnings.empty() &&
                  job->warnings.back().find("incomplete")!=std::string::npos,"missing incomplete energy warning");
        check(parse_dos(prefix+"(0%He1),(0%HE),(100%Ar);").elements==pure.elements,
              "two differently spelled zero portions changed the argon inventory");
        for(const std::string amounts:{"20,30","20,0"}) {
            const auto feed="(N0%He),(80%Ar),N0="+amounts+";";
            const auto control=parse_dos(prefix+feed);
            for(const std::string formula:{"He","He1","He2Ar3"}) {
                const auto series=parse_dos(prefix+"(0%"+formula+"),"+feed);
                check(series.composition_points.size()==2 && series.ionized==(mode!="<Noion>"),
                      "zero portion changed N series length or ion mode");
                for(size_t i=0;i<2;++i) {
                    const auto& row=series.composition_points[i];
                    const auto& expected=control.composition_points.at(i);
                    check(row.elements && row.elements==expected.elements && row.variables==expected.variables &&
                          row.percentage_sum==expected.percentage_sum && row.components.size()==3 &&
                          row.components.front().formula==formula && row.components.front().normalized_percent==0,
                          "zero portion changed an N composition");
                }
                if(amounts=="20,0")
                    check(series.composition_points.back().elements==pure.elements,
                          "zero portion introduced helium into a pure argon row");
            }
        }
    }
}

static void verify_manual_mass_columns() {
    // INSTR.DOC, section 4.3.2: sparse N indices, a trailing decimal
    // point in C23. and a second mass total below 100.
    const std::string prefix="<Noion>P=.1,T=1000,";
    const auto series=parse_dos(prefix+"(N5%N1H4ClO4[-588.7]),\r\n"
        "(21.32%Al[0]),(N2%C23.H48O4[-81.5]),\r\nN5 = 61.7, 62.5,\r\nN2 = 16.98, 15;");
    check(series.composition_points.size()==2,"manual N5/N2 series lost a composition");
    for(size_t i=0;i<2;++i) {
        const auto& row=series.composition_points[i];
        const auto single=parse_dos(prefix+(i==0 ?
            "(61.7%N1H4ClO4[-588.7]),(21.32%Al[0]),(16.98%C23H48O4[-81.5]);" :
            "(62.5%N1H4ClO4[-588.7]),(21.32%Al[0]),(15%C23H48O4[-81.5]);"));
        check(row.variables[5]==(i==0?61.7:62.5) && row.variables[2]==(i==0?16.98:15.) &&
              !row.variables[0] && row.percentage_sum_available && row.elements==single.elements,
              "manual N5/N2 series changed the individual composition");
        near(row.percentage_sum,i==0?100.:98.82,1e-12,"manual mass total before normalization");
        near(row.components.at(1).normalized_percent,2132./row.percentage_sum,1e-12,"constant mass normalization");
    }
}

static void verify_trace_mass_portions() {
    // The total rounds to 100 in both rows, but the oxygen inventories
    // are distinct. A small coefficient in a column must behave exactly
    // like the same value substituted into an individual input.
    const std::string prefix="<Noion>P=.1,T=2000,";
    const std::string feed="(99.99%Ar),(.01%H2O),";
    const std::string variable="(N0%O2),N0=1e-15,2e-15;";
    const auto series=parse_dos(prefix+feed+variable);
    const auto reordered=parse_dos(prefix+"(.01%H2O),(N0%O2),(99.99%Ar),N0=1e-15,2e-15;");
    for(size_t i=0;i<2;++i) {
        const auto single=parse_dos(prefix+feed+(i==0?"(1e-15%O2);":"(2e-15%O2);"));
        const auto& row=series.composition_points.at(i);
        check(row.elements && row.elements==single.elements &&
              row.elements==reordered.composition_points.at(i).elements &&
              row.components.back().normalized_percent==single.components.back().normalized_percent,
              "trace mass input changed between an N row and a single input");
    }
    const auto oxygen=*element_index("O");
    check(series.composition_points[0].elements->at(oxygen)<series.composition_points[1].elements->at(oxygen),
          "trace oxygen contribution lost");
    const auto lost=parse_dos(prefix+"(100%O2),(N0%O2),N0=1e-15,1;");
    check(!lost.composition_points.at(0).elements &&
          lost.composition_points.at(0).error.find("elemental contribution")!=std::string::npos &&
          lost.composition_points.at(1).elements,"lost elemental contribution must fail only its row");
}

static void verify_he_ar_composition_grid(const std::vector<Species>& data) {
    const std::string mixture = ",(N0%He),(N1%Ar),N0=20,50,N1=80,50;";
    const std::string prefix="<Noion>P=.1,T=2000,(N0%He),(N1%Ar),";
    const auto repeated=parse_dos(prefix+"N0=20,20,N1=80,n0=40,N1=80,60;");
    const auto reference=parse_dos(prefix+"N0=20,20,40,N1=80,80,60;");
    check(repeated.composition_points.size()==3,"duplicate N row lost");
    for(size_t i=0;i<3;++i) {
        const auto& row=repeated.composition_points[i];
        check(row.variables==reference.composition_points[i].variables &&
              row.elements==reference.composition_points[i].elements,"interleaved N assignments lost row order");
    }
    const auto shorter=parse_dos(prefix+"N0=20,N1=80,N0=40;");
    check(shorter.composition_points.size()==1 &&
          shorter.composition_points.front().elements==reference.composition_points.front().elements &&
          shorter.warnings.size()>reference.warnings.size(),"unequal mass columns must retain only complete rows with a warning");
    rejected(prefix+"N0=20,N1=80,N0=-1,N1=50;","negative N continuation");
    const std::string column="N0=1,2,3,4,5,6,7,8,9,10,N0=11,12,13,14,15,16,17,18,19,20";
    const std::string tail=",(N0%He),(80%Ar),"+column;
    for(const std::string pair:{"PT","VT","PI","VU","PS","VS"}) {
        const std::string axes=std::string("<Noion>")+pair[0]+"=.1,.2,.3,.4,.5,.6,.7,.8,.9,1,"+
            pair[1]+"=1000,1200,1400,1600,1800,2000,2200,2400,2600,2800";
        const auto grid=parse_dos(axes+tail+";");
        check(grid.composition_points.size()==20 && grid.values.size()==10 && grid.values2.size()==10,
              "incomplete 20 by 10 by 10 DOS grid");
        rejected(axes+tail+",N0=21;","N continuation exceeded 20 values");
        rejected(axes+",3000"+tail+";","large grid exceeded ten values on an axis");
        if(pair=="PT") {
            const auto result=execute_dos(grid,{},data);
            check(result.points.size()==2000 && result.status=="complete","2000-point grid did not execute");
            for(size_t i=0;i<result.points.size();++i) {
                const auto& point=result.points[i];
                check(point.output && point.output->snapshot && point.composition_index==i/100,
                      "large grid composition order");
                const auto& snapshot=std::get<SingleSnapshot>(point.output->snapshot->result);
                check(snapshot.tp_result && snapshot.request.tp.element_moles==grid.composition_points[i/100].elements,
                      "large grid inventory order");
                const auto& tp=*snapshot.tp_result;
                near(tp.pressure_Pa,grid.values[(i/10)%10]*1e6,1.e-6,"large grid pressure");
                near(tp.temperature_K,grid.values2[i%10],1.e-6,"large grid temperature");
            }
        }
    }
    const auto rejects_job = [&](const DosJob& job, const std::string& reason) {
        try { (void)execute_dos(job, {}, data); }
        catch (const std::runtime_error&) { return; }
        throw std::runtime_error("N grid direct API accepted " + reason);
    };
    for (const std::string mode : {"<Noion>", "<Ion>", ""})
    for (const std::string pair : {"PT", "VT", "PI", "VU", "PS", "VS"}) {
        std::string states = mode + pair[0] + "=1,2,3,4,5,6,7,8," + pair[1] + "=1000";
        for (int i = 1; i < 16; ++i) states += "," + std::to_string(1000+i);
        auto limit = parse_dos(states + mixture);
        check(limit.ionized == (mode!="<Noion>") && limit.composition_points.size() == 2 &&
              limit.values.size() == 8 && limit.values2.size() == 16,
              "N grid parser changed the 256-point grid");
        rejected(states + ",1016" + mixture, "N grid parser exceeded 256 points");
        limit.values2.push_back(1016);
        rejects_job(limit, "a 272-point grid");
    }
    const std::string helium = "He,300,2000,40,5,0,0,0,0,0,0;";
    auto with_catalog = parse_dos("<Noion<Incomp>P=.1,.2,T=1000,1500" + mixture + helium + "END");
    with_catalog.values.resize(65, .1); // 2 compositions x 65 pressures x 2 temperatures
    rejects_job(with_catalog, "an oversized grid with a user catalog");

    // A zero-sum N mixture has no inventory, even when the next valid mixture
    // in the same file has a complete catalog and a different set of elements.
    const auto invalid_first = parse_dos("<Noion<Inbibl>P=.1,T=1000,(N0%He),(N1%Ar),N0=0,30,N1=0,70;" +
                                         helium + "Ar,300,2000,50,5,0,0,0,0,0,0;ENDEND");
    const auto result = execute_dos(invalid_first, {}, data);
    check(result.points.size() == 2 && !result.points[0].output && !result.points[0].input_elements &&
          !result.points[0].error.empty(), "invalid N point received a fabricated inventory");
    check(result.points[1].output && result.points[1].input_elements &&
          result.points[1].input_elements == invalid_first.composition_points[1].elements &&
          result.points[1].astra_intervals.size() == 2, "valid N point lost its inventory or source intervals");

    auto volume = parse_dos("<Noion>T=1000,1500,V=1,2" + mixture);
    volume.tv = false;
    rejects_job(volume, "a V axis in pressure mode");
    volume.tv = true;
    volume.values2[1] = 0;
    rejects_job(volume, "a zero volume coordinate");
    const auto replaced=parse_dos("<Noion>I=1000,1500,P=.1,.2,(N0%He[900]),(N1%Ar[800]),N0=20,50,N1=80,50;");
    check(replaced.axis=="P" && replaced.axis2.empty() && replaced.values.size()==2 &&
          replaced.energy_series_override && !replaced.energy_series_override->effective_value_kJ_kg &&
          replaced.composition_points.size()==2 && replaced.composition_points[0].energy_kJ_kg==820 &&
          replaced.composition_points[1].energy_kJ_kg==850,"energy target must be set per composition");
    auto tampered=replaced;
    tampered.composition_points.back().energy_kJ_kg=820;
    rejects_job(tampered,"a mismatched N mixture energy");
    tampered=replaced;
    tampered.axis="V";
    rejects_job(tampered,"a V axis in an enthalpy override");
    tampered=replaced;
    tampered.energy_series_override->effective_value_kJ_kg=820;
    rejects_job(tampered,"a single energy applied across an N mixture grid");
    // In the Xe/Ar DOS cases, DEL and FIX both preserve repeated mass
    // portions. Without an N series, bracketed He is added before normalization.
    for(const std::string state:{"<Noion>P=.1,T=1500,","<Noion>V=1,T=1500,"})
    for(const std::string constraint:{",DEL=Xe2;",",FIX=Xe2-.01;"}) {
        const auto whole=parse_dos(state+"(50%Xe),(50%Ar)"+constraint);
        const auto split=parse_dos(state+"(20%Xe),(30%Xe),(50%Ar)"+constraint);
        check(split.components.size()==3 && split.components[0].original_percent==20 &&
              split.components[1].original_percent==30 && split.components[2].original_percent==50,
              "DEL/FIX merged distinct input portions");
        for(size_t i=0;i<element_count;++i)
            near(split.elements[i],whole.elements[i],1e-12,"DEL/FIX repeated Xe inventory");
        const auto mixed=parse_dos(state+"[He]=1,(50%Xe),(50%Ar)"+constraint);
        const double mass=1.004002602;
        near(mixed.mixed_input_mass_kg.value(),mass,1e-12,"DEL/FIX mixed mass");
        near(mixed.elements[*element_index("He")],1/mass,1e-12,"DEL/FIX lost bracketed He");
        for(const auto* symbol:{"Xe","Ar"}) {
            const auto i=*element_index(symbol);
            near(mixed.elements[i],whole.elements[i]/mass,1e-12,"DEL/FIX mixed normalization");
        }
        for(const auto* job:{&mixed,&split}) {
            if(constraint==",DEL=Xe2;")
                check(job->exclusions.at(0).source_name=="Xe2","lost DEL for mixed or repeated portions");
            else check(job->fixed_species.at(0).source_name=="Xe2","lost FIX for mixed or repeated portions");
        }
    }

    for(const std::string feed:{"(40%Ar),(60%Ar)","[He]=1,(100%Ar)","(40%Ar),(N0%Ar),N0=20,60"}) {
        const auto src="<Ion>P=.1,T=1000,"+feed;
        const auto control=parse_dos(src+";");
        const auto constrained=parse_dos(src+",DEL=e-;");
        check(constrained.elements==control.elements && constrained.components.size()==control.components.size() &&
              constrained.mixed_element_moles==control.mixed_element_moles &&
              constrained.composition_points.size()==control.composition_points.size(),
              "electron exclusion changed the feed");
    }

    // Product constraints must preserve the N feed, including literal zero portions.
    for(const std::string state:{"<Noion>P=.1,T=1500,2500,","<Noion>V=1,T=1500,2500,"})
    for(const std::string feed:{"[Xe]=1,(N0%Xe),(N1%Ar),N0=50,52,N1=50,48",
                                "(5%Xe),(N0%Xe),(N1%Ar),N0=45,47,N1=50,48",
                                "(5%Xe),(N0%Xe),(50%Ar),N0=45,0",
                                "(0%Xe),(N0%Xe),(50%Ar),N0=50,52",
                                "(0%Ar),(50%Xe),(N0%Ar),N0=50,0"}) {
        const auto control=parse_dos(state+feed+";");
        for(const std::string constraint:{",DEL=Xe2;",",FIX=Xe2-.01;"}) {
            const auto job=parse_dos(state+feed+constraint);
            check(job.composition_points.size()==2 && job.axis=="T" && job.values==control.values &&
                  job.mixed_element_moles==control.mixed_element_moles &&
                  job.exclusions.size()+job.fixed_species.size()==1,"constrained Xe/Ar N input");
            for(size_t i=0;i<2;++i) {
                const auto& row=job.composition_points[i];
                const auto& expected=control.composition_points.at(i);
                check(row.elements && row.elements==expected.elements && row.variables==expected.variables &&
                      row.mixed_input_mass_kg==expected.mixed_input_mass_kg &&
                      row.components.size()==expected.components.size(),"constrained Xe/Ar N inventory");
                for(size_t k=0;k<row.components.size();++k)
                    check(row.components[k].original_percent==expected.components[k].original_percent,
                          "constrained Xe/Ar N portions");
            }
        }
    }
    const auto missing_xe=parse_dos("<Noion>P=.1,T=1500,[Xe]=1,(N0%Xe),(50%Ar),N0=50,0,DEL=Xe2;");
    check(missing_xe.composition_points.size()==2 && missing_xe.composition_points[0].elements==
          parse_dos("<Noion>P=.1,T=1500,(50%Xe),(50%Ar);").elements &&
          !missing_xe.composition_points[1].elements &&
          missing_xe.composition_points[1].error.find("Xe")!=std::string::npos,
          "bracketed Xe must not replace a missing mass contribution in an N row");
    rejected("<Noion>P=.1,T=1500,[Xe]=N0,(50%Ar),N0=50,0,DEL=Xe2;","mixed molar N with DEL");

    // ASTRA's Xe/Ar cases use the same two targets with a list or a
    // progression, irrespective of how the dimer is constrained.
    const std::string xe=",(N0%Xe[360]),(N1%Ar[600]),N0=20,50,N1=80,50,";
    for(const std::string constraint:{"DEL=Xe2;","FIX=Xe2-.5;"}) {
        for(const std::string pair:{"PI","VU"}) {
            const auto coordinate=pair.substr(0,1),energy=pair.substr(1);
            for(const std::string input:{"<Noion>"+coordinate+"=1,2,"+energy+"=650,700",
                                         "<Noion<Step>"+coordinate+"=1,2,"+energy+"=700,50,800",
                                         "<Noion<Step>"+energy+"=650,700,"+coordinate+"=1,1,2"}) {
                const auto job=parse_dos(input+xe+constraint);
                check(job.axis==coordinate && job.values==std::vector<double>({1,2}) && job.axis2.empty() &&
                      job.energy_series_override && job.energy_series_override->axis==energy &&
                      !job.energy_series_override->effective_value_kJ_kg && job.composition_points.size()==2 &&
                      job.composition_points[0].energy_kJ_kg==552 && job.composition_points[1].energy_kJ_kg==480 &&
                      job.exclusions.size()+job.fixed_species.size()==1,"constrained Xe/Ar component energy");
            }
        }
    }
    const auto long_replaced=parse_dos("<Noion<InTE<Step>P=1,2,I=5,-.01,.01"+xe+"DEL=Xe2;");
    const auto& requested=long_replaced.energy_series_override.value().requested_values_kJ_kg;
    check(requested.size()==500 && requested.front()==5*4.184 && requested.back()==.01*4.184,
          "replaced technical energy progression lost its endpoint");
    rejected("<Noion<Step>P=1,2,I=5,-.01,0"+xe+"DEL=Xe2;","replaced Step exceeded full N grid");
    const auto reverse=parse_dos("<Noion<Step>U=650,700,V=1,1,500"+xe+"FIX=Xe2-.5;");
    check(reverse.values.size()==500 && reverse.values.back()==500,"Step volume after replaced energy");
    rejected("<Noion<Step>U=650,700,V=1,1,501"+xe+"FIX=Xe2-.5;","Step exceeded original energy grid");
    auto modified=parse_dos("<Noion<Step>P=.1,I=1,1,2000,(100%N2[300]);");
    check(prepare_dos_segment_inputs(modified,data).size()==1,"2000 replaced energies must yield one target");
    modified.energy_series_override.value().requested_values_kJ_kg.at(100)=102;
    rejects_job(modified,"modified long Step energy metadata");
    modified.step.reset();
    rejects_job(modified,"oversized energy metadata without a Step");
    for (const auto* input : {"<Noion>P=.1,.2,I=-100,0", "<Noion>V=1,2,U=-100,0"}) {
        const auto energy = parse_dos(input + mixture);
        check(energy.values2 == std::vector<double>({-100,0}), "N energy axis must allow negative and zero values");
        auto invalid = energy;
        invalid.values2.back() = (std::numeric_limits<double>::max)();
        rejects_job(invalid, "energy overflowing in joules");
        invalid = energy;
        invalid.axis2 = "T";
        rejects_job(invalid, "temperature in place of energy");
        invalid = energy;
        invalid.ionized = true;
        check(supports_dos_composition_grid(invalid), "ionized grid lost nonpositive energy coordinates");
        invalid = energy;
        invalid.hp = invalid.uv = true;
        rejects_job(invalid, "both energy modes");
    }
    const auto grid = parse_dos("<Noion>P=.1,.2,T=1000,1500" + mixture);
    for (const std::string axis : {"", "P", "V", "unknown"}) {
        auto invalid = grid;
        invalid.axis2 = axis;
        rejects_job(invalid, "second axis '" + axis + "'");
    }
    auto invalid = grid;
    invalid.values2.clear();
    rejects_job(invalid, "an empty T axis");
    invalid = grid;
    invalid.values2[1] = -1;
    rejects_job(invalid, "a negative T coordinate");
    invalid = grid;
    invalid.values[1] = (std::numeric_limits<double>::max)();
    rejects_job(invalid, "a pressure that overflows on conversion to Pa");

    auto token = std::make_shared<CancellationState>();
    unsigned calls = 0;
    CommandSolvers solvers{[&](const Request& request, const std::vector<Species>& species) {
        if (++calls == 2) {
            token->cancel();
            throw CalculationCancelled(CalculationCancelled::Reason::cancelled);
        }
        return solve(request, species);
    }, solve_hp};
    const auto cancelled = execute_dos(grid, {}, data, solvers, token);
    check(cancelled.points.size() == 8 && cancelled.points.front().output, "N/P/T lost the completed point");
    for (size_t i = 0; i < cancelled.points.size(); ++i) {
        const auto& point = cancelled.points[i];
        check(point.composition_index == i/4 && point.value == grid.values[i%4/2] &&
              point.value2 == grid.values2[i%2], "N/P/T lost coordinates on cancellation");
        if (i) check(!point.output && point.error == "Calculation cancelled", "N/P/T cancellation published a result");
    }
}

static void verify_repeated_state_axes() {
    for (const std::string pair : {"PT","TP","VT","TV","PI","IP","VU","UV","PS","SP","VS","SV"}) {
        const auto matrix=parse_dos(std::string("<Noion<List>")+pair[0]+"=1,1,2,2,"+pair[1]+"=1000,1000,1500,1500,[He]=1;");
        check(matrix.axis==pair.substr(0,1) && matrix.values==std::vector<double>({1,2}) &&
              matrix.axis2==pair.substr(1) && matrix.values2==std::vector<double>({1000,1500}),
              "List must collapse consecutive duplicate coordinates on either axis");
        const auto first=pair.substr(0,1),second=pair.substr(1);
        const auto alternating=parse_dos("<Noion<List>"+first+"=1,"+second+"=1000,"+
                                         first+"=1,2,2,"+second+"=1000,1500,1500,[He]=1;");
        check(alternating.axis==matrix.axis && alternating.values==matrix.values &&
              alternating.axis2==matrix.axis2 && alternating.values2==matrix.values2,
              "interleaved assignments changed the "+pair+" grid");
    }
    const auto single=parse_dos("<Ion>P=.1,.1,.1,T=1000,1000,[He]=1;");
    check(single.axis.empty() && single.axis2.empty() && single.pressure_MPa==.1 && single.temperature_K==1000,
          "all-equal lists must produce a single point");
    const auto both=parse_dos("<Noion>P=.1,.1,.2,T=1000,1000,T=1000,1500,DEL=Ar,[He]=1;");
    check(both.values==std::vector<double>({.1,.2}) && both.values2==std::vector<double>({1000,1500}),
          "DEL or continued list changed duplicate handling");
    const auto step_grid=parse_dos("<Noion<Step>T=1000,1000,1500,P=.1,.1,.2,[He]=1;");
    check(step_grid.values==std::vector<double>({1000,1500}) && step_grid.values2==std::vector<double>({.1,.2}),
          "Step must collapse only the first list, preserving start and increment");
    const auto list=parse_dos("<Noion>P=.1,T=1500,1250,(100%H2O),VAR=series,T=1000;");
    check(list.axis=="T" && list.values==std::vector<double>({1500,1250,1000}),"repeated temperature extends its list");
    const auto grid=parse_dos("<Noion>P=.1,.2,T=1000,T=1500,[He]=1;");
    check(grid.axis=="P" && grid.values==std::vector<double>({.1,.2}) &&
          grid.axis2=="T" && grid.values2==std::vector<double>({1000,1500}),"repeated second axis preserves grid order");
    const auto step=parse_dos("<Noion<Step>T=1000,P=.1,P=.1,P=.3,[He]=1;");
    check(step.axis=="P" && step.values==std::vector<double>({.1,.2,.3}),"equal Step start and increment remain distinct");
    const auto repeat=parse_dos("<Noion>P=.1,T=1000,T=1000,1200,T=1000,[He]=1;");
    check(repeat.values==std::vector<double>({1000,1200,1000}),"adjacent repeated List values collapse without cycling");
    for(const auto* input:{"<Noion>T=1000,P=.1,T=1500,[He]=1;","<Noion>T=1000,T=1500,P=.1,[He]=1;"}) {
        const auto temperatures=parse_dos(input);
        check(temperatures.axis=="T" && temperatures.values==grid.values2 && temperatures.axis2.empty() &&
              temperatures.pressure_MPa==.1,"first temperature list lost its fixed pressure");
    }
    const auto pressures=parse_dos("<Noion>P=.1,P=.2,T=1000,[He]=1;");
    check(pressures.axis=="P" && pressures.values==grid.values && pressures.axis2.empty() &&
          pressures.temperature_K==1000,"repeated pressure before temperature");
    const auto ion=parse_dos("<Ion>P=.1,T=1000,T=1500,[He]=1;");
    check(ion.ionized && ion.axis=="T" && ion.values==grid.values2,"repeat in ionized job");
    const auto ion_first=parse_dos("<Ion>P=.1,T=1000,P=.2,[He]=1;");
    check(ion_first.ionized && ion_first.axis=="P" && ion_first.values==grid.values,"first pressure list with ions");
    const std::string neutral_argon=",(100%Ar),FIX=Ar-25.032542304996495,DEL=e-;";
    const auto excluded_electron=parse_dos("<Ion>P=.1,T=1000,P=.1,.2,T=1000,1500"+neutral_argon);
    check(excluded_electron.axis=="P" && excluded_electron.values==grid.values &&
          excluded_electron.axis2=="T" && excluded_electron.values2==grid.values2,
          "electron exclusion changed continued state lists");
    const auto excluded_step=parse_dos("<Ion<Step>T=1000,P=.1,P=.1,P=.3"+neutral_argon);
    check(excluded_step.axis=="P" && excluded_step.values==step.values,
          "electron exclusion changed continued Step");
    rejected("<Ion>P=.1,T=1000,P=0"+neutral_argon,"invalid continued pressure with DEL");
    const auto full_step=parse_dos("<Ion<Step>P=.1,P=.2,T=1000,1,1999"+neutral_argon);
    check(full_step.values.size()==2 && full_step.values2.size()==1000 &&
          !supports_constrained_bas(full_step),"electron DEL changed the Step limit or the catalog");
    rejected("<Ion<Step>P=.1,P=.2,T=1000,1,2000"+neutral_argon,"electron DEL exceeded Step limit");
    const auto fuel_first=parse_dos("<Noion>P=.1,T=1000,P=.2,FUEL=(H2),OX=(O2),ALPHA=1;");
    check(fuel_first.fuel_thermal_axis=="P" && fuel_first.fuel_thermal_values==grid.values,
          "repeated pressure for a fuel pair");
    const std::string fuel_mx=",FUEL=(K1Na),OX=(O2Ar),ALPHA=.1,.2,MX1=k*Na,k*K;";
    const auto mx_pressure=parse_dos("<Noion>P=.1,P=.2,T=1000,1000"+fuel_mx);
    check(mx_pressure.fuel_thermal_axis=="P" && mx_pressure.fuel_thermal_values==grid.values &&
          mx_pressure.fuel_points.size()==2,"continued pressure with ALPHA and MX");
    const auto mx_temperature=parse_dos("<Noion>P=.1,.1,T=1000,T=1500,T=1500,T=1000"+fuel_mx);
    check(mx_temperature.fuel_thermal_axis=="T" &&
          mx_temperature.fuel_thermal_values==std::vector<double>({1000,1500,1000}),
          "continued temperature with ALPHA and MX");
    const auto mx_step=parse_dos("<Noion<Step>T=1000,T=1000,P=.1,P=.1,P=.3"+fuel_mx);
    check(mx_step.fuel_thermal_axis=="P" && mx_step.fuel_thermal_values==step.values,
          "continued Step with ALPHA and MX");
    const auto combined=parse_dos("<Noion>P=.1,P=.2,T=1000,T=1500"+fuel_mx);
    check(combined.axis=="ALPHA" && combined.fuel_thermal_axis=="P" && combined.axis2=="T" &&
          combined.fuel_thermal_values==std::vector<double>({.1,.2}) &&
          combined.values2==std::vector<double>({1000,1500}) && combined.fuel_points.size()==2,
          "two independent axes with ALPHA and MX");
    rejected("<Noion>P=.1,P=0,T=1000"+fuel_mx,"nonpositive pressure with ALPHA and MX");
    for (const std::string header : {"<Noion<NoSol>", "<Noion>"}) {
        const std::string tail = header=="<Noion>" ? ",[Na]=1,[K]=1,MX1=k*Na,k*K;" : ",[He]=1;";
        const auto special=parse_dos(header+"P=.1,P=.2,T=1000,T=1500"+tail);
        check(special.axis=="P" && special.axis2=="T" && special.values==grid.values && special.values2==grid.values2,
              "continued MX or NoSol axes did not match ordinary lists");
        rejected(header+"P=.1,T=1000,P=0"+tail,"invalid continued pressure in a phase calculation");
        rejected(header+"P=.1,T=1000,T=-1"+tail,"invalid continued temperature in a phase calculation");
    }
    const auto shock_pressure=parse_dos("<Noion<Shock>P=.1,I=1,V=.1,P=.2,WS=8000,(100%N2);");
    check(shock_pressure.axis=="P" && shock_pressure.values==std::vector<double>({.1,.2}),"repeated shock pressure");
    rejected("<Noion<Shock>P=.3,I=1,V=.1,P=.2,PS=.2,(100%N2);","no valid repeated shock pressure");
    const auto volume=parse_dos("<Noion>T=1000,V=1,V=2,[He]=1;");
    check(volume.tv && volume.axis=="V" && volume.values==std::vector<double>({1,2}),"repeated volume");
    const auto thermal=parse_dos("<Noion>V=1,T=1500,1250,(100%H2O),VAR=series,T=1000;");
    check(thermal.tv && thermal.axis=="T" && thermal.values==list.values,"repeated temperature after volume");
    const auto energies=parse_dos("<Noion<InTE>P=1,2,I=-100,I=0,100,(100%Ar);");
    check(energies.hp && energies.axis=="P" && energies.axis2=="I" && energies.values2.size()==3,
          "technical enthalpy list");
    near(energies.values2.front(),-418.4,1e-10,"convert repeated I list exactly once");
    near(energies.values2.back(),418.4,1e-10,"convert final repeated I");
    for(const auto* input:{"<Noion>V=1,T=1000,V=2,[He]=1;","<Noion>V=1,V=2,T=1000,[He]=1;"}) {
        const auto volumes=parse_dos(input);
        check(volumes.tv && volumes.axis=="V" && volumes.values==volume.values && volumes.temperature_K==1000,
              "first volume list lost its fixed temperature");
    }
    rejected("<Noion>V=1,T=1000,V=0,[He]=1;","nonpositive continued first volume");
    rejected("<Noion>I=1000,P=.1,I=1e308,[He]=1;","continued first energy out of range");
    rejected("<Noion>V=1,U=1000,U=1e308,[He]=1;","repeated energy out of range");
    rejected("<Noion>V=1,T=1000,T=-1,[He]=1;","negative repeated temperature");
    const auto continued=parse_dos("<Noion>P=.1,I=1000,I=1500,DEL=Ar,(100%He);");
    check(continued.axis=="I" && continued.values==grid.values2 && continued.exclusions.size()==1,
          "repeated energy with exclusions");
    const auto del_t=parse_dos("<Noion>P=.1,T=1000,T=1500,DEL=O3,(100%H2O);");
    check(del_t.axis=="T" && del_t.values==grid.values2 && del_t.exclusions.size()==1,
          "repeated temperature with exclusions");
    const auto del_p=parse_dos("<Noion>P=.1,T=1000,P=.2,DEL=O3,(100%H2O);");
    check(del_p.axis=="P" && del_p.values==grid.values && del_p.exclusions.at(0).source_name=="O3",
          "repeated first pressure with exclusions");
    const auto fixed=parse_dos("<Noion>P=.1,.2,T=1500,FIX=Xe2-.01,(N0%Xe),(50%Ar),N0=50,P=.2,.1,N0=52;");
    check(fixed.axis=="P" && fixed.values==std::vector<double>({.1,.2,.1}) && fixed.fixed_species.size()==1 &&
          fixed.composition_points.size()==2 && fixed.composition_points[1].variables[0]==52,
          "interleaved first axis and N lists with FIX");
    for(std::string many:{"<Noion>P=.1,T=1000","<Noion>T=1000,P=.1"}) {
        for(int i=1;i<256;++i)many+=",T="+std::to_string(1000+i);
        check(parse_dos(many+",[He]=1;").values.size()==256,"combined axis accepts 256 values");
        rejected(many+",T=2000,[He]=1;","combined axis exceeds 256 values");
    }
}

static void verify_fuel_grid_limits(const std::vector<Species>& data) {
    const std::string pair=",FUEL=(H2),OX=(O2),ALPHA=";
    const std::string ten="1,2,3,4,5,6,7,8,9,10";
    const auto listed=parse_dos("<Noion>P="+ten+",T=1000,1100,1200,1300,1400,1500,1600,1700,1800,1900"+pair+ten+","+ten+";");
    check(listed.fuel_points.size()==20 && listed.fuel_thermal_values.size()==10 &&
          listed.values2.size()==10 && dos_composition_point_limit(listed)==2000,
          "ALPHA grid of twenty compositions and two ten-value lists");
    rejected("<Noion>P="+ten+",11,T="+ten+pair+"1,2,3;","ALPHA first list longer than ten");
    rejected("<Noion>P="+ten+",T="+ten+",11"+pair+"1,2,3;","ALPHA second list longer than ten");
    rejected("<Noion<Step>P="+ten+",11,T=1000,1,1024"+pair+"1;","long ALPHA Step with eleven first values");

    auto single=parse_dos("<Noion<Step>P=.1,T=300,1,2299"+pair+"1;");
    check(single.fuel_thermal_axis=="T" && single.fuel_thermal_values.size()==2000 &&
          single.fuel_thermal_values.back()==2299 && dos_composition_point_limit(single)==2000,
          "single ALPHA Step at 2000 points");
    rejected("<Noion<Step>P=.1,T=300,1,2300"+pair+"1;","ALPHA Step above 2000 points");
    for(const std::string constraint:{",DEL=H",",FIX=H2-.1"}) {
        const auto limit=parse_dos("<Ion<Step>V=1,2,T=1000,1,1499"+constraint+pair+"1,2;");
        check(limit.values2.size()==500 && limit.fuel_thermal_values.size()==2 &&
              limit.fuel_points.size()==2 && dos_composition_point_limit(limit)==2000,
              "constrained V,T ALPHA Step at 2000 points");
        const auto grid=parse_dos("<Noion>P=.1,.2,.3,T="+ten+constraint+pair+"1,2,3,4,5,6,7,8,9;");
        check(grid.fuel_points.size()==9 && grid.values2.size()==10 &&
              grid.fuel_thermal_values.size()==3 && dos_composition_point_limit(grid)==2000,
              "constrained P,T ALPHA grid of 270 points");
        rejected("<Noion<Step>P=.1,T=300,1,2300"+constraint+pair+"1;","constrained ALPHA Step above 2000");
        rejected("<Noion<Step>V=1,2,T=1000,1,1500"+constraint+pair+"1,2;","constrained ALPHA product above 2000");
        rejected("<Noion<Step>P=.1,I=300,1,556"+constraint+pair+"1;","inverse constrained ALPHA Step above 256");
    }
    auto nested=parse_dos("<Noion<InTE<Step>T=1200,P=5,-.01,T=1300,P=.01"+pair+"0,.5,1.5;");
    check(nested.values==std::vector<double>({.5,1.5}) && nested.fuel_thermal_axis=="T" &&
          nested.fuel_thermal_values.size()==2 && nested.axis2=="P" && nested.values2.size()==500 &&
          nested.values2.back()==.01*.0980665 && dos_composition_point_limit(nested)==2000,
          "descending technical Step with interleaved ALPHA axes");
    rejected("<Noion<Step>P=.1,.2,T=1000,1,1500"+pair+".5,1.5;","ALPHA Step product above 2000");

    const std::string energies=",FUEL=(H2[0]),OX=(O2[0]),ALPHA=.5,1.5;";
    auto hp=parse_dos("<Noion<Step>P=.1,.2,I=1000,1,1499"+energies);
    check(hp.energy_series_override && hp.energy_series_override->requested_values_kJ_kg.size()==500 &&
          dos_composition_point_limit(hp)==4 && prepare_dos_segment_inputs(hp,data).size()==4,
          "replaced ALPHA Step counted before collapsing I");
    rejected("<Noion<Step>P=.1,.2,I=1000,1,1500"+energies,"replaced ALPHA Step product above 2000");
    auto uv=parse_dos("<Noion<Step>U=0,100,V=1,1,500"+energies);
    check(uv.energy_series_override && uv.fuel_thermal_axis=="V" &&
          dos_composition_point_limit(uv)==1000 && prepare_dos_segment_inputs(uv,data).size()==1000,
          "ALPHA volume Step counted with replaced U list");
    rejected("<Noion<Step>U=0,100,V=1,1,501"+energies,"ALPHA Step above 2000 with replaced first axis");
    rejected("<Noion<Step>I="+ten+",11,12,13,P=.1,1,.1,FUEL=(H2[0]),OX=(O2[0]),ALPHA="+ten+","+ten+";",
             "one-point ALPHA Step must still count the replaced energy list");

    const auto invalid=[&](const DosJob& job) {
        try { (void)execute_dos(job,{},data); }
        catch(const std::runtime_error&) {return;}
        throw std::runtime_error("modified ALPHA progression still received the extended limit");
    };
    single.fuel_thermal_values[100]+=.5;
    invalid(single);
    nested.values2[100]*=.999;
    invalid(nested);
    hp.energy_series_override->requested_values_kJ_kg[100]+=.5;
    invalid(hp);
    uv.fuel_thermal_values[100]+=.5;
    invalid(uv);
}

static void verify_two_axis_step(const std::vector<Species>& data) {
    DosOptions opts;opts.candidates={"N2"};
    const auto compare=[&](const std::string& step_source,const std::string& list_source) {
        const auto step=execute_dos(parse_dos(step_source),opts,data);
        const auto list=execute_dos(parse_dos(list_source),opts,data);
        check(step.status=="complete" && list.status=="complete" && step.points.size()==list.points.size(),"two-axis Step series count");
        const auto sj=parse(dos_json(step)),lj=parse(dos_json(list));
        for(size_t n=0;n<step.points.size();++n) {
            const auto& a=sj.object.at("points").array[n].object;
            const auto& b=lj.object.at("points").array[n].object;
            check(a.at("parameters").object.size()==2 && b.at("parameters").object.size()==2,"Step coordinates missing");
            for(const auto& item:b.at("parameters").object) near(a.at("parameters").object.at(item.first).number,item.second.number,1e-12,"Step point order");
            const auto& actual=*std::get<SingleSnapshot>(step.points[n].output->snapshot->result).tp_result;
            const auto& expected=*std::get<SingleSnapshot>(list.points[n].output->snapshot->result).tp_result;
            near(actual.temperature_K,expected.temperature_K,1e-9,"Step temperature");
            near(actual.pressure_Pa,expected.pressure_Pa,1e-7,"Step pressure");
            near(actual.properties.enthalpy_J,expected.properties.enthalpy_J,1e-7,"Step enthalpy");
        }
    };
    compare("<Noion<Step>P=.1,.2,T=1000,100,1200,[N]=2;","<Noion<List>P=.1,.2,T=1000,1100,1200,[N]=2;");
    compare("<Noion<Step>P=.1,T=1000,P=.2,T=100,T=1200,[N]=2;","<Noion<List>P=.1,.2,T=1000,1100,1200,[N]=2;");
    compare("<Noion<Step>T=1000,1200,P=.3,-.1,.1,[N]=2;","<Noion<List>T=1000,1200,P=.3,.2,.1,[N]=2;");
    const auto technical=parse_dos("<Noion<InTE<Step>I=1,2,P=1,1,3,[N]=2;");
    check(technical.axis=="I" && technical.axis2=="P" && technical.values.size()==2 && technical.values2.size()==3,"Step technical axes");
    near(technical.values[1],8.368,1e-12,"Step first energy conversion");
    near(technical.values2[2],.2941995,1e-12,"Step second pressure conversion");
    const auto boundary=parse_dos("<Noion<Step>P=.1,.2,T=1,.5,1.9999999999999996,[N]=2;");
    check(boundary.values2.size()==3 && boundary.values2.back()==1.9999999999999996,"Step two ULP bound included");
    const auto outside=parse_dos("<Noion<Step>P=.1,.2,T=1,.5,1.9999999999999993,[N]=2;");
    check(outside.values2.size()==2,"Step outside two ULP bound excluded");
    std::string many="<Noion<Step>P=1";for(int n=1;n<16;++n)many+=","+std::to_string(n+1);many+=",T=1000,1,1015,[N]=2;";
    const auto max=parse_dos(many);check(max.values.size()*max.values2.size()==256,"Step 256 points");
    many.insert(many.find(",T="),",17");rejected(many,"Step above 256 points");
    const auto long_step=parse_dos("<Noion<Step>P=.1,T=300,1,2299,[Ne]=1;");
    check(long_step.values.size()==2000 && long_step.values.back()==2299,"Step at 2000 points");
    const auto reverse=parse_dos("<Noion<InTE<Step>T=1200,1300,P=10,-.01,.0099,[Ne]=1;");
    check(reverse.values2.size()==1000 && dos_composition_point_limit(reverse)==2000,
          "descending technical Step on the pressure axis");
    const auto exact=parse_dos("<Noion<InTE<Step>T=1200,1300,P=10,-.01,.01,[Ne]=1;");
    check(exact.values2.size()==1000 && exact.values2.back()==.01*.0980665 &&
          dos_composition_point_limit(exact)==2000,"exact decimal pressure endpoint before unit conversion");
    // DOS ASTRA stops after 20 characters. Ethermo keeps the complete
    // literal without adding a warning or losing the last digit.
    const auto normal=parse_dos("<Noion>P=.1,T=3000,[Ar]=1;");
    for(const int zeros:{16,17}) {
        const auto padded=parse_dos("<Noion>P=.1,T="+std::string(zeros,'0')+"3000,[Ar]=1;");
        check(padded.temperature_K==3000 && padded.values==normal.values && padded.warnings==normal.warnings,
              "long temperature was truncated or produced an extra warning");
    }
    const auto list=parse_dos("<Noion>P=.1,T=500,600,700,800,900,1000,1100,1200,1300,1400,1500,[Ar]=1;");
    check(list.values.size()==11 && list.values.front()==500 && list.values.back()==1500,
          "eleventh temperature in a DOS list was dropped");
    // Resuming T after the P increment must not replace the exact step literal.
    const auto alternating=parse_dos("<Noion<InTE<Step>T=1200,P=10,-.01,T=1300,P=.01,[Ne]=1;");
    check(alternating.axis=="T" && alternating.values==exact.values && alternating.axis2=="P" &&
          alternating.values2==exact.values2,"interleaved first axis changed the decimal Step endpoint");
    rejected("<Noion<Step>P=.1,T=1000,P=.2,T=100,[He]=1;","first axis completed an incomplete Step");
    const auto zero=parse_dos("<Noion<Step>V=1,U=-.3,U=1e-1,U=0,[Ne]=1;");
    check(zero.values.size()==4 && zero.values.back()==0,"exact decimal zero in repeated Step assignments");
    const auto short_step=parse_dos("<Noion<Step>T=1200,P=10,-.01,.01000000000001,[Ne]=1;");
    check(short_step.values.size()==999 && short_step.values.back()>.0199,"off-grid endpoint rounded into Step");
    check(parse_dos("<Noion<Step>T=1000,P=1,-.1,.09999999999999999,[Ar]=1;").values.size()==9,
          "preserve DOS rounding for a non-integral step count");
    rejected("<Noion<Step>P=.1,I=20,-.01,0,[Ne]=1;","exact decimal endpoint exceeds 2000");
    const auto fine=parse_dos("<Noion<Step>P=.1,T=1000.00000000000004,17e-14,1000.00000000033987,[Ne]=1;");
    check(fine.values.size()==2000 && fine.values.back()==1000.00000000033987,
          "decimal Step index shifted by rounded start and end");
    check(parse_dos("<Noion<Step>P=.1,T=2000.0000000000001,3e-13,2000.0000000000004,[Ne]=1;").values.size()==2,
          "decimal Step duplicated the final temperature");
    // Rounding the start and increment separately used to reach the final
    // value one point early, although all the listed coordinates are distinct.
    const auto volume=parse_dos("<Noion<Step>T=1000,V=.99999999999999987,.00000000000000023,1.00000000000000033,[Ar]=1;");
    check(volume.values==std::vector<double>({.99999999999999987,1.,1.00000000000000033}),
          "decimal Step lost the intermediate volume");
    const auto pressure=parse_dos("<Noion<Step>T=1000,P=.1,.000000000000000018,.100000000000000054,[Ar]=1;");
    check(pressure.values==std::vector<double>({.1,.100000000000000018,.100000000000000036,.100000000000000054}),
          "decimal Step lost an intermediate pressure");
    const auto descending=parse_dos("<Noion<Step>T=1000,P=.100000000000000054,-1.8e-17,.1,[Ar]=1;");
    check(descending.values==std::vector<double>(pressure.values.rbegin(),pressure.values.rend()),
          "descending decimal Step changed interior points");
    const auto argon=parse_dos("<Noion<Step>P=.1,T=5231.52,256.16,6256.16,[Ar]=1;");
    check(argon.values==std::vector<double>({5231.52,5487.68,5743.84,6000,6256.16}),
          "decimal Step crossed the 6000 K ASTRA.BAS boundary for Ar");
    const auto tiny=parse_dos("<Noion<Step>P=.1,I=7.02e-322,-2.7e-323,0,[Ar]=1;");
    const auto increasing=parse_dos("<Noion<Step>P=.1,I=0,27e-324,702e-324,[Ar]=1;");
    check(tiny.values.size()==27 && tiny.values.back()==0 &&
          std::equal(tiny.values.begin(),tiny.values.end(),increasing.values.rbegin(),increasing.values.rend()),
          "rounded subnormal increment changed the exact decimal Step count");
    rejected("<Noion<Step>P=.1,I=0,8e-324,1.6008e-320,[Ar]=1;","subnormal Step hid the point limit");
    rejected("<Noion<Step>P=.1,I=1.68e-320,-8e-324,0,[Ar]=1;","descending subnormal Step hid the point limit");
    rejected("<Noion<Step>T=1200,P=1,1e-20,1.0000000000000001,[Ar]=1;","equal doubles hid 10000 exact steps");
    rejected("<Noion<Step>T=1200,P=1.0000000000000001,-1e-20,1,[Ar]=1;","descending Step with equal doubles");
    rejected("<Noion<Step>T=1200,P=1,1e-50,1.00000000000000010000000000000000000000000000000001,[Ar]=1;",
             "wide exact Step count with a nonzero low block");
    check(parse_dos("<Noion<Step>T=1200,P=1,3e-20,1.0000000000000001,[Ar]=1;").pressure_MPa==1,
          "rounded non-integral Step with equal doubles");
    const auto suffix=std::string(2030,'0')+"1";
    const auto wide=parse_dos("<Noion<Step>T=1200,P=1.99999999999999968"+suffix+
                              ",4.65e-16,2.00000000000000061"+suffix+",[Ar]=1;");
    check(wide.values==std::vector<double>({1.99999999999999968,2.,2.00000000000000061}),
          "extended decimal Step lost the distinct middle pressure");
    // A one-digit change beyond 2000 places can decide a binary64 tie.
    const std::string half="1.00000000000000011102230246251565404236316680908203125";
    const auto plus=half+std::string(2000,'0')+"1";
    for(const std::string sign:{"","-"}) {
        const auto above=parse_dos("<Noion<Step>P=.1,I=0,"+sign+plus+","+sign+
            "2.00000000000000022204460492503130808472633361816406250"+std::string(2000,'0')+"2,[Ar]=1;");
        check(above.values.size()==3 && std::abs(above.values[1])==std::nextafter(1.,2.),
              "extended decimal Step dropped the sign of a rounding remainder");
    }
    const auto signed_energy=parse_dos("<Noion<Step>V=1,U=.3,-.1,-.2,[Ne]=1;");
    check(signed_energy.values==std::vector<double>({.3,.2,.1,0.,-.1,-.2}),
          "descending decimal Step lost the sign or exact zero");
    const std::string grid_tail=",(N0%He),(80%Ar),N0=10,11,12,13,14,15,16,17,18,19;";
    const auto grid=parse_dos("<Noion<Step>P=.1,.2,T=1000,1,1099"+grid_tail);
    check(grid.composition_points.size()==10 && grid.values.size()==2 && grid.values2.size()==100,
          "Step product of both axes and N at 2000 points");
    const auto continued=parse_dos("<Noion<Step>P=.1,T=1000,1,P=.2,T=1099"+grid_tail);
    check(continued.values==grid.values && continued.values2==grid.values2 &&
          continued.composition_points.size()==grid.composition_points.size(),
          "continued first axis changed the 2000-point Step and N grid");
    rejected("<Noion<Step>P=.1,T=1000,1,1099,P=.2,.3"+grid_tail,"continued first axis exceeded 2000 Step and N points");
    rejected("<Noion<Step>P=.1,.2,T=1000,1,1100"+grid_tail,"Step and N above 2000 points");
    rejected("<Noion<Step>P=.1,.2,T=1000,1,2000,[Ne]=1;","Step grid above 2000 points");
    rejected("<Noion<Step>P=.1,I=1,1,2001,(100%N2[0]);","replaced Step energy list above 2000");
    rejected("<Noion<Inbibl<Step>P=.1,I=1,1,257,(100%He[0]);He,300,2000,40,5,0,0,0,0,0,0;ENDEND",
             "extended replacement in a private table");
    verify_fuel_grid_limits(data);
    auto tampered=long_step;
    tampered.values[100]=400.5;
    bool refused=false;
    try { (void)execute_dos(tampered,{},data); } catch(const std::runtime_error&) {refused=true;}
    check(refused,"modified long Step passed as original progression");
    rejected("<Noion<Step>P=.1,.2,T=1e308,1e308,1.7e308,[N]=2;","Step overflow");
    rejected("<Noion<Step>P=.1,.2,T=1,1e-20,2,[N]=2;","Step non-advancing");
    rejected("<Noion<Step>P=.1,.2,T=1000,-100,1200,[N]=2;","Step wrong direction");
    const auto energy_step=parse_dos("<Noion<Step>P=.1,.2,I=1,1,2,(100%N2[0]);");
    check(energy_step.axis=="P" && energy_step.values.size()==2 && energy_step.axis2.empty() &&
          energy_step.energy_series_override && energy_step.energy_series_override->requested_values_kJ_kg==std::vector<double>({1,2}),
          "Step component enthalpy override retains only the pressure series");
    rejected("<Noion<Step>P=.1,.2,I=1,-1,2,(100%N2[0]);","invalid overridden Step");
    const auto one_second=parse_dos("<Noion<Step>P=.1,.2,T=1000,100,1000,[N]=2;");
    check(one_second.axis=="P" && one_second.axis2.empty() && one_second.values.size()==2,"Step singleton second axis");
    const auto singleton_json=parse(dos_json(execute_dos(one_second,opts,data)));
    for(const auto& pt:singleton_json.object.at("points").array)
        check(pt.object.at("parameter").text=="P" && !pt.object.count("parameters"),"Step singleton legacy JSON");
    const auto old=parse_dos("<Noion<Step>P=.1,T=1000,100,1200,[N]=2;");
    check(old.axis=="T" && old.axis2.empty() && old.values==std::vector<double>({1000,1100,1200}),"Step original 1D contract");
    const auto part=execute_dos(parse_dos("<Noion<Step>P=.1,.2,T=180,120,300,[N]=2;"),opts,data);
    const auto pj=parse(dos_json(part));check(part.status=="partial" && part.points.size()==4,"Step partial status");
    for(size_t n=0;n<4;++n) {
        const auto& pt=pj.object.at("points").array[n].object;
        check(pt.at("status").text==(n%2?"ok":"error") && pt.at("parameters").object.size()==2,"Step partial coordinate order");
    }
    DosOptions fixed_opts;fixed_opts.candidates={"O2","O","O2+","O-"};
    const auto fixed=execute_dos(parse_dos("<Ion<Step>P=.1,.2,T=4000,200,4200,[O]=2,FIX=+1*O-.001,e--.001;"),fixed_opts,data);
    check(fixed.status=="complete" && fixed.points.size()==4,"Step charged FIX series");
    for(const auto& pt:fixed.points) {
        const auto& v=*std::get<SingleSnapshot>(pt.output->snapshot->result).tp_result;
        check(std::abs(v.charge_residual_mol)<1e-9 && std::any_of(v.amounts.begin(),v.amounts.end(),[](const Amount& a){return a.name=="O+"&&a.moles==.001;}) &&
              std::any_of(v.amounts.begin(),v.amounts.end(),[](const Amount& a){return a.name=="e-"&&a.moles==.001;}),"Step FIX amount and charge");
    }
}

static void check_repeat_warning(const std::vector<std::string>& warnings,const std::string& field) {
    check(std::count_if(warnings.begin(),warnings.end(),[&](const auto& w) {
        return w.find("Повтор "+field)!=std::string::npos;
    })==1,"missing or repeated warning for "+field);
}

static void verify_numeric_condensed_prefixes() {
    const auto silver=formula_atoms("Ag");
    const auto zero=parse_dos("<Noion>P=.1,T=3000,[Ag]=1,DEL=0*Ag;");
    check(zero.exclusions.size()==1 && zero.exclusions[0].condensed && zero.exclusions[0].charge==0 &&
          zero.exclusions[0].atoms==silver,"DEL zero prefix denotes condensed Ag");
    const auto mixed=parse_dos("<Ion>P=.1,T=3000,[Ag]=1,DEL=1*Ag,+1*Ag;");
    const auto& del=mixed.exclusions;
    check(del.size()==2 && del[0].source_name=="1*Ag" && del[0].condensed && del[0].charge==0 &&
          del[1].source_name=="+1*Ag" && !del[1].condensed && del[1].charge==1 &&
          del[0].atoms==silver && del[1].atoms==silver,"DEL distinguishes condensed Ag from Ag+");
    const auto repeated=parse_dos("<Noion>P=.1,T=3000,[Ag]=1,DEL=K*Ag,1*Ag;");
    check(repeated.exclusions.size()==1 && repeated.exclusions.front().source_name=="K*Ag",
          "condensed DEL aliases must preserve the first spelling");
    check_repeat_warning(repeated.warnings,"DEL=1*Ag");
    const auto fixed=parse_dos("<Noion>P=.1,T=3000,[Ag]=1,FIX=12*Ag-.25;");
    check(fixed.fixed_species.size()==1,"one fixed Ag phase");
    const auto& ag=fixed.fixed_species.front();
    check(ag.source_name=="12*Ag" && ag.condensed && ag.charge==0 && ag.atoms==silver &&
          ag.moles_per_kg==.25,"FIX multi-digit phase prefix and amount");
    for(const auto* axis:{"T=3000","U=1000","S=1"}) {
        const auto volume=parse_dos(std::string("<Noion>V=1,")+axis+",[Ag]=1,FIX=12*Ag-.25;");
        const auto& phase=volume.fixed_species.at(0);
        check(phase.condensed && phase.source_name==ag.source_name && phase.atoms==silver &&
              phase.moles_per_kg==ag.moles_per_kg,"volume lost numeric condensed FIX prefix");
    }
}

static void verify_volume_fixed_condensate(const std::vector<Species>& data) {
    const auto number=[](double x){std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<x;return o.str();};
    const std::string prefix="<Noion>V=1,",feed=",[C]=1,[Ar]=1,FIX=K*C-1;";
    DosOptions opts;opts.candidates={"C","Ar"};opts.t_min=1700;opts.t_max=1900;
    const auto job=parse_dos(prefix+"T=1800"+feed);
    const auto direct=execute_dos(job,opts,data);
    check(direct.status=="complete" && direct.points.at(0).output,"V,T fixed graphite with free gas");
    const auto& tv=std::get<SingleSnapshot>(direct.points[0].output->snapshot.value().result).tp_result.value();
    // Both free gases are monatomic. One mole of carbon is outside the gas.
    const double gas=job.elements[*element_index("C")]+job.elements[*element_index("Ar")]-1;
    const auto verify=[&](const Result& state) {
        check(state.gas_only_condensed_volume_ignored &&
              std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){
                  return a.condensed && a.name=="C(gr)" && a.moles==1;
              }),"fixed graphite or gas volume approximation missing");
        near(state.temperature_K,1800,.05,"fixed graphite temperature");
        near(state.properties.ideal_gas_volume_m3,job.volume_m3_kg,1e-9,"fixed graphite gas volume");
        near(state.pressure_Pa,gas*gas_constant*state.temperature_K/job.volume_m3_kg,1e-8*state.pressure_Pa,"fixed graphite gas pressure");
    };
    verify(tv);
    const auto u=number((tv.properties.enthalpy_J-tv.pressure_Pa*job.volume_m3_kg)/1000);
    const auto s=number(tv.properties.entropy_J_per_K/1000);
    const auto uv=execute_dos(parse_dos(prefix+"U="+u+feed),opts,data);
    check_condensed_uv(uv,1800,job.volume_m3_kg);
    verify(uv.points[0].uv_result->tv_result);
    const auto vs=execute_dos(parse_dos(prefix+"S="+s+feed),opts,data);
    check(vs.status=="complete" && vs.points.at(0).vs_result,"V,S fixed graphite with free gas");
    verify(vs.points[0].vs_result->tv_result);

    const auto carbon=parse_dos(prefix+"T=1800,[C]=1;").elements[*element_index("C")];
    for(const auto* axis:{"T=1800","U=1000","S=1"}) {
        const auto solid=parse_dos(prefix+axis+",[C]=1,FIX=K*C-"+number(carbon)+";");
        const auto result=execute_dos(solid,opts,data);
        const auto& point=result.points.at(0);
        check(result.status=="failed" && !point.output && !point.uv_result && !point.vs_result && !point.condensate_tv &&
              (point.error.find("gas")!=std::string::npos || point.error.find("газ")!=std::string::npos),
              "expected missing gas for fully fixed graphite in "+std::string(axis)+": "+point.error);
    }
}

static void verify_nasa_condensed_constraints(const std::vector<Species>& data) {
    const auto state=[](const DosPoint& point) -> const Result& {
        check(point.output && point.error.empty(),"missing constrained TP point: "+point.error);
        return std::get<SingleSnapshot>(point.output->snapshot.value().result).tp_result.value();
    };
    const auto fixed_phase=[&](const DosPoint& point,const std::string& phase,double amount) {
        const auto& tp=state(point);
        check(std::count_if(tp.amounts.begin(),tp.amounts.end(),[](const Amount& a){return a.condensed;})==1 &&
              std::any_of(tp.amounts.begin(),tp.amounts.end(),[&](const Amount& a) {
                  return a.condensed && a.name==phase && a.moles==amount;
              }),"incorrect fixed phase or amount: "+phase);
    };
    const std::string series="<Noion>P=.1,T=350,371.01,600,2400,[Na]=1,[Ar]=1,";
    for (bool manual:{false,true}) {
        DosOptions opts;
        if(manual) opts.candidates={"Na","Ar"};
        const auto fixed=execute_dos(parse_dos(series+"FIX=K*Na-.25;"),opts,data);
        check(fixed.status=="partial" && fixed.points.size()==4,"Na FIX phase series");
        fixed_phase(fixed.points[0],"Na(cr)",.25);
        const auto& boundary=fixed.points[1];
        check(!boundary.output && !boundary.skipped && boundary.error.find("ambiguous")!=std::string::npos,
              "FIX must report ambiguous Na phase at the transition");
        fixed_phase(fixed.points[2],"Na(L)",.25);
        const auto& outside=fixed.points[3];
        check(!outside.output && !outside.skipped && !outside.error.empty(),"Na FIX outside phase coverage");

        if(manual) opts.candidates={"Na","Na(cr)","Ar","Na(L)"};
        const auto removed=execute_dos(parse_dos(series+"DEL=K*Na;"),opts,data);
        check(removed.status=="complete" && removed.points.size()==4,"DEL Na phases across transition");
        for(const auto& point:removed.points) {
            const auto& tp=state(point);
            check(std::none_of(tp.amounts.begin(),tp.amounts.end(),[](const Amount& a){return a.condensed;}) &&
                  std::none_of(point.candidates.begin(),point.candidates.end(),[](const std::string& name){
                      return name=="Na(cr)" || name=="Na(L)";
                  }),"DEL left a Na phase in the state or candidates");
            if(manual)check(point.candidates==std::vector<std::string>{"Na","Ar"},"DEL changed manual free gases");
        }
    }
    DosOptions zr_opts;zr_opts.candidates={"Zr","O2"};
    const auto zirconia=execute_dos(parse_dos("<Noion>P=.1,T=2000,[Zr]=1,[O]=2,FIX=k*ZrO2-1;"),zr_opts,data);
    check(zirconia.status=="complete","ZrO2 FIX in one active interval");
    fixed_phase(zirconia.points.at(0),"ZrO2(II)",1);

    const auto reject=[&](const std::string& source,const std::vector<Species>& catalog,const std::string& diagnostic) {
        const auto job=parse_dos(source);
        try { (void)execute_dos(job,DosOptions{},catalog); }
        catch(const std::runtime_error& e) {
            check(std::string(e.what()).find(diagnostic)!=std::string::npos,"unexpected phase diagnostic: "+std::string(e.what()));
            return;
        }
        throw std::runtime_error("accepted conflicting phase selection: "+source);
    };
    const auto repeated=execute_dos(parse_dos("<Noion>P=.1,T=600,[Na]=1,FIX=K*Na-.25,FIX=1*Na-.5;"),{},data);
    check_repeat_warning(repeated.warnings,"FIX=1*Na");
    fixed_phase(repeated.points.at(0),"Na(L)",.25);
    reject("<Noion>P=.1,T=600,[Na]=1,DEL=1*Na,FIX=K*Na-.25;",data,"also excluded");
    auto other=data;
    auto copy=find_species(data,"Na(cr)");copy.name="Na(copy)";other.push_back(copy);
    reject("<Noion>P=.1,T=350,[Na]=1,FIX=K*Na-.25;",other,"ambiguous");
    reject("<Noion>P=.1,T=350,[Na]=1,DEL=K*Na;",other,"ambiguous");
}

static void verify_mx_exclusions(const std::vector<Species>& data) {
    // ASTRA.4/pc d0–d3. On NASA, compare with the same exclusions outside
    // MX since a single surviving component has unit activity.
    const std::string start="<Noion>P=.1,T=850,1000,1200,[Ar]=1,[K]=1,[Na]=1,";
    const auto run=[&](const std::string& tail) {
        return execute_dos(parse_dos(start+tail),{},data);
    };
    const auto pure=run("DEL=K*K;");
    const auto gas=run("DEL=K*K,K*Na;");
    struct Case { const char* tail; bool remove_na; unsigned sodium_group; };
    const Case jobs[]={
        {"MX1=K*K,K*Na,DEL=K*K,K*Na;",true,0},
        {"MX1=K*K,DEL=K*K;",false,0},
        {"MX1=K*K,MX2=K*Na,DEL=K*K;",false,2},
        {"DEL=K*K,MX1=K*Na,K*K;",false,1},
        {"MX1=K*K,K*Na,DEL=K*K;",false,1}
    };
    const auto state=[](const DosPoint& pt)->const Result& {
        check(pt.has_full_result(),"missing direct MX DEL state: "+pt.error);
        return std::get<SingleSnapshot>(pt.output.value().snapshot.value().result).tp_result.value();
    };
    for(const auto& job:jobs) {
        const auto report=run(job.tail);
        const auto& reference=job.remove_na?gas:pure;
        const auto warned=[&](const std::string& text) {
            return std::any_of(report.warnings.begin(),report.warnings.end(),[&](const auto& w){
                return w.find(text)!=std::string::npos;
            });
        };
        check(report.points.size()==3 && warned("DEL=K*K") && warned("DEL=K*Na")==job.remove_na &&
              warned("Раствор MX1 исключён")==(job.sodium_group!=1),"missing or spurious MX DEL warning");
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& actual=state(report.points[i]);
            const auto& expected=state(reference.points.at(i));
            check(actual.amounts.size()==expected.amounts.size() && actual.ideal_solution_model==(job.sodium_group!=0),
                  "DEL lost an MX group or retained an excluded phase");
            for(const auto& a:actual.amounts) {
                const auto ref=std::find_if(expected.amounts.begin(),expected.amounts.end(),[&](const auto& b){return b.name==a.name;});
                check(ref!=expected.amounts.end() && a.solution_group==(a.name=="Na(L)"?job.sodium_group:0),
                      "wrong product or MX group after DEL: "+a.name);
                near(a.moles,ref->moles,1e-6,"single-component MX changed amount of "+a.name);
            }
        }
    }
    const std::string tail=",[Ar]=1,[K]=1,[Na]=1,MX1=K*K,MX2=K*Na,DEL=K*K;";
    auto inverse=parse_dos("<Noion>V=1,U=0"+tail);
    const auto direct=execute_dos(parse_dos("<Noion>V=1,T=850"+tail),{},data);
    const auto& tv=state(direct.points.at(0));
    inverse.internal_energy_kJ_kg=(tv.properties.enthalpy_J-tv.pressure_Pa*tv.properties.ideal_gas_volume_m3)/1000;
    DosOptions opts;
    opts.temperature_bounds_explicit=true;
    opts.t_min=800;
    opts.t_max=900;
    const auto replay=execute_dos(inverse,opts,data);
    const auto& recovered=replay.points.at(0).uv_result.value().tv_result;
    near(recovered.temperature_K,850,.001,"inverse MX with DEL");
    check(std::any_of(recovered.amounts.begin(),recovered.amounts.end(),[](const auto& a){
        return a.name=="Na(L)" && a.solution_group==2 && a.moles>0;
    }),"inverse DEL renumbered MX2");
}

static void verify_repeated_constraints(const std::vector<Species>& data) {
    const std::string source="<Noion>FIX=H2O-1,DEL=O1H,P=.1,T=2000,[H]=2,FIX=H2-1,[O]=1,DEL=O3;";
    const auto split=parse_dos(source);
    check(split.source==source && split.fixed_species.size()==2 && split.exclusions.size()==2,
          "interleaved FIX and DEL source or count");
    const auto actual=execute_dos(split,DosOptions{},data);
    const auto combined=execute_dos(parse_dos("<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1,H2-1,DEL=O1H,O3;"),DosOptions{},data);
    check(actual.status=="complete" && combined.status=="complete" &&
          actual.fixed_species==combined.fixed_species && actual.excluded_species==combined.excluded_species &&
          actual.excluded_species==std::vector<std::string>{"OH","O3"} &&
          actual.points.at(0).candidates==combined.points.at(0).candidates,"repeated constraints changed selection");
    const auto amounts=[](const DosResult& result) -> const auto& {
        return std::get<SingleSnapshot>(result.points.at(0).output->snapshot->result).tp_result->amounts;
    };
    const auto& a=amounts(actual);
    const auto& b=amounts(combined);
    check(a.size()==b.size(),"repeated constraints changed product count");
    for(size_t i=0;i<a.size();++i) {
        check(a[i].name==b[i].name,"repeated constraints changed product order");
        near(a[i].moles,b[i].moles,1e-12,"repeated constraints changed product amount");
    }

    const auto same_exclusions=[](const DosJob& separate,const DosJob& joined) {
        check(separate.exclusions.size()==2 && joined.exclusions.size()==2,"DEL count: "+separate.source);
        for(size_t i=0;i<2;++i) {
            const auto& x=separate.exclusions[i];
            const auto& y=joined.exclusions[i];
            check(x.source_name==y.source_name && x.atoms==y.atoms && x.condensed==y.condensed &&
                  x.charge==y.charge && x.electron==y.electron,"DEL order or identity: "+separate.source);
        }
    };
    for(const std::string prefix:{"<Noion>P=.2,T=2000,PA=.1,(80%N2),(20%O2),",
                                  "<Noion<Shock>P=.01,I=.1,V=.085,PS=.2,(80%N2),(20%O2),",
                                  "<Noion<Shock>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2),"}) {
        same_exclusions(parse_dos(prefix+"DEL=O3,DEL=N1O;"),parse_dos(prefix+"DEL=O3,N1O;"));
        const auto repeated=parse_dos(prefix+"DEL=O3,DEL=o3;");
        check(repeated.exclusions.size()==1 && repeated.exclusions.front().source_name=="O3",
              "duplicate DEL in nozzle or shock");
        check_repeat_warning(repeated.warnings,"DEL=o3");
        rejected(prefix+"FIX=N2-.1,FIX=K*O2-.2;","condensate FIX in nozzle or shock");
        rejected(prefix+"FIX=+1*N-.1,O2-.2;","ion FIX in nozzle or shock");
        for(const auto* values:{"FIX=N2-.1,FIX=O2-.2;","FIX=N2-.1,O2-.2;"}) {
            const auto fixes=parse_dos(prefix+values).fixed_species;
            check(fixes.size()==2 && fixes[0].moles_per_kg==.1 && fixes[1].moles_per_kg==.2,"multiple fixed flow gases");
        }
    }
    const std::string mx="<Noion>P=.1,T=1300,[Na]=1,[K]=1,MX1=k*Na,k*K,";
    same_exclusions(parse_dos(mx+"DEL=Na2,DEL=K2;"),parse_dos(mx+"DEL=Na2,K2;"));

    const std::string fuel="<Noion>P=.1,T=2500,FUEL=(H2),OX=(O2),ALPHA=.5,2,";
    const auto separate=parse_dos(fuel+"FIX=H2-.1,DEL=O1H,FIX=O2-.2,DEL=O3;");
    const auto joined=parse_dos(fuel+"FIX=H2-.1,O2-.2,DEL=O1H,O3;");
    same_exclusions(separate,joined);
    check(separate.fuel_points.size()==2 && separate.fixed_species.size()==2 && joined.fixed_species.size()==2,
          "repeated FIX changed ALPHA or fixed species count");
    for(size_t i=0;i<2;++i) {
        const auto& x=separate.fixed_species[i];
        const auto& y=joined.fixed_species[i];
        check(x.source_name==y.source_name && x.atoms==y.atoms && x.moles_per_kg==y.moles_per_kg,
              "repeated FIX changed ALPHA species or amount");
    }

    const std::string base="<Noion>P=.1,T=2000,[O]=2,";
    for(bool fix:{false,true}) {
        std::string list=base;
        const std::string assignment=fix?"FIX=":"DEL=";
        for(int i=1;i<=20;++i) {
            if(i!=1)list+=',';
            if(i==1 || i==11)list+=assignment;
            list+="O"+std::to_string(i)+(fix?"-.01":"");
        }
        const auto limit=parse_dos(list+";");
        check((fix?limit.fixed_species.size():limit.exclusions.size())==20,assignment+"combined limit");
        rejected(list+","+assignment+"O21"+(fix?"-.01;":";"),assignment+"combined overflow");
        rejected(list+","+assignment+"O02"+(fix?"-.01;":";"),assignment+"repeated 21st name");
    }
    const auto repeated=execute_dos(parse_dos(base+"DEL=O2,DEL=o2,FIX=O-1,FIX=O01-2;"),{},data);
    check(repeated.status=="complete" && repeated.excluded_species==std::vector<std::string>{"O2"} &&
          repeated.fixed_species==std::vector<std::pair<std::string,double>>{{"O",1}},
          "duplicate constraints across assignments changed first quantity or exclusion");
    check_repeat_warning(repeated.warnings,"DEL=o2");
    check_repeat_warning(repeated.warnings,"FIX=O01");
    const auto distinct=parse_dos("<Noion>P=.1,T=2000,[C]=1,[O]=1,[Co]=1,[H]=3,"
                                  "DEL=C1O1Co,CoC1O,FIX=C2H5O1H-.1,C2H6O-.2;");
    check(distinct.exclusions.size()==2 && distinct.exclusions[0].atoms==distinct.exclusions[1].atoms &&
          distinct.fixed_species.size()==2 && distinct.fixed_species[0].atoms==distinct.fixed_species[1].atoms,
          "equal atom totals must not merge distinct element order or isomers");
    rejected(base+"FIX=O2-1,O02-0;","invalid quantity on repeated FIX");
    const auto conflict=[&](const std::string& tail,const std::string& diagnostic) {
        const auto job=parse_dos(base+tail);
        try { (void)execute_dos(job,DosOptions{},data); }
        catch(const std::runtime_error& e) {check(std::string(e.what()).find(diagnostic)!=std::string::npos,"unexpected constraint diagnostic");return;}
        throw std::runtime_error("accepted conflicting constraints: "+tail);
    };
    conflict("FIX=O2-1,FIX=O02-2,DEL=O2,O02;","also excluded");
    conflict("DEL=O3,FIX=O-1,DEL=O2,FIX=O2-1;","also excluded");
}

static void verify_charged_fix(const std::vector<Species>& data) {
    const auto parsed=parse_dos("<Ion>P=.1,T=4000,[O]=2,FIX=-1*O-0.1,+1*O-1e-3,e--2e-3,эл.газ-3e-3;");
    check(parsed.fixed_species.size()==3 && parsed.fixed_species[0].charge==-1 && parsed.fixed_species[0].source_name=="-1*O" &&
          parsed.fixed_species[1].charge==1 && parsed.fixed_species[1].moles_per_kg==.001 &&
          parsed.fixed_species[2].electron && parsed.fixed_species[2].moles_per_kg==.002 && parsed.fixed_species[2].source_name=="e-",
          "charged FIX names and exponent parsing");
    check_repeat_warning(parsed.warnings,"FIX=эл.газ");
    const std::string fix_prefix="<Ion>P=.1,T=4000,[O]=2,FIX=";
    for(const std::string formula:{"O20 e-1","O20e -1","O20e- 1","O20  E  -  1","O20e-0\r\n1",
                                   "O20.E-1","O20. E - 1","O20 . E - 1"}) {
        const auto job=parse_dos(fix_prefix+formula+" - 1 e - 3;");
        const auto& fixed=job.fixed_species.at(0);
        check(fixed.atoms==astra_formula_atoms("O2") && fixed.charge==0 && fixed.moles_per_kg==.001,
              "FIX formula exponent confused with amount separator");
    }
    const auto charged=parse_dos(fix_prefix+"- 1 * O20 E - 1\r\n- .001,+1*O.1 e + 1 - .002,e - - .003;");
    const auto& ions=charged.fixed_species;
    check(ions.size()==3 && ions[0].source_name=="-1*O20E-1" && ions[0].charge==-1 && ions[0].moles_per_kg==.001 &&
          ions[1].atoms==astra_formula_atoms("O") && ions[1].charge==1 && ions[1].moles_per_kg==.002 &&
          ions[2].electron && ions[2].moles_per_kg==.003,"spaced FIX exponents, charges and electron");
    for(const std::string bad:{"O20\r\ne-1-.001","O20e\r\n-1-.001","O20e-\r\n1-.001",
                               "O20 e-0\r\n1-.001","O20e\t-1-.001","O20e - 1","O20e - -.001",
                               "O.e-1-.001","O20.\r\nE-1-.001","O20.E-1"})
        rejected(fix_prefix+bad+";","wrapped or incomplete FIX formula exponent or missing amount");
    for (const std::string gap:{" ","\r\n"}) for (bool electron:{false,true}) {
        const std::string source="<Ion>P=.1,T=4000,[O]=2,FIX="+
            (electron?"e-"+gap+"- .001":"-"+gap+"1 * O - .001")+";";
        const auto spaced=parse_dos(source);
        check(spaced.source==source && spaced.fixed_species.size()==1,"spaced FIX source changed");
        const auto& fixed=spaced.fixed_species.front();
        check(fixed.source_name==(electron?"e-":"-1*O") && fixed.charge==-1 && fixed.electron==electron &&
              fixed.moles_per_kg==.001,"spaced FIX name, charge or quantity");
        const auto auto_fix=execute_dos(spaced,DosOptions{},data);
        check(auto_fix.status=="complete" && auto_fix.points.size()==1 && auto_fix.points[0].output,
              "automatic spaced FIX failed");
        const auto& state=*std::get<SingleSnapshot>(auto_fix.points[0].output->snapshot->result).tp_result;
        check(state.ionized && std::abs(state.charge_residual_mol)<1e-9 &&
              std::any_of(state.amounts.begin(),state.amounts.end(),[&](const Amount& a) {
                  return a.name==(electron?"e-":"O-") && a.charge==-1 && std::abs(a.moles-.001)<1e-14;
              }),"automatic spaced FIX lost fixed amount or charge balance");
    }
    for(const auto* input:{"<Noion>P=.1,T=4000,[O]=2,FIX=-1*O-.1;",
                           "<Noion>P=.1,T=4000,[O]=2,FIX=e--.1;",
                           "<Noion>P=.1,T=4000,[O]=2,FIX=- 1 * O - .001;",
                           "<Noion>P=.1,T=4000,[O]=2,FIX=e-\r\n- .001;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=-\r\n0 * O - .001;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=- 1 * O .001;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=e-\r\n.001;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=+0*O-.1;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=-999999999999*O-.1;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=k*+1*O-.1;",
                           "<Ion>P=.1,T=4000,[O]=2,FIX=+1*O-0;"}) rejected(input,"invalid charged FIX");
    DosOptions opts;opts.candidates={"O2","O","O2+","O-"};
    const auto reject_execution=[&](const std::string& input,const std::string& message) {
        try {(void)execute_dos(parse_dos(input),opts,data);}
        catch(const std::exception&) {return;}
        throw std::runtime_error(message);
    };
    reject_execution("<Ion>P=.1,T=4000,[O]=2,FIX=+1*O-.001,DEL=+01*O;","charged FIX DEL conflict");
    reject_execution("<Ion>P=.1,T=4000,[O]=2,FIX=+2*O-.001;","missing charged FIX");
    const auto job=parse_dos("<Ion>P=.1,.2,T=4000,[O]=2,FIX=+1*O-.001,e--.001,+01*O-.002,эл.газ-.003;");
    const auto result=execute_dos(job,opts,data);
    check(result.status=="complete" && result.points.size()==2,"charged FIX TP series");
    check_repeat_warning(result.warnings,"FIX=+01*O");
    check_repeat_warning(result.warnings,"FIX=эл.газ");
    const auto json=parse(dos_json(result));
    check(json.object.at("fixed_species").array[0].object.at("resolved").text=="O+" &&
          json.object.at("fixed_species").array[1].object.at("resolved").text=="e-","charged FIX JSON names");
    for(const auto& pt:result.points) {
        const auto& v=*std::get<SingleSnapshot>(pt.output->snapshot->result).tp_result;
        bool ion=false,electron=false;
        for(const auto& a:v.amounts) {if(a.name=="O+"){near(a.moles,.001,1e-14,"fixed cation amount");ion=true;}if(a.name=="e-"){near(a.moles,.001,1e-14,"fixed electron amount");electron=true;}}
        check(ion&&electron&&std::abs(v.charge_residual_mol)<1e-9,"charged FIX TP neutrality");
    }
    DosOptions fixed_e_opts; fixed_e_opts.candidates={"O2","O","O2+","O-"};
    const auto fixed_e=execute_dos(parse_dos("<Ion>P=.1,T=4000,[O]=2,FIX=эл.газ-.001;"),fixed_e_opts,data);
    check(fixed_e.status=="complete" && fixed_e.points[0].output,"fixed electron with free positive charge");
    DosOptions fixed_neg_opts; fixed_neg_opts.candidates={"O2","O","O2+","e-"};
    const auto fixed_neg=execute_dos(parse_dos("<Ion>P=.1,T=4000,[O]=2,FIX=-1*O-.001;"),fixed_neg_opts,data);
    check(fixed_neg.status=="complete" && fixed_neg.points[0].output,"fixed anion with free charge carriers");
    for(const auto* chosen:{&fixed_e,&fixed_neg}) {
        const auto& v=*std::get<SingleSnapshot>(chosen->points[0].output->snapshot->result).tp_result;
        check(std::abs(v.charge_residual_mol)<1e-9,"separately fixed charged carrier neutrality");
    }
    reject_execution("<Ion>P=.1,T=4000,[O]=2,FIX=e--.001,DEL=эл.газ;","electron FIX DEL alias conflict");
    const auto automatic=execute_dos(parse_dos("<Ion>P=.1,T=4000,[O]=2,FIX=+1*O-.001,e--.001;"),DosOptions{},data);
    check(automatic.status=="complete" && automatic.points[0].output,"automatic charged FIX TP");
    // At low T the fixed charge is much larger than the ionization of
    // the unconstrained gas. Check both signs and a fixed electron.
    for (const std::string axis:{"P=.1","V=1"}) for (const std::string species:{"- 1 * O","+1*O","e-"}) {
        const auto src="<Ion>"+axis+",T=1000,[O]=2,[Ar]=5,FIX="+species+"-.00001;";
        const auto solved=execute_dos(parse_dos(src),DosOptions{},data);
        check(solved.status=="complete" && solved.points.at(0).output,"cold charged FIX failed");
        const auto& gas=*std::get<SingleSnapshot>(solved.points[0].output->snapshot->result).tp_result;
        const auto name=species=="e-"?"e-":species[0]=='-'?"O-":"O+";
        double charge=0,fixed=0;
        for(const auto& item:gas.amounts) {
            if(item.name==name)fixed=item.moles;
            charge+=item.moles*item.charge;
        }
        near(fixed,1e-5,0,"cold fixed charge amount");
        near(charge,0,1e-14,"cold gas charge balance");
        check(gas.max_kkt_residual<=1e-8,"cold charged FIX stationarity");
        if(axis=="V=1")near(gas.properties.ideal_gas_volume_m3,1,1e-9,"cold fixed charge volume");
        else near(gas.pressure_Pa,100000,.001,"cold fixed charge pressure");
    }
    for (const std::string axis:{"P=.1","V=1"}) {
        const auto src="<Ion>"+axis+",T=1000,[O]=2,[Ar]=5,FIX=+1*Ar-.00001,FIX=- 1*O-.00001;";
        const auto solved=execute_dos(parse_dos(src),DosOptions{},data);
        check(solved.status=="complete" && solved.points.at(0).output,"cold compensated FIX failed");
        const auto& gas=*std::get<SingleSnapshot>(solved.points[0].output->snapshot->result).tp_result;
        double positive=0,negative=0;
        int fixed=0;
        for(const auto& item:gas.amounts) {
            if(item.name=="Ar+" || item.name=="O-") {
                near(item.moles,1e-5,0,"compensated FIX amount");
                ++fixed;
            } else if(item.charge>0)positive+=item.charge*item.moles;
            else if(item.charge<0)negative-=item.charge*item.moles;
        }
        check(fixed==2 && positive>0 && negative>0,"compensated FIX lost free ions");
        near(positive/negative,1,1e-9,"compensated FIX free charge balance");
    }
    const auto check_charged=[&](const Result& v,const std::string& context) {
        bool ion=false,electron=false;
        for(const auto& item:v.amounts) {
            if(item.name=="O+"){near(item.moles,.001,1e-14,context+" cation");ion=true;}
            if(item.name=="e-"){near(item.moles,.001,1e-14,context+" electron");electron=true;}
        }
        check(ion&&electron && std::abs(v.charge_residual_mol)<1e-9,context+" charge balance");
    };
    const auto& reference=*std::get<SingleSnapshot>(result.points[0].output->snapshot->result).tp_result;
    const auto number=[](double x){std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<x;return o.str();};
    const std::string vol=number(reference.properties.ideal_gas_volume_m3);
    const std::string u=number((reference.properties.enthalpy_J-reference.pressure_Pa*reference.properties.ideal_gas_volume_m3)/1000);
    const std::string h=number(reference.properties.enthalpy_J/1000);
    const auto tv=execute_dos(parse_dos("<Ion>V="+vol+",T=4000,[O]=2,FIX=+1*O-.001,e--.001;"),opts,data);
    check(tv.status=="complete" && tv.points[0].output,"charged FIX TV");
    near(std::get<SingleSnapshot>(tv.points[0].output->snapshot->result).tp_result->pressure_Pa,100000,.1,"charged FIX TV pressure");
    check_charged(*std::get<SingleSnapshot>(tv.points[0].output->snapshot->result).tp_result,"TV");
    opts.t_min=3900;opts.t_max=4100;
    const auto hp=execute_dos(parse_dos("<Ion>P=.1,I="+h+",[O]=2,FIX=+1*O-.001,e--.001;"),opts,data);
    check(hp.status=="complete" && hp.points[0].output,"charged FIX HP");
    near(std::get<SingleSnapshot>(hp.points[0].output->snapshot->result).hp_result->tp_result.temperature_K,4000,.01,"charged FIX HP temperature");
    check_charged(std::get<SingleSnapshot>(hp.points[0].output->snapshot->result).hp_result->tp_result,"HP");
    const auto uv=execute_dos(parse_dos("<Ion>V="+vol+",U="+u+",[O]=2,FIX=+1*O-.001,e--.001;"),opts,data);
    check(uv.status=="complete" && uv.points[0].uv_result,"charged FIX UV");
    near(uv.points[0].uv_result->tv_result.temperature_K,4000,.01,"charged FIX UV temperature");
    check_charged(uv.points[0].uv_result->tv_result,"UV");
    DosOptions automatic_interval;automatic_interval.t_min=3900;automatic_interval.t_max=4100;
    const auto auto_hp=execute_dos(parse_dos("<Ion>P=.1,I="+h+",[O]=2,FIX=+1*O-.001,e--.001;"),automatic_interval,data);
    check(auto_hp.status=="complete" && auto_hp.points[0].output,"automatic charged FIX HP");
    check_charged(std::get<SingleSnapshot>(auto_hp.points[0].output->snapshot->result).hp_result->tp_result,"auto HP");
    const auto auto_uv=execute_dos(parse_dos("<Ion>V="+vol+",U="+u+",[O]=2,FIX=+1*O-.001,e--.001;"),automatic_interval,data);
    check(auto_uv.status=="complete" && auto_uv.points[0].uv_result,"automatic charged FIX UV");
    check_charged(auto_uv.points[0].uv_result->tv_result,"auto UV");
    const auto partial=execute_dos(parse_dos("<Ion>P=.1,T=4000,180,[O]=2,FIX=+1*O-.001;"),fixed_neg_opts,data);
    check(partial.status=="partial" && partial.points[0].output && !partial.points[1].output && !partial.points[1].error.empty(),"charged FIX partial temperature series");
    const auto excessive=execute_dos(parse_dos("<Ion>P=.1,T=4000,[O]=2,FIX=+1*O-3;"),opts,data);
    check(excessive.status=="failed" && !excessive.points[0].error.empty(),"charged FIX element excess");
}

void verify_segment_preparation(const std::vector<Species>& data) {
    const auto coord=[](const SegmentPointInput& p,const std::string& name) {
        for(const auto& item:p.coordinates)if(item.first==name)return item.second;
        throw std::runtime_error("prepared coordinate missing: "+name);
    };
    auto tp=prepare_dos_segment_inputs(parse_dos("<Noion>P=.1,T=2000,[H]=2;"),data);
    check(tp.size()==1 && tp[0].input_error.find("Segmented search supports only")!=std::string::npos && tp[0].input_error.find("P,S")!=std::string::npos && tp[0].input_error.find("V,S")!=std::string::npos,"TP silently accepted by segment preparation");
    near(coord(tp[0],"P"),.1,1e-15,"TP P coordinate");near(coord(tp[0],"T"),2000,0,"TP T coordinate");
    auto hp=prepare_dos_segment_inputs(parse_dos("<Noion<InTE>P=1,2,I=100,200,[H]=2;"),data);
    check(hp.size()==4,"prepared HP 2D size");
    for(size_t i=0;i<4;++i) {
        near(coord(hp[i],"P"),(i/2+1)*.0980665,1e-15,"prepared 2D P");
        near(coord(hp[i],"I"),(i%2+1)*100*4.184,1e-10,"prepared 2D I");
        near(hp[i].pressure_Pa,coord(hp[i],"P")*1e6,1e-8,"prepared HP pressure SI");
        near(hp[i].target_energy_J,coord(hp[i],"I")*1000,1e-8,"prepared HP energy SI");
        check(hp[i].index==i && hp[i].mode==SegmentMode::hp && hp[i].input_error.empty(),"prepared HP point");
    }
    auto uv=prepare_dos_segment_inputs(parse_dos("<Noion>V=1,2,U=1000,[O]=2;"),data);
    check(uv.size()==2 && uv[0].mode==SegmentMode::uv,"prepared UV mode");
    near(uv[1].volume_m3,2,0,"prepared UV volume");near(uv[1].target_energy_J,1e6,0,"prepared UV energy");
    auto component=prepare_dos_segment_inputs(parse_dos("<Noion>P=.1,.2,I=0,(N1%N2[1000]),(N2%O2[2000]),N1=75,N2=25;"),data);
    check(component.size()==2 && component[1].input_error.empty(),"constant N preparation");
    near(coord(component[1],"N1"),75,0,"prepared N1");near(coord(component[1],"N2"),25,0,"prepared N2");
    near(coord(component[1],"I"),1250,1e-12,"prepared component energy");near(component[1].target_energy_J,1250000,1e-6,"prepared component SI energy");
    auto partial=prepare_dos_segment_inputs(parse_dos("<Noion>P=.1,I=1000,(N1%N2),(N2%O2),N1=0,50,N2=0,50;"),data);
    check(partial.size()==2 && !partial[0].input_error.empty() && partial[1].input_error.empty(),"prepared N partial errors");
    near(coord(partial[0],"N1"),0,0,"failed point N1 retained");near(coord(partial[1],"N2"),50,0,"successful point N2 retained");
    auto fueljob=parse_dos("<Noion>P=.1,I=0,FUEL=(H2[1000]),OX=(O2[2000]),ALPHA=.5,1;");
    auto fuel=prepare_dos_segment_inputs(fueljob,data);
    check(fuel.size()==2,"prepared ALPHA count");
    for(size_t i=0;i<fuel.size();++i) {
        near(coord(fuel[i],"ALPHA"),fueljob.fuel_points[i].alpha,0,"prepared ALPHA coordinate");
        near(fuel[i].target_energy_J,*fueljob.fuel_points[i].energy_kJ_kg*1000,1e-8,"prepared ALPHA energy");
        check(fuel[i].element_moles==fueljob.fuel_points[i].elements,"prepared ALPHA elements");
    }
    auto fuel_uv=prepare_dos_segment_inputs(parse_dos(
        "<Noion<InTE<Step>U=0,100,V=1,1,2,FUEL=(H2[-250]),OX=(O2[-1000]),ALPHA=.5,2;"),data);
    check(fuel_uv.size()==4,"fuel UV retained V Step and collapsed U list");
    for(size_t i=0;i<fuel_uv.size();++i) {
        const double alpha=i<2?.5:2;
        const double ratio=.5*alpha*31.9988/2.01588;
        const double energy=4.184*(-250-1000*ratio)/(1+ratio);
        near(coord(fuel_uv[i],"ALPHA"),alpha,0,"prepared UV ALPHA");
        near(coord(fuel_uv[i],"V"),1+i%2,0,"prepared fuel V Step");
        near(coord(fuel_uv[i],"U"),energy,1e-10,"prepared fuel U from technical units");
        near(fuel_uv[i].target_energy_J,energy*1000,1e-6,"prepared fuel U in joules");
    }
    auto ion=prepare_dos_segment_inputs(parse_dos("<Ion>P=.1,I=1000,[O]=2,FIX=+1*O-.001,e--.001,DEL=-1*O2;"),data);
    check(ion.size()==1 && ion[0].ionized && ion[0].fixed_species.size()==2 && ion[0].excluded_species==std::vector<std::string>{"O2-"},"prepared ion FIX/DEL");
    check(ion[0].fixed_species[0].first=="O+" && ion[0].fixed_species[1].first=="e-","prepared FIX resolution");
    auto excess=prepare_dos_segment_inputs(parse_dos("<Noion>P=.1,I=1000,(N1%H2),(N2%O2),N1=0,50,N2=100,50,FIX=H2-1;"),data);
    check(excess.size()==2 && !excess[0].input_error.empty() && excess[1].input_error.empty(),"prepared per-point FIX excess");
    near(coord(excess[0],"N1"),0,0,"failed FIX coordinates retained");
}

void verify_small_pressure_report() {
    const std::string source="<Noion>V=1,T=1800,[Ar]=1;";
    const auto report=[&](const std::string& p,bool wide=false) {
        // The wider U row belongs to the MgCl report at 700 K. Keep
        // its corresponding enthalpy so the missing sign can be verified.
        const std::string pressure="      P="+p+(wide
            ? "    T=700          V=1            S=1.76417      I=-5038.78 "
            : "    T=1800         V=1            S=2.19226      I=1602.18  ");
        std::string energy=wide
            ? "      U=?5038.78     M=16.7342     Cp=0.926544     k=1          Cp\"=-0.18e+14"
            : "      U=?602.18      M=14.7367     Cp=0.869684     k=1          Cp\"=-0.12e+14";
        check(pressure.size()==77 && energy.size()==77,"invalid fixed-width SI fixture");
        energy[8]='\0';
        return "Исходные данные\r\n"+source+"\r\nХарактеристики равновесия - СИ\r\n"+pressure+"\r\n"+energy+"\r\n";
    };
    for (const auto& text:{report("0.1235e-5"),report("0.1003e-5",true),report("0.1584e-7"),report("0.107e-14")}) {
        const auto automatic=decode_dos_document(text);
        check(automatic.from_report && automatic.text==source && decode_dos_report_file(text).text==source,
              "failed to recover source from SI report with small P and NUL in U");
    }
    const auto reject=[](const std::string& text) {
        try { (void)decode_dos_report_file(text); }
        catch (const std::runtime_error& error) {
            check(std::string(error.what()).find("NUL")!=std::string::npos,"unexpected report diagnostic");
            return;
        }
        throw std::runtime_error("unexpected NUL accepted in SI report");
    };
    for (const auto* p:{"0.1235e+5","0.1235E-5","0.1235e- ","0.1235e-x","0.12x5e-5","0.123e-05",
                        "0.12e-123","1.1235e-5","0.123e-5 "}) reject(report(p));
    auto wrong_energy=report("0.1003e-5",true);
    wrong_energy.replace(wrong_energy.find("I=-5038.78"),10,"I=1602.18 ");
    reject(wrong_energy);
    auto other_column=report("0.1235e-5");
    other_column.replace(other_column.find("T=1800 "),11,"T=0.1235e-5");
    reject(other_column);
    auto stray=report("0.1235e-5");
    stray[stray.find("e-5")+2]='\0';
    reject(stray);

    // ASTRA EXAMPLE3 mixes Latin and Cyrillic letters in the SI heading.
    // Only the result table contains NUL bytes. Keep the input unchanged.
    const std::string legacy_heading="Xapaктepиcтики paвновесия - СИ";
    const auto legacy_report=[&](const std::string& title,const std::string& heading) {
        std::string text=title+"\r\n"+source+"\r\n";
        for(const auto* digits:{"37.121","85.573","49.928","24.522","06.087"}) {
            text+=heading+"\r\n"
                "      P=0.5586       T=1300         V=0.01         S=3.49326      I=1029.87  \r\n"
                "      U=1024.29      M=29.4109     Cp=0.965169     k=1.00447    Cp\"=387.151  \r\n"
                "     k\"=";
            text+='\0';
            text+=digits;
            text+="      A=34.5412     Mu=0.0000221   Lt=0.0195189  Lt\"=-0.249749\r\n";
        }
        return text;
    };
    const auto legacy=legacy_report("Исходные данные",legacy_heading);
    const auto legacy866=legacy_report("\x88\xe1\xe5\xae\xa4\xad\xeb\xa5 \xa4\xa0\xad\xad\xeb\xa5",
        "Xapa\xaa\xe2" "ep\xa8" "c\xe2\xa8\xaa\xa8 pa\xa2\xad\xae\xa2\xa5\xe1\xa8\xef - \x91\x88");
    for(const auto* text:{&legacy,&legacy866}) {
        const auto input=decode_dos_document(*text);
        check(input.from_report && input.text==source && decode_dos_report_file(*text).text==source,
              "mixed-script SI heading with five padded k fields");
    }
    for(const auto* token:{"Xapa","37.121","06.087","Mu=","Cp=","T=1300"}) {
        auto broken=legacy;
        broken.at(broken.find(token))='?';
        reject(broken);
    }
    for(const auto* digits:{".12345","123.45","01.2  "}) {
        auto broken=legacy;
        broken.replace(broken.find("37.121"),6,digits);
        reject(broken);
    }

    // The DOS C/O table has a missing sign on U and a one-digit
    // exponent on Cp". Preserve the strict field and row widths.
    std::string carbon="Исходные данные\r\n"+source+"\r\nХарактеристики равновесия - СИ\r\n"
        "      P=0.592019     T=2000         V=1            S=8.69899      I=-1936.13 \r\n"
        "      U=?2528.15     M=35.701      Cp=1.29673      k=1.2958     Cp\"=-0.164e+8\r\n";
    carbon[carbon.find('?')]='\0';
    check(decode_dos_document(carbon).text==source && decode_dos_report_file(carbon).text==source,
          "DOS C/O report with one-digit Cp exponent");
    for(const auto* value:{"-0.164e+x","-0.164e+0","-0.164e8 ","-0.16xe+8","-0.164e+18"}) {
        auto invalid=carbon;
        invalid.replace(invalid.find("-0.164e+8"),9,value);
        reject(invalid);
    }

    // Cu/O/Ar reports use a short Z row with a missing leading zero.
    const std::string cu="<Noion>P=.1,T=600,[Cu]=1,[O]=.5,[Ar]=4;";
    const std::string si="Исходные данные\r\n"+cu+"\r\nХарактеристики равновесия - СИ\r\n"
        "      P=0.1          T=600          V=0.862598     S=3.23195      I=-220.706 \r\n"
        "      U=-306.966     M=19.4521     Cp=0.517884     k=1.38428    Cp\"=0.517884 \r\n"
        "     k\"=1.38428      A=345.55      Mu=0.0000373   Lt=0.0291416  Lt\"=0.0291416\r\n"
        "     MM=51.4084   Cp.г=0.520328   k.г=1.6667    MM.г=39.948     R.г=208.137  \r\n";
    const auto z_report=[&](const std::string& bm) {
        std::string line="      Z=?.30927     Пл=0           Bm="+bm;
        line[8]='\0';
        return si+line+"\r\n                  Содержание компонентов - мoль/кг             \r\n";
    };
    for (const auto* bm:{"-0.58e-17","-0.53e-18","-0.20e-16","-0.49e-17"}) {
        const auto text=z_report(bm);
        const auto automatic=decode_dos_document(text);
        check(automatic.from_report && automatic.text==cu && decode_dos_report_file(text).text==cu,
              "failed to recover source from an SI report with a NUL in Z");
    }
    for (const auto* bm:{"-0.5e-17","-0.5xe-17","-0.08e-17","-0.58e+17","-0.58e-1x","-0.58e-07","-0.58e-17 "})
        reject(z_report(bm));
    const auto valid=z_report("-0.58e-17");
    for (const auto* token:{"Z=",".30927","30927"," Пл=","Bm=","- СИ","V=0.862598","M=19.4521","Mu=",
                             "MM.г=","208.137","- мoль/кг"}) {
        auto broken=valid;
        broken.at(broken.find(token))='?';
        reject(broken);
    }
    reject("Исходные данные\r\n"+cu+"\r\n"+valid.substr(si.size()));
    auto shifted=valid;
    std::swap(shifted.at(si.size()+8),shifted.at(si.size()+9));
    reject(shifted);
    auto extra=valid;
    extra.at(extra.find("Bm=")+4)='\0';
    reject(extra);
    auto in_source=valid;
    in_source.at(in_source.find("T=600")+2)='\0';
    reject(in_source);

    // At 500 K ASTRA prints a single fractional digit for the silicate
    // mixture. The other SI columns constrain the missing-zero layout.
    const std::string silicate="<Ion<InSI<PrSI<PrM<PrFull>P=.1,T=500,(90%CaMgSi2O6),(10%Ar);";
    std::string short_z="Исходные данные\r\n"+silicate+"\r\nХарактеристики равновесия - СИ\r\n"
        "      P=0.1          T=500          V=0.104068     S=1.44576      I=-13060.4 \r\n"
        "      U=-13070.8     M=10.8153     Cp=0.925649     k=1.023      Cp\"=0.925649 \r\n"
        "     k\"=1.023        A=103.179     Mu=0.000033    Lt=0.0257618  Lt\"=0.0257618\r\n"
        "     MM=92.4617   Cp.г=0.520328   k.г=1.6667    MM.г=39.948     R.г=208.137  \r\n"
        "      Z=?.9         Пл=0           Bm=-0.32e-13\r\n"
        "                  Содержание компонентов - мoль/кг             \r\n";
    short_z.at(short_z.find('?'))='\0';
    const auto recovered=decode_dos_document(short_z);
    check(recovered.from_report && recovered.text==silicate && decode_dos_report_file(short_z).text==silicate,
          "failed to recover source from a one-decimal SI Z row");
    for(const auto* field:{".8   ",".90  ",".9 1 ",".0   ",".    "}) {
        auto broken=short_z;
        broken.replace(broken.find(".9   "),5,field);
        reject(broken);
    }
    for(const auto* token:{"0.104068","208.137","- СИ","- мoль/кг","-0.32e-13"}) {
        auto broken=short_z;
        broken.at(broken.find(token))='1';
        reject(broken);
    }
    auto truncated=valid;
    truncated.replace(truncated.find(".30927"),6,".3    ");
    reject(truncated);
}

void verify_vs_parser() {
        const auto vs=parse_dos("<Noion>V=1,S=7,[N]=2;");
        check(vs.vs && !vs.ps && !vs.hp && !vs.tv && !vs.uv && vs.volume_m3_kg==1 && vs.entropy_kJ_kg_K==7,"V,S scalar parsing");
        const auto vs_te=parse_dos("<Noion<InTE>S=-2,V=1,[N]=2;");
        near(vs_te.entropy_kJ_kg_K,-8.368,1e-12,"V,S technical entropy");
        near(vs_te.volume_m3_kg,1,1e-15,"V,S technical volume unchanged");
        const auto vs_list=parse_dos("<Noion<List>V=1,2,S=1,2,3,[N]=2;");
        check(vs_list.axis=="V" && vs_list.axis2=="S" && vs_list.values==std::vector<double>({1,2}) && vs_list.values2==std::vector<double>({1,2,3}),"V,S two-axis List");
        const auto vs_step=parse_dos("<Noion<InTE<Step>V=1,2,S=1,.5,2,[N]=2;");
        check(vs_step.axis=="V" && vs_step.axis2=="S" && vs_step.values.size()==2 && vs_step.values2.size()==3,"V,S two-axis Step");
        near(vs_step.values2[1],6.276,1e-12,"V,S technical entropy step");
        check(parse_dos("<Noion>S=0,V=1,(100%N2);").vs,"V,S zero entropy");
        rejected("<Noion>V=0,S=1,[N]=2;","V,S zero volume");
        rejected("<Noion>V=1,S=1e308,[N]=2;","V,S entropy overflow");
        rejected("<Noion>V=1,S=1,1e308,[N]=2;","V,S entropy series overflow");
        const auto vs_fixed=parse_dos("<Noion>V=1,S=1,[C]=1,FIX=k*C-1;");
        check(vs_fixed.vs && vs_fixed.fixed_species.at(0).condensed,"V,S condensed FIX");
        const auto vs_ignored=[](const DosJob& job) {return std::any_of(job.warnings.begin(),job.warnings.end(),[](const std::string& w){return w.find("energies are not used in V,S")!=std::string::npos;});};
        check(vs_ignored(parse_dos("<Noion>V=1,S=7,(100%N2[50]);")),"V,S component energy warning");
        check(vs_ignored(parse_dos("<Noion>V=1,S=7,(N1%N2[50]),(N2%O2),N1=50,60,N2=50,40;")),"V,S composition-series energy warning");
        check(vs_ignored(parse_dos("<Noion>V=1,S=7,FUEL=(H2[50]),OX=(O2),ALPHA=1;")),"V,S fuel energy warning");
        check(!vs_ignored(parse_dos("<Noion>V=1,S=7,(100%N2);")),"V,S spurious warning");
        const auto ps_plan=prepare_dos_segment_inputs(parse_dos("<Noion>P=.1,S=7,(100%N2);"),nasa_species());
        const auto vs_plan=prepare_dos_segment_inputs(parse_dos("<Noion>V=2,S=7,(100%N2);"),nasa_species());
        check(ps_plan.size()==1 && ps_plan[0].input_error.empty() && ps_plan[0].mode==SegmentMode::ps && ps_plan[0].target_entropy_J_per_K==7000 && ps_plan[0].coordinates==std::vector<std::pair<std::string,double>>({{"P",.1},{"S",7}}),"P,S segment coordinates and units");
        check(vs_plan.size()==1 && vs_plan[0].input_error.empty() && vs_plan[0].mode==SegmentMode::vs && vs_plan[0].target_entropy_J_per_K==7000 && vs_plan[0].coordinates==std::vector<std::pair<std::string,double>>({{"V",2},{"S",7}}),"V,S segment coordinates and units");
}

void verify_entropy_parser() {
        const auto ps=parse_dos("<Noion>P=.1,S=7,[N]=2;");
        check(ps.ps && !ps.hp && !ps.tv && !ps.uv && ps.entropy_kJ_kg_K==7 && ps.pressure_MPa==.1,"P,S scalar parsing");
        const auto ps_te=parse_dos("<Noion<InTE>S=-2,P=1,[N]=2;");
        near(ps_te.entropy_kJ_kg_K,-8.368,1e-12,"technical entropy conversion");
        near(ps_te.pressure_MPa,.0980665,1e-15,"technical entropy pressure");
        const auto ps_list=parse_dos("<Noion<List>P=.1,.2,S=1,2,3,[N]=2;");
        check(ps_list.axis=="P" && ps_list.axis2=="S" && ps_list.values.size()==2 && ps_list.values2==std::vector<double>({1,2,3}),"P,S two-axis List");
        const auto ps_step=parse_dos("<Noion<InTE<Step>P=1,2,S=1,.5,2,[N]=2;");
        check(ps_step.axis=="P" && ps_step.axis2=="S" && ps_step.values.size()==2 && ps_step.values2.size()==3,"P,S two-axis Step");
        near(ps_step.values2[1],6.276,1e-12,"technical entropy step conversion");
        check(parse_dos("<Noion>S=0,P=.1,(100%N2); ").ps,"zero entropy accepted");
        rejected("<Noion>P=.1,S=1e308,[N]=2;","entropy joule conversion overflow");
        rejected("<Noion<InTE>P=.1,S=1e308,[N]=2;","technical entropy conversion overflow");
        rejected("<Noion>P=.1,S=1,1e308,[N]=2;","entropy series overflow");
        verify_vs_parser();
        rejected("<Noion>P=.1,T=1000,S=1,[N]=2;","three state parameters");
        const auto ps_ignored=[](const DosJob& job) {
            return std::any_of(job.warnings.begin(),job.warnings.end(),[](const std::string& w){return w.find("energies are not used in P,S")!=std::string::npos;});
        };
        check(ps_ignored(parse_dos("<Noion>P=.1,S=7,(100%N2[50]);")),"P,S scalar component energy warning");
        const auto ps_scalar_energy=parse_dos("<Noion>P=.1,S=7,(100%N2[50]);");
        check(std::none_of(ps_scalar_energy.warnings.begin(),ps_scalar_energy.warnings.end(),[](const std::string& w){return w.find("fixed-temperature")!=std::string::npos;}),"P,S must not claim fixed temperature");
        check(ps_ignored(parse_dos("<Noion>P=.1,S=7,(N1%N2[50]),(N2%O2),N1=50,60,N2=50,40;")),"P,S composition-series component energy warning");
        check(ps_ignored(parse_dos("<Noion>P=.1,S=7,FUEL=(H2[50]),OX=(O2),ALPHA=1;")),"P,S fuel component energy warning");
        check(!ps_ignored(parse_dos("<Noion>P=.1,S=7,(100%N2);")),"P,S spurious component energy warning");
        check(!ps_ignored(parse_dos("<Noion>P=.1,T=1000,(100%N2[50]);")),"P,T component energy behavior changed");
}

static void verify_mx_publication_budget() {
    const auto job=parse_dos("<Noion>P=.45,T=1299,1300,1301,[K]=1,[Na]=1,MX1=K*K,K*Na;");
    DosOptions opts;
    opts.candidates={"K","Na","K2","Na2","KNa","K(L)","Na(L)"};
    using Reason=CalculationCancelled::Reason;
    // The series clock starts before DEL and the shared inverse catalog are
    // resolved. An interruption here still belongs to the first point.
    for(const bool inverse:{false,true})for(auto reason:{Reason::deadline,Reason::cancelled}) {
        const auto token=std::make_shared<CancellationState>();
        const auto input=parse_dos(inverse ?
            "<Noion>P=.45,I=300,400,500,[K]=1,[Na]=1,MX1=K*K,K*Na;" :
            "<Noion>P=.45,T=1299,1300,1301,[K]=1,[Na]=1,MX1=K*K,K*Na,DEL=Na2;");
        size_t ticks=0,visits=0;
        testing::ScopedBeforeMXPublish hook([&](DosPoint&){++visits;},[&] {
            auto now=CalculationBudget::TimePoint{};
            if(++ticks>=(inverse?3u:2u)) {
                if(reason==Reason::cancelled)token->cancel();
                else now+=std::chrono::seconds(5);
            }
            return now;
        });
        const auto result=execute_dos(input,{},nasa_species(),{solve,solve_hp},token);
        check(!visits && result.status=="failed" && result.points.size()==3 &&
              result.points.back().value==(inverse?500.:1301.),"MX interruption before the first point");
        for(size_t i=0;i<result.points.size();++i) {
            const auto& point=result.points[i];
            check(point.index==i && point.skipped==(i>0) && !point.has_full_result() &&
                  point.error==CalculationCancelled(reason).what(),"MX initial selection lost stop reason");
        }
        const auto points=parse(dos_json(result)).object.at("points").array;
        check(points.front().object.at("status").text=="error" && points.back().object.at("status").text=="skipped",
              "MX initial selection interruption in JSON");
    }
    // Both points fit individually. Their combined time reaches the shared
    // five-second limit exactly when publishing the second result.
    {
        CalculationBudget::TimePoint now{};
        size_t visits=0;
        testing::ScopedBeforeMXPublish hook([&](DosPoint& point) {
            check(point.index==visits && point.has_full_result(),"MX stopped before the shared deadline");
            now+=std::chrono::milliseconds(visits++==0?4999:1);
        },[&]{return now;});
        const auto result=execute_dos(job,opts,nasa_species());
        const auto deadline=CalculationCancelled(Reason::deadline).what();
        check(visits==2 && result.points.size()==3 && result.points[0].has_full_result() &&
              !result.points[1].skipped && !result.points[1].has_full_result() &&
              result.points[1].error==deadline && result.points[2].skipped && result.points[2].error==deadline,
              "MX did not share the five-second budget across points");
    }
    for(bool multiple:{false,true})for(auto reason:{Reason::deadline,Reason::cancelled}) {
        const auto token=std::make_shared<CancellationState>();
        bool expired=false;
        size_t visits=0;
        testing::ScopedBeforeMXPublish hook([&](DosPoint& point) {
            ++visits;
            check(point.has_full_result(),"MX publication test did not reach a verified state: "+point.error);
            if(point.index!=1)return;
            // Reproduce the fields pending publication after source lookup
            // or after the multiple-root exception, without a local BAS file.
            if(multiple) {
                const auto& state=*std::get<SingleSnapshot>(point.output->snapshot->result).tp_result;
                point.temperature_candidates={state,state};
                point.temperature_candidates.back().temperature_K=std::nextafter(state.temperature_K,1301.);
                point.output.reset();
                point.error="multiple MX roots";
            } else {
                point.astra_intervals.push_back({"K",1200,1400,true,{}});
                point.ion_catalog_kind="ASTRA.BAS";
                point.ion_species_sources.push_back({"K","ASTRA.BAS",1200,1400,{}});
            }
            point.warnings.push_back("MX interval diagnostic");
            if(reason==Reason::deadline)expired=true;
            else token->cancel();
        },[&]{return expired ? (CalculationBudget::TimePoint::max)() : CalculationBudget::TimePoint{};});
        const auto result=execute_dos(job,opts,nasa_species(),{solve,solve_hp},token);
        check(visits==2 && result.status=="partial" && result.points.size()==3 &&
              result.points.front().has_full_result(),"MX interruption lost a completed point or continued");
        const auto& stopped=result.points.at(1);
        const auto& pending=result.points.at(2);
        check(!stopped.skipped && !stopped.output && stopped.temperature_candidates.empty() &&
              stopped.astra_intervals.empty() && stopped.ion_species_sources.empty() &&
              stopped.ion_catalog_kind.empty() && !stopped.warnings.empty() &&
              stopped.warnings.back()=="MX interval diagnostic",
              "interrupted MX published a result or lost search diagnostics");
        check(stopped.error==CalculationCancelled(reason).what() && pending.skipped &&
              pending.error==stopped.error && pending.value==1301. && !pending.output,
              "MX lost the stop reason or the pending temperature");
        const auto points=parse(dos_json(result)).object.at("points").array;
        check(points.size()==3 && points[0].object.at("status").text=="ok" && points[1].object.at("status").text=="error" &&
              !points[1].object.count("result") && !points[1].object.count("temperature_candidates") &&
              points[2].object.at("status").text=="skipped","MX interruption JSON published an unfinished point");
    }
}

static void verify_mx_interruption_after_root() {
    using Reason=CalculationCancelled::Reason;
    DosJob job;
    job.mx_catalog=std::make_shared<DosMxCatalog>();
    constexpr double lo=1200;
    // Interrupt either before the next representable temperature or at
    // the final checkpoint after the only root has been collected.
    for(double hi:{std::nextafter(lo,1300.),lo})for(auto reason:{Reason::deadline,Reason::cancelled}) {
        DosPoint point;
        const auto token=std::make_shared<CancellationState>();
        const CalculationBudget::TimePoint start{};
        const auto deadline=start+std::chrono::seconds(1);
        unsigned probes=0;
        CalculationBudget budget(deadline,[&] {
            return probes && reason==Reason::deadline ? deadline : start;
        },token);
        const auto solve_interval=[&](double first,double last,InverseDomain domain) {
            ++probes;
            check(first==lo && last==lo && domain==InverseDomain::table_node,"unexpected MX probe");
            SegmentAttempt root;
            root.status=SegmentAttemptStatus::root;
            root.reason.clear();
            root.hp.emplace().tp_result.temperature_K=first;
            if(reason==Reason::cancelled)token->cancel();
            return root;
        };
        try {
            (void)testing::solve_mx_segments_for_test(job,point,lo,hi,{},budget,solve_interval);
            throw std::runtime_error("MX returned a root from an interrupted search");
        } catch(const CalculationCancelled& e) {
            check(e.reason()==reason,"MX lost the interruption reason after a root");
        }
        check(probes==1 && point.temperature_candidates.empty(),"interrupted MX continued or published candidates");
    }
    // The binary restart normally resolves a phase cycle. Force a
    // persistent cycle on the second probe to keep testing this path.
    DosPoint partial;
    const auto stalled=[&](double first,double,InverseDomain) {
        if(first>lo)throw MXActiveSetStall("active-set cycle or unresolved progress");
        SegmentAttempt root;
        root.status=SegmentAttemptStatus::root;
        root.reason.clear();
        root.hp.emplace().tp_result.temperature_K=first;
        return root;
    };
    const auto root=testing::solve_mx_segments_for_test(job,partial,lo,std::nextafter(lo,1300.),{},
                                                       CalculationBudget{},stalled);
    check(root.hp && root.hp->tp_result.temperature_K==lo && partial.warnings.size()==1 &&
          partial.warnings.front().find("active-set cycle")!=std::string::npos &&
          partial.warnings.front().find("на участке")!=std::string::npos,"MX lost a root after a cycle");
    DosPoint singular;
    const auto degenerate=[&](double first,double last,InverseDomain domain) {
        if(first>lo)throw TPSingularError("singular");
        return stalled(first,last,domain);
    };
    const auto recovered=testing::solve_mx_segments_for_test(job,singular,lo,std::nextafter(lo,1300.),{},
                                                            CalculationBudget{},degenerate);
    check(recovered.hp && recovered.hp->tp_result.temperature_K==lo && singular.warnings.size()==1 &&
          singular.warnings.front().find("singular")!=std::string::npos &&
          singular.warnings.front().find("на участке")!=std::string::npos,"MX lost a root after singularity");
    for(bool ionized:{false,true}) {
        DosPoint traces;
        const auto unverified=[&](double first,double last,InverseDomain domain) {
            if(first==lo)return stalled(first,last,domain);
            if(ionized)throw TPSingularError(mx_trace_balance_failure);
            throw MXActiveSetStall(mx_trace_balance_failure);
        };
        const auto earlier=testing::solve_mx_segments_for_test(job,traces,lo,std::nextafter(lo,1300.),{},
                                                              CalculationBudget{},unverified);
        check(earlier.hp && earlier.hp->tp_result.temperature_K==lo && traces.warnings.size()==1 &&
              traces.warnings[0].find("баланс следовых количеств")!=std::string::npos &&
              traces.warnings[0].find("вырожденная")==std::string::npos &&
              traces.warnings[0].find("набор активных фаз")==std::string::npos,"MX mislabeled trace failure");
    }
    // A failed lower endpoint cannot rule out a solution to its right.
    const double upper=std::nextafter(lo,1300.);
    for(bool cycle:{false,true}) {
        // An unresolved search without any verified state must not be
        // reported as a successful search proving the absence of a root.
        DosPoint failed;
        const auto failure=[&](double,double,InverseDomain)->SegmentAttempt {
            if(cycle)throw MXActiveSetStall("active-set cycle");
            throw TPSingularError("singular");
        };
        bool unresolved=false;
        try {
            (void)testing::solve_mx_segments_for_test(job,failed,lo,upper,{},CalculationBudget{},failure);
        } catch(const std::runtime_error& e) {
            unresolved=std::string(e.what()).find("поиск не завершён")!=std::string::npos;
        }
        check(unresolved && !failed.has_full_result() && failed.temperature_candidates.empty() &&
              failed.warnings.size()==2 && std::all_of(failed.warnings.begin(),failed.warnings.end(),[&](const auto& w){
                  return w.find("на участке")!=std::string::npos &&
                         w.find(cycle?"active-set cycle":"singular")!=std::string::npos;
              }),"MX lost diagnostics when all probes failed");
        DosPoint later;
        const auto initial_failure=[&](double first,double,InverseDomain) {
            if(first==lo) {
                if(cycle)throw MXActiveSetStall("active-set cycle");
                throw TPSingularError("singular");
            }
            SegmentAttempt result;
            result.status=SegmentAttemptStatus::root;
            result.reason.clear();
            result.hp.emplace().tp_result.temperature_K=first;
            return result;
        };
        const auto verified=testing::solve_mx_segments_for_test(job,later,lo,upper,{},CalculationBudget{},initial_failure);
        check(verified.hp && verified.hp->tp_result.temperature_K==upper && later.warnings.size()==1 &&
              later.warnings.front().find("на участке 1200–1200 К")!=std::string::npos &&
              later.warnings.front().find(cycle?"active-set cycle":"singular")!=std::string::npos,
              "MX lost the later root or extended the failed interval to include it");
    }
    DosPoint limited;
    const auto pressure=[&](double first,double last,InverseDomain domain) {
        if(first>lo)throw MXPressureResolutionError();
        return stalled(first,last,domain);
    };
    const auto kept=testing::solve_mx_segments_for_test(job,limited,lo,std::nextafter(lo,1300.),{},
                                                       CalculationBudget{},pressure);
    check(kept.hp && kept.hp->tp_result.temperature_K==lo && limited.warnings.size()==1 &&
          limited.warnings.front().find("давление")!=std::string::npos &&
          limited.warnings.front().find("на участке")!=std::string::npos,"MX lost a root after pressure exhaustion");
}

int main() {
    try {
        verify_mx_interruption_after_root();
        verify_mx_publication_budget();
        const auto& data = nasa_species();
        check_nozzle_area_retry();
        {
            const auto custom=parse_dos("<Noion<Inbibl>P=.101325,T=1000,[H]=2;\nH,300,6000,40,5,0,0,0,0,0,0;\nH2,300,6000,60,7,0,0,0,0,0,0;\nENDEND");
            auto result=execute_dos(custom,DosOptions{},data);
            check(result.status=="partial" && result.thermodynamic_data.kind=="user_supplied_astra_unverified" && result.points.size()==1 && result.points[0].output,"Inbibl direct execution");
            const auto reject_job=[&](const DosJob& input,const CommandSolvers& solvers=CommandSolvers{solve,solve_hp}) {
                try {(void)execute_dos(input,DosOptions{},data,solvers);}catch(const std::exception&){return;}
                throw std::runtime_error("invalid Inbibl direct job accepted");
            };
            auto invalid=custom;invalid.astra_user_species.reset();reject_job(invalid);
            invalid=custom;invalid.astra_user_database=false;reject_job(invalid);
            invalid=custom;invalid.ionized=true;reject_job(invalid);
            invalid=custom;invalid.hp=true;reject_job(invalid);
            invalid=custom;invalid.no_sol=true;reject_job(invalid);
            invalid=custom;invalid.axis="T";invalid.values={1000,-1500};reject_job(invalid);
            auto poisoned=std::make_shared<std::vector<Species>>(*custom.astra_user_species);
            poisoned->front().charge=1;invalid=custom;invalid.astra_user_species=poisoned;reject_job(invalid);
            reject_job(custom,CommandSolvers{[](const Request& r,const std::vector<Species>& s){return solve(r,s);},solve_hp});
            auto cancelled=std::make_shared<CancellationState>();cancelled->cancel();bool stopped=false;
            try {(void)execute_dos(custom,DosOptions{},data,CommandSolvers{solve,solve_hp},cancelled);}catch(const CalculationCancelled&){stopped=true;}
            check(stopped,"Inbibl cancellation not propagated");
        }
        {
            const auto source="<Noion<Incomp>P=.1,T=1500,[H]=2;\nH2,1000,2000,60,7,0,0,0,0,0,0;\nEND";
            const auto overlay=parse_dos(source);
            const auto original=find_species(data,"H2");
            const auto original_properties=nasa_properties(original,1500);
            const auto ordinary=parse_dos("<Noion>P=.1,T=1500,[H]=2;");
            const auto before=execute_dos(ordinary,DosOptions{{"H2"}},data);
            check(before.status=="complete" && before.points.size()==1 && before.points[0].output,"NASA baseline missing");
            const auto result=execute_dos(overlay,DosOptions{{"H2"}},data);
            check(result.status=="partial" && result.astra_overlay && result.astra_overlay->active && result.astra_overlay->species=="H2","Incomp direct result");
            for(const auto* temperature:{"799","800","1200","1201"}) {
                const std::string source=std::string("<Noion<Incomp>P=.101325,T=")+temperature+
                    ",[H]=2;H3,800,1200,75,9,0,0,0,0,0,500;END";
                const auto input=parse_dos(source);
                const auto output=execute_dos(input,DosOptions{},data);
                const bool in_range=std::string(temperature)=="800" || std::string(temperature)=="1200";
                check(output.status=="partial" && output.points[0].output && output.astra_overlays.size()==1 &&
                      output.astra_overlays[0].species=="H3" && output.astra_overlays[0].active &&
                      output.astra_overlays[0].kind==(in_range?"added":"extrapolated") &&
                      output.astra_overlays[0].minimum_K==800 && output.astra_overlays[0].maximum_K==1200 &&
                      input.astra_user_species->front().intervals.front().minimum_K==800 &&
                      output.job.astra_user_species->front().intervals.front().maximum_K==1200,
                      "Incomp new species snapshot and interval");
                bool missing=false;try {(void)find_species(data,"H3");}catch(const std::exception&){missing=true;}
                check(missing,"Incomp new species changed pinned NASA");
                const auto manual=execute_dos(input,DosOptions{{"H3"}},data);
                check(manual.points.at(0).output.has_value(),"Incomp extrapolated manual species unavailable");
            }
            {
                const auto mixed=parse_dos("<Noion<Incomp>P=.101325,T=1201,[H]=2;H2,300,1200,60,7,0,0,0,0,0,2000;"
                    "H3,800,1200,75,9,0,0,0,0,0,500;H3,1400,1600,75,9,0,0,0,0,0,500;END");
                const auto output=execute_dos(mixed,DosOptions{},data);
                check(output.astra_overlays.size()==3 && output.astra_overlays[0].kind=="replace" &&
                      !output.astra_overlays[0].active && output.astra_overlays[1].kind=="omitted" &&
                      output.astra_overlays[2].kind=="omitted", "Incomp mixed interior gap metadata");
                bool unavailable=false;
                try {(void)execute_dos(mixed,DosOptions{{"H3"}},data);}catch(const std::exception& e){unavailable=std::string(e.what()).find("H3 unavailable")!=std::string::npos;}
                check(unavailable,"Incomp interior gap explicit candidate must fail");
            }
            for(const auto& temperature:std::vector<std::pair<std::string,std::pair<bool,bool>>>{{"800",{true,true}},{"1001",{false,true}},{"1201",{false,false}}}) {
                const std::string source="<Noion<Incomp>P=.101325,T="+temperature.first+",[H]=2;H,300,1000,40,6,0,0,0,0,0,1000;h2,800,1200,60,7,0,0,0,0,0,2000;END";
                const auto input=parse_dos(source);
                for(const auto& candidates:std::vector<std::vector<std::string>>{{"H","H2"},{}}) {
                    const auto output=execute_dos(input,DosOptions{candidates},data);
                    check(output.status=="partial" && output.points[0].output && !output.astra_overlay && output.astra_overlays.size()==2 &&
                          output.astra_overlays[0].species=="H" && output.astra_overlays[0].canonical_species=="H" &&
                          output.astra_overlays[1].species=="h2" && output.astra_overlays[1].canonical_species=="H2" &&
                          output.astra_overlays[0].active==temperature.second.first && output.astra_overlays[1].active==temperature.second.second &&
                          output.job.source==source && output.job.astra_user_species->at(1).name=="h2","Incomp multiple direct metadata");
                    check(dos_json(output).find("\"astra_overlays\"")!=std::string::npos && dos_report(output).find("h2 (H2)")!=std::string::npos,"Incomp multiple report");
                }
            }
            for(const auto* temperature:{"1000","2000","2001"}) {
                const std::string prefix=std::string("<Noion<Incomp>P=.1,T=")+temperature+",[H]=2;";
                const std::string suffix=",1000,2000,60,7,0,0,0,0,0,0;END";
                const auto upper=parse_dos(prefix+"H2"+suffix);
                const auto lower=parse_dos(prefix+"h2"+suffix);
                const auto a=execute_dos(upper,DosOptions{{"H2"}},data);
                const auto b=execute_dos(lower,DosOptions{{"H2"}},data);
                check(a.status=="partial" && b.status=="partial" && a.points[0].output && b.points[0].output &&
                      a.points[0].output->text==b.points[0].output->text && a.astra_overlay && b.astra_overlay &&
                      a.astra_overlay->active==b.astra_overlay->active && b.astra_overlay->species=="h2" &&
                      b.job.source==lower.source && b.job.astra_user_species->front().name=="h2","Incomp lowercase direct equivalence");
                const auto auto_upper=execute_dos(upper,DosOptions{},data);
                const auto auto_lower=execute_dos(lower,DosOptions{},data);
                check(auto_upper.status=="partial" && auto_lower.status=="partial" && auto_upper.points[0].output &&
                      auto_lower.points[0].output && auto_upper.points[0].output->text==auto_lower.points[0].output->text,
                      "Incomp lowercase automatic equivalence");
            }
            for(const auto& item:std::vector<std::pair<std::string,std::string>>{{"C1O","CO"},{"N1O","NO"}}) {
                const auto original_gas=find_species(data,item.second);
                for(const auto* temperature:{"1000","2000","2001"}) {
                    const std::string source=std::string("<Noion<Incomp>P=.1,T=")+temperature+
                        (item.second=="CO"?",[C]=1,[O]=1;":",[N]=1,[O]=1;")+item.first+",1000,2000,60,7,0,0,0,0,0,0;END";
                    const auto input=parse_dos(source);
                    for(const auto& candidates:std::vector<std::vector<std::string>>{{item.second},{}}) {
                        const auto output=execute_dos(input,DosOptions{candidates},data);
                        check(output.status=="partial" && output.points[0].output && output.astra_overlay &&
                              output.astra_overlay->species==item.first &&
                              output.astra_overlay->active==(std::string(temperature)!="2001") &&
                              output.job.source==source && output.job.astra_user_species->front().name==item.first,
                              "Incomp normalized formula result");
                        if(!candidates.empty()) {
                            const auto& gas=*std::get<SingleSnapshot>(output.points[0].output->snapshot->result).tp_result;
                            check(gas.amounts.size()==1 && gas.amounts[0].name==item.second && gas.amounts[0].moles>0,"Incomp normalized pure gas");
                            const double T=std::stod(temperature);
                            const double baseline=nasa_properties(original_gas,T).h_J_mol;
                            // f2=7 with all other enthalpy coefficients zero: H=7*4.184*T J/mol.
                            const double expected=std::string(temperature)=="2001"?baseline:7.0*4.184*T;
                            near(gas.properties.enthalpy_J/gas.amounts[0].moles,expected,1e-5,"Incomp normalized pure gas enthalpy");
                            if(std::string(temperature)!="2001")check(std::abs(expected-baseline)>1.0,"Incomp negative control indistinguishable");
                        }
                    }
                }
                const auto& unchanged=find_species(data,item.second);
                check(unchanged.atoms==original_gas.atoms && unchanged.intervals.size()==original_gas.intervals.size() &&
                      unchanged.intervals[0].coefficients==original_gas.intervals[0].coefficients,"Incomp normalized NASA changed");
            }
            for(const auto& mode:std::vector<std::pair<std::string,std::string>>{{"Inbibl","ENDEND"},{"Incomp","END"}}) {
                const std::string prefix="<Noion<"+mode.first;
                const std::string tail=",T=1000,[H]=2;H2,300,1200,60,7,0,0,0,0,0,2000;"+mode.second;
                const auto si=parse_dos(prefix+"<InSI>P=.0980665"+tail);
                for(const auto& input:std::vector<DosJob>{parse_dos(prefix+"<InTE>P=1"+tail),
                      parse_dos(prefix+"<InTE<InSI>P=.0980665"+tail),parse_dos(prefix+"<InSI<InTE>P=1"+tail)}) {
                    const auto a=execute_dos(si,DosOptions{{"H2"}},data);
                    const auto b=execute_dos(input,DosOptions{{"H2"}},data);
                    check(a.status=="partial" && b.status=="partial" && a.points[0].output && b.points[0].output,"InTE custom results");
                    const auto& x=*std::get<SingleSnapshot>(a.points[0].output->snapshot->result).tp_result;
                    const auto& y=*std::get<SingleSnapshot>(b.points[0].output->snapshot->result).tp_result;
                    near(x.pressure_Pa,98066.5,1e-7,"InTE custom pressure");
                    near(y.pressure_Pa,x.pressure_Pa,1e-7,"InTE pressure equivalence");
                    near(y.properties.enthalpy_J,x.properties.enthalpy_J,1e-7,"InTE enthalpy equivalence");
                    near(y.properties.entropy_J_per_K,x.properties.entropy_J_per_K,1e-7,"InTE entropy equivalence");
                    check(x.amounts.size()==y.amounts.size(),"InTE composition size");
                    for(size_t k=0;k<x.amounts.size();++k)near(y.amounts[k].moles,x.amounts[k].moles,1e-9,"InTE composition equivalence");
                }
            }
            const auto& after_record=find_species(data,"H2");
            check(after_record.name==original.name && after_record.atoms==original.atoms && after_record.condensed==original.condensed &&
                  after_record.synthetic==original.synthetic && after_record.synthetic_g_rt==original.synthetic_g_rt &&
                  after_record.reference==original.reference && after_record.charge==original.charge && after_record.intervals.size()==original.intervals.size(),"Incomp changed NASA record metadata");
            for(size_t i=0;i<original.intervals.size();++i) {
                const auto& a=after_record.intervals[i];const auto& b=original.intervals[i];
                check(a.minimum_K==b.minimum_K && a.maximum_K==b.maximum_K && a.coefficients==b.coefficients && a.origin==b.origin,"Incomp changed NASA coefficients");
            }
            const auto after_properties=nasa_properties(after_record,1500);
            check(after_properties.cp_J_mol_K==original_properties.cp_J_mol_K && after_properties.h_J_mol==original_properties.h_J_mol &&
                  after_properties.s_J_mol_K==original_properties.s_J_mol_K && after_properties.g_rt==original_properties.g_rt,"Incomp changed NASA properties");
            const auto after=execute_dos(ordinary,DosOptions{{"H2"}},data);
            check(after.status=="complete" && after.points.size()==1 && after.points[0].output && after.points[0].output->text==before.points[0].output->text,"Incomp changed subsequent NASA calculation");
            const auto reject=[&](const DosJob& input,const std::vector<Species>& input_data,const CommandSolvers& solvers=CommandSolvers{solve,solve_hp}) {
                try {(void)execute_dos(input,DosOptions{},input_data,solvers);}catch(const std::exception&){return;}
                throw std::runtime_error("invalid Incomp direct job accepted");
            };
            auto invalid=overlay;invalid.astra_user_database=true;reject(invalid,data);
            invalid=overlay;invalid.astra_user_species.reset();reject(invalid,data);
            invalid=overlay;invalid.hp=true;reject(invalid,data);
            auto clone=data;reject(overlay,clone);
            auto poisoned=std::make_shared<std::vector<Species>>(*overlay.astra_user_species);
            poisoned->front().atoms[*element_index("O")]=1;invalid=overlay;invalid.astra_user_species=poisoned;reject(invalid,data);
            reject(overlay,data,CommandSolvers{[](const Request& r,const std::vector<Species>& s){return solve(r,s);},solve_hp});
        }
        verify_axes(data);
        verify_element_composition_series(data);
        verify_zero_mass_portions();
        verify_manual_mass_columns();
        verify_trace_mass_portions();
        verify_he_ar_composition_grid(data);
        verify_segment_preparation(data);
        verify_entropy_parser();
        // Technical input units from ASTRA: 1 ata = 0.0980665 MPa,
        // 1 kcal/kg = 4.184 kJ/kg; output and calculation remain in SI.
        const auto technical_tp=parse_dos("<Noion<InTE>P=1,T=3000,[H]=2,[O]=1;");
        const auto si_tp=parse_dos("<Noion<InSI>P=.0980665,T=3000,[H]=2,[O]=1;");
        near(technical_tp.pressure_MPa,si_tp.pressure_MPa,1e-15,"technical pressure conversion");
        check(technical_tp.elements==si_tp.elements && !technical_tp.warnings.empty(),"technical TP composition and warning");
        const auto technical_list=parse_dos("<Noion<InTE<List>I=-3200,P=1,2,3,[H]=2,[O]=1;");
        check(technical_list.axis=="P" && technical_list.values.size()==3,"technical pressure list");
        near(technical_list.enthalpy_kJ_kg,-3200*4.184,1e-9,"technical enthalpy conversion");
        for(size_t i=0;i<3;i++)near(technical_list.values[i],(i+1)*.0980665,1e-15,"technical series pressure conversion");
        const auto technical_i=parse_dos("<Noion<InTE<Step>P=1,I=-3200,10,-3180,[H]=2,[O]=1;");
        near(parse_dos("<Noion<InSI<InTE<InSI>P=1,T=1000,[H]=2;").pressure_MPa,1,1e-15,"repeated input unit switches");
        near(parse_dos("<Noion<InTE<InSI<InTE>P=1,T=1000,[H]=2;").pressure_MPa,.0980665,1e-15,"last input unit wins");
        for(size_t i=0;i<3;i++)near(technical_i.values[i],(-3200+10*double(i))*4.184,1e-9,"technical series enthalpy conversion");
        const auto component_te=parse_dos("<Noion<InTE>P=1,I=0,(100%H2O[-3200]);");
        const auto component_si=parse_dos("<Noion<InSI>P=.0980665,I=0,(100%H2O[-13388.8]);");
        near(component_te.enthalpy_kJ_kg,component_si.enthalpy_kJ_kg,1e-9,"component enthalpy units");
        DosOptions water_opts;water_opts.candidates={"H2O"};water_opts.t_min=300;water_opts.t_max=1000;
        const auto te_calculation=execute_dos(component_te,water_opts,data),si_calculation=execute_dos(component_si,water_opts,data);
        check(te_calculation.status=="complete" && si_calculation.status=="complete","technical HP calculation");
        near(std::get<SingleSnapshot>(te_calculation.points[0].output->snapshot->result).hp_result->tp_result.temperature_K,
             std::get<SingleSnapshot>(si_calculation.points[0].output->snapshot->result).hp_result->tp_result.temperature_K,1e-7,"technical HP equals SI");
        const auto last_si=parse_dos("<Noion<InTE<InSI>P=1,T=3000,[H]=2,[O]=1;");
        near(last_si.pressure_MPa,1,0,"last input unit directive wins");
        rejected("<Noion<InTE>P=1,I=1e308,[H]=2,[O]=1;","technical enthalpy conversion overflow");
        rejected("<Noion<InTE>P=1,I=0,(100%H2O[1e308]);","technical component enthalpy conversion overflow");
        rejected("<Noion<InTE>P=1e-323,T=3000,[H]=2,[O]=1;","technical pressure conversion underflow");
        // ASTRA DEL uses formula semantics, not NASA spelling: N1H3 maps to NH3.
        const auto del_job=parse_dos("<Noion>P=.1,T=3000,[N]=2,DEL=N2;");
        DosOptions del_opts; del_opts.candidates={"N","N2"};
        const auto del_result=execute_dos(del_job,del_opts,data);
        check(del_result.status=="complete" && del_result.excluded_species==std::vector<std::string>{"N2"},"DEL N2 execution");
        check(del_result.points[0].candidates==std::vector<std::string>{"N"},"excluded species reached solver");
        const auto del_json=parse(dos_json(del_result));
        check(del_json.object.at("excluded_species").array[0].object.at("resolved").text=="N2" && dos_report(del_result).find("Исключённые вещества: N2 (N2)")!=std::string::npos,"DEL report and JSON");
        const auto del_auto=execute_dos(parse_dos("<Noion>DEL=N1H3,N2,P=.1,T=3000,[N]=2,[H]=4;"),DosOptions{},data);
        check(del_auto.excluded_species==std::vector<std::string>({"NH3","N2"}),"DEL ASTRA name mapping");
        for(const auto& name:del_auto.points[0].candidates)check(name!="NH3" && name!="N2","automatic DEL candidate removal");
        const auto del_condensed=execute_dos(parse_dos("<Noion>P=.1,T=3000,[C]=1,[O]=2,DEL=k*C;"),DosOptions{},data);
        check(del_condensed.excluded_species==std::vector<std::string>{"C(gr)"},"DEL condensed phase mapping");
        auto no_n2=data; no_n2.erase(std::remove_if(no_n2.begin(),no_n2.end(),[&](const Species& s){return !s.condensed && s.atoms==del_job.exclusions[0].atoms;}),no_n2.end());
        try { execute_dos(del_job,DosOptions{},no_n2); throw std::runtime_error("unknown DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("DEL species is unavailable")!=std::string::npos,"unknown DEL diagnostic");}
        try { DosOptions only;only.candidates={"N2"};execute_dos(del_job,only,data);throw std::runtime_error("all-excluded DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("DEL excludes all")!=std::string::npos,"all-excluded DEL diagnostic");}
        DosOptions incompatible; incompatible.candidates={"N2","H2"};
        const auto missing_balance=execute_dos(del_job,incompatible,data);
        check(missing_balance.status=="failed" && !missing_balance.points[0].output && !missing_balance.points[0].error.empty(),"DEL must not fabricate an incompatible element balance");
        auto ambiguous_data=data; auto duplicate=find_species(data,"N2"); duplicate.name="N2_other"; ambiguous_data.push_back(duplicate);
        duplicate.name="n2"; ambiguous_data.back()=duplicate;
        try { execute_dos(del_job,del_opts,ambiguous_data);throw std::runtime_error("ambiguous DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("DEL species is ambiguous")!=std::string::npos,"ambiguous DEL diagnostic");}
        try { execute_dos(parse_dos("<Noion>P=.1,T=3000,[N]=2,DEL=C2H6O;"),DosOptions{},data);throw std::runtime_error("isomer DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("DEL species is unavailable")!=std::string::npos,"isomer DEL must not match C2H5OH by atoms alone");}
        auto isomer_catalog=data;auto other_isomer=find_species(data,"C2H5OH");other_isomer.name="C2H6O";isomer_catalog.push_back(other_isomer);
        const auto two_isomers=parse_dos("<Noion>P=.1,T=3000,[N]=2,DEL=C2H5O1H,C2H6O;");
        const auto two_isomers_result=execute_dos(two_isomers,del_opts,isomer_catalog);
        check(two_isomers_result.excluded_species==std::vector<std::string>({"C2H5OH","C2H6O"}),"distinct isomer exclusions must not be collapsed");
        for(const std::string alias:{"n2","N02"}) {
            const auto same_spelling=parse_dos("<Noion>P=.1,T=3000,[N]=2,DEL=N2,"+alias+";");
            const auto once=execute_dos(same_spelling,del_opts,data);
            check(once.status=="complete" && once.excluded_species==del_result.excluded_species &&
                  once.points.at(0).candidates==del_result.points.at(0).candidates,
                  "repeated DEL changed the selection");
            check_repeat_warning(once.warnings,"DEL="+alias);
        }
        const auto ionic_del=parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=+1*O,-1*O;");
        DosOptions ionic_del_options;ionic_del_options.candidates={"O","O2","O+","O-","O2+","e-"};
        const auto ionic_del_result=execute_dos(ionic_del,ionic_del_options,data);
        check(ionic_del_result.status=="complete" && ionic_del_result.excluded_species==std::vector<std::string>({"O+","O-"}),"DEL ion charge mapping");
        const auto& ionic_candidates=ionic_del_result.points[0].candidates;
        check(std::find(ionic_candidates.begin(),ionic_candidates.end(),"O")!=ionic_candidates.end() &&
              std::find(ionic_candidates.begin(),ionic_candidates.end(),"O+")==ionic_candidates.end() &&
              std::find(ionic_candidates.begin(),ionic_candidates.end(),"O-")==ionic_candidates.end(),"DEL changed neutral or retained charged species");
        const auto& ionic_del_tp=*std::get<SingleSnapshot>(ionic_del_result.points[0].output->snapshot->result).tp_result;
        check(ionic_del_tp.ionized && std::abs(ionic_del_tp.charge_residual_mol)<1e-9,"DEL silently disabled ions or lost charge balance");
        const auto ionic_del_json=parse(dos_json(ionic_del_result));
        check(ionic_del_json.object.at("excluded_species").array[0].object.at("resolved").text=="O+" &&
              ionic_del_json.object.at("excluded_species").array[1].object.at("resolved").text=="O-","charged DEL provenance");
        auto ionic_del_hp=parse_dos("<Ion>P=.01,I=0,[O]=2,DEL=+1*O,-1*O;");
        ionic_del_hp.enthalpy_kJ_kg=ionic_del_tp.properties.enthalpy_J/1000;
        auto hp_del_options=ionic_del_options;hp_del_options.t_min=3500;hp_del_options.t_max=4500;
        const auto ionic_del_hp_result=execute_dos(ionic_del_hp,hp_del_options,data);
        check(ionic_del_hp_result.status=="complete" && ionic_del_hp_result.points[0].output,"ionized HP DEL failed");
        const auto& hp_del_result=*std::get<SingleSnapshot>(ionic_del_hp_result.points[0].output->snapshot->result).hp_result;
        near(hp_del_result.tp_result.temperature_K,4000,0.01,"ionized HP DEL temperature");
        check(hp_del_result.tp_result.ionized && std::abs(hp_del_result.tp_result.charge_residual_mol)<1e-9,"ionized HP DEL charge balance");
        const auto molecular_del=execute_dos(parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=+1*C1O;"),ionic_del_options,data);
        check(molecular_del.excluded_species==std::vector<std::string>{"CO+"},"DEL molecular ion spelling mapping");
        auto anion_data=data;auto carbon_oxide_ion=find_species(data,"CO+");carbon_oxide_ion.name="CO-";carbon_oxide_ion.charge=-1;anion_data.push_back(carbon_oxide_ion);
        const auto anion_del=execute_dos(parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=-1*C1O;"),ionic_del_options,anion_data);
        check(anion_del.excluded_species==std::vector<std::string>{"CO-"},"DEL negative molecular ion mapping");
        const auto electron_del=execute_dos(parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=ЭЛ.ГАЗ;"),ionic_del_options,data);
        check(electron_del.excluded_species==std::vector<std::string>{"e-"} && electron_del.status=="failed" && !electron_del.points[0].error.empty(),"electron exclusion must not fabricate neutrality");
        auto ambiguous_ion_data=data;auto duplicate_ion=find_species(data,"O+");duplicate_ion.name="o+";ambiguous_ion_data.push_back(duplicate_ion);
        try { execute_dos(parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=+1*O;"),ionic_del_options,ambiguous_ion_data);throw std::runtime_error("ambiguous ion DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("DEL species is ambiguous")!=std::string::npos,"ambiguous ion DEL diagnostic");}
        try { execute_dos(parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=+2*O;"),ionic_del_options,data);throw std::runtime_error("unknown ion DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("DEL species is unavailable")!=std::string::npos,"unknown ion DEL diagnostic");}
        const auto repeated_ion=parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=+1*O,+01*O;");
        check(repeated_ion.exclusions.size()==1 && repeated_ion.exclusions[0].source_name=="+1*O",
              "padded ion charge changed the first DEL name");
        check_repeat_warning(repeated_ion.warnings,"DEL=+01*O");
        rejected("<Ion>P=.01,T=4000,[O]=2,DEL=+0*O;","zero DEL ion charge");
        rejected("<Ion>P=.01,T=4000,[O]=2,DEL=+999999999999*O;","overflow DEL ion charge");
        const auto spaced = parse_dos("<Noion> P=.1,T=3000,(80 % N2 ),(20 % H 2 O );");
        check(spaced.components[0].formula == "N2" && spaced.components[1].formula == "H2O", "DOS formula whitespace");
        const auto fix_parse=parse_dos("<Noion> P=2,T=2000,(100%N2H4),FIX=N1H3-19.503, H2-1e-3,DEL=N2;");
        check(fix_parse.fixed_species.size()==2 && fix_parse.fixed_species[0].source_name=="N1H3" && fix_parse.fixed_species[0].moles_per_kg==19.503 &&
              fix_parse.fixed_species[1].moles_per_kg==.001 && fix_parse.exclusions.size()==1,"FIX list and exponent parsing");
        for(const auto* state:{"P=.1,T=2000","V=1,T=2000","V=1,U=0"})
            check(parse_dos(std::string("<Noion>")+state+",[C]=1,[H]=4,FIX=k*C-1;").fixed_species.at(0).condensed,
                  "FIX condensed spelling");
        for(const auto* bad:{"<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-0;",
                             "<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O--1;",
                             "<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=+1*H-1;"}) rejected(bad,"unsupported or invalid FIX");
        const auto separate=parse_dos("<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1,FIX=H2-1;");
        check(separate.fixed_species.size()==2 && separate.fixed_species[0].source_name=="H2O" &&
              separate.fixed_species[1].source_name=="H2","separate FIX assignments preserve order");
        verify_repeated_constraints(data);
        DosOptions fixed_options;fixed_options.candidates={"H2","O2","H2O","H","O","OH"};
        const auto fixed_job=parse_dos("<Noion<PrFull>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1;");
        const auto fixed_result=execute_dos(fixed_job,fixed_options,data);
        check(fixed_result.status=="complete" && fixed_result.points[0].output,"fixed gas TP calculation");
        const auto& fixed_tp=*std::get<SingleSnapshot>(fixed_result.points[0].output->snapshot->result).tp_result;
        bool fixed_found=false;
        for(const auto& item:fixed_tp.amounts) if(item.name=="H2O") {near(item.moles,1,1e-14,"fixed H2O amount");fixed_found=true;}
        check(fixed_found && fixed_tp.max_kkt_residual<1e-8,"fixed gas and residual in result");
        const auto fixed_json=parse(dos_json(fixed_result));
        check(fixed_json.object.at("fixed_species").array[0].object.at("resolved").text=="H2O" &&
              fixed_json.object.at("fixed_species").array[0].object.at("amount_mol_per_kg").number==1 &&
              dos_report(fixed_result).find("H2O (H2O) = 1")!=std::string::npos,"fixed gas input metadata");
        DosOptions fixed_outside_candidates;fixed_outside_candidates.candidates={"H2","O2"};
        const auto fixed_added=execute_dos(fixed_job,fixed_outside_candidates,data);
        check(fixed_added.status=="complete" && fixed_added.fixed_species[0].first=="H2O" &&
              std::find(fixed_added.points[0].candidates.begin(),fixed_added.points[0].candidates.end(),"H2O")==fixed_added.points[0].candidates.end(),"FIX separately includes species outside manual candidates");
        const auto& fixed_ref=*std::get<SingleSnapshot>(fixed_added.points[0].output->snapshot->result).tp_result;
        const auto first_fixed=execute_dos(parse_dos("<Noion>P=.2,.1,T=2000,[H]=2,[O]=1,FIX=H2O-1;"),fixed_outside_candidates,data);
        check(first_fixed.status=="complete" && first_fixed.points.size()==2,"first-axis FIX pressure series");
        for(const auto& point:first_fixed.points) {
            const auto& state=*std::get<SingleSnapshot>(point.output->snapshot->result).tp_result;
            check(std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.name=="H2O" && a.moles==1;}),"first-axis FIX retained");
        }
        const auto matrix_fixed=execute_dos(parse_dos("<Noion>P=.2,.1,T=1900,2000,[H]=2,[O]=1,FIX=H2O-1;"),fixed_outside_candidates,data);
        check(matrix_fixed.status=="complete" && matrix_fixed.points.size()==4,"two-axis FIX series");
        for(const auto& point:matrix_fixed.points) {
            const auto& state=*std::get<SingleSnapshot>(point.output->snapshot->result).tp_result;
            check(std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.name=="H2O" && a.moles==1;}),"two-axis FIX retained");
        }
        auto density_tp=fixed_added;density_tp.job.print_mode=DosPrintMode::number_density;density_tp.job.print_full_composition=true;
        const auto density_json=dos_json(density_tp),density_text=dos_report(density_tp);
        for(const auto& item:fixed_ref.amounts) if(!item.condensed)
            near(report_number(density_text,item.name+" [газ, 1/см³] = "),item.moles/fixed_ref.properties.ideal_gas_volume_m3*6.02214076e17,
                 std::abs(item.moles/fixed_ref.properties.ideal_gas_volume_m3*6.02214076e17)*1e-10+1e-100,"PrC TP number density");
        density_tp.job.print_technical_units=true;
        const auto density_te=dos_report(density_tp);
        near(report_number(density_te,"H2O [газ, 1/см³] = "),report_number(density_text,"H2O [газ, 1/см³] = "),1e5,"PrC technical units do not change concentration");
        check(dos_json(density_tp)==density_json,"PrC output mode changed JSON");
        std::ostringstream fixed_volume,fixed_energy;fixed_volume.imbue(std::locale::classic());fixed_energy.imbue(std::locale::classic());
        fixed_volume<<std::setprecision(17)<<fixed_ref.properties.ideal_gas_volume_m3;
        fixed_energy<<std::setprecision(17)<<(fixed_ref.properties.enthalpy_J-fixed_ref.pressure_Pa*fixed_ref.properties.ideal_gas_volume_m3)/1000;
        const auto fixed_tv=execute_dos(parse_dos("<Noion>V="+fixed_volume.str()+",T=2000,[H]=2,[O]=1,FIX=H2O-1;"),fixed_outside_candidates,data);
        check(fixed_tv.status=="complete" && fixed_tv.points[0].output,"fixed gas VT calculation");
        const auto& fixed_tv_state=*std::get<SingleSnapshot>(fixed_tv.points[0].output->snapshot->result).tp_result;
        auto density_tv=fixed_tv;density_tv.job.print_mode=DosPrintMode::number_density;density_tv.job.print_full_composition=true;
        const auto density_tv_text=dos_report(density_tv);
        for(const auto& item:fixed_tv_state.amounts) if(!item.condensed)
            near(report_number(density_tv_text,item.name+" [газ, 1/см³] = "),item.moles/fixed_ref.properties.ideal_gas_volume_m3*6.02214076e17,
                 std::abs(item.moles/fixed_ref.properties.ideal_gas_volume_m3*6.02214076e17)*1e-10+1e-100,"PrC VT number density");
        near(fixed_tv_state.pressure_Pa,fixed_ref.pressure_Pa,.01,"fixed VT pressure versus TP");
        bool fixed_tv_found=false;
        for(const auto& item:fixed_tv_state.amounts)if(item.name=="H2O"){near(item.moles,1,1e-14,"fixed H2O VT amount");fixed_tv_found=true;}
        check(fixed_tv_found && std::abs(fixed_tv_state.element_residuals_mol[*element_index("H")])<1e-7,"fixed VT full element balance");
        auto fixed_uv_options=fixed_outside_candidates;fixed_uv_options.t_min=1800;fixed_uv_options.t_max=2200;
        const auto fixed_uv=execute_dos(parse_dos("<Noion>V="+fixed_volume.str()+",U="+fixed_energy.str()+",[H]=2,[O]=1,FIX=H2O-1;"),fixed_uv_options,data);
        check(fixed_uv.status=="complete" && fixed_uv.points[0].uv_result,"fixed gas UV calculation");
        const auto& fixed_uv_result=*fixed_uv.points[0].uv_result;
        near(fixed_uv_result.tv_result.temperature_K,2000,.01,"fixed UV temperature versus TP");
        near(fixed_uv_result.tv_result.pressure_Pa,fixed_ref.pressure_Pa,.1,"fixed UV pressure versus TP");
        bool fixed_uv_found=false;
        for(const auto& item:fixed_uv_result.tv_result.amounts)if(item.name=="H2O"){near(item.moles,1,1e-14,"fixed H2O UV amount");fixed_uv_found=true;}
        check(fixed_uv_found && std::abs(fixed_uv_result.internal_energy_residual_J)<=1.0001e-8*fixed_uv_result.energy_scale_J,"fixed UV energy and amount");
        std::ostringstream fixed_volume2;fixed_volume2.imbue(std::locale::classic());fixed_volume2<<std::setprecision(17)<<fixed_ref.properties.ideal_gas_volume_m3*2;
        const auto fixed_tv_series=execute_dos(parse_dos("<Noion>T=2000,V="+fixed_volume.str()+","+fixed_volume2.str()+",[H]=2,[O]=1,FIX=H2O-1;"),fixed_outside_candidates,data);
        check(fixed_tv_series.status=="complete" && fixed_tv_series.points.size()==2,"fixed VT volume series");
        const auto& fixed_tv_second=*std::get<SingleSnapshot>(fixed_tv_series.points[1].output->snapshot->result).tp_result;
        near(fixed_tv_second.pressure_Pa,fixed_ref.pressure_Pa/2,.01,"fixed VT second pressure");
        const auto fixed_uv_series=execute_dos(parse_dos("<Noion>U="+fixed_energy.str()+",V="+fixed_volume.str()+","+fixed_volume2.str()+",[H]=2,[O]=1,FIX=H2O-1;"),fixed_uv_options,data);
        check(fixed_uv_series.status=="complete" && fixed_uv_series.points.size()==2,"fixed UV volume series");
        near(fixed_uv_series.points[1].uv_result->tv_result.temperature_K,2000,.01,"fixed UV second temperature");
        near(fixed_uv_series.points[1].uv_result->tv_result.pressure_Pa,fixed_ref.pressure_Pa/2,.1,"fixed UV second pressure");
        check(parse(dos_json(fixed_uv)).object.at("fixed_species").array[0].object.at("resolved").text=="H2O","fixed UV JSON metadata");
        const auto fixed_tv_excess=execute_dos(parse_dos("<Noion>V=1,T=2000,[H]=2,[O]=1,FIX=H2O-1000;"),fixed_outside_candidates,data);
        check(fixed_tv_excess.status=="failed" && !fixed_tv_excess.points[0].output,"fixed VT rejects excess elemental demand");
        const auto fixed_uv_excess=execute_dos(parse_dos("<Noion>V=1,U=0,[H]=2,[O]=1,FIX=H2O-1000;"),fixed_uv_options,data);
        check(fixed_uv_excess.status=="failed" && !fixed_uv_excess.points[0].uv_result,"fixed UV rejects excess elemental demand");
        auto fixed_uv_bad_range=fixed_uv_options;fixed_uv_bad_range.t_max=6100;
        const auto fixed_uv_uncovered=execute_dos(parse_dos("<Noion>V="+fixed_volume.str()+",U="+fixed_energy.str()+",[H]=2,[O]=1,FIX=H2O-1;"),fixed_uv_bad_range,data);
        check(fixed_uv_uncovered.status=="failed" && !fixed_uv_uncovered.points[0].uv_result,"fixed UV needs fixed-species data for whole bracket");
        std::ostringstream fixed_h;fixed_h.imbue(std::locale::classic());fixed_h<<std::setprecision(17)<<fixed_ref.properties.enthalpy_J/1000;
        auto fixed_hp_options=fixed_outside_candidates;fixed_hp_options.t_min=1800;fixed_hp_options.t_max=2200;
        const auto fixed_hp=execute_dos(parse_dos("<Noion>P=.1,I="+fixed_h.str()+",[H]=2,[O]=1,FIX=H2O-1;"),fixed_hp_options,data);
        check(fixed_hp.status=="complete" && fixed_hp.points[0].output,"fixed gas HP calculation");
        const auto& fixed_hp_result=*std::get<SingleSnapshot>(fixed_hp.points[0].output->snapshot->result).hp_result;
        near(fixed_hp_result.tp_result.temperature_K,2000,0.01,"fixed HP round-trip temperature");
        bool fixed_hp_found=false;
        for(const auto& item:fixed_hp_result.tp_result.amounts) if(item.name=="H2O") {near(item.moles,1,1e-14,"fixed H2O HP amount");fixed_hp_found=true;}
        check(fixed_hp_found && std::abs(fixed_hp_result.enthalpy_residual_J)<=1.0001e-8*fixed_hp_result.energy_scale_J,"fixed HP amount and energy balance");
        const auto fixed_hp_series=execute_dos(parse_dos("<Noion>I="+fixed_h.str()+",P=.1,.2,[H]=2,[O]=1,FIX=H2O-1;"),fixed_hp_options,data);
        check(fixed_hp_series.status=="complete" && fixed_hp_series.points.size()==2,"fixed HP pressure series");
        for(const auto& point:fixed_hp_series.points) {
            const auto& state=std::get<SingleSnapshot>(point.output->snapshot->result).hp_result->tp_result;
            bool found=false;for(const auto& item:state.amounts)if(item.name=="H2O"){near(item.moles,1,1e-14,"FIX preserved in each HP point");found=true;}
            check(found,"FIX missing from HP point");
        }
        const auto fixed_hp_excess=execute_dos(parse_dos("<Noion>P=.1,I="+fixed_h.str()+",[H]=2,[O]=1,FIX=H2O-1000;"),fixed_hp_options,data);
        check(fixed_hp_excess.status=="failed" && !fixed_hp_excess.points[0].output,"HP FIX beyond balance rejected");
        auto fixed_hp_bad_range=fixed_hp_options;fixed_hp_bad_range.t_max=6100;
        const auto fixed_hp_uncovered=execute_dos(parse_dos("<Noion>P=.1,I="+fixed_h.str()+",[H]=2,[O]=1,FIX=H2O-1;"),fixed_hp_bad_range,data);
        check(fixed_hp_uncovered.status=="failed" && !fixed_hp_uncovered.points[0].output,"HP FIX requires data across bracket");
        // Adapt the manual's hydrazine P,I example only by choosing neutral
        // mode and explicit gas candidates; thermodata differ from ASTRA.
        DosOptions hydrazine_options;hydrazine_options.candidates={"H2","N2"};
        const auto hydrazine=execute_dos(parse_dos("<Noion>P=2,I=1573,(100%N2H4),FIX=N1H3-19.503;"),hydrazine_options,data);
        check(hydrazine.status=="complete" && hydrazine.points[0].output,"manual hydrazine FIX HP calculation");
        bool hydrazine_fixed=false;
        for(const auto& item:std::get<SingleSnapshot>(hydrazine.points[0].output->snapshot->result).hp_result->tp_result.amounts)
            if(item.name=="NH3"){near(item.moles,19.503,1e-12,"manual hydrazine fixed NH3");hydrazine_fixed=true;}
        check(hydrazine_fixed,"manual hydrazine NH3 missing");
        // The manual's original FIX example has no Noion directive, so its
        // default ionized mode must also preserve the neutral fixed species.
        DosOptions ion_fixed_options;ion_fixed_options.candidates={"O","O+","e-"};
        const auto ion_fixed_job=parse_dos("P=.1,T=4000,[O]=2,FIX=O2-1;");
        const auto ion_fixed=execute_dos(ion_fixed_job,ion_fixed_options,data);
        check(ion_fixed.status=="complete" && ion_fixed.points[0].output,"ionized TP with neutral FIX");
        const auto& ion_fixed_tp=*std::get<SingleSnapshot>(ion_fixed.points[0].output->snapshot->result).tp_result;
        auto ion_density=ion_fixed;ion_density.job.print_mode=DosPrintMode::number_density;ion_density.job.print_full_composition=true;
        const auto ion_density_text=dos_report(ion_density);
        bool density_electron=false,density_ion=false;
        for(const auto& item:ion_fixed_tp.amounts) if(item.name=="e-" || item.name=="O+") {
            const double expected=item.moles/ion_fixed_tp.properties.ideal_gas_volume_m3*6.02214076e17;
            near(report_number(ion_density_text,item.name+" [газ, 1/см³] = "),expected,std::abs(expected)*1e-10+1e-100,"PrC ion or electron number density");
            density_electron|=item.name=="e-";density_ion|=item.name=="O+";
        }
        check(density_electron && density_ion,"PrC ion and electron fixture");
        bool ion_fixed_found=false;
        for(const auto& item:ion_fixed_tp.amounts) if(item.name=="O2"){near(item.moles,1,1e-14,"ionized TP fixed O2");ion_fixed_found=true;}
        check(ion_fixed_found && ion_fixed_tp.ionized && std::abs(ion_fixed_tp.charge_residual_mol)<1e-9,"ionized FIX charge balance");
        const auto matrix_ion=execute_dos(parse_dos("P=.1,.2,T=4000,4200,[O]=2,FIX=O2-1;"),ion_fixed_options,data);
        check(matrix_ion.status=="complete" && matrix_ion.points.size()==4,"two-axis ion FIX series");
        for(const auto& point:matrix_ion.points) {
            const auto& state=*std::get<SingleSnapshot>(point.output->snapshot->result).tp_result;
            check(state.ionized && std::abs(state.charge_residual_mol)<1e-9 &&
                  std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.name=="O2"&&a.moles==1;}),"two-axis ion FIX charge");
        }
        std::ostringstream ion_fixed_v,ion_fixed_u;ion_fixed_v.imbue(std::locale::classic());ion_fixed_u.imbue(std::locale::classic());
        ion_fixed_v<<std::setprecision(17)<<ion_fixed_tp.properties.ideal_gas_volume_m3;
        ion_fixed_u<<std::setprecision(17)<<(ion_fixed_tp.properties.enthalpy_J-ion_fixed_tp.pressure_Pa*ion_fixed_tp.properties.ideal_gas_volume_m3)/1000;
        const auto ion_fixed_tv=execute_dos(parse_dos("V="+ion_fixed_v.str()+",T=4000,[O]=2,FIX=O2-1;"),ion_fixed_options,data);
        check(ion_fixed_tv.status=="complete" && ion_fixed_tv.points[0].output,"ionized fixed VT calculation");
        const auto& ion_fixed_tv_state=*std::get<SingleSnapshot>(ion_fixed_tv.points[0].output->snapshot->result).tp_result;
        near(ion_fixed_tv_state.pressure_Pa,ion_fixed_tp.pressure_Pa,.1,"ionized fixed VT pressure versus TP");
        check(ion_fixed_tv_state.ionized && std::abs(ion_fixed_tv_state.charge_residual_mol)<1e-9,"ionized fixed VT charge");
        ion_fixed_options.t_min=3500;ion_fixed_options.t_max=4500;
        const auto ion_fixed_uv=execute_dos(parse_dos("V="+ion_fixed_v.str()+",U="+ion_fixed_u.str()+",[O]=2,FIX=O2-1;"),ion_fixed_options,data);
        check(ion_fixed_uv.status=="complete" && ion_fixed_uv.points[0].uv_result,"ionized fixed UV calculation");
        const auto& ion_fixed_uv_result=*ion_fixed_uv.points[0].uv_result;
        near(ion_fixed_uv_result.tv_result.temperature_K,4000,.02,"ionized fixed UV temperature");
        check(ion_fixed_uv_result.tv_result.ionized && std::abs(ion_fixed_uv_result.tv_result.charge_residual_mol)<1e-9,"ionized fixed UV charge");
        bool ion_fixed_uv_found=false;
        for(const auto& item:ion_fixed_uv_result.tv_result.amounts)if(item.name=="O2"){near(item.moles,1,1e-14,"ionized fixed UV O2");ion_fixed_uv_found=true;}
        check(ion_fixed_uv_found,"ionized fixed UV missing O2");
        std::ostringstream ion_fixed_h;ion_fixed_h.imbue(std::locale::classic());ion_fixed_h<<std::setprecision(17)<<ion_fixed_tp.properties.enthalpy_J/1000;
        ion_fixed_options.t_min=3500;ion_fixed_options.t_max=4500;
        const auto ion_fixed_hp=execute_dos(parse_dos("P=.1,I="+ion_fixed_h.str()+",[O]=2,FIX=O2-1;"),ion_fixed_options,data);
        check(ion_fixed_hp.status=="complete" && ion_fixed_hp.points[0].output,"ionized HP with neutral FIX");
        const auto& ion_fixed_hp_tp=std::get<SingleSnapshot>(ion_fixed_hp.points[0].output->snapshot->result).hp_result->tp_result;
        near(ion_fixed_hp_tp.temperature_K,4000,0.02,"ionized fixed HP round-trip temperature");
        check(ion_fixed_hp_tp.ionized && std::abs(ion_fixed_hp_tp.charge_residual_mol)<1e-9,"ionized fixed HP charge");
        bool ion_fixed_hp_found=false;
        for(const auto& item:ion_fixed_hp_tp.amounts)if(item.name=="O2"){near(item.moles,1,1e-14,"ionized HP fixed O2");ion_fixed_hp_found=true;}
        check(ion_fixed_hp_found,"ionized HP fixed O2 missing");
        DosOptions original_ion_options;original_ion_options.candidates={"H2","N2","H","N","H+","N+","e-"};
        const auto original_hydrazine=execute_dos(parse_dos("P=2,I=1573,(100%N2H4),FIX=N1H3-19.503;"),original_ion_options,data);
        check(original_hydrazine.status=="complete" && original_hydrazine.points[0].output,"manual ionized hydrazine FIX HP calculation");
        const auto& original_hp=std::get<SingleSnapshot>(original_hydrazine.points[0].output->snapshot->result).hp_result->tp_result;
        bool original_fixed=false;
        for(const auto& item:original_hp.amounts)if(item.name=="NH3"){near(item.moles,19.503,1e-12,"manual ionized hydrazine fixed NH3");original_fixed=true;}
        check(original_fixed && original_hp.ionized,"manual ionized hydrazine result");
        const auto automatic_hydrazine=execute_dos(parse_dos("P=2,I=1573,(100%N2H4),FIX=N1H3-19.503;"),DosOptions{},data);
        check(automatic_hydrazine.status=="complete" && automatic_hydrazine.points[0].output,"manual ionized FIX with automatic candidates");
        const auto& automatic_hp=std::get<SingleSnapshot>(automatic_hydrazine.points[0].output->snapshot->result).hp_result->tp_result;
        bool automatic_fixed=false;
        for(const auto& item:automatic_hp.amounts)if(item.name=="NH3"){near(item.moles,19.503,1e-12,"manual automatic ionized fixed NH3");automatic_fixed=true;}
        check(automatic_fixed && automatic_hp.ionized && !automatic_hydrazine.points[0].candidates.empty(),"manual automatic ionized fixed result");
        const auto all_argon=parse_dos("P=.1,T=4000,[H]=2,[Ar]=1;").elements[*element_index("Ar")];
        std::ostringstream ar_amount;ar_amount.imbue(std::locale::classic());ar_amount<<std::setprecision(17)<<all_argon;
        const std::string ar_suffix=",[H]=2,[Ar]=1,FIX=Ar-"+ar_amount.str()+";";
        const auto full_ar_tp=execute_dos(parse_dos("P=.1,T=4000"+ar_suffix),DosOptions{},data);
        check(full_ar_tp.status=="complete" && full_ar_tp.points[0].output,"ionized FIX with exhausted Ar TP");
        const auto& full_ar_state=*std::get<SingleSnapshot>(full_ar_tp.points[0].output->snapshot->result).tp_result;
        std::ostringstream ar_h;ar_h.imbue(std::locale::classic());ar_h<<std::setprecision(17)<<full_ar_state.properties.enthalpy_J/1000;
        DosOptions ar_options;ar_options.t_min=3500;ar_options.t_max=4500;
        const auto full_ar_hp=execute_dos(parse_dos("P=.1,I="+ar_h.str()+ar_suffix),ar_options,data);
        check(full_ar_hp.status=="complete" && full_ar_hp.points[0].output,"ionized FIX with exhausted Ar HP");
        const auto& ar_hp_point=full_ar_hp.points[0];
        check(std::find(ar_hp_point.candidates.begin(),ar_hp_point.candidates.end(),"Ar+")==ar_hp_point.candidates.end(),"exhausted element excluded from free ion candidates");
        bool ar_fixed_found=false;
        for(const auto& item:std::get<SingleSnapshot>(ar_hp_point.output->snapshot->result).hp_result->tp_result.amounts)
            if(item.name=="Ar"){near(item.moles,all_argon,1e-12,"exhausted element FIX retained in result");ar_fixed_found=true;}
        check(ar_fixed_found,"exhausted element FIX missing");
        const auto fixed_range=execute_dos(parse_dos("<Noion>P=.1,T=5500,6100,[H]=2,[O]=1,FIX=H2O-1;"),fixed_outside_candidates,data);
        check(fixed_range.status=="partial" && fixed_range.points.size()==2 && fixed_range.points[0].output &&
              !fixed_range.points[1].output && !fixed_range.points[1].error.empty(),"FIX temperature coverage checked per point");
        const auto too_much=execute_dos(parse_dos("<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1000;"),fixed_options,data);
        check(too_much.status=="failed" && !too_much.points[0].output,"FIX beyond element balance rejected");
        try { (void)execute_dos(parse_dos("<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1,DEL=H2O;"),fixed_options,data);throw std::runtime_error("FIX DEL accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("also excluded")!=std::string::npos,"FIX DEL conflict diagnostic");}
        const auto repeated_water=execute_dos(parse_dos("<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1,H2O-2;"),fixed_options,data);
        check(repeated_water.status=="complete" && repeated_water.fixed_species==fixed_result.fixed_species,
              "repeated FIX must keep the first water amount");
        check_repeat_warning(repeated_water.warnings,"FIX=H2O");
        const auto excess_first=execute_dos(parse_dos("<Noion>P=.1,T=2000,[H]=2,[O]=1,FIX=H2O-1000,H2O-1;"),fixed_options,data);
        check(excess_first.status=="failed" && !excess_first.points.at(0).output,
              "a later FIX must not hide an excessive first amount");
        try { (void)execute_dos(parse_dos("<Noion>P=.1,T=2000,[C]=1,[H]=1,FIX=C999H999-1;"),fixed_options,data);throw std::runtime_error("FIX unknown accepted"); }
        catch(const std::runtime_error& e){check(std::string(e.what()).find("FIX species is unavailable")!=std::string::npos,"FIX unavailable diagnostic");}
        verify_nasa_condensed_constraints(data);
        verify_mx_exclusions(data);
        std::string too_many_fixed="<Noion>P=.1,T=2000,[H]=2,FIX=";
        for(int i=0;i<21;++i)too_many_fixed+=(i?",H2-1":"H2-1");
        rejected(too_many_fixed+";","FIX 20 species limit");
        DosOptions fixed_soot_options;fixed_soot_options.candidates={"CH4","H2","H","C(gr)"};
        const auto fixed_soot=execute_dos(parse_dos("<Noion>P=.1,T=1800,[C]=1,[H]=4,FIX=k*C-1;"),fixed_soot_options,data);
        check(fixed_soot.status=="complete" && fixed_soot.points[0].output,"fixed condensed TP calculation");
        bool fixed_soot_found=false;
        for(const auto& item:std::get<SingleSnapshot>(fixed_soot.points[0].output->snapshot->result).tp_result->amounts)
            if(item.name=="C(gr)"){near(item.moles,1,1e-14,"fixed graphite amount");fixed_soot_found=true;}
        check(fixed_soot_found,"fixed graphite missing");
        const auto nonuniform = parse_dos("<Noion<List>P=.1,T=1500,2000,3000,3500,4000,[H]=2,[O]=1;");
        check(nonuniform.values == std::vector<double>({1500,2000,3000,3500,4000}), "nonuniform DOS list");
        const auto implicit_list=parse_dos("<Noion>P=.1,T=1500,2000,3000,[H]=2,[O]=1;");
        check(implicit_list.values==std::vector<double>({1500,2000,3000}),"default list values");
        const auto implicit_result=execute_dos(implicit_list,DosOptions{},data);
        check(implicit_result.status=="complete" && implicit_result.points.size()==3,"default list executes all points");
        check(parse_dos("<Noion<List>P=.1,T=1500,[H]=2,[O]=1;").values.empty(),"singleton List is a single state");
        check(parse_dos("<Noion<Step<List>P=.1,T=1500,2000,3000,[H]=2,[O]=1;").values==implicit_list.values,"last List wins");
        check(parse_dos("<Noion<List<Step>P=.1,T=1500,500,2500,[H]=2,[O]=1;").values==std::vector<double>({1500,2000,2500}),"last Step wins");
        check(parse_dos("<Noion<Step<List<Step>P=.1,T=1500,500,2500,[H]=2,[O]=1;").values==std::vector<double>({1500,2000,2500}),"repeated series switches");
        const auto switched_result=execute_dos(parse_dos("<Noion<List<Step>P=.1,T=1500,500,2500,[H]=2,[O]=1;"),DosOptions{},data);
        check(switched_result.status=="complete" && switched_result.points.size()==3 && switched_result.points[1].value==2000,"last Step executes progression");
        const auto abbreviated = parse_dos("<Noi<Ste<Prf> Varian=variant, DaT=datum,P=.1,T=3000,100,3200,[H]=2,[O]=1;");
        check(abbreviated.values==std::vector<double>({3000,3100,3200}),"abbreviated ASTRA directives and VARIANT");
        for(const auto* name:{"VAR","VARI","VARIA","VARIAN","VARIANT"})
            check(parse_dos(std::string("<NOI>")+name+"=x,P=.1,T=3000,[H]=2;").elements[1]>0,"variant prefix");
        rejected("<No>P=.1,T=3000,[H]=2;","directive too short");
        check(!parse_dos("<Noi<Noion>P=.1,T=3000,[H]=2;").ionized,"repeated neutral directive");
        const auto unlabelled = parse_dos("<Noi>P=.1,T=3000,[H]=2;");
        for (const auto* labels : {"VARI=x,VARIANT=y", "DATE=x,DATA=y", "DAT=x,DATE=y"}) {
            const auto job = parse_dos(std::string("<Noi>") + labels + ",P=.1,T=3000,[H]=2;");
            check(job.elements == unlabelled.elements && job.source.find(labels) != std::string::npos,
                  "repeated labels changed the composition or lost their text");
        }
        const auto example5_date=parse_dos("<INTE<PRTE<PRFULL<PRP> DATE = 20 декабря 1990, VAR = Light, v=0.0583,U=0,[Zr]=1,[O]=2;");
        check(example5_date.uv && example5_date.source.find("DATE = 20 декабря 1990")!=std::string::npos,"EXAMPLE5 DATE metadata and original input");
        const auto extended_date=parse_dos("<Noion>DATEX=x,P=.1,T=3000,[H]=2;");
        check(extended_date.temperature_K==3000 &&
              std::any_of(extended_date.warnings.begin(),extended_date.warnings.end(),[](const auto& w){
                  return w.find("DATEX прочитано как DATA")!=std::string::npos;
              }),"DATEX did not warn about a nonstandard date label");
        rejected("<Noion>DAX=x,P=.1,T=3000,[H]=2;","unknown date keyword");

        const auto selected = automatic_candidates({0,2,1,0}, 1000, 4000, true, data);
        check(std::find(selected.begin(),selected.end(),"H2O")!=selected.end(), "automatic water candidate");
        check(std::find(selected.begin(),selected.end(),"CO2")==selected.end(), "automatic selection excludes absent carbon");
        for(const auto& name:selected) check(!find_species(data,name).condensed, "HP selection is gas only");

        // Each TP point must use the species available at its own temperature.
        const auto mixed_range=parse_dos("<Noion<List>P=.1,T=298,300,3000,(20%C1O2),(80%O2);");
        const auto mixed_result=execute_dos(mixed_range,DosOptions{},data);
        check(mixed_result.points.size()==3, "automatic series point count");
        const auto has_graphite=[](const DosPoint& p){return std::find(p.candidates.begin(),p.candidates.end(),"C(gr)")!=p.candidates.end();};
        check(!has_graphite(mixed_result.points[0]) && has_graphite(mixed_result.points[1]) && has_graphite(mixed_result.points[2]), "per-point graphite data range");
        check(mixed_result.options.candidates.empty(), "varying candidates must not be reported as one common list");
        const auto range_json=parse(dos_json(mixed_result));
        const auto& json_candidates=range_json.object.at("points").array[2].object.at("candidates").array;
        check(std::any_of(json_candidates.begin(),json_candidates.end(),[](const auto& v){return v.text=="C(gr)";}), "per-point JSON candidates");
        std::string expected_candidates="Кандидаты для расчёта — ";
        for(const auto& name:mixed_result.points[2].candidates) expected_candidates+=name+" ";
        const auto mixed_range_report=dos_report(mixed_result);
        const auto third_point=mixed_range_report.find("Точка 3");
        check(third_point!=std::string::npos && mixed_range_report.find(expected_candidates,third_point)!=std::string::npos, "per-point text candidates");

        const std::string steam = "P=.1,T=1000,3000,(100%H2O);";
        const std::string label = "Кандидаты для расчёта — ";
        for (const std::string mode : {"PrM", "PrR", "PrP", "PrC"}) {
            const auto report = dos_report(execute_dos(parse_dos("<Noion<"+mode+">"+steam), {}, data));
            const auto start = report.find(label);
            check(start != std::string::npos && report.find(label,start+label.size()) == std::string::npos,
                  "common candidate list duplicated or missing");
            check(report.find("Показано 3 из 9") != std::string::npos && report.find("Показано 8 из 9") != std::string::npos &&
                  report.find("моль/кг включительно") != std::string::npos && report.find("\nO3 [газ") == std::string::npos,
                  "water report did not explain its displayed composition");
            const auto full = dos_report(execute_dos(parse_dos("<Noion<PrFull<"+mode+">"+steam), {}, data));
            check(full.find("Показано 9 из 9") != std::string::npos && full.find("\nO3 [газ") != std::string::npos,
                  "full report lost trace species");
        }
        const auto changing = dos_report(execute_dos(parse_dos(
            "<Noion>P=.1,T=300,(N0%He),(N1%Ar),N0=0,100,0,N1=0,0,100;"), {}, data));
        const auto helium_point = changing.find("Точка 2");
        const auto argon_point = changing.find("Точка 3");
        check(helium_point != std::string::npos && argon_point != std::string::npos &&
              changing.find(label+"список отсутствует") < helium_point &&
              changing.find(label+"He ",helium_point) < argon_point &&
              changing.find(label+"Ar ",argon_point) != std::string::npos,
              "candidate lists do not follow the composition after an invalid first point");
        const auto ion_report=dos_report(execute_dos(parse_dos("<Ion<PrFull>V=1,T=3000,(20%He),(80%Ar);"),{},data));
        check(ion_report.find(label)!=std::string::npos && ion_report.find("Показано 5 из 5")!=std::string::npos &&
              ion_report.find("He+")!=std::string::npos && ion_report.find("Ar+")!=std::string::npos,
              "ionized report must distinguish candidates and calculated amounts");

        // Mass-normalisation reference calculated independently from atomic weights
        // 1.00794 and 15.9994 g/mol, for one kilogram of H2O elements.
        const auto water = parse_dos("<Noion> P=.1,T=3000,[H]=2,[O]=1;");
        near(water.elements[1], 111.01687012358397, 1e-8, "water H atoms per kg");
        near(water.elements[2], 55.508435061791985, 1e-8, "water O atoms per kg");
        near(water.pressure_MPa, 0.1, 0, "input pressure MPa");

        verify_pr0_compatibility(data);
        verify_repeated_state_axes();
        verify_two_axis_step(data);
        verify_numeric_condensed_prefixes();
        verify_charged_fix(data);
        verify_fuel_series(data);
        verify_astra_fuel_ratios();
        verify_chon_fuel(data);

        // DOS basis is one kg: a pure H2O gas at 1000 K has nRT/P volume.
        const double water_volume=water.elements[2]*gas_constant*1000/100000;
        std::ostringstream volume_text;volume_text.imbue(std::locale::classic());volume_text<<std::setprecision(17)<<water_volume;
        const auto tv=parse_dos("<Noion>V="+volume_text.str()+",T=1000,[H]=2,[O]=1;");
        DosOptions tv_opts;tv_opts.candidates={"H2O"};
        const auto tv_result=execute_dos(tv,tv_opts,data);
        check(tv.tv && tv_result.status=="complete" && tv_result.points[0].output,"DOS V,T failed");
        const auto& tv_point=*std::get<SingleSnapshot>(tv_result.points[0].output->snapshot->result).tp_result;
        near(tv_point.pressure_Pa,100000,1e-4,"DOS V,T calculated pressure");
        near(tv_point.properties.ideal_gas_volume_m3,water_volume,1e-9,"DOS specific volume basis");
        const auto tv_json=parse(dos_json(tv_result));
        check(tv_json.object.at("input").object.at("volume_unit").text=="m3/kg","DOS volume unit");
        const auto tv_reverse=parse_dos("<Noion<List>T=1000,V="+volume_text.str()+","+std::to_string(water_volume*2)+",[H]=2,[O]=1;");
        const auto tv_series=execute_dos(tv_reverse,tv_opts,data);
        check(tv_series.status=="complete" && tv_series.points.size()==2,"DOS volume list");
        near(std::get<SingleSnapshot>(tv_series.points[1].output->snapshot->result).tp_result->pressure_Pa,50000,0.01,"DOS V list pressure");
        const auto tv_step=execute_dos(parse_dos("<Noion<Step>V="+volume_text.str()+",T=1000,100,1200,[H]=2,[O]=1;"),tv_opts,data);
        check(tv_step.status=="complete" && tv_step.points.size()==3,"DOS VT temperature step");
        near(std::get<SingleSnapshot>(tv_step.points[2].output->snapshot->result).tp_result->pressure_Pa,120000,1e-4,"DOS VT temperature step pressure");
        const auto ionic_tv=execute_dos(parse_dos("V=1,T=4000,[H]=2,[O]=1;"),DosOptions{},data);
        check(ionic_tv.status=="complete" && ionic_tv.points[0].output,"ionized DOS VT failed");
        const auto& ionic_tv_point=*std::get<SingleSnapshot>(ionic_tv.points[0].output->snapshot->result).tp_result;
        check(ionic_tv_point.ionized && std::abs(ionic_tv_point.charge_residual_mol)<1e-8,"ionized DOS VT charge balance");
        const double ionic_u=(ionic_tv_point.properties.enthalpy_J-ionic_tv_point.pressure_Pa)/1000;
        std::ostringstream ionic_energy;ionic_energy.imbue(std::locale::classic());ionic_energy<<std::setprecision(17)<<ionic_u;
        DosOptions ionic_uv_opts;ionic_uv_opts.t_min=3500;ionic_uv_opts.t_max=4500;
        const auto ionic_uv=execute_dos(parse_dos("V=1,U="+ionic_energy.str()+",[H]=2,[O]=1;"),ionic_uv_opts,data);
        check(ionic_uv.status=="complete" && ionic_uv.points[0].uv_result && ionic_uv.points[0].uv_result->tv_result.ionized,"ionized DOS UV failed");
        check(std::abs(ionic_uv.points[0].uv_result->tv_result.charge_residual_mol)<1e-8,"ionized DOS UV charge balance");
        rejected("<Noion>V=0,T=1000,[H]=2;","zero volume accepted");
        rejected("<Noion>V=.1,U=1e308,[H]=2;","unrepresentable U accepted");
        const auto uv_replaced=parse_dos("<Noion<List>V=1,U=0,1,(100%H2O[1]);");
        check(uv_replaced.energy_series_override && uv_replaced.energy_series_override->axis=="U" && uv_replaced.values.empty(),"UV component energy series replacement");
        const auto enthalpy_series=parse_dos("<Noion>P=.1,I=0,100,(50%N2[200]),(50%O2[400]);");
        check(enthalpy_series.energy_series_override && enthalpy_series.energy_series_override->axis=="I" && enthalpy_series.values.empty(),"HP component energy series replacement");
        near(enthalpy_series.enthalpy_kJ_kg,300,0,"HP component energy effective value");
        DosOptions override_options;override_options.candidates={"N2","O2"};override_options.t_min=300;override_options.t_max=4000;
        auto malformed_override=enthalpy_series;malformed_override.energy_series_override->effective_value_kJ_kg=400;
        bool bad_override=false;try{(void)execute_dos(malformed_override,override_options,data);}catch(const std::runtime_error&){bad_override=true;}
        check(bad_override,"direct inconsistent component energy metadata accepted");
        malformed_override=enthalpy_series;malformed_override.energy_series_override.reset();malformed_override.axis="I";malformed_override.values={0,100};
        bad_override=false;try{(void)execute_dos(malformed_override,override_options,data);}catch(const std::runtime_error&){bad_override=true;}
        check(bad_override,"direct unsuppressed component energy series accepted");
        auto energy_token=std::make_shared<CancellationState>();
        CommandSolvers energy_cancel{solve,[&](const HPRequest&,const std::vector<Species>&)->HPResult{energy_token->cancel();throw CalculationCancelled(CalculationCancelled::Reason::cancelled);}};
        const auto cancelled_energy=execute_dos(enthalpy_series,override_options,data,energy_cancel,energy_token);
        check(cancelled_energy.points.size()==1 && !cancelled_energy.points[0].output && cancelled_energy.points[0].error=="Calculation cancelled","collapsed energy cancellation");
        check(dos_json(cancelled_energy).find("component_energy_override")!=std::string::npos,"cancelled energy metadata missing");
        const auto incomplete_uv=parse_dos("<Noion>V=1,U=-42,(50%H2O[-1]),(50%H2);");
        near(incomplete_uv.internal_energy_kJ_kg,-42,0,"partial UV energy retains explicit U");
        check(incomplete_uv.warnings.back().find("incomplete")!=std::string::npos,"partial UV energy warning");
        const auto zero_uv=parse_dos("<Noion>V=1,U=27,(50%H2O[0]),(50%H2[0]);");
        near(zero_uv.internal_energy_kJ_kg,0,0,"zero UV component energies override U");
        const auto negative_uv=parse_dos("<Noion>V=1,U=27,(2%H2O[-100]),(6%H2[-300]);");
        near(negative_uv.internal_energy_kJ_kg,-250,1e-12,"UV energy normalized weighted mean");
        const auto negative_uv_te=parse_dos("<Noion<InTE>V=1,U=27,(2%H2O[-100]),(6%H2[-300]);");
        near(negative_uv_te.internal_energy_kJ_kg,-250*4.184,1e-9,"UV component technical units");
        const double water_u=(tv_point.properties.enthalpy_J-tv_point.pressure_Pa*water_volume)/1000;
        std::ostringstream u_text;u_text.imbue(std::locale::classic());u_text<<std::setprecision(17)<<water_u;
        tv_opts.t_min=900;tv_opts.t_max=1100;
        const auto uv=execute_dos(parse_dos("<Noion>V="+volume_text.str()+",U="+u_text.str()+",[H]=2,[O]=1;"),tv_opts,data);
        check(uv.status=="complete" && uv.points[0].uv_result,"DOS V,U failed");
        near(uv.points[0].uv_result->tv_result.temperature_K,1000,0.01,"DOS V,U temperature");
        check(std::abs(uv.points[0].uv_result->internal_energy_residual_J)<1,"DOS V,U energy balance");
        const auto component_uv=execute_dos(parse_dos("<Noion>V="+volume_text.str()+",U=0,(100%H2O["+u_text.str()+"]);"),tv_opts,data);
        check(component_uv.status=="complete" && component_uv.points[0].uv_result,"UV component energy calculation");
        near(component_uv.points[0].uv_result->tv_result.temperature_K,uv.points[0].uv_result->tv_result.temperature_K,1e-8,"component and direct U agree");
        const auto component_uv_json=parse(dos_json(component_uv));
        check(component_uv_json.object.at("input").object.at("component_energy_type").text=="specific_internal_energy","UV component energy JSON type");
        near(component_uv_json.object.at("input").object.at("components").array[0].object.at("specific_internal_energy_kJ_kg").number,water_u,1e-8,"UV component energy JSON value");
        check(dos_report(component_uv).find("внутренняя энергия компонента")!=std::string::npos,"UV component energy report label");
        const auto uv_json=parse(dos_json(uv));
        check(uv_json.object.at("input").object.at("internal_energy_unit").text=="kJ/kg","DOS U unit");
        const auto uv_reverse=execute_dos(parse_dos("<Noion<List>U="+u_text.str()+",V="+volume_text.str()+","+volume_text.str()+","+std::to_string(water_volume*2)+",[H]=2,[O]=1;"),tv_opts,data);
        check(uv_reverse.status=="complete" && uv_reverse.points.size()==2,"DOS UV reversed volume list");
        near(uv_reverse.points[0].value.value(),water_volume,1e-9,"DOS UV first volume");
        near(uv_reverse.points[1].value.value(),water_volume*2,1e-6,"DOS UV second distinct volume");
        std::ostringstream u_end;u_end.imbue(std::locale::classic());u_end<<std::setprecision(17)<<water_u+2;
        const auto uv_step=execute_dos(parse_dos("<Noion<Step>V="+volume_text.str()+",U="+u_text.str()+",1,"+u_end.str()+",[H]=2,[O]=1;"),tv_opts,data);
        check(uv_step.status=="complete" && uv_step.points.size()==3,"DOS UV energy step");
        std::ostringstream u_te;u_te.imbue(std::locale::classic());u_te<<std::setprecision(17)<<water_u/4.184;
        const auto uv_te=execute_dos(parse_dos("<Noion<InTE>V="+volume_text.str()+",U="+u_te.str()+",[H]=2,[O]=1;"),tv_opts,data);
        check(uv_te.status=="complete" && std::abs(uv_te.points[0].uv_result->tv_result.temperature_K-1000)<0.01,"DOS UV technical units");
        const auto soot_job=parse_dos("<Noion>P=.1,T=1800,[C]=1,[H]=4;");
        const std::vector<std::string> soot_names{"CH4","H2","H","C(gr)"};
        const auto soot_tp=solve(Request{1800,100000,soot_job.elements,soot_names},data);
        check(std::any_of(soot_tp.amounts.begin(),soot_tp.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;}),"soot fixture lacks condensate");
        std::ostringstream soot_volume;soot_volume.imbue(std::locale::classic());soot_volume<<std::setprecision(17)<<soot_tp.properties.ideal_gas_volume_m3;
        DosOptions soot_opts;soot_opts.candidates=soot_names;
        const auto fixed_gas_soot=execute_dos(parse_dos("<Noion>P=.1,T=1800,[C]=1,[H]=4,FIX=H2-1;"),soot_opts,data);
        check(fixed_gas_soot.status=="complete" && fixed_gas_soot.points[0].output,"fixed gas soot TP fixture");
        const auto& fixed_gas_soot_tp=*std::get<SingleSnapshot>(fixed_gas_soot.points[0].output->snapshot->result).tp_result;
        check(std::any_of(fixed_gas_soot_tp.amounts.begin(),fixed_gas_soot_tp.amounts.end(),[](const Amount& x){return x.condensed && x.moles>0;}),"fixed gas soot fixture must contain active condensate");
        std::ostringstream fixed_soot_v,fixed_soot_u;fixed_soot_v.imbue(std::locale::classic());fixed_soot_u.imbue(std::locale::classic());
        fixed_soot_v<<std::setprecision(17)<<fixed_gas_soot_tp.properties.ideal_gas_volume_m3;
        fixed_soot_u<<std::setprecision(17)<<(fixed_gas_soot_tp.properties.enthalpy_J-fixed_gas_soot_tp.pressure_Pa*fixed_gas_soot_tp.properties.ideal_gas_volume_m3)/1000;
        const auto fixed_soot_tv=execute_dos(parse_dos("<Noion>V="+fixed_soot_v.str()+",T=1800,[C]=1,[H]=4,FIX=H2-1;"),soot_opts,data);
        check(fixed_soot_tv.status=="complete" && fixed_soot_tv.points[0].output && dos_json(fixed_soot_tv).find("gas_only_condensed_volume_ignored")!=std::string::npos,"fixed gas VT must identify gas-volume approximation");
        auto fixed_soot_uv_opts=soot_opts;fixed_soot_uv_opts.t_min=1700;fixed_soot_uv_opts.t_max=1900;
        const auto fixed_soot_uv=execute_dos(parse_dos("<Noion>V="+fixed_soot_v.str()+",U="+fixed_soot_u.str()+",[C]=1,[H]=4,FIX=H2-1;"),fixed_soot_uv_opts,data);
        check_condensed_uv(fixed_soot_uv,1800,fixed_gas_soot_tp.properties.ideal_gas_volume_m3);
        verify_volume_fixed_condensate(data);
        // A search probe can contain condensate while the target is gas-only.
        DosOptions carbon_opts;carbon_opts.candidates={"CO","CO2","O2","C(gr)"};
        const auto carbon_tp=execute_dos(parse_dos("<Noion>P=.1,T=2500,[C]=1,[O]=1.5,FIX=O2-.1;"),carbon_opts,data);
        check(carbon_tp.status=="complete" && carbon_tp.points[0].output,"UV probe gas target fixture");
        const auto& carbon_target=*std::get<SingleSnapshot>(carbon_tp.points[0].output->snapshot->result).tp_result;
        check(std::none_of(carbon_target.amounts.begin(),carbon_target.amounts.end(),[](const Amount& x){return x.condensed && x.moles>0;}),"UV target must be gas only");
        std::ostringstream carbon_v,carbon_u;carbon_v.imbue(std::locale::classic());carbon_u.imbue(std::locale::classic());
        carbon_v<<std::setprecision(17)<<carbon_target.properties.ideal_gas_volume_m3;
        carbon_u<<std::setprecision(17)<<(carbon_target.properties.enthalpy_J-carbon_target.pressure_Pa*carbon_target.properties.ideal_gas_volume_m3)/1000;
        const auto carbon_low=execute_dos(parse_dos("<Noion>V="+carbon_v.str()+",T=900,[C]=1,[O]=1.5,FIX=O2-.1;"),carbon_opts,data);
        check(carbon_low.status=="complete" && carbon_low.points[0].output && dos_json(carbon_low).find("gas_only_condensed_volume_ignored")!=std::string::npos,"UV lower probe must contain condensate");
        auto carbon_uv_opts=carbon_opts;carbon_uv_opts.t_min=900;carbon_uv_opts.t_max=2600;
        const auto carbon_uv_job=parse_dos("<Noion>V="+carbon_v.str()+",U="+carbon_u.str()+",[C]=1,[O]=1.5,FIX=O2-.1;");
        const auto carbon_uv_wide=execute_dos(carbon_uv_job,carbon_uv_opts,data);
        check(carbon_uv_wide.status=="complete" && carbon_uv_wide.points[0].uv_result,"UV accepts condensed intermediate probe");
        near(carbon_uv_wide.points[0].uv_result->tv_result.temperature_K,2500,.05,"UV wide target temperature");
        check(std::any_of(carbon_uv_wide.points[0].uv_result->warnings.begin(),carbon_uv_wide.points[0].uv_result->warnings.end(),[](const std::string& w){return w.find("UV search probe")!=std::string::npos;}),"UV probe approximation warning");
        carbon_uv_opts.t_min=2400;
        const auto carbon_uv_gas=execute_dos(carbon_uv_job,carbon_uv_opts,data);
        check(carbon_uv_gas.status=="complete" && carbon_uv_gas.points[0].uv_result,"UV all-gas bracket should succeed");
        near(carbon_uv_gas.points[0].uv_result->tv_result.temperature_K,2500,.05,"UV all-gas target temperature");
        const auto molar_job=parse_dos("<Noion<PrM>P=.1,T=1800,[C]=1,[H]=4;");
        const auto fraction_job=parse_dos("<Noion<PrFull<PrR>P=.1,T=1800,[C]=1,[H]=4;");
        const auto pressure_job=parse_dos("<Noion<PrFull<PrP>P=.1,T=1800,[C]=1,[H]=4;");
        const auto molar_result=execute_dos(molar_job,soot_opts,data);
        const auto fraction_result=execute_dos(fraction_job,soot_opts,data);
        const auto pressure_result=execute_dos(pressure_job,soot_opts,data);
        check(molar_result.status=="complete" && fraction_result.status=="complete" && pressure_result.status=="complete","print mode calculation");
        const auto& composition=*std::get<SingleSnapshot>(fraction_result.points[0].output->snapshot->result).tp_result;
        const auto fractions=dos_report(fraction_result), partial_pressures=dos_report(pressure_result);
        double gas_total=0; for(const auto& amount:composition.amounts) if(!amount.condensed)gas_total+=amount.moles;
        double fraction_total=0,pressure_total=0;
        for(const auto& amount:composition.amounts) {
            if(amount.condensed) {
                const double expected=amount.moles*(*atomic_mass_g_mol(element_index("C").value()))/1000;
                near(report_number(fractions,amount.name+" [конденсированная, массовая доля] = "),expected,1e-10,"PrR condensed mass fraction");
                near(report_number(partial_pressures,amount.name+" [конденсированная, массовая доля] = "),expected,1e-10,"PrP condensed mass fraction");
            } else {
                const double fraction=report_number(fractions,amount.name+" [газ, объёмная доля] = ");
                const double partial=report_number(partial_pressures,amount.name+" [газ, МПа] = ");
                near(fraction,amount.moles/gas_total,1e-10,"PrR gas volume fraction");
                near(partial,amount.moles/gas_total*0.1,1e-10,"PrP gas partial pressure");
                fraction_total+=fraction; pressure_total+=partial;
            }
        }
        near(fraction_total,1,1e-10,"PrR gas fractions sum");
        near(pressure_total,0.1,1e-10,"PrP pressures sum");
        check(molar_result.points[0].output->text==fraction_result.points[0].output->text &&
              molar_result.points[0].output->text==pressure_result.points[0].output->text,"print mode changed numeric JSON result");
        check(parse_dos("<Noion<PrM<PrP<PrR>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::volume_fraction,"last PrR wins");
        check(parse_dos("<Noion<PrR<PrP<PrM>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::molar,"last PrM wins");
        check(parse_dos("<Noion<PrM<PrP<PrM>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::molar,"repeated print mode order");
        check(parse_dos("<Noion<PrM<PrC>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::number_density,"last PrC wins");
        check(parse_dos("<Noion<PrC<PrR>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::volume_fraction,"PrR overrides PrC");
        check(parse_dos("<Noion<PrC<PrP>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::partial_pressure,"PrP overrides PrC");
        check(parse_dos("<Noion<PrC<PrM>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::molar,"PrM overrides PrC");
        check(parse_dos("<Noion<PrC<PrP<PrC>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::number_density,"repeated PrC order");
        check(!parse_dos("P=.1,T=1800,[C]=1;").print_full_composition,"default PrDom");
        check(parse_dos("<PrDom<PrFull>P=.1,T=1800,[C]=1;").print_full_composition,"PrFull overrides PrDom");
        check(!parse_dos("<PrFull<PrDom>P=.1,T=1800,[C]=1;").print_full_composition,"PrDom overrides PrFull");
        check(parse_dos("<PrFull<PrDom<PrFull>P=.1,T=1800,[C]=1;").print_full_composition,"repeated output selector order");
        check(!parse_dos("<PrDom<PrFull<PrDom>P=.1,T=1800,[C]=1;").print_full_composition,"repeated PrDom order");
        check(parse_dos("<Prf>P=.1,T=1800,[C]=1;").print_full_composition && !parse_dos("<Prd>P=.1,T=1800,[C]=1;").print_full_composition,"abbreviated output selectors");
        check(parse_dos("<Noion<PrTE<PrSI>P=.1,T=1800,[C]=1;").print_technical_units==false,"last PrSI wins");
        check(parse_dos("<Noion<PrSI<PrTE<PrSI>P=.1,T=1800,[C]=1;").print_technical_units==false,"repeated output units order");
        check(parse_dos("<Noion<PrP<PrR<PrTE>P=.1,T=1800,[C]=1;").print_technical_units,"PrP overridden before PrTE");
        check(parse_dos("<Noion<PrP<PrTE<PrSI>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::partial_pressure,"PrTE overridden before PrP");
        check(parse_dos("<Noion<PrTE<PrP>P=.1,T=1800,[C]=1;").print_mode==DosPrintMode::partial_pressure,"technical partial pressures accepted");
        const auto technical=execute_dos(parse_dos("<Noion<PrFull<PrTE<PrR>P=.1,T=1800,[C]=1,[H]=4;"),soot_opts,data);
        check(technical.status=="complete", "PrTE equilibrium");
        const auto te_report=dos_report(technical);const auto& props=composition.properties;
        check(te_report.find("техническая система")!=std::string::npos,"technical units heading");
        near(report_number(te_report,"P, кгс/см² = "),composition.pressure_Pa/98066.5,1e-10,"PrTE pressure");
        near(report_number(te_report,"H, ккал/кг = "),props.enthalpy_J/4184,1e-7,"PrTE enthalpy");
        near(report_number(te_report,"U (без объёма конденсатов), ккал/кг = "),(props.enthalpy_J-composition.pressure_Pa*props.ideal_gas_volume_m3)/4184,1e-7,"PrTE internal energy");
        near(report_number(te_report,"S, ккал/(кг K) = "),props.entropy_J_per_K/4184,1e-9,"PrTE entropy");
        near(report_number(te_report,"G, ккал/кг = "),props.gibbs_energy_J/4184,1e-7,"PrTE Gibbs energy");
        near(report_number(te_report,"Cp замороженная, ккал/(кг K) = "),props.frozen_heat_capacity_J_per_K/4184,1e-9,"PrTE heat capacity");
        check(technical.points[0].output->text==fraction_result.points[0].output->text,"PrTE changed numeric JSON result");
        const auto tech_pressure=execute_dos(parse_dos("<Noion<PrFull<PrTE<PrP>P=.1,T=1800,[C]=1,[H]=4;"),soot_opts,data);
        const auto tech_pressures=dos_report(tech_pressure);
        double ata_sum=0;
        for(const auto& amount:composition.amounts) {
            if(amount.condensed) {
                const double expected=amount.moles*(*atomic_mass_g_mol(element_index("C").value()))/1000;
                near(report_number(tech_pressures,amount.name+" [конденсированная, массовая доля] = "),expected,1e-10,"PrTE PrP condensed mass");
            } else {
                const auto ata=report_number(tech_pressures,amount.name+" [газ, ата] = ");
                near(ata,amount.moles/gas_total*composition.pressure_Pa/98066.5,1e-10,"PrTE PrP gas pressure");
                ata_sum+=ata;
            }
        }
        near(ata_sum,composition.pressure_Pa/98066.5,1e-10,"PrTE PrP pressures sum");
        check(tech_pressure.points[0].output->text==molar_result.points[0].output->text,"PrTE PrP changed JSON result");
        // Independent source: ASTRA EXAMPLES/EXAMPLE5, CP866 output labelled
        // "ата (масс.доли)". Preserve its rounded gas pressures as proportional
        // amounts; do not claim to reproduce its condensed-volume equilibrium.
        auto example5=tech_pressure;
        auto& example_tp=*std::get<SingleSnapshot>(example5.points[0].output->snapshot->result).tp_result;
        example_tp.pressure_Pa=63.3972*98066.5;
        example_tp.amounts={{"O",false,24.7803},{"O2",false,1.73433},{"O3",false,.0000182},
            {"Zr",false,.890844},{"Zr2",false,.0000214},{"ZrO",false,26.1816},
            {"ZrO2",false,9.17303},{"O+",false,.2056e-6},{"O-",false,.0427206},
            {"O2+",false,.5547e-6},{"O2-",false,.0013393},{"Zr+",false,.0124941},
            {"ZrO+",false,.306077},{"e-",false,.274511},{"ZrO2(cr)",true,.478184/.123222}};
        example5.condensed_molar_mass_kg["ZrO2(cr)"]=.123222;
        const auto example_text=dos_report(example5);
        near(report_number(example_text,"O [газ, ата] = "),24.7803,0.00005,"ASTRA EXAMPLE5 oxygen partial pressure");
        near(report_number(example_text,"ZrO [газ, ата] = "),26.1816,0.00005,"ASTRA EXAMPLE5 ZrO partial pressure");
        near(report_number(example_text,"ZrO2(cr) [конденсированная, массовая доля] = "),.478184,1e-10,"ASTRA EXAMPLE5 condensed fraction");
        near(report_number(example_text,"P, кгс/см² = "),63.3972,1e-9,"ASTRA EXAMPLE5 total pressure");
        // Controlled snapshot exercises the exact threshold for gas, ions,
        // electrons and pure condensate independently of solver tolerances.
        auto dominant=fraction_result;
        dominant.job.print_full_composition=false;
        auto& dominant_tp=*std::get<SingleSnapshot>(dominant.points[0].output->snapshot->result).tp_result;
        dominant_tp.amounts={{"major",false,2.0},{"below",false,std::nextafter(1e-6,0.0)},
            {"boundary",false,1e-6},{"ion+",false,1.1e-6},{"e-",false,1.1e-6},
            {"solid-below",true,std::nextafter(1e-6,0.0)},{"solid-boundary",true,1e-6}};
        dominant.condensed_molar_mass_kg["solid-boundary"]=0.012;
        dominant.condensed_molar_mass_kg["solid-below"]=0.012;
        const auto full_json=dos_json(dominant);
        for(const auto mode:{DosPrintMode::molar,DosPrintMode::volume_fraction,DosPrintMode::partial_pressure}) {
            dominant.job.print_mode=mode;
            const auto report=dos_report(dominant);
            check(report.find("below [газ") == std::string::npos && report.find("solid-below [конденсированная") == std::string::npos,"PrDom excludes sub-threshold gas and solid");
            check(report.find("boundary [газ") != std::string::npos && report.find("solid-boundary [конденсированная") != std::string::npos,"PrDom includes exact threshold");
            check(report.find("ion+ [газ") != std::string::npos && report.find("e- [газ") != std::string::npos,"PrDom includes ions and electrons by amount");
            if(mode==DosPrintMode::volume_fraction)
                near(report_number(report,"major [газ, объёмная доля] = "),2.0/(2.0+std::nextafter(1e-6,0.0)+1e-6+2.2e-6),1e-10,"PrDom fractions retain filtered gas in denominator");
            check(dos_json(dominant)==full_json,"PrDom mode changed JSON");
        }
        dominant.job.print_full_composition=true;
        check(dos_report(dominant).find("below [газ")!=std::string::npos && dos_report(dominant).find("solid-below [конденсированная")!=std::string::npos,"PrFull includes sub-threshold components");
        check(dos_json(dominant)==full_json,"PrFull changed JSON");
        auto density_fixture=fixed_added;density_fixture.job.print_mode=DosPrintMode::number_density;
        auto& density_state=*std::get<SingleSnapshot>(density_fixture.points[0].output->snapshot->result).tp_result;
        density_state.properties.ideal_gas_volume_m3=2;
        density_state.amounts={{"at",false,1e-6},{"below",false,std::nextafter(1e-6,0.0)},{"zero-solid",true,0}};
        density_fixture.job.print_full_composition=false;
        const auto density_dom=dos_report(density_fixture);
        check(density_dom.find("at [газ, 1/см³] = ")!=std::string::npos && density_dom.find("below [газ, 1/см³] = ")==std::string::npos,"PrC applies PrDom threshold to mol/kg");
        near(report_number(density_dom,"at [газ, 1/см³] = "),1e-6*6.02214076e17/2,1,"PrC exact threshold included");
        density_fixture.job.print_full_composition=true;
        const auto density_full=dos_report(density_fixture);
        check(density_full.find("below [газ, 1/см³] = ")!=std::string::npos && report_number(density_full,"zero-solid [конденсированная, моль/кг] = ")==0,"PrC full includes below threshold and inactive solid");
        density_fixture.job.print_full_composition=false;
        density_state.amounts[2].moles=std::numeric_limits<double>::denorm_min();
        check(dos_report(density_fixture).find("zero-solid")==std::string::npos,"PrC hides a trace condensate below the threshold");
        density_state.amounts[2].moles=1.5;
        near(report_number(dos_report(density_fixture),"zero-solid [конденсированная, моль/кг] = "),1.5,1e-12,"PrC keeps the condensed molar amount");
        density_fixture.job.print_full_composition=true;
        density_state.amounts={{"tiny",false,1e-300}};density_state.properties.ideal_gas_volume_m3=1e24;
        near(report_number(dos_report(density_fixture),"tiny [газ, 1/см³] = "),6.02214076e-307,1e-317,"PrC handles intermediate division underflow");
        for(const auto& example:std::vector<std::pair<double,double>>{{1e300,1e-100},{std::numeric_limits<double>::denorm_min(),std::numeric_limits<double>::max()}}) {
            density_state.amounts={{"extreme",false,example.first}};density_state.properties.ideal_gas_volume_m3=example.second;
            try { (void)dos_report(density_fixture);throw std::runtime_error("PrC unrepresentable density accepted"); }
            catch(const std::runtime_error& e){check(std::string(e.what()).find("not representable")!=std::string::npos,"PrC extreme density diagnostic");}
        }
        for(const double invalid:{0.0,-1.0,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
            density_state.amounts={{"gas",false,1}};density_state.properties.ideal_gas_volume_m3=invalid;
            try { (void)dos_report(density_fixture);throw std::runtime_error("PrC invalid volume accepted"); }
            catch(const std::runtime_error& e){check(std::string(e.what()).find("finite positive gas volume")!=std::string::npos,"PrC invalid volume diagnostic");}
        }
        density_state.properties.ideal_gas_volume_m3=1;
        for(const double invalid:{-1.0,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
            density_state.amounts={{"gas",false,invalid}};
            try { (void)dos_report(density_fixture);throw std::runtime_error("PrC invalid amount accepted"); }
            catch(const std::runtime_error& e){check(std::string(e.what()).find("Invalid amount")!=std::string::npos,"PrC invalid amount diagnostic");}
        }
        const auto real_dom=execute_dos(parse_dos("<Noion<PrDom>P=.1,T=1000,[H]=2,[O]=1;"),DosOptions{},data);
        const auto real_full=execute_dos(parse_dos("<Noion<PrFull>P=.1,T=1000,[H]=2,[O]=1;"),DosOptions{},data);
        check(real_dom.status=="complete" && real_full.status=="complete","real PrDom and PrFull calculation");
        check(dos_report(real_dom).find("OH [газ] = ")==std::string::npos && dos_report(real_full).find("OH [газ] = ")!=std::string::npos,"real OH filtered only from PrDom report");
        const auto real_species=[](const DosResult& result) {
            return parse(dos_json(result)).object.at("points").array[0].object.at("result").object.at("species").array;
        };
        const auto dom_species=real_species(real_dom), full_species=real_species(real_full);
        bool found_oh=false;
        for(const auto& item:dom_species) if(item.object.at("name").text=="OH") {
            const double quantity=item.object.at("amount_mol").number;
            check(quantity>=0 && quantity<1e-6,"real OH below threshold in JSON");
            for(const auto& full_item:full_species) if(full_item.object.at("name").text=="OH") {
                near(full_item.object.at("amount_mol").number,quantity,1e-20,"PrDom retains OH amount in JSON");found_oh=true;
            }
        }
        check(found_oh,"real OH missing from JSON");
        const auto te_series=execute_dos(parse_dos("<Noion<PrTE<PrM<List>T=1800,P=.1,.2,[C]=1,[H]=4;"),soot_opts,data);
        near(report_number(dos_report(te_series),"Точка 1  P = "),100000/98066.5,1e-10,"PrTE series axis");
        auto missing_masses=fraction_result;missing_masses.condensed_molar_mass_kg.clear();
        try { (void)dos_report(missing_masses);throw std::runtime_error("missing condensed mass accepted"); }
        catch(const std::runtime_error& e) { check(std::string(e.what()).find("molar mass unavailable")!=std::string::npos,"missing condensed mass diagnostic"); }
        auto no_gas=fraction_result;
        auto& no_gas_tp=*std::get<SingleSnapshot>(no_gas.points[0].output->snapshot->result).tp_result;
        for(auto& amount:no_gas_tp.amounts) if(!amount.condensed)amount.moles=0;
        try { (void)dos_report(no_gas);throw std::runtime_error("zero gas accepted"); }
        catch(const std::runtime_error& e) { check(std::string(e.what()).find("without a finite positive gas")!=std::string::npos,"zero gas diagnostic"); }
        const double soot_u=(soot_tp.properties.enthalpy_J-soot_tp.pressure_Pa*soot_tp.properties.ideal_gas_volume_m3)/1000;
        std::ostringstream soot_energy;soot_energy.imbue(std::locale::classic());soot_energy<<std::setprecision(17)<<soot_u;
        soot_opts.t_min=1700;soot_opts.t_max=1900;
        const auto soot_uv=execute_dos(parse_dos("<Noion>V="+soot_volume.str()+",U="+soot_energy.str()+",[C]=1,[H]=4;"),soot_opts,data);
        check_condensed_uv(soot_uv,1800,soot_tp.properties.ideal_gas_volume_m3);
        DosOptions pure_condensed_opts;pure_condensed_opts.candidates={"C(gr)"};pure_condensed_opts.t_min=1700;pure_condensed_opts.t_max=1900;
        const auto pure_condensed_uv=execute_dos(parse_dos("<Noion>V=1,U=0,[C]=1;"),pure_condensed_opts,data);
        check(pure_condensed_uv.status=="failed" && !pure_condensed_uv.points[0].uv_result,"UV must reject zero gas phase");
        const auto soot_tv=execute_dos(parse_dos("<Noion>V="+soot_volume.str()+",T=1800,[C]=1,[H]=4;"),soot_opts,data);
        check(soot_tv.status=="complete" && soot_tv.points[0].output && dos_json(soot_tv).find("gas_only_condensed_volume_ignored")!=std::string::npos,"DOS VT must identify gas-volume approximation");
        const auto& soot_state=*std::get<SingleSnapshot>(soot_tv.points[0].output->snapshot->result).tp_result;
        check(soot_state.gas_only_condensed_volume_ignored,"DOS VT snapshot volume marker missing");
        check(dos_report(soot_tv).find("объём конденсата не учитывается")!=std::string::npos,"DOS VT warning missing");
        const auto soot_series=execute_dos(parse_dos("<Noion<List>V="+soot_volume.str()+",T=1800,1800,1801,[C]=1,[H]=4;"),soot_opts,data);
        check(soot_series.status=="complete" && soot_series.points.size()==2 && soot_series.points[1].output && dos_json(soot_series).find("gas_only_condensed_volume_ignored")!=std::string::npos,"condensed VT series");
        check(soot_series.points[1].value==1801,"condensed VT duplicate displaced the second temperature");
        auto bad_tv=execute_dos(parse_dos("<Noion>V="+soot_volume.str()+",T=1800,[C]=1,[H]=4;"),soot_opts,data,
            {[](const Request& r,const std::vector<Species>& d){auto v=solve(r,d);v.pressure_Pa*=2;return v;},solve_hp});
        check(bad_tv.status=="failed" && !bad_tv.points[0].output && bad_tv.points[0].error.find("equation of state")!=std::string::npos,"condensed VT must reject broken equation of state");
        auto bad_kkt=execute_dos(parse_dos("<Noion>V="+soot_volume.str()+",T=1800,[C]=1,[H]=4;"),soot_opts,data,
            {[](const Request& r,const std::vector<Species>& d){auto v=solve(r,d);v.max_kkt_residual=1;return v;},solve_hp});
        check(bad_kkt.status=="failed" && !bad_kkt.points[0].output,"condensed VT must reject broken KKT");
        auto bad_atoms=execute_dos(parse_dos("<Noion>V="+soot_volume.str()+",T=1800,[C]=1,[H]=4;"),soot_opts,data,
            {[](const Request& r,const std::vector<Species>& d){auto v=solve(r,d);for(auto& a:v.amounts)if(a.condensed && a.moles>0){a.moles*=2;break;}return v;},solve_hp});
        check(bad_atoms.status=="failed" && bad_atoms.points[0].error.find("element balance")!=std::string::npos,"condensed VT must reject broken elemental balance");
        for(int property=0;property<4;++property) {
            auto invalid=execute_dos(parse_dos("<Noion>V="+soot_volume.str()+",T=1800,[C]=1,[H]=4;"),soot_opts,data,
                {[property](const Request& r,const std::vector<Species>& d){auto v=solve(r,d);const double nan=std::numeric_limits<double>::quiet_NaN();
                    if(property==0)v.properties.enthalpy_J=nan;else if(property==1)v.properties.entropy_J_per_K=nan;
                    else if(property==2)v.properties.gibbs_energy_J=nan;else v.properties.frozen_heat_capacity_J_per_K=nan;return v;},solve_hp});
            check(invalid.status=="failed" && !invalid.points[0].output,"condensed VT must reject nonfinite thermodynamic properties");
        }

        const auto ar_index=element_index("Ar").value(), cl_index=element_index("Cl").value();
        const auto mixed_elements=parse_dos("<Noion> P=.1,T=3000,[AR]=1,[Cl]=2;");
        near(mixed_elements.elements[ar_index],1000.0/(39.948+2*35.453),1e-10,"Ar normalization");
        near(mixed_elements.elements[cl_index],2000.0/(39.948+2*35.453),1e-10,"Cl normalization");
        const auto formula=formula_atoms("ArCl2");
        near(formula[ar_index],1,0,"Ar formula"); near(formula[cl_index],2,0,"Cl formula");
        const auto upper_ar=formula_atoms("AR"); const auto upper_cl=formula_atoms("CL");
        near(upper_ar[ar_index],1,0,"uppercase ASTRA Ar"); near(upper_cl[cl_index],1,0,"uppercase ASTRA Cl");
        // ASTRA names differ from conventional formulae: CO is cobalt, C1O is CO.
        const auto co_index=element_index("Co").value();
        const auto astra_cobalt=parse_dos("<Noion>P=.1,T=3000,(100%CO);");
        const auto astra_cobalt_mixed_case=parse_dos("<Noion>P=.1,T=3000,(100%Co);");
        near(astra_cobalt.elements[co_index],1000.0/58.9332,1e-10,"ASTRA CO must mean Co");
        near(astra_cobalt_mixed_case.elements[co_index],astra_cobalt.elements[co_index],0,"ASTRA element case");
        check(astra_cobalt.elements[0]==0 && astra_cobalt.elements[2]==0,"cobalt must not create C or O");
        const auto astra_co=parse_dos("<Noion>P=.1,T=3000,(100%C1O);");
        near(astra_co.elements[0],1000.0/(12.0107+15.9994),1e-10,"ASTRA C1O carbon");
        near(astra_co.elements[2],astra_co.elements[0],0,"ASTRA C1O oxygen");
        check(astra_co.elements[co_index]==0,"C1O must not mean cobalt");
        const auto conventional_co=formula_atoms("CO");
        check(conventional_co[0]==1 && conventional_co[2]==1 && conventional_co[co_index]==0,"ordinary CO formula changed");
        const auto conventional_gui=parse_dos("<Noion>P=.1,T=3000,(100%CO);",DosFormulaSyntax::conventional);
        near(conventional_gui.elements[0],astra_co.elements[0],0,"ordinary formula mode preserved");
        for (const auto* input : {"CO2","CO","CH4","NO2","NO","Co2","H2O","He","N2",
                                  "CH3CH3","CO0.1O0.2","CH0.5","CO2e-2","CH1e-12","C1e+2O2"}) {
            const auto encoded=astra_formula_from_conventional(input);
            check(astra_formula_atoms(encoded)==formula_atoms(input),
                  std::string("conventional formula lost atoms in ASTRA encoding: ")+input);
        }
        for (const auto* input : {"H2O","He","N2","Co2","C1e+2O2"})
            check(astra_formula_from_conventional(input)==input,"unambiguous formula spelling changed");
        check(astra_formula_from_conventional("CO2")=="C1O2" &&
              astra_formula_from_conventional("CO")=="C1O1" &&
              astra_formula_from_conventional("CH4")=="C1H4","explicit ASTRA unit coefficients missing");
        for (const auto* input : {"CO2","CO","CH4","NO2","NO"}) {
            const std::string prefix="<Noion>P=.1,T=3000,(100%";
            const auto conventional=parse_dos(prefix+input+");",DosFormulaSyntax::conventional);
            const auto generated=parse_dos(prefix+astra_formula_from_conventional(input)+");");
            check(generated.elements==conventional.elements &&
                  generated.pressure_MPa==conventional.pressure_MPa && generated.temperature_K==conventional.temperature_K,
                  "generated DOS source changed the conventional composition");
        }
        const auto nobelium_mass=atomic_mass_g_mol(*element_index("No"));
        if (nobelium_mass) {
            check(astra_formula_from_conventional("No")=="No" &&
                  astra_formula_atoms(astra_formula_from_conventional("No"))==formula_atoms("No"),
                  "nobelium formula changed to nitrogen oxide");
        } else {
            bool missing_mass=false;
            try { (void)astra_formula_from_conventional("No"); }
            catch (const std::runtime_error& error) {
                missing_mass=std::string(error.what()).find("Atomic mass unavailable for No")!=std::string::npos;
            }
            check(missing_mass,"ASTRA formula encoding guessed an unavailable atomic mass");
        }
        for (const auto* input : {"","co2","C0","C-1","C1e+","C1e9999","CH4;","(OH)2"}) {
            bool invalid=false;
            try { (void)astra_formula_from_conventional(input); }
            catch (const std::runtime_error&) { invalid=true; }
            check(invalid,std::string("ASTRA formula encoding accepted invalid conventional input: ")+input);
        }
        for(const auto& item:std::vector<std::pair<std::string,std::string>>{{"Er","ER"},{"Eu","EU"},{"Es","ES"}}) {
            const auto idx=element_index(item.first).value();
            const auto mass=atomic_mass_g_mol(idx);
            try {
                const auto atoms=formula_atoms("C1"+item.first+"2");
                check(mass.has_value() && atoms[0]==1 && atoms[idx]==2,"conventional exponent vs element");
            } catch(const std::runtime_error& e) {
                check(!mass && std::string(e.what()).find("Atomic mass unavailable for "+item.first)!=std::string::npos,"conventional element diagnostic");
            }
            try {
                const auto job=parse_dos("<Noion>P=.1,T=3000,(100%C1"+item.second+"2);");
                check(mass.has_value() && job.elements[0]>0 && job.elements[idx]>0,"ASTRA exponent vs element");
            } catch(const std::runtime_error& e) {
                check(!mass && std::string(e.what()).find("Atomic mass unavailable for "+item.first)!=std::string::npos,"ASTRA element diagnostic");
            }
        }
        check(formula_atoms("C1e+2")[0]==100 && formula_atoms("C1E-2")[0]==.01,"valid scientific formula coefficients");
        for(const auto* bad:{"C1e+","C1E-","C1e9999"}) {
            try { (void)formula_atoms(bad); throw std::runtime_error("invalid exponent accepted"); }
            catch(const std::runtime_error& e) { check(std::string(e.what())!="invalid exponent accepted","invalid formula exponent"); }
            rejected(std::string("<Noion>P=.1,T=3000,(100%")+bad+");","invalid DOS formula exponent");
        }
        rejected("<Noion>P=.1,T=3000,(100%CH3);","ASTRA nonfinal one-letter coefficient must be explicit");
        rejected("<Noion>P=.1,T=3000,(100%NAOH);","ASTRA NAOH missing oxygen coefficient");
        try { const auto naoh=parse_dos("<Noion>P=.1,T=3000,(100%NAO1H);");
            check(naoh.elements[element_index("Na").value()]>0 && naoh.elements[1]>0 && naoh.elements[2]>0,"ASTRA NAO1H composition"); }
        catch(const std::runtime_error& e) { check(std::string(e.what()).find("Atomic mass unavailable for Na")!=std::string::npos,"ASTRA NAO1H grammar diagnostic"); }
        rejected("<Noion>P=.1,T=3000,[Og]=1;", "unknown atomic mass must not be guessed");
        DosResult mixed_output{}; mixed_output.job=mixed_elements; mixed_output.status="failed";
        const auto mixed_elements_json=parse(dos_json(mixed_output));
        near(mixed_elements_json.object.at("input").object.at("element_moles").object.at("Ar").number,mixed_elements.elements[ar_index],1e-10,"Ar JSON input");
        near(mixed_elements_json.object.at("input").object.at("element_moles").object.at("Cl").number,mixed_elements.elements[cl_index],1e-10,"Cl JSON input");
        check(dos_report(mixed_output).find("Ar=")!=std::string::npos && dos_report(mixed_output).find("Cl=")!=std::string::npos,"new elements absent from report");

        // ASTRA §4.3.2(в): complete component enthalpies override I on a 1 kg basis.
        const auto component_h = parse_dos("<Noion> P=4.5,I=0,(75%O2[0]),(12%H2O[-187.02]),(13%C1H4[-74.85]);");
        near(component_h.enthalpy_kJ_kg, -32.1729, 1e-10, "component mass-weighted enthalpy");
        check(component_h.components[1].enthalpy_kJ_kg && *component_h.components[1].enthalpy_kJ_kg == -187.02, "component enthalpy retained");
        check(!component_h.warnings.empty() && component_h.warnings.back().find("replaced") != std::string::npos, "component enthalpy override warning");
        const auto renormalized_h = parse_dos("<Noion> P=.1,I=12,(1%O2[0 $ 1000]),(3%H2O[-100]);");
        near(renormalized_h.enthalpy_kJ_kg, -75, 1e-12, "component enthalpy normalized fractions");
        const auto cancelling_h = parse_dos("<Noion> P=.1,I=0,(50%H2[100]),(50%O2[-100]);");
        near(cancelling_h.enthalpy_kJ_kg, 0, 0, "opposite component enthalpies cancel");
        for(const auto* input : {"<Noion> P=.1,I=0,(50%H2[2e20]),(50%O2[2]);",
                                "<Noion> P=.1,I=0,(50%H2[2]),(50%O2[2e20]);",
                                "<Noion> P=.1,I=0,(50%H2[-2e20]),(50%O2[2]);"}) {
            try { (void)parse_dos(input); throw std::runtime_error("unrepresentable enthalpy sum accepted"); }
            catch(const std::runtime_error& e) { check(std::string(e.what()).find("cannot be represented in mixture sum")!=std::string::npos, "wrong enthalpy sum diagnostic"); }
        }
        for(const std::string start:{"<Noion>P=.1,I=0,1200,","<Noion>V=1,U=0,1200,"}) {
            const auto one=parse_dos(start+"(25%He[16000]),(50%Ar[1e-13]),(25%Ne[-16000]);");
            near(*one.energy_series_override->effective_value_kJ_kg,5e-14,0,"trace energy lost before cancellation");
            const auto reordered=parse_dos(start+"(25%He[1e20]),(25%Ne[-1e20]),(50%Ar[4000]);");
            const auto series=parse_dos(start+"(N0%He[1e20]),(N1%Ar[4000]),(N0%Ne[-1e20]),N0=25,20,N1=50,60;");
            check(series.composition_points.size()==2 &&
                  series.composition_points[0].energy_kJ_kg==reordered.energy_series_override->effective_value_kJ_kg &&
                  series.composition_points[0].energy_kJ_kg==2000 &&
                  series.composition_points[1].energy_kJ_kg==2400,"N energy depends on the order of the portions");
            check(prepare_dos_segment_inputs(series,data).size()==2,"energy metadata lost a compensated sum");
            const auto lost=parse_dos(start+"(N0%He[1e21]),(50%Ar[4000]),(N1%Ne[-1e21]),N0=25,25,N1=0,25;");
            check(!lost.composition_points.at(0).error.empty() && lost.composition_points.at(1).energy_kJ_kg==2000,
                  "an unrepresentable final contribution must still fail only its own row");
        }
        check(renormalized_h.components[0].density && *renormalized_h.components[0].density == 1000, "component density retained");
        const auto incomplete_h = parse_dos("<Noion> P=.1,I=-50,(1%O2[0]),(3%H2O);");
        near(incomplete_h.enthalpy_kJ_kg, -50, 0, "incomplete component enthalpies retain I");
        check(!incomplete_h.warnings.empty() && incomplete_h.warnings.back().find("incomplete") != std::string::npos, "incomplete enthalpies warning");
        const auto tp_h = parse_dos("<Noion> P=.1,T=3000,(100%H2O[-13400]);");
        check(!tp_h.hp && !tp_h.warnings.empty() && tp_h.warnings.back().find("not used") != std::string::npos, "TP enthalpy ignored with warning");
        const auto water_replaced=parse_dos("<Noion<List> P=.1,I=-13400,-13000,(100%H2O[-13400]);");
        check(water_replaced.energy_series_override && water_replaced.energy_series_override->requested_values_kJ_kg.size()==2 && water_replaced.values.empty(),"HP water series not replaced");
        DosOptions water_override_options;water_override_options.candidates={"H2O"};water_override_options.t_min=300;water_override_options.t_max=1000;
        const auto water_override_result=execute_dos(water_replaced,water_override_options,data);
        check(water_override_result.points.size()==1 && water_override_result.status=="complete" && water_override_result.points[0].output,"HP water override did not calculate one point");
        const auto water_step=parse_dos("<Noion<Step> P=.1,I=-13400,100,-13000,(100%H2O[-13400]);");
        check(water_step.axis.empty() && water_step.energy_series_override &&
              water_step.energy_series_override->requested_values_kJ_kg.size()==5 &&
              water_step.energy_series_override->effective_value_kJ_kg==-13400,"Step enthalpy override");
        const auto zero_density=parse_dos("<Noion>P=.1,I=0,(50%He[2000$0]),(50%Ar[2000$3]);");
        check(zero_density.components.at(0).density==0 && zero_density.enthalpy_kJ_kg==2000,
              "zero input density must preserve the component energy");
        rejected("<Noion> P=.1,I=0,(100%H2O[-13400 $ -1]);", "invalid component density");
        rejected("<Noion> P=.1,I=0,(100%H2O[-13400 $ NaN]);", "non-finite component density");
        rejected("<Noion> P=.1,I=0,(100%H2O[-13400 $ ]);", "missing component density");
        rejected("<Noion> P=.1,I=0,(100%H2O[1e308]);", "component enthalpy conversion overflow");

        // Percentages are by mass, not moles. Source-style EXAMPLE1 has a
        // descending temperature axis and explicitly opts out of ions here.
        const auto series = parse_dos("<Noion<Step> VAR=Gas properties, P=.01,T=4000,-500,3000,(20%C1O2),(80%O2);");
        near(series.elements[0], 4.54447335234438, 1e-8, "CO2/O2 C per kg");
        near(series.elements[2], 59.090821775003896, 1e-8, "CO2/O2 O per kg");
        check(series.axis == "T" && series.values == std::vector<double>({4000, 3500, 3000}), "descending input order");
        const auto ex4_step=parse_dos("<Noion<Step>I=-322,P=10,20,50.01,[Mg]=5,[C]=6,[Cl]=6;");
        check(ex4_step.values==std::vector<double>({10,30,50}),"EXAMPLE4 inclusive bound");
        const auto reverse_bound=parse_dos("<Noion<Step>P=.1,T=50,-20,9.99,[H]=2;");
        check(reverse_bound.values==std::vector<double>({50,30,10}),"descending nonintegral bound");
        const auto decimal_bound=parse_dos("<Noion<Step>P=.1,T=.1,.1,.3,[H]=2;");
        check(decimal_bound.values.size()==3 && decimal_bound.values.back()==.3,"decimal rounded boundary");
        const auto reverse_decimal=parse_dos("<Noion<Step>P=.1,T=.3,-.1,.1,[H]=2;");
        check(reverse_decimal.values.size()==3 && reverse_decimal.values.back()==.1,"descending rounded boundary");
        const auto count_limit=parse_dos("<Noion<Step>P=.1,T=1000,1,1255.5,[H]=2;");
        check(count_limit.values.size()==256 && count_limit.values.back()==1255,"256 points with nonintegral end");
        rejected("<Noion<Step>P=.1,T=1000,-1,1002,[H]=2;","wrong step direction accepted");
        rejected("<Noion<Step>P=.1,T=1e308,1e308,1.7e308,[H]=2;","step overflow accepted");
        rejected("<Noion<Step>P=.1,T=1,1e-20,2,[H]=2;","non-advancing step accepted");
        int calls = 0;
        CommandSolvers solvers{[&](const Request& request, const std::vector<Species>& species) {
            ++calls;
            return solve(request, species);
        }, solve_hp};
        const auto result = execute_dos(series, DosOptions{}, data, solvers);
        check(calls == 3 && result.status == "complete" && result.points.size() == 3, "series calculation and count");
        for (size_t i = 0; i < result.points.size(); ++i) {
            const auto& point = result.points[i];
            check(point.output && point.error.empty(), "expected successful node");
            const auto& single = std::get<SingleSnapshot>(point.output->snapshot->result);
            const auto& tp = *single.tp_result;
            near(tp.temperature_K, series.values[i], 1e-9, "series T order");
            near(tp.pressure_Pa, 10000, 1e-6, "MPa converted to Pa");
            const Request direct{series.values[i], 10000, series.elements, result.options.candidates};
            check(comparable(parse(point.output->text), parse(json(solve(direct, data)))), "DOS point differs from direct API");
        }
        const auto report = dos_report(result);
        const auto json_result = parse(dos_json(result));
        check(calls == 3, "rendering performed another solve");
        check(json_result.object.at("points").array.size() == 3, "JSON point count");
        check(json_result.object.at("points").array[1].object.at("status").text == "ok", "JSON node status");
        near(report_number(report, "P, МПа = "), 0.01, 1e-12, "report pressure units");
        near(report_number(report, "T, K = "), 4000, 1e-9, "report T");
        const auto& first = std::get<SingleSnapshot>(result.points[0].output->snapshot->result).tp_result.value();
        const auto& first_json = json_result.object.at("points").array[0].object.at("result").object;
        const auto& properties_json = first_json.at("properties").object;
        auto compare_specific = [&](const std::string& prefix, const char* json_key, double extensive) {
            const double printed = report_number(report, prefix);
            near(properties_json.at(json_key).number, extensive, std::abs(extensive) * 1e-12 + 1e-9, "typed versus JSON " + prefix);
            // Every job above uses 1 kg; J→kJ still requires the 1000 factor.
            const double expected = extensive / 1000;
            near(printed, expected, std::abs(expected) * 1e-10 + 1e-9, "report versus typed " + prefix);
            check(std::abs(printed - extensive) > std::abs(expected) * 0.1, "unit-error negative control " + prefix);
        };
        compare_specific("H, кДж/кг = ", "enthalpy_J", first.properties.enthalpy_J);
        compare_specific("S, кДж/(кг K) = ", "entropy_J_per_K", first.properties.entropy_J_per_K);
        compare_specific("G, кДж/кг = ", "gibbs_energy_J", first.properties.gibbs_energy_J);
        compare_specific("Cp замороженная, кДж/(кг K) = ", "frozen_heat_capacity_J_per_K", first.properties.frozen_heat_capacity_J_per_K);
        near(report_number(report, "Объём идеального газа без объёма конденсированных фаз, м3/кг = "),
             first.properties.ideal_gas_volume_m3, 1e-9, "report gas volume");
        bool compared_co2 = false;
        for (const auto& species : first.amounts) if (species.name == "CO2") {
            near(report_number(report, "CO2 [газ] = "), species.moles, std::abs(species.moles) * 1e-10 + 1e-12, "report CO2 mol/kg");
            for (const auto& entry : first_json.at("species").array) if (entry.object.at("name").text == "CO2") {
                near(entry.object.at("amount_mol").number, species.moles, std::abs(species.moles) * 1e-12 + 1e-12, "typed versus JSON CO2");
                compared_co2 = true;
            }
        }
        check(compared_co2, "CO2 missing from typed or JSON composition");
        check(report.find("Cp замороженная") != std::string::npos && report.find("недоступно") != std::string::npos &&
              report.find("Невязки элементов") != std::string::npos && report.find("не доказывает отсутствия сажи") != std::string::npos,
              "report omissions/limitations");

        // Controlled failure is injected once; other requested nodes still run.
        calls = 0;
        solvers.tp = [&](const Request& request, const std::vector<Species>& species) {
            ++calls;
            if (request.temperature_K == 3500) throw std::runtime_error("controlled middle failure");
            return solve(request, species);
        };
        const auto partial = execute_dos(series, DosOptions{}, data, solvers);
        const auto partial_json = parse(dos_json(partial));
        check(calls == 3 && partial.status == "partial" && partial.points[1].error == "controlled middle failure", "partial result");
        check(partial_json.object.at("points").array[1].object.at("status").text == "error" &&
              partial_json.object.at("points").array[1].object.count("result") == 0 &&
              dos_report(partial).find("controlled middle failure") != std::string::npos, "partial JSON/report");

        // Provenance is associated with the caller's original data vector, not
        // a per-point copy; even all-failed series must keep that provenance.
        const auto copied_data = data;
        auto synthetic_data = data;
        synthetic_data[0].synthetic = true;
        synthetic_data[0].synthetic_g_rt = 0;
        const std::string nasa_revision = "2f79a647e85737742fb08a127da00d1ea1d069da";
        const std::string nasa_sha = "fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363";
        auto check_provenance = [&](const std::vector<Species>& input_data, bool pinned, int failure_mode) {
            int point_calls = 0;
            CommandSolvers provenance_solvers{[&](const Request& request, const std::vector<Species>&) {
                ++point_calls;
                if (failure_mode == 2 || (failure_mode == 1 && request.temperature_K == 3500))
                    throw std::runtime_error("provenance controlled failure");
                // This seam exercises DOS result handling independently of the
                // fixture's numerical model, not synthetic-data physics.
                return solve(request, data);
            }, solve_hp};
            const auto checked = execute_dos(series, DosOptions{}, input_data, provenance_solvers);
            const std::string expected_status = failure_mode == 0 ? "complete" : failure_mode == 1 ? "partial" : "failed";
            check(checked.status == expected_status && checked.points.size() == 3 && point_calls == 3,
                  "provenance case status or solver count");
            const auto& provenance = checked.thermodynamic_data;
            check(provenance.kind == (pinned ? "NASA9_pinned" : "caller_supplied"), "typed provenance kind");
            check(pinned ? provenance.revision == nasa_revision : !provenance.revision, "typed provenance revision");
            check(pinned ? provenance.upstream_sha256 == nasa_sha : !provenance.upstream_sha256, "typed provenance SHA");
            near(provenance.standard_pressure_Pa, 100000, 0, "typed model standard pressure");

            const auto rendered_json = parse(dos_json(checked));
            const auto text = dos_report(checked);
            check(point_calls == 3, "provenance renderer re-solved");
            const auto& source = rendered_json.object.at("thermodynamic_data").object;
            check(source.at("kind").text == provenance.kind, "JSON provenance kind");
            near(source.at("standard_pressure_Pa").number, provenance.standard_pressure_Pa, 0, "JSON model standard pressure");
            for (const auto& entry : {std::make_pair("revision", provenance.revision),
                                      std::make_pair("upstream_sha256", provenance.upstream_sha256)}) {
                const auto& value = source.at(entry.first);
                check(entry.second ? value.type == 's' && value.text == *entry.second : value.type == 'n',
                      std::string("JSON provenance optional ") + entry.first);
            }
            check(text.find("Термодинамические данные: " + provenance.kind) != std::string::npos,
                  "report provenance kind");
            check(text.find("Редакция: " + (provenance.revision ? *provenance.revision : "неизвестно")) != std::string::npos,
                  "report provenance revision");
            check(text.find("SHA-256 исходных данных: " + (provenance.upstream_sha256 ? *provenance.upstream_sha256 : "неизвестно")) != std::string::npos,
                  "report provenance SHA");
            near(report_number(text, "Стандартное давление модели, Па = "), 100000, 0, "report model standard pressure");
            near(checked.job.pressure_MPa * 1e6, 10000, 0, "working pressure differs from model standard");
            if (failure_mode != 2)
                near(report_number(text, "P, МПа = "), 0.01, 1e-12, "report working pressure differs from model standard");
            const auto& points = rendered_json.object.at("points").array;
            check(points.size() == 3, "provenance case JSON points");
            for (size_t i = 0; i < points.size(); ++i) {
                const bool should_fail = failure_mode == 2 || (failure_mode == 1 && i == 1);
                check(points[i].object.at("status").text == (should_fail ? "error" : "ok"), "point status retained");
                if (should_fail) {
                    check(points[i].object.at("error").text == "provenance controlled failure" &&
                          !points[i].object.count("result") &&
                          text.find("provenance controlled failure") != std::string::npos,
                          "point failure retained in JSON and report");
                }
            }
        };
        for (int failure_mode = 0; failure_mode < 3; ++failure_mode) {
            check_provenance(data, true, failure_mode);
            check_provenance(copied_data, false, failure_mode);
            check_provenance(synthetic_data, false, failure_mode);
        }

        const auto hp_job = parse_dos("<Noion> P=.1,I=-13400,[H]=2,[O]=1;");
        DosOptions hp_options; hp_options.candidates = {"H2O"}; hp_options.t_min = 300; hp_options.t_max = 1000;
        const auto hp = execute_dos(hp_job, hp_options, data);
        check(hp.status == "complete" && hp.points[0].output, "HP job failed");
        const auto component_hp_job = parse_dos("<Noion> P=.1,I=0,(100%H2O[-13400]);");
        const auto component_hp = execute_dos(component_hp_job, hp_options, data);
        check(component_hp.status == "complete" && component_hp.points[0].output, "component HP job failed");
        const auto& component_hp_single = std::get<SingleSnapshot>(component_hp.points[0].output->snapshot->result);
        near(component_hp_single.hp_result->target_enthalpy_J, -13400000, 1e-8, "component enthalpy in HP solver");
        check(dos_report(component_hp).find("Component enthalpies replaced") != std::string::npos, "component warning shown in report");
        const auto& hp_single = std::get<SingleSnapshot>(hp.points[0].output->snapshot->result);
        near(hp_single.hp_result->tp_result.temperature_K, 310.640096664, 1e-5, "HP unit conversion example");
        near(hp_single.hp_result->target_enthalpy_J, -13400000, 1e-8, "kJ/kg to J on 1kg basis");
        check(std::abs(hp_single.hp_result->enthalpy_residual_J) <= 0.1 &&
              dos_report(hp).find("Невязка энтальпии") != std::string::npos, "HP residual and report");

        const auto enthalpy_list = parse_dos("<Noion<List>P=.1,I=-13400,-12500,-13000,[H]=2,[O]=1;");
        const auto enthalpy_result = execute_dos(enthalpy_list, hp_options, data);
        check(enthalpy_result.status == "complete" && enthalpy_result.points.size() == 3, "HP enthalpy list");
        const auto enthalpy_json = parse(dos_json(enthalpy_result));
        for (size_t i = 0; i < enthalpy_list.values.size(); ++i) {
            const auto& point = enthalpy_result.points[i];
            const auto& single = std::get<SingleSnapshot>(point.output->snapshot->result);
            near(single.hp_result->target_enthalpy_J, enthalpy_list.values[i] * 1000, 1e-8, "HP list target and units");
            const auto& point_json = enthalpy_json.object.at("points").array[i].object;
            check(point_json.at("parameter").text == "I", "HP list JSON axis");
            near(point_json.at("value").number, enthalpy_list.values[i], 0, "HP list input order");
        }
        const auto enthalpy_step = parse_dos("<Noion<Step>P=.1,I=-13400,100,-13200,[H]=2,[O]=1;");
        check(enthalpy_step.values == std::vector<double>({-13400,-13300,-13200}) &&
              execute_dos(enthalpy_step,hp_options,data).status == "complete", "HP enthalpy step");
        rejected("<Noion<List>P=.1,I=-13400,1e308,[H]=2,[O]=1;", "HP enthalpy conversion overflow");

        const auto acid = parse_dos("<Noion>P=.1,T=3000,(70%H1N1O3),(30%N2O4);");
        const double acid_mol = 700.0 / (1.00794 + 14.0067 + 3 * 15.9994);
        const double n2o4_mol = 300.0 / (2 * 14.0067 + 4 * 15.9994);
        near(acid.elements[1], acid_mol, 1e-8, "70/30 H by mass");
        near(acid.elements[3], acid_mol + 2 * n2o4_mol, 1e-8, "70/30 N by mass");
        const auto normalized = parse_dos("<Noion>P=.1,T=3000,(20%C1O2),(20%O2);");
        check(!normalized.warnings.empty() && normalized.percentage_sum == 40 &&
              normalized.components[0].normalized_percent == 50 && normalized.components[1].normalized_percent == 50,
              "normalization warning and fractions");

        {
            const auto portions = parse_dos("<Noion>P=.1,T=1000,(40%H2O),(60%H2O);");
            const auto whole = parse_dos("<Noion>P=.1,T=1000,(100%H2O);");
            check(portions.components.size()==2 && portions.components[0].normalized_percent==40 &&
                  portions.components[1].normalized_percent==60, "water portions retained in input order");
            for(size_t i=0;i<element_count;++i)
                near(portions.elements[i],whole.elements[i],1e-12,"separate water portions conserve the element inventory");
            const auto split_result = execute_dos(portions,{},data);
            const auto whole_result = execute_dos(whole,{},data);
            check(split_result.status=="complete" && split_result.points.at(0).candidates==whole_result.points.at(0).candidates,
                  "separate water portions select the same automatic products");
            const auto text = dos_report(split_result);
            check(text.find("H2O: исходно 40%")!=std::string::npos && text.find("H2O: исходно 60%")!=std::string::npos,
                  "report preserves both water portions");
            const auto divided = parse_dos("<Noion>P=.1,T=1000,(20%H2O),(30%H2O),(50%He);");
            const auto combined = parse_dos("<Noion>P=.1,T=1000,(50%H2O),(50%He);");
            for(size_t i=0;i<element_count;++i)
                near(divided.elements[i],combined.elements[i],1e-12,"both water portions count relative to helium");
            const auto mixed = execute_dos(divided,{},data);
            const auto reference = execute_dos(combined,{},data);
            check(mixed.status=="complete" && reference.status=="complete","both water/helium jobs converged");
            const auto& amounts = std::get<SingleSnapshot>(mixed.points.at(0).output->snapshot->result).tp_result->amounts;
            const auto& expected = std::get<SingleSnapshot>(reference.points.at(0).output->snapshot->result).tp_result->amounts;
            check(amounts.size()==expected.size(),"split water/helium product count");
            for(size_t i=0;i<amounts.size();++i) {
                check(amounts[i].name==expected[i].name,"split water/helium automatic candidate");
                near(amounts[i].moles,expected[i].moles,1e-9,"split water/helium product amount");
            }
            const auto zero = parse_dos("<Noion>P=.1,T=1000,(0%H2O),(100%H2O);");
            check(zero.components.size()==2 && zero.components[0].normalized_percent==0 && zero.elements==whole.elements,
                  "zero water portion retained without changing the positive inventory");
            const auto zero_he = parse_dos("<Noion>P=.1,T=1000,(100%H2O),(0%He);");
            // DOS echoes this input without a result; Ethermo solves the positive inventory.
            const auto without_he = execute_dos(zero_he,{},data);
            check(zero_he.elements==whole.elements && without_he.status=="complete" &&
                  without_he.points.at(0).candidates==whole_result.points.at(0).candidates,
                  "zero helium changed the inventory or the automatic products");
            rejected("<Noion>P=.1,T=1000,(0%He),(0%H2O);","all literal percentages zero");
            rejected("<Noion>P=.1,T=1000,(-1%He),(100%H2O);","negative literal mass percentage");
            check(parse_dos("<Noion>P=.1,I=0,(40%H2O),(60%H2O);").components.size()==2,"duplicate formula in P,I");
            check(parse_dos("<Noion>P=.1,I=0,(0%He),(100%H2O);").elements==whole.elements,
                  "isolated zero portion changed the water inventory in P,I");
            const auto overlap = parse_dos("<Noion>P=.1,T=1000,[H]=1,(100%H2O);");
            const double water_mol = 1000/(2*1.00794+15.9994);
            near(overlap.elements[*element_index("H")],(2*water_mol+1)/1.00100794,1e-10,"mixed hydrogen atom inventory");
            near(overlap.elements[*element_index("O")],water_mol/1.00100794,1e-10,"shared mixed water mass basis");
            const auto absent = parse_dos("<Noion>P=.1,T=1000,[He]=1,(N0%H2O),N0=50,100;");
            check(absent.composition_points.size()==2, "mixed N-series length");
            for(const auto& point:absent.composition_points)
                check(!point.elements && point.error.find("He")!=std::string::npos,"N series silently lost bracketed helium");
            check(parse_dos("<Noion>P=.1,I=0,[H]=1,(100%H2O);").elements==overlap.elements,
                  "mixed elements and percentages in P,I");

            const auto volume_mixed = parse_dos("<Noion>V=1,T=1000,[He]=1,(20%H2O),(30%H2O);");
            check(volume_mixed.tv && volume_mixed.mixed_input_mass_kg && volume_mixed.components.size()==2,
                  "V,T mixed portions lost their mass or split");
            near(*volume_mixed.mixed_input_mass_kg,1.004002602,1e-12,"V,T mixed input mass");
            near(volume_mixed.elements[*element_index("He")],1/1.004002602,1e-12,"V,T mixed helium inventory");
            near(volume_mixed.elements[*element_index("O")],water_mol/1.004002602,1e-10,"V,T mixed oxygen inventory");
            for(const auto* input:{"<Noion>V=1,T=1000,(0%H2O),(100%H2O);",
                                   "<Noion>V=1,T=1000,(0%He),(100%H2O);",
                                   "<Noion>T=1000,V=1,(100%H2O),(0%H2O);"})
                check(parse_dos(input).elements==whole.elements,"V,T zero portion changed the water inventory");
            check(parse_dos("<Noion>V=1,T=1000,(40%H2O),(60%H2O),(0%He);").elements==
                  parse_dos("<Noion>V=1,T=1000,(40%H2O),(60%H2O);").elements,
                  "V,T trailing zero portion changed the split water inventory");
            const auto ion_volumes=parse_dos("<Ion>V=1,T=1000,V=2,(100%H2O),DEL=Ar;");
            check(ion_volumes.ionized && ion_volumes.tv && ion_volumes.axis=="V" &&
                  ion_volumes.values==std::vector<double>({1,2}) && ion_volumes.elements==whole.elements &&
                  ion_volumes.exclusions.at(0).source_name=="Ar","continued V changed the ionized water input");
            check(parse_dos("<Ion>V=1,T=1000,(40%He),(60%He),FIX=He-.1;").components.size()==2,
                  "ionized FIX must retain both He portions");
            for(const std::string state:{"<Ion>V=1,U=0,","<Noion>V=1,T=1000,","<Ion>P=.1,T=1000,"})
                check(parse_dos(state+"[He]=1,(100%H2O),DEL=Ar;").elements==
                      parse_dos(state+"[He]=1,(100%H2O);").elements,
                      "DEL changed the mixed water and helium inventory");
            check(parse_dos("<Noion<NoSol>V=1,T=1000,(40%He),(60%He),FIX=He-.1;").components.size()==2,
                  "NoSol FIX must retain both He portions");
            rejected("<Noion>P=.1,T=1000,PA=.05,[He]=1,(100%H2O),DEL=Ar;","mixed feed with nozzle");

            const auto argon_repeat=parse_dos("<Noion>P=.1,I=1000,(100%Ar),(0%Ar1);");
            check(argon_repeat.elements==parse_dos("<Noion>P=.1,I=1000,(100%Ar);").elements &&
                  argon_repeat.components.size()==2 && argon_repeat.components[1].formula=="Ar1" &&
                  argon_repeat.components[1].normalized_percent==0,"explicit unit index in a trailing zero portion");
            const auto case_repeat=parse_dos("<Noion>V=1,T=1000,(0%hE),(20%He),(80%Ar);");
            check(case_repeat.elements==parse_dos("<Noion>V=1,T=1000,(20%He),(80%Ar);").elements &&
                  case_repeat.components.size()==3 && case_repeat.components[0].formula=="hE",
                  "case-insensitive repeated portion lost its spelling");
            for(const auto& [zero_formula,positive_formula]:std::vector<std::pair<std::string,std::string>>{
                    {"He1","HE2"},{"He1Ar","Ar1He"},{"C1O1Co","CoC1O"},{"AgNi","NiCuAg"},
                    {"C1O","Co"},{"HeAr","He"}}) {
                const std::string prefix="<Noion>V=1,T=1000,";
                const auto ref=parse_dos(prefix+"(100%"+positive_formula+");");
                const auto with_zero=parse_dos(prefix+"(0%"+zero_formula+"),(100%"+positive_formula+");");
                check(with_zero.elements==ref.elements && with_zero.components.size()==2 &&
                      with_zero.components.front().formula==zero_formula &&
                      with_zero.components.front().normalized_percent==0,"zero portion changed elemental inventory");
            }
            for(const std::string mode:{"<Ion>",""})
            for(const std::string state:{"P=.1,T=3000","V=1,T=3000","P=.1,I=3000","V=1,U=1500",
                                         "P=.1,S=12.4","V=1,S=11.15"}) {
                const auto prefix=mode+state+",";
                const auto reference=parse_dos(prefix+"(20%He),(80%Ar);");
                const auto split=parse_dos(prefix+"(10%He),(10%He),(80%Ar);");
                const auto zero_repeat=parse_dos(prefix+"(0%He),(20%He),(80%Ar);");
                const auto combined=parse_dos(prefix+"(0%HeAr),(20%He),(80%Ar);");
                check(combined.elements==reference.elements && combined.components[0].formula=="HeAr",
                      "elements of a zero portion may be supplied by separate portions");
                check(parse_dos(prefix+"(0%He2),(20%He),(80%Ar);").elements==reference.elements,
                      "index of a zero portion changed the elemental inventory");
                check(split.ionized && split.components.size()==3 && split.elements==reference.elements &&
                      zero_repeat.ionized && zero_repeat.components.size()==3 && zero_repeat.elements==reference.elements,
                      "ionized repeated portions changed the inventory");
                const auto spelled=parse_dos(prefix+"(0%He1),(20%HE),(80%Ar);");
                check(spelled.elements==reference.elements && spelled.components.size()==3 &&
                      spelled.components[0].formula=="He1" && spelled.components[1].formula=="HE",
                      "ionized repeated portion changed the inventory or original spelling");
                const auto mixed=parse_dos(prefix+"[He]=2,(20%He),(80%Ar);");
                check(mixed.ionized && mixed.mixed_input_mass_kg.has_value(),"ionized mixed input lost its basis");
                near(*mixed.mixed_input_mass_kg,1.008005204,1e-12,"ionized mixed input mass");
                const auto he=*element_index("He");
                near(mixed.elements[he],(reference.elements[he]+2)/1.008005204,1e-10,"mixed He inventory");
                check(parse_dos(prefix+"(0%He),(N0%He),N0=100;").composition_points.at(0).elements==
                      parse_dos(prefix+"(100%He);").elements,"zero portion changed a singleton N row");
            }
        }

        // All catalog provenance fields must survive the typed bridge and agree
        // with the public JSON, including every individual temperature range.
        const auto catalog = execute_command({"--catalog"}, data);
        check(catalog.exit_code == 0 && catalog.snapshot.has_value(), "catalog snapshot unavailable");
        const auto& entries = std::get<SpeciesCatalogResult>(catalog.snapshot->result).entries;
        const auto catalog_json = parse(catalog.text).object.at("species").array;
        check(entries.size() == catalog_json.size() && !entries.empty(), "catalog entry count");
        for (size_t i = 0; i < entries.size(); ++i) {
            const auto& e = entries[i]; const auto& j = catalog_json[i].object;
            check(j.at("id").text == e.id && j.at("source").text == e.source &&
                  e.source_url && j.at("source_url").text == *e.source_url &&
                  e.revision && j.at("revision").text == *e.revision &&
                  j.at("license").text == e.license && j.at("reference_state").text == e.reference_state &&
                  j.at("units").object.at("enthalpy").text == e.units.enthalpy &&
                  j.at("p0_Pa").number == e.p0_Pa, "catalog provenance mismatch");
            const auto& ranges = j.at("intervals_K").array;
            check(ranges.size() == e.intervals_K.size(), "catalog range count");
            for (size_t k = 0; k < ranges.size(); ++k)
                check(ranges[k].array[0].number == e.intervals_K[k][0] && ranges[k].array[1].number == e.intervals_K[k][1], "catalog range mismatch");
        }
        const auto failed_hp = execute_command({"--series-axis","hp-pressure","--series-start","101325","--series-end","110000",
            "--series-count","2","--enthalpy-j","1e15","--t-min","2500","--t-max","3500",
            "--species","H2=2","--species","O2=1","--candidates","H2,O2,H2O,C(gr)"}, data);
        check(failed_hp.snapshot.has_value() && failed_hp.snapshot->status == "failed", "failed HP series missing snapshot");
        const auto hp_warnings = parse(failed_hp.text).object.at("request").object.at("warnings").array;
        check(!hp_warnings.empty() && hp_warnings.size() == failed_hp.snapshot->warnings.size(), "failed HP warnings lost");
        for (size_t i = 0; i < hp_warnings.size(); ++i)
            check(hp_warnings[i].text == failed_hp.snapshot->warnings[i], "HP warning mismatch");

        // Synthetic user records: compare the report with the actual captured
        // provenance rather than a duplicated hash or inferred source.
        TestSandbox sandbox;
        const auto path=sandbox.path()/"ethermo_c3_import_fixture.txt";
        sandbox.reserve_file(path);
        { std::ofstream f(path,std::ios::binary); f<<"ETHERMO_NASA9 1\n";
          for(const auto& id:{"TEST_H2","UNUSED_H2"}) f<<"species="<<id<<"\nphase=gas\nneutral=true\ncharge=0\natoms=C:0,H:2,O:0,N:0\np0_pa=100000\nsource=synthetic fixture only\nlicense=unknown\nreference_state=unknown\ninterval=200,1000,0,0,3.5,0,0,0,0,0,0\nend\n"; }
        const auto imported=import_catalog(path);
        const auto target=solve(Request{500,100000,{0,2,0,0},{"TEST_H2"}},imported.species()).properties.enthalpy_J;
        auto verify_import=[&](std::vector<std::string> args) {
            args.insert(args.begin(),{"--thermo-file",path.string()});
            const auto v=execute_command(args,data); const auto txt=command_report(v);
            check(v.text.find(imported.sha256())!=std::string::npos && txt.find(imported.sha256())!=std::string::npos,"import SHA lost");
            const auto imported_json=parse(v.text).object.at("thermo_import").object;
            check(imported_json.at("sha256").text==imported.sha256() && imported_json.at("records").array.size()==imported.imports().size(),"import JSON snapshot mismatch");
            size_t record_index=0; for(const auto& entry:imported.imports()) {
                const auto& j=imported_json.at("records").array[record_index++].object;
                check(j.at("id").text==entry.id && j.at("source").text==entry.source && j.at("license").text==entry.license && j.at("reference_state").text==entry.reference_state && j.at("intervals_K").array.size()==entry.intervals_K.size(),"import JSON metadata mismatch");
                check(txt.find(entry.id)!=std::string::npos && txt.find(entry.source)!=std::string::npos && txt.find(entry.license)!=std::string::npos && txt.find(entry.reference_state)!=std::string::npos,"import metadata lost");
                size_t interval_index=0; for(const auto& interval:entry.intervals_K) {const auto& range=j.at("intervals_K").array[interval_index++].array;check(range[0].number==interval[0]&&range[1].number==interval[1],"import JSON interval mismatch");check(txt.find("["+std::to_string(int(interval[0]))+", "+std::to_string(int(interval[1]))+"]")!=std::string::npos,"import interval lost");}
            }
            check(txt.find("TEST_H2; выбран кандидат: да")!=std::string::npos && txt.find("UNUSED_H2; выбран кандидат: нет")!=std::string::npos,"selected import labels");
        };
        verify_import({"--temperature","500","--pressure-pa","100000","--species","TEST_H2=1","--candidates","TEST_H2"});
        verify_import({"--pressure-pa","100000","--enthalpy-j",std::to_string(target),"--t-min","300","--t-max","700","--species","TEST_H2=1","--candidates","TEST_H2"});
        std::filesystem::remove(path);
        auto mass_cmd=execute_command({"--temperature","2500","--pressure-pa","100000","--mass","H2=0.00403176","--mass","O2=0.032","--candidates","H2,O2,H,O,OH,H2O"},data);
        const auto mass_txt=command_report(mass_cmd); const auto& mass_snapshot=std::get<SingleSnapshot>(mass_cmd.snapshot->result);
        for(const auto& c:mass_snapshot.request.mass.components) check(mass_txt.find(c.component)!=std::string::npos&&mass_txt.find(c.phase)!=std::string::npos&&mass_txt.find(c.source)!=std::string::npos&&mass_txt.find("пользовательская энтальпия: нет")!=std::string::npos,"mass provenance lost");
        auto hp_series=execute_command({"--series-axis","hp-pressure","--series-start","101325","--series-end","110000","--series-count","2","--enthalpy-j","0","--t-min","2500","--t-max","3500","--species","H2=2","--species","O2=1","--candidates","H2,O2,H,O,OH,H2O"},data);
        const auto hp_series_text=command_report(hp_series); const auto& hp_points=std::get<AnalysisSnapshot>(hp_series.snapshot->result).result.points;
        check(hp_series_text.find("Целевая энтальпия, Дж")!=std::string::npos&&hp_series_text.find("Невязка энтальпии, Дж")!=std::string::npos,"HP series diagnostics missing");
        for(const auto& p:hp_points) if(p.hp_result) for(const auto& w:p.hp_result->warnings) check(hp_series_text.find(w)!=std::string::npos,"HP series warning missing");
        auto simulated_partial=hp_series; auto& partial_points=std::get<AnalysisSnapshot>(simulated_partial.snapshot->result).result.points;
        partial_points[1].hp_result.reset();partial_points[1].tp_result.reset();partial_points[1].error="synthetic point failure";
        const auto partial_text=command_report(simulated_partial);const auto failed_offset=partial_text.find("Точка 2");
        check(failed_offset!=std::string::npos&&partial_text.substr(failed_offset).find("synthetic point failure")!=std::string::npos&&partial_text.substr(failed_offset).find("Невязка энтальпии")==std::string::npos,"partial point fabricated HP values");
        const auto failed_report=command_report(failed_hp);check(failed_report.find("Статус: error")!=std::string::npos&&failed_report.find("Невязка энтальпии, Дж")==std::string::npos,"failed point fabricated HP values");

        // A series report must retain the typed and JSON input provenance rather
        // than reconstructing the original input from the element balance.
        const auto mixed = execute_command({"--series-axis","tp-temperature","--series-start","2000","--series-end","2500",
            "--series-count","2","--pressure-pa","100000","--mass","H2=0.00403176","--mass","O2=0.032",
            "--species","H2=1","--element","O=1","--candidates","H2,O2,H2O"},data);
        check(mixed.exit_code == 0 && mixed.snapshot, "mixed series execution");
        const auto& mixed_typed=std::get<AnalysisSnapshot>(mixed.snapshot->result);
        const auto mixed_json=parse(mixed.text);
        const auto& input_entries=mixed_json.object.at("request").object.at("input_entries").array;
        const auto mixed_report=command_report(mixed);
        check(mixed_typed.request.mass.components.size()==2 && input_entries.size()==4, "mixed input sizes");
        const auto& json_components=mixed_json.object.at("request").object.at("mass_input").object.at("components").array;
        for(size_t i=0;i<json_components.size();++i) {
            const auto& c=mixed_typed.request.mass.components[i]; const auto& j=json_components[i].object;
            check(j.at("component").text==c.component && j.at("phase").text==c.phase && j.at("composition_source").text==c.source,
                  "typed/JSON mass metadata mismatch");
            near(j.at("mass_kg").number,c.mass_kg,1e-14,"typed/JSON component mass");
            const auto pos=mixed_report.find("Исходный материал: "+c.component+";");
            check(pos!=std::string::npos,"series material missing");
            const auto end=mixed_report.find('\n',pos); const auto line=mixed_report.substr(pos,end-pos);
            check(line.find(c.phase)!=std::string::npos && line.find(c.source)!=std::string::npos &&
                  line.find("пользовательская энтальпия: нет")!=std::string::npos,"series material metadata missing");
            near(report_number(line,"масса, кг = "),c.mass_kg,1e-12,"report component mass");
        }
        size_t last=0;
        for(const auto& item:input_entries) {
            const auto& e=item.object; const auto prefix="Исходный ввод: "+e.at("kind").text+"; "+e.at("name").text+" = ";
            const auto pos=mixed_report.find(prefix,last); check(pos!=std::string::npos,"series input missing or out of order");
            const auto end=mixed_report.find('\n',pos);const auto line=mixed_report.substr(pos,end-pos);
            near(report_number(line,prefix),e.at("amount").number,1e-12,"input amount");
            check(line.find(e.at("unit").text=="kg"?"кг":"моль")!=std::string::npos,"input unit missing");
            check(line.find("не проверено")!=std::string::npos,"input provenance missing"); last=end;
        }
        check(mixed_report.find("Выбранные вещества и фазы: H2 O2 H2O")!=std::string::npos,"series candidates missing");
        check(mixed_report.find("Исходный ввод неполон")==std::string::npos,"complete input incorrectly marked incomplete");
        check(mixed_json.object.at("axis_unit").text=="K", "JSON T unit");
        near(report_number(mixed_report,"Точка 1  T, K = "),mixed_typed.result.points[0].axis_value,1e-12,"series T point");
        // An argument value resembling a flag must never be treated as an option;
        // standalone options must not shift subsequent input entries.
        auto flagged=mixed;
        flagged.snapshot->input_args={"--use-user-enthalpies","--species","H2=1","--assume-additive-acid","--element","O=1"};
        const auto flagged_report=command_report(flagged);
        check(flagged_report.find("Исходный ввод: species; H2 = 1 моль")!=std::string::npos &&
              flagged_report.find("Исходный ввод: element; O = 1 моль")!=std::string::npos,"standalone flag shifted inputs");
        auto hidden_metadata=mixed;
        auto& hidden_components=std::get<AnalysisSnapshot>(hidden_metadata.snapshot->result).request.mass.components;
        hidden_components[0].phase.clear();hidden_components[0].source.clear();
        const auto hidden_report=command_report(hidden_metadata);
        const auto hidden_pos=hidden_report.find("Исходный материал: H2;");
        check(hidden_pos!=std::string::npos && hidden_report.substr(hidden_pos,hidden_report.find('\n',hidden_pos)-hidden_pos).find("фаза: неизвестно; источник: неизвестно")!=std::string::npos,
              "missing component metadata not marked unknown");
        auto missing_args=mixed;missing_args.snapshot->input_args.clear();
        check(command_report(missing_args).find("Исходный ввод недоступен")!=std::string::npos,"unavailable input not marked");
        auto incomplete_args=mixed;incomplete_args.snapshot->input_args={"--species"};
        check(command_report(incomplete_args).find("Исходный ввод неполон")!=std::string::npos,"incomplete input not marked");
        incomplete_args.snapshot->input_args={"--candidates","--species","--element","O=1"};
        const auto incomplete_report=command_report(incomplete_args);
        check(incomplete_report.find("Исходный ввод неполон")!=std::string::npos &&
              incomplete_report.find("Исходный ввод: element; O = 1 моль")!=std::string::npos &&
              incomplete_report.find("Исходный ввод: species;")==std::string::npos,
              "option value was reinterpreted as a flag or truncated input was not marked");
        // Exercise the real HP parser, including both standalone switches and
        // the user's acid mixture, rather than only modifying a saved snapshot.
        const auto hp_mass=execute_command({"--series-axis","hp-pressure","--series-start","100000","--series-end","120000",
            "--series-count","2","--mass","HNO3_70_N2O4_30=1","--mass","H2=0.1","--use-user-enthalpies",
            "--assume-additive-acid","--t-min","1000","--t-max","3500",
            "--candidates","H2,O2,N2,NO,NO2,H2O,H,O,OH,N,NH3"},data);
        check(hp_mass.exit_code==0 && hp_mass.snapshot && hp_mass.snapshot->status=="complete","HP mixture series execution");
        const auto& hp_mass_typed=std::get<AnalysisSnapshot>(hp_mass.snapshot->result);
        const auto hp_mass_json=parse(hp_mass.text); const auto hp_mass_report=command_report(hp_mass);
        const auto& hp_request=hp_mass_json.object.at("request").object;
        const auto& hp_components=hp_request.at("mass_input").object.at("components").array;
        check(hp_request.at("enthalpy_provenance").text==hp_mass_typed.request.hp_request.enthalpy_provenance &&
              hp_mass_typed.request.mass.components.size()==2 && hp_components.size()==2,"HP mass provenance");
        for(size_t i=0;i<hp_components.size();++i) {
            const auto& c=hp_mass_typed.request.mass.components[i];const auto& j=hp_components[i].object;
            check(c.user_enthalpy_used && j.at("component").text==c.component && j.at("phase").text==c.phase &&
                  j.at("composition_source").text==c.source,"HP typed/JSON component metadata");
            near(j.at("mass_kg").number,c.mass_kg,1e-14,"HP typed/JSON component mass");
            const auto pos=hp_mass_report.find("Исходный материал: "+c.component+";");
            check(pos!=std::string::npos,"HP material missing");const auto end=hp_mass_report.find('\n',pos);
            const auto line=hp_mass_report.substr(pos,end-pos);
            near(report_number(line,"масса, кг = "),c.mass_kg,1e-12,"HP report component mass");
            check(line.find(c.phase)!=std::string::npos && line.find(c.source)!=std::string::npos &&
                  line.find(c.mixture?"смесь: да":"смесь: нет")!=std::string::npos &&
                  line.find("пользовательская энтальпия: да")!=std::string::npos,"HP report metadata");
            check((j.at("mixture_mass_fractions").array.empty())!=c.mixture,"HP JSON mixture state");
        }
        for(const auto& warning:hp_mass.snapshot->warnings)
            check(hp_mass_report.find(warning)!=std::string::npos,"HP mass warning lost");
        check(hp_mass_report.find("Исходный ввод неполон")==std::string::npos &&
              hp_mass_report.find("Исходный ввод: mass; HNO3_70_N2O4_30 = 1 кг")!=std::string::npos &&
              hp_mass_report.find("Исходный ввод: mass; H2 = 0.1 кг")!=std::string::npos,"HP real inputs lost");
        auto pressure_series=execute_command({"--series-axis","tp-pressure","--series-start","100000","--series-end","200000",
            "--series-count","2","--temperature","2500","--species","H2=2","--species","O2=1","--candidates","H2,O2,H2O"},data);
        check(pressure_series.snapshot.has_value(),"pressure snapshot");
        check(parse(pressure_series.text).object.at("axis_unit").text=="Pa","JSON P unit");
        near(report_number(command_report(pressure_series),"Точка 1  P, Па = "),
            std::get<AnalysisSnapshot>(pressure_series.snapshot->result).result.points[0].axis_value,1e-8,"series TP pressure");
        near(report_number(hp_series_text,"Точка 1  P, Па = "),hp_points[0].axis_value,1e-8,"series HP pressure");
        auto map_test=execute_command({"--binary-map","--map-a","0,0,2,0","--map-b","1,4,0,0","--map-x-start","0.1",
            "--map-x-end","0.9","--map-count","2","--phase-threshold-mol","0","--temperature","1800","--pressure-pa","100000",
            "--candidates","CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)"},data);
        check(map_test.snapshot.has_value(),"map snapshot");
        near(report_number(command_report(map_test),"Точка 1  x (безразмерная доля) = "),
            std::get<AnalysisSnapshot>(map_test.snapshot->result).result.points[0].axis_value,1e-12,"dimensionless map axis");

        // Repeated element coefficients must never lose a nonzero addend.
        for (const auto& formula : {"C1e300C1", "C1C1e300", "C1e308C1e308"}) {
            try { (void)formula_atoms(formula); throw std::runtime_error(std::string("accepted repeated formula ") + formula); }
            catch (const std::exception& e) { check(std::string(e.what()).find("accepted repeated") == std::string::npos, e.what()); }
            rejected(std::string("<Noion>P=.1,T=300,(100%") + formula + ");", "repeated formula input");
            try { (void)fuel_request(formula, 1, 0, "O2", 1, 0, .1, 1000, 4000, {"CO2"}); throw std::runtime_error("fuel accepted unrepresentable formula"); }
            catch (const std::exception& e) { check(std::string(e.what()) != "fuel accepted unrepresentable formula", e.what()); }
        }
        check(formula_atoms("C1C1")[0] == 2, "representable repeated carbon");
        check(formula_atoms("CH3CH3")[0] == 2 && formula_atoms("CH3CH3")[1] == 6, "representable repeated ethane");
        check(formula_atoms("C1e-300")[0] == 1e-300, "single small representable coefficient");

        check_special_job_notes();
        const std::string first_job = "<Noion>P=.1,T=1000,[He]=1;";
        const auto first_only = parse_dos(first_job);
        const auto with_tail = parse_dos(first_job + "\r\nP=.2,T=3000,[He]=1;");
        check(with_tail.source == first_job && with_tail.warnings.size() == first_only.warnings.size()+1,
              "extra ordinary DOS job must be omitted from the executed source and reported");
        check(parse_dos(first_job+"\r\n ").source == first_job+"\r\n " &&
              parse_dos(first_job+"\r\n ").warnings == first_only.warnings, "only padding after DOS job");

        for (const auto& bad : std::vector<std::string>{
            "<Noion>P=.1,T=3000,[H]=2,[O]=1", "<Noion>P=.1,I=1000,[He]=1 garbage;",
            "<Noion<Step>P=.1,T=1000,0,1200,[H]=2,[O]=1;",
            "<Noion<Step>P=.1,T=1000,1,3000,[H]=2,[O]=1;",
            "<Noion>P=.1,T=3000,(1e-300%H2),(1e300%O2);",
            "<Noion>P=.1,T=3000,[H]=1e-300,[O]=1e300;",
            "<Noion>P=.1,T=nan,[H]=2,[O]=1;"}) rejected(bad, "invalid DOS input");

        check(parse_dos("P=.1,T=4000,[H]=2,[O]=1;").ionized,"DOS default ionization");
        check(parse_dos("<Ion>P=.1,T=4000,[H]=2,[O]=1;").ionized,"explicit DOS ionization");
        check(!parse_dos("<Noion>P=.1,T=4000,[H]=2,[O]=1;").ionized,"explicit neutral DOS mode");
        check(!parse_dos("<Ion<Noion>P=.1,T=4000,[O]=2;").ionized && parse_dos("<Noion<Ion>P=.1,T=4000,[O]=2;").ionized,"last ion switch wins");
        check(!parse_dos("<Noion<Ion<Noion>P=.1,T=4000,[O]=2;").ionized,"repeated ion switches");
        const auto switched_ion=execute_dos(parse_dos("<Noion<Ion>P=.1,T=4000,[O]=2;"),DosOptions{},data);
        const auto switched_neutral=execute_dos(parse_dos("<Ion<Noion>P=.1,T=4000,[O]=2;"),DosOptions{},data);
        check(switched_ion.status=="complete" && switched_neutral.status=="complete" &&
              std::get<SingleSnapshot>(switched_ion.points[0].output->snapshot->result).tp_result->ionized &&
              !std::get<SingleSnapshot>(switched_neutral.points[0].output->snapshot->result).tp_result->ionized,"last ion switch controls actual model");
        DosOptions manual_ions;manual_ions.candidates={"O2","O2+","e-"};
        const auto manual_ion_result=execute_dos(parse_dos("<Ion>P=.1,T=4000,[O]=2;"),manual_ions,data);
        check(manual_ion_result.status=="complete" && manual_ion_result.points[0].output,"explicit molecular ion set rejected");
        const auto& manual_tp=*std::get<SingleSnapshot>(manual_ion_result.points[0].output->snapshot->result).tp_result;
        check(manual_tp.ionized && std::abs(manual_tp.charge_residual_mol)<1e-8,"explicit molecular ion charge");
        const auto ion_fraction=execute_dos(parse_dos("<Ion<PrFull<PrR>P=.1,T=4000,[O]=2;"),manual_ions,data);
        const auto ion_fraction_text=dos_report(ion_fraction);
        double ion_gas_total=0; for(const auto& amount:manual_tp.amounts)if(!amount.condensed)ion_gas_total+=amount.moles;
        for(const auto& amount:manual_tp.amounts)
            near(report_number(ion_fraction_text,amount.name+" [газ, объёмная доля] = "),amount.moles/ion_gas_total,1e-10,"PrR ion gas fraction including electrons");
        std::ostringstream manual_job;manual_job.imbue(std::locale::classic());manual_job<<std::setprecision(17)<<"P=.1,I="<<manual_tp.properties.enthalpy_J/1000<<",[O]=2;";
        manual_ions.t_min=3500;manual_ions.t_max=4500;
        const auto manual_hp=execute_dos(parse_dos(manual_job.str()),manual_ions,data);
        check(manual_hp.status=="complete" && manual_hp.points[0].output,"explicit molecular ion HP rejected");
        manual_ions.candidates={"O2","O2+"};
        const auto no_electron=execute_dos(parse_dos("<Ion>P=.1,T=4000,[O]=2;"),manual_ions,data);
        check(no_electron.status=="failed" && no_electron.points[0].error.find("e-")!=std::string::npos,"explicit ion set without electron accepted");
        // An explicitly excluded atomic ion is not a missing database record:
        // O2+ can still provide positive charge, and the solver verifies rank.
        const auto auto_ion_del_job=parse_dos("<Ion>P=.01,T=4000,[O]=2,DEL=+1*O;");
        const auto auto_ion_del=execute_dos(auto_ion_del_job,DosOptions{},data);
        check(auto_ion_del.status=="complete" && auto_ion_del.points[0].output,"automatic TP DEL atomic ion rejected");
        const auto& auto_ion_names=auto_ion_del.points[0].candidates;
        check(std::find(auto_ion_names.begin(),auto_ion_names.end(),"O+")==auto_ion_names.end() &&
              std::find(auto_ion_names.begin(),auto_ion_names.end(),"O2+")!=auto_ion_names.end() &&
              std::find(auto_ion_names.begin(),auto_ion_names.end(),"e-")!=auto_ion_names.end(),"automatic DEL charge carriers");
        const auto& auto_del_tp=*std::get<SingleSnapshot>(auto_ion_del.points[0].output->snapshot->result).tp_result;
        check(auto_del_tp.ionized && std::abs(auto_del_tp.charge_residual_mol)<1e-8,"automatic TP DEL charge balance");
        auto auto_ion_del_hp_job=parse_dos("<Ion>P=.01,I=0,[O]=2,DEL=+1*O;");
        auto_ion_del_hp_job.enthalpy_kJ_kg=auto_del_tp.properties.enthalpy_J/1000;
        DosOptions auto_ion_hp_options;auto_ion_hp_options.t_min=3500;auto_ion_hp_options.t_max=4500;
        const auto auto_ion_del_hp=execute_dos(auto_ion_del_hp_job,auto_ion_hp_options,data);
        check(auto_ion_del_hp.status=="complete" && auto_ion_del_hp.points[0].output,"automatic HP DEL atomic ion rejected");
        const auto& auto_del_hp=*std::get<SingleSnapshot>(auto_ion_del_hp.points[0].output->snapshot->result).hp_result;
        near(auto_del_hp.tp_result.temperature_K,4000,0.01,"automatic HP DEL temperature");
        check(auto_del_hp.tp_result.ionized && std::abs(auto_del_hp.tp_result.charge_residual_mol)<1e-8,"automatic HP DEL charge balance");
        const std::vector<Species> no_alternative{find_species(data,"O"),find_species(data,"O2"),find_species(data,"O+"),find_species(data,"O-"),find_species(data,"e-")};
        const auto no_positive_tp=execute_dos(auto_ion_del_job,DosOptions{},no_alternative);
        check(no_positive_tp.status=="failed" && !no_positive_tp.points[0].error.empty(),"automatic TP DEL accepted no positive carrier");
        const auto no_positive_hp=execute_dos(auto_ion_del_hp_job,auto_ion_hp_options,no_alternative);
        check(no_positive_hp.status=="failed" && !no_positive_hp.points[0].error.empty(),"automatic HP DEL accepted no positive carrier");
        auto missing_atomic=no_alternative;missing_atomic.erase(std::remove_if(missing_atomic.begin(),missing_atomic.end(),[](const Species& s){return s.name=="O+";}),missing_atomic.end());
        const auto missing_without_del=execute_dos(parse_dos("<Ion>P=.01,T=4000,[O]=2;"),DosOptions{},missing_atomic);
        check(missing_without_del.status=="failed" && missing_without_del.points[0].error.find("O+")!=std::string::npos,"missing atom ion without DEL not diagnosed");
        for(const auto& name:automatic_candidates(water.elements,4000,4000,false,data))
            check(find_species(data,name).charge==0,"neutral automatic selection included ion");
        const auto zirconium=parse_dos("<Ion>P=.1,T=4000,[Zr]=1;");
        const auto zr_candidates=automatic_ion_candidates(zirconium.elements,4000,4000,data);
        check(std::find(zr_candidates.begin(),zr_candidates.end(),"Zr+")!=zr_candidates.end(),"automatic zirconium ion missing");
        validate_ion_candidates(zirconium.elements,4000,zr_candidates,data,true);
        const auto unsupported_ions=execute_dos(parse_dos("P=.1,T=4000,[Si]=1;"),DosOptions{},data);
        check(unsupported_ions.status=="failed" && !unsupported_ions.points[0].output && !unsupported_ions.points[0].error.empty(),"unsupported element silently used neutral model");
        const auto ionic_tp=execute_dos(parse_dos("P=.1,T=4000,[H]=2,[O]=1;"),DosOptions{},data);
        check(ionic_tp.status=="complete" && ionic_tp.points[0].output,"ionized TP setup");
        const auto& ionic_tp_result=*std::get<SingleSnapshot>(ionic_tp.points[0].output->snapshot->result).tp_result;
        std::ostringstream ionic_job;ionic_job.imbue(std::locale::classic());ionic_job<<std::setprecision(17)<<"P=.1,I="<<ionic_tp_result.properties.enthalpy_J/1000<<",[H]=2,[O]=1;";
        DosOptions ionic_options;ionic_options.t_min=3500;ionic_options.t_max=4500;
        const auto ionic_hp=execute_dos(parse_dos(ionic_job.str()),ionic_options,data);
        check(ionic_hp.status=="complete" && ionic_hp.points[0].output,"ionized HP failed");
        const auto& ionic_hp_result=*std::get<SingleSnapshot>(ionic_hp.points[0].output->snapshot->result).hp_result;
        near(ionic_hp_result.tp_result.temperature_K,4000,0.01,"ionized HP temperature");
        check(ionic_hp_result.tp_result.ionized && std::abs(ionic_hp_result.tp_result.charge_residual_mol)<1e-8,"ionized HP charge balance");
        auto partial_ions=data; auto partial_ion=find_species(data,"H2+");partial_ion.name="partial_H2+";
        partial_ion.intervals={Interval{3900,4100,partial_ion.intervals[0].coefficients}};partial_ions.push_back(partial_ion);
        try { (void)automatic_ion_candidates(water.elements,3500,4500,partial_ions);throw std::runtime_error("partial ion accepted"); }
        catch(const std::runtime_error& e) {check(std::string(e.what()).find("partial_H2+")!=std::string::npos,"partial ion coverage diagnostic");}
        auto partial_h2=find_species(data,"H2");partial_h2.intervals={Interval{3900,4100,partial_h2.intervals[0].coefficients}};
        const std::vector<Species> ion_del_data{find_species(data,"H"),partial_h2,find_species(data,"H+"),find_species(data,"H-"),find_species(data,"e-")};
        auto ion_del_job=parse_dos("P=.1,I=0,[H]=2,DEL=H2;");
        const auto ion_del_tp=solve(Request{4000,100000,ion_del_job.elements,{"H","H+","H-","e-"},true},ion_del_data);
        ion_del_job.enthalpy_kJ_kg=ion_del_tp.properties.enthalpy_J/1000;
        const auto ion_del=execute_dos(ion_del_job,ionic_options,ion_del_data);
        check(ion_del.status=="complete" && ion_del.excluded_species==std::vector<std::string>{"H2"},"ionized HP DEL before coverage");

        {
            bool entered=false;
            testing::ScopedEmpiricalInverseHook hook([&](size_t,double&,bool&,std::vector<std::string>&){
                entered=true;throw CalculationCancelled(CalculationCancelled::Reason::cancelled);
            });
            DosOptions opts;opts.t_min=1100;opts.t_max=1300;
            opts.candidates={"K","Na","K2","Na2","KNa","K(L)","Na(L)"};
            const auto outcome=execute_dos(parse_dos("<Noion>V=.01,U=914.461906345,(100%K68.1Na31.9),MX1=k*Na(1.414$0.001125$0$0),k*K(.262$.000878$0$0);"),opts,data);
            check(entered && outcome.status=="failed" && outcome.points.size()==1,"empirical inverse cancellation not reached");
            const auto& point=outcome.points[0];
            check(point.error=="Calculation cancelled" && !point.empirical_mx_result && point.empirical_mx_inverse_trace,
                  "empirical inverse cancellation leaked result or trace");
            check(point.empirical_mx_inverse_trace->probes[0].status==EmpiricalMXInverseProbeStatus::cancelled,
                  "empirical inverse cancellation probe lost");
            check(dos_json(outcome).find("\"status\":\"cancelled\"")!=std::string::npos,"empirical inverse cancellation JSON missing");
        }
        {
            auto token=std::make_shared<CancellationState>();
            token->cancel(); bool stopped=false;
            try { (void)execute_dos(parse_dos("<Noion>P=.1,T=2000,(100%N2);"),DosOptions{},data,{solve,solve_hp},token); }
            catch(const CalculationCancelled& e) { stopped=e.reason()==CalculationCancelled::Reason::cancelled; }
            check(stopped,"pre-cancelled DOS started");
            stopped=false;
            try { (void)execute_dos(parse_dos("<Noion<NoSol>P=.1,T=2000,(100%N2);"),DosOptions{},data,{solve,solve_hp},token); }
            catch(const CalculationCancelled&) { stopped=true; }
            check(stopped,"pre-cancelled NoSol started");
            token=std::make_shared<CancellationState>();
            int calls=0;
            CommandSolvers custom{[&](const Request& request,const std::vector<Species>& species) {
                ++calls; auto out=solve(request,species); token->cancel(); return out;
            },solve_hp};
            DosOptions options;options.candidates={"N2"};
            auto partial=execute_dos(parse_dos("<Noion>P=.1,.2,T=2000,(100%N2);"),options,data,custom,token);
            check(calls==1 && partial.points.size()==2 && partial.status=="failed", "cancelled DOS started a later point");
            check(partial.points[0].error=="Calculation cancelled" && partial.points[1].error=="Calculation cancelled", "cancellation was not reported per point");
        }
        {
            // A structural pressure-probe failure must never trigger a new
            // segment search with a different set of phases.
            auto n2=find_species(data,"N2"),n=find_species(data,"N"),np=find_species(data,"N+"),electron=find_species(data,"e-");
            for(auto* sp:{&n2,&n,&np,&electron}){sp->intervals.resize(1);sp->intervals[0].minimum_K=300;sp->intervals[0].maximum_K=2000;}
            auto solid=n2;solid.name="N2(cr)";solid.condensed=true;solid.intervals[0].minimum_K=500.5;solid.intervals[0].maximum_K=501.5;
            std::vector<Species> only_n2{n2,n,np,electron};
            for(bool ionized:{false,true}) {
                bool fallback=false;
                testing::ScopedShockSegmentOverride segment([&]{fallback=true;return ShockSegmentSearch{};});
                testing::set_shock_pressure_hook([](ShockPressureStage,double){throw std::runtime_error("forced direct fatal");});
                DosOptions options;options.shock_temperature_auto=true;options.t_min=500;options.t_max=501;
                const auto outcome=execute_dos(parse_dos(ionized?"<Ion<Shock>P=.1,I=1,V=.1,WS=8000,(100%N2);":"<Noion<Shock>P=.1,I=1,V=.1,WS=8000,(100%N2);"),options,only_n2);
                testing::set_shock_pressure_hook({});
                check(!fallback && outcome.status=="failed" && !outcome.points[0].shock_segment_search,"fatal gas-only WS triggered fallback");
                check(outcome.points[0].shock_pressure_trace && outcome.points[0].shock_pressure_trace->status==ShockPressureStatus::fatal && outcome.points[0].error.find("forced direct fatal")!=std::string::npos,"fatal WS trace or reason lost");
                // With a compatible condensate, plan the segments before attempting a gas-only solve.
                auto with_condensate=only_n2;
                with_condensate.push_back(solid);
                const auto mixed=execute_dos(parse_dos(ionized?"<Ion<Shock>P=.1,I=1,V=.1,WS=8000,(100%N2);":"<Noion<Shock>P=.1,I=1,V=.1,WS=8000,(100%N2);"),options,with_condensate);
                check(fallback && mixed.points[0].shock_segment_search && !mixed.points[0].shock_pressure_trace,
                      "compatible condensate bypassed WS segment selection");
            }
        }
        {
            // An internally interrupted search retains earlier confirmed roots
            // and its cancellation trace.
            bool invoked=false;
            auto token=std::make_shared<CancellationState>();
            testing::ScopedShockSegmentOverride hook([&] {
                invoked=true;
                ShockSegmentSearch diagnostic;
                diagnostic.plan.emplace();diagnostic.plan->minimum_K=500;diagnostic.plan->maximum_K=600;diagnostic.plan->segments.resize(1);
                diagnostic.attempts.resize(1);
                diagnostic.attempts[0].status=ShockSegmentStatus::found;diagnostic.attempts[0].result.emplace();
                diagnostic.attempts[0].pressure_trace=std::make_shared<ShockPressureTrace>();
                diagnostic.attempts[0].pressure_trace->status=ShockPressureStatus::cancelled;
                diagnostic.attempts[0].pressure_trace->count=1;
                diagnostic.attempts[0].pressure_trace->probes[0].pressure_Pa=123;
                diagnostic.attempts[0].pressure_trace->probes[0].status=ShockPressureStatus::cancelled;
                diagnostic.interrupted=true;
                token->cancel();
                return diagnostic;
            });
            DosOptions options;options.shock_temperature_auto=true;options.t_min=500;options.t_max=501;
            auto coverage_data=data;auto extra=find_species(data,"N2");extra.name="N2partial";extra.intervals.resize(1);extra.intervals[0].minimum_K=500.5;extra.intervals[0].maximum_K=501.5;coverage_data.push_back(extra);
            const auto outcome=execute_dos(parse_dos("<Noion<Shock>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2);"),options,coverage_data,{solve,solve_hp},token);
            check(invoked,"shock diagnostic cancellation test did not reach search");
            check(outcome.status=="partial" && outcome.points.size()==1 && outcome.points[0].shock_segment_search && outcome.points[0].shock_segment_search->attempts[0].pressure_trace,
                  "cancelled shock diagnostic trace lost");
            check(outcome.points[0].error.find("Calculation cancelled")!=std::string::npos &&
                  !outcome.points[0].shock_result && !outcome.points[0].shock_velocity_result,
                  "shock diagnostic cancellation reason missing or cancelled root promoted");
            check(dos_json(outcome).find("\"pressure_trace\":{\"status\":\"cancelled\"")!=std::string::npos,
                  "cancelled shock diagnostic missing from JSON");
        }
        {
            // Several local solutions must remain alternatives. No one
            // segment may silently become the result of the entire point.
            testing::ScopedShockSegmentOverride hook([] {
                ShockSegmentSearch diagnostic;
                diagnostic.plan.emplace();diagnostic.plan->segments.resize(2);
                diagnostic.attempts.resize(2);
                for(auto& attempt:diagnostic.attempts) {
                    attempt.status=ShockSegmentStatus::found;
                    attempt.result.emplace();
                }
                return diagnostic;
            });
            DosOptions opts;opts.shock_temperature_auto=true;
            const auto outcome=execute_dos(parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,WS=500,(98%Ar),(2%C);"),opts,data);
            const auto& point=outcome.points.at(0);
            check(outcome.status=="partial" && point.shock_segment_search && !point.shock_result &&
                  !point.shock_velocity_result && !point.error.empty(),"ambiguous WS result promoted");
        }
        {
            // Cancellation after a completed search but before its outer
            // checkpoint must retain diagnostics without publishing the root.
            bool invoked=false;auto token=std::make_shared<CancellationState>();
            testing::ScopedShockSegmentOverride hook([&] {
                invoked=true;ShockSegmentSearch diagnostic;
                diagnostic.plan.emplace();diagnostic.plan->minimum_K=500;diagnostic.plan->maximum_K=600;diagnostic.plan->segments.resize(1);
                diagnostic.attempts.resize(1);auto& attempt=diagnostic.attempts[0];
                attempt.status=ShockSegmentStatus::found;attempt.result.emplace();
                attempt.pressure_trace=std::make_shared<ShockPressureTrace>();attempt.pressure_trace->status=ShockPressureStatus::ok;attempt.pressure_trace->count=1;
                attempt.pressure_trace->probes[0].pressure_Pa=123;attempt.pressure_trace->probes[0].status=ShockPressureStatus::ok;
                token->cancel();return diagnostic;
            });
            DosOptions options;options.shock_temperature_auto=true;options.t_min=500;options.t_max=501;
            auto coverage_data=data;auto extra=find_species(data,"N2");extra.name="N2partial";extra.intervals.resize(1);extra.intervals[0].minimum_K=500.5;extra.intervals[0].maximum_K=501.5;coverage_data.push_back(extra);
            const auto outcome=execute_dos(parse_dos("<Noion<Shock>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2);"),options,coverage_data,{solve,solve_hp},token);
            check(invoked && outcome.status=="failed" && outcome.points.size()==1 && outcome.points[0].shock_segment_search,"completed search escaped outer cancellation");
            const auto& diagnostic=*outcome.points[0].shock_segment_search;
            check(diagnostic.interrupted && diagnostic.stop_reason=="Calculation cancelled" && diagnostic.attempts[0].status==ShockSegmentStatus::unsearched && !diagnostic.attempts[0].result && diagnostic.attempts[0].pressure_trace && diagnostic.attempts[0].pressure_trace->probes[0].pressure_Pa==123,"outer cancellation lost trace or published root");
            check(outcome.points[0].error.find("Calculation cancelled")!=std::string::npos && dos_json(outcome).find("\"pressure_trace\":{\"status\":\"ok\"")!=std::string::npos,"outer cancellation diagnostics missing");
        }
        {
            // Reject malformed chamber coordinates even when a caller
            // supplies the DosJob directly.
            auto series_job=parse_dos("<Noion>P=.2,T=2000,PA=.1,(N0%N2),N0=100;");
            series_job.composition_points.resize(21,series_job.composition_points.front());
            bool rejected_series=false;
            try {(void)execute_dos(series_job,{},data);}catch(const std::runtime_error&){rejected_series=true;}
            check(rejected_series,"direct nozzle accepted more than 20 N compositions");
            auto axis_job=parse_dos("<Noion>P=.2,T=2000,PA=.1,(N0%N2),N0=100;");
            axis_job.axis="T";axis_job.values={1900,2000};
            const auto invalid_grid=[&](const DosJob& invalid) {
                try {(void)execute_dos(invalid,{},data);}
                catch(const std::runtime_error&){return true;}
                return false;
            };
            axis_job.axis2="T";axis_job.values2={2000,2200};
            check(invalid_grid(axis_job),"direct nozzle accepted duplicate axes");
            axis_job.axis2="P";axis_job.values2={.2,std::numeric_limits<double>::quiet_NaN()};
            check(invalid_grid(axis_job),"direct nozzle accepted invalid pressure");
            axis_job.values2.clear();
            check(invalid_grid(axis_job),"direct nozzle accepted missing second axis values");
            axis_job.axis2.clear();axis_job.values2={.2,.3};
            check(invalid_grid(axis_job),"direct nozzle accepted unnamed second axis");
            axis_job.values2.clear();axis_job.axis="I";
            check(invalid_grid(axis_job),"direct P,T nozzle accepted I series");
            auto nested=parse_dos("<Noion>P=.1,T=1000,1500,2000,(N0%N2),(N1%O2),N0=80,60,N1=20,40;");
            auto token=std::make_shared<CancellationState>();
            CommandSolvers cancelling{[&](const Request&,const std::vector<Species>&)->Result {
                token->cancel();throw CalculationCancelled(CalculationCancelled::Reason::cancelled);
            },solve_hp};
            DosOptions nested_options;nested_options.candidates={"N2","O2"};
            auto stopped=execute_dos(nested,nested_options,data,cancelling,token);
            check(stopped.points.size()==6,"cancelled combined series lost points");
            for(size_t n=0;n<6;++n) {
                check(stopped.points[n].composition_index==n/3 && stopped.points[n].value && *stopped.points[n].value==1000+500*(n%3),"cancelled combined series indices");
                check(!stopped.points[n].output && stopped.points[n].error=="Calculation cancelled","cancelled combined series published output");
            }
            const auto stopped_json=parse(dos_json(stopped));
            check(stopped_json.object.at("points").array.size()==6,"cancelled combined JSON lost points");
            (void)dos_report(stopped);
            auto nested_density=parse_dos("<Noion>P=.1,T=1000,1500,2000,(N0%N2[0$1000]),(N1%O2[0$2000]),N0=80,60,N1=20,40;");
            token=std::make_shared<CancellationState>();unsigned calls=0;
            CommandSolvers middle_cancel{[&](const Request& request,const std::vector<Species>& species)->Result {
                if(++calls==2){token->cancel();throw CalculationCancelled(CalculationCancelled::Reason::cancelled);}
                return solve(request,species);
            },solve_hp};
            const auto midway=execute_dos(nested_density,nested_options,data,middle_cancel,token);
            check(midway.points.size()==6 && midway.points[0].output,"combined series lost completed point on cancellation");
            for(size_t n=1;n<6;++n)check(!midway.points[n].output && midway.points[n].composition_index==n/3 && midway.points[n].value && *midway.points[n].value==1000+500*(n%3),"mid-series cancellation point mismatch");
            const auto mid_json=parse(dos_json(midway));
            const auto& mid_points=mid_json.object.at("points").array;
            near(mid_points[1].object.at("initial_mixture_density").number,1./(.8/1000+.2/2000),1e-8,"first composition density after cancel");
            near(mid_points[4].object.at("initial_mixture_density").number,1./(.6/1000+.4/2000),1e-8,"second composition density after cancel");
            auto too_many=nested;too_many.values.resize(129,1000);
            bool rejected_product=false;try{(void)execute_dos(too_many,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct combined series exceeded 256 points");
            auto limit257=nested;limit257.composition_points.resize(1);limit257.values.resize(257,1000);
            rejected_product=false;try{(void)execute_dos(limit257,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct 257-point series accepted");
            auto invalid_axis=nested;invalid_axis.values2={1,2};
            rejected_product=false;try{(void)execute_dos(invalid_axis,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct N series ignored second value list");
            invalid_axis=nested;invalid_axis.axis="unknown";
            rejected_product=false;try{(void)execute_dos(invalid_axis,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct N series accepted unknown axis");
            auto fuel_thermal=parse_dos("<Noion>P=.1,T=1000,1500,FUEL=(H2),OX=(O2),ALPHA=1,2;");
            auto fuel_token=std::make_shared<CancellationState>();unsigned fuel_calls=0;
            CommandSolvers fuel_cancel{[&](const Request& request,const std::vector<Species>& species)->Result {
                if(++fuel_calls==2){fuel_token->cancel();throw CalculationCancelled(CalculationCancelled::Reason::cancelled);}
                return solve(request,species);
            },solve_hp};
            DosOptions fuel_options;fuel_options.candidates={"H2","O2"};
            const auto fuel_stopped=execute_dos(fuel_thermal,fuel_options,data,fuel_cancel,fuel_token);
            check(fuel_stopped.points.size()==4 && fuel_stopped.points[0].output,"ALPHA/T cancellation lost earlier success");
            for(size_t n=1;n<4;++n)check(!fuel_stopped.points[n].output && fuel_stopped.points[n].fuel_index==n/2 && fuel_stopped.points[n].value2 && *fuel_stopped.points[n].value2==1000+500*(n%2) && fuel_stopped.points[n].input_elements && fuel_stopped.points[n].oxidizer_fuel_ratio,"ALPHA/T cancelled coordinates lost");
            const auto stopped_fuel_json=parse(dos_json(fuel_stopped));
            const auto& fuel_json_points=stopped_fuel_json.object.at("points").array;
            check(fuel_json_points[3].object.at("parameters").object.at("ALPHA").number==2 && fuel_json_points[3].object.at("parameters").object.at("T").number==1500,"ALPHA/T skipped JSON coordinates");
            (void)dos_report(fuel_stopped);
            const auto fuel_grid=parse_dos("<Noion<Step>T=2000,2500,P=2,-1,1,FUEL=(H2),OX=(O2),ALPHA=1,2;");
            fuel_token=std::make_shared<CancellationState>();fuel_calls=0;
            const auto interrupted=execute_dos(fuel_grid,fuel_options,data,fuel_cancel,fuel_token);
            check(interrupted.points.size()==8 && interrupted.points[0].output && !interrupted.points[7].output,
                  "ALPHA grid cancellation lost results");
            for(size_t n=0;n<8;++n) {
                const auto& pt=interrupted.points[n];
                check(pt.fuel_index==n/4 && pt.value==1+n/4 && pt.value2==2000+500*((n/2)%2) &&
                      pt.value3==2-n%2 && pt.input_elements && pt.oxidizer_fuel_ratio,"ALPHA grid coordinates lost");
            }
            const auto cancelled_grid=parse(dos_json(interrupted));
            check(cancelled_grid.object.at("points").array[7].object.at("parameters").object.at("P").number==1,
                  "cancelled ALPHA grid JSON lost last axis");
            for(int change=0;change<5;++change) {
                auto invalid=fuel_grid;
                if(change==0)invalid.axis2="T";
                if(change==1)invalid.axis2="V";
                if(change==2)invalid.values2[1]=0;
                if(change==3)invalid.values2.clear();
                if(change==4)invalid.values2.resize(65,1);
                rejected_product=false;try{(void)execute_dos(invalid,fuel_options,data);}catch(const std::runtime_error&){rejected_product=true;}
                check(rejected_product,"invalid nested fuel series accepted");
            }
            auto malformed_fuel_axis=fuel_thermal;malformed_fuel_axis.fuel_thermal_axis="I";
            rejected_product=false;try{(void)execute_dos(malformed_fuel_axis,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"invalid ALPHA thermal axis accepted");
            malformed_fuel_axis=fuel_thermal;malformed_fuel_axis.fuel_thermal_values.resize(129,1000);
            rejected_product=false;try{(void)execute_dos(malformed_fuel_axis,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct ALPHA/T series exceeded 256 points");
            malformed_fuel_axis=fuel_thermal;malformed_fuel_axis.fuel_points.resize(1);malformed_fuel_axis.values.resize(1);malformed_fuel_axis.fuel_thermal_values.resize(257,1000);
            rejected_product=false;try{(void)execute_dos(malformed_fuel_axis,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct ALPHA/T 257-point series accepted");
            invalid_axis=nested;invalid_axis.tv=true;invalid_axis.volume_m3_kg=1;invalid_axis.axis="P";
            rejected_product=false;try{(void)execute_dos(invalid_axis,{},data);}catch(const std::runtime_error&){rejected_product=true;}
            check(rejected_product,"direct V,T N series accepted P axis");
            std::string boundary="<Noion>P=.1,T=";
            for(int n=0;n<16;++n){if(n)boundary+=",";boundary+=std::to_string(1000+n);}
            boundary+=",(N0%N2),N0=";
            for(int n=0;n<16;++n){if(n)boundary+=",";boundary+="1";}boundary+=";";
            const auto boundary_job=parse_dos(boundary);
            check(boundary_job.composition_points.size()==16 && boundary_job.values.size()==16,"256-point combined boundary rejected");
            bool reached_nozzle=false;
            testing::ScopedBeforeNozzle hook([&](const CalculationBudget* budget) {
                check(budget!=nullptr,"nozzle budget missing");
                reached_nozzle=true;
                const_cast<CalculationBudget*>(budget)->cancel();
            });
            DosOptions nozzle_options;nozzle_options.candidates={"N2"};
            nozzle_options.t_min=1000;nozzle_options.t_max=2200;
            const auto cancelled=execute_dos(parse_dos("<Noion>P=.2,T=2000,PA=.1,(100%N2);"),nozzle_options,data);
            check(reached_nozzle,"nozzle cancellation seam was not reached after chamber calculation");
            check(cancelled.status=="failed" && cancelled.points.size()==1,"cancelled nozzle must fail");
            const auto& p=cancelled.points[0];
            check(!p.output && !p.uv_result && !p.ps_result && !p.vs_result && !p.shock_result &&
                  p.nozzle_sections.empty() && p.error=="Calculation cancelled","cancelled nozzle leaked a successful state");
            const auto j=parse(dos_json(cancelled));
            check(j.object.at("status").text=="failed" && j.object.at("points").array[0].object.at("status").text=="error", "cancelled nozzle JSON status");
            check(j.object.at("points").array[0].object.count("nozzle")==0,"cancelled nozzle JSON has sections");
            check(dos_report(cancelled).find("Calculation cancelled")!=std::string::npos,"cancelled nozzle report lacks error");
        }
        {
            DosOptions opts;opts.candidates={"N2"};opts.t_min=1000;opts.t_max=2200;
            for(bool cancel:{false,true}) {
                testing::ScopedAfterNozzleSection hook([&](std::size_t index,const CalculationBudget* budget) {
                    check(index==0 && budget,"partial nozzle seam");
                    if(cancel)const_cast<CalculationBudget*>(budget)->cancel();
                    else throw std::runtime_error("injected section failure");
                });
                const auto r=execute_dos(parse_dos("<Noion>P=.2,T=2000,PA=.1,.05,.04,(100%N2);"),opts,data);
                check(r.status=="partial" && r.points.size()==1 && r.points[0].output && r.points[0].nozzle_sections.size()==1,"partial nozzle state");
                const auto j=parse(dos_json(r));const auto& p=j.object.at("points").array[0];
                check(p.object.at("status").text=="partial" && p.object.count("chamber"),"partial nozzle JSON status");
                const auto& c=p.object.at("nozzle_condition_results").array;
                check(c.size()==3 && c[0].object.at("status").text=="ok" && c[1].object.at("status").text=="error" && c[2].object.at("status").text=="unattempted","partial nozzle conditions");
                const auto text=dos_report(r);
                check(text.find("УСЛОВИЯ СОПЛА")!=std::string::npos && text.find("не выполнено")!=std::string::npos && text.find(r.points[0].error)!=std::string::npos,"partial nozzle text");
            }
            testing::ScopedAfterNozzleSection hook([](std::size_t index,const CalculationBudget*) {if(index==1)throw std::runtime_error("after repeated KP");});
            const auto r=execute_dos(parse_dos("<Noion>P=.2,T=2000,PA=KP,KP,.08,(100%N2);"),opts,data);
            check(r.status=="partial" && r.points[0].nozzle_sections.size()==2,"repeated KP partial");
            const auto j=parse(dos_json(r));const auto& c=j.object.at("points").array[0].object.at("nozzle_condition_results").array;
            check(c.size()==3 && c[0].object.at("kind").text=="KP" && c[1].object.at("kind").text=="KP" && c[1].object.at("status").text=="ok" && c[2].object.at("status").text=="error","repeated KP order");
        }
        {
            DosOptions opts;opts.candidates={"H2","O2","H2O","H","O","OH"};opts.t_min=1000;opts.t_max=3000;
            unsigned completed_first_sections=0;
            testing::ScopedAfterNozzleSection hook([&](std::size_t index,const CalculationBudget*) {
                check(index==0,"unexpected ALPHA section index");
                if(++completed_first_sections==2)throw std::runtime_error("ALPHA second point failed");
            });
            const auto r=execute_dos(parse_dos("<Noion>P=.2,T=2000,PA=.1,.05,FUEL=(H2),OX=(O2),ALPHA=1,2;"),opts,data);
            check(completed_first_sections==2 && r.status=="partial" && r.points.size()==2,"ALPHA partial overall status");
            check(r.points[0].error.empty() && r.points[0].nozzle_sections.size()==2 && r.points[1].nozzle_sections.size()==1,"ALPHA section preservation");
            const auto j=parse(dos_json(r));const auto& points=j.object.at("points").array;
            check(points[0].object.at("index").number==0 && points[1].object.at("index").number==1,"ALPHA point indices");
            check(points[0].object.at("status").text=="ok" && points[1].object.at("status").text=="partial","ALPHA JSON statuses");
            const auto& c=points[1].object.at("nozzle_condition_results").array;
            check(c.size()==2 && c[0].object.at("index").number==0 && c[0].object.at("status").text=="ok" && c[1].object.at("index").number==1 && c[1].object.at("status").text=="error","ALPHA condition indices");
        }
        // A failed local search must retain both its trace and earlier sections.
        {
            DosOptions opts;opts.candidates={"N2","O2"};opts.t_min=1000;opts.t_max=2200;
            for(int mode=0;mode<3;++mode) {
                unsigned entered=0;
                testing::ScopedAfterNozzleSection hook([&](std::size_t index,const CalculationBudget*) {
                    check(index==0,"unexpected N section index");
                    if(++entered==2) {
                        if(mode==0)throw std::runtime_error("N second section failed");
                        throw CalculationCancelled(mode==1?CalculationCancelled::Reason::cancelled:CalculationCancelled::Reason::deadline);
                    }
                });
                const auto input="<Noion>P=.2,T=2000,PA=.1,.08,(N0%N2),(N1%O2),N0=80,60,40,N1=20,40,60;";
                const auto r=execute_dos(parse_dos(input),opts,data);
                check(r.status=="partial" && r.points.size()==3 && r.points[0].nozzle_sections.size()==2 && r.points[1].nozzle_sections.size()==1,"N nozzle partial sections lost");
                check(r.points[1].composition_index==1 && r.points[2].composition_index==2,"N nozzle composition indices");
                if(mode==0)check(entered==3 && r.points[2].nozzle_sections.size()==2,"N nozzle failed point stopped following mixture");
                else check(entered==2 && !r.points[2].output && r.points[2].nozzle_sections.empty() && r.points[2].error==(mode==1?"Calculation cancelled":"Calculation deadline exceeded"),"N nozzle stop restarted later mixture");
                const auto out=parse(dos_json(r));const auto& points=out.object.at("points").array;
                check(points[0].object.at("status").text=="ok" && points[1].object.at("status").text=="partial","N nozzle partial JSON");
                check(points[2].object.at("composition").object.at("variables").object.at("N0").number==40,"N nozzle skipped composition lost");
            }
        }
        {
            DosOptions opts;opts.candidates={"K","Na","K2","Na2","KNa","K(L)","Na(L)"};opts.t_min=1008.5;opts.t_max=1010.1;
            unsigned inverse_calls=0;
            ScopedCondensedInverseHook inverse([&]{if(++inverse_calls==2)throw TPSingularError("forced singular");});
            testing::ScopedPurePSLocalProbe probes([](double,Result*){throw TPSingularError("forced failed probe");});
            const auto result=execute_dos(parse_dos("<Noion>P=.1,T=1010,PA=.099,.0989,[K]=1,[Na]=1;"),opts,data);
            check(result.status=="partial" && result.points[0].nozzle_sections.size()==1 && result.points[0].nozzle_local_ps_failure,"local failure lost previous section or trace");
            const auto j=parse(dos_json(result));const auto& p=j.object.at("points").array[0];
            check(p.object.at("status").text=="partial" && p.object.at("nozzle_local_ps_failure").object.at("probes").array.size()==17,"local failure JSON trace missing");
            const auto& failed_probe=p.object.at("nozzle_local_ps_failure").object.at("probes").array[0];
            check(failed_probe.object.at("solver").text.empty() && failed_probe.object.at("primary_error").text.empty(),"failed probe unknown solver provenance");
            const auto text=dos_report(result);
            check(text.find("Локальный P,S")!=std::string::npos && text.find("решатель: не определён")!=std::string::npos,"local failure text missing");
            // Both success and failure reports share this serializer. Supply
            // explicit provenance to verify nonempty strings are preserved.
            PurePSLocalProbe sample;sample.temperature_K=1009;sample.successful=true;
            sample.solver="ordinary_tp";sample.primary_error="primary singular";
            auto reported=result;
            reported.points[0].nozzle_local_ps_failure=std::make_exception_ptr(PurePSLocalFailure("test trace",{1008.5,1010.1},{sample}));
            const auto trace=parse(dos_json(reported)).object.at("points").array[0].object.at("nozzle_local_ps_failure").object.at("probes").array[0];
            check(trace.object.at("solver").text=="ordinary_tp" && trace.object.at("primary_error").text=="primary singular","fallback provenance missing from failure JSON");
            const auto report=dos_report(reported);
            check(report.find("решатель: ordinary_tp")!=std::string::npos && report.find("ошибка основного решателя: primary singular")!=std::string::npos,"fallback provenance missing from text");
        }
        {
            DosOptions opts;opts.candidates={"Ar","Zr","O","O2","ZrO2","ZrO2(L)"};opts.t_min=3100;opts.t_max=3600;
            for(bool earlier_section:{false,true})for(bool cancel:{false,true}) {
                unsigned inverse_calls=0,local_probes=0;
                ScopedCondensedInverseHook inverse([&]{if(++inverse_calls>(earlier_section?1u:0u))throw TPSingularError("forced singular");});
                testing::ScopedPurePSLocalProbe probes([&](double,Result*){++local_probes;if(cancel)throw CalculationCancelled(CalculationCancelled::Reason::cancelled);throw std::invalid_argument("fatal local probe");});
                const auto input=earlier_section?"<Noion>P=.1,T=3500,PA=.09,KP,.08,[Ar]=.1,[Zr]=1,[O]=2;":"<Noion>P=.1,T=3500,PA=KP,.09,[Ar]=.1,[Zr]=1,[O]=2;";
                const auto result=execute_dos(parse_dos(input),opts,data);const auto& point=result.points[0];
                check(local_probes==1 && point.nozzle_throat_trace && point.nozzle_throat_trace_condition && *point.nozzle_throat_trace_condition==(earlier_section?1u:0u),"KP fallback trace missing or wrong condition");
                const auto& tr=*point.nozzle_throat_trace;
                check(tr.count==1 && tr.local_ps[0].entered && tr.local_ps[0].probes[0].status==(cancel?LocalProbeStatus::cancelled:LocalProbeStatus::error),"KP temperature failure trace missing");
                check(tr.probes[0].status==(cancel?ThroatProbeStatus::cancelled:ThroatProbeStatus::fatal) && tr.interrupted==cancel,"KP pressure failure status wrong");
                check(point.error.find(cancel?"Calculation cancelled":"fatal local probe")!=std::string::npos,"KP swallowed failure");
                check(result.status==(earlier_section?"partial":"failed") && point.nozzle_sections.size()==(earlier_section?1u:0u),"KP partial sections not preserved");
                const auto j=parse(dos_json(result));const auto& p=j.object.at("points").array[0];const auto& conditions=p.object.at("nozzle_condition_results").array;
                const auto k=earlier_section?1u:0u;
                check(conditions[k].object.at("kind").text=="KP" && conditions[k].object.at("status").text=="error" && conditions[k+1].object.at("status").text=="unattempted","KP condition ordering wrong");
                if(earlier_section)check(conditions[0].object.at("status").text=="ok","earlier PA lost");
                const auto& trace=p.object.at("nozzle_throat_trace");
                check(trace.object.at("condition_index").number==k && trace.object.at("pressure_probes").array.size()==1,"KP JSON trace missing");
            }
        }
        {
            // Analytic gas plus a single pure condensed phase keeps the full
            // strict KP scan cheap while exercising real DOS publication.
            Interval range{300,3000,{}};range.coefficients[2]=2.5;
            ElementVector ar{},n{};ar[*element_index("Ar")]=1;n[*element_index("N")]=2;
            Species gas{"Ar",ar,false,{range},false,0,"analytic"};
            Species liquid{"N2(L)",n,true,{range},false,0,"analytic"};liquid.intervals[0].coefficients[2]=4.0;
            const std::vector<Species> fixture{gas,liquid};
            DosOptions opts;opts.candidates={"Ar","N2(L)"};opts.t_min=500;opts.t_max=2200;
            for(bool cancel:{false,true}) {
                auto token=std::make_shared<CancellationState>();unsigned completed=0;
                testing::ScopedAfterNozzleSection hook([&](std::size_t index,const CalculationBudget*) {
                    check(index==0,"unexpected KP completion index");++completed;
                    if(cancel)token->cancel();else throw std::runtime_error("failure after confirmed KP");
                });
                const auto r=execute_dos(parse_dos("<Noion>P=.2,T=2000,PA=KP,.1,.08,[Ar]=1,[N]=2;"),opts,fixture,{solve,solve_hp},token);
                check(completed==1 && r.status=="partial" && r.points.size()==1,"confirmed KP partial missing");
                const auto& p=r.points[0];
                check(p.output && p.nozzle_sections.size()==1 && p.nozzle_sections[0].sound_speed_m_s && p.nozzle_throat_trace && p.nozzle_throat_trace->count==52,"confirmed KP or trace lost");
                check(p.error.find(cancel?"Calculation cancelled":"failure after confirmed KP")!=std::string::npos,"post-KP failure lost");
                const auto j=parse(dos_json(r));const auto& point=j.object.at("points").array[0];
                const auto& conditions=point.object.at("nozzle_condition_results").array;
                check(point.object.at("status").text=="partial" && conditions.size()==3 && conditions[0].object.at("kind").text=="KP" && conditions[0].object.at("status").text=="ok" && conditions[1].object.at("status").text=="error" && conditions[2].object.at("status").text=="unattempted","post-KP condition statuses");
                check(point.object.at("nozzle_throat_trace").object.at("pressure_probes").array.size()==52,"confirmed KP JSON trace missing");
            }
        }
        {
            DosOptions opts;opts.candidates={"K","Na","K2","Na2","KNa","K(L)","Na(L)"};opts.t_min=1008.5;opts.t_max=1010.1;
            unsigned calls=0;ScopedCondensedInverseHook inverse([&]{if(++calls==2)throw TPSingularError("forced singular");});
            ScopedCondensedPostHook post([]{throw std::runtime_error("post-local verification failure");});
            const auto result=execute_dos(parse_dos("<Noion>P=.1,T=1010,PA=.099,.0989,[K]=1,[Na]=1;"),opts,data);
            check(result.status=="partial" && result.points[0].nozzle_sections.size()==1 && result.points[0].nozzle_local_ps_failure,"post-local failure lost section or trace");
            const auto j=parse(dos_json(result));const auto& f=j.object.at("points").array[0].object.at("nozzle_local_ps_failure");
            check(f.object.at("probes").array.size()==17 && f.object.at("nested_cause").text=="post-local verification failure","post-local JSON trace or cause missing");
        }
        // The guard must restore ordinary operation after an exception or return.
        {
            DosOptions nozzle_options;nozzle_options.candidates={"N2"};nozzle_options.t_min=1000;nozzle_options.t_max=2200;
            const auto ordinary=execute_dos(parse_dos("<Noion>P=.2,T=2000,PA=.1,(100%N2);"),nozzle_options,data);
            check(ordinary.status=="complete" && !ordinary.points[0].nozzle_sections.empty(),"nozzle test seam leaked");
        }
        check(decode_dos("ASCII", "utf8") == "ASCII", "UTF-8 decode");
        verify_small_pressure_report();
        const std::string bom="\xef\xbb\xbf";
        const std::string water_job_text="<Noion>P=.1,T=1000,[H]=2,[O]=1;\r\n";
        check(decode_dos(bom+water_job_text+"\x1a","utf8")==water_job_text,"UTF-8 file markers or CRLF");
        check(decode_dos(bom+"\x1a","utf8").empty(),"empty file with text markers");
        const std::string padded(1024*1024-bom.size()-1,' ');
        {
            const std::string heading="Исходные данные\r\n";
            std::istringstream large(heading+water_job_text+padded);
            const auto bytes=read_dos_document_bytes(large);
            const auto automatic=decode_dos_document(bytes);
            const auto explicit_report=decode_dos_report_file(bytes);
            check(bytes.size()>1024*1024 && automatic.from_report &&
                  automatic.text==explicit_report.text && parse_dos(automatic.text).temperature_K==1000,
                  "large report did not preserve the source job");
            bool too_large=false;
            try { std::istringstream oversized_report(std::string(16*1024*1024+1,' '));
                  (void)read_dos_document_bytes(oversized_report); }
            catch(const std::runtime_error&){too_large=true;}
            check(too_large,"oversized report accepted");
        }
        check(decode_dos(bom+padded+"\x1a","utf8")==padded,"1 MiB DOS file rejected");
        bool oversized=false;
        try { (void)decode_dos(bom+padded+" \x1a","utf8"); }
        catch(const std::runtime_error& e) { oversized=std::string(e.what()).find("1 MiB")!=std::string::npos; }
        check(oversized,"physical byte limit must count the BOM and Ctrl+Z");
        try { (void)decode_dos(std::string("\xc0\x80", 2), "utf8"); throw std::runtime_error("overlong UTF-8 accepted"); }
        catch (const std::runtime_error& e) { check(std::string(e.what()) != "overlong UTF-8 accepted", "invalid UTF-8 accepted"); }
        check(decode_dos(std::string("\x8f\xe0\xa8\xa2\xa5\xe2", 6), "cp866") == "Привет", "CP866 decode");
        check(decode_dos(water_job_text+"\x1a","cp866")==water_job_text,"CP866 file marker");
        check(decode_dos(bom,"cp866")=="я╗┐","UTF-8 BOM bytes have their literal CP866 meaning");
        std::cout << "DOS parser, units, series, HP and reports: PASS\n";
        return 0;
    } catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
