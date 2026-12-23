#include "dos_report.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
static void check(bool x,const char* s){if(!x)throw std::runtime_error(s);}
int main(){try {
    {
        // A downward jump in fitted enthalpy yields two distinct valid
        // states. Only the colder one has a compression speed.
        Interval low{1000,1600,{}};low.coefficients[2]=2.5;
        auto high=low;high.minimum_K=1600;high.maximum_K=4000;
        high.coefficients[7]=-2.25*(1900-1300);
        Species atom{"H",{0,1},false,{low,high},false,0,"analytic"};
        auto job=parse_dos("<Noion<Shock>P=.1,I=1,V=1,PS=.2,[H]=1;");
        const double nr=gas_constant / *element_basis_kg(atom.atoms);
        job.volume_m3_kg=nr*1600/200000;
        job.enthalpy_kJ_kg=(2.25*nr*1300-50000*job.volume_m3_kg)/1000;
        const auto report=execute_dos(job,{}, {atom});
        const auto& point=report.points.at(0);
        const auto text=dos_report(report),encoded=dos_json(report);
        check(!point.shock_result && !point.error.empty() &&
              encoded.find("\"temperature_candidates\":[")!=std::string::npos,"PS lost multiple roots");
        const auto unique=[](const std::string& value,const char* key){
            auto pos=value.find(key);
            return pos!=std::string::npos && value.find(key,pos+1)==std::string::npos;
        };
        check(unique(encoded,"\"expansion\":true") && unique(encoded,"\"shock_speed_relative_to_upstream_m_s\":") &&
              unique(encoded,"\"particle_velocity_jump_m_s\":") && encoded.find("nan")==std::string::npos,
              "PS alternatives lost the direction or reported undefined speeds");
        check(unique(text,"Скорость фронта относительно исходного газа") && unique(text,"Скорости не определены."),
              "PS text confused expansion with compression");
    }
    const auto base=parse_dos("<Noion<PrP>P=.1,T=1000,(100%N2);");
    const auto diagnostic=parse_dos("<Noion<PrP<Contr<Last<1-5<10-10>P=.1,T=1000,(100%N2);");
    const auto warning=[](const DosJob& job){return std::count_if(job.warnings.begin(),job.warnings.end(),[](const auto& w){return w.find("подробный вывод итераций")!=std::string::npos && w.find("недоступен")!=std::string::npos;});};
    check(warning(diagnostic)==1 && warning(base)==0,"diagnostic warning count");
    check(warning(parse_dos("<Noion<Con<Las<0001-0005<6-9<10-10>P=.1,T=1000,(100%N2);"))==1,"abbreviation or third interval");
    for(const auto* input:{"<Noion<1-5<6-7<8-9<10-11>P=.1,T=1000,(100%N2);","<Noion<9-1>P=.1,T=1000,(100%N2);","<Noion<1->P=.1,T=1000,(100%N2);","<Noion<1-2x>P=.1,T=1000,(100%N2);"}){bool failed=false;try{(void)parse_dos(input);}catch(const std::runtime_error&){failed=true;}check(failed,"invalid range accepted");}
    DosOptions opts;opts.candidates={"N2"};
    const auto a=execute_dos(base,opts,nasa_species()),b=execute_dos(diagnostic,opts,nasa_species());
    check(a.status=="complete" && b.status=="complete" && a.points[0].output && b.points[0].output,"calculation failed");
    check(a.points[0].output->text==b.points[0].output->text,"diagnostic changed result");
    check(dos_report(b).find("подробный вывод итераций")!=std::string::npos && dos_json(b).find("подробный вывод итераций")!=std::string::npos,"warning missing in output");
    const auto dif=parse_dos("<Noion<PrP<Dif<Dif>P=.1,T=1000,(100%N2);");
    const auto dif_warning=[](const DosJob& job){return std::count_if(job.warnings.begin(),job.warnings.end(),[](const auto& w){return w.find("коэффициенты диффузии")!=std::string::npos && w.find("не рассчитываются")!=std::string::npos && w.find("недоступны")!=std::string::npos;});};
    check(dif_warning(dif)==1 && dif_warning(base)==0,"Dif warning count");
    const auto d=execute_dos(dif,opts,nasa_species());
    check(d.status=="complete" && d.points[0].output && d.points[0].output->text==a.points[0].output->text,"Dif changed equilibrium");
    check(dos_report(d).find("коэффициенты диффузии")!=std::string::npos && dos_json(d).find("коэффициенты диффузии")!=std::string::npos,"Dif warning missing in output");
    {
        const auto& catalog=nasa_species();auto n=find_species(catalog,"N");auto n2=find_species(catalog,"N2");auto np=find_species(catalog,"N+");auto electron=find_species(catalog,"e-");
        for(auto* sp:{&n,&n2,&np,&electron}){sp->intervals.resize(1);sp->intervals[0].minimum_K=300;sp->intervals[0].maximum_K=2000;}
        n2.intervals[0].minimum_K=500;n2.intervals[0].maximum_K=1500;
        auto condensed=n2;condensed.name="N2(cr)";condensed.condensed=true;
        std::vector<Species> available{n,n2,np,electron,condensed};const auto atoms=parse_dos("<Noion>P=.1,T=1000,(100%N2);").elements;
        for(bool ionized:{false,true}) {
            bool partial=false;try{(void)automatic_ws_gas_candidates(atoms,300,2000,ionized,available,{},nullptr,available);}catch(const PartialCoverageError& e){partial=std::string(e.what()).find("N2")!=std::string::npos;}
            check(partial,"WS gas partial coverage was silently skipped");
            const auto names=automatic_ws_gas_candidates(atoms,300,2000,ionized,available,{"N2"},nullptr,available);
            check(std::find(names.begin(),names.end(),"N")!=names.end() && std::find(names.begin(),names.end(),"N2(cr)")==names.end(),"WS DEL or condensed filtering failed");
        }
    }
    auto traced=b;auto& pt=traced.points[0];pt.nozzle_throat_trace_condition=1;pt.nozzle_throat_trace=std::make_shared<ThroatTrace>();
    auto& tr=*pt.nozzle_throat_trace;tr.count=1;tr.interrupted=true;tr.interruption_reason=CalculationCancelled::Reason::cancelled;
    tr.probes[0].pressure_Pa=123;tr.probes[0].status=ThroatProbeStatus::cancelled;tr.local_ps[0].entered=true;
    tr.local_ps[0].probes[0].status=LocalProbeStatus::cancelled;tr.local_ps[0].probes[0].solver=LocalProbeSolver::ideal;
    const auto json=dos_json(traced),report=dos_report(traced);
    check(json.find("\"nozzle_throat_trace\":{\"condition_index\":1")!=std::string::npos && json.find("\"interruption_reason\":\"cancelled\"")!=std::string::npos && json.find("\"temperature_probes\"")!=std::string::npos,"throat trace JSON missing");
    check(report.find("ДИАГНОСТИКА ГОРЛА")!=std::string::npos && report.find("cancelled")!=std::string::npos,"throat trace text missing");
    pt.empirical_mx_inverse_trace=std::make_shared<EmpiricalMXInverseTrace>();
    pt.empirical_mx_inverse.emplace();pt.empirical_mx_inverse->target=100;pt.empirical_mx_inverse->residual=1;
    for(auto property:{EmpiricalMXInverseProperty::enthalpy,EmpiricalMXInverseProperty::internal_energy,EmpiricalMXInverseProperty::entropy}) {
        pt.empirical_mx_inverse->property=property;
        const auto text=dos_report(traced);
        const auto unit=property==EmpiricalMXInverseProperty::entropy?"Дж/(кг·К)":"Дж/кг";
        check(text.find(std::string("невязка, ")+unit+" = 1")!=std::string::npos,"empirical inverse residual unit missing");
    }
    pt.empirical_mx_inverse.reset();pt.empirical_mx_inverse_trace.reset();
    pt.output.reset();pt.error="Calculation cancelled";pt.nozzle_condition_requests={std::nullopt,0.03};pt.nozzle_throat_trace_condition=0;
    const auto cancelled=dos_json(traced);
    check(cancelled.find("\"kind\":\"KP\",\"status\":\"error\"")!=std::string::npos && cancelled.find("\"status\":\"unattempted\"")!=std::string::npos && cancelled.find("\"interruption_reason\":\"cancelled\"")!=std::string::npos,"cancelled KP status or trace lost");
    pt.nozzle_throat_trace.reset();pt.nozzle_throat_trace_omitted=true;
    check(dos_json(traced).find("\"omitted\":true")!=std::string::npos,"trace memory limit not reported");
    DosResult ws;ws.status="partial";ws.job=parse_dos("<Noion<Shock>P=.1,I=1,V=.1,WS=8000,(100%N2);");
    DosPoint wp;wp.index=0;wp.error="ordinary search failed";
    ShockSegmentSearch search;search.plan.emplace();search.plan->minimum_K=6000;search.plan->maximum_K=20000;
    search.plan->segments.resize(2);search.plan->segments[0].lower_K=6000;search.plan->segments[0].upper_K=10000;
    search.plan->segments[1].lower_K=10000;search.plan->segments[1].upper_K=20000;
    search.attempts.resize(2);search.attempts[0].status=ShockSegmentStatus::failed;search.attempts[0].error="failed segment";
    search.attempts[0].pressure_trace=std::make_shared<ShockPressureTrace>();
    auto& ws_trace=*search.attempts[0].pressure_trace;ws_trace.status=ShockPressureStatus::fatal;ws_trace.count=1;
    ws_trace.probes[0].stage=ShockPressureStage::refinement;ws_trace.probes[0].status=ShockPressureStatus::fatal;ws_trace.probes[0].pressure_Pa=123;
    search.attempts[1].pressure_trace_omitted=true;
    auto& found=search.attempts[1];found.status=ShockSegmentStatus::found;found.candidates={"N2","N"};found.unavailable={"N2O"};found.omitted_condensed={"N2(cr)"};found.result.emplace();
    auto& shock=found.result->state;shock.tp_result.temperature_K=15000;shock.tp_result.pressure_Pa=9806650;
    shock.tp_result.properties.enthalpy_J=4184000;shock.tp_result.properties.entropy_J_per_K=41840;shock.tp_result.properties.ideal_gas_volume_m3=.012;
    shock.tp_result.amounts={{"N2",false,3},{"N",false,2}};shock.internal_energy_J_kg=2092000;shock.particle_velocity_jump_m_s=8000;shock.shock_speed_m_s=10000;shock.hugoniot_residual_J_kg=5;found.result->velocity_residual_m_s=.25;
    wp.shock_segment_search=std::move(search);ws.points.push_back(std::move(wp));
    const auto ws_si=dos_report(ws),ws_json=dos_json(ws);
    check(ws_json.find("\"status\":\"partial\"")!=std::string::npos,"WS partial status lost");
    check(ws_json.find("\"pressure_trace_omitted\":true")!=std::string::npos && ws_json.find("\"stage\":\"refinement\"")!=std::string::npos && ws_si.find("Диагностика WS: fatal")!=std::string::npos,"WS pressure trace lost");
    check(ws_si.find("ЧАСТИЧНЫЙ РЕЗУЛЬТАТ")!=std::string::npos && ws_si.find("Недоступны: N2O")!=std::string::npos && ws_si.find("Исключённые конденсаты: N2(cr)")!=std::string::npos,"WS limitations missing");
    check(ws_si.find("P, МПа = 9.80665")!=std::string::npos && ws_si.find("T, K = 15000")!=std::string::npos && ws_si.find("H, кДж/кг = 4184")!=std::string::npos && ws_si.find("U, кДж/кг = 2092")!=std::string::npos && ws_si.find("S, кДж/(кг K) = 41.84")!=std::string::npos && ws_si.find("V газа, м³/кг = 0.012")!=std::string::npos,"WS SI state missing");
    check(ws_si.find("Перепад скорости вещества, м/с = 8000")!=std::string::npos && ws_si.find("скорость фронта относительно исходного газа, м/с = 10000")!=std::string::npos && ws_si.find("N2=3 N=2")!=std::string::npos,"WS speeds or composition missing");
    const auto local=ws_si.find("Локально:");check(local!=std::string::npos && ws_si.find("Локально:",local+1)==std::string::npos && ws_si.find("Причина: failed segment")<local,"failed WS segment exposed state");
    ws.job.print_technical_units=true;const auto ws_te=dos_report(ws);
    check(ws_te.find("P, ата = 100")!=std::string::npos && ws_te.find("H, ккал/кг = 1000")!=std::string::npos && ws_te.find("U, ккал/кг = 500")!=std::string::npos && ws_te.find("S, ккал/(кг K) = 10")!=std::string::npos,"WS technical units incorrect");
    auto& ws_search=*ws.points[0].shock_segment_search;
    ws_search.attempts[0].status=ShockSegmentStatus::sampled_unbracketed;
    ws_search.attempts[0].error="All 33 sampled shock pressures have unbracketed energy roots; between samples is unsearched";
    check(dos_json(ws).find("\"status\":\"sampled_unbracketed\"")!=std::string::npos && dos_report(ws).find("между пробами не исследовано")!=std::string::npos,"sampled diagnostic warning missing");
    ws_search.attempts[0].status=ShockSegmentStatus::failed;
    ws_search.attempts[0].error="failed segment";
    ws_search.attempts[0].result=ws_search.attempts[1].result; // A failed segment must not expose stale state.
    const auto checked_json=dos_json(ws);
    check(checked_json.find("\"shock_velocity\":")!=std::string::npos &&
          checked_json.find("\"shock_velocity\":")==checked_json.rfind("\"shock_velocity\":"),
          "failed WS segment exposed stale state in JSON");
    auto& ws_tp=ws_search.attempts[1].result->state.tp_result;
    ws_tp.amounts.push_back({"trace",false,9e-7});
    const auto value=[](const std::string& text,const std::string& species){const auto start=text.find("Состав, ");check(start!=std::string::npos,"WS composition missing");const auto at=text.find(species+"=",start);check(at!=std::string::npos && at<text.find('\n',start),"WS species missing");return std::stod(text.substr(at+species.size()+1));};
    const auto near=[](double actual,double expected){return std::abs(actual-expected)<=std::abs(expected)*1e-10+1e-20;};
    ws.job.print_technical_units=false;ws.job.print_mode=DosPrintMode::molar;ws.job.print_full_composition=false;
    auto mode_report=dos_report(ws);
    check(mode_report.find("Состав, моль/кг: N2=3 N=2")!=std::string::npos && mode_report.find("trace=")==std::string::npos,"WS dominant molar output incorrect");
    check(mode_report.find("Локально:")==mode_report.rfind("Локально:"),"failed WS segment exposed stale state");
    ws.job.print_full_composition=true;mode_report=dos_report(ws);
    check(near(value(mode_report,"trace"),9e-7),"WS full molar output incorrect");
    ws.job.print_mode=DosPrintMode::volume_fraction;ws.job.print_full_composition=false;mode_report=dos_report(ws);
    check(mode_report.find("Состав, объёмная доля:")!=std::string::npos && mode_report.find("trace=")==std::string::npos && near(value(mode_report,"N2"),3/(5+9e-7)),"WS gas fraction or hidden denominator incorrect");
    ws.job.print_full_composition=true;mode_report=dos_report(ws);
    check(near(value(mode_report,"trace"),9e-7/(5+9e-7)),"WS full gas fraction incorrect");
    ws.job.print_mode=DosPrintMode::partial_pressure;mode_report=dos_report(ws);
    check(mode_report.find("Состав, МПа:")!=std::string::npos && near(value(mode_report,"N2"),3/(5+9e-7)*9.80665),"WS SI partial pressure incorrect");
    ws.job.print_technical_units=true;mode_report=dos_report(ws);
    check(mode_report.find("Состав, ата:")!=std::string::npos && near(value(mode_report,"N2"),3/(5+9e-7)*100),"WS technical partial pressure incorrect");
    ws.job.print_full_composition=false;mode_report=dos_report(ws);check(mode_report.find("trace=")==std::string::npos,"WS dominant partial pressure incorrect");
    ws.job.print_mode=DosPrintMode::number_density;mode_report=dos_report(ws);
    check(mode_report.find("Состав, частиц/см³:")!=std::string::npos && near(value(mode_report,"N2"),3/.012*6.02214076e17) && mode_report.find("trace=")==std::string::npos,"WS number density incorrect");
    ws.job.print_full_composition=true;mode_report=dos_report(ws);
    check(near(value(mode_report,"trace"),9e-7/.012*6.02214076e17),"WS full number density incorrect");
    ws.job.print_technical_units=false;check(near(value(dos_report(ws),"N2"),3/.012*6.02214076e17),"WS number density changed with units");
    const auto rejects=[&](){try{(void)dos_report(ws);return false;}catch(const std::runtime_error&){return true;}};
    ws_tp.properties.ideal_gas_volume_m3=0;check(rejects(),"WS PrC accepted zero volume");ws_tp.properties.ideal_gas_volume_m3=.012;
    ws_tp.amounts.back().moles=std::numeric_limits<double>::quiet_NaN();ws.job.print_full_composition=false;check(rejects(),"WS accepted non-finite hidden amount");
    ws_tp.amounts.back().moles=9e-7;ws.job.print_mode=DosPrintMode::partial_pressure;ws_tp.pressure_Pa=std::numeric_limits<double>::infinity();check(rejects(),"WS accepted non-finite pressure");
    std::cout<<"DOS diagnostics checks passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
