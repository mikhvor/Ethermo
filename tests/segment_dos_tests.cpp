#include "dos_report.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* message){if(!v)throw std::runtime_error(message);}
Interval interval(double lo,double hi){Interval v{lo,hi,{}};v.coefficients[2]=2.5;return v;}
void run(){
 const std::vector<Species> catalog{{"H",{0,1,0,0},false,{interval(500,1500)},false,0,"fixture"},
                                    {"H2",{0,2,0,0},false,{interval(500,1000)},false,0,"fixture"}};
 auto job=parse_dos("<Noion>P=.1,I=0,[H]=1;");
 Request tp{1200,100000,job.elements,{"H"}};
 job.enthalpy_kJ_kg=solve(tp,catalog).properties.enthalpy_J/1000;
 DosOptions options;options.t_min=500;options.t_max=1500;
 auto r=execute_dos(job,options,catalog);
 check(r.status=="partial" && r.segment_analysis && r.segment_analysis->unverified,"partial result missing");
 bool found=false;for(const auto& point:r.segment_analysis->points)for(const auto& attempt:point.segments)
  if(attempt.hp && std::abs(attempt.hp->tp_result.temperature_K-1200)<.01)found=true;
 check(found,"local solution missing");
 int calls=0;CommandSolvers custom{[&](const Request& q,const std::vector<Species>& d){++calls;return solve(q,d);},[&](const HPRequest& q,const std::vector<Species>& d){++calls;return solve_hp(q,d);}};
 const auto injected=execute_dos(job,options,catalog,custom);
 check(!injected.segment_analysis && calls==0 && !injected.warnings.empty() && injected.warnings.back().find("пользовательских решателей")!=std::string::npos,"custom solver bypassed");
 const auto json=dos_json(r),report=dos_report(r);
 check(json.find("\"segment_analysis\"")!=std::string::npos && json.find("\"unverified\":true")!=std::string::npos,"JSON analysis missing");
 check(report.find("H2")!=std::string::npos && report.find("Локальное решение")!=std::string::npos,"text analysis missing");
 // Exercise the real segmented UV solver, then render its two distinct
 // approximation warnings through the DOS text-report path.
 auto solid=interval(500,1500);solid.coefficients[7]=-1000;solid.coefficients[8]=-1;
 const std::vector<Species> volume_catalog{{"H",{0,1,0,0},false,{interval(500,1500)},false,0,"fixture"},
                                         {"H(cr)",{0,1,0,0},true,{solid},false,0,"fixture"}};
 SegmentPointInput volume_point;volume_point.mode=SegmentMode::uv;volume_point.element_moles[1]=1;volume_point.volume_m3=.1;
 for(const double temperature:{500.1,1400.}) {
  const auto state=solve(Request{temperature,0,volume_point.element_moles,{"H","H(cr)"},false,.1},volume_catalog);
  const bool active=std::any_of(state.amounts.begin(),state.amounts.end(),[](const Amount& a){return a.condensed && a.moles>0;});
  check(active==(temperature==500.1),"UV text test fixture has wrong phase");
  volume_point.target_energy_J=state.properties.enthalpy_J-state.pressure_Pa*.1;
  auto analysis=execute_segment_search({volume_point},500,1500,volume_catalog);
  check(!analysis.points.empty() && analysis.points[0].segments[0].uv,"UV text test root missing");
  auto rendered=r;rendered.segment_analysis=std::make_shared<const SegmentExecution>(std::move(analysis));
  const auto text=dos_report(rendered);const auto section=text.find("СЕГМЕНТНЫЙ ПОИСК");
  check(section!=std::string::npos,"UV text segment section missing");
  check(text.find(active?"Condensed phase volume is neglected":"Condensed phase occurred in a UV search probe",section)!=std::string::npos,"UV volume approximation warning missing from text");
 }
 auto boundary_job=job;
 boundary_job.enthalpy_kJ_kg=solve(Request{1000,100000,job.elements,{"H","H2"}},catalog).properties.enthalpy_J/1000;
 const auto boundary_dos=execute_dos(boundary_job,options,catalog);
 check(boundary_dos.segment_analysis && boundary_dos.status=="partial","DOS boundary result missing");
 bool boundary_found=false;
 for(const auto& point:boundary_dos.segment_analysis->points)for(const auto& a:point.boundaries)
  if(a.state && a.state->temperature_K==1000 && a.status==SegmentAttemptStatus::root)boundary_found=true;
 check(boundary_found && dos_report(boundary_dos).find("Локальное решение на границе")!=std::string::npos,"DOS boundary state not shown");
 check(dos_json(boundary_dos).find("\"energy_residual_J\"")!=std::string::npos,"DOS boundary JSON residual missing");
 auto shifted=interval(1000,1500);shifted.coefficients[7]=-1250;
 auto molecule=interval(500,1000);molecule.coefficients[2]=5;
 const std::vector<Species> multi{{"H",{0,1,0,0},false,{interval(500,1000),shifted},false,0,"fixture"},
                                  {"H2",{0,2,0,0},false,{molecule},false,0,"fixture"}};
 job.enthalpy_kJ_kg=solve(Request{800,100000,job.elements,{"H"}},multi).properties.enthalpy_J/1000;
 auto many=execute_dos(job,options,multi);
 check(many.segment_analysis && many.segment_analysis->roots==2 && many.status=="partial" && !many.points[0].output,"two local roots or uncertainty lost");
 check(std::abs(many.segment_analysis->points[0].segments[0].hp->tp_result.temperature_K-800)<.01 && std::abs(many.segment_analysis->points[0].segments[1].hp->tp_result.temperature_K-1300)<.01,"multi roots differ");
 job.enthalpy_kJ_kg=solve(tp,catalog).properties.enthalpy_J/1000;
 options.candidates={"H"};auto explicit_result=execute_dos(job,options,catalog);
 check(!explicit_result.segment_analysis && explicit_result.status=="complete","manual selection changed");
 options.candidates.clear();job.enthalpy_kJ_kg=1e12;auto no_root=execute_dos(job,options,catalog);
 check(no_root.segment_analysis && no_root.segment_analysis->roots==0 && no_root.status=="failed","no-root uncertainty lost");
 auto bad=parse_dos("<Noion>P=.1,I=0,[H]=1,DEL=H3;");
 bool rejected=false;try{(void)execute_dos(bad,options,catalog);}catch(const std::exception&){rejected=true;}
 check(rejected,"invalid DEL must not trigger fallback");
 auto uv=parse_dos("<Noion>V=2,U=0,[H]=1;");
 Request tv{1200,0,uv.elements,{"H"},false,2};
 auto tv_state=solve(tv,catalog);
 uv.internal_energy_kJ_kg=(tv_state.properties.enthalpy_J-tv_state.pressure_Pa*2)/1000;
 auto volume=execute_dos(uv,options,catalog);
 check(volume.segment_analysis && volume.segment_analysis->roots>=1 && volume.status=="partial","V,U local solution missing");
 auto entropy_p=parse_dos("<Noion>P=.1,S=0,[H]=1;");
 entropy_p.entropy_kJ_kg_K=solve(Request{1200,100000,entropy_p.elements,{"H"}},catalog).properties.entropy_J_per_K/1000;
 const auto ps=execute_dos(entropy_p,options,catalog);
 check(ps.status=="partial" && ps.segment_analysis,"P,S segment search missing");
 check(ps.segment_analysis->plan.points[0].input.mode==SegmentMode::ps && std::abs(ps.segment_analysis->plan.points[0].input.target_entropy_J_per_K-1000*entropy_p.entropy_kJ_kg_K)<1e-8,"P,S units or mode wrong");
 bool ps_root=false;double ps_residual=0;for(const auto& a:ps.segment_analysis->points[0].segments)if(a.ps && std::abs(a.ps->tp_result.temperature_K-1200)<.01){ps_root=true;ps_residual=a.ps->entropy_residual_J_per_K;}
 check(ps_root && dos_report(ps).find("Локальное решение")!=std::string::npos,"P,S local root not reported");
 const auto residual_after_root=[](const std::string& report) {const auto root=report.find("Локальное решение: T = ");if(root==std::string::npos)throw std::runtime_error("local root text missing");const std::string label="Невязка энтропии, Дж/(кг K) = ";const auto pos=report.find(label,root);if(pos==std::string::npos)throw std::runtime_error("local entropy residual missing");return std::stod(report.substr(pos+label.size()));};
 check(std::abs(residual_after_root(dos_report(ps))-ps_residual)<1e-8,"P,S local entropy residual wrong");
 const auto ps_custom=execute_dos(entropy_p,options,catalog,custom);
 check(!ps_custom.segment_analysis && calls==0 && ps_custom.status=="failed","P,S custom solver bypassed");
 auto entropy_explicit=options;entropy_explicit.candidates={"H"};
 const auto ps_manual=execute_dos(entropy_p,entropy_explicit,catalog);
 check(!ps_manual.segment_analysis && ps_manual.status=="complete","P,S manual candidates overridden");
 auto fixed_catalog=catalog;fixed_catalog.push_back({"H3",{0,3,0,0},false,{interval(500,1500)},false,0,"fixture"});fixed_catalog.push_back({"H4",{0,4,0,0},false,{interval(500,1000)},false,0,"fixture"});
 auto fixed_ps_job=parse_dos("<Noion>P=.1,S=0,[H]=1,FIX=H2-.1,DEL=H3;");
 Request fixed_reference{800,100000,fixed_ps_job.elements,{"H","H4"}};fixed_reference.fixed_species={{"H2",.1}};
 fixed_ps_job.entropy_kJ_kg_K=solve(fixed_reference,fixed_catalog).properties.entropy_J_per_K/1000;
 const auto fixed_ps=execute_dos(fixed_ps_job,options,fixed_catalog);
 check(bool(fixed_ps.segment_analysis),"P,S FIX/DEL analysis missing");
 bool fixed_root=false;for(const auto& a:fixed_ps.segment_analysis->points[0].segments)if(a.ps){const auto& amounts=a.ps->tp_result.amounts;fixed_root|=std::any_of(amounts.begin(),amounts.end(),[](const Amount& x){return x.name=="H2" && x.moles==.1;}) && std::none_of(amounts.begin(),amounts.end(),[](const Amount& x){return x.name=="H3";});}
 check(fixed_root,"P,S FIX/DEL not preserved");
 auto entropy_v=parse_dos("<Noion>V=2,S=0,[H]=1;");
 entropy_v.entropy_kJ_kg_K=solve(Request{1200,0,entropy_v.elements,{"H"},false,2},catalog).properties.entropy_J_per_K/1000;
 const auto vs=execute_dos(entropy_v,options,catalog);
 check(vs.status=="partial" && vs.segment_analysis,"V,S segment search missing");
 check(vs.segment_analysis->plan.points[0].input.mode==SegmentMode::vs && std::abs(vs.segment_analysis->plan.points[0].input.target_entropy_J_per_K-1000*entropy_v.entropy_kJ_kg_K)<1e-8,"V,S units or mode wrong");
 bool vs_root=false;double vs_residual=0;for(const auto& a:vs.segment_analysis->points[0].segments)if(a.vs && std::abs(a.vs->tv_result.temperature_K-1200)<.01){vs_root=true;vs_residual=a.vs->entropy_residual_J_per_K;}
 check(vs_root && dos_report(vs).find("Локальное решение")!=std::string::npos,"V,S local root not reported");
 check(std::abs(residual_after_root(dos_report(vs))-vs_residual)<1e-8,"V,S local entropy residual wrong");
 const auto entropy_boundary=solve(Request{1000,100000,entropy_p.elements,{"H","H2"}},catalog).properties.entropy_J_per_K/1000;
 entropy_p.entropy_kJ_kg_K=entropy_boundary;const auto ps_boundary=execute_dos(entropy_p,options,catalog);
 check(bool(ps_boundary.segment_analysis),"P,S boundary analysis missing");
 bool ps_exact=false;for(const auto& a:ps_boundary.segment_analysis->points[0].boundaries)if(a.state && a.state->temperature_K==1000 && a.status==SegmentAttemptStatus::root)ps_exact=true;
 check(ps_exact && dos_report(ps_boundary).find("Невязка энтропии")!=std::string::npos,"P,S boundary missing");
 entropy_v.entropy_kJ_kg_K=solve(Request{1000,0,entropy_v.elements,{"H","H2"},false,2},catalog).properties.entropy_J_per_K/1000;
 const auto vs_boundary=execute_dos(entropy_v,options,catalog);
 check(bool(vs_boundary.segment_analysis),"V,S boundary analysis missing");
 bool vs_exact=false;for(const auto& a:vs_boundary.segment_analysis->points[0].boundaries)if(a.state && a.state->temperature_K==1000 && a.status==SegmentAttemptStatus::root)vs_exact=true;
 check(vs_exact && dos_report(vs_boundary).find("Невязка энтропии")!=std::string::npos,"V,S boundary missing");
 check(dos_json(vs_boundary).find("\"entropy_residual_J_per_K\"")!=std::string::npos,"V,S boundary entropy JSON missing");
 entropy_p.entropy_kJ_kg_K=1e12;const auto ps_none=execute_dos(entropy_p,options,catalog);
 check(ps_none.segment_analysis && ps_none.segment_analysis->roots==0 && ps_none.status=="failed","P,S no-root status wrong");
 auto carbon=interval(500,1500),carbon2=interval(500,1000);
 const std::vector<Species> mixture{{"C",{1,0,0,0},false,{carbon},false,0,"fixture"},
  {"C2",{2,0,0,0},false,{carbon2},false,0,"fixture"},{"N",{0,0,0,1},false,{carbon},false,0,"fixture"}};
 auto series=parse_dos("<Noion>P=.1,I=1500,(N0%C1),(N1%N1),N0=100,0,N1=0,100;");
 auto mixed=execute_dos(series,options,mixture);
 check(mixed.points.size()==2 && mixed.points[1].output && mixed.segment_analysis && mixed.segment_analysis->plan.points.size()==1 && mixed.segment_analysis->plan.points[0].input.index==0,"ordinary series point lost");
 auto entropy_series=parse_dos("<Noion>P=.1,S=0,(N0%C1),(N1%N1),N0=100,0,N1=0,100;");
 entropy_series.entropy_kJ_kg_K=solve(Request{900,100000,*entropy_series.composition_points[1].elements,{"N"}},mixture).properties.entropy_J_per_K/1000;
 const auto entropy_mixed=execute_dos(entropy_series,options,mixture);
 check(entropy_mixed.points.size()==2 && entropy_mixed.points[1].ps_result && entropy_mixed.segment_analysis && entropy_mixed.segment_analysis->plan.points[0].input.index==0,"P,S series lost ordinary result or index");
 auto oversized=mixture;
 while(oversized.size()<=4096){Species padding=mixture[0];padding.synthetic=true;padding.name="padding"+std::to_string(oversized.size());oversized.push_back(std::move(padding));}
 auto stopped=execute_dos(series,options,oversized);
 check(stopped.points.size()==2 && stopped.points[1].output && !stopped.segment_analysis && stopped.status=="partial","planning failure lost successful point");
 check(stopped.points[0].error.find("предупреждениях")!=std::string::npos && stopped.warnings.back().find("не завершён")!=std::string::npos,"planning failure hidden");
 auto malformed=mixture;malformed[1].name=std::string("\xc0\x80",2);
 auto bad_text=execute_dos(series,options,malformed);
 check(bad_text.points.size()==2 && bad_text.points[1].output && !bad_text.segment_analysis && bad_text.status=="partial","serialization failure lost successful point");
 check(bad_text.warnings.back().find("Invalid UTF-8")!=std::string::npos,"serialization failure hidden");
}
}
int main(){try{run();std::cout<<"segment DOS checks passed\n";}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}return 0;}
