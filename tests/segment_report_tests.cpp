#include "segment_report.hpp"
#include "json_test.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* s){if(!v)throw std::runtime_error(s);}
template<class F> void reject(F f){bool rejected=false;try{f();}catch(const std::exception&){rejected=true;}check(rejected,"bad report accepted");}
void run(){
 Interval cp{500,1000,{}};cp.coefficients[2]=2.5;
 Interval cp2{1000,1500,{}};cp2.coefficients[2]=2.5;cp2.coefficients[7]=-1250;
 std::vector<Species> catalog{{"H",{0,1,0,0},false,{cp,cp2},false,0,"fixture"},{"H2",{0,2,0,0},false,{cp},false,0,"fixture"}};
 SegmentPointInput p;p.index=7;p.pressure_Pa=standard_pressure;p.element_moles[1]=1;p.target_energy_J=2.5*gas_constant*800;p.coordinates={{"P",.1}};
 SegmentExecutionLimits limits;limits.max_results=1;auto e=execute_segment_search({p},500,1500,catalog,limits);
 check(e.roots==1,"fixture has no root");e.stop_reason+=" \"quote\"\n\\";
 const auto text=segment_report_json(e);auto j=parse(text);const auto& obj=j.object;
 check(obj.at("unverified").type=='t',"global uncertainty lost");check(obj.at("stop_reason").text==e.stop_reason,"stop reason escaped incorrectly");
 const auto& point=obj.at("points").array.at(0).object;check(point.at("index").number==7 && point.at("coordinates").array[0].object.at("name").text=="P","point context lost");
 for(const auto& boundary:point.at("boundaries").array)check(boundary.object.at("coverage").object.at("unverified").type=='t',"boundary marked verified");
 const auto& segments=point.at("segments").array;check(segments[0].object.at("status").text=="root","root not reported");check(segments[1].object.at("status").text=="unverified","stopped interval marked searched");
 const auto& unavailable=segments[1].object.at("coverage").object.at("free_unavailable").array;check(unavailable.size()==1 && unavailable[0].object.at("name").text=="H2","missing species not reported");
 check(std::abs(segments[0].object.at("result").object.at("state").object.at("temperature_K").number-e.points[0].segments[0].hp->tp_result.temperature_K)<1e-10,"root lost");
 check(segment_report_json(e,text.size())==text,"exact output limit rejected");reject([&]{(void)segment_report_json(e,text.size()-1);});
 auto bad=e;bad.roots=0;reject([&]{(void)segment_report_json(bad);});bad=e;bad.points[0].segments[1].status=SegmentAttemptStatus::root;reject([&]{(void)segment_report_json(bad);});
 bad=e;bad.plan.points[0].boundaries[0].coverage.unverified=false;reject([&]{(void)segment_report_json(bad);});
 bad=e;bad.plan.points[0].segments[0].coverage.free_available.push_back(999);reject([&]{(void)segment_report_json(bad);});
 bad=e;bad.points[0].segments[0].hp->tp_result.temperature_K=std::numeric_limits<double>::quiet_NaN();reject([&]{(void)segment_report_json(bad);});
 bad=e;bad.stop_reason=std::string("\xc0\x80",2);reject([&]{(void)segment_report_json(bad);});
 bad=e;bad.stop_reason=std::string("\xe2\x82",2);reject([&]{(void)segment_report_json(bad);});
 bad=e;bad.stop_reason="\xd0\x9f\xd1\x80\xd0\xbe\xd0\xb2\xd0\xb5\xd1\x80\xd0\xba\xd0\xb0";const auto russian=segment_report_json(bad);check(parse(russian).object.at("stop_reason").text==bad.stop_reason,"UTF-8 changed");check(segment_report_json(bad,russian.size())==russian,"UTF-8 exact byte limit failed");reject([&]{(void)segment_report_json(bad,russian.size()-1);});
 auto truncated=catalog;truncated[1].condensed=true;limits.max_probes=1;limits.max_results=256;auto no_root=execute_segment_search({p},500,1500,truncated,limits);check(no_root.roots==0,"no root fixture failed");const auto no_root_json=parse(segment_report_json(no_root));check(no_root_json.object.at("warning").text.find("catalog can be incomplete")!=std::string::npos,"missing catalog warning");const auto& absent=no_root_json.object.at("points").array[0].object.at("segments").array[1].object.at("coverage").object.at("free_unavailable").array;check(absent.size()==1 && absent[0].object.at("condensed").type=='t',"unavailable condensed phase lost");
 limits={};limits.max_results=1;
 SegmentPointInput u=p;u.mode=SegmentMode::uv;u.pressure_Pa=0;u.volume_m3=.1;u.target_energy_J=1.5*gas_constant*800;
 const auto ue=execute_segment_search({u},500,1500,catalog,limits);check(ue.roots==1,"UV fixture failed");auto uj=parse(segment_report_json(ue));check(uj.object.at("points").array[0].object.at("segments").array[0].object.at("result").object.count("target_internal_energy_J")==1,"UV target lost");
 auto marked=ue;marked.points[0].segments[0].uv->tv_result.gas_only_condensed_volume_ignored=true;
 const auto marked_json=parse(segment_report_json(marked));
 check(marked_json.object.at("points").array[0].object.at("segments").array[0].object.at("result").object.at("state").object.at("volume_model").text=="gas_only_condensed_volume_ignored","UV volume model lost");
 Interval continuous=cp2;continuous.coefficients[7]=0;
 std::vector<Species> boundary_catalog{{"H",{0,1,0,0},false,{cp,continuous},false,0,"fixture"}};
 SegmentPointInput exact=p;exact.target_energy_J=2.5*gas_constant*1000;
 auto boundary_result=execute_segment_search({exact},500,1500,boundary_catalog);
 const auto boundary_json=parse(segment_report_json(boundary_result));
 const auto& middle=boundary_json.object.at("points").array[0].object.at("boundaries").array[1].object;
 check(middle.at("status").text=="root" && std::abs(middle.at("result").object.at("state").object.at("temperature_K").number-1000)<1e-12,"boundary root lost in JSON");
 check(middle.at("reason").text.find("duplicate")!=std::string::npos && boundary_json.object.at("unverified").type=='t',"boundary uncertainty lost");
 auto malformed=boundary_result;malformed.points[0].boundaries[1].state.reset();reject([&]{(void)segment_report_json(malformed);});
 malformed=boundary_result;malformed.points[0].boundaries[1].state->temperature_K=999;reject([&]{(void)segment_report_json(malformed);});
 malformed=boundary_result;malformed.points[0].boundaries[1].residual_J=std::numeric_limits<double>::quiet_NaN();reject([&]{(void)segment_report_json(malformed);});
 SegmentPointInput entropy_point=p;entropy_point.mode=SegmentMode::ps;
 entropy_point.target_entropy_J_per_K=solve(Request{1000,standard_pressure,p.element_moles,{"H"}},boundary_catalog).properties.entropy_J_per_K;
 auto entropy_result=execute_segment_search({entropy_point},500,1500,boundary_catalog);
 const auto entropy_json=parse(segment_report_json(entropy_result));
 const auto& entropy_boundary=entropy_json.object.at("points").array[0].object.at("boundaries").array[1].object;
 check(entropy_json.object.at("points").array[0].object.at("mode").text=="ps" && entropy_boundary.at("status").text=="root","PS boundary JSON missing");
 check(entropy_boundary.at("result").object.count("entropy_residual_J_per_K")==1 && entropy_boundary.at("result").object.count("energy_residual_J")==0,"PS entropy units lost");
 bool ps_interval=false;for(const auto& item:entropy_json.object.at("points").array[0].object.at("segments").array)if(item.object.at("status").text=="root"){const auto& r=item.object.at("result").object;for(const auto& warning:r.at("warnings").array)ps_interval|=r.count("target_entropy_J_per_K") && warning.text.find("reference")!=std::string::npos;}
 check(ps_interval,"PS interval result or reference warning missing");
 malformed=entropy_result;malformed.points[0].boundaries[1].entropy_scale_J_per_K=-1;reject([&]{(void)segment_report_json(malformed);});
 entropy_point.mode=SegmentMode::vs;entropy_point.pressure_Pa=0;entropy_point.volume_m3=.1;
 entropy_point.target_entropy_J_per_K=solve(Request{1000,0,p.element_moles,{"H"},false,.1},boundary_catalog).properties.entropy_J_per_K;
 const auto volume_entropy=execute_segment_search({entropy_point},500,1500,boundary_catalog);
 const auto volume_json=parse(segment_report_json(volume_entropy));
 const auto& volume_boundary=volume_json.object.at("points").array[0].object.at("boundaries").array[1].object;
 check(volume_json.object.at("points").array[0].object.at("mode").text=="vs" && volume_boundary.at("status").text=="root","VS boundary JSON missing");
 check(volume_boundary.at("result").object.count("entropy_residual_J_per_K")==1 && volume_boundary.at("result").object.count("energy_residual_J")==0,"VS entropy units lost");
 bool vs_interval=false;for(const auto& item:volume_json.object.at("points").array[0].object.at("segments").array)if(item.object.at("status").text=="root"){const auto& r=item.object.at("result").object;for(const auto& warning:r.at("warnings").array)vs_interval|=r.count("target_entropy_J_per_K") && warning.text.find("reference")!=std::string::npos;}
 check(vs_interval,"VS interval result or reference warning missing");
}
}
int main(){try{run();std::cout<<"segment report checks passed\n";}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}return 0;}
