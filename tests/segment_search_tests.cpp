#include "segment_search.hpp"
#include "calculation_budget.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;

namespace {
void require(bool condition,const char* message) { if(!condition) throw std::runtime_error(message); }
template<class F> void reject(F&& f,const char* message) { try { f(); } catch(const std::runtime_error&) { return; } throw std::runtime_error(message); }
Interval range(double lo,double hi,double h_shift=0) {
    Interval result{lo,hi,{}}; result.coefficients[2]=2.5; result.coefficients[7]=h_shift; return result;
}
std::vector<Species> fixture() {
    // H has a discontinuity at 1000 K: H/R = 2.5*T below and
    // 2.5*T-1250 above. H=2.5*R*800 has roots 800 and 1300 K,
    // but the planner must never claim that either root was calculated.
    return {{"H",{0,1,0,0},false,{range(500,1000),range(1000,1500,-1250)},false,0,"fixture"},
            {"H2",{0,2,0,0},false,{range(700,1300)},false,0,"fixture"},
            {"H+",{0,1,0,0},false,{range(500,1500)},false,0,"fixture",1},
            {"e-",{},false,{range(500,1500)},false,0,"fixture",-1},
            {"H(cr)",{0,1,0,0},true,{range(500,900)},false,0,"fixture"},
            {"O2",{0,0,2,0},false,{range(500,1500)},false,0,"fixture"}};
}
SegmentPointInput point(std::size_t index=0) {
    SegmentPointInput p; p.index=index; p.pressure_Pa=standard_pressure;
    p.target_energy_J=2.5*gas_constant*800; p.element_moles[1]=1; return p;
}
std::size_t species_id(const SegmentPointPlan& p,const std::string& name) {
    for(std::size_t i=0;i<p.species.size();++i) if(p.species[i].name==name) return i;
    throw std::runtime_error("species missing: "+name);
}
bool has(const std::vector<std::size_t>& v,std::size_t id) { return std::find(v.begin(),v.end(),id)!=v.end(); }
const TemperatureBoundary& boundary(const SegmentPointPlan& p,double t) {
    for(const auto& b:p.boundaries) if(b.temperature_K==t)return b;
    throw std::runtime_error("boundary missing");
}
const TemperatureSegment& segment(const SegmentPointPlan& p,double lo,double hi) {
    for(const auto& s:p.segments)if(s.lower_K==lo && s.upper_K==hi)return s;
    throw std::runtime_error("segment missing");
}
void check_unverified(const SegmentPointPlan& p) {
    for(const auto& s:p.segments) {
        require(s.coverage.unverified,"segment claimed verified");
        if(s.coverage.reason.empty() || s.has_search_interval)
            require(s.lower_K<s.first_interior_K && s.first_interior_K<=s.last_interior_K && s.last_interior_K<s.upper_K,"segment endpoints are not interior");
    }
    for(const auto& b:p.boundaries)require(b.coverage.unverified,"boundary claimed verified");
}
void discontinuity_and_boundaries() {
    const auto plan=plan_temperature_segments({point()},500,1500,fixture());
    require(plan.unverified && plan.points.size()==1,"invalid plan status or point count");
    const auto& p=plan.points[0]; check_unverified(p);
    require(p.segments.size()==5 && p.boundaries.size()==6,"missing interval or phase boundaries");
    auto h=species_id(p,"H"), h2=species_id(p,"H2"), solid=species_id(p,"H(cr)");
    require(p.species[h].intervals_K.size()==2,"discontinuous NASA ranges were merged");
    require(has(segment(p,700,900).coverage.free_available,h2),"H2 should cover lower interval");
    require(has(segment(p,500,700).coverage.free_unavailable,h2),"H2 gap lost");
    require(has(boundary(p,700).coverage.free_available,h2),"H2 lower exact boundary missing");
    require(has(boundary(p,1300).coverage.free_available,h2),"H2 upper exact boundary missing");
    require(has(boundary(p,900).coverage.free_available,solid),"solid exact phase boundary missing");
    require(has(segment(p,900,1000).coverage.free_unavailable,solid),"solid missing after phase boundary");
    require(has(boundary(p,1000).coverage.free_available,h),"jump boundary missing H");
    require(has(segment(p,900,1000).coverage.free_available,h) && has(segment(p,1000,1300).coverage.free_available,h),"jump split dropped H");
    require(std::abs(2.5*800 - (2.5*1300-1250))<1e-12,"bad analytical two-root fixture");

    auto manual=point();
    manual.additional_boundaries_K={350,700,750,750,1600};
    const auto extra=plan_temperature_segments({manual},500,1500,fixture());
    const auto& split=extra.points.at(0);
    require(split.species.size()==p.species.size() && split.boundaries.size()==p.boundaries.size()+1,
            "additional catalog endpoints changed species, duplicated edges or extended the domain");
    require(has(boundary(split,750).coverage.free_available,h2),"manual domain endpoint missing");
    SegmentPlannerLimits limited;
    limited.max_segments_per_point=p.segments.size();
    reject([&]{(void)plan_temperature_segments({manual},500,1500,fixture(),limited);},"unbudgeted manual split");
    manual.additional_boundaries_K={std::numeric_limits<double>::quiet_NaN()};
    require(!plan_temperature_segments({manual},500,1500,fixture()).points.at(0).error.empty(),
            "non-finite manual boundary accepted");
}
void representability() {
    const double upper=std::nextafter(1000.0,std::numeric_limits<double>::infinity());
    const std::vector<Species> data={{"H",{0,1,0,0},false,{range(500,1000),range(upper,1500)},false,0,"fixture"}};
    const auto plan=plan_temperature_segments({point()},500,1500,data);
    const auto& narrow=segment(plan.points[0],1000,upper);
    require(!narrow.has_search_interval && narrow.coverage.unverified && !narrow.coverage.reason.empty(),"unrepresentable interval silently treated as searchable");
    (void)boundary(plan.points[0],1000);(void)boundary(plan.points[0],upper);
}
void fixed_ions_and_uv() {
    auto in=point();in.ionized=true;in.fixed_species={{"H+",.1},{"e-",.1}};in.excluded_species={"H2"};
    const auto plan=plan_temperature_segments({in},500,1500,fixture()); const auto& p=plan.points[0]; check_unverified(p);
    require(std::abs(p.remaining_moles[1]-.9)<1e-12,"fixed ion not subtracted from balance");
    require(std::none_of(p.species.begin(),p.species.end(),[](const auto& s){return s.name=="H2";}),"DEL species present");
    for(const auto& name:{"H+","e-"}) {
        auto id=species_id(p,name); require(p.species[id].fixed && p.species[id].fixed_moles==.1,"FIX metadata lost");
        require(has(segment(p,500,900).coverage.fixed_available,id),"FIX coverage lost");
        require(!has(segment(p,500,900).coverage.free_available,id),"FIX also free");
    }
    auto prohibited=point();prohibited.fixed_species={{"H2",0}};
    const auto zero=plan_temperature_segments({prohibited},500,1500,fixture()).points[0];
    require(zero.error.empty(),"zero FIX exclusion rejected");
    const auto zid=species_id(zero,"H2");
    require(zero.species[zid].fixed && zero.species[zid].fixed_moles==0,"zero FIX metadata lost");
    require(!has(segment(zero,700,900).coverage.free_available,zid),"zero FIX admitted as free species");
    require(zero.remaining_moles[1]==1,"zero FIX changed element balance");
    auto short_fixed=point();short_fixed.fixed_species={{"H2",.1}};
    const auto short_plan=plan_temperature_segments({short_fixed},500,1500,fixture()).points[0];
    const auto short_id=species_id(short_plan,"H2");
    require(has(segment(short_plan,500,700).coverage.fixed_unavailable,short_id),"missing FIX interval not reported");
    require(has(segment(short_plan,700,900).coverage.fixed_available,short_id),"covered FIX interval missing");
    require(!segment(short_plan,500,700).coverage.reason.empty(),"missing FIX interval has no diagnostic");
    auto conflict=point();conflict.fixed_species={{"H2",.1}};conflict.excluded_species={"H2"};
    require(!plan_temperature_segments({conflict},500,1500,fixture()).points[0].error.empty(),"FIX/DEL conflict accepted");
    auto no_ion=point();no_ion.fixed_species={{"H+",.1}};
    require(!plan_temperature_segments({no_ion},500,1500,fixture()).points[0].error.empty(),"charged FIX without ion mode accepted");
    auto uv=point();uv.mode=SegmentMode::uv;uv.pressure_Pa=0;uv.volume_m3=.1;
    const auto u=plan_temperature_segments({uv},500,1500,fixture()).points[0];
    auto solid=species_id(u,"H(cr)"); require(u.species[solid].condensed,"UV omitted possible condensed species");
    require(has(segment(u,500,700).coverage.free_available,solid),"UV solid coverage lost");
    check_unverified(u);
}
void fixed_condensate_phases() {
    const auto na=*element_index("Na"),ar=*element_index("Ar");
    auto in=point();in.element_moles={};in.element_moles[na]=1;in.element_moles[ar]=5;
    in.fixed_species={{"Na(cr)",.25}};
    in.fixed_condensates={{"Na(cr)",{"Na(cr)","Na(L)"}}};
    std::vector<Species> data;
    for(const char* name:{"Na","Ar","Na(cr)","Na(L)"})data.push_back(find_species(nasa_species(),name));
    const auto plan=plan_temperature_segments({in},300,600,data);
    const auto& p=plan.points.at(0);
    require(p.error.empty() && p.remaining_moles[na]==.75 && p.remaining_moles[ar]==5,"FIX phase balance counted incorrectly");
    const auto solid=species_id(p,"Na(cr)"),liquid=species_id(p,"Na(L)");
    const auto& cold=segment(p,300,371.01).coverage;
    const auto& hot=segment(p,371.01,600).coverage;
    const auto& join=boundary(p,371.01).coverage;
    require(cold.fixed_available==std::vector<std::size_t>{solid} && hot.fixed_available==std::vector<std::size_t>{liquid},
            "FIX did not switch phase at the melting point");
    require(join.fixed_available.empty() && has(join.fixed_unavailable,solid) && join.reason.find("ambiguous")!=std::string::npos,
            "ambiguous FIX phase selected at the melting point");
    for(const auto* coverage:{&cold,&join,&hot})for(auto id:{solid,liquid})
        require(!has(coverage->free_available,id) && !has(coverage->free_unavailable,id),"FIX phase also listed as free");
    data.back().atoms[na]=2;
    require(!plan_temperature_segments({in},300,600,data).points.at(0).error.empty(),"FIX phases with different compositions accepted");
}
void neutral_ion_segment_coverage() {
    auto in=point();in.element_moles={};in.element_moles[*element_index("He")]=1;in.ionized=true;
    std::vector<Species> data;
    const auto& source=nasa_species();
    for(const char* name:{"He","He+","e-"})data.push_back(find_species(source,name));
    const auto plan=plan_temperature_segments({in},298.15,301.,data);
    require(plan.points.size()==1 && plan.points[0].error.empty(),"noble segment plan failed");
    const auto& p=plan.points[0];
    require(segment(p,298.15,300.).coverage.reason.find("no covered neutral carrier")!=std::string::npos,"segment accepted ion-only noble gas");
    require(boundary(p,300.).coverage.reason.find("no covered neutral carrier")==std::string::npos,"segment rejected covered neutral boundary");
    auto fixed=in;fixed.fixed_species={{"He",.1}};
    const auto fixed_plan=plan_temperature_segments({fixed},300.,301.,data);
    require(fixed_plan.points[0].error.empty() && boundary(fixed_plan.points[0],300.).coverage.reason.find("no covered neutral carrier")==std::string::npos,"segment partial FIX rejected");
}
void series_and_zirconium() {
    auto a=point(17);a.coordinates={{"I",10}};auto b=point(29);b.coordinates={{"I",20}};b.element_moles={};b.element_moles[2]=2;
    const auto plan=plan_temperature_segments({a,b},500,1500,fixture());
    require(plan.points.size()==2 && plan.points[0].input.index==17 && plan.points[1].input.index==29,"series order or coordinates lost");
    require(plan.points[1].input.coordinates==b.coordinates,"series coordinate changed");
    species_id(plan.points[0],"H"); species_id(plan.points[1],"O2");
    require(std::none_of(plan.points[1].species.begin(),plan.points[1].species.end(),[](const auto& s){return s.name=="H";}),"series candidate set shared incorrectly");
    auto bad=a;bad.index=31;bad.input_error="composition unavailable";
    const auto partial=plan_temperature_segments({bad,b},500,1500,fixture());
    require(partial.points.size()==2 && partial.points[0].error==bad.input_error,"series error lost");
    require(partial.points[0].segments.empty() && partial.points[1].error.empty() && !partial.points[1].segments.empty(),"bad point destroyed valid series neighbor");
    auto z=point();z.element_moles={};z.element_moles[*element_index("Zr")]=.1;z.element_moles[*element_index("O")]=2;
    const auto zp=plan_temperature_segments({z},1500,4000,nasa_species()).points[0];
    species_id(zp,"ZrO2(II)");species_id(zp,"ZrO2(L)");check_unverified(zp);
    require(zp.segments.size()>1,"Zr/O phase transitions omitted");
}
void point_ranges() {
    auto cool=point(7),hot=point(9),full=point(11);
    cool.temperature_range_K=std::array<double,2>{550,900};
    hot.temperature_range_K=std::array<double,2>{1000,1450};
    const auto plan=plan_temperature_segments({hot,cool,full},500,1500,fixture());
    require(plan.minimum_K==500 && plan.maximum_K==1500,"outer segment bounds changed");
    const auto& a=plan.points.at(0);const auto& b=plan.points.at(1);
    require(a.input.index==9 && a.boundaries.front().temperature_K==1000 &&
            a.boundaries.back().temperature_K==1450 && a.segments.size()==2,"hot range leaked into another interval");
    require(b.input.index==7 && b.boundaries.front().temperature_K==550 &&
            b.boundaries.back().temperature_K==900 && b.segments.size()==2,"cool range lost");
    require(plan.points[2].boundaries.front().temperature_K==500 &&
            plan.points[2].boundaries.back().temperature_K==1500,"default range inherited a neighbor's bounds");
    for(const auto bounds:std::vector<std::array<double,2>>{{499,700},{600,1501},{800,800},{950,700},
            {std::numeric_limits<double>::quiet_NaN(),900},{600,std::numeric_limits<double>::infinity()}}) {
        cool.temperature_range_K=bounds;
        const auto bad=plan_temperature_segments({cool,hot},500,1500,fixture());
        require(!bad.points[0].error.empty() && bad.points[0].boundaries.empty() &&
                bad.points[1].error.empty() && bad.points[1].segments.size()==2,"bad local range affected valid point");
    }
}
void invalid_limits_and_cancel() {
    const auto data=fixture(); auto in=point();
    reject([&]{plan_temperature_segments({in},1000,500,data);},"reversed bounds accepted");
    reject([&]{plan_temperature_segments({in},500,std::numeric_limits<double>::quiet_NaN(),data);},"NaN bound accepted");
    auto invalid=in;invalid.pressure_Pa=0;
    require(!plan_temperature_segments({invalid},500,1500,data).points[0].error.empty(),"invalid HP pressure accepted");
    invalid=in;invalid.fixed_species={{"H",-1}};
    require(!plan_temperature_segments({invalid},500,1500,data).points[0].error.empty(),"negative fixed amount accepted");
    invalid=in;invalid.fixed_species={{"H",2}};
    require(!plan_temperature_segments({invalid},500,1500,data).points[0].error.empty(),"excess fixed amount accepted");
    SegmentPlannerLimits limits;limits.max_points=1;
    auto second=in;second.index=1;
    reject([&]{plan_temperature_segments({in,second},500,1500,data,limits);},"point limit ignored");
    limits={};limits.max_segments_per_point=1;reject([&]{plan_temperature_segments({in},500,1500,data,limits);},"segment limit ignored");
    limits={};limits.max_total_references=1;reject([&]{plan_temperature_segments({in},500,1500,data,limits);},"reference limit ignored");
    limits={};limits.max_species_per_point=1;reject([&]{plan_temperature_segments({in},500,1500,data,limits);},"species limit ignored");
    limits={};limits.max_estimated_bytes=16;reject([&]{plan_temperature_segments({in},500,1500,data,limits);},"memory estimate limit ignored");
    limits={};limits.max_catalog_species=1;reject([&]{plan_temperature_segments({in},500,1500,data,limits);},"catalog limit ignored");
    // A single record cannot bypass the interval scan budget. Assert the
    // diagnostic as well as failure, so an unrelated invalid point cannot pass.
    auto many_intervals=data;
    many_intervals[0].intervals.push_back(range(600,1200));
    limits={};limits.max_intervals_per_species=2;
    bool intervals_limited=false;
    try {(void)plan_temperature_segments({in},500,1500,many_intervals,limits);}
    catch(const std::runtime_error& e){intervals_limited=std::string(e.what()).find("interval-per-species limit")!=std::string::npos;}
    require(intervals_limited,"interval-per-species limit or diagnostic missing");
    // These oxygen species are incompatible with an H-only input. Their
    // short names alone fit in the budget; catalog map nodes must count too.
    std::vector<Species> short_catalog;
    for(int i=0;i<80;++i)short_catalog.push_back({"X"+std::to_string(i),{0,0,1,0},false,{range(500,1500)},false,0,"fixture"});
    short_catalog.push_back(data[0]);
    // Duplicate at the end proves the memory limit fires while building the
    // catalog: without node accounting this error would be reached first.
    short_catalog.push_back(short_catalog.front());
    bool duplicate_seen=false;
    try {(void)plan_temperature_segments({in},500,1500,short_catalog);}
    catch(const std::runtime_error& e){duplicate_seen=std::string(e.what()).find("duplicate segment catalog")!=std::string::npos;}
    require(duplicate_seen,"short-name fixture does not reach duplicate sentinel");
    limits={};limits.max_estimated_bytes=512;
    bool memory_limited=false;
    try {(void)plan_temperature_segments({in},500,1500,short_catalog,limits);}
    catch(const std::runtime_error& e){const std::string message=e.what();memory_limited=message.find("structural budget")!=std::string::npos || message.find("metadata budget")!=std::string::npos;}
    require(memory_limited,"short-name catalog memory budget or diagnostic missing");
    CalculationBudget budget;budget.cancel();bool cancelled=false;
    try { (void)plan_temperature_segments({in},500,1500,data,{},&budget); }
    catch(const CalculationCancelled& e) { cancelled=e.reason()==CalculationCancelled::Reason::cancelled; }
    require(cancelled,"cancellation was lost or converted into a normal failure");
    const auto start=CalculationBudget::Clock::now();int calls=0;
    CalculationBudget timed(start+std::chrono::seconds(1),[&]{return ++calls<3?start:start+std::chrono::seconds(2);});
    bool deadline=false;try {(void)plan_temperature_segments({in},500,1500,data,{},&timed);}
    catch(const CalculationCancelled& e){deadline=e.reason()==CalculationCancelled::Reason::deadline;}
    require(deadline,"deadline was lost or converted into a normal failure");
}
}
int main() {
    try {discontinuity_and_boundaries();representability();fixed_ions_and_uv();fixed_condensate_phases();neutral_ion_segment_coverage();series_and_zirconium();point_ranges();invalid_limits_and_cancel();}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
    return 0;
}
