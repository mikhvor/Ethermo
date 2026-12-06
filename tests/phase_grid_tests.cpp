#include "phase_grid.hpp"
#include "grid_view.hpp"
#include "command.hpp"
#include "dos_report.hpp"
#include "json_test.hpp"
#include "test_sandbox.hpp"
#include <array>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace ethermo;
namespace gv = ethermo::grid_view;
void check(bool v, const char* message) { if (!v) throw std::runtime_error(message); }
void near(double a, double b, double atol, const char* message) { check(std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=atol, message); }
template<class F> void reject(F f, const char* message) { try { f(); } catch(const std::exception&) { return; } throw std::runtime_error(message); }
GridRequest base() {
    GridRequest r; r.component_a_atom_mol={0,0,2,0}; r.component_b_atom_mol={1,4,0,0};
    r.pressure_Pa=100000; r.candidates={"CH4","O2","H2","H","O","OH","H2O","CO","CO2","C(gr)"};
    r.x_start=.1; r.x_end=.9; r.x_count=9; r.t_start_K=1700; r.t_end_K=1900; r.t_count=3; return r;
}
void same(const Result& a, const Result& b) {
    check(comparable(parse(json(a)),parse(json(b))),"TP result differs from independent solve");
    check(a.max_kkt_residual<=1e-8,"KKT residual");
    check(a.iterations>0 && a.iterations<=1000,"iteration bounds");
}
int main() { try {
    const auto& data=nasa_species(); const auto r=base(); auto grid=calculate_binary_grid(r,data);
    check(grid.status=="complete" && grid.points.size()==27,"3x9 grid");
    check(grid.thermodynamic_data.kind=="NASA9_pinned" && grid.thermodynamic_data.revision=="2f79a647e85737742fb08a127da00d1ea1d069da" && grid.thermodynamic_data.upstream_sha256=="fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363" && grid.thermodynamic_data.standard_pressure_Pa==100000,"NASA provenance");
    auto copy=data; auto copied=calculate_binary_grid(r,copy); check(copied.thermodynamic_data.kind=="caller_supplied" && !copied.thermodynamic_data.revision && !copied.thermodynamic_data.upstream_sha256,"copied database must not claim NASA identity");
    const std::vector<std::string> provenance_args={"--binary-grid","--map-a","0,2,0,0","--map-b","0,2,0,0","--map-x-start","0","--map-x-end","0","--map-count","1","--grid-t-start","300","--grid-t-end","300","--grid-t-count","1","--pressure-pa","100000","--phase-threshold-mol","0","--candidates","H2"};
    auto verify_provenance=[&](const std::vector<Species>& input) {
        const auto out=execute_command(provenance_args,input); check(out.snapshot && out.grid,"grid provenance snapshot missing");
        const auto& typed=std::get<GridResult>(out.snapshot->result).thermodynamic_data;
        const auto j=parse(out.text).object.at("thermodynamic_data").object; const auto report=command_report(out);
        check(j.at("kind").text==typed.kind && report.find("Термодинамические данные: "+typed.kind)!=std::string::npos,"grid kind report/JSON mismatch");
        check(j.at("standard_pressure_Pa").number==typed.standard_pressure_Pa,"grid p0 JSON mismatch");
        const auto marker=report.find("Стандартное давление, Па = "); check(marker!=std::string::npos,"grid p0 report missing");
        near(std::stod(report.substr(marker+std::string("Стандартное давление, Па = ").size())),typed.standard_pressure_Pa,0,"grid p0 report mismatch");
        for(const auto& item : {std::make_pair("revision",typed.revision),std::make_pair("upstream_sha256",typed.upstream_sha256)}) {
            if(item.second) check(j.at(item.first).text==*item.second && report.find(*item.second)!=std::string::npos,"grid provenance value lost");
            else check(j.at(item.first).type=='n',"grid absent provenance JSON not null");
        }
        if(!typed.revision) check(report.find("Редакция: неизвестно")!=std::string::npos,"grid absent revision not labelled unknown");
        if(!typed.upstream_sha256) check(report.find("SHA-256 исходных данных: неизвестно")!=std::string::npos,"grid absent SHA not labelled unknown");
        check(report.find("Статус: ok")!=std::string::npos,"grid points lost");
    };
    verify_provenance(data); verify_provenance(copy);
    auto synthetic=data; synthetic[0].synthetic=true; synthetic[0].synthetic_g_rt=0; auto supplied=calculate_binary_grid(r,synthetic); check(supplied.thermodynamic_data.kind=="caller_supplied" && !supplied.thermodynamic_data.revision && !supplied.thermodynamic_data.upstream_sha256,"synthetic provenance");
    const double references[]={0,0,0,0,0,0,.0993670943881,.399096684070,.698786650737};
    for(unsigned ti=0;ti<3;++ti) {
        BinaryMapRequest row{r.component_a_atom_mol,r.component_b_atom_mol,1700.+ti*100.,r.pressure_Pa,r.candidates,r.x_start,r.x_end,r.x_count,r.phase_threshold_mol};
        auto oned=calculate_binary_map(row,data); check(oned.status=="complete", "1D row");
        for(unsigned xi=0;xi<9;++xi) {
            const auto& p=grid.points[ti*9+xi]; const auto& q=p.analysis; const auto& rowp=oned.points[xi];
            check(p.index==ti*9+xi && p.t_index==ti && p.x_index==xi && q.index==p.index,"t-major index");
            check(p.temperature_K==grid.temperature_axis_K[ti] && p.x==grid.x_axis[xi] && q.axis_value==p.x,"axis coordinates");
            check(q.tp_result && rowp.tp_result && q.error.empty(),"successful node");
            for(unsigned e=0;e<4;++e) {
                double expected=(1-p.x)*r.component_a_atom_mol[e]+p.x*r.component_b_atom_mol[e];
                near(q.element_moles[e],expected,1e-14,"node input balance");
                near(q.element_moles[e],rowp.element_moles[e],1e-14,"1D input balance");
                near(q.tp_result->element_residuals_mol[e],0,expected==0?1e-15:1e-9*expected,"CHON residual");
            }
            same(*q.tp_result,solve(Request{p.temperature_K,r.pressure_Pa,q.element_moles,r.candidates},data));
            same(*q.tp_result,*rowp.tp_result); near(q.gas_total_mol,rowp.gas_total_mol,1e-12,"gas total 1D");
            check(q.gas_species.size()==rowp.gas_species.size() && q.phases.size()==rowp.phases.size(),"phase/gas counts");
            for(size_t j=0;j<q.gas_species.size();++j) { check(q.gas_species[j].name==rowp.gas_species[j].name && q.gas_species[j].condensed==rowp.gas_species[j].condensed,"gas identity"); near(q.gas_species[j].moles,rowp.gas_species[j].moles,1e-10+1e-8*std::abs(rowp.gas_species[j].moles),"gas amount"); }
            for(size_t j=0;j<q.phases.size();++j) { check(q.phases[j].name==rowp.phases[j].name && q.phases[j].presence==rowp.phases[j].presence,"phase identity/status"); near(q.phases[j].amount_mol,rowp.phases[j].amount_mol,1e-10+1e-8*std::abs(rowp.phases[j].amount_mol),"phase amount"); }
            if(ti==1) near(q.phases.at(0).amount_mol,references[xi],xi<6?1e-8:2e-5,"Cantera shared-data graphite reference");
        }
    }
    check(grid.temperature_axis_K.front()==1700 && grid.temperature_axis_K.back()==1900 && grid.x_axis.front()==.1 && grid.x_axis.back()==.9,"exact endpoints");
    auto ends=r; ends.t_start_K=ends.t_end_K=1800; ends.t_count=1; ends.x_start=0; ends.x_end=1; ends.x_count=2;
    auto eg=calculate_binary_grid(ends,data); check(eg.points[0].analysis.phases.at(0).presence=="excluded_zero_balance" && eg.points[1].analysis.phases.at(0).presence=="present","endpoints phase semantics");
    auto automatic=r; automatic.candidates.clear(); automatic.component_a_atom_mol={0,0,2,0}; automatic.component_b_atom_mol={1,24,0,0};
    automatic.x_start=0; automatic.x_end=1; automatic.x_count=2; automatic.t_start_K=298; automatic.t_end_K=300; automatic.t_count=2;
    auto ag=calculate_binary_grid(automatic,data); auto av=gv::make_view(ag,"C(gr)");
    check(av.error.empty() && av.nodes.size()==4,"automatic phase view");
    check(av.nodes[0].marker==gv::Marker::excluded_zero_balance && av.nodes[0].detail=="excluded_zero_balance","missing carbon classification");
    check(av.nodes[1].marker==gv::Marker::not_selected && av.nodes[1].detail=="thermodynamic_data_unavailable_at_temperature", "unavailable graphite temperature classification");
    check(gv::node_detail(av.nodes[1]).find("amount=")==std::string::npos,"unselected phase must not claim amount");
    check(av.nodes[2].marker==gv::Marker::excluded_zero_balance && av.nodes[3].marker!=gv::Marker::not_selected && av.nodes[3].marker!=gv::Marker::error,"graphite available at 300 K");
    for(const auto& p:ag.points) { check(p.analysis.tp_result.has_value(),"automatic boundary node failed"); same(*p.analysis.tp_result,solve(Request{p.temperature_K,automatic.pressure_Pa,p.analysis.element_moles,p.analysis.candidates},data)); }
    // The full C/H catalogue makes the initial forced graphite Jacobian ill
    // conditioned. Retrying gas-only must still test graphite stability.
    const auto& hydrogen_rich=*ag.points[3].analysis.tp_result;
    auto amount=[](const Result& result,const std::string& name) {
        for(const auto& item:result.amounts) if(item.name==name) return item.moles;
        throw std::runtime_error("species missing from equilibrium result");
    };
    near(amount(hydrogen_rich,"H2"),10,1e-8,"Cantera hydrogen-rich H2");
    near(amount(hydrogen_rich,"CH4"),1,1e-8,"Cantera hydrogen-rich CH4");
    near(amount(hydrogen_rich,"C(gr)"),0,1e-12,"Cantera hydrogen-rich graphite");
    Request stable{450,1,{1,12,0,0},ag.points[3].analysis.candidates};
    auto stable_result=solve(stable,data);
    near(amount(stable_result,"C(gr)"),0.2083339786537832,1e-8,"Cantera stable graphite after retry");
    near(amount(stable_result,"CH4"),0.7916660195968885,1e-8,"Cantera methane after graphite retry");
    check(stable_result.max_kkt_residual<=1e-8 && stable_result.iterations<=1000,"graphite retry validation");
    reject([&]{solve_with_iteration_limit(stable,data,1);},"retry must respect original iteration limit");
    auto threshold=r; threshold.phase_threshold_mol=.1; auto tg=calculate_binary_grid(threshold,data);
    for(size_t i=0;i<tg.points.size();++i) { same(*tg.points[i].analysis.tp_result,*grid.points[i].analysis.tp_result); near(tg.points[i].analysis.phases[0].amount_mol,grid.points[i].analysis.phases[0].amount_mol,0,"threshold changed amount"); }
    check(tg.points[15].analysis.phases[0].presence=="below_threshold" && tg.points[16].analysis.phases[0].presence=="present","threshold status");
    auto partial=r; partial.t_start_K=250; partial.t_end_K=350; partial.t_count=3; partial.x_start=0; partial.x_end=1; partial.x_count=3;
    auto pg=calculate_binary_grid(partial,data); check(pg.status=="partial","partial status");
    for(unsigned i=0;i<9;++i) { bool ok=i==0 || i>=3; check(bool(pg.points[i].analysis.tp_result)==ok,"partial status row"); if(!ok) check(!pg.points[i].analysis.error.empty() && pg.points[i].analysis.phases.empty(),"error node payload"); }
    CommandOutput partial_output{}; CommandSnapshot partial_snapshot{}; partial_snapshot.kind="binary_phase_grid"; partial_snapshot.status=pg.status; partial_snapshot.warnings={"grid warning fixture"}; partial_snapshot.result=pg; partial_output.snapshot=std::move(partial_snapshot);
    const auto partial_report=command_report(partial_output);
    check(partial_report.find("Статус: error")!=std::string::npos && partial_report.find(pg.points[1].analysis.error)!=std::string::npos && partial_report.find("grid warning fixture")!=std::string::npos,"grid report lost partial error or warning");
    auto failed=partial; failed.t_start_K=failed.t_end_K=250; failed.t_count=1; failed.x_start=.5; failed.x_end=1; failed.x_count=2;
    auto fg=calculate_binary_grid(failed,data); check(fg.status=="failed","all failed"); for(auto& p:fg.points) check(!p.analysis.tp_result && !p.analysis.error.empty(),"failed node diagnostics");
    // The exported mapping is shared by real plot markers and legend.
    const auto legends=gv::legend();
    const gv::Marker marker_values[]={gv::Marker::present,gv::Marker::below_threshold,gv::Marker::excluded_zero_balance,gv::Marker::not_selected,gv::Marker::error};
    const gv::Shape shapes[]={gv::Shape::circle,gv::Shape::circle,gv::Shape::diamond,gv::Shape::diamond,gv::Shape::cross};
    const gv::Color colors[]={{0,90,160},{0,110,40},{100,50,120},{175,90,0},{180,0,0}};
    const wchar_t* labels[]={L"\u043f\u0440\u0438\u0441\u0443\u0442\u0441\u0442\u0432\u0443\u0435\u0442",L"\u043d\u0438\u0436\u0435 \u043f\u043e\u0440\u043e\u0433\u0430",L"\u0438\u0441\u043a\u043b\u044e\u0447\u0435\u043d\u0430",L"\u043d\u0435 \u0432\u044b\u0431\u0440\u0430\u043d\u0430",L"\u043e\u0448\u0438\u0431\u043a\u0430"};
    for(size_t i=0;i<5;++i) {
        const auto st=gv::style(marker_values[i]); const auto& le=legends[i];
        check(st.shape==shapes[i] && st.filled==(i==0 || i==3),"style shape or fill");
        check(st.color.red==colors[i].red && st.color.green==colors[i].green && st.color.blue==colors[i].blue,"style color");
        check(le.marker==marker_values[i] && std::wstring(le.text)==labels[i],"legend text or marker");
        check(le.marker_style.shape==st.shape && le.marker_style.filled==st.filled && le.marker_style.color.red==st.color.red && le.marker_style.color.green==st.color.green && le.marker_style.color.blue==st.color.blue,"legend differs from node style");
    }
    auto view=gv::make_view(pg,"C(gr)"); check(view.error.empty() && view.nodes.size()==9,"phase view");
    check(view.nodes[0].marker==gv::Marker::excluded_zero_balance && view.nodes[1].marker==gv::Marker::error && view.nodes[4].marker==gv::Marker::present,"phase view markers");
    auto low=gv::make_view(tg,"C(gr)"); check(low.nodes[15].marker==gv::Marker::below_threshold,"below threshold marker");
    auto failure_view=gv::make_view(fg,"C(gr)"); check(failure_view.error.empty() && failure_view.nodes.size()==2 && failure_view.nodes[0].marker==gv::Marker::error && !failure_view.nodes[0].detail.empty(),"all failed view");
    check(!gv::make_view(pg,"missing").error.empty() && !gv::make_view(pg,"O2").error.empty(),"invalid selected phase");
    check(gv::node_detail(view.nodes[1]).find("index=1")!=std::string::npos && gv::node_detail(view.nodes[1]).find("error:")!=std::string::npos,"error detail");
    auto xy0=gv::position(0,0,3,3,500,300), xy1=gv::position(2,2,3,3,500,300); check(xy0.x<xy1.x && xy0.y>xy1.y,"x/T orientation");
    check(gv::position(0,0,1,1,500,300).x==(85+475)/2 && gv::position(0,0,1,1,500,300).y==(80+250)/2,"singleton center");
    check(gv::position(0,0,1,3,500,300).y==gv::position(0,2,1,3,500,300).y && gv::position(0,0,3,1,500,300).x==gv::position(2,0,3,1,500,300).x,"singleton axis positions");
    TestSandbox sandbox;
    auto tmp=sandbox.path()/std::filesystem::path(L"ethermo-grid-\u0442\u0435\u0441\u0442.json");
    sandbox.reserve_file(tmp);
    const std::string bytes="{\"text\":\"\xD1\x82\xD0\xB5\xD1\x81\xD1\x82\"}";
    check(gv::save_utf8(tmp,bytes)==gv::SaveStatus::saved,"save UTF8");
    auto read=[&]{ std::ifstream in(tmp,std::ios::binary);return std::string(std::istreambuf_iterator<char>(in),{}); };
    check(read()==bytes,"save bytes/BOM"); check(gv::save_utf8(tmp,"replace")==gv::SaveStatus::saved && read()=="replace","overwrite");
    check(gv::save_utf8(tmp,"must not write",true)==gv::SaveStatus::cancelled && read()=="replace","cancel changes file");
    check(gv::save_utf8(tmp / "no-file","bad")==gv::SaveStatus::error,"write failure"); std::filesystem::remove(tmp);
    auto h=r; h.component_a_atom_mol=h.component_b_atom_mol={0,2,0,0}; h.candidates={"H2"}; h.x_start=0; h.x_end=1; h.x_count=16; h.t_start_K=300; h.t_end_K=363; h.t_count=64;
    auto start=std::chrono::steady_clock::now(); auto max=calculate_binary_grid(h,data); auto elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    check(max.status=="complete" && max.points.size()==1024 && max.points.back().index==1023,"1024 grid"); std::cout<<"1024 API elapsed_seconds="<<elapsed<<'\n';
    auto output=execute_command({"--binary-grid","--map-a","0,2,0,0","--map-b","0,2,0,0","--map-x-start","0","--map-x-end","1","--map-count","16","--grid-t-start","300","--grid-t-end","363","--grid-t-count","64","--pressure-pa","100000","--candidates","H2","--phase-threshold-mol","0"},data);
    check(output.exit_code==0 && output.grid && output.text.size()>65536,"1024 command result/view");
    auto tree=parse(output.text); const auto& serialized=tree.object.at("points").array;
    check(serialized.size()==output.grid->points.size() && serialized.size()==1024,"view JSON point count");
    for(size_t i=0;i<serialized.size();++i) {
        const auto& jp=serialized[i].object; const auto& vp=output.grid->points[i];
        check(jp.at("index").number==vp.index && jp.at("t_index").number==vp.t_index && jp.at("x_index").number==vp.x_index,"view JSON index");
        near(jp.at("temperature_K").number,vp.temperature_K,0,"view JSON temperature"); near(jp.at("x").number,vp.x,0,"view JSON fraction");
        check(jp.at("status").text=="ok" && vp.analysis.tp_result && comparable(jp.at("result"),parse(json(*vp.analysis.tp_result))),"view JSON TP result");
    }
    check(gv::save_utf8(tmp,output.text)==gv::SaveStatus::saved && read()==output.text,"full command UTF8 exact export");
    check(output.text.size()<3 || output.text.compare(0,3,"\xEF\xBB\xBF")!=0,"unexpected UTF8 BOM"); std::filesystem::remove(tmp);
    h.t_count=32; h.t_end_K=331; h.x_count=32; check(calculate_binary_grid(h,data).points.size()==1024,"32x32");
    h.t_count=2; h.t_end_K=301; h.x_count=3; auto asym=calculate_binary_grid(h,data); check(asym.points.size()==6 && asym.points[4].t_index==1 && asym.points[4].x_index==1,"asymmetric index");
    h.x_count=1; h.x_end=h.x_start; auto vertical=calculate_binary_grid(h,data); check(vertical.status=="complete" && vertical.points.size()==2 && vertical.points[1].t_index==1 && vertical.points[1].x_index==0,"Nx1 grid");
    h.t_count=1; h.t_end_K=h.t_start_K; h.x_count=3; h.x_end=1; auto horizontal=calculate_binary_grid(h,data); check(horizontal.status=="complete" && horizontal.points.size()==3 && horizontal.points[2].t_index==0 && horizontal.points[2].x_index==2,"1xN grid");
    h.x_count=1; h.x_end=h.x_start; check(calculate_binary_grid(h,data).points.size()==1,"1x1 grid");
    h.t_count=64; h.t_end_K=363; h.x_count=17; reject([&]{calculate_binary_grid(h,data);},"64x17 accepted");
    h.t_count=17; h.t_end_K=316; h.x_count=61; reject([&]{calculate_binary_grid(h,data);},"17x61 accepted");
    h.t_count=65; h.t_end_K=364; h.x_count=1; h.x_end=h.x_start; reject([&]{calculate_binary_grid(h,data);},"65x1 accepted");
    h.t_count=1; h.t_end_K=h.t_start_K; h.x_count=0; reject([&]{calculate_binary_grid(h,data);},"zero count accepted");
    h.x_count=3; h.x_start=std::nextafter(1.,0.); h.x_end=1.; reject([&]{calculate_binary_grid(h,data);},"unrepresentable x accepted");
    h.x_count=1; h.x_start=h.x_end=0; h.t_count=3; h.t_start_K=300; h.t_end_K=std::nextafter(300.,std::numeric_limits<double>::infinity()); reject([&]{calculate_binary_grid(h,data);},"unrepresentable temperature accepted");
    h.t_count=1; h.t_start_K=h.t_end_K=200; check(calculate_binary_grid(h,data).status=="complete","H2 lower NASA bound");
    h.t_start_K=h.t_end_K=20000; check(calculate_binary_grid(h,data).status=="complete","H2 upper NASA bound");
    h.t_start_K=h.t_end_K=199; check(calculate_binary_grid(h,data).status=="failed","below NASA bound");
    h.t_start_K=h.t_end_K=20001; check(calculate_binary_grid(h,data).status=="failed","above NASA bound");
    auto invalid=base(); invalid.component_a_atom_mol={0,0,0,0}; reject([&]{calculate_binary_grid(invalid,data);},"zero component accepted");
    invalid=base(); invalid.component_b_atom_mol[1]=-1; reject([&]{calculate_binary_grid(invalid,data);},"negative component accepted");
    invalid=base(); invalid.component_b_atom_mol[1]=std::numeric_limits<double>::quiet_NaN(); reject([&]{calculate_binary_grid(invalid,data);},"NaN component accepted");
    invalid=base(); invalid.pressure_Pa=0; reject([&]{calculate_binary_grid(invalid,data);},"zero pressure accepted");
    invalid=base(); invalid.phase_threshold_mol=-1; reject([&]{calculate_binary_grid(invalid,data);},"negative threshold accepted");
    invalid=base(); invalid.candidates.push_back("unknown"); reject([&]{calculate_binary_grid(invalid,data);},"unknown candidate accepted");
    invalid=base(); invalid.candidates.push_back("O2"); reject([&]{calculate_binary_grid(invalid,data);},"duplicate candidate accepted");
    invalid=base(); invalid.t_start_K=0; reject([&]{calculate_binary_grid(invalid,data);},"zero temperature accepted");
    invalid=base(); invalid.x_start=-.1; reject([&]{calculate_binary_grid(invalid,data);},"negative fraction accepted");
    invalid=base(); invalid.x_count=1; reject([&]{calculate_binary_grid(invalid,data);},"singleton unequal endpoints accepted");
    std::cout<<"Phase grid numerical: PASS\n"; return 0;
} catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;} }
