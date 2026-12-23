#include "empirical_mx.hpp"
#include "empirical_mx_test_hook.hpp"
#include "mx_tv.hpp"
#include "dos_parser.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <limits>
#include <stdexcept>
using namespace ethermo;
namespace {
void require(bool ok,const char* text){if(!ok)throw std::runtime_error(text);}
EmpiricalMXRequest request(bool tv=true) {
    auto j=parse_dos("<Noion>V=.01,T=1300,(100%K68.1Na31.9);");
    EmpiricalMXRequest r;r.temperature_K=1300;r.element_moles=j.elements;
    if(tv)r.volume_m3=.01;else r.pressure_Pa=589716.4484468034;
    r.gas_species={"K","Na","K2","Na2","KNa"};r.solution_species={"K(L)","Na(L)"};
    r.coefficients={{{.262,.000878,0,0},{1.414,.001125,0,0}}};return r;
}
EmpiricalMXRequest strong_negative() {
    auto r=request();
    r.coefficients={{{-50,0,0,0},{-50,0,0,0}}};
    return r;
}
void dump(const EmpiricalMXResult& r) {
    std::cout<<std::setprecision(17)<<"{\"temperature_K\":"<<r.temperature_K<<",\"pressure_Pa\":"<<r.pressure_Pa<<",\"volume_m3\":"<<r.gas_volume_m3<<",\"gas_only\":"<<(r.gas_only?"true":"false")<<",\"fixed_point\":";if(r.fixed_point_residual)std::cout<<*r.fixed_point_residual;else std::cout<<"null";std::cout<<",\"amounts\":{";
    for(size_t i=0;i<r.amounts.size();++i){if(i)std::cout<<',';std::cout<<'"'<<r.amounts[i].name<<"\":"<<r.amounts[i].moles;}std::cout<<'}';
    if(r.estimated_hs)std::cout<<",\"estimated_hs\":{\"enthalpy_J\":"<<r.estimated_hs->enthalpy_J<<",\"entropy_J_per_K\":"<<r.estimated_hs->entropy_J_per_K<<'}';
    std::cout<<",\"unavailable\":"<<r.unavailable_composition_probes<<"}\n";
}
}
int main(int argc,char** argv) {
 const char* stage="initial";
 try {
    const auto& data=nasa_species();
    if(argc==2 && std::string(argv[1])=="tv_negative"){
        dump(solve_empirical_mx(strong_negative(),data));
        return 0;
    }
    if(argc==2){const std::string mode=argv[1];auto r=request(mode=="tv"||mode=="tv_cd"||mode=="tv_1100"||mode=="tv_ar");if(mode=="gas"||mode=="mixed"||mode=="k1"){r.element_moles=parse_dos("<Noion>V=.01,T=1300,[K]=1,[Na]=1;").elements;r.pressure_Pa=mode=="mixed"?500000.:450000.;if(mode=="k1")r.coefficients={{{1,0,0,0},{0,0,0,0}}};}if(mode=="hard"){r.pressure_Pa=589898.972233064;r.coefficients={{{.2,.002,.2,.0002},{.1,.001,.1,.0001}}};}if(mode=="tv_cd"||mode=="tv_1100")r.coefficients={{{.2,.002,.2,.0002},{.1,.001,.1,.0001}}};if(mode=="tv_1100")r.temperature_K=1100;if(mode=="tv_ar"){r.gas_species.push_back("Ar");r.element_moles[*element_index("Ar")]=1;}if(mode=="phase1199"||mode=="phase1201"||mode=="phase1210"){r.temperature_K=std::stod(mode.substr(5));r.pressure_Pa=311055.80235381279;}if(mode=="tp_cd"){r.coefficients={{{.262,.000878,.01,.00001},{1.414,.001125,.01,.00001}}};auto reference=r;reference.pressure_Pa.reset();reference.volume_m3=.01;r.pressure_Pa=solve_empirical_mx(reference,data).pressure_Pa;}dump(solve_empirical_mx(r,data));return 0;}
    auto r=request();auto result=solve_empirical_mx(r,data);
    require(result.estimated_hs && std::isfinite(result.estimated_hs->enthalpy_J) && std::isfinite(result.estimated_hs->entropy_J_per_K),"Na/K empirical H/S estimate missing");
    require(std::abs(result.pressure_Pa/589716.4484468034-1)<1e-8,"EXAMPLE3 pressure");
    require(std::abs(result.gas_volume_m3/.01-1)<1e-9 && result.fixed_point_residual && std::abs(*result.fixed_point_residual)<1e-9 && result.candidate_brackets.size()==1,"EXAMPLE3 V,T residual");
    require(result.activity_fixed_point_residual_RT.has_value(),"missing activity residual");for(double value:*result.activity_fixed_point_residual_RT)require(std::abs(value)<1e-8,"final activity residual");
    stage="edge probes";{
        testing::ScopedEmpiricalMXUnavailable hook([](double x){return x<.001;});
        const auto edge=solve_empirical_mx(r,data);
        require(edge.unavailable_composition_probes>0 && edge.sampled_composition_bounds && (*edge.sampled_composition_bounds)[0]>=.001 && std::abs(edge.pressure_Pa/result.pressure_Pa-1)<1e-8,"unavailable edge probes must be reported");
    }
    stage="internal probe";{
        testing::ScopedEmpiricalMXUnavailable hook([](double x){return x>.49&&x<.51;});
        const auto split=solve_empirical_mx(r,data);
        require(split.unavailable_composition_probes>0 && split.candidate_brackets.size()==1 &&
                !(split.candidate_brackets[0][0]<.49 && split.candidate_brackets[0][1]>.51) &&
                std::abs(split.pressure_Pa/result.pressure_Pa-1)<1e-8,
                "search must keep internal unavailable probes outside its bracket");
    }
    stage="gap at root";{
        testing::ScopedEmpiricalMXUnavailable hook([](double x){return x>.66&&x<.71;});
        bool rejected=false;try{(void)solve_empirical_mx(r,data);}catch(const std::runtime_error&){rejected=true;}
        require(rejected,"search must not bridge unavailable probes at the root");
    }
    stage="two roots in separate blocks";{
        testing::ScopedEmpiricalMXUnavailable gap([](double x){return x>.49&&x<.51;});
        testing::ScopedEmpiricalMXResidual residual([](double x,double& f){f=(x-.3)*(x-.8);});
        bool rejected=false;try{(void)solve_empirical_mx(r,data);}catch(const std::runtime_error& e){rejected=std::string(e.what()).find("multiple sampled roots")!=std::string::npos;}
        require(rejected,"multiple sampled roots in distinct blocks must be rejected");
    }
    stage="discovery gaps";{
        // The first discovery passes unavailable midpoints before finding the
        // lower band. A second upper band must not be joined across them.
        testing::ScopedEmpiricalMXUnavailable phases([](double x)->int{
            if((x>.202&&x<.207)||(x>.23&&x<.25))return 0;
            return x<.2?1:2;
        });
        testing::ScopedEmpiricalMXResidual residual([](double x,double& f){f=x-.22;});
        bool rejected=false;try{(void)solve_empirical_mx(r,data);}catch(const std::runtime_error& e){rejected=std::string(e.what()).find("root not bracketed by successful samples")!=std::string::npos;}
        require(rejected,"discovery must retain unavailable midpoints and never bridge them");
    }
    stage="structural probe";{
        testing::ScopedEmpiricalMXUnavailable hook([](double x)->int{if(x>.49&&x<.51)throw std::runtime_error("forced structural failure");return 0;});
        bool rejected=false;try{(void)solve_empirical_mx(r,data);}catch(const std::runtime_error& e){rejected=std::string(e.what())=="forced structural failure";}
        require(rejected,"called structural failure must propagate");
    }
    stage="narrow mixed interval";{
        testing::ScopedEmpiricalMXUnavailable hook([](double x){return x<.675?1:x>.685?2:0;});
        const auto narrow=solve_empirical_mx(r,data);
        require(narrow.unavailable_composition_probes>=65 && narrow.sampled_composition_bounds && (*narrow.sampled_composition_bounds)[0]>=.675 && (*narrow.sampled_composition_bounds)[1]<=.685 && std::abs(narrow.pressure_Pa/result.pressure_Pa-1)<1e-8,"narrow mixed interval discovery");
    }
    stage="scaled";auto scaled=request();for(auto& n:scaled.element_moles)n*=1e-7;scaled.volume_m3=.01e-7;
    auto small=solve_empirical_mx(scaled,data);
    require(std::abs(small.pressure_Pa/result.pressure_Pa-1)<1e-8,"small inventory pressure");
    for(size_t e=0;e<element_count;++e)if(scaled.element_moles[e]>0)require(std::abs(small.element_residuals_mol[e]/scaled.element_moles[e])<=1e-9,"small inventory relative balance");
    require(result.amounts.size()==7 && result.phase_indices.size()==7 && result.composition_evaluations>=65,"EXAMPLE3 mapping");
    stage="series";for(const auto pair:{std::pair<double,double>{1200,311055.8023538128},{1100,145443.3668922137}}){
        auto other=request();other.temperature_K=pair.first;auto value=solve_empirical_mx(other,data);
        require(std::abs(value.pressure_Pa/pair.second-1)<1e-8 && value.fixed_point_residual && std::abs(*value.fixed_point_residual)<1e-9,"EXAMPLE3 temperature series");
        require(value.estimated_hs.has_value(),"H/S missing within studied range");
    }
    stage="outside studied temperature";{auto other=request();other.temperature_K=1301;auto value=solve_empirical_mx(other,data);
        require(!value.estimated_hs && !value.estimated_hs_unavailable_reason.empty(),"H/S must be unavailable outside studied range");}
    stage="tp";auto p=request(false);auto tp=solve_empirical_mx(p,data);
    require(tp.pressure_Pa==*p.pressure_Pa && tp.gas_volume_m3>0 && tp.fixed_point_residual && std::abs(*tp.fixed_point_residual)<1e-9,"P,T residual");
    stage="disjoint TP branches";for(double temperature:{1201.,1210.}) {
        auto q=request(false);q.pressure_Pa=311055.80235381279;q.temperature_K=temperature;
        auto v=solve_empirical_mx(q,data);
        require(v.fixed_point_residual && std::abs(*v.fixed_point_residual)<1e-9 && v.candidate_brackets.size()==1,
                "local root across disconnected composition branches");
    }
    stage="indeterminate TP branch";{
        auto q=request(false);q.pressure_Pa=311055.80235381279;q.temperature_K=1199.;bool rejected=false;
        try{(void)solve_empirical_mx(q,data);}catch(const std::runtime_error& e){rejected=std::string(e.what()).find("phase stability indeterminate")!=std::string::npos;}
        require(rejected,"indeterminate ideal phase must propagate");
    }
    stage="gas-only .45";{auto g=request(false);g.element_moles=parse_dos("<Noion>P=.45,T=1300,[K]=1,[Na]=1;").elements;g.pressure_Pa=450000.;auto v=solve_empirical_mx(g,data);
        require(v.gas_only && !v.fixed_point_residual && !v.correction_J_mol && !v.correction_residual_J_mol && !v.activity_fixed_point_residual_RT && !v.sampled_composition_bounds && v.candidate_brackets.empty() && v.unavailable_composition_probes==65 && !v.estimated_hs && !v.estimated_hs_unavailable_reason.empty(),"gas-only must not invent liquid properties");
        for(size_t i=0;i<v.amounts.size();++i)if(v.phase_indices[i])require(v.amounts[i].moles==0,"gas-only condensed amount");}
    stage="mixed .5";{auto g=request(false);g.element_moles=parse_dos("<Noion>P=.5,T=1300,[K]=1,[Na]=1;").elements;g.pressure_Pa=500000.;auto v=solve_empirical_mx(g,data);require(!v.gas_only && v.fixed_point_residual && std::abs(*v.fixed_point_residual)<1e-9,"mixed equilibrium must not be gas-only");}
    stage="two-phase .45 K1";{auto g=request(false);g.element_moles=parse_dos("<Noion>P=.45,T=1300,[K]=1,[Na]=1;").elements;g.pressure_Pa=450000.;g.coefficients={{{1,0,0,0},{0,0,0,0}}};auto v=solve_empirical_mx(g,data);
        double k=0,na=0;for(const auto& item:v.amounts){if(item.name=="K(L)")k=item.moles;if(item.name=="Na(L)")na=item.moles;}
        require(!v.gas_only && k>0 && na>0 && std::abs(k/(k+na)-.33290531594)<1e-6,"K1 two-phase equilibrium");}
    stage="nonlinear";auto nonlinear=request();nonlinear.coefficients={{{.2,.002,.2,.0002},{.1,.001,.1,.0001}}};
    const auto cd=solve_empirical_mx(nonlinear,data);
    stage="without_cd";auto without_cd=nonlinear;for(auto& c:without_cd.coefficients){c[2]=0;c[3]=0;}
    require(std::abs(cd.pressure_Pa/solve_empirical_mx(without_cd,data).pressure_Pa-1)>1e-4,"nonzero c,d must affect equilibrium");
    stage="reversed";auto reversed=nonlinear;std::swap(reversed.solution_species[0],reversed.solution_species[1]);std::swap(reversed.coefficients[0],reversed.coefficients[1]);
    auto reverse_result=solve_empirical_mx(reversed,data);
    require(std::abs(reverse_result.pressure_Pa/cd.pressure_Pa-1)<1e-8,"component ordering pressure");
    std::map<std::string,double> by_name;for(const auto& item:cd.amounts)by_name[item.name]=item.moles;
    for(const auto& item:reverse_result.amounts)require(std::abs(item.moles-by_name.at(item.name))<1e-7,"component ordering composition");
    stage="zero";auto zero=request();zero.coefficients={};auto ideal=solve_empirical_mx(zero,data);
    auto reference=solve_ideal_tv({zero.temperature_K,*zero.volume_m3,zero.element_moles,zero.gas_species,{{"K(L)","Na(L)"}}},data);
    require(ideal.estimated_hs && std::abs(ideal.estimated_hs->enthalpy_J-reference.result.properties.enthalpy_J)<1e-6 && std::abs(ideal.estimated_hs->entropy_J_per_K-reference.result.properties.entropy_J_per_K)<1e-8,"zero-correction H/S against ideal solution");
    require(std::abs(ideal.pressure_Pa/reference.result.pressure_Pa-1)<1e-8,"zero coefficients pressure");
    for(size_t i=0;i<ideal.amounts.size();++i)require(ideal.amounts[i].name==reference.result.amounts[i].name && std::abs(ideal.amounts[i].moles-reference.result.amounts[i].moles)<1e-7,"zero coefficients composition");
    stage="strong_negative";{
        // A vapour start alone used to cycle. Check the converged state
        // against the independent seven-species equations in empirical_mx_cantera.py.
        const auto value=solve_empirical_mx(strong_negative(),data);
        require(value.fixed_point_residual && std::abs(*value.fixed_point_residual)<1e-9 &&
                value.activity_fixed_point_residual_RT && value.candidate_brackets.size()==1,"strong negative root");
        for(double x:*value.activity_fixed_point_residual_RT)require(std::abs(x)<1e-8,"negative activity residual");
        for(double x:value.element_residuals_mol)require(std::abs(x)<1e-8,"negative element balance");
        require(std::abs(value.pressure_Pa/281946.6406162-1)<1e-8 &&
                std::abs(value.gas_volume_m3/.01-1)<1e-10,"negative V,T pressure");
        const std::map<std::string,double> reference_moles={{"K",.238400530675},{"Na",.009528877058},
            {"K2",.0108846262},{"Na2",.00005794478784},{"KNa",.0019771479204},
            {"K(L)",19.79104619264},{"Na(L)",9.3818708996}};
        require(value.amounts.size()==reference_moles.size(),"negative phase count");
        for(const auto& item:value.amounts)
            require(std::abs(item.moles/reference_moles.at(item.name)-1)<1e-7,"negative phase amount");
    }
    stage="strong_positive";{auto strong=request();strong.coefficients={{{50,0,0,0},{50,0,0,0}}};auto value=solve_empirical_mx(strong,data);require(value.fixed_point_residual && std::abs(*value.fixed_point_residual)<1e-9,"strong coefficient residual");}
    stage="difficult_tp_cd";{auto hard=request(false);hard.coefficients={{{.2,.002,.2,.0002},{.1,.001,.1,.0001}}};hard.pressure_Pa=589898.972233064;
        auto value=solve_empirical_mx(hard,data);
        require(!value.gas_only && value.fixed_point_residual && std::abs(*value.fixed_point_residual)<1e-9,"difficult TP composition");}
    bool invalid=false;try{auto bad=request();bad.coefficients[0][0]=std::numeric_limits<double>::quiet_NaN();(void)solve_empirical_mx(bad,data);}catch(const std::invalid_argument&){invalid=true;}require(invalid,"NaN coefficient");
    invalid=false;try{auto bad=request();bad.pressure_Pa=1e5;(void)solve_empirical_mx(bad,data);}catch(const std::invalid_argument&){invalid=true;}require(invalid,"both P and V");
    invalid=false;try{auto bad=request();bad.solution_species[1]=bad.solution_species[0];(void)solve_empirical_mx(bad,data);}catch(const std::invalid_argument&){invalid=true;}require(invalid,"duplicate solution species");
    CalculationBudget budget;budget.cancel();bool cancelled=false;try{auto x=request();x.budget=&budget;(void)solve_empirical_mx(x,data);}catch(const CalculationCancelled& e){cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}require(cancelled,"cancellation");
    auto token=std::make_shared<CancellationState>();int checkpoints=0;
    CalculationBudget running(CalculationBudget::TimePoint(std::chrono::hours(1)),[&]{if(++checkpoints==60)token->cancel();return CalculationBudget::TimePoint{};},token);
    cancelled=false;try{auto x=request();x.budget=&running;(void)solve_empirical_mx(x,data);}catch(const CalculationCancelled& e){cancelled=e.reason()==CalculationCancelled::Reason::cancelled;}
    require(cancelled && checkpoints==60,"cancellation during solver probes");
    bool numerical=false;try{auto impossible=request(false);impossible.pressure_Pa=1e12;(void)solve_empirical_mx(impossible,data);}catch(const std::runtime_error&){numerical=true;}require(numerical,"unusable internal probe must reject search");
    std::cout<<"Empirical MX V,T/P,T numerical and input tests passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<stage<<": "<<e.what()<<'\n';return 1;}
}
