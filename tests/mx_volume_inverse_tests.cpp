#include "mx_volume_inverse.hpp"
#include "mx_tv.hpp"
#include "ion_ideal_equilibrium.hpp"
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool x, const char* message) { if (!x) throw std::runtime_error(message); }
template<class F> void rejects(F f, const char* message) { bool rejected=false; try { f(); } catch (const std::runtime_error&) { rejected=true; } check(rejected,message); }

void check_volume_traces(bool ionized) {
    // At fixed V, one mole of gas sets P = RT/V. A second neutral gas
    // and the ion pair have no representable contribution to H, S or PV.
    Interval base{800,1200,{}};
    base.coefficients[2]=3.5;
    auto rare=base; rare.coefficients[8]=-800;
    std::vector<Species> data{{"Cgas",{1},false,{base}},{"Ctrace",{1},false,{rare}}};
    std::vector<std::string> gas{"Cgas","Ctrace"};
    if(ionized) {
        auto ion=base; ion.coefficients[8]=-1600;
        data.push_back({"Cion",{1},false,{ion},false,0,"",1});
        data.push_back({"e-",{},false,{base},false,0,"",-1});
        gas.insert(gas.end(),{"Cion","e-"});
    }
    const double volume=.1;
    const auto probe=[&](double t) {
        IdealTPResult x{};
        auto& v=x.result;
        v.ionized=ionized; v.temperature_K=t; v.pressure_Pa=gas_constant*t/volume;
        v.amounts={{"Cgas",false,1},{"Ctrace",false,0,0,0,true,-800}};
        const double log_p=std::log(v.pressure_Pa/standard_pressure);
        if(ionized) {
            const double log_n=.5*(3.5*(std::log(t)-1)-1600-log_p);
            v.amounts.push_back({"Cion",false,0,1,0,true,log_n});
            v.amounts.push_back({"e-",false,0,-1,0,true,log_n});
        }
        x.phase_indices.resize(gas.size(),0);
        v.properties.ideal_gas_volume_m3=volume;
        v.properties.enthalpy_J=3.5*gas_constant*t;
        v.properties.entropy_J_per_K=gas_constant*(3.5*std::log(t)-log_p);
        return x;
    };
    const auto target=probe(1000).result;
    UVRequest u{volume,target.properties.enthalpy_J-target.pressure_Pa*volume,900,1100,{1},gas,ionized};
    VSRequest s{volume,target.properties.entropy_J_per_K,900,1100,{1},gas,ionized};
    const auto reject=[&](auto damage,const char* message) {
        auto bad=[&](double t){auto x=probe(t);damage(x.result);return x;};
        rejects([&]{solve_mx_uv_with_evaluator(u,data,gas,{},{},bad,100);},message);
        rejects([&]{solve_mx_vs_with_evaluator(s,data,gas,{},{},bad,100);},message);
    };
    reject([](Result&){},"MX V inverse accepted traces without permission");
    u.allow_negligible_traces=s.allow_negligible_traces=true;
    const auto energy=solve_mx_uv_with_evaluator(u,data,gas,{},{},probe,100);
    const auto entropy=solve_mx_vs_with_evaluator(s,data,gas,{},{},probe,100);
    for(const auto* v:{&energy.tv_result,&entropy.tv_result})
        check(v->temperature_K==1000 && v->amounts[1].trace && v->amounts.back().trace,"MX V inverse lost traces");
    data[1].atoms={0,1};
    reject([](Result&){},"MX V inverse accepted a trace containing an absent element");
    data[1].atoms={1};
    reject([](Result& v){v.amounts[1].log_trace_moles=-100;},"MX V inverse accepted representable trace");
    reject([](Result& v){v.amounts[1].moles=1e-50;},"MX V inverse accepted positive trace");
    if(ionized) {
        reject([](Result& v){v.amounts.back().log_trace_moles+=1e-5;},"MX V inverse ignored logarithmic imbalance");
        reject([](Result& v){v.amounts.back().trace=false;},"MX V inverse accepted unmarked electron");
        reject([](Result& v){v.charge_residual_mol=1e-30;},"MX V inverse accepted forged trace charge");
    }
}

void check_ion_volume_inverse(const std::vector<Species>& data) {
    const std::vector<std::string> gas{"K","Na","K2","Na2","KNa","K+","Na+","K-","Na-","K2+","e-"};
    const std::vector<std::vector<std::string>> groups{{"K(L)","Na(L)"}};
    const std::vector<unsigned> ids{1};
    ElementVector elements{};
    elements[*element_index("K")]=elements[*element_index("Na")]=1;
    const auto reference=solve_ion_ideal_tp({1300,450000,elements,gas,groups},data).result;
    const double volume=reference.properties.ideal_gas_volume_m3;
    std::map<double,IdealTPResult> cache;
    auto evaluate=[&](double t) {
        const auto it=cache.find(t);
        if(it!=cache.end())return it->second;
        auto x=solve_ion_ideal_tv({t,volume,elements,gas,groups},data);
        x.result.ideal_solution_model=true;
        for(auto& a:x.result.amounts)if(a.condensed)a.solution_group=1;
        cache.emplace(t,x);
        return x;
    };
    const auto target=evaluate(1300).result;
    auto candidates=gas;
    candidates.insert(candidates.end(),groups[0].begin(),groups[0].end());
    UVRequest u{volume,target.properties.enthalpy_J-target.pressure_Pa*volume,1299.9,1300.1,elements,candidates,true};
    VSRequest s{volume,target.properties.entropy_J_per_K,1299.9,1300.1,elements,candidates,true};
    const auto ru=solve_mx_uv_with_evaluator(u,data,gas,groups,ids,evaluate,100);
    const auto rs=solve_mx_vs_with_evaluator(s,data,gas,groups,ids,evaluate,100);
    for(const auto* state:{&ru.tv_result,&rs.tv_result}) {
        check(state->ionized && state->ideal_solution_model && state->gas_only_condensed_volume_ignored,
              "ion MX V inverse lost its model");
        check(std::abs(state->temperature_K-1300)<1e-5 && std::abs(state->pressure_Pa/450000-1)<1e-8,
              "ion MX V inverse did not recover T and P");
        double pos=0,neg=0,liquid=0;
        for(const auto& a:state->amounts) {
            if(a.solution_group==1)liquid+=a.moles;
            if(a.charge>0)pos+=a.moles*a.charge;else neg-=a.moles*a.charge;
        }
        check(liquid>0 && pos>0 && std::abs(pos-neg)<=1e-9*pos,"ion MX V inverse phase or charge balance");
    }

    // At this ionization level a small relative electron error leaves the
    // element, volume and property checks within their tolerances.
    auto imbalanced=[&](double t) {
        auto x=evaluate(t);
        x.result.amounts[gas.size()-1].moles*=1.0001;
        return x;
    };
    rejects([&]{solve_mx_uv_with_evaluator(u,data,gas,groups,ids,imbalanced,100);},"unbalanced MX V,U accepted");
    rejects([&]{solve_mx_vs_with_evaluator(s,data,gas,groups,ids,imbalanced,100);},"unbalanced MX V,S accepted");
    auto wrong_charge=[&](double t){auto x=evaluate(t);x.result.amounts[0].charge=1;return x;};
    auto wrong_residual=[&](double t){auto x=evaluate(t);x.result.charge_residual_mol=1;return x;};
    auto neutral=[&](double t){auto x=evaluate(t);x.result.ionized=false;return x;};
    rejects([&]{solve_mx_uv_with_evaluator(u,data,gas,groups,ids,wrong_charge,100);},"forged MX species charge accepted");
    rejects([&]{solve_mx_vs_with_evaluator(s,data,gas,groups,ids,wrong_residual,100);},"forged MX charge residual accepted");
    rejects([&]{solve_mx_uv_with_evaluator(u,data,gas,groups,ids,neutral,100);},"neutral MX result accepted as ionized");
    s.ionized=false;
    rejects([&]{solve_mx_vs_with_evaluator(s,data,gas,groups,ids,evaluate,100);},"ions accepted in neutral MX V,S");

    // Invalid catalogs must fail before any equilibrium probe.
    std::vector<Species> catalog;
    for(const auto& name:candidates)catalog.push_back(find_species(data,name));
    bool called=false;
    auto unexpected=[&](double t){called=true;return evaluate(t);};
    auto no_electron=gas;
    no_electron.pop_back();
    auto missing=u;
    missing.candidates.erase(missing.candidates.begin()+no_electron.size());
    rejects([&]{solve_mx_uv_with_evaluator(missing,data,no_electron,groups,ids,unexpected,100);},"MX ion gas without e- accepted");
    check(!called,"missing electron reached the evaluator");
    auto invalid=[&](const std::vector<Species>& bad) {
        rejects([&]{solve_mx_uv_with_evaluator(u,bad,gas,groups,ids,unexpected,100);},"invalid ion MX catalog accepted");
        check(!called,"invalid ion MX catalog reached the evaluator");
    };
    auto bad=catalog;bad[gas.size()-1].atoms[0]=1;invalid(bad);
    bad=catalog;bad.back().charge=1;invalid(bad);
    bad=catalog;for(auto& species:bad)if(species.charge>0)species.charge=0;
    invalid(bad);
}
}
int main(int argc, char** argv) {
 try {
    const auto& data = nasa_species();
    check_ion_volume_inverse(data);
    check_volume_traces(false);
    check_volume_traces(true);
    const std::vector<std::string> gas{"K","Na","K2","Na2","KNa"};
    const std::vector<std::vector<std::string>> groups{{"K(L)","Na(L)"}};
    const std::vector<unsigned> ids{1};
    ElementVector elements{}; elements[*element_index("K")]=1; elements[*element_index("Na")]=1;
    IdealTPRequest tp{1300,450000,elements,gas,groups,nullptr};
    auto reference=solve_ideal_tp(tp,data);
    const double volume=argc>1 ? std::stod(argv[1]) : reference.result.properties.ideal_gas_volume_m3;
    IdealTVRequest tv{1300,volume,elements,gas,groups,nullptr};
    std::map<double,IdealTPResult> cache;
    auto evaluate=[&](double t) {
        auto it=cache.find(t); if(it!=cache.end()) return it->second;
        tv.temperature_K=t; auto x=solve_ideal_tv(tv,data); x.result.ideal_solution_model=true;
        for(size_t i=0;i<x.phase_indices.size();++i) if(x.phase_indices[i]) x.result.amounts[i].solution_group=1;
        cache.emplace(t,x); return x;
    };
    auto target=evaluate(1300);
    UVRequest u{}; u.volume_m3=volume; u.minimum_K=1299.9; u.maximum_K=1300.1; u.element_moles=elements;
    u.candidates=gas; u.candidates.insert(u.candidates.end(),groups[0].begin(),groups[0].end());
    u.internal_energy_J=argc>2 ? std::stod(argv[2]) : target.result.properties.enthalpy_J-target.result.pressure_Pa*volume;
    VSRequest s{}; s.volume_m3=volume; s.minimum_K=u.minimum_K; s.maximum_K=u.maximum_K; s.element_moles=elements; s.candidates=u.candidates;
    s.entropy_J_per_K=argc>3 ? std::stod(argv[3]) : target.result.properties.entropy_J_per_K;
    auto ru=solve_mx_uv_with_evaluator(u,data,gas,groups,ids,evaluate,100);
    auto rs=solve_mx_vs_with_evaluator(s,data,gas,groups,ids,evaluate,100);
    check(std::abs(ru.tv_result.temperature_K-1300)<0.002,"MX V,U temperature");
    check(std::abs(rs.tv_result.temperature_K-1300)<0.002,"MX V,S temperature");
    check(ru.tv_result.gas_only_condensed_volume_ignored && rs.tv_result.gas_only_condensed_volume_ignored,"missing volume approximation flag");
    check(ru.tv_result.amounts[5].moles+ru.tv_result.amounts[6].moles>0,"missing solution phase");
    // Keep the original K polynomial on the side selected at 1300 K so the
    // existing evaluator provides an independent target for both properties.
    for (bool bas : {false,true}) {
        std::vector<Species> split;
        for (const auto& name : u.candidates) split.push_back(find_species(data,name));
        auto& k=split.front();
        auto lower=*thermo_interval_at(k,1300), upper=lower;
        lower.maximum_K=upper.minimum_K=1300;
        (bas ? upper : lower).coefficients[7]+=100;
        k.intervals={lower,upper};
        if (bas) k.reference="local_astra_bas_unverified";
        auto energy=u; auto entropy=s;
        energy.internal_energy_J=target.result.properties.enthalpy_J-target.result.pressure_Pa*volume;
        entropy.entropy_J_per_K=target.result.properties.entropy_J_per_K;
        for (bool vs : {false,true}) {
            auto discontinuous=[&](double lo,double hi) {
                energy.minimum_K=entropy.minimum_K=lo;
                energy.maximum_K=entropy.maximum_K=hi;
                try {
                    const double t=vs ? solve_mx_vs_with_evaluator(entropy,split,gas,groups,ids,evaluate,100).tv_result.temperature_K
                                      : solve_mx_uv_with_evaluator(energy,split,gas,groups,ids,evaluate,100).tv_result.temperature_K;
                    check(t==1300,"MX V inverse did not recover exact endpoint");
                } catch (const std::runtime_error& e) {
                    if (std::string(e.what()).find("Discontinuous MX V inverse")==0) return true;
                    throw;
                }
                return false;
            };
            check(discontinuous(1299.9,1300)==!bas,"MX V inverse jump at upper bound");
            check(discontinuous(1300,1300.1)==bas,"MX V inverse jump at lower bound");
            check(discontinuous(1299.9,std::nextafter(1300.,1301.)),"MX V inverse jump inside bracket");
        }
    }
    if(argc>3) { std::cout << "UV " << json(ru.tv_result) << '\n'; std::cout << "VS " << json(rs.tv_result) << '\n'; }
    auto shifted=evaluate(1300.037);
    auto shifted_u=u; shifted_u.internal_energy_J=shifted.result.properties.enthalpy_J-shifted.result.pressure_Pa*volume;
    auto shifted_s=s; shifted_s.entropy_J_per_K=shifted.result.properties.entropy_J_per_K;
    check(std::abs(solve_mx_uv_with_evaluator(shifted_u,data,gas,groups,ids,evaluate,100).tv_result.temperature_K-1300.037)<0.002,"MX V,U non-midpoint root");
    check(std::abs(solve_mx_vs_with_evaluator(shifted_s,data,gas,groups,ids,evaluate,100).tv_result.temperature_K-1300.037)<0.002,"MX V,S non-midpoint root");
    rejects([&]{ auto bad=[&](double t){auto x=evaluate(t);x.result.properties.enthalpy_J+=100;return x;}; solve_mx_uv_with_evaluator(u,data,gas,groups,ids,bad,100); },"forged enthalpy accepted");
    rejects([&]{ auto bad=[&](double t){auto x=evaluate(t);x.result.properties.entropy_J_per_K+=100;return x;}; solve_mx_vs_with_evaluator(s,data,gas,groups,ids,bad,100); },"forged entropy accepted");
    rejects([&]{ auto bad=[&](double t){auto x=evaluate(t);x.result.pressure_Pa*=1.1;return x;}; solve_mx_uv_with_evaluator(u,data,gas,groups,ids,bad,100); },"forged EOS accepted");
    rejects([&]{ auto bad=[&](double t){auto x=evaluate(t);x.result.amounts[0].moles*=1.1;return x;}; solve_mx_vs_with_evaluator(s,data,gas,groups,ids,bad,100); },"forged balance accepted");
    rejects([&]{ auto bad=[&](double t){auto x=evaluate(t);x.phase_indices.back()=0;return x;}; solve_mx_uv_with_evaluator(u,data,gas,groups,ids,bad,100); },"forged phase identity accepted");
    // A forged callback switches to gas-only while preserving element balances,
    // P V = n R T, NASA H/S and declared phase identities. It cannot certify
    // KKT, but the observed phase-set jump must still be rejected.
    auto jump=[&](double t){
        auto x=evaluate(t); if(t<=1300) return x;
        for(auto& a:x.result.amounts) a.moles=0;
        x.result.amounts[0].moles=1; x.result.amounts[1].moles=1;
        x.result.pressure_Pa=2*gas_constant*t/volume;
        auto k=nasa_properties(find_species(data,"K"),t), na=nasa_properties(find_species(data,"Na"),t);
        x.result.properties.enthalpy_J=k.h_J_mol+na.h_J_mol;
        x.result.properties.entropy_J_per_K=k.s_J_mol_K+na.s_J_mol_K-2*gas_constant*std::log(x.result.pressure_Pa/(2*standard_pressure));
        return x;
    };
    rejects([&]{solve_mx_uv_with_evaluator(u,data,gas,groups,ids,jump,100);},"phase jump accepted for V,U");
    rejects([&]{solve_mx_vs_with_evaluator(s,data,gas,groups,ids,jump,100);},"phase jump accepted for V,S");
    rejects([&]{ auto bad=[&](double t){auto x=evaluate(t);x.result.max_kkt_residual=1;return x;}; solve_mx_uv_with_evaluator(u,data,gas,groups,ids,bad,100); },"invalid KKT accepted");
    rejects([&]{ auto bad=u;bad.internal_energy_J+=1e8;solve_mx_uv_with_evaluator(bad,data,gas,groups,ids,evaluate,100); },"unbracketed energy accepted");
    rejects([&]{ auto bad=s;bad.entropy_J_per_K+=1e8;solve_mx_vs_with_evaluator(bad,data,gas,groups,ids,evaluate,100); },"unbracketed entropy accepted");
    rejects([&]{ auto bad=u;bad.minimum_K=300;bad.maximum_K=500;solve_mx_uv_with_evaluator(bad,data,gas,groups,ids,evaluate,100); },"NASA boundary accepted");
    rejects([&]{ auto bad=u;bad.internal_energy_J+=1;solve_mx_uv_with_evaluator(bad,data,gas,groups,ids,evaluate,0); },"zero iteration limit accepted");
    rejects([&]{ auto bad=u;bad.volume_m3=0;solve_mx_uv_with_evaluator(bad,data,gas,groups,ids,evaluate,100); },"zero volume accepted");
    CalculationBudget budget; budget.cancel(); u.budget=&budget; bool cancelled=false;
    try { solve_mx_uv_with_evaluator(u,data,gas,groups,ids,evaluate,100); } catch(const CalculationCancelled&) { cancelled=true; }
    check(cancelled,"cancellation ignored");
    CalculationBudget deadline(CalculationBudget::Clock::now()-std::chrono::seconds(1)); s.budget=&deadline; bool timed_out=false;
    try { solve_mx_vs_with_evaluator(s,data,gas,groups,ids,evaluate,100); } catch(const CalculationCancelled& e) { timed_out=e.reason()==CalculationCancelled::Reason::deadline; }
    check(timed_out,"deadline ignored");
    std::cout << "MX V,U and V,S checks passed\n"; return 0;
 } catch(const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
