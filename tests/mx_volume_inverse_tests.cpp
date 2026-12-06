#include "mx_volume_inverse.hpp"
#include "mx_tv.hpp"
#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool x, const char* message) { if (!x) throw std::runtime_error(message); }
template<class F> void rejects(F f, const char* message) { bool rejected=false; try { f(); } catch (const std::runtime_error&) { rejected=true; } check(rejected,message); }
}
int main(int argc, char** argv) {
 try {
    const auto& data = nasa_species();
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
