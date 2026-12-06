#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace ethermo;

static void check(bool condition,const char* message) {
    if(!condition) throw std::runtime_error(message);
}
template<class F> static void reject(F f,const char* message) {
    try { f(); } catch(const std::exception&) { return; }
    throw std::runtime_error(message);
}
static double fraction(const Result& result,const std::string& name) {
    double total=0, selected=-1;
    for(const auto& item:result.amounts) {
        if(!item.condensed) total+=item.moles;
        if(item.name==name) selected=item.moles;
    }
    if(!(total>0) || !(selected>0)) throw std::runtime_error("Missing or zero ion: "+name);
    return selected/total;
}
static void near_fraction(double value,double expected,const char* message) {
    check(std::isfinite(value) && value>0 && std::abs(value-expected)<=expected*1e-5,message);
}
int main() { try {
    // Independent Cantera 3.2 VCS HP: ideal gas, pinned NASA9, p0=1 bar.
    // At P=10000 Pa, O=2 mol, H=612664.77293808421 J the reference is 4000 K.
    // H uses Cantera enthalpy per mole of gas and its O balance, avoiding a
    // mass conversion: Cantera and NASA use slightly different atomic weights.
    // O2- is valid within the entire [3500,4500] K bracket. No runtime
    // Cantera dependency: the reference figures below are precomputed.
    const auto& data=nasa_species();
    HPRequest request{};
    request.pressure_Pa=10000;
    request.enthalpy_J=612664.77293808421;
    request.minimum_K=3500; request.maximum_K=4500;
    request.element_moles[*element_index("O")]=2;
    request.candidates={"O","O2","O+","O-","O2+","O2-","e-"};
    request.ionized=true;
    const auto result=solve_hp(request,data);
    check(result.tp_result.ionized,"HP lost ionized mode");
    if(std::abs(result.tp_result.temperature_K-4000)>=0.001) {
        std::cerr.precision(17);
        std::cerr<<"HP temperature: "<<result.tp_result.temperature_K<<'\n';
        throw std::runtime_error("HP temperature differs from VCS");
    }
    check(std::abs(result.enthalpy_residual_J)<=1.00001e-8*result.energy_scale_J,"HP energy residual");
    near_fraction(fraction(result.tp_result,"e-"),4.20005967729104e-7,"electron fraction differs from VCS");
    near_fraction(fraction(result.tp_result,"O+"),4.881878769129378e-8,"O+ fraction differs from VCS");
    double positive=0,negative=0;
    for(const auto& item:result.tp_result.amounts) {
        if(item.charge>0)positive+=item.charge*item.moles;
        if(item.charge<0)negative-=item.charge*item.moles;
    }
    check(positive>0 && negative>0 && std::abs(positive-negative)<=1e-9*std::max(positive,negative),"charge balance");
    check(std::abs(result.tp_result.charge_residual_mol-(positive-negative))<1e-20,"charge residual metadata");
    check(std::abs(result.tp_result.element_residuals_mol[*element_index("O")])<2e-9,"oxygen balance");
    check(result.tp_result.max_kkt_residual<=1e-8,"KKT residual");

    auto missing=request;missing.candidates.erase(std::remove(missing.candidates.begin(),missing.candidates.end(),"e-"),missing.candidates.end());
    reject([&]{(void)solve_hp(missing,data);},"ionized HP without electron accepted");
    auto neutral=request;neutral.ionized=false;
    reject([&]{(void)solve_hp(neutral,data);},"neutral HP accepted ion candidates");
    auto outside=request;outside.maximum_K=6500;
    reject([&]{(void)solve_hp(outside,data);},"ion data range gap accepted");
    auto unbracketed=request;unbracketed.enthalpy_J=1e15;
    reject([&]{(void)solve_hp(unbracketed,data);},"unbracketed ionized HP accepted");
    std::cout<<"NASA9 ionized HP versus Cantera VCS: PASS\n";
    return 0;
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;} }
