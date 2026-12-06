#include "thermo.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;
static void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
template<class F>static void reject(F f,const char* msg){try{f();}catch(const std::exception&){return;}throw std::runtime_error(msg);}
static void near(double actual,double expected,double tolerance,const char* msg){
    if(!std::isfinite(actual)||std::abs(actual-expected)>tolerance){std::cerr.precision(17);std::cerr<<msg<<": expected "<<expected<<", got "<<actual<<'\n';throw std::runtime_error(msg);}
}
static double fraction(const Result& r,const char* name){
    double total=0,n=-1;for(const auto& item:r.amounts){if(!item.condensed)total+=item.moles;if(item.name==name)n=item.moles;}
    check(total>0&&n>0,"missing gas species");return n/total;
}
static void verify(const UVResult& uv,const UVRequest& request,double temperature,double pressure){
    const auto& r=uv.tv_result;
    near(r.temperature_K,temperature,0.001,"Cantera UV temperature");
    near(r.pressure_Pa,pressure,pressure*1e-7,"Cantera UV pressure");
    near(r.properties.ideal_gas_volume_m3,request.volume_m3,request.volume_m3*1e-9,"UV volume");
    double total=0;for(const auto& a:r.amounts)if(!a.condensed)total+=a.moles;
    near(total*gas_constant*r.temperature_K/r.pressure_Pa,request.volume_m3,request.volume_m3*1e-9,"volume reconstructed from gas amounts");
    const double u=r.properties.enthalpy_J-r.pressure_Pa*r.properties.ideal_gas_volume_m3;
    near(u,request.internal_energy_J,uv.energy_scale_J*1.00001e-8,"UV energy");
    near(uv.internal_energy_residual_J,u-request.internal_energy_J,uv.energy_scale_J*1e-12,"UV energy residual metadata");
    check(r.max_kkt_residual<=1e-8,"UV KKT");
    for(size_t i=0;i<element_count;++i){const double b=request.element_moles[i];if(b>0)check(std::abs(r.element_residuals_mol[i])<=b*1e-9,"UV elemental balance");}
}
int main(){try{
    const auto& data=nasa_species();
    // Independent Cantera 3.2 VCS UV, pinned NASA9, p0=100000 Pa.
    // The energy was converted from molar U using element balances, avoiding
    // Cantera/NASA atomic-mass differences. Starting compositions differ from
    // the equilibrium states; these values are not copied from Ethermo.
    for(double scale:{1e-8,1.0,1e6}){
        UVRequest water{};water.volume_m3=.42976756195364235*scale;water.internal_energy_J=-291599.5540146291*scale;
        water.minimum_K=2400;water.maximum_K=2600;water.element_moles[*element_index("H")]=4*scale;water.element_moles[*element_index("O")]=2*scale;
        water.candidates={"H2","O2","H","O","OH","H2O"};
        auto w=solve_uv(water,data);verify(w,water,2500,100000);
        near(fraction(w.tv_result,"H2O"),.90900527194216663,1e-6,"Cantera UV water fraction");
        UVRequest oxygen{};oxygen.volume_m3=6.3864181491941405*scale;oxygen.internal_energy_J=548800.59144614264*scale;
        oxygen.minimum_K=3500;oxygen.maximum_K=4500;oxygen.element_moles[*element_index("O")]=2*scale;
        oxygen.candidates={"O","O2","O+","O-","O2+","O2-","e-"};oxygen.ionized=true;
        auto z=solve_uv(oxygen,data);verify(z,oxygen,4000,10000);
        near(fraction(z.tv_result,"e-"),4.2000596761153936e-7,4.2000596761153936e-12,"Cantera UV electron fraction");
        double pos=0,neg=0;for(const auto& a:z.tv_result.amounts){if(a.charge>0)pos+=a.charge*a.moles;if(a.charge<0)neg-=a.charge*a.moles;}
        check(z.tv_result.ionized&&pos>0&&neg>0&&std::abs(pos-neg)<=1e-9*std::max(pos,neg),"UV charge neutrality");
        near(z.tv_result.charge_residual_mol,pos-neg,scale*1e-20,"UV charge residual metadata");
    }
    UVRequest invalid{};invalid.volume_m3=1;invalid.internal_energy_J=0;invalid.minimum_K=3500;invalid.maximum_K=4500;invalid.element_moles[*element_index("O")]=2;invalid.candidates={"O","O2","O+","O-","O2+","O2-","e-"};invalid.ionized=true;
    auto bad=invalid;bad.volume_m3=0;reject([&]{(void)solve_uv(bad,data);},"zero UV volume accepted");
    bad=invalid;bad.internal_energy_J=std::numeric_limits<double>::infinity();reject([&]{(void)solve_uv(bad,data);},"infinite UV energy accepted");
    bad=invalid;bad.minimum_K=bad.maximum_K;reject([&]{(void)solve_uv(bad,data);},"empty UV bracket accepted");
    bad=invalid;bad.internal_energy_J=1e15;reject([&]{(void)solve_uv(bad,data);},"unbracketed UV accepted");
    bad=invalid;bad.maximum_K=6500;reject([&]{(void)solve_uv(bad,data);},"incomplete ion temperature data accepted");
    bad=invalid;bad.candidates.erase(std::remove(bad.candidates.begin(),bad.candidates.end(),"e-"),bad.candidates.end());reject([&]{(void)solve_uv(bad,data);},"UV ionized mode without electron accepted");
    std::cout<<"NASA9 UV equilibrium versus Cantera VCS: PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
