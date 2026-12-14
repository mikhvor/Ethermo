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
template<class F> static void reject(F f,const char* msg){try{f();}catch(const std::exception&){return;}throw std::runtime_error(msg);}
static double amount(const Result& r,const char* name){
    auto it=std::find_if(r.amounts.begin(),r.amounts.end(),[&](const Amount& a){return a.name==name;});
    if(it==r.amounts.end())throw std::runtime_error(std::string("Missing species: ")+name);
    return it->moles;
}
static double gas_fraction(const Result& r,const char* name){
    double total=0;for(const auto& a:r.amounts)if(!a.condensed)total+=a.moles;
    const double n=amount(r,name);check(total>0&&n>0,"nonpositive gas species");return n/total;
}
static double reconstructed_volume(const Result& r){
    double total=0;for(const auto& a:r.amounts)if(!a.condensed)total+=a.moles;
    return total*gas_constant*r.temperature_K/r.pressure_Pa;
}
static void near(double x,double expected,double rel,const char* msg){
    if(!std::isfinite(x)||std::abs(x-expected)>rel*std::abs(expected))throw std::runtime_error(msg);
}
static void check_xenon_equilibrium(const std::vector<Species>& data,bool carbon,bool diluted){
    const auto partner=*element_index(carbon?"C":"H"),o=*element_index("O"),xe=*element_index("Xe");
    Request req{};req.temperature_K=500;req.volume_m3=1;
    req.element_moles[partner]=carbon?10:40;
    req.element_moles[o]=20;req.element_moles[*element_index("N")]=30;req.element_moles[xe]=2;
    req.candidates={"N","N2","O","O2","NO"};
    if(carbon)req.candidates.insert(req.candidates.end(),{"C","CO","CO2","CN"});
    else req.candidates.insert(req.candidates.end(),{"H","H2","OH","NH","H2O","HO2","H2O2","O3"});
    if(diluted)for(const auto* name:{"He","Ar","Ne","Kr"}){
        req.element_moles[*element_index(name)]=1;
        req.candidates.push_back(name);
    }
    std::vector<Species> fixture;
    for(const auto& name:req.candidates)fixture.push_back(find_species(data,name));
    // Synthetic g0/RT values make the oxides significant in the dissociation
    // balance even though their contribution to the bulk O total is tiny.
    auto add_xe=[&](const char* name,int xenon,int oxygen,double g_rt){
        Species gas{name,{},false,{},true,g_rt,"controlled"};
        gas.atoms[xe]=xenon;gas.atoms[o]=oxygen;
        fixture.push_back(gas);req.candidates.push_back(name);
    };
    add_xe("Xe",1,0,-20);add_xe("Xe2",2,0,-15);
    add_xe("XeO3",1,3,-76);add_xe("XeO4",1,4,-107);
    const auto tv=solve(req,fixture);
    auto matched=req;matched.volume_m3.reset();matched.pressure_Pa=tv.pressure_Pa;
    const auto pt=solve(matched,fixture);
    for(const auto* r:{&tv,&pt}){
        ElementVector totals{};
        double excess_o=0,deficit_o=0;
        for(const auto& gas:fixture){
            const double n=amount(*r,gas.name.c_str());
            check(n>0 && std::isfinite(n),"Xe equilibrium lost a gas");
            for(std::size_t i=0;i<totals.size();++i)totals[i]+=gas.atoms[i]*n;
            // Cancel H2O or CO2 exactly before accumulating the trace terms.
            const double excess=gas.atoms[o]-(carbon?2.:.5)*gas.atoms[partner];
            if(excess>0)excess_o+=excess*n;
            if(excess<0)deficit_o-=excess*n;
        }
        for(std::size_t i=0;i<totals.size();++i)near(totals[i],req.element_moles[i],1e-9,"Xe mixture element balance");
        near(excess_o,deficit_o,1e-9,"Xe oxides violate the dissociation balance");
        near(reconstructed_volume(*r),*req.volume_m3,1e-9,"Xe mixture gas volume");
        check(r->max_kkt_residual<=1e-8,"Xe mixture KKT");
        auto mu=[&](const char* name){
            return nasa_properties(find_species(fixture,name),req.temperature_K).g_rt+
                   std::log(gas_fraction(*r,name)*r->pressure_Pa/standard_pressure);
        };
        check(std::abs(mu("Xe2")-2*mu("Xe"))<1e-8,"Xe2 mass action");
        check(std::abs(mu("XeO3")-mu("Xe")-1.5*mu("O2"))<1e-8,"XeO3 mass action");
        check(std::abs(mu("XeO4")-mu("Xe")-2*mu("O2"))<1e-8,"XeO4 mass action");
    }
    for(const auto& a:tv.amounts)near(amount(pt,a.name.c_str()),a.moles,1e-8,"PT and VT Xe mixtures disagree");
}
int main(){try{
    const auto& data=nasa_species();
    // At low T almost all H and O is carried by water. Ordinary element
    // residuals alone cannot resolve the much smaller dissociation balance.
    for (double temperature : {300.,500.,1000.,3000.}) for (double volume : {1.,2.}) {
        Request water{};water.temperature_K=temperature;water.volume_m3=volume;
        const auto h=*element_index("H"),o=*element_index("O"),he=*element_index("He");
        water.element_moles[h]=100;water.element_moles[o]=50;
        water.candidates={"H2O","OH","H2","O2","H","O","HO2","H2O2","O3"};
        const auto pure=solve(water,data);
        double excess_h=0,excess_o=0;
        for(const auto& a:pure.amounts) {
            const auto& s=find_species(data,a.name);
            const double excess=s.atoms[h]-2*s.atoms[o];
            if(excess>0)excess_h+=excess*a.moles;
            if(excess<0)excess_o-=excess*a.moles;
        }
        check(excess_h>0 && excess_o>0,"TV water trace amounts disappeared");
        near(excess_h,excess_o,1e-9,"TV water dissociation does not conserve H/O traces");
        near(reconstructed_volume(pure),volume,1e-10,"TV water volume");
        check(pure.max_kkt_residual<=1e-8,"TV water KKT");
        // Inert gas at fixed V,T does not alter any reactive partial pressure.
        auto diluted=water;diluted.element_moles[he]=3;diluted.candidates.push_back("He");
        const auto mixed=solve(diluted,data);
        for(const auto& a:pure.amounts)near(amount(mixed,a.name.c_str()),a.moles,1e-8,"TV inert gas changed water equilibrium");
        near(amount(mixed,"He"),3,1e-10,"TV inert gas balance");
        near(mixed.pressure_Pa-pure.pressure_Pa,3*gas_constant*temperature/volume,1e-9,"TV inert partial pressure");
        check(mixed.max_kkt_residual<=1e-8,"TV water with He KKT");
        auto pt=water;pt.volume_m3.reset();pt.pressure_Pa=pure.pressure_Pa;
        const auto matched=solve(pt,data);
        for(const auto& a:pure.amounts)near(amount(matched,a.name.c_str()),a.moles,1e-8,"TV and PT trace compositions disagree");
        auto both=diluted;both.element_moles[*element_index("Ar")]=2;both.candidates.push_back("Ar");
        const auto with_inerts=solve(both,data);
        for(const auto& a:pure.amounts)near(amount(with_inerts,a.name.c_str()),a.moles,1e-8,"TV He/Ar changed water equilibrium");
        near(amount(with_inerts,"He"),3,1e-10,"TV He/Ar helium balance");
        near(amount(with_inerts,"Ar"),2,1e-10,"TV He/Ar argon balance");
        near(with_inerts.pressure_Pa-pure.pressure_Pa,5*gas_constant*temperature/volume,1e-9,"TV He/Ar partial pressures");
        both.volume_m3.reset();both.pressure_Pa=with_inerts.pressure_Pa;
        const auto inert_pt=solve(both,data);
        for(const auto& a:with_inerts.amounts)near(amount(inert_pt,a.name.c_str()),a.moles,1e-8,"PT He/Ar changed recovered water state");
        near(inert_pt.properties.ideal_gas_volume_m3,volume,1e-9,"PT He/Ar recovered water volume");
        check(with_inerts.max_kkt_residual<=1e-8 && inert_pt.max_kkt_residual<=1e-8,"water He/Ar KKT");
    }
    // Three interacting elements plus two independent inert carriers. The
    // fixed-volume invariance also supplies an independent target for P,T.
    for (double temperature : {500.,1000.,3000.}) for (double volume : {.5,2.}) {
        Request reactive{};reactive.temperature_K=temperature;reactive.volume_m3=volume;
        reactive.element_moles[*element_index("C")]=10;
        reactive.element_moles[*element_index("O")]=20;
        reactive.element_moles[*element_index("N")]=30;
        reactive.candidates={"C","CO","CO2","O","O2","N","N2"};
        const auto pure=solve(reactive,data);
        auto diluted=reactive;diluted.element_moles[*element_index("He")]=3;
        diluted.element_moles[*element_index("Ar")]=2;
        diluted.candidates.insert(diluted.candidates.end(),{"He","Ar"});
        const auto tv=solve(diluted,data);
        for(const auto& a:pure.amounts)near(amount(tv,a.name.c_str()),a.moles,1e-8,"TV inerts changed C/N/O equilibrium");
        near(amount(tv,"He"),3,1e-10,"C/N/O helium balance");
        near(amount(tv,"Ar"),2,1e-10,"C/N/O argon balance");
        near(tv.pressure_Pa-pure.pressure_Pa,5*gas_constant*temperature/volume,1e-9,"C/N/O inert partial pressures");
        diluted.volume_m3.reset();diluted.pressure_Pa=tv.pressure_Pa;
        const auto pt=solve(diluted,data);
        for(const auto& a:tv.amounts)near(amount(pt,a.name.c_str()),a.moles,1e-8,"PT and VT C/N/O traces disagree with inerts");
        near(pt.properties.ideal_gas_volume_m3,volume,1e-9,"C/N/O recovered PT volume");
        check(tv.max_kkt_residual<=1e-8 && pt.max_kkt_residual<=1e-8,"C/N/O with inerts KKT");
    }
    for(bool carbon:{false,true})for(bool diluted:{false,true})check_xenon_equilibrium(data,carbon,diluted);
    {
        // H <=> H2 with g0/RT=0, V=RT/p0, H=2 mol, fixed Ar=1 mol.
        // At fixed volume the equilibrium satisfies n(H)^2=n(H2).
        Species h{"H",{0,1,0,0},false,{},true,0,"controlled"};
        Species h2{"H2",{0,2,0,0},false,{},true,0,"controlled"};
        const auto ar=find_species(data,"Ar");const std::vector<Species> fixture{h,h2,ar};
        Request req{};req.temperature_K=1000;req.element_moles[*element_index("H")]=2;req.element_moles[*element_index("Ar")]=1;
        req.candidates={"H","H2"};req.volume_m3=gas_constant*1000/standard_pressure;req.fixed_species={{"Ar",1}};
        const auto tv=solve(req,fixture);
        const double nh=(std::sqrt(17.0)-1)/4,nh2=nh*nh,total=1+nh+nh2;
        near(amount(tv,"H"),nh,1e-10,"TV FIX H analytic");near(amount(tv,"H2"),nh2,1e-10,"TV FIX H2 analytic");
        check(amount(tv,"Ar")==1,"TV FIX Ar amount");
        near(tv.pressure_Pa,total*standard_pressure,1e-10,"TV FIX total pressure");
        near(reconstructed_volume(tv),*req.volume_m3,1e-10,"TV FIX total EOS");
        near(tv.properties.ideal_gas_volume_m3,*req.volume_m3,1e-10,"TV FIX gas volume");
        const auto arp=nasa_properties(ar,1000);
        near(tv.properties.enthalpy_J,arp.h_J_mol,1e-10,"TV FIX enthalpy");
        near(tv.properties.frozen_heat_capacity_J_per_K,arp.cp_J_mol_K,1e-10,"TV FIX Cp");
        const double expected_s=arp.s_J_mol_K-gas_constant*(nh*std::log(nh)+nh2*std::log(nh2));
        near(tv.properties.entropy_J_per_K,expected_s,1e-10,"TV FIX entropy and gas mixing");
        near(tv.properties.gibbs_energy_J,arp.h_J_mol-1000*expected_s,1e-10,"TV FIX Gibbs energy");
        near(tv.properties.enthalpy_J-tv.pressure_Pa*(*req.volume_m3),arp.h_J_mol-total*gas_constant*1000,1e-10,"TV FIX internal energy");
        check(tv.max_kkt_residual<1e-8 && std::abs(tv.element_residuals_mol[*element_index("H")])<2e-9 &&
              std::abs(tv.element_residuals_mol[*element_index("Ar")])<1e-9,"TV FIX full balance and KKT");
        auto tp=req;tp.volume_m3.reset();tp.pressure_Pa=tv.pressure_Pa;
        const auto roundtrip=solve(tp,fixture);
        near(amount(roundtrip,"H"),nh,1e-9,"TV FIX round-trip H");
        near(amount(roundtrip,"H2"),nh2,1e-9,"TV FIX round-trip H2");
        near(roundtrip.properties.ideal_gas_volume_m3,*req.volume_m3,1e-9,"TV FIX round-trip volume");
        // A fixed gas sharing H with the reactive mixture must be subtracted
        // from the free elemental inventory, but included in total pressure.
        Species h3{"H3",{0,3,0,0},false,{},true,-100,"controlled"};
        auto shared=req;shared.element_moles[*element_index("H")]=3;
        shared.fixed_species.push_back({"H3",1.0/3});
        auto shared_data=fixture;shared_data.push_back(h3);
        const auto mixed=solve(shared,shared_data);
        near(amount(mixed,"H"),nh,1e-10,"TV FIX shared-element H");
        near(amount(mixed,"H2"),nh2,1e-10,"TV FIX shared-element H2");
        near(mixed.pressure_Pa,(total+1.0/3)*standard_pressure,1e-10,"TV FIX shared-element pressure");
        auto invalid=req;invalid.fixed_species={{"Ar",-1}};reject([&]{(void)solve(invalid,fixture);},"TV accepted negative FIX");
        invalid=req;invalid.fixed_species={{"Ar",2}};reject([&]{(void)solve(invalid,fixture);},"TV accepted excessive FIX");
        invalid=req;invalid.fixed_species={{"Ar",1},{"Ar",1}};reject([&]{(void)solve(invalid,fixture);},"TV accepted duplicate FIX");
        invalid=req;invalid.fixed_species={{"H2",1},{"Ar",1}};
        const auto bound=solve(invalid,fixture);
        check(bound.amounts.size()==2 && amount(bound,"H2")==1 && amount(bound,"Ar")==1,"TV fully specified gases");
        near(bound.pressure_Pa,2*standard_pressure,1e-10,"TV all FIX pressure");
        near(bound.properties.ideal_gas_volume_m3,*req.volume_m3,1e-10,"TV all FIX volume");
        auto graphite=find_species(data,"C(gr)");auto solid_data=fixture;solid_data.push_back(graphite);
        invalid=req;invalid.element_moles[*element_index("C")]=1;invalid.fixed_species={{"C(gr)",1}};
        reject([&]{(void)solve(invalid,solid_data);},"TV accepted fixed solid with unknown volume");
    }
    {
        Species h{"H",{0,1,0,0},false,{},true,0,"controlled"};
        Species ion{"H+",{0,1,0,0},false,{},true,0,"controlled",1};
        Species electron{"e-",{},false,{},true,0,"controlled",-1};
        const std::vector<Species> fixture{h,ion,electron};
        Request req{};req.temperature_K=1000;req.element_moles[*element_index("H")]=1;
        req.candidates={"H","e-"};req.ionized=true;req.volume_m3=1.25*gas_constant*1000/standard_pressure;
        req.fixed_species={{"H+",.25}};
        const auto tv=solve(req,fixture);
        near(amount(tv,"H"),.75,1e-10,"TV fixed ion neutral H");
        near(amount(tv,"H+"),.25,1e-10,"TV fixed positive ion");
        near(amount(tv,"e-"),.25,1e-10,"TV fixed ion electrons");
        near(tv.pressure_Pa,standard_pressure,1e-10,"TV fixed ion total pressure");
        near(tv.properties.ideal_gas_volume_m3,*req.volume_m3,1e-10,"TV fixed ion volume");
        check(std::abs(tv.charge_residual_mol)<1e-10 && tv.max_kkt_residual<1e-8,"TV fixed ion charge and KKT");
        auto tp=req;tp.volume_m3.reset();tp.pressure_Pa=tv.pressure_Pa;
        const auto tp_state=solve(tp,fixture);
        near(amount(tp_state,"e-"),.25,1e-10,"charged FIX TP-TV electron");
        near(tp_state.properties.ideal_gas_volume_m3,*req.volume_m3,1e-10,"charged FIX TP-TV volume");
        req.candidates={"H","H+"};req.fixed_species={{"e-",.25}};
        const auto fixed_e=solve(req,fixture);
        near(amount(fixed_e,"H+"),.25,1e-10,"TV fixed electron positive ion");
        near(amount(fixed_e,"e-"),.25,1e-10,"TV fixed electron amount");
        near(fixed_e.pressure_Pa,standard_pressure,1e-10,"TV fixed electron pressure");
    }
    // Independent Cantera 3.2 VCS TV; identical NASA9 records, 1 bar reference.
    // Input H2=2 mol, O2=1 mol, T=2500 K and V=0.42976756194249593 m3.
    Request neutral{};neutral.temperature_K=2500;neutral.pressure_Pa=0;
    neutral.element_moles[*element_index("H")]=4;neutral.element_moles[*element_index("O")]=2;
    neutral.candidates={"H2","O2","H","O","OH","H2O"};neutral.volume_m3=.42976756194249593;
    auto n=solve(neutral,data);
    near(n.pressure_Pa,100000,1e-7,"neutral TV pressure versus Cantera");
    near(n.properties.ideal_gas_volume_m3,*neutral.volume_m3,1e-8,"neutral volume residual");
    near(reconstructed_volume(n),*neutral.volume_m3,1e-8,"neutral volume from amounts and pressure");
    near(gas_fraction(n,"H2O"),.909005271989303,1e-6,"neutral H2O fraction versus Cantera");
    check(n.max_kkt_residual<=1e-8,"neutral TV KKT");
    check(std::abs(n.element_residuals_mol[*element_index("H")])<4e-9 && std::abs(n.element_residuals_mol[*element_index("O")])<2e-9,"neutral TV elements");

    // Independent Cantera VCS TV, T=4000 K, O=2 mol; E is the electron
    // balance, and the density used by Cantera uses its own atomic mass.
    Request ion{};ion.temperature_K=4000;ion.pressure_Pa=0;ion.element_moles[*element_index("O")]=2;
    ion.candidates={"O","O2","O+","O-","O2+","O2-","e-"};ion.ionized=true;ion.volume_m3=6.3864181491941405;
    auto z=solve(ion,data);
    near(z.pressure_Pa,10000,1e-7,"ionized TV pressure versus Cantera");
    near(z.properties.ideal_gas_volume_m3,*ion.volume_m3,1e-8,"ionized volume residual");
    near(reconstructed_volume(z),*ion.volume_m3,1e-8,"ionized volume from amounts and pressure");
    near(gas_fraction(z,"e-"),4.2000596785218534e-7,1e-5,"TV electron fraction versus Cantera");
    double positive=0,negative=0;for(const auto& a:z.amounts){if(a.charge>0)positive+=a.charge*a.moles;if(a.charge<0)negative-=a.charge*a.moles;}
    check(positive>0&&negative>0&&std::abs(positive-negative)<=1e-9*std::max(positive,negative),"TV charge balance");
    check(z.ionized&&std::abs(z.charge_residual_mol-(positive-negative))<1e-20,"TV charge metadata");
    check(std::abs(z.element_residuals_mol[*element_index("O")])<2e-9&&z.max_kkt_residual<=1e-8,"ionized TV balance/KKT");

    // Gas + pure graphite: Cantera TP Gibbs at this pressure gives
    // n(graphite)=0.9984369995108698 mol, with identical NASA9 species.
    Request soot{};soot.temperature_K=1800;soot.element_moles[*element_index("C")]=1;soot.element_moles[*element_index("H")]=4;
    soot.candidates={"CH4","H2","H","C(gr)"};soot.volume_m3=.2991403377362091;
    auto s=solve(soot,data);near(s.pressure_Pa,100000,1e-7,"graphite TV pressure");
    near(amount(s,"C(gr)"),.9984369995108698,1e-7,"graphite TV versus Cantera");
    near(s.properties.ideal_gas_volume_m3,*soot.volume_m3,1e-8,"graphite gas volume residual");
    near(reconstructed_volume(s),*soot.volume_m3,1e-8,"graphite volume from amounts and pressure");

    auto bad=neutral;bad.pressure_Pa=100000;reject([&]{(void)solve(bad,data);},"both pressure and volume accepted");
    bad=neutral;bad.volume_m3=0;reject([&]{(void)solve(bad,data);},"zero volume accepted");
    bad=neutral;bad.volume_m3=-1;reject([&]{(void)solve(bad,data);},"negative volume accepted");
    bad=neutral;bad.volume_m3=std::numeric_limits<double>::infinity();reject([&]{(void)solve(bad,data);},"nonfinite volume accepted");
    bad=ion;bad.candidates.erase(std::remove(bad.candidates.begin(),bad.candidates.end(),"e-"),bad.candidates.end());
    reject([&]{(void)solve(bad,data);},"ionized TV accepted without electron");
    bad=ion;bad.ionized=false;bad.candidates={"O","O2"};bad.fixed_species={{"O+",.1}};
    reject([&]{(void)solve(bad,data);},"neutral TV accepted charged FIX");
    bad=neutral;bad.candidates={"H2"};reject([&]{(void)solve(bad,data);},"TV accepted incompatible element balance");
    std::cout<<"NASA9 TV equilibrium versus Cantera: PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
