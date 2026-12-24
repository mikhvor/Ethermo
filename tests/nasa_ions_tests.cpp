#include "thermo.hpp"
#include "dos_parser.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;
static void check(bool value,const char* message){if(!value)throw std::runtime_error(message);}
static double fraction(const Result& result,const std::string& name){
    double total=0, amount=-1;
    for(const auto& item:result.amounts){if(!item.condensed)total+=item.moles;if(item.name==name)amount=item.moles;}
    if(amount<0 || total<=0)throw std::runtime_error("Missing ion in result: "+name);
    return amount/total;
}
static void compare(double actual,double expected,const char* label,double tolerance=1e-5){
    if(!std::isfinite(actual)||expected<=0||actual<=0||std::abs(actual-expected)>tolerance*expected) {
        std::ostringstream error; error<<std::setprecision(17)<<"Cantera ion mismatch: "<<label<<" expected "<<expected<<" got "<<actual;
        throw std::runtime_error(error.str());
    }
}
int main(){try{
    const auto& data=nasa_species();
    const auto& electron=find_species(data,"e-");
    check(electron.charge==-1 && !electron.condensed && std::all_of(electron.atoms.begin(),electron.atoms.end(),[](double n){return n==0;}),"electron composition");
    {
        // Analytic H <=> H+ + e- at p=p0 with one mole of fixed Ar.
        // The fixed gas remains in the total pressure: t^2=(2+t)*(1-t).
        Species h{"H",{0,1,0,0},false,{},true,0,"synthetic"};
        Species ion{"H+",{0,1,0,0},false,{},true,0,"synthetic",1};
        Species e{"e-",{},false,{},true,0,"synthetic",-1};
        const Species ar=find_species(data,"Ar");
        const std::vector<Species> plasma{h,ion,e,ar};
        Request req{};req.temperature_K=1000;req.pressure_Pa=standard_pressure;req.ionized=true;
        req.element_moles[*element_index("H")]=1;req.element_moles[*element_index("Ar")]=1;
        req.candidates={"H","H+","e-","Ar"};req.fixed_species={{"Ar",1}};
        const auto result=solve(req,plasma);
        const auto amount=[&](const std::string& n){for(const auto& a:result.amounts)if(a.name==n)return a.moles;throw std::runtime_error("Missing FIX test species: "+n);};
        const double t=(std::sqrt(17.0)-1)/4;
        check(std::abs(amount("H")-(1-t))<1e-9 && std::abs(amount("H+")-t)<1e-9 &&
              std::abs(amount("e-")-t)<1e-9 && amount("Ar")==1,"ionized FIX analytic amounts");
        const double kh=fraction(result,"H+")*fraction(result,"e-")/fraction(result,"H");
        check(std::abs(kh-1)<1e-9,"ionized FIX pressure dilution and mass action");
        check(result.ionized && std::abs(result.charge_residual_mol)<1e-9 && result.max_kkt_residual<1e-8 &&
              std::abs(result.element_residuals_mol[*element_index("H")])<1e-9 &&
              std::abs(result.element_residuals_mol[*element_index("Ar")])<1e-9,"ionized FIX balances and KKT");
        const double expected_h=nasa_properties(ar,req.temperature_K).h_J_mol;
        check(std::abs(result.properties.enthalpy_J-expected_h)<1e-7,"ionized FIX enthalpy");
        check(std::abs(result.properties.ideal_gas_volume_m3-(2+t)*gas_constant*1000/standard_pressure)<1e-11,"ionized FIX gas volume");
        // A fixed neutral molecule can share an element with charged free
        // species; its chemical potential is not a free KKT condition.
        Species h2{"H2",{0,2,0,0},false,{},true,-100,"synthetic"};
        auto shared_plasma=plasma;shared_plasma.push_back(h2);
        auto shared=req;shared.element_moles[*element_index("H")]=1.4;
        shared.candidates.push_back("H2");shared.fixed_species.push_back({"H2",.2});
        const auto mixed=solve(shared,shared_plasma);
        const auto mixed_amount=[&](const std::string& n){for(const auto& a:mixed.amounts)if(a.name==n)return a.moles;throw std::runtime_error("Missing shared FIX species: "+n);};
        const double x=(-1.2+std::sqrt(1.2*1.2+4*2*2.2))/4;
        check(std::abs(mixed_amount("H+")-x)<1e-9 && std::abs(mixed_amount("e-")-x)<1e-9 &&
              std::abs(mixed_amount("H")-(1-x))<1e-9 && mixed_amount("H2")==.2,"ionized FIX shared element");
        check(std::abs(fraction(mixed,"H+")*fraction(mixed,"e-")/fraction(mixed,"H")-1)<1e-9 &&
              mixed.max_kkt_residual<1e-8 && std::abs(mixed.charge_residual_mol)<1e-9,"ionized FIX shared gas KKT");
        Species graphite{"C(s)",{1,0,0,0},true,{},true,-100,"synthetic"};
        auto solid_plasma=plasma;solid_plasma.push_back(graphite);
        auto solid=req;solid.element_moles[*element_index("C")]=.25;
        solid.candidates.push_back("C(s)");solid.fixed_species.push_back({"C(s)",.25});
        const auto solid_result=solve(solid,solid_plasma);
        check(solid_result.max_kkt_residual<1e-8 && std::abs(solid_result.charge_residual_mol)<1e-9 &&
              std::abs(solid_result.element_residuals_mol[*element_index("C")])<1e-9,"ionized FIX fixed condensed phase");
        const auto rejects=[&](Request bad){try{(void)solve(bad,plasma);}catch(const std::runtime_error&){return true;}return false;};
        auto charged=req;charged.fixed_species={{"H+",.25}};
        const auto fixed_ion=solve(charged,plasma);
        const auto fixed_amount=[&](const Result& r,const std::string& n){for(const auto& a:r.amounts)if(a.name==n)return a.moles;throw std::runtime_error("Missing charged FIX species: "+n);};
        check(fixed_amount(fixed_ion,"H+")==.25 && std::abs(fixed_amount(fixed_ion,"H")-.75)<1e-9 &&
              std::abs(fixed_amount(fixed_ion,"e-")-.25)<1e-9 && std::abs(fixed_ion.charge_residual_mol)<1e-9,
              "fixed positive ion with free electrons");
        auto fixed_e=req;fixed_e.fixed_species={{"e-",.25}};
        const auto electron_result=solve(fixed_e,plasma);
        check(fixed_amount(electron_result,"e-")==.25 && std::abs(fixed_amount(electron_result,"H+")-.25)<1e-9 &&
              std::abs(fixed_amount(electron_result,"H")-.75)<1e-9 && std::abs(electron_result.charge_residual_mol)<1e-9,
              "fixed electron with free positive ion");
        // With no neutral H, each H atom must carry +1. A fixed
        // electron repeats that equation. Retain the ions in the state.
        auto forced=req;
        forced.candidates={"H+","Ar","e-"};
        forced.fixed_species={{"e-",1}};
        const auto all_ions=solve(forced,plasma);
        check(all_ions.ionized && fixed_amount(all_ions,"e-")==1 &&
              std::abs(fixed_amount(all_ions,"H+")-1)<1e-9 &&
              std::abs(all_ions.charge_residual_mol)<1e-9 && all_ions.max_kkt_residual<1e-8,
              "fixed electron repeats H+ balance");
        auto mismatch=forced;mismatch.fixed_species={{"e-",1+1e-10}};
        check(rejects(mismatch),"incompatible electron passed a loose charge check");
        // Now Q = H + 2 Ar. Neither elemental row alone implies Q.
        Species ar2=ar;ar2.name="Ar+2";ar2.charge=2;
        auto two_ions=plasma;two_ions.push_back(ar2);
        forced.candidates={"Ar+2","H+"};forced.fixed_species={{"e-",3}};
        const auto both=solve(forced,two_ions);
        check(std::abs(fixed_amount(both,"Ar+2")-1)<1e-9 &&
              std::abs(fixed_amount(both,"H+")-1)<1e-9 && fixed_amount(both,"e-")==3,
              "coupled dependent charge balance");
        // A neutral phase of H breaks that dependence and can absorb
        // the excess even though only H+ is present in the gas.
        auto condensed=plasma;
        condensed.push_back({"Hs",{0,1,0,0},true,{},true,-1,"synthetic"});
        forced.candidates={"H+","Hs","Ar"};forced.fixed_species={{"e-",.25}};
        const auto split=solve(forced,condensed);
        check(std::abs(fixed_amount(split,"Hs")-.75)<1e-9 &&
              std::abs(fixed_amount(split,"H+")-.25)<1e-9,"independent charge with solid");
        // Opposite fixed charges cancel exactly; they must not mask a very
        // small imbalance of the remaining positive and negative ions.
        Species h2plus{"H2+",{0,2,0,0},false,{},true,25,"synthetic",1};
        Species hminus{"H-",{0,1,0,0},false,{},true,50,"synthetic",-1};
        auto trace_data=plasma;trace_data.push_back(h2plus);trace_data.push_back(hminus);
        Request trace{};trace.temperature_K=1000;trace.pressure_Pa=standard_pressure;trace.ionized=true;
        trace.element_moles[*element_index("H")]=2.25;
        trace.candidates={"H","H2+","H-"};trace.fixed_species={{"H+",.25},{"e-",.25}};
        const auto balanced_trace=solve(trace,trace_data);
        const double trace_pos=fixed_amount(balanced_trace,"H2+"),trace_neg=fixed_amount(balanced_trace,"H-");
        check(trace_pos>0 && trace_neg>0 && std::abs(std::log(trace_pos)-std::log(trace_neg))<1e-8,
              "equal fixed charges mask free charge imbalance");
        auto almost=trace;almost.fixed_species={{"H+",.25},{"e-",std::nextafter(.25,0.0)}};
        const auto almost_result=solve(almost,trace_data);
        const double almost_pos=fixed_amount(almost_result,"H2+"),almost_neg=fixed_amount(almost_result,"H-");
        const double fixed_remainder=.25-std::nextafter(.25,0.0);
        check(almost_pos>0 && almost_neg>0 && std::abs(std::log(almost_pos+fixed_remainder)-std::log(almost_neg))<1e-8,
              "nearly equal fixed charges hide free charge remainder");
        Species h3plus{"H3+",{0,3,0,0},false,{},true,25,"synthetic",1};
        auto order_data=trace_data;order_data.push_back(h3plus);
        auto order=trace;order.candidates={"H","H3+","H-"};
        order.fixed_species={{"H+",.125},{"H2+",.125},{"e-",.25}};
        const auto forward=solve(order,order_data);
        std::reverse(order.fixed_species.begin(),order.fixed_species.end());
        const auto reverse=solve(order,order_data);
        check(std::abs(fixed_amount(forward,"H3+")/fixed_amount(reverse,"H3+")-1)<1e-8 &&
              std::abs(fixed_amount(forward,"H-")/fixed_amount(reverse,"H-")-1)<1e-8,
              "fixed charge order changes solution");
        // Two opposing orders of an inexact positive group. In the
        // fully fixed case only the balancing electron remains free.
        auto two=req;
        auto argon=ar;
        argon.name="Ar+";
        argon.charge=1;
        auto cations=plasma;
        cations.push_back(argon);
        two.element_moles[*element_index("H")]=.1;
        two.element_moles[*element_index("Ar")]=.01;
        two.fixed_species={{"H+",.1},{"Ar+",.01}};
        for(int i=0;i<2;++i) {
            const auto result=solve(two,cations);
            check(fixed_amount(result,"H+")==.1 && fixed_amount(result,"Ar+")==.01 &&
                  fixed_amount(result,"e-")==.11 &&
                  result.charge_residual_mol==(.1-.11)+.01,
                  "lost low term of fixed cation charge");
            std::reverse(two.fixed_species.begin(),two.fixed_species.end());
        }
        order.fixed_species={{"H+",.1},{"H2+",.2},{"e-",.3}};
        // The three binary64 inputs leave +2^-55. A free anion must
        // absorb it, even in the presence of the larger fixed charges.
        for(int i=0;i<2;++i) {
            const auto result=solve(order,order_data);
            const double plus=fixed_amount(result,"H3+"),minus=fixed_amount(result,"H-");
            const double remaining=std::ldexp(1.,-55);
            check(plus>0 && minus>0 && std::abs((plus+remaining)/minus-1)<1e-9 &&
                  fixed_amount(result,"H+")==.1 && fixed_amount(result,"H2+")==.2 &&
                  fixed_amount(result,"e-")==.3,"lost residual between opposite fixed charges");
            std::reverse(order.fixed_species.begin(),order.fixed_species.end());
        }
        auto unopposed=order;
        unopposed.candidates={"H","H3+"};
        bool rejected_charge=false;
        try{(void)solve(unopposed,order_data);}catch(const std::runtime_error& x){
            rejected_charge=std::string(x.what()).find("no opposite free charge")!=std::string::npos;
        }
        check(rejected_charge,"unopposed fixed remainder was rounded to zero");
        auto reversed=order;
        reversed.fixed_species={{"H+",.3},{"H-",.1},{"e-",.2}};
        reversed.candidates={"H","H3+"};
        const auto compensated=solve(reversed,order_data);
        check(std::abs(fixed_amount(compensated,"H3+")*std::ldexp(1.,55)-1)<1e-9 &&
              std::abs(compensated.charge_residual_mol)<1e-25,
              "free positive ion did not compensate a negative fixed remainder");
        order.fixed_species={{"H+",std::numeric_limits<double>::denorm_min()}};
        check(rejects(order),"subnormal fixed charge accepted");
        Species react_h2{"H2",{0,2,0,0},false,{},true,0,"synthetic"};
        auto reactive_data=plasma;reactive_data.push_back(react_h2);
        auto reactive=req;reactive.element_moles[*element_index("H")]=2.25;
        reactive.element_moles[*element_index("Ar")]=0;
        reactive.candidates={"H","H2","e-"};reactive.fixed_species={{"H+",.25}};
        const auto reactive_result=solve(reactive,reactive_data);
        check(std::abs(fixed_amount(reactive_result,"H")-1)<1e-9 && std::abs(fixed_amount(reactive_result,"H2")-.5)<1e-9 &&
              std::abs(fixed_amount(reactive_result,"e-")-.25)<1e-9 && fixed_amount(reactive_result,"H+")==.25,
              "charged FIX reactive mass action");
        check(std::abs(fraction(reactive_result,"H")*fraction(reactive_result,"H")/fraction(reactive_result,"H2")-1)<1e-9,
              "charged FIX reactive pressure and KKT");
        Species doubly_charged{"H2+2",{0,2,0,0},false,{},true,0,"synthetic",2};
        auto double_data=reactive_data;double_data.push_back(doubly_charged);
        auto double_fixed=reactive;double_fixed.fixed_species={{"H2+2",.125}};
        const auto double_result=solve(double_fixed,double_data);
        const double double_h=(-.75+std::sqrt(.75*.75+110))/10;
        check(std::abs(fixed_amount(double_result,"H")-double_h)<1e-9 &&
              std::abs(fixed_amount(double_result,"H2")-(2-double_h)/2)<1e-9 &&
              std::abs(fixed_amount(double_result,"e-")-.25)<1e-9 && fixed_amount(double_result,"H2+2")==.125,
              "doubly charged FIX analytic balance");
        Species carbon{"C",{1,0,0,0},false,{},true,0,"synthetic"};
        Species carbon_solid{"C(s)",{1,0,0,0},true,{},true,-1,"synthetic"};
        auto phase_data=plasma;phase_data.push_back(carbon);phase_data.push_back(carbon_solid);
        auto phase=req;phase.element_moles[*element_index("C")]=2;
        phase.candidates={"H","e-","Ar","C","C(s)"};phase.fixed_species={{"H+",.25}};
        const auto phase_result=solve(phase,phase_data);
        check(fixed_amount(phase_result,"C(s)")>0 && phase_result.max_kkt_residual<1e-8 &&
              std::abs(phase_result.charge_residual_mol)<1e-9,"charged FIX active phase and KKT");
        auto neutral_fixed=charged;neutral_fixed.ionized=false;neutral_fixed.candidates={"H","Ar"};
        check(rejects(neutral_fixed),"neutral calculation accepts charged FIX");
        auto infeasible=charged;infeasible.fixed_species={{"e-",2}};
        check(rejects(infeasible),"uncompensatable fixed electron accepted");
        auto no_positive=req;no_positive.candidates={"H","e-","Ar"};
        check(rejects(no_positive),"ionized FIX accepts absent positive carriers");
        auto no_electron=req;no_electron.candidates={"H","H+","Ar"};
        check(rejects(no_electron),"ionized FIX accepts absent electron");
        auto volume=req;volume.pressure_Pa=0;volume.volume_m3=1;
        const auto tv=solve(volume,plasma);
        const double k=*volume.volume_m3*standard_pressure/(gas_constant*volume.temperature_K);
        const double tv_ion=(std::sqrt(k*k+4*k)-k)/2;
        const auto tv_amount=[&](const std::string& n){for(const auto& a:tv.amounts)if(a.name==n)return a.moles;throw std::runtime_error("Missing ionized TV FIX species: "+n);};
        check(std::abs(tv_amount("H+")-tv_ion)<1e-9 && std::abs(tv_amount("e-")-tv_ion)<1e-9 &&
              std::abs(tv_amount("H")-(1-tv_ion))<1e-9 && tv_amount("Ar")==1,"ionized TV FIX analytic amounts");
        check(std::abs(tv.pressure_Pa-(2+tv_ion)*gas_constant*volume.temperature_K/(*volume.volume_m3))<1e-6 &&
              std::abs(tv.properties.ideal_gas_volume_m3-*volume.volume_m3)<1e-9 &&
              std::abs(tv.charge_residual_mol)<1e-9 && tv.max_kkt_residual<1e-8,"ionized TV FIX pressure, volume, charge and KKT");
        auto roundtrip=volume;roundtrip.volume_m3.reset();roundtrip.pressure_Pa=tv.pressure_Pa;
        const auto tp=solve(roundtrip,plasma);
        check(std::abs(tp.properties.ideal_gas_volume_m3-*volume.volume_m3)<1e-9 &&
              std::abs(fraction(tp,"H+")-fraction(tv,"H+"))<1e-9,"ionized TV FIX TP round-trip");
    }
    struct Case {double t,p,o,o2,op,om,o2p,o2m,e;};
    // Independent Cantera 3.2 VCS; ideal-gas phase, same pinned NASA9 and
    // 1 bar reference pressure. Initial O2=1; mole fractions are dimensionless.
    // VCS agrees with Cantera element_potential within 3e-7 relative in these
    // cases. Gibbs at 3000 K leaves a 2.85e-12 charge-fraction residual and
    // differs by about 4.2e-4 in the trace ionic mole fractions.
    const Case cases[]={
        {3000,10000,.29948674518909385,.70051324800997505,1.8053256615186609e-12,5.8160807184053693e-11,3.3986602070395204e-9,8.421736323068097e-12,3.3338829891939174e-9},
        {4000,10000,.95848100871701736,.041518145689709331,4.8818787365416158e-8,2.7703745350993041e-9,3.7397784936335802e-7,2.0294918007086706e-11,4.2000596727566766e-7},
        {4000,100000,.74748853673490145,.25251082322856194,5.2684823449071601e-9,1.5612843134712105e-8,3.1474978597938634e-7,8.9197325667163627e-10,3.0351345193290993e-7},
        // O2- record ends at 6000 K and is deliberately absent at 8000 K.
        {8000,10000,.98667413626926026,1.886981612046069e-5,.0066513706932494684,9.2744474661948507e-7,2.1262640601630377e-6,0,.0066525695125630125}
    };
    for(const auto& c:cases){
        Request req{};req.temperature_K=c.t;req.pressure_Pa=c.p;req.element_moles[*element_index("O")]=2;
        req.candidates={"O","O2","O+","O-","O2+"};if(c.t<=6000)req.candidates.push_back("O2-");req.candidates.push_back("e-");req.ionized=true;
        const auto result=solve(req,data);
        compare(fraction(result,"O"),c.o,"O");compare(fraction(result,"O2"),c.o2,"O2");
        compare(fraction(result,"O+"),c.op,"O+");compare(fraction(result,"O-"),c.om,"O-");
        compare(fraction(result,"O2+"),c.o2p,"O2+");if(c.t<=6000)compare(fraction(result,"O2-"),c.o2m,"O2-");
        compare(fraction(result,"e-"),c.e,"e-");
        check(result.ionized && std::abs(result.charge_residual_mol)<1e-10,"charge residual");
        check(std::abs(result.element_residuals_mol[*element_index("O")])<2e-9,"oxygen balance");
    }
    {
        // Cantera 3.2 VCS with the same NASA9 gases, 1 bar, 300 K; H/O=2.
        ElementVector atoms{};atoms[*element_index("H")]=2;atoms[*element_index("O")]=1;
        Request req{300,100000,atoms,automatic_ion_candidates(atoms,300,300,data),true};
        const auto cold=solve(req,data);
        compare(fraction(cold,"H2"),3.7814691995247486e-27,"cold ionized H2",1e-7);
        compare(fraction(cold,"O2"),1.8907331423410536e-27,"cold ionized O2",1e-7);
        compare(fraction(cold,"OH"),5.796412064818706e-33,"cold ionized OH",1e-7);
        compare(fraction(cold,"H3O+"),1.7316997261573338e-81,"cold H3O+",1e-7);
        compare(fraction(cold,"O2-"),9.930677492286321e-101,"cold O2-",1e-7);
        compare(fraction(cold,"e-"),1.7191396806321699e-81,"cold electron",1e-7);
        double pos=0,neg=0,qpos=0,qneg=0;
        for(const auto& a:cold.amounts) {
            const auto& s=find_species(data,a.name);
            const double d=s.atoms[*element_index("H")]-2*s.atoms[*element_index("O")];
            if(d>0)pos+=a.moles*d;else neg-=a.moles*d;
            if(a.charge>0)qpos+=a.moles*a.charge;else qneg-=a.moles*a.charge;
        }
        check(pos>0 && neg>0 && std::abs(std::log(pos)-std::log(neg))<1e-8,"cold ionized centered trace balance");
        check(qpos>0 && qneg>0 && std::abs(std::log(qpos)-std::log(qneg))<1e-8,"cold ionized log charge balance");
        check(std::abs(cold.element_residuals_mol[*element_index("H")])<2e-9 &&
              std::abs(cold.element_residuals_mol[*element_index("O")])<1e-9 && cold.max_kkt_residual<1e-8,"cold ionized element balance and KKT");
        const auto mu=[&](const char* n){return nasa_properties(find_species(data,n),300).g_rt+std::log(fraction(cold,n));};
        check(std::abs(mu("H2O")-mu("H2")-.5*mu("O2"))<1e-8,"cold ionized water mass action");
        check(std::abs(2*mu("OH")-mu("H2")-mu("O2"))<1e-8,"cold ionized OH mass action");
        req.pressure_Pa=0;
        req.volume_m3=cold.properties.ideal_gas_volume_m3;
        const auto restored=solve(req,data);
        compare(restored.pressure_Pa,100000,"cold steam TV pressure",1e-8);
        for(const auto& item:cold.amounts)
            compare(fraction(restored,item.name),fraction(cold,item.name),item.name.c_str(),1e-7);
    }
    // At low ionization the main gas accounts for nearly all H and O.
    // Verify both signs of the trace balance even in a multielement gas.
    for (const auto& addition : {"He","N"}) {
        ElementVector atoms{};
        const auto h=*element_index("H"),o=*element_index("O");
        atoms[h]=2;atoms[o]=1;atoms[*element_index(addition)]=1;
        Request req{1000,100000,atoms,automatic_ion_candidates(atoms,1000,1000,data),true};
        const auto pt=solve(req,data);
        req.volume_m3=pt.properties.ideal_gas_volume_m3;req.pressure_Pa=0;
        const auto vt=solve(req,data);
        compare(vt.pressure_Pa,100000,"diluted steam TV pressure",1e-8);
        double pos=0,neg=0,qpos=0,qneg=0;
        for(const auto& item:vt.amounts) {
            const auto& gas=find_species(data,item.name);
            const double d=gas.atoms[h]-2*gas.atoms[o];
            if(d>0)pos+=item.moles*d;else neg-=item.moles*d;
            if(item.charge>0)qpos+=item.moles*item.charge;else qneg-=item.moles*item.charge;
            compare(fraction(vt,item.name),fraction(pt,item.name),item.name.c_str(),1e-7);
        }
        compare(pos,neg,"diluted steam trace amounts",1e-8);
        compare(qpos,qneg,"diluted steam charge",1e-9);
    }
    // Graphite is a candidate but remains inactive in these gas states.
    // At 1000 K the CO2 dissociation and ionization balances are both tiny.
    struct CarbonCase { double temperature, oxygen, helium; };
    const CarbonCase carbon_cases[]{{1000,2,0},{1000,2,1},{5000,2,0},{5000,0,0}};
    for (const auto& sample : carbon_cases) {
        const auto c=*element_index("C"),o=*element_index("O"),he=*element_index("He");
        ElementVector atoms{};
        atoms[c]=1;atoms[o]=sample.oxygen;atoms[he]=sample.helium;
        const double t=sample.temperature;
        Request req{t,standard_pressure,atoms,automatic_ion_candidates(atoms,t,t,data),true};
        const auto verify=[&](const Result& r) {
            double excess=0,deficit=0,positive=0,negative=0;
            ElementVector total{};
            for (const auto& a:r.amounts) {
                const auto& s=find_species(data,a.name);
                for (auto i:{c,o,he}) total[i]+=s.atoms[i]*a.moles;
                const double d=2*s.atoms[c]-s.atoms[o]; // Cancel CO2 and CO2+ before summing.
                if (d>0) excess+=a.moles*d; else deficit-=a.moles*d;
                if (s.charge>0) positive+=a.moles*s.charge; else negative-=a.moles*s.charge;
            }
            for (auto i:{c,o,he}) check(std::abs(total[i]-atoms[i])<2e-9,"ionized carbon element balance");
            compare(positive,negative,"ionized carbon charge",1e-9);
            if (sample.oxygen) compare(excess,deficit,"ionized CO2 trace balance",1e-8);
            check(r.ionized && r.max_kkt_residual<1e-8 && fraction(r,"C(gr)")==0,
                  "ionized carbon gas phase and KKT");
            const auto mu=[&](const char* name) {
                return nasa_properties(find_species(data,name),t).g_rt+
                       std::log(fraction(r,name)*r.pressure_Pa/standard_pressure);
            };
            check(std::abs(mu("C+")+mu("e-")-mu("C"))<1e-8,"carbon ionization mass action");
            check(nasa_properties(find_species(data,"C(gr)"),t).g_rt>mu("C"),"unstable carbon gas");
        };
        const auto pt=solve(req,data);
        verify(pt);
        if (sample.oxygen) {
            req.pressure_Pa=0;req.volume_m3=pt.properties.ideal_gas_volume_m3;
            const auto vt=solve(req,data);
            verify(vt);
            compare(vt.pressure_Pa,standard_pressure,"ionized CO2 TV pressure",1e-8);
            compare(fraction(vt,"e-"),fraction(pt,"e-"),"ionized CO2 TV electron fraction",1e-7);
        }
    }
    // When carbon is saturated, balance the steam traces in the vapor
    // and recover the remaining carbon from the full element inventory.
    for (double t : {500.,1000.}) {
        const auto c=*element_index("C"),h=*element_index("H"),o=*element_index("O");
        ElementVector atoms{};
        atoms[c]=0.375;atoms[h]=2;atoms[o]=1;
        Request req{t,standard_pressure,atoms,automatic_ion_candidates(atoms,t,t,data),true};
        const auto pt=solve(req,data);
        req.pressure_Pa=0;req.volume_m3=pt.properties.ideal_gas_volume_m3;
        const auto vt=solve(req,data);
        compare(vt.pressure_Pa,standard_pressure,"ionized carbon and steam pressure",1e-8);
        for(const auto* r : {&pt,&vt}) {
            double graphite=0,carbon_gas=0;
            for(const auto& a:r->amounts) {
                if(a.name=="C(gr)")graphite=a.moles;
                else carbon_gas+=find_species(data,a.name).atoms[c]*a.moles;
            }
            check(std::abs(graphite+carbon_gas-atoms[c])<1e-9 &&
                  (t==500 ? graphite>0 : graphite==0),"ionized carbon and steam phases");
            check(r->ionized && r->max_kkt_residual<1e-8 && fraction(*r,"e-")>0,
                  "ionized carbon and steam KKT");
        }
    }
    // At 300 K initial ion weights underflow, although the converged
    // equilibrium has representable positive amounts. Reference: Cantera
    // 3.2 VCS with the same NASA9 records, P=1 bar, initial N2:O2=2:1.
    Request air{};air.temperature_K=300;air.pressure_Pa=100000;air.ionized=true;
    air.element_moles[*element_index("N")]=4;air.element_moles[*element_index("O")]=2;
    air.candidates=automatic_ion_candidates(air.element_moles,300,300,data);
    const auto cold=solve(air,data);
    compare(fraction(cold,"N2"),.6666666666329084,"300 K N2",1e-8);
    compare(fraction(cold,"O2"),.3333333331645427,"300 K O2",1e-8);
    compare(fraction(cold,"NO"),2.679720843324314e-16,"300 K NO",1e-7);
    compare(fraction(cold,"NO2"),2.02548583571217e-10,"300 K NO2",1e-7);
    compare(fraction(cold,"N2O"),3.1877691483310637e-19,"300 K N2O",1e-7);
    compare(fraction(cold,"NO3"),8.506750341256598e-22,"300 K neutral NO3",1e-7);
    compare(fraction(cold,"N2O3"),2.4140304382268667e-26,"300 K N2O3",1e-7);
    compare(fraction(cold,"N2O5"),1.2536413645673246e-22,"300 K N2O5",1e-7);
    compare(fraction(cold,"NO3-"),1.279535531423896e-64,"300 K NO3-",1e-7);
    compare(fraction(cold,"e-"),1.3919926432723997e-108,"300 K electron",1e-7);
    double pos=0,neg=0,element_pos=0,element_neg=0;
    for(const auto& a:cold.amounts) {
        check(a.condensed || a.moles>0,"300 K final trace amount underflow");
        if(a.charge>0)pos+=a.moles*a.charge;
        else if(a.charge<0)neg-=a.moles*a.charge;
        const auto& s=find_species(data,a.name);
        const double centered=s.atoms[*element_index("N")]-2*s.atoms[*element_index("O")];
        if(centered>0)element_pos+=a.moles*centered;else element_neg-=a.moles*centered;
    }
    check(pos>0 && neg>0 && std::abs(pos-neg)<1e-9*std::max(pos,neg),"300 K charge balance");
    check(element_pos>0 && element_neg>0 && std::abs(std::log(element_pos)-std::log(element_neg))<1e-8,"300 K N/O centered balance");
    check(std::abs(cold.element_residuals_mol[*element_index("N")])<4e-9 &&
          std::abs(cold.element_residuals_mol[*element_index("O")])<2e-9 && cold.max_kkt_residual<1e-8,"300 K element balance and KKT");
    // Independently check the N2 + O2 <-> 2 NO mass-action equation.
    const double reaction=2*std::log(fraction(cold,"NO"))-std::log(fraction(cold,"N2"))-std::log(fraction(cold,"O2"))
        +2*nasa_properties(find_species(data,"NO"),300).g_rt-nasa_properties(find_species(data,"N2"),300).g_rt-nasa_properties(find_species(data,"O2"),300).g_rt;
    check(std::abs(reaction)<1e-8,"300 K NO mass action");
    bool infeasible=false;
    try {Request q{300,100000,{0,0,1,2},{"N2O","N2"}};(void)solve(q,data);}
    catch(const std::runtime_error&){infeasible=true;}
    check(infeasible,"N/O structural zero accepted as positive species");
    bool capped=false;try{(void)solve_with_iteration_limit(air,data,1);}catch(const std::runtime_error&){capped=true;}
    check(capped,"N/O iteration limit ignored");
    // ASTRA EXAMPLE4 element inventory, 1 kg basis, full candidate set over
    // 1000--4000 K. Independent Cantera 3.2 VCS with the same NASA9 data and
    // negligible condensed volume gives the HP point below. At 1000 K VCS
    // instead finds only C(gr), Mg(L), MgCl2(L), with no gas phase.
    HPRequest ex4{};ex4.pressure_Pa=1e7;ex4.enthalpy_J=-322000;
    ex4.minimum_K=2400;ex4.maximum_K=4000;ex4.ionized=true;
    ex4.element_moles[*element_index("C")]=14.767151554291924;
    ex4.element_moles[*element_index("Mg")]=12.305959628576604;
    ex4.element_moles[*element_index("Cl")]=14.767151554291924;
    ex4.candidates={"C(gr)","C","C2","C3","Cl","Cl2","C4","C5","CCl","CCl2","CCl3","CCl4","C2Cl","C2Cl2","C2Cl3","C2Cl4","C2Cl6","Mg","Mg2","MgCl","MgCl2","Mg(L)","MgCl2(L)","C+","C-","C2+","C2-","Cl+","Cl-","e-","Mg+","MgCl+"};
    const auto hp=solve_hp(ex4,data);
    check(std::abs(hp.tp_result.temperature_K-2541.189909)<.001,"EXAMPLE4 HP temperature");
    check(std::abs(hp.enthalpy_residual_J)<=1.00001e-8*hp.energy_scale_J,"EXAMPLE4 HP energy");
    const auto amount=[&](const std::string& name){for(const auto& a:hp.tp_result.amounts)if(a.name==name)return a.moles;throw std::runtime_error("EXAMPLE4 missing "+name);};
    check(std::abs(amount("MgCl2")-5.4567590352764945)<1e-6,"EXAMPLE4 MgCl2 versus Cantera");
    check(std::abs(amount("MgCl2(L)")-1.1839655200513566)<1e-6,"EXAMPLE4 MgCl2(L) versus Cantera");
    check(hp.tp_result.max_kkt_residual<1e-8 && std::abs(hp.tp_result.charge_residual_mol)<1e-12,"EXAMPLE4 KKT and charge");
    Request low{};low.temperature_K=1000;low.pressure_Pa=ex4.pressure_Pa;low.element_moles=ex4.element_moles;low.candidates=ex4.candidates;low.ionized=true;
    const auto ex4_cold=solve(low,data);
    check(ex4_cold.ionized && ex4_cold.charge_residual_mol==0 && ex4_cold.properties.ideal_gas_volume_m3==0 &&
          ex4_cold.amounts.size()==low.candidates.size() && ex4_cold.max_kkt_residual<1e-8,"EXAMPLE4 cold condensate");
    const double chloride=low.element_moles[*element_index("Cl")]/2;
    for(const auto& a:ex4_cold.amounts) {
        const double expected=a.name=="C(gr)" ? low.element_moles[*element_index("C")] :
            a.name=="MgCl2(L)" ? chloride : a.name=="Mg(L)" ? low.element_moles[*element_index("Mg")]-chloride : 0.;
        check(std::abs(a.moles-expected)<1e-11,"EXAMPLE4 cold amount versus Cantera");
    }
    for(double r:ex4_cold.element_residuals_mol)check(std::abs(r)<1e-11,"EXAMPLE4 cold balance");
    check(std::isfinite(ex4_cold.properties.enthalpy_J) && std::isfinite(ex4_cold.properties.entropy_J_per_K),
          "EXAMPLE4 cold properties");
    std::cout<<"NASA9 oxygen ions versus Cantera: PASS\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
