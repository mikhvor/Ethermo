#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using namespace ethermo;

void check(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}
template<class Fn> void rejects(Fn call, std::string_view expected) {
    try { call(); }
    catch (const std::runtime_error& error) {
        if (std::string_view(error.what()).find(expected) != expected.npos) return;
        throw;
    }
    throw std::runtime_error("expected rejection");
}
ElementVector inputs(std::initializer_list<std::string_view> names) {
    ElementVector vector{};
    for (auto name : names) vector[*element_index(name)]=1;
    return vector;
}
// Synthetic coefficients are exact binary fractions. No local database is needed for these tests.
void set_word(std::string& data, unsigned index, unsigned field, std::uint32_t bits) {
    const auto offset=(index/44)*3520+(index%44)*4+field*176;
    for (unsigned i=0; i<4; ++i) data.at(offset+i)=static_cast<char>((bits>>(8*i))&255);
}
void record(std::string& data, unsigned index, std::uint32_t identity, std::uint32_t counts,
            float low=300, float high=6000) {
    const float row[]{low,high,64,5,.25f,-.5f,.5f,-.25f,.125f,-2000};
    for (unsigned i=0; i<10; ++i) {
        std::uint32_t bits{};
        std::memcpy(&bits,&row[i],sizeof(bits));
        set_word(data,index,i,bits);
    }
    set_word(data,index,18,identity);
    set_word(data,index,19,counts);
}
void check_ionized_catalog(std::string data) {
    const auto noble=inputs({"He","Ne","Ar","Kr","Xe"});
    record(data,150,310000000,101000000);
    record(data,151,318000000,101000000,300,2000);
    record(data,152,318000000,101000000,2000,6000);
    record(data,153,336000000,101000000);
    record(data,154,354000000,101000000,300,1750);
    record(data,155,354000000,101000000,1750,6000);
    set_word(data,155,2,0x42300000); // Different synthetic f1 in the second Xe+ interval.
    const auto catalog=read_astra_bas_ionized_noble_gases(data,noble);
    check(catalog.size()==12, "incomplete noble gas catalog");
    const std::vector<std::string> ordered_names{"He+","He","Ne","Ar","Kr","Xe","Xe2","Ne+","Ar+","Kr+","Xe+","e-"};
    for (std::size_t i=0; i<catalog.size(); ++i)
        check(catalog[i].name==ordered_names[i],"species order must follow the first catalog row");
    for (const auto& species : catalog) {
        if (species.name=="e-") continue;
        const auto count=species.name=="Xe2" || species.name=="Ar+" || species.name=="Xe+" ? 2U : 1U;
        check(species.reference=="local_astra_bas_unverified" && !species.condensed && !species.synthetic &&
              species.charge==(species.name.back()=='+'?1:0) && species.intervals.size()==count,
              "noble gas charge, provenance or interval count");
        if (species.charge) {
            const auto& neutral=find_species(catalog,species.name.substr(0,species.name.size()-1));
            check(species.atoms==neutral.atoms,"ion and neutral must have the same atoms");
        }
    }
    const auto& dimer=find_species(catalog,"Xe2");
    const auto& xe=find_species(catalog,"Xe+");
    check(dimer.intervals[0].maximum_K==1500 && dimer.intervals[1].minimum_K==1500 &&
          xe.intervals[0].maximum_K==1750 && xe.intervals[1].minimum_K==1750 &&
          xe.intervals[0].coefficients!=xe.intervals[1].coefficients, "source interval order or coefficients lost");
    const auto& electron=find_species(catalog,"e-");
    const auto& pinned=find_species(nasa_species(),"e-");
    check(electron.charge==pinned.charge && electron.charge==-1 && electron.atoms==pinned.atoms &&
          electron.reference==pinned.reference && electron.condensed==pinned.condensed &&
          electron.synthetic==pinned.synthetic && electron.synthetic_g_rt==pinned.synthetic_g_rt &&
          electron.intervals.size()==pinned.intervals.size(), "electron identity or provenance");
    for (std::size_t i=0; i<pinned.intervals.size(); ++i) {
        const auto& a=electron.intervals[i]; const auto& b=pinned.intervals[i];
        check(a.minimum_K==b.minimum_K && a.maximum_K==b.maximum_K && a.coefficients==b.coefficients &&
              a.origin==b.origin,"pinned electron data changed");
    }
    check(read_astra_bas_gases(data,noble).size()==7, "neutral row entry point now exposes ions");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,inputs({"O","He"}));},"unsupported input element");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,{});},"empty");
    auto bad=data;
    set_word(bad,15,18,0); // Missing He+
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"missing");
    bad=data; set_word(bad,15,18,402000000); // Negative atom
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"charge");
    bad=data; set_word(bad,15,19,201000000); // Doubly charged
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"charge");
    bad=data; record(bad,443,354000000,102000000); // Xe2+
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"unrecognized ion");
    bad=data; record(bad,443,400000000,100000000); // Unexpected atom-free ion
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"atom-free");
    bad=data; record(bad,443,302000000,101000000);
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"duplicate");
    bad=data; record(bad,155,354000000,101000000,1760,6000);
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"discontinuous");
    bad=data; set_word(bad,151,4,0x7f800000);
    rejects([&]{read_astra_bas_ionized_noble_gases(bad,noble);},"numeric field");
}
}

int main() try {
    std::string data(422400,'\0');
    record(data,21,202000000,1000000);           // He
    record(data,47,210000000,1000000);           // Ne
    record(data,52,218000000,1000000);           // Ar
    record(data,77,236000000,1000000);           // Kr
    record(data,101,254000000,1000000);          // Xe
    record(data,102,254000000,2000000,300,1500); // Xe2
    record(data,5279,254000000,2000000,1500,6000);
    record(data,15,302000000,101000000);         // An ion
    record(data,49,102000000,1000000);           // A condensed row
    check_ionized_catalog(data);
    const auto helium=inputs({"He"});
    const auto pure=read_astra_bas_gases(data,helium);
    const auto text=parse_astra_thermo_records("He,300,6000,64,5,.25,-.5,.5,-.25,.125,-2000;ENDEND");
    check(pure.size()==1 && pure[0].name=="He" && !pure[0].condensed && pure[0].charge==0 &&
          pure[0].reference=="local_astra_bas_unverified" && text[0].reference=="user_supplied_astra_unverified" &&
          pure[0].intervals[0].coefficients==text[0].intervals[0].coefficients, "binary and text records disagree");
    const auto noble=read_astra_bas_gases(data,inputs({"He","Ne","Ar","Kr","Xe"}));
    check(noble.size()==7 && noble[5].name=="Xe2" && noble[6].name=="Xe2" &&
          noble[5].intervals[0].maximum_K==1500 && noble[6].intervals[0].minimum_K==1500, "xenon intervals missing");

    auto bad=data;
    bad.pop_back();
    rejects([&]{read_astra_bas_gases(bad,helium);},"size");
    bad=data; set_word(bad,21,18,102000000);
    rejects([&]{read_astra_bas_gases(bad,helium);},"missing");
    bad=data; set_word(bad,21,19,3000000);
    rejects([&]{read_astra_bas_gases(bad,helium);},"unrecognized");
    bad=data; record(bad,930,202000000,1000000);
    rejects([&]{read_astra_bas_gases(bad,helium);},"duplicate");
    bad=data; set_word(bad,21,3,0x7fc00000);
    rejects([&]{read_astra_bas_gases(bad,helium);},"numeric field");
    bad=data; record(bad,21,202000000,1000000,400,300);
    rejects([&]{read_astra_bas_gases(bad,helium);},"temperature");
    for (float next : {300.f,1499.f,1501.f}) {
        bad=data; record(bad,5279,254000000,2000000,next,6000);
        rejects([&]{read_astra_bas_gases(bad,inputs({"Xe"}));},"discontinuous");
    }
    rejects([&]{read_astra_bas_gases(data,inputs({"C"}));},"unsupported input element");
    auto invalid=helium;
    invalid[*element_index("He")]=std::numeric_limits<double>::quiet_NaN();
    rejects([&]{read_astra_bas_gases(data,invalid);},"amount");

    unsigned index=610;
    const auto water_gas=[&](std::uint32_t code,std::uint32_t counts, bool two) {
        record(data,index++,code,counts,300,two?1800.f:6000.f);
        if (two) record(data,index++,code,counts,1800,6000);
    };
    water_gas(201080000,2010000,false); water_gas(208010000,1010000,true);
    water_gas(201000000,2000000,true);  water_gas(208000000,2000000,true);
    water_gas(201000000,1000000,false); water_gas(208000000,1000000,false);
    water_gas(201080000,1020000,false); water_gas(201080000,2020000,true);
    water_gas(208000000,3000000,true);
    record(data,index,101080000,2020000); // Condensed form has the same composition as gas
    const auto steam=read_astra_bas_gases(data,inputs({"H","O","He"}));
    check(steam.size()==15 && std::all_of(steam.begin(),steam.end(),[](const auto& species){
        return !species.condensed && species.charge==0;
    }),"steam gas inventory or phase");
    validate_astra_user_species(steam);
    for (const auto& name : {"OH","HO2"}) {
        const auto row=std::find_if(steam.begin(),steam.end(),[&](const Species& sp){return sp.name==name;});
        check(row!=steam.end() && row->atoms[*element_index("H")]==1 &&
              row->atoms[*element_index("O")]==(row->name=="OH"?1:2) && row->atoms[*element_index("Ho")]==0,
              "binary catalog product name or elemental composition");
        auto wrong=*row; wrong.atoms[*element_index("Ho")]=1;
        rejects([&]{validate_astra_user_species({wrong});},"disagree");
        wrong=*row; wrong.reference="unknown";
        rejects([&]{validate_astra_user_species({wrong});},"unsupported");
    }
    std::cout << "ASTRA.BAS gas parser checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
