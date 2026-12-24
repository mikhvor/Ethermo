#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <utility>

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
void add_noble_ions(std::string& data) {
    record(data,150,310000000,101000000);
    record(data,151,318000000,101000000,300,2000);
    record(data,152,318000000,101000000,2000,6000);
    record(data,153,336000000,101000000);
    record(data,154,354000000,101000000,300,1750);
    record(data,155,354000000,101000000,1750,6000);
    set_word(data,155,2,0x42300000); // Different synthetic f1 in the second Xe+ interval.
}
void check_ionized_catalog(std::string data) {
    const auto noble=inputs({"He","Ne","Ar","Kr","Xe"});
    add_noble_ions(data);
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
    const auto xenon=read_astra_bas_ionized_noble_gases(data,inputs({"Xe"}));
    check(xenon.size()==4 && xenon[0].name=="Xe" && xenon[1].name=="Xe2" &&
          xenon[2].name=="Xe+" && xenon[3].name=="e-", "xenon oxides leaked into ionized xenon");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,inputs({"Xe","O"}));},"unsupported input element");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,inputs({"O","He"}));},"unsupported input element");
    for (const auto* element : {"H","N","C","Mg","Ca"}) {
        rejects([&]{read_astra_bas_ionized_noble_gases(data,inputs({element}));},"unsupported input element");
        rejects([&]{read_astra_bas_ionized_noble_gases(data,inputs({"He",element}));},"unsupported input element");
    }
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

void check_xenon_oxides(const std::string& data) {
    const auto xe=inputs({"Xe"}), oxygen=inputs({"O"}), both=inputs({"Xe","O"});
    const auto complete=read_astra_bas_gases(data,both);
    check(complete.size()==10 && select_astra_records(complete,1500,false).size()==7,
          "Xe/O must contain Xe, Xe2, O, O2, O3 and both xenon oxides");
    check(complete[0].name=="XeO4" && complete[1].name=="XeO3",
          "xenon oxide source order lost at a block boundary");
    for (unsigned index : {87U,88U}) {
        const auto& row=complete[index-87];
        auto expected=both;
        expected[*element_index("O")]=index==87 ? 4 : 3;
        check(row.atoms==expected && row.charge==0 && !row.condensed &&
              row.intervals.size()==1 && row.reference=="local_astra_bas_unverified",
              "invalid xenon oxide composition, phase or provenance");
        auto bad=data;
        set_word(bad,index,18,0);
        rejects([&]{read_astra_bas_gases(bad,both);},std::string("missing gas intervals for ")+row.name);
        bad=data;
        set_word(bad,index,2,0x7fc00000);
        rejects([&]{read_astra_bas_gases(bad,both);},"numeric field");
        check(read_astra_bas_gas_mixtures(bad,{xe,oxygen}).size()==8,
              "separate Xe and O inventories requested a joint oxide");
        bad=data;
        record(bad,5278,254080000,index==87 ? 1040000 : 1030000);
        rejects([&]{read_astra_bas_gases(bad,both);},"duplicate");
    }
    check(read_astra_bas_gases(data,xe).size()==3 && read_astra_bas_gases(data,oxygen).size()==5,
          "pure Xe or O unexpectedly requested a xenon oxide");
    check(read_astra_bas_gas_mixtures(data,{oxygen,both,xe}).size()==complete.size(),
          "joint Xe/O inventory lost or repeated oxide rows");
    auto unknown=data;
    record(unknown,5278,254080000,1050000);
    rejects([&]{read_astra_bas_gases(unknown,both);},"unrecognized neutral");
}

void check_ionized_mixtures(std::string data, unsigned ch3o);
void check_ch_catalog(std::string data) {
    const auto ch=inputs({"C","H"}), cho=inputs({"C","H","O"}), chn=inputs({"C","H","N"});
    const auto chno=inputs({"C","H","N","O"}), hno=inputs({"H","N","O"}), cno=inputs({"C","N","O"});
    const auto all=inputs({"C","H","N","O","He","Ne","Ar","Kr","Xe"});
    struct FixtureGas {
        const char* name;
        std::uint32_t code, counts;
        unsigned rows;
    };
    const FixtureGas additions[] = {
        {"CH",206010000,1010000,2}, {"CH2",206010000,1020000,1}, {"CH3",206010000,1030000,1},
        {"CH4",206010000,1040000,2}, {"C2H",206010000,2010000,1}, {"C2H2",206010000,2020000,2},
        {"C2H3",206010000,2030000,2}, {"C2H4",206010000,2040000,2}, {"C2H5",206010000,2050000,2},
        {"C2H6",206010000,2060000,2}, {"C3H",206010000,3010000,2}, {"C3H4",206010000,3040000,3},
        {"C3H6",206010000,3060000,3}, {"C3H8",206010000,3080000,2}, {"C4H",206010000,4010000,2},
        {"C4H2",206010000,4020000,2}, {"C4H4",206010000,4040000,3}, {"C4H6",206010000,4060000,3},
        {"C4H8",206010000,4080000,2}, {"C4H10",206010000,4100000,2}, {"C5H6",206010000,5060000,3},
        {"C5H8",206010000,5080000,2}, {"C5H10",206010000,5100000,3}, {"C5H12",206010000,5120000,2},
        {"C6H6",206010000,6060000,3}, {"C6H8",206010000,6080000,3}, {"C6H10",206010000,6100000,3},
        {"C6H12",206010000,6120000,3}, {"C6H14",206010000,6140000,2},
        {"CHO",206010800,1010100,2}, {"CHO2",206010800,1010200,2}, {"CH2O",206010800,1020100,2},
        {"CH2O2",206010800,1020200,2}, {"CH3O",206010800,1030100,4}, {"CH4O",206010800,1040100,2},
        {"C2H4O2",206010800,2040200,2}, {"C2H6O",206010800,2060100,2}, {"C3H6O",206010800,3060100,3},
        {"C4H8O",206010800,4080100,2}, {"C2H4O",206010800,2040100,2},
        {"HCN",201060700,1010100,1}, {"HNC",201070600,1010100,1}, {"C2HN",206010700,2010100,1},
        {"C3HN",206010700,3010100,2}, {"C5HN",206010700,5010100,2}, {"C7HN",206010700,7010100,2},
        {"C9HN",206010700,9010100,2}
    };
    constexpr unsigned start=3000;
    unsigned next=start, ch3o=0;
    for (const auto& gas : additions) {
        const bool repeat=std::string_view(gas.name)=="CH3O";
        if (repeat) ch3o=next;
        const unsigned width=repeat ? 2 : gas.rows;
        for (unsigned i=0;i<gas.rows;++i) {
            const unsigned j=i%width;
            record(data,next,gas.code,gas.counts,j==0?300.f:(j==1?1800.f:3600.f),
                   j+1==width?6000.f:(j==0?1800.f:3600.f));
            if (repeat) {
                for (unsigned field=4;field<=8;++field) set_word(data,next,field,0);
                set_word(data,next,3,0x40a00000U+i*0x200000U); // Cp = 5, 6, 7, 8 cal/(mol K).
            }
            ++next;
        }
    }
    record(data,3200,106000000,1000000); // C(c)
    record(data,3201,107010800,2040300); // N2H4O3(c)
    record(data,3202,306010000,101010000); // CH+
    for (unsigned i=3200;i<=3202;++i) set_word(data,i,3,0x7fc00000);
    auto verify=[&](const ElementVector& inventory,std::size_t rows,std::size_t gases) {
        const auto catalog=read_astra_bas_gases(data,inventory);
        check(catalog.size()==rows && select_astra_records(catalog,1000,false).size()==gases,
              "incomplete C/H gas catalog or unexpected phase");
    };
    verify(ch,75,36);
    verify(inputs({"C","H","He","Ne","Ar","Kr","Xe"}),82,42);
    verify(cho,118,58);
    verify(chn,111,57);
    verify(chno,176,91);
    verify(all,185,99);
    const auto complete=read_astra_bas_gases(data,chno);
    const auto& hcn=find_species(complete,"HCN");
    const auto& hnc=find_species(complete,"HNC");
    check(hcn.atoms==chn && hnc.atoms==chn && hcn.name!=hnc.name,"HCN/HNC order or stoichiometry");
    check(find_species(complete,"C6H14").atoms[*element_index("H")]==14,"two-digit H count");
    next=start;
    for (const auto& gas : additions) {
        check(std::count_if(complete.begin(),complete.end(),[&](const Species& row){return row.name==gas.name;})
              ==gas.rows,"incorrect C/H interval count");
        auto bad=data;
        set_word(bad,next+gas.rows-1,18,0);
        rejects([&]{read_astra_bas_gases(bad,chno);},std::string("missing gas intervals for ")+gas.name);
        bad=data; set_word(bad,next,4,0x7f800000);
        rejects([&]{read_astra_bas_gases(bad,chno);},"numeric field");
        bad=data; record(bad,5278,gas.code,gas.counts);
        rejects([&]{read_astra_bas_gases(bad,chno);},"duplicate");
        next+=gas.rows;
    }
    std::vector<Species> rows;
    for (const auto& row : complete) if (row.name=="CH3O") rows.push_back(row);
    for (unsigned i=0;i<4;++i) {
        const auto props=nasa_properties(rows.at(i),i%2 ? 2000 : 1000);
        check(std::abs(props.cp_J_mol_K-(5+i)*4.184)<1e-10,"CH3O source order or fit changed");
        for (bool lower : {false,true}) {
            auto bad=data;
            const float lo=i%2 ? 1800.f : 300.f, hi=i%2 ? 6000.f : 1800.f;
            record(bad,ch3o+i,206010800,1030100,lower ? lo+1 : lo,lower ? hi : hi-1);
            rejects([&]{read_astra_bas_gases(bad,cho);},"discontinuous");
        }
    }
    for (double t : {300.,1800.,1801.,6000.}) {
        const auto selected=select_astra_records(rows,t,false);
        check(selected.size()==1 && selected[0].rows==std::vector<std::size_t>{0,1,2,3} &&
              selected[0].active_row==std::optional<std::size_t>{t<=1800 ? 0U : 1U},
              "CH3O must use the first covering row");
    }
    auto bad=data;
    record(bad,ch3o+2,206010800,1030100,300,1900);
    record(bad,ch3o+3,206010800,1030100,1900,6000);
    rejects([&]{read_astra_bas_gases(bad,cho);},"discontinuous");
    bad=data; record(bad,5278,206010708,1010101);
    rejects([&]{read_astra_bas_gases(bad,chno);},"unrecognized neutral");
    const auto separate=read_astra_bas_gas_mixtures(bad,{cno,hno,cno});
    check(separate.size()==75,"separate C/N/O and H/N/O catalogs must share N/O rows only");
    for (const auto& row : separate)
        check(!row.atoms[*element_index("C")] || !row.atoms[*element_index("H")],
              "separate inventories created a C/H compound");
    check(read_astra_bas_gas_mixtures(data,{chno,cho,ch,chn}).size()==complete.size(),
          "overlapping C/H inventories duplicated a record");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,ch);},"unsupported input element");
    check_ionized_mixtures(std::move(data),ch3o);
}

void check_interval_boundary() {
    constexpr double split=1800;
    const double below=std::nextafter(split,300.), above=std::nextafter(split,6000.);
    Species gas{};
    gas.name="He";
    gas.atoms=inputs({"He"});
    gas.intervals={{300,split,{0,0,2}}, {split,6000,{0,0,4}}};
    for (bool bas : {true,false}) {
        gas.reference=bas ? "local_astra_bas_unverified" : find_species(nasa_species(),"He").reference;
        const auto verify=[&](double temperature,std::size_t index) {
            check(thermo_interval_at(gas,temperature)==&gas.intervals[index],"wrong interval at a shared boundary");
            const auto properties=nasa_properties(gas,temperature);
            const double cp=(index==0 ? 2 : 4)*gas_constant;
            check(std::abs(properties.cp_J_mol_K-cp)<1e-12 && std::abs(properties.h_J_mol-cp*temperature)<1e-8,
                  "property evaluator and interval selection disagree");
        };
        verify(below,0);
        verify(split,bas ? 0 : 1);
        verify(above,1);
        check(crosses_thermo_boundary(gas,split,below,split)==!bas &&
              crosses_thermo_boundary(gas,split,split,above)==bas,
              "wrong continuity check at a search endpoint");
        check(crosses_thermo_boundary(gas,split,below,above) &&
              !crosses_thermo_boundary(gas,split,split,split) &&
              !crosses_thermo_boundary(gas,split,300,below) &&
              !crosses_thermo_boundary(gas,split,above,6000),
              "wrong continuity check inside or outside the search range");
    }
}

void check_single_transition() {
    std::string bytes(422400,'\0');
    record(bytes,3077,156000000,1000000,300,1000);
    record(bytes,3078,156000000,1000000,1000,3000);
    record(bytes,3080,156000000,1000000,3000,6000);
    record(bytes,3081,256000000,1000000);
    set_word(bytes,3078,3,0x40c00000); // Distinguish the three Cp polynomials.
    set_word(bytes,3080,3,0x40e00000);
    auto raw=decode_astra_bas_index(bytes,{inputs({"Ba"})},false,false);
    auto grouped=decode_astra_bas_index(bytes,{inputs({"Ba"})},false,true);
    auto& phase=grouped.species.at(0);
    check(!phase.astra_transition_fits && !raw.species.at(0).astra_transition_fits &&
          thermo_interval_at(phase,1000)==&phase.intervals[0],"synthetic BAS enabled a transition by name");
    // Test the same isolated join in a direct lookup, a grouped catalog
    // and a search compiled from separate source rows.
    const auto pair=std::make_shared<const std::vector<Interval>>(phase.intervals.begin(),phase.intervals.begin()+2);
    phase.astra_transition_fits=pair;
    for(auto& row:raw.species)if(row.condensed)row.astra_transition_fits=pair;
    auto groups=group_astra_records(raw.species,false,{},&raw.index);
    const auto inverse=astra_inverse_species(raw.species,groups.at(0),false,300,6000);
    for(double t:{999.5,1000.,1000.5,2999.5,3000.,3000.5}) {
        locate_astra_intervals(raw.species,t,groups,{});
        const std::size_t index=t<1000 ? 0 : t<=3000 ? 1 : 2;
        check(groups.at(0).active_row==index && thermo_interval_at(phase,t)==&phase.intervals[index] &&
              thermo_interval_at(inverse,t)==&inverse.intervals[index],"single BAS join changed table precedence");
        const auto cp=nasa_properties(phase,t).cp_J_mol_K;
        check(cp==nasa_properties(raw.species.at(index),t).cp_J_mol_K &&
              cp==nasa_properties(inverse,t).cp_J_mol_K,"transition lost in one-row or inverse selection");
        if(t>=2999) {
            auto plain=phase;
            plain.astra_transition_fits.reset();
            check(cp==nasa_properties(plain,t).cp_J_mol_K,"ordinary neighbouring join was blended");
        }
    }
    check(astra_transition_boundaries(inverse)==std::vector<double>{
        std::nextafter(999.f,1000.f),1000,std::nextafter(1000.f,1001.f),1001},
        "inverse search added cuts for the wrong BAS join");
    const auto overlay=parse_astra_thermo_records("K*Ba,900,1000,45,5,0,0,0,0,0,0;ENDEND");
    const auto merged=astra_inverse_species(overlay,{{0},{},&phase,phase.name},true,300,6000);
    check(!astra_transition_active(merged,1000) && astra_transition_active(merged,1000.5) &&
          nasa_properties(merged,1000).cp_J_mol_K==nasa_properties(overlay.front(),1000).cp_J_mol_K &&
          nasa_properties(merged,3000).cp_J_mol_K==nasa_properties(phase,3000).cp_J_mol_K,
          "Incomp must own its endpoint and preserve unrelated BAS joins");
}

void check_grouped_neutral_mixtures(const std::string& data) {
    const auto verify=[&](const std::vector<ElementVector>& compositions,std::size_t count) {
        const auto rows=read_astra_bas_neutral_mixtures(data,compositions);
        const auto catalog=read_astra_bas_grouped_neutral_mixtures(data,compositions);
        auto expected=astra_bas_neutral_names(compositions);
        std::vector<std::string> names;
        for (const auto& row : rows)
            if (std::find(names.begin(),names.end(),row.name)==names.end()) names.push_back(row.name);
        check(names.size()==count && catalog.size()==count,"grouped neutral catalog is incomplete");
        for (std::size_t i=0;i<catalog.size();++i) {
            const auto& s=catalog[i];
            check(s.name==names[i] && !s.charge && !s.synthetic && s.reference=="local_astra_bas_unverified" &&
                  s.condensed==(s.name=="C(c)"),"grouped neutral identity, order or phase");
            std::size_t n=0;
            for (const auto& row : rows) if (row.name==s.name) {
                if ((s.name=="C2N" && n==1) || (s.name=="CH3O" && n==2)) break;
                const auto& source=row.intervals.at(0);
                const auto& interval=s.intervals.at(n++);
                check(s.atoms==row.atoms && interval.minimum_K==source.minimum_K &&
                      interval.maximum_K==source.maximum_K && interval.coefficients==source.coefficients &&
                      interval.origin==source.origin,"grouped neutral interval differs from first source fit");
            }
            check(s.intervals.size()==n,"grouped neutral catalog retained a repeated fit");
        }
        std::sort(expected.begin(),expected.end());
        std::sort(names.begin(),names.end());
        check(names==expected,"neutral names disagree with the source rows");
    };
    verify({inputs({"He","Ar"})},2);
    verify({inputs({"C","H","N","O","He","Ne","Ar","Kr","Xe"})},100);
    const auto carbon=inputs({"C"}), hno=inputs({"H","N","O"});
    verify({carbon,hno,carbon},35);
    auto bad=data;
    set_word(bad,15,2,0x7fc00000); // Unused He+ cannot invalidate the neutral gas.
    check(read_astra_bas_grouped_neutral_mixtures(bad,{inputs({"He"})}).size()==1,"unexpected ion dependency");
    rejects([&]{astra_bas_neutral_names({hno,inputs({"S"})});},"unsupported input element");
    rejects([&]{astra_bas_neutral_names({});},"empty");
}

void check_chlorides(std::string data) {
    const auto metals=inputs({"Li","Na","K","Cl"});
    const auto noble_mix=inputs({"Li","Na","K","Cl","He","Ne","Ar","Kr","Xe"});
    const auto all_salts=inputs({"Li","Na","K","Ca","Mg","Cl","N","He","Ne","Ar","Kr","Xe"});
    const auto chno=inputs({"C","H","N","O","He","Ne","Ar","Kr","Xe"});
    const auto invalid=inputs({"Cl","H","Ar"});
    check(astra_bas_supports_inventory(noble_mix) && astra_bas_supports_inventory(chno) &&
          astra_bas_supports_inventory(all_salts) && !astra_bas_supports_inventory(inputs({"Ca","O"})) &&
          !astra_bas_supports_inventory(inputs({"Mg","C","Cl"})) &&
          !astra_bas_supports_inventory({}) && !astra_bas_supports_inventory(invalid) &&
          !astra_bas_supports_inventory(inputs({"K","O"})) && !astra_bas_supports_inventory(inputs({"S"})),
          "BAS inventory families must be checked per composition");
    auto negative=metals;
    negative[*element_index("K")]=-1;
    check(!astra_bas_supports_inventory(negative),"negative alkali amount accepted");
    rejects([&]{astra_bas_neutral_names({invalid});},"unsupported input element");
    rejects([&]{read_astra_bas_ionized_mixtures(data,{invalid});},"unsupported input element");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,metals);},"unsupported input element");
    check(astra_bas_neutral_row_limit()==234 && astra_bas_condensed_row_limit()==36 &&
          astra_bas_condensed_intervals("CaCl2(c)")==3 && astra_bas_condensed_intervals("Mg3N2(c)")==2 &&
          astra_bas_condensed_intervals("Li3N(c)")==3 &&
          astra_bas_condensed_intervals("C(c)")==astra_bas_carbon_intervals &&
          !astra_bas_condensed_intervals("NaCl") && !astra_bas_condensed_intervals("Cl(c)"),
          "BAS row limits or unknown condensate lookup");

    struct Fixture {const char* name; unsigned code, counts, intervals;};
    const Fixture species[]{
        {"Cl",217000000,1000000,1}, {"Cl2",217000000,2000000,2},
        {"Li",203000000,1000000,2}, {"Li2",203000000,2000000,2},
        {"Na",211000000,1000000,2}, {"Na2",211000000,2000000,2}, {"K",219000000,1000000,2},
        {"LiCl",203170000,1010000,2}, {"Li2Cl2",203170000,2020000,1}, {"Li3Cl3",203170000,3030000,1},
        {"NaCl",211170000,1010000,2}, {"Na2Cl2",211170000,2020000,1}, {"Na3Cl3",211170000,3030000,1},
        {"KCl",219170000,1010000,1}, {"K2Cl2",219170000,2020000,1},
        {"LiNa",203110000,1010000,2}, {"LiNaCl2",203111700,1010200,1},
        {"LiK",203190000,1010000,2}, {"LiKCl2",203191700,1010200,1},
        {"NaK",211190000,1010000,2}, {"NaKCl2",211191700,1010200,2},
        {"Li(c)",103000000,1000000,3}, {"Na(c)",111000000,1000000,3}, {"K(c)",119000000,1000000,3},
        {"LiCl(c)",103170000,1010000,2}, {"NaCl(c)",111170000,1010000,2}, {"KCl(c)",119170000,1010000,2},
        {"Cl-",417000000,101000000,1}, {"Li+",303000000,101000000,1}, {"Li2+",303000000,102000000,2},
        {"Li3+",303000000,103000000,1}, {"Na+",311000000,101000000,1}, {"K+",319000000,101000000,1},
        {"K2+",319000000,102000000,2}
    };
    // Keep repeated fits well away from their first rows, as in the catalog.
    constexpr unsigned start=4300, repeat=300;
    unsigned next=start;
    for (const auto& item:species) {
        for (unsigned j=0;j<item.intervals;++j) {
            const float lo=j==0 ? 300.f : j==1 ? 1800.f : 3200.f;
            const float hi=j+1==item.intervals ? 6000.f : j==0 ? 1800.f : 3200.f;
            record(data,next,item.code,item.counts,lo,hi);
            if (item.code/100000000==3) {
                record(data,next+repeat,item.code,item.counts,lo,hi);
                set_word(data,next+repeat,2,0x43000000); // Different entropy for the second fit.
            }
            ++next;
        }
    }
    const auto neutral=read_astra_bas_grouped_neutral_mixtures(data,{metals});
    const auto ions=read_astra_bas_ionized_mixtures(data,{metals});
    check(neutral.size()==27 && ions.size()==35 && ions.back().name=="e-" &&
          read_astra_bas_gases(data,metals).size()==33 && read_astra_bas_neutral_mixtures(data,{metals}).size()==48,
          "incomplete chloride catalog");
    auto names=astra_bas_ionized_names({metals});
    auto uncharged=astra_bas_neutral_names({metals});
    check(names.size()==ions.size() && names.back()=="e-" && uncharged.size()==neutral.size(),
          "incorrect number of chloride names");
    next=start;
    for (const auto& item:species) {
        const auto phase=item.code/100000000;
        const auto& s=find_species(ions,item.name);
        check(s.intervals.size()==item.intervals && s.condensed==(phase==1) &&
              s.charge==(phase==3 ? 1 : phase==4 ? -1 : 0) &&
              std::count(names.begin(),names.end(),item.name)==1,"wrong chloride phase, charge or intervals");
        if (phase<=2) {
            check(find_species(neutral,item.name).atoms==s.atoms &&
                  std::count(uncharged.begin(),uncharged.end(),item.name)==1,"missing neutral chloride species");
            if (phase==1) check(astra_bas_condensed_intervals(item.name)==item.intervals,"condensate row count");
        }
        auto bad=data;
        const unsigned last=next+item.intervals-1+(phase==3 ? repeat : 0);
        set_word(bad,last,18,0);
        rejects([&]{read_astra_bas_ionized_mixtures(bad,{metals});},"missing");
        bad=data; set_word(bad,last,2,0x7fc00000);
        rejects([&]{read_astra_bas_ionized_mixtures(bad,{metals});},"numeric field");
        if (phase==3) {
            for (const auto& range:s.intervals)
                check(range.coefficients==find_species(ions,"Cl-").intervals.front().coefficients,
                      "second cation fit replaced the first");
            bad=data; record(bad,last,item.code,item.counts,item.intervals==2 ? 1800.f : 300.f,5999);
            rejects([&]{read_astra_bas_ionized_mixtures(bad,{metals});},"mismatched");
        }
        if (phase==1 && item.intervals==3) {
            const float lower=std::string_view(item.name)=="Li(c)" ? 453.69f : 371.01f;
            const float upper=std::nextafter(lower,0.f);
            bad=data;
            record(bad,next,item.code,item.counts,300,upper);
            record(bad,next+1,item.code,item.counts,lower,3200);
            if (std::string_view(item.name)=="K(c)") {
                rejects([&]{read_astra_bas_neutral_mixtures(bad,{metals});},"discontinuous");
            } else {
                const auto grouped=read_astra_bas_grouped_neutral_mixtures(bad,{metals});
                const auto& metal=find_species(grouped,item.name);
                check(astra_bas_rounding_gap(item.name,upper,lower) &&
                      metal.intervals[0].maximum_K==upper && metal.intervals[1].minimum_K==lower &&
                      !thermo_interval_at(metal,(double(upper)+lower)/2),"source rounding gap was filled");
                record(bad,next+1,item.code,item.counts,std::nextafter(lower,6000.f),3200);
                rejects([&]{read_astra_bas_grouped_neutral_mixtures(bad,{metals});},"discontinuous");
            }
        }
        next+=item.intervals;
    }
    const auto& nacl=find_species(neutral,"NaCl(c)");
    check(nacl.atoms==inputs({"Na","Cl"}) &&
          std::abs(nasa_properties(find_species(neutral,"NaCl"),1000).s_J_mol_K-
                   nasa_properties(nacl,1000).s_J_mol_K-gas_constant*std::log(101325./100000.))<1e-10,
          "condensed salt incorrectly received the gas pressure correction");
    const std::vector<ElementVector> separate{inputs({"Na","Cl"}),inputs({"Li","Cl"}),inputs({"K","Cl"})};
    const auto distinct=read_astra_bas_grouped_neutral_mixtures(data,separate);
    check(distinct.size()==21 && read_astra_bas_ionized_mixtures(data,separate).size()==29,
          "separate chlorides invented mixed metal species");
    for (const auto& s:distinct)
        check((s.atoms[*element_index("Na")]>0)+(s.atoms[*element_index("Li")]>0)+
              (s.atoms[*element_index("K")]>0)<=1,"cross-inventory metal compound");
    check(read_astra_bas_neutral_mixtures(data,{noble_mix}).size()==55 &&
          read_astra_bas_ionized_mixtures(data,{noble_mix}).size()==46,"inert chloride mixture incomplete");
    const auto all=read_astra_bas_neutral_mixtures(data,{chno,noble_mix});
    check(all.size()==236 && read_astra_bas_ionized_mixtures(data,{chno,noble_mix}).size()==172,
          "disjoint CHNO and chloride inventories lost or duplicated rows");
    validate_astra_user_species(all);
    const auto nitrogen=inputs({"Li","Na","K","Cl","N","Ar"});
    check(astra_bas_supports_inventory(nitrogen) && !astra_bas_supports_inventory(inputs({"Na","N","C"})),
          "mixed salt and nitrogen inventories");
    rejects([&]{read_astra_bas_ionized_noble_gases(data,inputs({"N","Ar"}));},"unsupported input element");
    rejects([&]{read_astra_bas_neutral_mixtures(data,{nitrogen});},"missing gas intervals");
    record(data,next++,203070000,1010000);
    record(data,next++,211070000,1010000);
    record(data,next++,219070000,1010000);
    rejects([&]{read_astra_bas_neutral_mixtures(data,{nitrogen});},"Li3N(c)");
    record(data,next++,103070000,3010000,300,800);
    record(data,next++,103070000,3010000,800,2200);
    record(data,next++,103070000,3010000,2200,6000);
    const auto expanded=read_astra_bas_neutral_mixtures(data,{chno,noble_mix,nitrogen});
    check(expanded.size()==242 && read_astra_bas_neutral_mixtures(data,{chno,noble_mix}).size()==236,
          "nitride rows must require both elements in one composition");
    validate_astra_user_species(expanded);
    const auto with_n=read_astra_bas_ionized_mixtures(data,{chno,noble_mix,nitrogen});
    const auto& nitride=find_species(with_n,"Li3N(c)");
    auto li3n=inputs({"Li","N"});
    li3n[*element_index("Li")]=3;
    check(with_n.size()==176 && nitride.condensed && nitride.intervals.size()==3 &&
          nitride.atoms==li3n,"wrong lithium nitride phase or stoichiometry");
    for (const auto* metal:{"Li","Na","K"}) {
        const auto& gas=find_species(with_n,std::string(metal)+"N");
        check(gas.atoms==inputs({metal,"N"}) && !gas.condensed && !gas.charge,"invalid nitride gas");
    }
    auto bad=data;
    record(bad,next,219000000,2000000);
    rejects([&]{read_astra_bas_gases(bad,metals);},"unrecognized neutral"); // Only K2+ is supported.
    bad=data; record(bad,next,119170000,2020000);
    rejects([&]{read_astra_bas_neutral_mixtures(bad,{metals});},"atom count");
}

void check_ionized_mixtures(std::string data, unsigned ch3o) {
    // Replace the intentionally malformed ions and C(c) from the gas-only tests.
    set_word(data,2006,18,0);
    set_word(data,2601,18,0);
    set_word(data,3202,18,0);
    record(data,3198,106000000,1000000,300,1600);
    record(data,3199,106000000,1000000,1600,3700);
    record(data,3200,106000000,1000000,3700,6000);
    add_noble_ions(data);
    struct Ion {
        const char* name;
        unsigned identity, counts, rows, h, n, o, c{};
    };
    const Ion ions[]{
        {"O+",308000000,101000000,1,0,0,1}, {"O-",408000000,101000000,1,0,0,1},
        {"O2+",308000000,102000000,2,0,0,2}, {"O2-",408000000,102000000,1,0,0,2},
        {"H+",301000000,101000000,1,1,0,0}, {"H-",401000000,101000000,1,1,0,0},
        {"H2+",301000000,102000000,2,2,0,0}, {"H3+",301000000,103000000,1,3,0,0},
        {"OH+",308010000,101010000,2,1,0,1}, {"OH-",408010000,101010000,1,1,0,1},
        {"HO2-",401080000,101020000,1,1,0,2}, {"H2O+",301080000,102010000,1,2,0,1},
        {"H3O+",301080000,103010000,1,3,0,1}, {"N+",307000000,101000000,1,0,1,0},
        {"N2+",307000000,102000000,2,0,2,0}, {"NO+",307080000,101010000,2,0,1,1},
        {"NO2+",307080000,101020000,1,0,1,2}, {"NO2-",407080000,101020000,2,0,1,2},
        {"NO3-",407080000,101030000,2,0,1,3}, {"N2O+",307080000,102010000,1,0,2,1},
        {"C+",306000000,101000000,1,0,0,0,1}, {"C-",406000000,101000000,1,0,0,0,1},
        {"C2+",306000000,102000000,1,0,0,0,2}, {"C2-",406000000,102000000,1,0,0,0,2},
        {"CO+",306080000,101010000,2,0,0,1,1}, {"CO2+",306080000,101020000,1,0,0,2,1},
        {"CH+",306010000,101010000,2,1,0,0,1}, {"CHO+",306010800,101010100,1,1,0,1,1},
        {"CN+",306070000,101010000,2,0,1,0,1}, {"CN-",406070000,101010000,1,0,1,0,1},
        {"NH+",307010000,101010000,1,1,1,0}, {"NH4+",307010000,101040000,2,4,1,0}
    };
    constexpr unsigned start=3500;
    unsigned next=start;
    for (const auto& ion : ions) {
        record(data,next++,ion.identity,ion.counts,300,ion.rows==1 ? 6000.f : 2200.f);
        if (ion.rows==2) record(data,next++,ion.identity,ion.counts,2200,6000);
    }
    check_grouped_neutral_mixtures(data);
    check_chlorides(data);
    const auto steam=inputs({"H","O"}), air=inputs({"N","O"}), hno=inputs({"H","N","O"});
    const auto carbon=inputs({"C"}), chno=inputs({"C","H","N","O"});
    const auto all=inputs({"C","H","N","O","He","Ne","Ar","Kr","Xe"});
    const auto verify=[&](const std::vector<ElementVector>& compositions,std::size_t count) {
        auto catalog=read_astra_bas_ionized_mixtures(data,compositions);
        auto expected=astra_bas_ionized_names(compositions);
        std::vector<std::string> names;
        for (const auto& species : catalog) names.push_back(species.name);
        std::sort(expected.begin(),expected.end());
        std::sort(names.begin(),names.end());
        check(names.size()==count && names==expected && std::adjacent_find(names.begin(),names.end())==names.end(),
              "ionized mixture snapshot or list of names is incomplete");
        check(catalog.back().name=="e-" && catalog.back().charge==-1 &&
              catalog.back().reference==find_species(nasa_species(),"e-").reference,
              "ionized mixture lost its pinned electron");
        return catalog;
    };
    verify({steam},23);
    verify({air},24);
    verify({hno},52);
    verify({inputs({"H","N","O","He","Ne","Ar","Kr","Xe"})},65);
    verify({carbon},11);
    verify({inputs({"C","N"})},23);
    verify({inputs({"C","O"})},24);
    verify({inputs({"C","H"})},47);
    verify({inputs({"C","N","O"})},48);
    verify({chno},125);
    const auto complete=verify({all},138);
    const auto& condensed=find_species(complete,"C(c)");
    check(condensed.condensed && condensed.charge==0 && condensed.atoms==carbon &&
          !find_species(complete,"C").condensed && condensed.intervals.size()==3 &&
          condensed.intervals[0].maximum_K==1600 && condensed.intervals[1].minimum_K==1600 &&
          condensed.intervals[1].maximum_K==3700 && condensed.intervals[2].minimum_K==3700,
          "ionized C(c) must retain all three intervals separately from C gas");
    const auto& c2n=find_species(complete,"C2N");
    const auto& ch3o_gas=find_species(complete,"CH3O");
    check(c2n.intervals.size()==1 && ch3o_gas.intervals.size()==2 &&
          std::abs(nasa_properties(c2n,1000).cp_J_mol_K-5*4.184)<1e-10 &&
          std::abs(nasa_properties(ch3o_gas,1000).cp_J_mol_K-5*4.184)<1e-10 &&
          std::abs(nasa_properties(ch3o_gas,2000).cp_J_mol_K-6*4.184)<1e-10,
          "ionized catalog must keep just the first fit for C2N and CH3O");
    for (const auto& s : verify({carbon,hno,carbon},62))
        if (s.atoms[*element_index("C")])
            check(!s.atoms[*element_index("H")] && !s.atoms[*element_index("N")] && !s.atoms[*element_index("O")],
                  "separate inventories created a carbon compound");
    check(read_astra_bas_gases(data,hno).size()==51,"charged rows entered the neutral H/N/O catalog");
    next=start;
    for (const auto& ion : ions) {
        const auto& s=find_species(complete,ion.name);
        const ElementVector atoms{double(ion.c),double(ion.h),double(ion.o),double(ion.n)};
        check(s.atoms==atoms && s.charge==(s.name.back()=='+' ? 1 : -1) && !s.condensed &&
              s.reference=="local_astra_bas_unverified" && s.intervals.size()==ion.rows,
              "invalid ion identity, charge or interval count");
        if (ion.rows==2) check(s.intervals[0].maximum_K==2200 && s.intervals[1].minimum_K==2200,
                               "ion source intervals reordered");
        auto bad=data;
        set_word(bad,next+ion.rows-1,18,0);
        rejects([&]{read_astra_bas_ionized_mixtures(bad,{chno});},std::string("missing gas intervals for ")+ion.name);
        bad=data; set_word(bad,next,4,0x7f800000);
        rejects([&]{read_astra_bas_ionized_mixtures(bad,{chno});},"numeric field");
        next+=ion.rows;
    }
    const auto separate=verify({steam,air,inputs({"Xe"}),steam},42);
    for (const auto& s : separate)
        check(!(s.atoms[*element_index("H")] && s.atoms[*element_index("N")]) &&
              !(s.atoms[*element_index("Xe")] && s.atoms[*element_index("O")]),
              "distinct ionized inventories created a joint compound");
    auto bad=data;
    set_word(bad,44,18,0);
    rejects([&]{read_astra_bas_ionized_mixtures(bad,{air});},"missing gas intervals for N2");
    rejects([&]{read_astra_bas_grouped_neutral_mixtures(bad,{air});},"missing gas intervals for N2");
    bad=data; record(bad,next-1,307010000,101040000,2201,6000);
    rejects([&]{read_astra_bas_ionized_mixtures(bad,{hno});},"discontinuous");
    bad=data; record(bad,next,407080000,101030000);
    rejects([&]{read_astra_bas_ionized_mixtures(bad,{air});},"duplicate");
    bad=data; record(bad,next,307080000,101030000); // Only the negative NO3 ion is present.
    rejects([&]{read_astra_bas_ionized_mixtures(bad,{air});},"unrecognized ion");
    bad=data; record(bad,next,207080000,1030000);
    rejects([&]{read_astra_bas_ionized_mixtures(bad,{air});},"unrecognized neutral");
    rejects([&]{read_astra_bas_gases(bad,air);},"unrecognized neutral");
    for (const auto read_grouped : {&read_astra_bas_ionized_mixtures,&read_astra_bas_grouped_neutral_mixtures}) {
        for (unsigned index : {2013U,ch3o+2,ch3o+3}) {
            bad=data; set_word(bad,index,2,0x7fc00000);
            rejects([&]{read_grouped(bad,{chno});},"numeric field");
        }
        bad=data; record(bad,ch3o+3,206010800,1030100,1801,6000);
        rejects([&]{read_grouped(bad,{chno});},"discontinuous");
        bad=data; set_word(bad,2013,18,0);
        rejects([&]{read_grouped(bad,{chno});},"missing gas intervals for C2N");
        bad=data; set_word(bad,3200,18,0);
        rejects([&]{read_grouped(bad,{carbon});},"missing intervals for condensed carbon");
        bad=data; record(bad,3199,106000000,1000000,1601,3700);
        rejects([&]{read_grouped(bad,{carbon});},"discontinuous");
    }
    rejects([&]{read_astra_bas_ionized_mixtures(data,{steam,inputs({"S"})});},"unsupported input element");
    rejects([&]{astra_bas_ionized_names({air,inputs({"S","O"})});},"unsupported input element");
    rejects([&]{astra_bas_ionized_names({});},"empty");
    rejects([&]{read_astra_bas_ionized_mixtures(data,{air,{}});},"empty");
}

void check_hno_catalog(std::string data) {
    struct FixtureGas {
        const char* name;
        std::uint32_t code, counts;
        unsigned first, second, hydrogen, nitrogen, oxygen;
    };
    const FixtureGas additions[] = {
        {"NH",207010000,1010000,131,132,1,1,0}, // Cross a physical block boundary.
        {"NH2",207010000,1020000,2500,0,2,1,0},
        {"NH3",207010000,1030000,2510,2511,3,1,0},
        {"N2H2",207010000,2020000,2520,2521,2,2,0},
        {"N2H4",207010000,2040000,2530,2531,4,2,0},
        {"HN3",201070000,1030000,2540,0,1,3,0},
        {"HNO",201070800,1010100,2550,0,1,1,1},
        {"HNO2",201070800,1010200,2560,2561,1,1,2},
        {"HNO3",201070800,1010300,2570,2571,1,1,3},
        {"NH3O",207010800,1030100,2580,2581,3,1,1},
        {"N2H2O2",207010800,2020200,2590,2591,2,2,2}
    };
    for (const auto& gas : additions) {
        record(data,gas.first,gas.code,gas.counts,300,gas.second?1800.f:6000.f);
        if (gas.second) record(data,gas.second,gas.code,gas.counts,1800,6000);
    }
    set_word(data,132,2,0x43000000); // Synthetic second NH interval f1=128.
    record(data,2600,101070800,1010300); // Condensed HNO3 must not enter the gas model.
    record(data,2601,307010000,101030000); // A charged row must not enter the neutral model.
    set_word(data,2600,2,0x7fc00000);
    set_word(data,2601,2,0x7fc00000);
    const auto hno=inputs({"H","N","O"}), hn=inputs({"H","N"});
    const auto complete=read_astra_bas_gases(data,hno);
    check(complete.size()==51 && select_astra_records(complete,1000,false).size()==29,
          "H/N/O gas closure must contain 29 species and 51 source rows");
    validate_astra_user_species(complete);
    check(complete[0].name=="N2" && complete[1].name=="N2" &&
          complete[2].name=="NH" && complete[3].name=="NH", "H/N/O source order or block boundary changed");
    for (const auto& row : complete)
        check(row.reference=="local_astra_bas_unverified" && !row.condensed && !row.synthetic && row.charge==0,
              "H/N/O neutral phase or provenance changed");
    for (const auto& gas : additions) {
        std::vector<Species> rows;
        for (const auto& row : complete) if (row.name==gas.name) rows.push_back(row);
        check(rows.size()==(gas.second?2U:1U),"H/N/O interval count changed");
        ElementVector atoms{};
        atoms[*element_index("H")]=gas.hydrogen;
        atoms[*element_index("N")]=gas.nitrogen;
        atoms[*element_index("O")]=gas.oxygen;
        for (const auto& row : rows) check(row.atoms==atoms,"H/N/O formula interpreted as a different element");
        for (double temperature : {300.,1799.,1800.,1801.,6000.}) {
            const auto selected=select_astra_records(rows,temperature,false);
            const std::size_t active=gas.second && temperature>1800?1:0;
            check(selected.size()==1 && selected[0].active_row==std::optional<std::size_t>{active},
                  "H/N/O shared boundary must select its first source row");
        }
        rejects([&]{select_astra_records(rows,299,false);},"outside supplied intervals");
        rejects([&]{select_astra_records(rows,6001,false);},"outside supplied intervals");
        for (unsigned index : {gas.first,gas.second}) if (index) {
            auto bad=data;set_word(bad,index,18,0);
            rejects([&]{read_astra_bas_gases(bad,hno);},std::string("missing gas intervals for ")+gas.name);
            bad=data;set_word(bad,index,4,0x7f800000);
            rejects([&]{read_astra_bas_gases(bad,hno);},"numeric field");
        }
        auto bad=data;record(bad,5278,gas.code,gas.counts);
        rejects([&]{read_astra_bas_gases(bad,hno);},"duplicate");
        if (gas.second) for (float lower : {1799.f,1801.f}) {
            bad=data;record(bad,gas.second,gas.code,gas.counts,lower,6000);
            rejects([&]{read_astra_bas_gases(bad,hno);},"discontinuous");
        }
    }
    const auto nh_text=parse_astra_thermo_records(
        "N1H,300,1800,64,5,.25,-.5,.5,-.25,.125,-2000;"
        "N1H,1800,6000,128,5,.25,-.5,.5,-.25,.125,-2000;ENDEND");
    check(complete[2].intervals[0].coefficients==nh_text[0].intervals[0].coefficients &&
          complete[3].intervals[0].coefficients==nh_text[1].intervals[0].coefficients,
          "NH cross-block synthetic coefficients changed");
    const auto hydrogen_nitrogen=read_astra_bas_gases(data,hn);
    check(hydrogen_nitrogen.size()==19 && select_astra_records(hydrogen_nitrogen,1000,false).size()==11,
          "H/N subset should contain 11 species and 19 rows without oxygen");
    for (const auto& row : hydrogen_nitrogen)
        check(row.atoms[*element_index("O")]==0,"H/N subset contains oxygen");
    const auto with_inerts=read_astra_bas_gases(data,inputs({"H","N","O","He","Ar"}));
    check(with_inerts.size()==53 && select_astra_records(with_inerts,1000,false).size()==31,
          "H/N/O with He/Ar lost or added gas records");
    const auto separate=read_astra_bas_gas_mixtures(data,{inputs({"H","O"}),inputs({"N","O"})});
    check(separate.size()==32,"separate H/O and N/O inventories invented H/N compounds");
    for (const auto& row : separate)
        check(!(row.atoms[*element_index("H")]>0 && row.atoms[*element_index("N")]>0),
              "separate inventories were merged before compatibility selection");
    const auto repeat=read_astra_bas_gas_mixtures(data,{hno,hn,hno});
    check(repeat.size()==complete.size(),"repeated H/N/O inventories duplicated source rows");
    for (std::size_t i=0;i<repeat.size();++i)
        check(repeat[i].name==complete[i].name && repeat[i].intervals[0].coefficients==complete[i].intervals[0].coefficients,
              "repeated H/N/O inventories changed source order or coefficients");
    check(read_astra_bas_gas_mixtures(data,{hno,inputs({"C","O"})}).size()==65,
          "separate H/N/O and C/O inventories were treated as a joint C/H composition");
    for (const auto& incomplete : {inputs({"C","H"}),inputs({"C","H","N","O"})})
        rejects([&]{read_astra_bas_gas_mixtures(data,{hno,incomplete});},"missing gas intervals for CH");
    auto bad=data;record(bad,5278,207010000,1050000); // Unknown NH5 in the last physical block.
    rejects([&]{read_astra_bas_gases(bad,hno);},"unrecognized neutral");
    for (const auto code : {201020000U,207180000U}) {
        bad=data;record(bad,5278,code,1010000); // Unknown H-He or N-Ar gas cannot be silently ignored.
        rejects([&]{read_astra_bas_gases(bad,inputs({"H","N","O","He","Ar"}));},"unrecognized neutral");
    }
    rejects([&]{read_astra_bas_ionized_noble_gases(data,hno);},"unsupported input element");
    check_ch_catalog(std::move(data));
}

void check_condensed_carbon(std::string data) {
    const auto mixture=inputs({"C","Ar"});
    constexpr float bounds[]{300,1600,3700,6000};
    for (unsigned i=0;i<3;++i) record(data,351+i,106000000,1000000,bounds[i],bounds[i+1]);
    // Give C and C(c) identical synthetic fields with constant Cp.
    for (unsigned row : {42U,351U,352U,353U})
        for (unsigned field=4;field<=8;++field) set_word(data,row,field,0);
    const auto gases=read_astra_bas_gas_mixtures(data,{mixture});
    check(gases.size()==8 && std::none_of(gases.begin(),gases.end(),[](const Species& s){return s.condensed;}),
          "gas-only catalog included C(c)");
    const auto catalog=read_astra_bas_neutral_mixtures(data,{mixture});
    const auto& gas=find_species(catalog,"C");
    check(catalog.size()==11 && !gas.condensed && gas.atoms==inputs({"C"}) &&
          !find_species(catalog,"Ar").condensed,"C/Ar gas records changed");
    const double entropy=4.184*(64+5*(1+std::log(1000./10000.)));
    check(std::abs(nasa_properties(gas,1000).s_J_mol_K-entropy-gas_constant*std::log(101325./100000.))<1e-10,
          "gas C standard-pressure correction changed");
    unsigned n=0;
    for (const auto& row : catalog) if (row.condensed) {
        check(n<3 && row.name=="C(c)" && row.charge==0 && row.atoms==gas.atoms && row.intervals.size()==1 &&
              row.intervals[0].minimum_K==bounds[n] && row.intervals[0].maximum_K==bounds[n+1],
              "C(c) identity or interval order");
        if (n==0) check(std::abs(nasa_properties(row,1000).s_J_mol_K-entropy)<1e-10,
                        "C(c) must not receive the gas standard-pressure correction");
        ++n;
    }
    check(n==3,"C(c) must have three source intervals");
    auto bad=data;
    const auto reject=[&]{rejects([&]{read_astra_bas_neutral_mixtures(bad,{mixture});},"ASTRA.BAS");};
    record(bad,352,106000000,1000000,1601,3700); reject();
    bad=data; set_word(bad,353,18,0); reject();
    bad=data; record(bad,354,106000000,1000000,6000,7000); reject();
    bad=data; set_word(bad,353,19,2000000); reject(); // C2 is not C(c).
}

void check_air_carbon_catalog(std::string data) {
    struct FixtureGas {
        const char* name;
        std::uint32_t code, counts;
        unsigned first, second;
    };
    const FixtureGas additions[] = {
        {"N",207000000,1000000,190,235}, {"N2",207000000,2000000,43,44},
        {"N3",207000000,3000000,400,999}, {"NO",207080000,1010000,1020,1025},
        {"NO2",207080000,1020000,1030,1040}, {"N2O",207080000,2010000,1050,1060},
        {"N2O3",207080000,2030000,1070,1080}, {"N2O4",207080000,2040000,1090,1100},
        {"N2O5",207080000,2050000,1110,1120},
        {"C",206000000,1000000,42,0}, {"C2",206000000,2000000,130,180},
        {"C3",206000000,3000000,240,310}, {"C4",206000000,4000000,410,0},
        {"C5",206000000,5000000,520,0}, {"CO",206080000,1010000,800,850},
        {"CO2",206080000,1020000,900,930}, {"C2O",206080000,2010000,950,0},
        {"C3O2",206080000,3020000,960,990}
    };
    std::vector<std::pair<unsigned,std::string>> expected;
    for (const auto& gas : additions) {
        record(data,gas.first,gas.code,gas.counts,300,gas.second ? 1800.f : 6000.f);
        expected.emplace_back(gas.first,gas.name);
        if (gas.second) {
            record(data,gas.second,gas.code,gas.counts,1800,6000);
            expected.emplace_back(gas.second,gas.name);
        }
    }
    set_word(data,44,2,0x43000000); // Synthetic f1=128 for the second N2 interval.
    check_condensed_carbon(data);
    const auto nitrogen=inputs({"N","O"}), carbon=inputs({"C","O"}), water=inputs({"H","O"});
    const auto air=read_astra_bas_gases(data,nitrogen);
    const auto oxides=read_astra_bas_gases(data,carbon);
    check(air.size()==23 && oxides.size()==19,"N/O or C/O neutral inventory incomplete");
    check(read_astra_bas_gases(data,inputs({"N"})).size()==6 &&
          read_astra_bas_gases(data,inputs({"C"})).size()==7,
          "pure N or C inventory requested oxide rows");
    validate_astra_user_species(air);
    validate_astra_user_species(oxides);
    for (const auto& gas : additions) {
        const auto& catalog=gas.name[0]=='N' ? air : oxides;
        check(std::count_if(catalog.begin(),catalog.end(),[&](const Species& row){return row.name==gas.name;})==
              (gas.second ? 2 : 1),"incorrect neutral interval count");
    }
    for (const auto& pair : {std::pair{&air,"NO"},std::pair{&oxides,"CO"}}) {
        const auto& gas=find_species(*pair.first,pair.second);
        const auto element=pair.second[0]=='N' ? "N" : "C";
        const auto wrong_element=pair.second[0]=='N' ? "No" : "Co";
        check(gas.atoms[*element_index(element)]==1 && gas.atoms[*element_index("O")]==1 &&
              gas.atoms[*element_index(wrong_element)]==0,"oxide parsed as a single element");
    }
    const auto n2_text=parse_astra_thermo_records(
        "N2,300,1800,64,5,.25,-.5,.5,-.25,.125,-2000;"
        "N2,1800,6000,128,5,.25,-.5,.5,-.25,.125,-2000;ENDEND");
    std::vector<Species> n2;
    for (const auto& row : air) if (row.name=="N2") n2.push_back(row);
    check(n2.size()==2 && n2[0].atoms[*element_index("N")]==2 &&
          n2[0].intervals[0].coefficients==n2_text[0].intervals[0].coefficients &&
          n2[1].intervals[0].coefficients==n2_text[1].intervals[0].coefficients,
          "cross-block N2 properties or atom counts changed");
    for (const double temperature : {1799.,1800.,1801.}) {
        const auto selected=select_astra_records(n2,temperature,false);
        check(selected.size()==1 && selected[0].active_row &&
              *selected[0].active_row==(temperature<=1800 ? 0U : 1U),
              "N2 did not select the first interval on its shared boundary");
    }

    // Cross-inventory compounds must never be requested by combining elements.
    record(data,2002,206070000,1010000); // CN
    record(data,2003,206010000,1010000); // CH
    record(data,2004,207010000,1010000); // NH
    record(data,2005,107000000,2000000); // Condensed N2
    record(data,2006,307000000,102000000); // N2+
    set_word(data,2005,3,0x7fc00000); // Irrelevant phase coefficients must not be read.
    const std::vector<ElementVector> compositions{nitrogen,carbon,water};
    const auto mixed=read_astra_bas_gas_mixtures(data,compositions);
    check(mixed.size()==46,"discrete inventories were merged, duplicated or incomplete");
    const char* water_rows[]={"H2O","OH","OH","H2","H2","O2","O2","H","O","HO2","H2O2","H2O2","O3","O3"};
    for (unsigned i=0; i<std::size(water_rows); ++i) expected.emplace_back(610+i,water_rows[i]);
    std::sort(expected.begin(),expected.end());
    check(expected.size()==mixed.size(),"incorrect synthetic catalog row count");
    for (std::size_t i=0; i<mixed.size(); ++i)
        check(mixed[i].name==expected[i].second && !mixed[i].condensed && mixed[i].charge==0 &&
              !mixed[i].synthetic && mixed[i].reference=="local_astra_bas_unverified",
              "global source order, neutral phase or provenance changed");
    validate_astra_user_species(mixed);
    auto repeated=compositions;
    repeated.push_back(nitrogen);
    const auto once=read_astra_bas_gas_mixtures(data,repeated);
    check(once.size()==mixed.size(),"an overlapping inventory read a row twice");
    for (std::size_t i=0; i<once.size(); ++i)
        check(once[i].name==mixed[i].name &&
              once[i].intervals[0].coefficients==mixed[i].intervals[0].coefficients,
              "repeated inventories changed source order or properties");

    for (const auto& incomplete : {inputs({"C","H"}),inputs({"C","N","H"})})
        rejects([&]{read_astra_bas_gas_mixtures(data,{water,incomplete});},"missing gas intervals");
    rejects([&]{read_astra_bas_gas_mixtures(data,{});},"empty");
    rejects([&]{read_astra_bas_gas_mixtures(data,{nitrogen,{}});},"empty");
    for (const double amount : {-1.,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity()}) {
        auto invalid=carbon;
        invalid[*element_index("C")]=amount;
        rejects([&]{read_astra_bas_gas_mixtures(data,{nitrogen,invalid});},"amount");
    }
    rejects([&]{read_astra_bas_gas_mixtures(data,{nitrogen,inputs({"S"})});},"unsupported input element");
    auto bad=data;
    set_word(bad,44,18,0);
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"missing gas intervals for N2");
    bad=data; set_word(bad,990,18,0);
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"missing gas intervals for C3O2");
    bad=data; record(bad,5278,207000000,4000000); // N4 in the final physical block
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"unrecognized neutral");
    bad=data; record(bad,5278,206000000,6000000); // C6 in the final physical block
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"unrecognized neutral");
    bad=data; record(bad,5278,207000000,2000000);
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"duplicate");
    bad=data; record(bad,44,207000000,2000000,1801,6000);
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"discontinuous");
    bad=data; set_word(bad,1025,4,0x7f800000);
    rejects([&]{read_astra_bas_gas_mixtures(bad,compositions);},"numeric field");

    // Full neutral C/N/O closure includes ordered names CN2 and N2C separately.
    record(data,2002,206070000,1010000,300,1800); // CN, first interval
    record(data,2010,206070000,1010000,1800,6000);
    record(data,2011,206070000,1020000); // CN2
    record(data,2012,206070000,2010000); // C2N, first covering fit
    record(data,2013,206070000,2010000); // C2N, same bounds, different fit
    record(data,2014,206070000,2020000,300,1800); // C2N2
    record(data,2015,206070000,2020000,1800,6000);
    record(data,2016,207060800,1010100); // NCO
    record(data,2017,207060000,2010000,300,1800); // N2C
    record(data,2018,207060000,2010000,1800,6000);
    for (unsigned index : {2012U,2013U}) {
        for (unsigned field=4;field<=8;++field) set_word(data,index,field,0);
    }
    set_word(data,2013,3,0x41000000); // Synthetic second fit Cp=8 cal/(mol K), first Cp=5.
    const auto cno=inputs({"C","N","O"});
    const auto complete=read_astra_bas_gases(data,cno);
    const auto groups=select_astra_records(complete,1000,false);
    check(complete.size()==47 && groups.size()==27,"C/N/O gas closure incomplete or merged distinct identities");
    check(read_astra_bas_gases(data,inputs({"C","N","O","He","Ar"})).size()==49,
          "C/N/O with inert gases lost source rows");
    const auto& cn2=find_species(complete,"CN2");
    const auto& n2c=find_species(complete,"N2C");
    check(cn2.atoms==n2c.atoms && cn2.name!=n2c.name && cn2.atoms[*element_index("C")]==1 &&
          cn2.atoms[*element_index("N")]==2,"CN2/N2C name or atom identity changed");
    const auto& nco=find_species(complete,"NCO");
    check(nco.atoms[*element_index("N")]==1 && nco.atoms[*element_index("C")]==1 &&
          nco.atoms[*element_index("O")]==1,"NCO three-element code decoded incorrectly");
    const auto check_c2n = [](const std::vector<Species>& catalog, double cp_cal) {
        std::vector<Species> rows;
        for (const auto& row : catalog) if (row.name=="C2N") rows.push_back(row);
        check(rows.size()==2,"C2N overlap metadata lost a source row");
        for (double temperature : {300.,1000.,3000.,6000.}) {
            const auto selected=select_astra_records(rows,temperature,false);
            check(selected.size()==1 && selected[0].rows==std::vector<std::size_t>{0,1} &&
                  selected[0].active_row==std::optional<std::size_t>{0},"C2N must use the first covering row");
            const auto properties=nasa_properties(rows[*selected[0].active_row],temperature);
            check(std::abs(properties.cp_J_mol_K-cp_cal*4.184)<1e-10 &&
                  std::abs(properties.h_J_mol-(cp_cal*temperature-2000)*4.184)<1e-8,
                  "C2N properties do not match the first source fit");
        }
    };
    check_c2n(complete,5);
    auto swapped=data;
    for (unsigned field=0;field<20;++field) {
        const auto first=(2012/44)*3520+(2012%44)*4+field*176;
        const auto second=(2013/44)*3520+(2013%44)*4+field*176;
        for (unsigned byte=0;byte<4;++byte) std::swap(swapped[first+byte],swapped[second+byte]);
    }
    check_c2n(read_astra_bas_gases(swapped,cno),8);
    for (unsigned index : {2012U,2013U}) {
        bad=data;set_word(bad,index,2,0x7fc00000);
        rejects([&]{read_astra_bas_gases(bad,cno);},"numeric field");
        bad=data;set_word(bad,index,18,0);
        rejects([&]{read_astra_bas_gases(bad,cno);},"missing gas intervals for C2N");
        for (bool lower : {false,true}) {
            bad=data;record(bad,index,206070000,2010000,lower ? 301.f : 300.f,lower ? 6000.f : 5999.f);
            rejects([&]{read_astra_bas_gases(bad,cno);},"discontinuous");
        }
    }
    bad=data;record(bad,5278,206070000,2010000);
    rejects([&]{read_astra_bas_gases(bad,cno);},"duplicate");
    bad=data;record(bad,2013,206070000,2010000,6000,7000);
    rejects([&]{read_astra_bas_gases(bad,cno);},"discontinuous");
    bad=data;record(bad,2018,207060000,2010000,300,1800);
    rejects([&]{read_astra_bas_gases(bad,cno);},"discontinuous");
    bad=data;record(bad,5278,206070000,3030000);
    rejects([&]{read_astra_bas_gases(bad,cno);},"unrecognized neutral");
    // Replace the two single-row CH/NH placeholders with complete inventories.
    set_word(data,2003,18,0);
    set_word(data,2004,18,0);
    check_hno_catalog(std::move(data));
}
}

int main() try {
    check_interval_boundary();
    check_single_transition();
    check(astra_bas_atomic_number("Xe")==54 && astra_bas_atomic_number("O")==8 &&
          !astra_bas_atomic_number("S") && !astra_bas_atomic_number("XeO3"),
          "BAS element lookup must accept only supported atomic symbols");
    std::string data(422400,'\0');
    {
        auto imitation=data;
        record(imitation,4199,111000000,1000000,2300,6000);
        record(imitation,4201,119000000,1000000,2200,6000);
        check(!matches_astra_bas_nosol_fit(imitation,"Na(c)") && !matches_astra_bas_nosol_fit(imitation,"K(c)") &&
              !matches_astra_bas_nosol_fit({},"K(c)"), "NoSol accepted unverified upper alkali fits");
    }
    record(data,21,202000000,1000000);           // He
    record(data,87,254080000,1040000);           // XeO4, last row of a block
    record(data,88,254080000,1030000);           // XeO3, first row of the next block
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
    rejects([&]{read_astra_bas_gases(data,inputs({"S"}));},"unsupported input element");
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
    check_xenon_oxides(data);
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
    check_air_carbon_catalog(data);
    std::cout << "ASTRA.BAS gas parser checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
