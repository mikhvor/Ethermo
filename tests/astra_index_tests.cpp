#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include "centered_determinant.hpp"
#include "dos_parser.hpp"
#include "dos_report.hpp"
#include "local_astra_catalog.hpp"
#include "mx_resolver.hpp"
#include "test_sandbox.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iterator>
#include <initializer_list>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <string_view>
#include <utility>
#include <vector>

namespace {
using namespace ethermo;
using Counts = std::map<std::string, std::size_t>;

void check(bool value, const char* message) {
    if (!value) throw std::runtime_error(message);
}

ElementVector inputs(std::initializer_list<std::string_view> names) {
    ElementVector atoms{};
    for (auto name : names) ++atoms[element_index(name).value()];
    return atoms;
}

void word(std::string& data, std::size_t row, std::size_t field, std::uint32_t bits) {
    const auto offset = (row / 44) * 3520 + (row % 44) * 4 + field * 176;
    for (unsigned i = 0; i < 4; ++i)
        data.at(offset + i) = static_cast<char>((bits >> (8 * i)) & 255);
}

// Each synthetic fit has a constant heat capacity and a distinct test value.
void record(std::string& data, std::size_t row, std::uint32_t code, std::uint32_t counts,
            float lo = 300, float hi = 6000, float cp = 5) {
    const float fields[]{lo, hi, 42, cp, 0, 0, 0, 0, 0, 0};
    for (unsigned i = 0; i < 10; ++i) {
        std::uint32_t bits{};
        static_assert(sizeof(bits) == sizeof(float));
        std::memcpy(&bits, &fields[i], sizeof(bits));
        word(data, row, i, bits);
    }
    word(data, row, 18, code);
    word(data, row, 19, counts);
}

std::string fixture() {
    std::string bytes(422400, '\0');
    record(bytes, 0, 227000000, 1000000); // Co
    record(bytes, 1, 206000000, 1000000); // C
    record(bytes, 2, 208000000, 1000000); // O
    record(bytes, 3, 206080000, 1010000); // CO
    record(bytes, 4, 227080000, 1010000); // CoO
    record(bytes, 5, 127080000, 1010000, 300, 1800);
    record(bytes, 6, 127080000, 1010000, 1800, 6000);
    record(bytes, 7, 127080000, 3040000); // Co3O4(c), same element code as CoO(c)
    record(bytes, 40, 219000000, 1000000); // K
    record(bytes, 41, 237000000, 1000000); // Rb
    record(bytes, 42, 237000000, 2000000, 300, 1500, 6);
    record(bytes, 43, 219000000, 2000000); // reserved slot, not a K2 gas
    record(bytes, 44, 237000000, 2000000, 1500, 6000, 7);
    // Same overall range, but a different interior boundary in the second fit.
    record(bytes, 45, 237000000, 2000000, 300, 1800, 8);
    record(bytes, 46, 237000000, 2000000, 1800, 6000, 9);
    record(bytes, 60, 247000000, 1000000); // Ag
    record(bytes, 61, 218000000, 1000000); // Ar
    record(bytes, 62, 318000000, 101000000, 300, 2500, 10);
    record(bytes, 63, 318000000, 101000000, 2500, 6000, 11);
    record(bytes, 64, 318000000, 101000000, 300, 2500, 12);
    record(bytes, 65, 318000000, 101000000, 2500, 6000, 13);
    record(bytes, 4207, 219370000, 1010000); // KRb, last physical data slot
    record(bytes, 4208, 219000000, 3000000); // beyond the catalog, not K3
    return bytes;
}

void check_index(const IndexedBasCatalog& catalog, const Counts& expected, bool grouped) {
    check(catalog.index.intervals == expected, "wrong species or active interval count");
    Counts actual;
    for (const auto& species : catalog.species) {
        if (grouped) check(!actual.count(species.name), "multiple grouped records for one species");
        else check(species.intervals.size() == 1, "raw record contains multiple intervals");
        actual[species.name] += species.intervals.size();
    }
    check(actual == expected, "index and returned species disagree");
}

void check_atomic_masses() {
    constexpr std::pair<std::string_view,double> legacy[]{
#include "atomic_masses.inc"
    };
    static_assert(std::size(legacy)==53);
    std::array<bool,element_count> seen{};
    for(const auto& item:legacy) {
        const auto e=element_index(item.first).value();
        check(!seen[e] && atomic_mass_g_mol(e)==item.second && !astra_supplemental_mass_g_mol(e),
              "pinned NASA mass changed or duplicated");
        seen[e]=true;
    }
    // Independent checks from the shared ASTRA/INFO float table and
    // the six significant digits printed for 900 g of each element.
    struct Reference { std::string_view symbol; std::uint32_t bits; double moles; };
    constexpr Reference ref[]{
        {"As", 0x4295d7dcu, 12.0126},
        {"Se", 0x429deb85u, 11.3982},
        {"Y", 0x42b1cfd2u, 10.1231},
        {"Pd", 0x42d4cccdu, 8.45865},
        {"Sb", 0x42f38000u, 7.3922},
        {"Te", 0x42ff3333u, 7.05329},
        {"La", 0x430ae7cfu, 6.47922},
        {"Ce", 0x430c1eb8u, 6.42307},
        {"Pr", 0x430ce85fu, 6.38716},
        {"Nd", 0x43103d71u, 6.2396},
        {"Pm", 0x43110000u, 6.2069},
        {"Sm", 0x43166666u, 5.98404},
        {"Eu", 0x4317f5c3u, 5.92261},
        {"Gd", 0x431d4000u, 5.72337},
        {"Tb", 0x431eece7u, 5.66303},
        {"Dy", 0x43228000u, 5.53846},
        {"Ho", 0x4324ee2fu, 5.45685},
        {"Er", 0x4327428fu, 5.38084},
        {"Tm", 0x4328ef28u, 5.32752},
        {"Yb", 0x432d0a3du, 5.20111},
        {"Lu", 0x432ef852u, 5.14374},
        {"Hf", 0x43327d71u, 5.0423},
        {"Tl", 0x434c5eb8u, 4.40378},
        {"Bi", 0x4350fafbu, 4.30662},
        {"Th", 0x436809c1u, 3.87867},
        {"Pu", 0x43740000u, 3.68852},
    };
    static_assert(std::size(ref)==26);
    for(const auto& item:ref) {
        const auto e=element_index(item.symbol).value();
        float mass{};
        static_assert(sizeof(mass)==sizeof(item.bits));
        std::memcpy(&mass,&item.bits,sizeof(mass));
        check(!seen[e] && atomic_mass_g_mol(e)==mass && astra_supplemental_mass_g_mol(e)==mass,
              "incorrect supplemental ASTRA mass");
        check(std::abs(900.0/mass-item.moles)<=(item.moles>=10 ? 5e-5 : 5e-6),
              "mass disagrees with ASTRA report");
        seen[e]=true;
    }
    for(std::size_t e=0;e<element_count;++e)
        check(atomic_mass_g_mol(e).has_value()==seen[e],"unexpected element mass");
    check(!atomic_mass_g_mol(element_count),"out-of-range mass");
}

// An installed He supplement applies only to its own N row. Other
// compositions can use unmodified BAS, even if the overlay uses NASA.
void check_mixed_sources(std::string bytes) {
    record(bytes, 8, 220170000, 1020000); // CaCl2
    record(bytes, 9, 220000000, 1000000); // Ca
    record(bytes, 10, 217000000, 1000000); // Cl
    auto rows=decode_astra_bas_index(bytes,{inputs({"Co","O","Ar"}),inputs({"Ca","Cl","Ar"})},false,false);
    auto bas=std::make_shared<DosOverlayFallback>();
    bas->rows=std::move(rows.species);
    bas->index=std::make_shared<const AstraBasIndex>(std::move(rows.index));
    for(const std::string axis:{"P=.1","V=1"}) {
        auto job=parse_dos("<Noion<Incomp>"+axis+",T=2000,(N0%Co1O),(N1%He),(N2%CaCl2),(80%Ar),"
                           "N0=20,0,0,N1=0,20,0,N2=0,0,20;\nHe,300,6000,45,5,0,0,0,0,0,1000;\nEND");
        job.installed_astra_overlay=true;
        job.local_astra_catalog_source="data/astra-incomp.txt";
        job.composition_catalogs={DosPointCatalog::bas,DosPointCatalog::supplement,DosPointCatalog::bas};
        job.overlay_fallback=bas;
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==3,"lost an N row in a mixed catalog");
        for(const auto& p:report.points) {
            check(p.error.empty() && p.output,"mixed catalog applied a NASA restriction to an ASTRA.BAS point");
            if(p.catalog==DosPointCatalog::bas)
                for(const auto& w:p.warnings)check(w.find("NASA")==std::string::npos,"NASA salt warning on a BAS row");
        }
    }
}

void check_formulas(const std::string& bytes) {
    check(astra_formula_atoms("HF")==inputs({"Hf"}) && astra_formula_atoms("H1F")==formula_atoms("HF") &&
          astra_formula_atoms("HO2")==inputs({"Ho","Ho"}) && astra_formula_atoms("H1O2")==formula_atoms("HO2") &&
          astra_formula_atoms("BI2")==inputs({"Bi","Bi"}) && astra_formula_atoms("B1I2")==formula_atoms("BI2"),
          "DOS formula ambiguity changed");
    const auto catalog = decode_astra_bas_index(bytes, {inputs({"C", "Co", "O"})}, false, true);
    check_index(catalog, {{"Co", 1}, {"C", 1}, {"O", 1}, {"CO", 1}, {"CoO", 1},
                          {"CoO(c)", 2}, {"Co3O4(c)", 1}}, true);
    check(catalog.index.condensed_intervals("CoO(c)") == 2 &&
          catalog.index.condensed_intervals("Co3O4(c)") == 1 &&
          !catalog.index.condensed_intervals("CoO") && !catalog.index.condensed_intervals("Co(c)"),
          "indexed condensed interval lookup is not phase-specific");
    const auto& data = catalog.species;
    check(find_species(data, "Co").atoms == inputs({"Co"}) &&
          find_species(data, "CO").atoms == inputs({"C", "O"}), "Co and CO were conflated");
    const auto& oxide = find_species(data, "CoO(c)");
    const auto& other = find_species(data, "Co3O4(c)");
    check(!find_species(data, "CoO").condensed && oxide.condensed && other.condensed &&
          oxide.atoms == inputs({"Co", "O"}) && other.atoms == inputs({"Co", "Co", "Co", "O", "O", "O", "O"}),
          "oxide phase or stoichiometry was lost");
    const auto separate = decode_astra_bas_index(bytes, {inputs({"Co"}), inputs({"C", "O"})}, false, true);
    check_index(separate, {{"Co", 1}, {"C", 1}, {"O", 1}, {"CO", 1}}, true);
    const auto raw=decode_astra_bas_index(bytes,{inputs({"C","Co","O"})},false,false);
    const auto groups=group_astra_records(raw.species,false,{},&raw.index);
    check(groups.size()==7,"neutral selection merged Co and CO");
    auto missing=raw.species;
    missing.pop_back();
    bool rejected=false;
    try { (void)group_astra_records(missing,false,{},&raw.index); }
    catch(const std::runtime_error&) {rejected=true;}
    check(rejected,"incomplete indexed snapshot accepted");
}

void check_krb_error(const DosJob& job,const std::vector<Species>& table,bool hint) {
    std::string message;
    try { (void)execute_dos(job,{},table); }
    catch(const std::runtime_error& error) { message=error.what(); }
    const auto op=job.exclusions.empty() ? "FIX" : "DEL";
    check(message.find(std::string(op)+" species is unavailable")!=std::string::npos &&
          (message.find("DEL=K1Rb")!=std::string::npos)==hint,"incorrect KRb constraint diagnostic");
}

void check_order(const std::string& bytes) {
    const auto both = inputs({"K", "Rb"});
    const auto raw = decode_astra_bas_index(bytes, {both}, false, false);
    check_index(raw, {{"K", 1}, {"Rb", 1}, {"Rb2", 4}, {"KRb", 1}}, false);
    const std::vector<std::string> order{"K", "Rb", "Rb2", "Rb2", "Rb2", "Rb2", "KRb"};
    for (std::size_t i = 0; i < order.size(); ++i)
        check(raw.species.at(i).name == order[i], "physical BAS order lost");
    for (unsigned i = 0; i < 4; ++i) {
        const auto cp = nasa_properties(raw.species.at(i + 2), i % 2 ? 2000 : 1000).cp_J_mol_K;
        check(std::abs(cp - (6 + i) * 4.184) < 1e-10, "duplicate fit order lost");
    }
    const auto grouped = decode_astra_bas_index(bytes, {both, both}, false, true);
    check_index(grouped, {{"K", 1}, {"Rb", 1}, {"Rb2", 2}, {"KRb", 1}}, true);
    check(find_species(grouped.species, "KRb").atoms == both, "KRb decoding failed");
    const auto& rb2 = find_species(grouped.species, "Rb2");
    check(std::abs(nasa_properties(rb2, 1500).cp_J_mol_K - 6 * 4.184) < 1e-10 &&
          std::abs(nasa_properties(rb2, 2000).cp_J_mol_K - 7 * 4.184) < 1e-10,
          "grouping did not retain the first fit and its closed endpoint");
    const auto separate = decode_astra_bas_index(bytes, {inputs({"K"}), inputs({"Rb"})}, false, true);
    check_index(separate, {{"K", 1}, {"Rb", 1}, {"Rb2", 2}}, true);
    for(const auto* name:{"KRb","RbK","KRb01","Rb01K01","KRb01,KRb","KRb,KRb01","Rb01K01,RbK","RbK,Rb01K01"}) {
        const auto job=parse_dos(std::string("<Noion>P=.1,T=3000,[K]=1,[Rb]=1,DEL=")+name+";");
        check_krb_error(job,grouped.species,true);
        check_krb_error(job,separate.species,false);
    }
    check_krb_error(parse_dos("<Noion>P=.1,T=3000,[Kr]=1,[B]=1,DEL=KRb;"),grouped.species,false);
    check_krb_error(parse_dos("<Noion>P=.1,T=3000,[Kr]=1,[B]=1,DEL=KRb01;"),grouped.species,false);
    check_krb_error(parse_dos("<Noion>P=.1,T=3000,[K]=1,[Rb]=1,DEL=K01Rb01;"),separate.species,false);
    check_krb_error(parse_dos("<Ion>P=.1,T=3000,[K]=1,[Rb]=1,DEL=+1*Rb01K01;"),grouped.species,false);
    check_krb_error(parse_dos("<Noion>P=.1,T=3000,[K]=1,[Rb]=1,DEL=K*Rb01K01;"),grouped.species,false);
    check_krb_error(parse_dos("<Noion>P=.1,T=3000,[K]=1,[Rb]=1,FIX=RbK-.01;"),grouped.species,false);
    check_krb_error(parse_dos("<Noion>P=.1,T=3000,[K]=1,[Rb]=1,DEL=K*RbK;"),grouped.species,false);
}

void check_ions(const std::string& bytes) {
    const auto mixture = inputs({"Ag", "Ar"});
    const auto neutral = decode_astra_bas_index(bytes, {mixture}, false, false);
    check_index(neutral, {{"Ag", 1}, {"Ar", 1}}, false);
    for (const auto& gas : neutral.species) check(!gas.charge, "ion in neutral snapshot");
    // The only cation is Ar+. Ag is a neutral diluent.
    const auto ionized = decode_astra_bas_index(bytes, {mixture}, true, true);
    const auto& pinned = find_species(nasa_species(), "e-");
    check_index(ionized, {{"Ar", 1}, {"Ag", 1}, {"Ar+", 2}, {"e-", pinned.intervals.size()}}, true);
    const auto& ion = find_species(ionized.species, "Ar+");
    const auto& electron = find_species(ionized.species, "e-");
    check(ion.charge == 1 && ion.atoms == inputs({"Ar"}) && !ion.condensed &&
          std::abs(nasa_properties(ion, 3000).cp_J_mol_K - 11 * 4.184) < 1e-10,
          "wrong ion identity or repeated fit");
    check(electron.charge == -1 && electron.atoms == ElementVector{} && electron.reference == pinned.reference,
          "wrong electron identity or source");
    for (std::size_t i = 0; i < pinned.intervals.size(); ++i)
        check(electron.intervals[i].coefficients == pinned.intervals[i].coefficients, "wrong electron polynomial");
}

void rejects(std::string_view data, const ElementVector& atoms, const char* reason, bool ionized = false) {
    try { (void)decode_astra_bas_index(data, {atoms}, ionized, true); }
    catch (const std::runtime_error&) { return; }
    throw std::runtime_error(reason);
}

void check_damage(const std::string& bytes) {
    const auto both = inputs({"K", "Rb"});
    rejects(std::string_view(bytes).substr(1), both, "truncated catalog accepted");
    auto bad = bytes;
    record(bad, 44, 237000000, 2000000, 1501, 6000);
    rejects(bad, both, "gap between gas intervals accepted");
    bad = bytes;
    record(bad, 6, 127080000, 1010000, 1801, 6000);
    rejects(bad, inputs({"Co", "O"}), "gap between condensed intervals accepted");
    bad = bytes;
    word(bad, 46, 3, 0x7fc00000); // NaN in the otherwise discarded fit
    rejects(bad, both, "nonfinite repeated gas fit accepted");
    bad = bytes;
    record(bad, 65, 318000000, 101000000, 2500, 5000);
    rejects(bad, inputs({"Ag", "Ar"}), "different repeated ion bounds accepted", true);
    bad = bytes;
    word(bad, 4207, 19, 1000000);
    rejects(bad, both, "missing Rb count in KRb accepted");
    bad = bytes;
    word(bad, 41, 18, 0);
    word(bad, 41, 19, 0);
    rejects(bad, both, "Rb2 and KRb masked a missing neutral Rb atom");
    bad = bytes;
    record(bad, 70, 171000000, 1000000);
    rejects(bad, inputs({"Lu"}), "unverified directory accepted a condensate without the gas atom");
    bad = bytes;
    word(bad, 62, 19, 1000000);
    rejects(bad, inputs({"Ag", "Ar"}), "zero charge on indexed cation accepted", true);
}
// Exercise the report independently of the optional DOS database. Build
// a consistent one-record snapshot after testing directory integrity.
void check_pure_condensate_report(std::string bytes) {
    record(bytes,70,171000000,1000000);
    record(bytes,71,271000000,1000000);
    auto sample=decode_astra_bas_index(bytes,{inputs({"Lu"})},false,false);
    const auto& solid=find_species(sample.species,"Lu(c)");
    auto index=std::make_shared<AstraBasIndex>();
    index->intervals.emplace(solid.name,1);
    for(const auto* mode:{"PrM","PrC","PrR","PrP"}) {
        auto job=parse_dos(std::string("<Noion<PrTE<")+mode+">V=1,2,T=1000,(100%Lu);");
        job.local_astra_index=index;
        job.local_astra_catalog_source="ASTRA.BAS";
        job.astra_user_database=true;
        job.astra_user_species=std::make_shared<const std::vector<Species>>(std::vector<Species>{solid});
        const auto report=execute_dos(job,{},nasa_species());
        check(report.status=="partial" && report.points.size()==2,"missing partial V,T series");
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& point=report.points[i];
            check(!point.output && point.error.empty() && point.condensate_tv,"missing pure phase");
            const auto& state=*point.condensate_tv;
            const auto expected=nasa_properties(solid,1000);
            check(state.requested_volume_m3_kg==i+1 && state.name==solid.name &&
                  state.moles==1000. / atomic_mass_g_mol(*element_index("Lu")).value() &&
                  state.properties.enthalpy_J==state.moles*expected.h_J_mol &&
                  state.properties.entropy_J_per_K==state.moles*expected.s_J_mol_K &&
                  state.properties.frozen_heat_capacity_J_per_K==state.moles*expected.cp_J_mol_K,
                  "tabulated pure phase data changed with requested volume");
        }
        const auto text=dos_report(report),json=dos_json(report);
        check(text.find("Давление не определено")!=std::string::npos &&
              text.find("Lu(c)")!=std::string::npos && text.find("H, ккал/кг")!=std::string::npos &&
              json.find("\"pressure_Pa\":null")!=std::string::npos &&
              json.find("\"material_volume_m3\":null")!=std::string::npos &&
              json.find("\"internal_energy_J\":null")!=std::string::npos &&
              json.find("\"volume_verified\":false")!=std::string::npos,
              "unknown V,T quantities were reported as known");
    }
    auto overlay=parse_dos("<Noion<Incomp>V=1,T=1000,[Lu]=1;\nK*Lu,800,1500,50,5,0,0,0,0,0,-20000;\nEND");
    auto base=std::make_shared<DosOverlayFallback>();
    base->index=index;
    base->rows.push_back(solid);
    overlay.incomp_base=base;
    const auto report=execute_dos(overlay,{},nasa_species());
    const auto& pt=report.points.at(0);
    check(pt.incomp_bas && pt.condensate_tv && !pt.output && pt.error.empty() &&
          std::abs(pt.condensate_tv->properties.frozen_heat_capacity_J_per_K/pt.condensate_tv->moles-5*4.184)<1e-10,
          "V,T must use the active Incomp fit for the only indexed condensate");
}

bool warned(const DosPoint& point,std::string_view text) {
    for(const auto& warning:point.warnings)
        if(warning.find(text)!=std::string::npos)return true;
    return false;
}

double amount(const Result& state,std::string_view name) {
    for(const auto& item:state.amounts)if(item.name==name)return item.moles;
    throw std::runtime_error("missing product "+std::string(name));
}

const Result& direct_state(const DosPoint& point) {
    if(point.skipped || !point.error.empty() || !point.output || !point.output->snapshot)
        throw std::runtime_error("missing direct calculation at point "+std::to_string(point.index+1)+
                                 (point.skipped ? " (skipped)" : ": "+point.error));
    return std::get<SingleSnapshot>(point.output->snapshot->result).tp_result.value();
}

void check_isolated_transitions(const std::filesystem::path& path,const std::string& bytes) {
    struct Case {
        const char* name;
        ElementVector feed;
        std::size_t slot;
        int join;
        const char *axis,*composition;
        std::array<double,3> cp;
    };
    // Frozen heat capacity of the full mixture in J/(kg K), from DOSBox.
    for(const auto& item:{
            Case{"Al2O3(c)",inputs({"Al","O"}),1132,2327,"2326.75,2327,2327.25","(50%Al2O3),(50%Ar)",{273393,1059,273414}},
            Case{"Fe2O3(c)",inputs({"Fe","O"}),1470,955,"954.75,955,955.25","(50%Fe2O3),(50%Ar)",{1920.72,697.593,1889.1}},
            Case{"Ba(c)",inputs({"Ba"}),3077,1000,"999.999,1000,1000.001","[Ba]=1,[Ar]=1",{20196.2,347.349,20196.2}}}) {
        const auto read=[&](const std::string& data) {
            const auto catalog=decode_astra_bas_index(data,{item.feed},false,true);
            return find_species(catalog.species,item.name);
        };
        const auto phase=read(bytes);
        check(phase.astra_transition_fits && phase.astra_transition_fits->size()==2 &&
              phase.astra_transition_fits->back().minimum_K==item.join &&
              astra_transition_boundaries(phase).size()==4,"wrong pair of verified BAS transition fits");
        for(auto slot:{item.slot,item.slot+1}) {
            auto edited=bytes;
            word(edited,slot,3,0x40a00000); // Valid finite replacement coefficient.
            check(matches_astra_bas_index(edited) && !read(edited).astra_transition_fits,
                  "edited BAS polynomial enabled a DOS transition");
        }
        auto edited=bytes;
        word(edited,3,1,0); // Alter an unused H bound while keeping both fits intact.
        check(!matches_astra_bas_index(edited) && !read(edited).astra_transition_fits,
              "unverified directory enabled a BAS transition");
        for(const auto* mode:{"<Noion>","<Ion>"}) {
            const auto run=[&](const std::string& condition,const DosOptions& opts) {
                auto job=parse_dos(std::string(mode)+"P=.1,"+condition+","+item.composition+";");
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                return execute_dos(job,opts,nasa_species());
            };
            const auto grid=run(std::string("T=")+item.axis,{});
            for(std::size_t i=0;i<item.cp.size();++i) {
                const auto& state=direct_state(grid.points.at(i));
                check(std::abs(state.properties.frozen_heat_capacity_J_per_K/item.cp[i]-1)<.0001,
                      "incorrect BAS transition or exact upper-fit heat capacity");
            }
            DosOptions opts;
            opts.t_min=item.join-.125;
            opts.t_max=item.join+.125;
            opts.temperature_bounds_explicit=true;
            std::ostringstream axis;
            axis<<std::setprecision(17)<<"S="<<direct_state(grid.points.at(1)).properties.entropy_J_per_K/1000.;
            const auto inverse=run(axis.str(),opts);
            const auto& root=inverse.points.at(0).ps_result;
            check(root && root->tp_result.temperature_K==item.join,"lost exact upper-fit entropy solution");
        }
    }
}

void check_condensed_transitions(const std::filesystem::path& path,const std::string& bytes) {
    {
        auto job=parse_dos("<Noion>P=.1,T=1235.07995605,1235.0799560546875,1235.07999,1235.08,[Ag]=1,[Ar]=1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        for(std::size_t i=0;i<4;++i) {
            const auto& state=direct_state(report.points.at(i));
            check(std::abs(state.properties.frozen_heat_capacity_J_per_K-(i==0 ? 37351.56 : 366.576))<.02,
                  "Ag must switch to the upper fit at the exact BAS join");
        }
    }

    // DOSBox P,T series at the join and 0.25 K to either side. The Ag
    // middle input is the decimal just below its binary32 join.
    struct Case {
        const char* formula;
        std::size_t slot;
        double t;
        std::array<double,3> cp;
    };
    for(const auto& item:{
            Case{"Cu",1398,1358,{63685.9,517.77,63685.8}},
            Case{"Ni",569,631,{942.763,594.347,945.263}},
            Case{"Ni",570,700,{1307.55,523.651,1310.35}},
            Case{"Ni",1579,1728,{87136.7,606.055,87137.7}},
            Case{"Fe",1458,800,{613.999,614.021,614.057}},
            Case{"Fe",1459,1042,{873.482,872.079,870.683}},
            Case{"Fe",1460,1184,{4902.29,572.696,4884.45}},
            Case{"Fe",1461,1665,{4600,646.161,4607.95}},
            Case{"Fe",1462,1809,{72242.3,697.17,72251.3}},
            Case{"SiO2",803,848,{1986.08,821.426,1953.71}},
            Case{"SiO2",804,1200,{9666.62,852.654,9667.43}},
            Case{"SiO2",805,1996,{40195.1,955.014,40211.7}},
            Case{"Mn",1621,1000,{11815.6,616.638,11809.3}},
            Case{"Mn",1622,1360,{11805,693.287,11820.3}},
            Case{"Mn",1623,1410,{10225.8,714.32,10231}},
            Case{"Mn",1624,1517,{74419.4,724.556,74421.4}},
            Case{"Ag",1442,1235.07995605,{37349.9,37351.7,37353.5}}}) {
        const std::string formula=item.formula;
        std::ostringstream input;
        input<<std::setprecision(17)<<"<Noion>P=.1,T="<<item.t-.25<<','<<item.t<<','<<item.t+.25
             <<(formula=="SiO2" ? ",(50%SiO2),(50%Ar);" : ",["+formula+"]=1,[Ar]=1;");
        auto job=parse_dos(input.str());
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto grid=execute_dos(job,{},nasa_species());
        for(std::size_t i=0;i<item.cp.size();++i) {
            const auto& state=direct_state(grid.points.at(i));
            // Small enthalpy jumps amplify rounding of the BAS fits in Cp.
            const bool small_jump=(formula=="Ni" && item.t<=700) || (formula=="Fe" && item.t==1184);
            const double tolerance=small_jump && i!=1 ? .002 : .00015;
            check(std::abs(state.properties.frozen_heat_capacity_J_per_K/item.cp[i]-1)<tolerance,
                  ("DOSBox condensed transition Cp mismatch at "+formula+" "+std::to_string(item.t)).c_str());
        }
        // The two Ni ranges occupy separate parts of the binary directory.
        auto edited=bytes;
        word(edited,item.slot,3,0x40a00000);
        const auto changed=decode_astra_bas_index(edited,{job.elements},false,true);
        check(matches_astra_bas_index(edited) && !find_species(changed.species,formula+"(c)").astra_transition_fits,
              "unverified transition coefficients activated");
    }
}

void check_inverse_table_gap(const std::filesystem::path& path) {
    // Rounded DOSBox numbers at 3000 K fall between the two Br/Ar fits.
    for(const auto& item:{"P=.1,I=7881.68","V=1,U=7491.26","P=.1,S=3.41944","V=1,S=3.2491"}) {
        const auto run=[&](double lo,double hi) {
            auto job=parse_dos(std::string("<Ion<InSI<PrSI>")+item+",(80%Br),(20%Ar),FIX=Ar-.1;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions opts;
            opts.t_min=lo;
            opts.t_max=hi;
            return execute_dos(job,opts,nasa_species());
        };
        const auto missing=run(2800,3200);
        const auto& p=missing.points.at(0);
        const auto target=std::string(item).substr(std::string(item).find(',')+1);
        const auto message="Скачок "+target.substr(0,1)+" на стыке таблиц";
        check(!p.error.empty() && !p.has_full_result() && p.temperature_candidates.empty() &&
              p.error.find(message)!=std::string::npos && p.error.find("3000 К")!=std::string::npos &&
              p.error.find("3000.0000000000005 К")!=std::string::npos &&
              p.error.find(target.substr(2))!=std::string::npos &&
              p.error.find(target.front()=='S'?"кДж/(кг·К)":"кДж/кг")!=std::string::npos &&
              dos_json(missing).find(message)!=std::string::npos && dos_report(missing).find(message)!=std::string::npos,
              "unreachable target at a BAS join lost its two verified values");
        const auto cold=run(2800,3000);
        check(!cold.points.at(0).error.empty() && cold.points.at(0).error.find("Скачок")==std::string::npos,
              "BAS join warning used a temperature outside the search limits");
    }
}
void check_nickel_entropy(const std::filesystem::path& path) {
    for(const auto* mode:{"<Noion>","<Ion>"})for(bool volume:{false,true}) {
        const auto run=[&](const std::string& axis,const DosOptions& opts) {
            auto job=parse_dos(std::string(mode)+(volume?"V=1,":"P=.1,")+axis+",[Ni]=1,[Ar]=1;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return execute_dos(job,opts,nasa_species());
        };
        const auto direct=run("T=699.75,700.25,700",{});
        for(std::size_t i=0;i<3;++i) {
            const auto& state=direct_state(direct.points.at(i));
            const double t=state.temperature_K;
            std::ostringstream target;
            target<<std::setprecision(17)<<"S="<<state.properties.entropy_J_per_K/1000;
            DosOptions opts;
            opts.t_min=t-.1;
            opts.t_max=t+.125;
            const auto inverse=run(target.str(),opts);
            const auto& point=inverse.points.at(0);
            check(point.error.empty() && (volume ? bool(point.vs_result) : bool(point.ps_result)),
                  "Ni transition entropy was not recovered");
            const auto& result=volume ? point.vs_result->tv_result : point.ps_result->tp_result;
            check(std::abs(result.temperature_K-t)<.00001 && amount(result,"Ni(c)")>0 &&
                  std::abs(result.properties.entropy_J_per_K-state.properties.entropy_J_per_K)<.00001,
                  "Ni transition direct entropy mismatch");
            if(i==2) {
                check(!point.partial_entropy && !warned(point,"убывает"),"upper Ni fit mislabeled as decreasing");
                continue;
            }
            check(inverse.status=="partial" && !point.has_full_result() && point.partial_entropy &&
                  warned(point,"прямым расчётом") && dos_report(inverse).find("ЧАСТИЧНЫЙ РЕЗУЛЬТАТ")!=std::string::npos &&
                  dos_json(inverse).find("\"status\":\"partial\",\"result\":")!=std::string::npos,
                  "missing partial result on a declining Ni entropy branch");
            opts.t_min=t;
            const auto edge=run(target.str(),opts);
            check(edge.points.at(0).partial_entropy && warned(edge.points.at(0),"убывает"),
                  "Ni entropy warning lost at manual endpoint");
        }
    }
}

void check_nitrate_transitions(const std::filesystem::path& path) {
    const std::string feed=",(8.0045%N2H4O3),(91.9955%Ar),FIX=K*N2H4O3-1;";
    for(const auto* mode:{"<Noion>","<Ion>"}) {
        const auto run=[&](const std::string& axis,const DosOptions& opts) {
            auto job=parse_dos(std::string(mode)+"P=.1,"+axis+feed);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return execute_dos(job,opts,nasa_species());
        };
        const auto direct=run("T=398.999,399,399.001",{});
        // Total mixture heat capacities from the DOS reports, including Ar.
        const double cp[]={2696.17,638.251,2696.18};
        for(unsigned i=0;i<3;++i) {
            const auto& state=direct_state(direct.points.at(i));
            check(std::abs(state.properties.frozen_heat_capacity_J_per_K-cp[i])<.03,
                  "N2H4O3(c) transition or exact table join was lost");
        }
        DosOptions opts;
        opts.t_min=398;
        opts.t_max=400;
        const std::string entropy="S=3.9159830663449916";
        const auto both=run(entropy,opts);
        const auto& roots=both.points.at(0).temperature_candidates;
        check(roots.size()==2 && roots[0].temperature_K==399 &&
              std::abs(roots[1].temperature_K-399.777)<.002,"missed separate entropy solution");
        opts.t_max=399.1;
        const auto narrow=run(entropy,opts);
        const auto& solution=narrow.points.at(0).ps_result;
        check(solution && solution->tp_result.temperature_K==399,"failed to isolate the 399 K solution");
    }

    // The text fit owns 399 K. The BAS upper polynomial is only used
    // between that endpoint and the next binary32 temperature.
    for(const auto* mode:{"<Noion<Incomp>","<Ion<Incomp>"})for(bool volume:{false,true}) {
        const auto axis=volume?"V=1,S=3.9675310591167929":"P=.1,S=3.9159830823412038";
        const auto run=[&](double lo,double hi,const std::string& fits="K*N2H4O3,398.9,399,55,5,0,0,0,0,0,0;") {
            auto job=parse_dos(std::string(mode)+axis+feed+"\n"+fits+"\nEND");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions opts;
            opts.t_min=lo;
            opts.t_max=hi;
            return execute_dos(job,opts,nasa_species());
        };
        const auto on_upper=[](double t) {
            return t>399 && t<std::nextafter(399.f,400.f) && std::abs(t-399.00001)<.00002;
        };
        for(double hi:{399.2,399.000015}) {
            const auto one=run(398.8,hi);
            const auto& point=one.points.at(0);
            check(point.error.empty() && (volume?point.vs_result.has_value():point.ps_result.has_value()),
                  "lost or duplicated an entropy root above the Incomp endpoint");
            const auto& state=volume?point.vs_result->tv_result:point.ps_result->tp_result;
            check(on_upper(state.temperature_K),"entropy solution used the wrong side of the Incomp endpoint");
            const auto text=dos_report(one);
            const std::string label="T, K = ";
            const auto pos=text.find(label);
            check(pos!=std::string::npos && std::stod(text.substr(pos+label.size()))==state.temperature_K,
                  "text report rounded the solution back onto the private fit");
        }
        // A different species can change fits at either end of the
        // narrow segment. Its endpoint state must not hide this branch.
        for(const auto* fits:{"Ar,398.9,399,40,5,0,0,0,0,0,0;",
                "K*N2H4O3,398.9,399,55,5,0,0,0,0,0,0;\nAr,399.000015,400,40,5,0,0,0,0,0,0;"}) {
            const auto one=run(398.8,399.2,fits);
            const auto& point=one.points.at(0);
            check(point.error.empty() && (volume?point.vs_result.has_value():point.ps_result.has_value()),
                  "another species hid an entropy root above the Incomp endpoint");
            const auto& state=volume?point.vs_result->tv_result:point.ps_result->tp_result;
            check(on_upper(state.temperature_K) && state.temperature_K<399.000015,
                  "entropy solution did not use the exposed upper fit");
        }
        const auto both=run(398,400);
        const auto& roots=both.points.at(0).temperature_candidates;
        check(roots.size()==2 && on_upper(roots[0].temperature_K) &&
              roots[1].temperature_K>399.7 && roots[1].temperature_K<399.9,
              "missed a separate entropy solution after the Incomp endpoint");
    }
}

void check_fixed_vapor(const std::filesystem::path& path) {
    // At low pressure or high temperature the positive ions can carry
    // all free atoms. Keep the solid candidate on both sides of saturation.
    struct Example { std::string metal,fixed,input; };
    for(const auto& [metal,fixed,text]:{
        Example{"Ni","Ni","<Ion>P=.001,T=3000,4500,(100%Ni),FIX=Ni-1;"},
        Example{"Tm","Ar","<Ion>P=.1,T=3000,5000,(3.9948%Ar),(96.0052%Tm),FIX=Ar-1;"},
        Example{"K","K","<Ion>P=.1,T=3000,4000,(100%K),FIX=K-1;"}}) {
        auto job=parse_dos(text);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const double free_atoms=job.elements[*element_index(metal)]-(metal==fixed?1:0);
        for(size_t i=0;i<2;++i) {
            const auto& state=direct_state(report.points.at(i));
            std::map<std::string,double> n;
            for(const auto& row:state.amounts)n.emplace(row.name,row.moles);
            const auto phase=n.at(metal+"(c)"),ion=n.at(metal+"+");
            const auto dimer=metal=="K"?n.at("K2+"):0.;
            check((i==0?phase>0:phase==0) && n.at(fixed)==1 &&
                  std::abs((phase+ion+2*dimer)/free_atoms-1)<1e-8 &&
                  std::abs(n.at("e-")/(ion+dimer)-1)<1e-8 &&
                  state.max_kkt_residual<=1e-8,"atomic vapor must retain only stable condensate after FIX");
        }
    }
    {
        auto job=parse_dos("<Ion>P=.001,T=500,1500,2500,3000,3500,(50%K),(50%Zn),FIX=K-1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==5,"missing K/Zn temperatures");
        for(size_t i=0;i<report.points.size();++i) {
            const auto& state=direct_state(report.points[i]);
            std::map<std::string,double> n;
            for(const auto& row:state.amounts)n.emplace(row.name,row.moles);
            check((n.at("Zn(c)")>0)==(i==0) && (n.at("K(c)")>0)==(i<2) && n.at("K")==1,
                  "K/Zn stability after FIX");
            const double k=n.at("K(c)")+n.at("K+")+2*n.at("K2+")+1;
            const double zn=n.at("Zn(c)")+n.at("Zn+")+n.at("Zn");
            const double charge=n.at("K+")+n.at("K2+")+n.at("Zn+");
            check(std::abs(k/job.elements[*element_index("K")]-1)<1e-8 &&
                  std::abs(zn/job.elements[*element_index("Zn")]-1)<1e-8 &&
                  std::abs(charge/n.at("e-")-1)<1e-8 && state.max_kkt_residual<=1e-8,
                  "K/Zn vapor or charge balance after FIX");
        }
    }
    for(bool volume:{false,true}) {
        auto job=parse_dos(std::string("<Ion>")+(volume?"V=1":"P=.1")+
                           ",T=1500,2000,3500,(10%K),(90%Cl),FIX=K-.1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==3,"missing K/Cl temperatures");
        for(size_t i=0;i<report.points.size();++i) {
            const auto& state=direct_state(report.points[i]);
            std::map<std::string,double> n;
            for(const auto& row:state.amounts)n.emplace(row.name,row.moles);
            const double salt=n.at("KCl(c)")+n.at("KCl")+2*n.at("K2Cl2");
            const double k=salt+n.at("K+")+2*n.at("K2+")+n.at("K");
            const double cl=salt+n.at("Cl-")+n.at("Cl")+2*n.at("Cl2");
            check(n.at("K")==.1 && n.at("K(c)")==0 && (n.at("KCl(c)")>0)==(volume && i==0) &&
                  std::abs(k/job.elements[*element_index("K")]-1)<1e-8 &&
                  std::abs(cl/job.elements[*element_index("Cl")]-1)<1e-8 &&
                  std::abs((n.at("K+")+n.at("K2+"))/(n.at("Cl-")+n.at("e-"))-1)<1e-8 &&
                  state.max_kkt_residual<=1e-8,"K/Cl phases and charge after neutral gas FIX");
            if(i==0)check(std::abs(n.at("KCl")-(volume?1.38997:1.8316))<1e-4,"KCl gas differs from DOS");
        }
    }
    // Cs2 and Na2 are still available after FIX. Test both a salt
    // precipitating in excess halogen and a vapor in excess metal.
    for(const std::string metal:{"Cs","Na"}) {
        const auto text=metal=="Cs" ? "<Ion>P=.001,T=800,1000,(1%Cs),(99%F),FIX=Cs-.01;" :
                                      "<Ion>P=.001,T=1500,2000,(90%Na),(10%F),FIX=Na-.01;";
        auto job=parse_dos(text);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        for(size_t i=0;i<2;++i) {
            const auto& state=direct_state(report.points.at(i));
            std::map<std::string,double> n;
            for(const auto& row:state.amounts)n.emplace(row.name,row.moles);
            check(n.at(metal)==.01 && n.at(metal+"2")>0 && n.at(metal+"F")>0 &&
                  (n.at(metal+"F(c)")>0)==(metal=="Cs" && i==0) &&
                  std::abs(n.at(metal+"+")/(n.at("F-")+n.at("e-"))-1)<1e-8 &&
                  state.max_kkt_residual<=1e-8,"fluoride phase or charge after gas FIX");
        }
    }
    // At saturation the partial pressures of the free vapor depend
    // only on T, even when the total gas amount rounds to one mole.
    for(const std::string metal:{"Cu","Ni"})for(bool ion:{false,true}) {
        if(!ion && metal=="Ni")continue; // No other neutral nickel gas in BAS.
        std::map<std::string,double> partial;
        for(bool volume:{false,true}) {
            auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+(volume?"V=1":"P=.1")+
                               ",T=1000,(100%"+metal+"),FIX="+metal+"-1;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            const auto& state=direct_state(report.points.at(0));
            std::map<std::string,double> n;
            for(const auto& row:state.amounts) {
                check(!row.trace && row.moles>0,"representable free gas marked absent or below range");
                n.emplace(row.name,row.moles);
            }
            check(n.at(metal)==1 && n.at(metal+"(c)")>0 && state.max_kkt_residual<=1e-8,
                  "fixed vapor or phase equilibrium lost");
            if(ion)check(std::abs(n.at(metal+"+")/n.at("e-")-1)<1e-8,"tiny vapor charge mismatch");
            if(!volume && metal=="Cu")
                check(std::abs(n.at("Cu2")/5.88e-17-1)<.001,"Cu2 differs from the DOS Ion result");
            for(const auto& row:state.amounts)if(!row.condensed && row.name!=metal) {
                const double pressure=row.moles*gas_constant*1000/state.properties.ideal_gas_volume_m3;
                if(volume)check(std::abs(pressure/partial.at(row.name)-1)<1e-8,"inconsistent saturated vapor pressure");
                else partial.emplace(row.name,pressure);
            }
        }
    }
}

void check_fixed_vapor_in_argon(const std::filesystem::path& path) {
    for(bool ion:{false,true})for(const std::string metal:{"K","Cs"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto text=std::string(ion?"<Ion>":"<Noion>")+axis+
            ",T=800,1000,1500,2500,3500,(1%"+metal+"),(89%F),(10%Ar),FIX="+metal+"-.01;";
        auto job=parse_dos(text);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==5,"incomplete fluoride series with argon");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            std::map<std::string,double> n;
            double positive=0,negative=0;
            for(const auto& row:state.amounts) {
                n.emplace(row.name,row.moles);
                if(row.charge>0)positive+=row.charge*row.moles;
                if(row.charge<0)negative-=row.charge*row.moles;
            }
            // Independent calculation from the BAS coefficients for
            // the two temperatures on opposite sides of saturation.
            if(metal=="K" && ion && (state.temperature_K==800 || state.temperature_K==1500)) {
                const bool low=state.temperature_K==800,pressure=axis=="P=.1";
                const double cation=low ? (pressure?2.290425674e-20:1.328738877e-20)
                                        : (pressure?2.043036895e-8:8.134593506e-9);
                const double product=low ? (pressure?.24576501653:.24576525981)
                                         : (pressure?.23820079385:.21208512133);
                check(std::abs(n.at("K+")/cation-1)<1e-8 && (n.at("KF(c)")>0)==low &&
                      std::abs(n.at(low?"KF(c)":"KF")/product-1)<1e-8,"KF phase or trace ion with argon");
            }
            const double salt=n.at(metal+"F")+2*n.at(metal+"2F2")+n.at(metal+"F(c)");
            const double halogen=n.at("F")+2*n.at("F2")+n["F-"]+salt;
            const double alkali=n.at(metal)+n.at(metal+"(c)")+2*n[metal+"2"]+
                n[metal+"+"]+2*n[metal+"2+"]+salt;
            check(n.at(metal)==.01 && std::abs(alkali/job.elements[*element_index(metal)]-1)<1e-8 &&
                  std::abs(halogen/job.elements[*element_index("F")]-1)<1e-8 &&
                  std::abs((n.at("Ar")+n["Ar+"])/job.elements[*element_index("Ar")]-1)<1e-8 &&
                  (ion ? std::abs(positive/negative-1)<1e-8 : positive==0 && negative==0) &&
                  state.max_kkt_residual<=1e-8,"fluoride balance with argon after FIX");
        }
    }
}

void check_fixed_salt_balances(const std::filesystem::path& path) {
    const auto run=[&](const std::string& text) {
        auto job=parse_dos(text);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(state.max_kkt_residual<=1e-8,"mixed gas equilibrium after FIX");
        std::map<std::string,double> n;
        for(const auto& row:state.amounts)n.emplace(row.name,row.moles);
        return n;
    };
    for(bool ion:{false,true}) {
        // Count excess iodine without subtracting two large salt totals.
        auto n=run(std::string(ion?"<Ion>":"<Noion>")+"P=.1,T=1500,(100%Li1I),FIX=Li-.00001;");
        const double excess=n.at("I")+2*n.at("I2")+n["I-"]-2*n.at("Li2")-n["Li+"]-2*n["Li2+"]-3*n["Li3+"];
        const double vapor=ion?4.52526220512849e-5:4.52526194542368e-5;
        check(n.at("Li")==1e-5 && std::abs(excess/1e-5-1)<1e-9 && std::abs(n.at("LiI")/vapor-1)<1e-9 &&
              std::abs(n.at("LiI(c)")-7.47117495413)<1e-9,"LiI saturated vapor or iodine excess after FIX");
        if(ion)check(std::abs((n.at("Li+")+n.at("Li2+")+n.at("Li3+"))/(n.at("e-")+n.at("I-"))-1)<1e-8,
                     "saturated LiI charge balance");
    }
    const auto bromide=run("<Noion>P=.001,T=2000,(100%K1Br),FIX=K-.00001;");
    check(bromide.at("K")==1e-5 && std::abs((bromide.at("Br")+2*bromide.at("Br2"))/1e-5-1)<1e-9 &&
          bromide.at("KBr(c)")==0,"one-sided bromine excess after FIX");
    const auto chloride=run("<Ion>P=.001,T=1500,(99%Li1Cl),(1%Ar),FIX=Li-.01;");
    check(chloride.at("Li")==.01 && std::abs(chloride.at("LiCl")-21.45445149)<1e-7 &&
          std::abs(chloride.at("Cl")-.00997424407)<1e-10,"LiCl gas with argon after FIX");
    const auto cluster=run("<Ion>P=.001,T=3000,(45%K),(45%Bi),(10%Ar),FIX=K-.1,Bi-.1;");
    check(cluster.at("K")==.1 && cluster.at("Bi")==.1 && std::abs(cluster.at("Bi2")-1.025463107)<1e-8 &&
          std::abs(cluster.at("K+")+cluster.at("K2+")+cluster.at("Ar+")-cluster.at("e-"))<1e-8,
          "neutral clusters and ionized vapor after two gas FIX entries");

    // Independent high-precision solution of the partial pressures.
    // Atomic vapor must balance even with most Na and Cl in clusters.
    for(bool volume:{false,true})for(bool overlay:{false,true}) {
        const auto n=run(std::string(overlay?"<Noion<Incomp>":"<Noion>")+(volume?"V=1":"P=.1")+
                         ",T=1000,(50%NaCl),(50%Ar),FIX=K*NaCl-.5;"+
                         (overlay?"\nAr,300,400,25,5,0,0,0,0,0,0;\nEND":""));
        const double sodium=n.at("Na")+2*n.at("Na2"),chlorine=n.at("Cl")+2*n.at("Cl2");
        const double gas=n.at("NaCl")+2*n.at("Na2Cl2")+3*n.at("Na3Cl3");
        check(n.at("NaCl(c)")==.5 && n.at("Na(c)")==0 && std::abs(sodium/chlorine-1)<1e-9 &&
              std::abs(sodium/(volume?4.17157393423e-9:5.21645907239e-9)-1)<1e-9 &&
              std::abs(n.at("NaCl")/(volume?.05851828527:.06922449197)-1)<1e-9 &&
              std::abs(gas+sodium-8.05537819305964)<1e-9,"NaCl vapor after condensed FIX");
    }
    for(const std::string ratio:{".999999999","1","1.000000001"}) {
        const auto n=run("<Noion>P=.1,T=500,[Li]=1,[F]="+ratio+",[Ar]=1,FIX=K*Li1F-.01;");
        const double li=n.at("Li")+2*n.at("Li2")+n.at("Li(c)");
        const double f=n.at("F")+2*n.at("F2");
        const double excess=(1-std::stod(ratio))*n.at("Ar");
        check(n.at("LiF(c)")==.01 && (n.at("Li(c)")>0)==(excess>0) &&
              (excess==0 ? std::abs(li/f-1)<1e-8 : std::abs((li-f)/excess-1)<1e-6),
              "lost signed excess after LiF FIX");
    }
    const auto li=run("<Ion>P=.001,T=1200,(100%Li1Cl),FIX=Li1Cl-.00001;");
    check(li.at("LiCl")==1e-5 && std::abs(li.at("LiCl(c)")-23.5880939024)<1e-8 &&
          std::abs(li.at("Li2Cl2")/6.15550377328e-5-1)<1e-8,"saturation with a small fixed molecular gas");
}

void check_excluded_vapor(const std::filesystem::path& path) {
    // Deleting K leaves its cations, compounds and solid in the equilibrium.
    for(const std::string input:{"P=.001,T=1000,1500,2500,4500,(1%K),(89%F),(10%Ar),DEL=K;",
                                 "V=100,T=1000,1500,2500,4500,(1%K),(99%Cl),DEL=K;",
                                 "P=.001,T=2500,3000,3500,4500,(45%K),(45%Bi),(10%Ar),DEL=K,Bi;"}) {
        auto job=parse_dos("<Ion>"+input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==4,"incomplete DEL vapor grid");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            std::map<std::string,double> n;
            for(const auto& row:state.amounts)n.emplace(row.name,row.moles);
            const double positive=n.at("K+")+n.at("K2+")+n["Ar+"];
            const double negative=n.at("e-")+n["F-"]+n["Cl-"];
            double potassium=n.at("K+")+2*n.at("K2+")+n.at("K(c)");
            if(job.elements[*element_index("Bi")]) {
                const double bismuth=2*n.at("Bi2")+3*n.at("Bi3")+4*n.at("Bi4")+n.at("Bi(c)");
                check(!n.count("Bi") && std::abs(bismuth/job.elements[*element_index("Bi")]-1)<1e-8,
                      "Bi clusters after DEL=K,Bi");
            } else {
                const std::string h=job.elements[*element_index("F")]?"F":"Cl";
                const double salt=n.at("K"+h)+2*n.at("K2"+h+"2")+n.at("K"+h+"(c)");
                const double halogen=n.at(h)+2*n.at(h+"2")+n.at(h+"-")+salt;
                potassium+=salt;
                check(std::abs(halogen/job.elements[*element_index(h)]-1)<1e-8 &&
                      (n.at("K"+h+"(c)")>0)==(state.temperature_K==1000),"salt phase after DEL=K");
            }
            check(!n.count("K") && n.at("K+")>0 && std::abs(positive/negative-1)<1e-8 &&
                  std::abs(potassium/job.elements[*element_index("K")]-1)<1e-8 &&
                  state.max_kkt_residual<=1e-8,"potassium balance after DEL=K");
        }
    }
}

void check_high_temperature(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        check(job.local_astra_catalog_source=="ASTRA.BAS","missing high-temperature catalog");
        return execute_dos(job,{},nasa_species());
    };
    for(const auto* axis:{"P=.1","V=1"}) {
        for(const bool ion:{false,true}) {
            const auto prefix=std::string(ion?"<Ion>":"<Noion>")+axis+",T=";
            // Ni(c) ends at 4700 K. Gas and cation are tabulated through
            // 6000 K. Beyond that even an Ar diluent cannot supply Ni.
            const auto series=run(prefix+"4700,4701,6000,6001,4500,(90%Ni),(10%Ar);");
            check(series.points.size()==5 && !series.points[3].output && !series.points[3].skipped &&
                  !series.points[3].error.empty(),"NASA fallback lost the nickel inventory");
            for(const auto i:{0,1,2,4}) {
                const auto& point=series.points[i];
                const auto& state=direct_state(point);
                const bool hot=i==1 || i==2;
                std::map<std::string,double> amounts;
                for(const auto& a:state.amounts)amounts[a.name]=a.moles;
                check(warned(point,"Ni(c)")==hot && !warned(point,"NASA") &&
                      (amounts.count("Ni(c)")==0)==hot && amounts.at("Ni")>0 && amounts.at("Ar")>0 &&
                      (ion ? amounts.at("Ni+")>0 && amounts.at("e-")>0 : !amounts.count("Ni+")),
                      "wrong Ni products or warning at the condensate boundary");
            }
            const auto fixed=run(prefix+"4500,5000,4500,(100%Ni),FIX=K*Ni-.01;");
            check(fixed.points.size()==3 && fixed.points[0].output && fixed.points[2].output &&
                  !fixed.points[1].output && !fixed.points[1].skipped &&
                  fixed.points[1].error.find("Ni(c)")!=std::string::npos,
                  "fixed Ni(c) was discarded or blocked a later valid point");
            const auto excluded=run(prefix+"5000,(100%Ni),DEL=K*Ni;");
            check(excluded.excluded_species==std::vector<std::string>{"Ni(c)"} &&
                  !warned(excluded.points.at(0),"Ni(c)") && direct_state(excluded.points[0]).temperature_K==5000,
                  "explicit DEL=K*Ni was treated as a missing phase");
            if(ion) {
                const auto charged=run(prefix+"5000,(100%Ni),FIX=+1*Ni-.01;");
                std::map<std::string,double> amounts;
                for(const auto& a:direct_state(charged.points.at(0)).amounts)amounts[a.name]=a.moles;
                check(warned(charged.points[0],"Ni(c)") && amounts.at("Ni+")==.01 &&
                      std::abs(amounts.at("e-")-.01)<1e-10,"fixed hot Ni+ charge balance was lost");

                // A fixed particle has one source even when NASA takes over
                // for a single point. A full neutral FIX needs no electron.
                for(const auto* feed:{"[Ar]=1","(100%Ar)"})for(bool neutral:{false,true}) {
                    const auto report=run(prefix+"1000,9000,1100,"+feed+",FIX="+
                                          (neutral?"Ar-25.032542304996493;":"+1*Ar-.1,e--.1;"));
                    const auto text=dos_report(report);
                    check(report.points.size()==3 && report.implicit_astra_electron==!neutral &&
                          (dos_json(report).find("\"implicit_electron\"")!=std::string::npos)==!neutral &&
                          (text.find("Электрон e- добавлен автоматически")!=std::string::npos)==!neutral &&
                          (!neutral || text.find("используется электрон ASTRA.4/pc")==std::string::npos),
                          "incorrect electron provenance for fixed argon");
                    for(std::size_t i=0;i<report.points.size();++i) {
                        const auto& pt=report.points[i];
                        const auto& state=direct_state(pt);
                        check(neutral ? pt.candidates.empty() : pt.candidates==std::vector<std::string>{"Ar"},
                              "fixed particles reappeared as free candidates");
                        std::set<std::string> sources;
                        for(const auto& row:pt.ion_species_sources) {
                            const auto expected=i==1?"NASA9_pinned":row.species=="e-"?astra_electron_reference:"ASTRA.BAS";
                            check(sources.insert(row.species).second && row.source==expected &&
                                  row.minimum_K<=state.temperature_K && state.temperature_K<=row.maximum_K,
                                  "duplicate or incorrect FIX source across BAS/NASA switch");
                        }
                        check(sources.size()==(neutral?1u:3u) && sources.size()==state.amounts.size() &&
                              std::all_of(state.amounts.begin(),state.amounts.end(),
                                          [&](const auto& a){return sources.count(a.name)==1;}),
                              "missing thermodynamic source for a fixed species");
                    }
                }

                // The verified BAS exclusion applies only to the row containing Ni.
                // Its NASA fallback still fails, but pure Ar must remain calculable.
                const auto argon=run(prefix+"9000,[Ar]=1,DEL=+1*Ni;");
                const auto nickel=run(prefix+"9000,[Ar]=1,[Ni]=1,DEL=+1*Ni;");
                const auto& expected=direct_state(argon.points.at(0));
                for(const bool reverse:{false,true}) {
                    const auto grid=run(prefix+"9000,5000,[Ar]=1,[Ni]=N0,N0="+
                                        (reverse?"1,0":"0,1")+",DEL=+1*Ni;");
                    check(grid.points.size()==4 && grid.excluded_species==std::vector<std::string>{"Ni+"},
                          "lost Ni+ exclusion in N series");
                    const auto& hot=grid.points[reverse?2:0];
                    const auto& actual=direct_state(hot);
                    check(hot.ion_catalog_kind=="NASA9_pinned" && hot.candidates==argon.points[0].candidates &&
                          actual.properties.enthalpy_J==expected.properties.enthalpy_J &&
                          actual.pressure_Pa==expected.pressure_Pa,"DEL=+1*Ni changed pure Ar on NASA fallback");
                    const auto& failed=grid.points[reverse?0:2];
                    check(!failed.output && !failed.skipped && !failed.error.empty() &&
                          failed.error==nickel.points.at(0).error,"lost genuine NASA nickel error");
                    const auto& bas=grid.points[reverse?1:3];
                    const auto& state=direct_state(bas);
                    check(bas.ion_catalog_kind=="local_astra_bas_unverified" &&
                          std::none_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.name=="Ni+";}) &&
                          std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.name=="Ni" && a.moles>0;}),
                          "DEL=+1*Ni lost on returning to BAS");
                }
            }
        }

        const auto prefix=std::string("<Noion>")+axis+",T=";
        // FIX is in mol/kg. A 3.9948% mass fraction gives exactly 1 mol/kg of Ar.
        for(const auto* mix:{",(100%Ar);",",(20%He),(80%Ar);",",(96.0052%He),(3.9948%Ar),FIX=Ar-1;"}) {
            const auto input=prefix+"9000"+mix;
            const auto nasa=execute_dos(parse_dos(input),{},nasa_species());
            const auto single=run(input);
            const auto series=run(prefix+"6000,9000,5000"+mix);
            check(single.thermodynamic_data.kind=="NASA9_pinned" &&
                  series.points.size()==3 && series.points[0].catalog==DosPoint::Catalog::bas &&
                  series.points[1].catalog==DosPoint::Catalog::nasa &&
                  series.points[2].catalog==DosPoint::Catalog::bas &&
                  series.points[0].output && series.points[2].output,
                  "Noion fallback changed the source for neighboring points");
            const auto& expected=direct_state(nasa.points.at(0));
            for(const auto* point:{&single.points.at(0),&series.points[1]}) {
                const auto& actual=direct_state(*point);
                check(warned(*point,"NASA") && point->astra_intervals.empty() &&
                      point->candidates==nasa.points[0].candidates &&
                      actual.properties.enthalpy_J==expected.properties.enthalpy_J &&
                      actual.pressure_Pa==expected.pressure_Pa,
                      "high-temperature point did not use the full NASA calculation");
            }
        }
    }
}

void check_anion_after_neutral_fix(const std::filesystem::path& path,bool volume) {
    // All remaining argon must be Ar+. Selenium anions and electrons
    // share its charge, even at the cold end of the inverse search.
    const auto run=[&](const std::string& axis) {
        auto job=parse_dos(std::string(volume?"<Ion>V=1,":"<Ion>P=.1,")+axis+",(20%Se),(80%Ar),FIX=Ar-.1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    const auto direct=run("T=1000,1200,1400,1500,1600");
    check(direct.points.size()==5,"Se/Ar temperature grid");
    for(const auto& point:direct.points) {
        const auto& state=direct_state(point);
        check(amount(state,"Ar")==.1 && amount(state,"Se-")>2.5 &&
              std::abs(amount(state,"Ar+")-amount(state,"Se-")-amount(state,"e-"))<1e-8 &&
              std::abs(state.charge_residual_mol)<1e-8 && state.max_kkt_residual<=1e-8,
              "Se/Ar charge and equilibrium after neutral FIX");
        for(double residual:state.element_residuals_mol)check(std::abs(residual)<1e-8,"Se/Ar elemental balance");
    }
    const auto& target=direct_state(direct.points.back());
    const double energy=target.properties.enthalpy_J-(volume?target.pressure_Pa:0.); // V=1 m³/kg
    for(bool entropy:{false,true}) {
        std::ostringstream axis;
        axis<<std::setprecision(17)<<(entropy?"S=":volume?"U=":"I=")
            <<(entropy?target.properties.entropy_J_per_K:energy)/1000.;
        const auto inverse=run(axis.str());
        const auto& p=inverse.points.at(0);
        check(p.error.empty() && !p.skipped,"Se/Ar failed to recover a fixed neutral gas state");
        const auto& state=volume?(entropy?p.vs_result.value().tv_result:p.uv_result.value().tv_result):
            entropy?p.ps_result.value().tp_result:
            std::get<SingleSnapshot>(p.output.value().snapshot.value().result).hp_result.value().tp_result;
        check(std::abs(state.temperature_K-1600)<.001 && amount(state,"Ar")==.1 &&
              std::abs(state.charge_residual_mol)<1e-8,"Se/Ar inverse temperature or charge");
    }
}

void check_molecular_carriers_after_fix(const std::filesystem::path& path) {
    // At 500 K the compensating charge is carried by electrons (N),
    // electrons and molecular anions (O), or almost entirely by F-.
    for(const bool volume:{false,true})for(const std::string element:{"N","O","F"}) {
        const auto axis=volume?"V=1,":"P=.1,";
        const auto parts=element=="F"?"(80%F),(20%Ar)":"(20%"+element+"),(80%Ar)";
        auto job=parse_dos(std::string("<Ion>")+axis+"T=500,800,1200,1600,2000,"+parts+",FIX=Ar-.1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto grid=execute_dos(job,{},nasa_species());
        check(grid.points.size()==5,"molecular carrier temperature grid");
        for(const auto& point:grid.points) {
            const auto& s=direct_state(point);
            check(amount(s,"Ar")==.1 && std::abs(s.charge_residual_mol)<1e-8 &&
                  s.max_kkt_residual<=1e-8,"molecular carrier charge and KKT");
            for(double v:s.element_residuals_mol)check(std::abs(v)<1e-8,"molecular carrier atoms");
        }
        const auto& s=direct_state(grid.points.front());
        if(element=="N")
            check(std::abs(amount(s,"N2")-7.13944)<1e-5 && std::abs(amount(s,"e-")-19.926)<1e-4,
                  "N2 and free electrons at 500 K");
        if(element=="O")
            check(std::abs(amount(s,"O2-")-(volume?6.24923:6.24856))<1e-5 &&
                  std::abs(amount(s,"O2-")+amount(s,"e-")-amount(s,"Ar+"))<1e-8,
                  "molecular anion charge at 500 K");
        if(element=="F")
            check(std::abs(amount(s,"F2")-18.6011)<1e-4 && std::abs(amount(s,"F-")-4.90651)<1e-5 &&
                  amount(s,"e-")>0 && amount(s,"e-")<1e-24,"charge-limited fluoride at 500 K");
    }
}

void check_neutral_fix_sources(const std::filesystem::path& path) {
    for(bool volume:{false,true})for(bool overlay:{false,true}) {
        const auto prefix=std::string(overlay?"<Ion<Incomp>":"<Ion>")+(volume?"V=1,":"P=.1,");
        const auto tail=std::string(",[Ar]=1,FIX=Ar-25.032542304996493;")+
                        (overlay?"\n+1*Ar,300,6000,35,5,0,0,0,0,0,0;\nEND":"");
        const auto open=[&](const std::string& axis) {
            auto job=parse_dos(prefix+axis+tail);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return job;
        };
        const auto direct=execute_dos(open("T=1250"),{},nasa_species());
        auto job=open("S=1");
        job.entropy_kJ_kg_K=direct_state(direct.points.at(0)).properties.entropy_J_per_K/1000;
        DosOptions opts;
        opts.t_min=1200;
        opts.t_max=1300;
        const auto inverse=execute_dos(job,opts,nasa_species());
        const auto& solution=inverse.points.at(0);
        const auto& state=volume?solution.vs_result.value().tv_result:solution.ps_result.value().tp_result;
        check(std::abs(state.temperature_K-1250)<1.e-5,"neutral FIX lost its entropy root");
        for(const auto* report:{&direct,&inverse}) {
            const auto& sources=report->points.at(0).ion_species_sources;
            check(!report->implicit_astra_electron && sources.size()==1 &&
                  sources[0].species=="Ar" && sources[0].source=="ASTRA.BAS",
                  "neutral FIX recorded an unused electron or lost the Ar source");
        }
    }
}

void check_incomp_boundaries(const std::filesystem::path& path) {
    // All active fits at the O joins belong to BAS. The user row spans
    // both sides, so extra adjacent solutions must not displace the node.
    for(bool volume:{false,true})for(bool user_jump:{false,true}) {
        const auto prefix=std::string("<Noion<Incomp>")+(volume?"V=1,":"P=.1,");
        const auto feed=user_jump ?
            ",[He]=1;\nHe,300,1500,35,5,0,0,0,0,0,0;\nHe,1500,6000,35,5,0,0,0,0,0,2000;\nEND" :
            ",FUEL=(H2),OX=(O2),ALPHA=.5;\nH2,300,6000,35,5,0,0,0,0,0,0;\nEND";
        const auto open=[&](const std::string& axis) {
            auto job=parse_dos(prefix+axis+feed);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return job;
        };
        const auto direct=execute_dos(open("T=1500"),{},nasa_species());
        auto job=open("S=1");
        job.entropy_kJ_kg_K=direct_state(direct.points.at(0)).properties.entropy_J_per_K/1000;
        for(bool narrow:{false,true}) {
            DosOptions opts;
            opts.t_min=narrow?std::nextafter(std::nextafter(1500.,0.),0.):1420.;
            opts.t_max=narrow?std::nextafter(1500.,1600.):1580.;
            const auto report=execute_dos(job,opts,nasa_species());
            const auto& point=report.points.at(0);
            check(point.incomp_bas,"Incomp join lost its installed base");
            const auto& roots=point.temperature_candidates;
            if(user_jump) {
                // Both adjacent states match S, but the user's two fits
                // have different enthalpies. Neither may be discarded.
                check(!point.error.empty() && roots.size()==2 &&
                      std::abs(roots[0].properties.enthalpy_J-roots[1].properties.enthalpy_J)>1.e6,
                      "merged a discontinuity between user-supplied fits");
            } else {
                check(point.error.empty() && roots.empty() &&
                      (volume?point.vs_result.value().tv_result:point.ps_result.value().tp_result).temperature_K==1500,
                      "failed to select the exact BAS join in an Incomp search");
            }
        }
    }
}

void check_incomp_mx_inverse(const std::filesystem::path& path) {
    // ASTRA.4/pc, PrM, mol/kg. At 1200 K MX1 is exhausted only at fixed P.
    struct Reference { double temperature,liquid_k,liquid_na,nak; };
    const Reference pressure[]={{900,13.0903,14.5961,.060736},{1000,7.71285,11.7024,.384987},{1200,0,0,.600895}};
    const Reference volume[]={{900,13.5633,14.7302,.046092},{1000,11.1754,13.6419,.188075},{1200,2.08302,3.93999,1.3194}};
    const auto solution=[](const DosJob& job,const DosPoint& pt)->const Result& {
        if(job.vs)return pt.vs_result.value().tv_result;
        if(job.ps)return pt.ps_result.value().tp_result;
        if(job.uv)return pt.uv_result.value().tv_result;
        return std::get<SingleSnapshot>(pt.output.value().snapshot.value().result).hp_result.value().tp_result;
    };
    const auto check_hint=[&](const DosJob& job,double expected) {
        const auto first=execute_dos(job,{},nasa_species());
        // The default 1000–4000 K search is capped by the K liquid data.
        // A successful cold probe must not replace the original search.
        check(first.options.t_min==1000 && first.options.t_max==2200 && !first.options.temperature_bounds_explicit &&
              first.points.size()==(job.astra_overlay_database?3u:1u) &&
              std::any_of(first.warnings.begin(),first.warnings.end(),[](const auto& w) {
                  return w.find("2200 < T ≤ 4000")!=std::string::npos;
              }),"MX temperature hint changed the main search range");
        const auto& miss=first.points.front();
        const auto& hint=miss.temperature_hint;
        check(!miss.skipped && !miss.error.empty() && !miss.output && !miss.vs_result &&
              (job.astra_overlay_database?miss.incomp_bas:bool(first.job.mx_catalog)) &&
              hint && !hint->nasa_fallback && std::abs(hint->temperature_K-expected)<.08 &&
              hint->lower_K<=hint->temperature_K && hint->temperature_K<=hint->upper_K,
              "missing cold MX hint or unexpected primary solution");
        for(std::size_t i=1;i<first.points.size();++i) {
            const auto& pt=first.points[i];
            const auto& ref=job.vs?volume[i]:pressure[i];
            check(pt.has_full_result() && pt.incomp_bas && !pt.temperature_hint &&
                  std::abs(solution(job,pt).temperature_K-ref.temperature)<.08,
                  "MX hint displaced another point in the original series");
        }
        DosOptions retry;
        retry.temperature_bounds_explicit=true;
        retry.t_min=hint->lower_K;
        retry.t_max=hint->upper_K;
        const auto replay=execute_dos(job,retry,nasa_species());
        const auto& pt=replay.points.at(0);
        check(pt.has_full_result() && !pt.temperature_hint &&
              (job.astra_overlay_database?pt.incomp_bas:bool(replay.job.mx_catalog)) &&
              solution(job,pt).ideal_solution_model &&
              std::abs(solution(job,pt).temperature_K-hint->temperature_K)<1e-6,
              "MX temperature hint could not be reproduced with the same database");
    };
    DosOptions opts;
    opts.t_min=850;
    opts.t_max=1250;
    opts.temperature_bounds_explicit=true;
    for(bool ion:{false,true})for(bool fixed_v:{false,true})for(bool entropy:{false,true}) {
        const auto axis=fixed_v ? (entropy?"V=1,S=5.72356,6.10456,7.50173":"V=1,U=943.847,1307.14,2860.71")
            : !entropy ? "P=.1,I=1121.73,1924.79,3846.93"
            : ion ? "P=.1,S=5.81454,6.65165,8.48654" : "P=.1,S=5.81453,6.65165,8.48654";
        auto job=parse_dos(std::string(ion?"<Ion":"<Noion")+"<InSI<PrSI<PrM<PrFull<Incomp>\n"+axis+
            ",[He]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,opts,nasa_species());
        check(report.status=="partial" && report.points.size()==3,"incomplete inverse Incomp MX series");
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& pt=report.points[i];
            if(!pt.has_full_result())throw std::runtime_error(std::string("Incomp MX ")+axis+
                " at point "+std::to_string(i+1)+": "+pt.error);
            check(pt.incomp_bas && std::any_of(pt.astra_overlays.begin(),pt.astra_overlays.end(),[](const auto& fit){
                return fit.species=="He" && fit.active && fit.kind=="replace";
            }),"inverse MX lost the helium replacement or BAS");
            const auto& state=solution(job,pt);
            const auto& ref=fixed_v?volume[i]:pressure[i];
            const auto& props=state.properties;
            const double recovered=entropy ? props.entropy_J_per_K :
                props.enthalpy_J-(fixed_v ? state.pressure_Pa*props.ideal_gas_volume_m3 : 0.);
            check(std::abs(recovered/(1000*job.values.at(i))-1)<1e-6,"inverse Incomp MX missed its input target");
            check(state.ideal_solution_model && state.ionized==ion && std::abs(state.temperature_K-ref.temperature)<.08 &&
                  std::abs(amount(state,"K(c)")-ref.liquid_k)<.001 && std::abs(amount(state,"Na(c)")-ref.liquid_na)<.001 &&
                  std::abs(amount(state,"NaK")-ref.nak)<.0004,"inverse Incomp MX differs from the DOS state");
            for(const auto& item:state.amounts)
                if(item.condensed)check(item.solution_group==1,"lost inverse Incomp MX1 membership");
            if(ion) {
                std::map<std::string,std::string> sources;
                for(const auto& row:pt.ion_species_sources)sources.emplace(row.species,row.source);
                check(amount(state,"e-")>0 && sources.at("He")=="Incomp" && sources.at("NaK")=="ASTRA.BAS" &&
                      sources.at("e-")=="ASTRA.4/pc","wrong inverse Incomp MX species sources");
            }
        }
        if((ion && job.hp) || (!ion && job.vs))check_hint(job,900);
    }
    // ASTRA.4/pc reports 554.079 kJ/kg at 850 K for Ar/K/Na without Incomp.
    auto argon=parse_dos("<Noion>P=.1,I=554.079,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;");
    apply_local_astra_catalog(argon,path.parent_path()/"data"/"unused-index-test.txt");
    check_hint(argon,850);
}

void check_incomp_tables(const std::filesystem::path& path={}) {
    const auto run=[&](const std::string& input,const std::vector<std::string>& names=std::vector<std::string>{}) {
        auto job=parse_dos(input);
        if(!path.empty())apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions options;
        options.candidates=names;
        options.shock_temperature_auto=bool(job.shock_velocity_m_s);
        return execute_dos(job,options,nasa_species());
    };
    const auto amounts=[](const DosResult& report) {
        check(report.points.size()==1,"unexpected Incomp grid size");
        std::map<std::string,double> result;
        for(const auto& a:direct_state(report.points.front()).amounts)
            check(result.emplace(a.name,a.moles).second,"duplicate Incomp product");
        return result;
    };
    const auto user_fit=[](const DosResult& report,const char* name) {
        const auto& data=report.points.at(0).output.value().snapshot.value().thermodynamic_data;
        const auto& row=find_species(data,name);
        check(row.reference==astra_text_reference &&
              std::abs(nasa_properties(row,1000).cp_J_mol_K-5*4.184)<1e-10,
              "catalog displaced a user-supplied gas fit");
    };
    {
        const std::string mix=",[He]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;";
        const std::string helium="\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND";
        const std::string start="<Noion<Incomp>P=.1,T=";
        const auto report=run(start+"900"+mix+helium);
        const auto& p=report.points.at(0);
        const auto& state=direct_state(p);
        check(report.status=="partial" && p.incomp_bas==!path.empty() &&
              std::abs(amount(state,path.empty()?"Na(L)":"Na(c)")-(path.empty()?14.59424:14.59607))<.0001 &&
              std::abs(state.properties.enthalpy_J/1000-(path.empty()?1125.592:1121.706))<.01,
              "Incomp lost the helium replacement or the MX liquid phases");
        const auto inverse=[&](double target,double lo,double hi,const std::string& rows,
                               const std::vector<std::string>& names=std::vector<std::string>{}) {
            std::ostringstream input;
            input.imbue(std::locale::classic());
            input.precision(17);
            input<<"<Noion<Incomp>P=.1,I="<<target<<mix<<rows;
            auto job=parse_dos(input.str());
            if(!path.empty())apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions options;
            options.temperature_bounds_explicit=true;
            options.t_min=lo;
            options.t_max=hi;
            options.candidates=names;
            return execute_dos(job,options,nasa_species());
        };
        const auto hp_state=[](const DosPoint& pt)->const Result& {
            if(!pt.has_full_result())throw std::runtime_error("MX Incomp END inverse: "+pt.error);
            return std::get<SingleSnapshot>(pt.output.value().snapshot.value().result).hp_result.value().tp_result;
        };
        const auto verify_temperature=[&](const DosResult& report,double t) {
            const auto& pt=report.points.at(0);
            const auto& sol=hp_state(pt);
            check(pt.incomp_bas==!path.empty() && sol.ideal_solution_model &&
                  std::abs(sol.temperature_K-t)<.001,"inverse MX lost source or temperature");
        };
        verify_temperature(inverse(state.properties.enthalpy_J/1000,850,950,helium,p.candidates),900);
        const std::string continuous="\nHe,200,900,45,5,0,0,0,0,0,0;\nHe,900,6000,44.8785,5,0,0,1.35,-5,0,-36.45;\nEND";
        verify_temperature(inverse(state.properties.enthalpy_J/1000,850,950,continuous),900);
        auto jump=continuous;
        jump.replace(jump.find("44.8785"),7,"45.8785");
        const auto split=inverse(state.properties.enthalpy_J/1000,850,950,jump);
        const auto& adjacent=split.points.front().temperature_candidates;
        check(adjacent.size()==2 && adjacent[0].temperature_K==900 &&
              adjacent[1].temperature_K==std::nextafter(900.,950.) &&
              std::abs(adjacent[0].properties.entropy_J_per_K-adjacent[1].properties.entropy_J_per_K)>63,
              "an entropy discontinuity was hidden at an Incomp MX join");
        // With no remaining free atoms the fixed phase must be checked
        // at the actual root, even if the bracket spans a melting point.
        const std::string fixed=",[He]=1,[K]=1,[Na]=1,MX1=K*K,FIX=He-15.130728281897332,"
                                "K-15.130728281897332,K*Na-15.130728281897332;";
        const auto specified=run(start+"600"+fixed+helium);
        std::ostringstream input;
        input.imbue(std::locale::classic());
        input.precision(17);
        input<<"<Noion<Incomp>P=.1,I="<<direct_state(specified.points.front()).properties.enthalpy_J/1000<<fixed<<helium;
        auto fixed_job=parse_dos(input.str());
        if(!path.empty())apply_local_astra_catalog(fixed_job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions bounds;
        bounds.temperature_bounds_explicit=true;
        bounds.t_min=path.empty()?300:400;
        bounds.t_max=800;
        const auto reconstructed=execute_dos(fixed_job,bounds,nasa_species());
        const auto& restored=hp_state(reconstructed.points.at(0));
        check(std::abs(restored.temperature_K-600)<.001 &&
              amount(restored,path.empty()?"Na(L)":"Na(c)")==15.130728281897332,
              "full Incomp MX FIX did not recover its prescribed phase");
        const std::string gap="\nHe2,800,900,45,5,0,0,0,0,0,0;\nHe2,1100,1300,45,5,0,0,0,0,0,0;"+helium;
        const auto has_dimer=[](const Result& r) {
            for(const auto& a:r.amounts)if(a.name=="He2") {
                check(a.moles>0,"inactive He2 retained in MX products");
                return true;
            }
            return false;
        };
        const auto manual=inverse(state.properties.enthalpy_J/1000,850,1250,gap,p.candidates);
        verify_temperature(manual,900);
        const auto& listed=manual.points.front();
        check(!warned(listed,"газ He2 исключён") && !has_dimer(hp_state(listed)) &&
              std::find(listed.candidates.begin(),listed.candidates.end(),"He2")==listed.candidates.end(),
              "an unrequested Incomp gas changed the manual MX search");
        if(!path.empty()) {
            // Probe each open interval and both closed He2 endpoints. Use
            // full-precision direct enthalpies for millijoule-scale jumps.
            const auto forward=run(start+"875,900,1000,1100,1200"+mix+gap);
            check(forward.points.size()==5,"incomplete direct Incomp MX gap series");
            const auto names=forward.points.front().candidates;
            for(size_t k:{0u,2u,4u}) {
                const auto& direct=direct_state(forward.points.at(k));
                const auto required=inverse(direct.properties.enthalpy_J/1000,850,1250,gap,names);
                const auto& trial=required.points.at(0);
                check(warned(trial,"нет данных обязательного газа He2"),"missing mandatory MX gas gap warning");
                if(k==2)check(!trial.has_full_result() && !trial.error.empty(),"manual MX gap dropped a required gas");
                else {
                    verify_temperature(required,direct.temperature_K);
                    check(has_dimer(hp_state(trial)),"manual MX search lost required gas outside the gap");
                }
            }
            const auto constrained=[&](const std::string& axis,const std::string& constraint) {
                auto selected=parse_dos("<Ion<Incomp>P=.1,"+axis+mix.substr(0,mix.size()-1)+","+constraint+";"+gap);
                apply_local_astra_catalog(selected,path.parent_path()/"data"/"unused-index-test.txt");
                DosOptions limits;
                limits.temperature_bounds_explicit=true;
                limits.t_min=850;
                limits.t_max=1250;
                return execute_dos(selected,limits,nasa_species());
            };
            for(const auto& constraint:std::vector<std::string>{"FIX=He2-.01","DEL=He","FIX=He-.01"}) {
                const bool pinned=constraint=="FIX=He2-.01";
                const auto forward_case=constrained(pinned?"T=875,1200":"T=1000",constraint);
                for(const auto& pt:forward_case.points) {
                    const auto& direct=direct_state(pt);
                    std::ostringstream axis;
                    axis.imbue(std::locale::classic());
                    axis<<"I="<<std::setprecision(17)<<direct.properties.enthalpy_J/1000;
                    const auto backward=constrained(axis.str(),constraint);
                    verify_temperature(backward,direct.temperature_K);
                    const auto& recovered=hp_state(backward.points.at(0));
                    check(pinned ? amount(recovered,"He2")==.01 && warned(backward.points.at(0),"нет данных обязательного газа He2")
                                 : !has_dimer(recovered) && amount(recovered,"He+")>15 && amount(recovered,"e-")>15,
                          "gap lost the prescribed gas or available charge carriers");
                }
            }
            for(const auto& ref:forward.points) {
                const auto& expected=direct_state(ref);
                const double t=ref.value.value();
                const bool active=t<=900 || t>=1100;
                check(expected.temperature_K==t && ref.incomp_bas && has_dimer(expected)==active,
                      "wrong direct MX product set at the He2 gap");
                const auto back=inverse(expected.properties.enthalpy_J/1000,850,1250,gap);
                const auto& pt=back.points.at(0);
                check(pt.incomp_bas && (active || warned(pt,"газ He2 исключён")),
                      "inverse MX lost BAS or the warning inside the He2 gap");
                // Near 1100 K a second solution without He2 can be only
                // a few microkelvins away. Match the temperature and composition.
                const auto matches=[&](const Result& r) {
                    const bool boundary=t==900 || t==1100;
                    return r.ideal_solution_model && (boundary?r.temperature_K==t:std::abs(r.temperature_K-t)<.001) &&
                           has_dimer(r)==active && (!active || std::abs(amount(r,"He2")/amount(expected,"He2")-1)<1e-5);
                };
                const auto& roots=pt.temperature_candidates;
                check(pt.has_full_result()?matches(hp_state(pt)):std::any_of(roots.begin(),roots.end(),matches),
                      "inverse MX lost the direct state across the He2 gap");
            }
        }
        const std::string sodium="\nK*Na,800,1000,40,5,0,0,0,0,0,0;\nEND";
        for(const int temp:{900,1000,1001}) {
            const auto forward=run(start+std::to_string(temp)+mix+sodium);
            const auto h=direct_state(forward.points.at(0)).properties.enthalpy_J/1000;
            const auto backward=inverse(h,850,1050,sodium);
            verify_temperature(backward,temp);
            const auto& overlays=backward.points.at(0).astra_overlays;
            check(overlays.size()==1 && overlays[0].active==(temp<=1000),"wrong MX fit at solution");
        }
        // The jump at the lower end yields two separate, valid roots.
        const auto boundary=run(start+"800"+mix+sodium);
        const auto h=direct_state(boundary.points.at(0)).properties.enthalpy_J/1000;
        const auto ambiguous=inverse(h,750,850,sodium);
        const auto& alternatives=ambiguous.points.front().temperature_candidates;
        check(!ambiguous.points.front().has_full_result() && alternatives.size()==2 &&
              std::abs(alternatives[0].temperature_K-788)<.1 && alternatives[1].temperature_K==800,
              "inverse MX lost a separate solution at an Incomp boundary");
        const auto replay=run(start+"900"+mix+helium,p.candidates);
        check(amounts(report)==amounts(replay),"replaying the MX products changed their source");
        const auto grid=run("<Noion<Incomp>P=.1,.2,T=800,T=900,[He]=N0,N0=1,2,[K]=1,[Na]=1,"
                            "MX1=K*K,K*Na;"+helium);
        check(grid.points.size()==8,"incomplete Incomp MX grid");
        for(const auto& item:grid.points) {
            check(item.incomp_bas==!path.empty(),"MX grid changed its underlying database");
            (void)direct_state(item);
        }
        const auto liquid=run(start+"700,900,1100,900"+mix+"\nK*Na,800,1000,40,5,0,0,0,0,0,0;\nEND");
        check(liquid.points.size()==4 &&
              std::abs(amount(direct_state(liquid.points[0]),"Na(c)")-(path.empty()?15.122019:15.122008))<1e-6 &&
              std::abs(amount(direct_state(liquid.points[1]),"Na(c)")-15.12926)<.00001 &&
              amount(direct_state(liquid.points[2]),"Na(c)")==0 &&
              amount(direct_state(liquid.points[1]),"Na(c)")==amount(direct_state(liquid.points[3]),"Na(c)"),
              "MX liquid replacement did not respect its interval");
        const auto melt=run(start+"371.01,900"+mix+"\nK*Na,300,1000,40,5,0,0,0,0,0,0;\nEND");
        check(!melt.points.at(0).error.empty() && melt.points[0].error.find("K*Na")!=std::string::npos &&
              melt.points[1].error.empty(),"ambiguous user phase must only block the affected temperature");
        for(const bool supplied:{false,true}) {
            const auto cation=run("<Ion<Incomp>P=.1,T=900"+mix+"\n+1*K,200,6000,35,5,0,0,0,0,0,10000;\n"+
                                  (supplied?"ЭЛ.ГAЗ,200,6000,35,5,0,0,0,0,0,0;\n":"")+"END");
            const auto& pt=cation.points.at(0);
            std::map<std::string,std::string> sources;
            for(const auto& row:pt.ion_species_sources)sources.emplace(row.species,row.source);
            check(amount(direct_state(pt),"e-")>0 && sources.at("K+")=="Incomp" &&
                  sources.at("e-")==(supplied?"Incomp":"ASTRA.4/pc"),
                  "a user cation must use the supplied electron or the ASTRA electron");
        }
        const auto limits=run(start+"900,2300,900"+mix+helium);
        check(limits.points.size()==3 && !limits.points[1].incomp_bas && !limits.points[1].error.empty() &&
              limits.points[2].incomp_bas==!path.empty() &&
              direct_state(limits.points[2]).properties.enthalpy_J==state.properties.enthalpy_J,
              "missing phase data must not change either neighbouring point");
        for(const auto* coord:{"P=.1","V=1"}) {
            const auto ion=run(std::string("<Ion<Incomp>")+coord+",T=900,1000,1200,FIX=+1*K-.1"+mix+helium);
            check(ion.points.size()==3,"incomplete charged MX series");
            for(const auto& item:ion.points) {
                const auto& result=direct_state(item);
                double charge=0;
                for(const auto& a:result.amounts)charge+=a.moles*a.charge;
                check(std::abs(amount(result,"K+")-.1)<1e-12 && std::abs(charge)<1e-10 &&
                      (path.empty() || std::abs(amount(result,"e-")-.1)<1e-6),
                      "MX overlay lost a fixed ion or charge balance");
                std::map<std::string,std::string> sources;
                for(const auto& row:item.ion_species_sources)sources.emplace(row.species,row.source);
                check(sources.at("He")=="Incomp" && sources.at("e-")==
                      (path.empty()?"NASA9_pinned":"ASTRA.4/pc"),"incorrect MX electron source");
            }
        }
        const auto salts=run(start+"1685,1700,1800,[He]=1,[K]=1,[Na]=1,[Cl]=2,MX1=K*K1Cl,K*NaCl;"+helium);
        check(salts.points.size()==3,"missing chloride MX temperatures");
        for(const auto& item:salts.points) {
            check(item.incomp_bas==!path.empty(),"wrong base for Incomp chloride retry");
            (void)direct_state(item);
        }
    }
    if(!path.empty()) {
        // Ni(c) ends at 4700 K. Only the Ni row needs the alternate
        // base, which lacks Ni. Both Zn rows must retain the BAS path.
        const std::string tail=",PA=.17,(99%Ar),(N0%Zn),(N1%Ni),N0=1,0,1,N1=0,1,0;"
                               "\nAr2,200,6000,45,5,0,0,0,0,0,-20000;\nEND";
        DosOptions options;
        options.t_min=1000;
        options.t_max=5000;
        options.temperature_bounds_explicit=true;
        for(const auto* mode:{"","<Frex"}) {
            for(const auto* pair:{"V=2,U=970","P=.2,I=1800","V=2,S=4.8836982778","P=.2,S=5.0359338235"}) {
                auto job=parse_dos(std::string("<Noion")+mode+"<Incomp>"+pair+tail);
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                const auto series=execute_dos(job,options,nasa_species());
                check(series.points.size()==3,"missing inverse nozzle chamber");
                const auto& missing=series.points.at(1);
                check(!missing.incomp_bas && !missing.error.empty() && warned(missing,"NASA"),
                      "missing Ni must fail only on its own fallback row");
                for(auto i:{0,2}) {
                    const auto& pt=series.points.at(i);
                    check(pt.incomp_bas && pt.nozzle_sections.size()==1 && pt.error.empty(),
                          "neighboring Ni row displaced the Zn chamber");
                    const auto& chamber=job.uv ? pt.uv_result.value().tv_result :
                        job.vs ? pt.vs_result.value().tv_result : job.ps ? pt.ps_result.value().tp_result :
                        std::get<SingleSnapshot>(pt.output.value().snapshot.value().result).hp_result.value().tp_result;
                    const bool volume=pair[0]=='V';
                    check(std::abs(chamber.temperature_K-(volume?3551.68:3732.37))<.01 && amount(chamber,"Zn")>0,
                          "wrong inverse nozzle chamber on BAS");
                    const auto& section=pt.nozzle_sections.front();
                    const auto verify_exit=[&](const auto& exit) {
                        check(std::abs(exit.temperature_K-(volume?2607.37:3497.47))<.01 &&
                              std::any_of(exit.amounts.begin(),exit.amounts.end(),[](const auto& a) {
                                  return a.name=="Zn" && a.moles>0;
                              }),"wrong inverse nozzle exit on BAS");
                    };
                    if(job.frozen_nozzle)verify_exit(section.frozen_result.value().exit);
                    else verify_exit(section.state.exit.tp_result);
                }
            }
        }
        // The fit boundary of Ag(c) need not cross the chamber or exit.
        auto silver=parse_dos("<Noion<Incomp>P=.2,S=5.0212805168,PA=.17,(99%Ar),(1%Ag);"
                              "\nAr2,200,6000,45,5,0,0,0,0,0,-20000;\nEND");
        apply_local_astra_catalog(silver,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(silver,options,nasa_species());
        const auto& ag=report.points.at(0);
        check(ag.incomp_bas && ag.nozzle_sections.size()==1 && ag.error.empty() &&
              std::abs(ag.ps_result.value().tp_result.temperature_K-3728.34)<.01 &&
              std::abs(ag.nozzle_sections.front().state.exit.tp_result.temperature_K-3493.68)<.01,
              "an inactive silver fit boundary blocked the P,S chamber");

        // Carbon is C(c) in BAS and C(gr) in NASA. With Noion only the
        // Ar/C chamber needs NASA, with Ion He+ needs it too. Resolve DEL
        // per composition even when the previous row already used NASA.
        options.t_max=9000;
        for(bool ionized:{false,true})for(const auto* pair:{"V=2,U=469.253","P=.2,I=1000"}) {
            auto job=parse_dos(std::string(ionized?"<Ion":"<Noion")+"<Incomp>"+pair+
                ",PA=.1,(N0%He),(N1%Ar),(N2%C),N0=100,0,100,N1=0,99,0,N2=0,1,0,DEL=K*C;"
                "\nHe,200,10000,45,20,0,0,0,0,0,-30000;\nEND");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto series=execute_dos(job,options,nasa_species());
            for(auto i:{0,2}) {
                const auto& he=series.points.at(i);
                check(he.incomp_bas==!ionized && he.nozzle_sections.size()==1 && he.error.empty(),
                      "incorrect He fallback next to excluded graphite");
            }
            const auto& carbon=series.points.at(1);
            check(!carbon.incomp_bas && warned(carbon,"NASA") && carbon.nozzle_sections.size()==1 &&
                  carbon.error.empty(),"incorrect per-chamber fallback with DEL");
            const auto& exit=carbon.nozzle_sections.front().state.exit.tp_result;
            check(std::find(carbon.candidates.begin(),carbon.candidates.end(),"C(gr)")==carbon.candidates.end() &&
                  amount(exit,"C")>0 && std::abs(exit.temperature_K-(job.uv?1209.82:1412.53))<.01,
                  "excluded graphite returned on the NASA path");
        }
    }
    for(const bool reversed:{false,true}) {
        const auto temps=reversed?"9000,2000,9000":"2000,9000,2000";
        const std::string input=std::string("<Noion<Incomp>P=.2,T=")+temps+
            ",PA=.1,[He]=1,[Ar]=1;\nHe,200,10000,45,5,0,0,0,0,0,0;\nEND";
        const auto series=run(input);
        check(series.points.size()==3,"hot nozzle series lost points");
        for(size_t i=0;i<3;++i) {
            const auto& pt=series.points.at(i);
            const bool hot=(i==1)!=reversed;
            check(pt.incomp_bas==(!hot && !path.empty()) && pt.nozzle_sections.size()==1 &&
                  std::abs(pt.nozzle_sections.front().state.exit.tp_result.temperature_K-
                           (hot?6826.408:1517.065))<.01,"nozzle changed the base of another chamber");
            if(hot)check(warned(pt,"4000") && (path.empty() || warned(pt,"NASA")),
                         "missing hot chamber or base warning");
        }
        const auto amounts=reversed?"0,100,N1=100,0":"100,0,N1=0,100";
        const std::string grid=std::string("<Noion<Incomp>P=.2,T=9000,PA=.1,(N0%He),(N1%Ar),N0=")+amounts+
            ";\nHe,200,10000,45,5,0,0,0,0,0,0;\nEND";
        const auto compositions=run(grid,{"He","Ar"});
        check(compositions.points.size()==2,"missing hot composition");
        for(size_t i=0;i<2;++i) {
            const auto& pt=compositions.points[i];
            const bool helium=(i==0)!=reversed;
            check(pt.incomp_bas==(helium && !path.empty()) && pt.nozzle_sections.size()==1 &&
                  std::abs(pt.nozzle_sections.front().state.exit.tp_result.temperature_K-
                           (helium?6832.834:6819.951))<.01,"Incomp base must follow composition");
        }
    }
    {
        const std::string hot="<Noion>P=.2,T=4500,9000,4500,PA=.1,(100%Ar);";
        const auto expanded=run(hot);
        check(expanded.points.size()==3,"missing hot gas chambers");
        for(const auto& pt:expanded.points)
            check(pt.nozzle_sections.size()==1 && warned(pt,"4000") &&
                  std::abs(pt.nozzle_sections.front().state.exit.tp_result.temperature_K-
                           (pt.index==1?6819.951:3410.362))<.01,"default upper bound not raised to chamber");
        DosOptions options;
        options.temperature_bounds_explicit=true;
        const auto manual=execute_dos(parse_dos(hot),options,nasa_species());
        check(manual.points.size()==3 && manual.options.t_max==4000,"changed explicit exit bounds");
        for(const auto& pt:manual.points) {
            check(warned(pt,"границы температуры относятся к выходу") && !warned(pt,"поднята"),
                  "missing separate PA exit bounds");
            if(pt.index==1)
                check(!pt.error.empty() && pt.nozzle_sections.empty(),"accepted an exit above 4000 K");
            else
                check(pt.error.empty() && pt.nozzle_sections.size()==1 &&
                      std::abs(pt.nozzle_sections.front().state.exit.tp_result.temperature_K-3410.362)<.01,
                      "lost an in-range exit from a hotter chamber");
        }
    }
    // The entire replacement interval sits between two of the ordinary
    // pressure probes. A liquid before the throat rules out a gas path.
    for(const std::string section:{"PA=KP","FOTH=1.1"}) {
        const auto prefix="<Noion<Incomp<Frex>P=.2,T=2000,"+section+
                          ",[Na]=1,[Ar]=10;\nK*Na,1765,1775,45,5,0,0,0,0,0,";
        const auto blocked=run(prefix+"-50000;\nEND");
        const auto& p=blocked.points.at(0);
        check(p.nozzle_sections.empty() && p.error.find("Na(c)")!=std::string::npos &&
              p.error.find("1765")!=std::string::npos,
              "gas throat accepted despite an intermediate liquid phase");
        const auto allowed=run(prefix+"50000;\nEND");
        const auto& gas=allowed.points.at(0);
        check(gas.error.empty() && gas.nozzle_sections.size()==(section=="PA=KP"?1:2) &&
              std::abs(gas.nozzle_sections.front().state.exit.tp_result.temperature_K-1500.8)<.1,
              "an inactive intermediate phase blocked the gas throat");
    }
    // In a flow the overlay follows the gas throughout the search. An
    // unrelated join in Ar+ above the chamber must not affect expansion.
    for(const auto* charge:{"Noion","Ion"}) {
        const auto head=std::string("<")+charge+"<Incomp";
        const std::string tail=",[He]=1,[Ar]=1;\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND";
        const auto nozzle=run(head+">P=.2,T=2000,PA=.1"+tail);
        const auto& p=nozzle.points.at(0);
        check(p.incomp_bas==!path.empty() && p.error.empty() && p.nozzle_sections.size()==1 &&
              std::abs(p.nozzle_sections.front().state.exit.tp_result.temperature_K-1517.065)<.005,
              "Incomp END did not merge nozzle gases from the selected base");
        const auto shock=run(head+"<Shock>P=.1,I=600,V=2.5,PS=.3"+tail);
        const auto& s=shock.points.at(0);
        check(s.incomp_bas==!path.empty() && s.shock_result &&
              std::abs(s.shock_result->tp_result.temperature_K-1204.41)<.01,
              "Incomp END did not merge Shock gases from the selected base");
        if(std::string(charge)=="Ion") {
            const auto hp=run(head+">P=.2,I=1800,PA=.1"+tail);
            check(hp.points.at(0).nozzle_sections.size()==1,"missing Incomp HP nozzle");
            for(const auto* point:{&p,&s,&hp.points.at(0)}) {
                std::map<std::string,std::string> sources;
                for(const auto& item:point->ion_species_sources)sources.emplace(item.species,item.source);
                check(sources.size()==5 && sources.at("He")=="Incomp" &&
                      sources.at("Ar")== (path.empty()?"NASA9_pinned":"ASTRA.BAS") &&
                      sources.at("e-")== (path.empty()?"NASA9_pinned":"ASTRA.4/pc"),
                      "gas source must follow the actual chamber or downstream temperature");
            }
        }
    }
    // A NASA fallback cannot carry Cu unless the supplement supplies it.
    // A missing element must not invalidate the next composition.
    for(const std::string mode:{"","<Frex"}) {
        const auto inlet="<Noion"+mode+"<Incomp>P=.2,T=9000,PA=.1,";
        const std::string helium="\nHe,200,6000,45,5,0,0,0,0,0,0;\n";
        const auto missing=run(inlet+"(N0%Cu),(80%Ar),N0=20,0;"+helium+"END");
        check(missing.points.size()==2 && missing.points.at(0).nozzle_sections.empty() &&
              missing.points.at(0).error.find("нет веществ с элементом Cu")!=std::string::npos &&
              missing.points.at(1).nozzle_sections.size()==1,
              "missing NASA nozzle element was reported as a numerical failure or blocked a valid row");
        const auto custom=run(inlet+"(20%Cu),(80%Ar);"+helium+"Cu,200,10000,70,5,0,0,0,0,0,0;\nEND");
        check(custom.points.at(0).nozzle_sections.size()==1,"private Cu not used in NASA nozzle fallback");
    }
    if(path.empty()) {
        const std::string shock="<Noion<Shock<Incomp>P=.1,V=2,I=600,PS=.3,(20%Cu),(80%Ar);\n"
            "He,200,6000,45,5,0,0,0,0,0,0;\n";
        const auto missing=run(shock+"END");
        const auto supplied=run(shock+"Cu,200,10000,70,5,0,0,0,0,0,0;\nEND");
        check(missing.points.at(0).error.find("нет веществ с элементом Cu")!=std::string::npos &&
              supplied.points.at(0).error.empty() && supplied.points.at(0).shock_result,
              "Shock must check missing elements against both the supplement and NASA");
    }
    // Artificial fits put a phase change below the chamber. A cold
    // requested section cannot suppress a verified warmer one, in either
    // order. A failed throat must not be used to calculate area ratios.
    const auto overlay_path=[&](const std::string& control,int offset) {
        return run("<Noion<Incomp>P=.2,T=2000,"+control+",[He]=1,[Ar]=1;\n"
                   "He,300,6000,45,5,0,0,0,0,0,0;\nAr,300,6000,45,5,0,0,0,0,0,0;\n"
                   "K*Ar,300,6000,27,5,0,0,0,0,0,"+std::to_string(offset)+";\nEND");
    };
    for(bool reverse:{false,true}) {
        const auto mixed=overlay_path(reverse?"PA=.15,.05":"PA=.05,.15",-30000);
        const auto& point=mixed.points.at(0);
        const auto warm=reverse?0:1;
        check(mixed.status=="partial" && point.nozzle_sections.size()==1 &&
              point.nozzle_section_indices.at(warm)==0 && !point.nozzle_section_indices.at(1-warm) &&
              point.nozzle_condition_errors.at(1-warm).find("Ar(c)")!=std::string::npos &&
              std::abs(point.nozzle_sections[0].state.exit.tp_result.temperature_K-1783.92)<.02,
              "Incomp PA lost a warm exit or admitted a path with condensate");
    }
    // The full equilibrium contains Ar(c) around 1900 K, but the
    // adjacent log-pressure samples at 1876 and 1917 K are both dry.
    const std::string pocket=",[He]=1,[Ar]=1;\nHe,300,6000,45,5,0,0,0,0,0,0;\n"
        "Ar,300,6000,70,25,0,0,0,0,0,0;\nK*Ar,300,6000,42.58098282226171,5,0,0,0,0,0,9500;\nEND";
    const auto crossing=run("<Noion<Incomp>P=.2,T=2000,PA=.04,.18"+pocket);
    const auto& warm=crossing.points.at(0);
    check(crossing.status=="partial" && warm.nozzle_sections.size()==1 &&
          !warm.nozzle_section_indices.at(0) && warm.nozzle_section_indices.at(1)==0 &&
          warm.nozzle_condition_errors.at(0).find("Ar(c)")!=std::string::npos &&
          std::abs(warm.nozzle_sections.at(0).state.exit.tp_result.temperature_K-1972.278)<.01,
          "gas-only path passed through an unsampled interval of condensation");
    // The lower fit now covers the 1876 K sample. The upper fit needs
    // the table-edge probes as well as the regular log-pressure grid.
    const std::string split=pocket.substr(0,pocket.find("K*Ar,"))+
        "K*Ar,300,1880,42.58,5,0,0,0,0,0,9500;\n"
        "K*Ar,1880,6000,42.58098282226171,5,0,0,0,0,0,9500;\nEND";
    const auto adjacent=run("<Noion<Incomp>P=.2,T=2000,PA=.04,.18"+split);
    const auto& edge=adjacent.points.at(0);
    check(adjacent.status=="partial" && edge.nozzle_sections.size()==1 &&
          !edge.nozzle_section_indices.at(0) && edge.nozzle_section_indices.at(1)==0 &&
          edge.nozzle_condition_errors.at(0).find("Ar(c)")!=std::string::npos,
          "condensation near an Incomp fit boundary was missed");
    // At a sample on the colder path the inactive phase residual is
    // inside the stability tolerance. This is not a confirmed condensate.
    const std::string uncertain=pocket.substr(0,pocket.find("K*Ar,"))+
        "K*Ar,300,6000,42.624180502526286,5,0,0,0,0,0,9582.52698825532;\nEND";
    for(bool reverse:{false,true}) {
        const auto mixed=run(std::string("<Noion<Incomp>P=.2,T=2000,")+
                             (reverse?"PA=.18,.04":"PA=.04,.18")+uncertain);
        const auto& point=mixed.points.at(0);
        const auto cold=reverse?1:0;
        check(mixed.status=="partial" && point.nozzle_sections.size()==1 &&
              !point.nozzle_section_indices.at(cold) && point.nozzle_section_indices.at(1-cold)==0 &&
              point.nozzle_condition_errors.at(cold).find("stability is numerically indeterminate")!=std::string::npos,
              "an indeterminate phase must block just the affected Incomp path");
    }
    const auto blocked=overlay_path("FOTH=1.01,2",-30000);
    check(blocked.points.at(0).nozzle_sections.empty() &&
          blocked.points.at(0).error.find("Ar(c)")!=std::string::npos,
          "Incomp area search admitted a condensing throat");
    for(const auto* control:{"FOTH=1.01,2,1.05","DOTH=1.01,1.5,1.02"}) {
        const auto mixed=overlay_path(control,-25000);
        const auto& point=mixed.points.at(0);
        check(mixed.status=="partial" && point.nozzle_sections.size()==2 &&
              point.nozzle_section_indices.at(0)==0 && !point.nozzle_section_indices.at(1) &&
              point.nozzle_section_indices.at(2)==1 &&
              point.nozzle_condition_errors.at(1).find("Ar(c)")!=std::string::npos,
              "Incomp must verify phases for each area target");
    }
    if(!path.empty()) {
        const std::string tail=",[He]=1,[H]=2,[O]=1;\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND";
        const std::string sodium=",(79%Ar),(20%Na),(1%He);\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND";
        for(const auto& item:std::vector<std::pair<std::string,double>>{
            {"PA=.1",1519.779},{"PA=.03",973.637},{"PA=KP",1506.676},{"FOTH=1.1",1225.158},{"DOTH=1.1",1106.738}}) {
            const auto checked=run("<Noion<Incomp>P=.2,T=2000,"+item.first+sodium);
            const auto& point=checked.points.at(0);
            check(point.incomp_bas && point.nozzle_sections.size()==1 &&
                  std::abs(point.nozzle_sections[0].state.exit.tp_result.temperature_K-item.second)<.03 &&
                  warned(point,"Между пробами равновесие не проверено"),
                  "a cold trial outside the selected Incomp path blocked a gas section");
        }
        const auto report=run("<Noion<Incomp>P=.2,T=2000,PA=.1"+tail);
        const auto& p=report.points.at(0);
        check(p.incomp_bas && p.nozzle_sections.size()==1 &&
              std::abs(p.nozzle_sections[0].state.exit.tp_result.temperature_K-1719.485)<.01 &&
              std::any_of(p.warnings.begin(),p.warnings.end(),[](const auto& w){
                  return w.find("1500")!=std::string::npos && w.find("O3")!=std::string::npos;
              }),"O3 join below the nozzle exit should be reported, not crossed");
        const auto frozen=run("<Noion<Incomp<Frex>P=.2,T=2000,FOTH=2"+tail);
        const auto& fp=frozen.points.at(0);
        check(fp.incomp_bas && fp.nozzle_sections.size()==2 && fp.nozzle_sections[1].frozen_result &&
              warned(fp,"пренебрежимо мало"),"an insignificant ozone join blocked frozen expansion");
        const auto& throat=fp.nozzle_sections[0].state.exit.tp_result;
        const auto& exit=fp.nozzle_sections[1].frozen_result->exit;
        const double ozone=amount(throat,"O3");
        check(std::abs(exit.temperature_K-1159.1004)<.01 && ozone>0 && ozone<2e-15 &&
              std::any_of(exit.amounts.begin(),exit.amounts.end(),[&](const auto& a){
                  return a.name=="O3" && a.moles==ozone;
              }),"minor species must survive a frozen polynomial join");
        const auto colder=run("<Noion<Incomp<Frex>P=.2,T=2000,FOTH=5"+tail);
        const auto& cold=colder.points.at(0);
        check(cold.nozzle_sections.size()==2 && cold.nozzle_sections[1].frozen_result &&
              std::abs(cold.nozzle_sections[1].frozen_result->exit.temperature_K-778.3572)<.01 &&
              warned(cold,"пренебрежимо мало"),
              "equilibrium range validation crossed a verified frozen join");
        const auto shock=run("<Noion<Shock<Incomp>P=.1,I=600,V=2.5,PS=.3"+tail);
        check(shock.points.at(0).incomp_bas && shock.points.at(0).shock_result &&
              std::abs(shock.points.at(0).shock_result->tp_result.temperature_K-3054.235)<.02,
              "an inactive peroxide phase blocked the Incomp shock");
        for(bool ws:{false,true}) {
            const auto condition=std::string(ws?"WS=500":"PS=.3");
            const auto with_del=run("<Noion<Shock<Incomp>P=.1,I=600,V=2.5,"+condition+
                                    ",DEL=N3,K*C,O3"+tail);
            const auto& point=with_del.points.at(0);
            check(point.incomp_bas && point.shock_result &&
                  std::abs(point.shock_result->tp_result.temperature_K-(ws?3340.533:3054.235))<.02 &&
                  with_del.excluded_species==std::vector<std::string>{"N3","C(c)","O3"} &&
                  std::find(point.candidates.begin(),point.candidates.end(),"O3")==point.candidates.end(),
                  "Shock Incomp must filter inactive BAS exclusions but apply DEL=O3");

            const std::string header="<Noion<Shock<Incomp>P=.1,I=600,V=2.5,"+condition+",";
            const auto alias=run(header+"(N0%Xe),(98%Ar),N0=2,0,DEL=Xe2;"
                                "\nXe02,800,9500,50,5,0,0,0,0,0,-20000;\nEND");
            check(alias.excluded_species==std::vector<std::string>{"Xe2"} && alias.points.size()==2,
                  "Xe02 and Xe2 must identify a single Shock exclusion");
            for(const auto& row:alias.points)
                check(row.shock_result && row.incomp_bas &&
                      std::none_of(row.candidates.begin(),row.candidates.end(),[](const auto& name){
                          return name=="Xe2" || name=="Xe02";
                      }),"Shock could not apply DEL across an overlay alias");

            const auto bounded=[&](const std::string& text,double upper) {
                auto job=parse_dos(header+text);
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                DosOptions options;
                options.t_min=1000;
                options.t_max=upper;
                options.temperature_bounds_explicit=true;
                return execute_dos(job,options,nasa_species());
            };
            const auto metals=bounded("(99%Ar),(N0%Zn),(N1%Ni),N0=1,0,1,N1=0,1,0;"
                                      "\nAr2,200,6000,45,5,0,0,0,0,0,-20000;\nEND",5000);
            const auto& ni=metals.points.at(1);
            check(!ni.incomp_bas && warned(ni,"NASA") && !ni.error.empty(),
                  "unavailable Ni must be reported on its own row");
            for(auto i:{0,2}) {
                const auto& zn=metals.points.at(i);
                check(zn.incomp_bas && zn.shock_result && zn.error.empty() &&
                      std::abs(zn.shock_result->tp_result.temperature_K-(ws?2303.898:2191.818))<.01 &&
                      amount(zn.shock_result->tp_result,"Zn")>0,
                      "neighboring Ni row changed the Zn shock calculation");
            }
            // The BAS name for Xe2 remains in the report. NASA lacks that
            // gas, and no segment planner should receive it as an exclusion.
            const auto inert=bounded("(N0%He),(N1%Ar),(N2%Xe),N0=100,0,0,N1=0,98,100,N2=0,2,0,DEL=Xe2;"
                                     "\nHe,200,10000,45,20,0,0,0,0,0,-30000;\nEND",9000);
            const auto& xe=inert.points.at(1);
            check(inert.points.at(0).incomp_bas && inert.points.at(0).shock_result &&
                  !xe.incomp_bas && xe.shock_result && warned(xe,"DEL=Xe2") &&
                  std::abs(xe.shock_result->tp_result.temperature_K-(ws?2381.630:2255.514))<.01 &&
                  (!ws || xe.shock_segment_search) && inert.points.at(2).shock_result &&
                  !warned(inert.points.at(2),"DEL=Xe2"),"invalid exclusion or catalog on Shock NASA fallback");
        }
    }
    for(const bool volume:{false,true}) {
        const auto prefix=std::string("<Noion<Incomp>")+(volume?"V=1":"P=.1")+",T=1000,";
        const auto salt=prefix+"(50%NaCl),(50%Ar);\nNaCl,300,6000,40,5,0,0,0,0,0,1000;\n"
                               "Ar,300,6000,50,5,0,0,0,0,0,0;\n";
        // The same gas rows form the whole catalog with ENDEND, even
        // if a local database contains dimers and a condensed phase.
        const auto closed=run(salt+"ENDEND");
        const auto gases=amounts(closed);
        check(gases.size()==2 && gases.at("NaCl")>8.5 && gases.at("Ar")>12.5,
              "Incomp ENDEND unexpectedly added catalog products");

        // Changing the ALPHA feed must not change catalog precedence.
        // The middle temperature needs NASA, the last one can use BAS again.
        const auto fuel=std::string("<Noion<Incomp>")+(volume?"V=1":"P=.1")+
            ",T=1000,9000,1100,FUEL=(H2),OX=(O2),ALPHA=.5,1,2;\nH2,300,6000,35,5,0,0,0,0,0,0;\nEND";
        const auto sequence=run(fuel);
        check(sequence.points.size()==9,"unexpected Incomp ALPHA grid size");
        user_fit(sequence,"H2");
        for(std::size_t i=0;i<sequence.points.size();++i) {
            const auto& point=sequence.points.at(i);
            check(point.output && point.error.empty() && point.fuel_index==i/3 &&
                  point.incomp_bas==(!path.empty() && i%3!=1) &&
                  point.astra_overlays.at(0).active==(i%3!=1),
                  "wrong ALPHA source or user interval in Incomp grid");
            const auto* expected=i%3==1?"OH":"H2O";
            check(std::find(point.candidates.begin(),point.candidates.end(),expected)!=point.candidates.end(),
                  "Incomp END lost the temperature-dependent ALPHA products");
        }

        const auto carbon_input=prefix+"[C]=1,[O]=1;\nC1O,300,6000,55,5,0,0,0,0,0,0;\nEND";
        const auto carbon=run(carbon_input);
        const auto products=amounts(carbon);
        const auto replay=run(carbon_input,carbon.points.at(0).candidates);
        check(amounts(replay)==products && replay.points.at(0).incomp_bas==!path.empty(),
              "manually repeating the automatic carbon list changed the source or composition");
        user_fit(carbon,"CO");
        const auto text=dos_report(carbon);
        if(path.empty()) {
            check(products.at("C(gr)")>17 && !products.count("C(c)") &&
                  text.find("NASA")!=std::string::npos &&
                  (text.find("отлич")!=std::string::npos || text.find("расхожд")!=std::string::npos),
                  "Incomp without BAS needs NASA graphite and a warning about differences");
            continue;
        }
        check(text.find("ASTRA.BAS")!=std::string::npos && !products.count("C(gr)") &&
              std::abs(products.at("C(c)")-17.85)<.01 && std::abs(products.at("CO2")-17.85)<.01,
              "Incomp did not supplement C1O with BAS carbon and carbon dioxide");

        const auto open=run(salt+"END");
        const auto chloride=amounts(open);
        user_fit(open,"NaCl");
        user_fit(open,"Ar");
        check(dos_report(open).find("ASTRA.BAS")!=std::string::npos &&
              chloride.at("NaCl(c)")>8.5 && chloride.at("Na2Cl2")>0 &&
              chloride.at("NaCl")<1e-12 && chloride.at("Ar")>12.5,
              "Incomp omitted BAS salt products or lost the replacement gas");
        // ASTRA.4/pc at 0.1 MPa, with allowance for different atomic masses.
        if(!volume)check(std::abs(chloride.at("NaCl(c)")-8.55475)<.001 &&
                         std::abs(chloride.at("Na2Cl2")-.0003105)<1e-6,
                         "Incomp salt amounts diverged from the DOS report");
    }
    // ASTRA.4/pc selects Ar from the base even when Noion removes the
    // only row in the user's supplement. No placeholder gas is needed.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto begin="<Noion<InSI<Incomp>"+axis+",T=";
        const std::string rows=",[Ar]=1;\n+1*Ar,300,6000,35,5,0,0,0,0,0,10000;\n";
        const auto input=begin+"1000"+rows+"END";
        const auto report=run(input);
        const auto products=amounts(report);
        check(report.job.source==input && report.points.at(0).incomp_bas==!path.empty() &&
              products.size()==1 && std::abs(products.at("Ar")-25.0325)<.0001 &&
              std::any_of(report.warnings.begin(),report.warnings.end(),
                          [](const auto& w){return w.find("Noion")!=std::string::npos;}),
              "Noion lost base Ar or input after filtering the last Incomp ion");
        check(products==amounts(run(input,{"Ar"})) &&
              products==amounts(run(begin+"1000"+rows+"He,300,6000,35,5,0,0,0,0,0,0;\nEND")),
              "inactive He or manual candidates changed the base");
        const auto grid=run(begin+"1000,1500"+rows+"END");
        check(grid.points.size()==2,"missing Noion Incomp points");
        for(const auto& pt:grid.points)
            check(pt.incomp_bas==!path.empty() && pt.output && pt.candidates==std::vector<std::string>{"Ar"},
                  "Noion grid changed source or selected ions");
    }
    if(path.empty())return;
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto input="<Noion<Incomp>"+axis+
            ",T=1000,9000,(N0%Xe),(N1%Ar),N0=100,0,N1=0,100;\nAr,600,1300,45,5,0,0,0,0,0,1000;\nEND";
        const auto automatic=run(input);
        const auto manual=run(input,{"Ar","Xe","Xe2"});
        check(automatic.points.size()==4 && manual.points.size()==4,"missing Xe/Ar compositions");
        for(const auto i:{0,2,3}) {
            const auto& expected=automatic.points[i];
            const auto& pt=manual.points[i];
            check(pt.output && pt.candidates==expected.candidates && pt.incomp_bas==(i!=3) &&
                  direct_state(pt).properties.enthalpy_J==direct_state(expected).properties.enthalpy_J,
                  "BAS-only Xe2 must not block a pure Ar point on NASA");
        }
        check(warned(manual.points[3],"NASA") && !manual.points[1].output &&
              manual.points[1].error.find("Xe2")!=std::string::npos,
              "fallback lost the warning or silently dropped requested Xe2 for Xe");
    }
    // K2 requires NASA. Xe2 is known only in BAS but has already been
    // excluded. A manual list must behave like the same list without Xe2.
    for(const std::string coords:{"P=.1,T=1500,2000","P=.1,I=400","V=.1,U=150","V=.1,S=2.8"}) {
        const auto text="<Noion<Incomp>"+coords+
            ",(50%Xe),(50%Ar),DEL=Xe9,Xe2,K2;\nHe,200,6000,40,5,0,0,0,0,0,0;\nEND";
        const auto manual=run(text,{"Ar","Xe","Xe2"});
        const auto control=run(text,{"Ar","Xe"});
        check(manual.excluded_species==std::vector<std::string>{"Xe2","K2"} &&
              manual.points.size()==control.points.size() && !manual.points.empty(),"mixed DEL lost BAS identities");
        for(std::size_t i=0;i<manual.points.size();++i) {
            const auto& pt=manual.points[i];
            check(!pt.incomp_bas && pt.error.empty() && pt.candidates==control.points[i].candidates &&
                  pt.candidates==std::vector<std::string>{"Ar","Xe"} && (pt.output || pt.uv_result || pt.vs_result),
                  "excluded BAS-only gas blocked a manual Incomp calculation on NASA");
        }
    }
    {
        const auto report=run("<Noion<Incomp>P=.1,I=1500,2400,(N0%Xe),(50%Ar),N0=50,0,DEL=Xe9,Xe2;\n"
                              "He,200,6000,40,5,0,0,0,0,0,0;\nEND");
        check(report.points.size()==4,"lost Incomp hint grid");
        for(std::size_t i:{0,1,3}) {
            const auto& pt=report.points[i];
            const auto& hint=pt.temperature_hint;
            check(!pt.error.empty() && pt.incomp_bas && hint && hint->nasa_fallback==(i==1) &&
                  warned(pt,"NASA")==bool(i==1) && warned(pt,"DEL=Xe2")==bool(i==1) && !warned(pt,"DEL=Xe9"),
                  "Incomp temperature hint lost the change of base or the skipped DEL");
        }
        check(std::abs(report.points[1].temperature_hint->temperature_K-7370.4252)<.01 &&
              !report.points[2].temperature_hint && report.points[2].output,"unexpected Incomp hint temperature");
    }
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto prefix="<"+mode+"<Incomp>"+axis+",T=";
        const std::string xenon=",[Xe]=1,[Ar]=1,FIX=Xe2-.1;\nXe02,800,9500,50,5,0,0,0,0,0,-20000;\nEND";
        const auto series=run(prefix+"1000,9000,1100"+xenon);
        for(std::size_t i=0;i<3;++i) {
            const auto& pt=series.points.at(i);
            const auto& state=direct_state(pt);
            const auto& fixed=pt.fixed_species.empty()?series.fixed_species:pt.fixed_species;
            const std::string name=i==1?"Xe02":"Xe2";
            check(pt.incomp_bas==(i!=1) && fixed.size()==1 && fixed.front().first==name && fixed.front().second==.1 &&
                  std::find(pt.candidates.begin(),pt.candidates.end(),name)==pt.candidates.end(),
                  "Incomp lost the fixed dimer identity across bases");
            const auto solo=run(prefix+std::to_string(int(state.temperature_K))+xenon);
            check(amounts(solo).at(name)==.1 && std::count_if(state.amounts.begin(),state.amounts.end(),
                [&](const auto& a){return a.name==name && a.moles==.1;})==1 &&
                direct_state(solo.points.front()).properties.enthalpy_J==state.properties.enthalpy_J,
                "Incomp grid changed the fixed dimer or its properties");
        }
        // Only the middle point switches to NASA. A padded index in the
        // replacement row must not break FIX or reintroduce a deleted species.
        const auto check_alias=[&](const std::string& tail,const std::string& bas_name,
                                   const std::string& nasa_name,double fixed_amount) {
            const auto grid=run(prefix+"1000,9000,1100"+tail);
            check(grid.points.size()==3,"missing Incomp alias points");
            for(std::size_t i=0;i<3;++i) {
                const auto& pt=grid.points[i];
                const auto& state=direct_state(pt);
                const auto& name=i==1?nasa_name:bas_name;
                const auto solo=run(prefix+std::to_string(int(state.temperature_K))+tail);
                check(pt.incomp_bas==(i!=1) && state.properties.enthalpy_J==
                      direct_state(solo.points.at(0)).properties.enthalpy_J,
                      "Incomp alias changed the base or single-point result");
                for(const auto& candidate:pt.candidates)
                    check(candidate!=bas_name && candidate!=nasa_name,"free Incomp alias after DEL or FIX");
                unsigned matches=0;
                for(const auto& a:state.amounts)if(a.name==bas_name || a.name==nasa_name) {
                    check(a.name==name && a.moles==fixed_amount,"wrong fixed Incomp alias or amount");
                    ++matches;
                }
                check(matches==(fixed_amount>0?1u:0u),"Incomp lost FIX or ignored DEL after a base switch");
            }
        };
        // BAS uses a single (c) entry. NASA can have a different label or
        // several consecutive phases. DEL excludes all of them, but no gas.
        for(const std::string atom:{"C","Na","Mg"}) {
            const auto body=",["+atom+"]=1,[Ar]=1,DEL=K*"+atom+";\nAr,300,1750,40,5,0,0,0,0,0,0;\nEND";
            const auto grid=run(prefix+"1000,9000,1100"+body);
            check(grid.points.size()==3 && grid.excluded_species==std::vector<std::string>{atom+"(c)"},
                  "lost BAS condensate exclusion");
            for(std::size_t i=0;i<3;++i) {
                const auto& pt=grid.points[i];
                const auto& state=direct_state(pt);
                const auto solo=run(prefix+std::to_string(int(state.temperature_K))+body);
                check(pt.incomp_bas==(i!=1) && (i!=1 || warned(pt,"NASA")) &&
                      state.properties.enthalpy_J==direct_state(solo.points.at(0)).properties.enthalpy_J &&
                      pt.candidates==solo.points.front().candidates &&
                      std::any_of(state.amounts.begin(),state.amounts.end(),[&](const auto& a){
                          return a.name==atom && !a.condensed && a.moles>0;
                      }) && std::none_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){
                          return a.condensed;
                      }),"DEL did not follow the condensed phase across Incomp bases");
            }
        }
        const std::string feed=",[Na]=1,[Cl]=1,[Ar]=1";
        const std::string fit=",800,9500,50,5,0,0,0,0,0,-20000;\nEND";
        const auto padded=";\nK*Na01Cl"+fit;
        check_alias(feed+",FIX=K*NaCl-.1"+padded,"NaCl(c)","Na01Cl(c)",.1);
        check_alias(feed+",DEL=K*NaCl"+padded,"NaCl(c)","Na01Cl(c)",0);
        if(mode=="Ion") {
            // A BAS-only ion outside the feed must resolve in standalone
            // Incomp too, even if the temperature requires NASA gases.
            const std::string argon=";\nAr,800,9500,50,5,0,0,0,0,0,10000;\nEND";
            const auto plain=run(prefix+"9000,5000,[Ar]=1"+argon);
            const auto solo=run(prefix+"9000,5000,[Ar]=1,DEL=+1*Ni01"+argon);
            const auto mix=run(prefix+"9000,5000,[Ar]=1,[Ni]=N0,N0=0,1,DEL=+1*Ni01"+argon);
            check(solo.excluded_species==std::vector<std::string>{"Ni+"} &&
                  mix.excluded_species==solo.excluded_species,"Incomp lost the verified inactive ion");
            for(std::size_t i=0;i<2;++i) {
                const auto& expected=plain.points.at(i);
                for(const auto* pt:{&solo.points.at(i),&mix.points.at(i)}) {
                    check(pt->incomp_bas==(i==1) && pt->candidates==expected.candidates &&
                          direct_state(*pt).properties.enthalpy_J==direct_state(expected).properties.enthalpy_J,
                          "inactive Incomp ion changed the Ar result");
                }
            }
            check(!mix.points.at(2).output && mix.points[2].error.find("+1*Ni01")!=std::string::npos &&
                  mix.points.at(3).output && mix.points[3].incomp_bas,"active Incomp ion lost its constraint");

            // All Cu is bound. NASA needs data for the remaining argon only.
            const std::string copper=",(6.3546%Cu),(93.6454%Ar)";
            const std::string ion="+1*Cu01,800,9500,50,5,0,0,0,0,0,10000;\nEND";
            check_alias(copper+",FIX=+1*Cu-1;\n"+ion,"Cu+","Cu01+",1);
            check_alias(copper+",FIX=Cu-1,DEL=+1*Cu;\nCu,800,9500,50,5,0,0,0,0,0,-20000;\n"+ion,
                        "Cu+","Cu01+",0);
        } else {
            // Replay the hot automatic list under both names. The unpadded
            // control uses exactly the same requested gas set at every point.
            const auto start=prefix+"1000,9000,1100"+feed;
            const auto names=run(start+padded).points.at(1).candidates;
            check(std::find(names.begin(),names.end(),"Na01Cl(c)")!=names.end(),"missing hot Incomp alias");
            const std::vector<std::string> exact{"Ar","Cl","Na","NaCl(c)"};
            const auto control=run(start+";\nK*NaCl"+fit,exact);
            for(const auto& requested:{names,exact}) {
                const auto replay=run(start+padded,requested);
                for(std::size_t i=0;i<3;++i)
                    check(replay.points.at(i).incomp_bas==(i!=1) && direct_state(replay.points[i]).properties.enthalpy_J==
                          direct_state(control.points.at(i)).properties.enthalpy_J,"manual Incomp alias changed the base or fit");
            }
        }
        // A BAS replacement remains a replacement even if NASA lacks
        // the corresponding phase. A very negative fit exposes reuse.
        const auto salt=prefix+"1000,9000,1100,[Na]=1,[Cl]=1,[Ar]=1";
        const std::string table=";\nK*NaCl,800,1500,50,5,0,0,0,0,0,-2000000;\nEND";
        const auto free=run(salt+table);
        const auto& hot=free.points.at(1);
        check(hot.output && !hot.incomp_bas && warned(hot,"пропущен") &&
              hot.astra_overlays.at(0).kind=="omitted" && !hot.astra_overlays.at(0).active &&
              std::find(hot.candidates.begin(),hot.candidates.end(),"NaCl(c)")==hot.candidates.end() &&
              free.points.at(0).incomp_bas && free.points.at(2).incomp_bas && free.points.at(2).output,
              "Incomp extrapolated an unavailable BAS condensate on NASA");
        // NASA has no NaCl condensate in this catalog. Keep the table's
        // actual interval even in the inverse catalog and with a padded name.
        const auto inverse="<"+mode+"<Incomp>"+axis+",S=1,[Na]=1,[Cl]=1,[Ar]=1";
        for(const auto& constraint:{std::string{},std::string{",FIX=K*NaCl-.1"}}) {
            auto job=parse_dos(inverse+constraint+";\nK*Na01Cl,800,1500,50,5,0,0,0,0,0,-2000000;\nEND");
            job.entropy_kJ_kg_K=direct_state(hot).properties.entropy_J_per_K/1000;
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions opts;
            opts.t_min=8990;
            opts.t_max=9010;
            const auto back=execute_dos(job,opts,nasa_species());
            const auto& recovered=back.points.at(0);
            if(!constraint.empty()) {
                check(!recovered.error.empty() && !recovered.ps_result && !recovered.vs_result,
                      "inverse Incomp extrapolated a fixed BAS replacement on NASA");
                continue;
            }
            check(recovered.error.empty() && !recovered.incomp_bas && warned(recovered,"пропущен") &&
                  recovered.astra_overlays.at(0).kind=="omitted" && recovered.candidates==hot.candidates &&
                  (axis=="P=.1"?recovered.ps_result.value().tp_result:recovered.vs_result.value().tv_result).temperature_K==9000,
                  "inverse Incomp extrapolated a free BAS replacement on NASA");
        }
        const auto bound=run(salt+",FIX=K*NaCl-.1"+table);
        check(!bound.points.at(1).output && bound.points.at(1).error.find("NaCl(c)")!=std::string::npos &&
              bound.points.at(0).output && bound.points.at(2).output,
              "Incomp dropped FIX or lost valid neighbours of the missing condensate");
    }
    for(const std::string element:{"Dy","Ho","Tm","Lu"})for(const std::string mode:{"Noion","Ion"}) {
        const auto header="<"+mode+"<Incomp>V=1,T=500,1000,2000,";
        const auto table=";\nK*"+element+",800,1500,50,5,0,0,0,0,0,-20000;\nEND";
        const auto solo=run(header+"(100%"+element+")"+table);
        const auto grid=run(header+"(N0%"+element+"),(N1%Ar),N0=100,0,N1=0,100"+table);
        const bool pure=mode=="Noion" || element=="Lu";
        for(std::size_t i=0;i<3;++i) {
            check(grid.points.at(3+i).output.has_value(),"gas row in a V,T Incomp grid was lost");
            for(const auto* report:{&solo,&grid}) {
                const auto& p=report->points.at(i);
                check(p.incomp_bas && p.error.empty() && p.condensate_tv.has_value()==pure &&
                      p.output.has_value()!=pure,"V,T Incomp base lost the only condensate or ignored a gas");
                if(!pure)continue;
                const auto& value=*p.condensate_tv;
                check(value.name==element+"(c)" && value.moles==1000. / atomic_mass_g_mol(*element_index(element)).value() &&
                      p.astra_overlays.at(0).active==(i==1),"incorrect pure V,T overlay identity");
                if(i==1)check(std::abs(value.properties.frozen_heat_capacity_J_per_K/value.moles-5*4.184)<1e-10,
                              "pure V,T lost the user fit");
                else check(value.properties.enthalpy_J==value.moles*
                           nasa_properties(find_species(report->job.incomp_base->rows,value.name),value.temperature_K).h_J_mol,
                           "inactive V,T overlay displaced the base fit");
                if(mode=="Ion")check(p.ion_species_sources.size()==1 &&
                    p.ion_species_sources[0].source==(i==1?"Incomp":"ASTRA.BAS"),"wrong sole-phase source");
            }
        }
    }
    const auto lu_gas=run("<Noion<Incomp>V=1,T=1000,[Lu]=1;\nLu,800,1500,50,5,0,0,0,0,0,-20000;\nEND");
    check(lu_gas.points.at(0).output && !lu_gas.points[0].condensate_tv,
          "an Incomp gas must prevent a pure phase report");
    for(bool silver:{false,true}) {
        const std::string input=silver ?
            "<Ion<Incomp>P=.1,T=3000,[Ag]=1;\n+1*Ag,300,6000,50,5,0,0,0,0,0,10000;\nEND" :
            "<Ion<Incomp>P=.1,T=3000,[Cu]=1,[Ar]=1;\nAr,300,6000,50,5,0,0,0,0,0,10000;\nEND";
        const auto report=run(input);
        const auto products=amounts(report);
        const auto& point=report.points.at(0);
        check(point.incomp_bas && products.at(silver?"Ag+":"Cu+")>0 && products.at("e-")>0 &&
              report.implicit_astra_electron,"missing base or overlay cation");
        check(std::any_of(point.ion_species_sources.begin(),point.ion_species_sources.end(),
              [](const auto& row){return row.species=="e-" && row.source=="ASTRA.4/pc";}),
              "electron source lost for BAS or overlay cation");
        const auto manual=run(input,point.candidates);
        check(manual.points.at(0).incomp_bas && amounts(manual)==products,
              "manual selection lost BAS metal ions");
    }
    // Both cases exhaust the original Newton iteration limit. Check the
    // prescribed amount, the mobile charge and the dominant DOS products.
    const auto carbon_ion=amounts(run("<Ion<InSI<Incomp>V=1,T=2000,[C]=1,[O]=1,FIX=K*C-.1;\n"
                                      "C1O,800,1500,50,5,0,0,0,0,0,-20000;\nEND"));
    check(carbon_ion.at("C(c)")==.1 && std::abs(carbon_ion.at("CO")-35.501)<.001 &&
          std::abs(carbon_ion.at("CO2")-.1)<1e-6 && carbon_ion.at("e-")>0 &&
          std::abs(carbon_ion.at("e-")-5e-16)<1e-17,"ionized carbon with fixed graphite");
    const auto argon_ion=amounts(run("<Ion<InSI<Incomp>P=.1,T=4700,[Ni]=1,[Ar]=1,FIX=Ar-.1;\n"
                                     "Ar,800,1500,50,5,0,0,0,0,0,-20000;\nEND"));
    check(argon_ion.at("Ar")==.1 && std::abs(argon_ion.at("Ni")-10.137)<.001 &&
          std::abs(argon_ion.at("Ar+")-10.0371)<.001 && std::abs(argon_ion.at("Ni+")-.0000682)<1e-6 &&
          std::abs(argon_ion.at("Ar+")+argon_ion.at("Ni+")-argon_ion.at("e-"))<1e-8,
          "ionized nickel vapor with fixed argon");
    for(const std::string axis:{"P=.01","P=.1","V=1"})for(const std::string temperature:{"2500","3000","4700","5000"}) {
        const auto restricted=amounts(run("<Ion<InSI<Incomp>"+axis+",T="+temperature+
            ",[Ni]=1,[Ar]=1,FIX=Ni-.1,DEL=K*Ni;\nAr,800,1500,50,5,0,0,0,0,0,-20000;\nEND"));
        check(!restricted.count("Ni(c)") && restricted.at("Ni")==.1 &&
              std::abs(restricted.at("Ni+")-10.0371)<.001 &&
              std::abs(restricted.at("Ni+")+.1-restricted.at("Ar")-restricted.at("Ar+"))<1e-8 &&
              std::abs(restricted.at("Ni+")+restricted.at("Ar+")-restricted.at("e-"))<1e-8,
              "FIX neutral metal and DEL solid must retain the free ion and balance electrons");
    }
    for(bool supplement:{false,true})for(const std::string axis:{"P=.1","V=1"}) {
        const auto neutral=run(std::string("<Noion<InSI")+(supplement?"<Incomp>":">")+axis+
            ",T=4700,5000,6000,6001,4700,[Ni]=1,[Ar]=1,FIX=Ni-.1;"+
            (supplement?"\nAr,800,1500,50,5,0,0,0,0,0,-20000;\nEND":""));
        check(neutral.points.size()==5 && !neutral.points[3].error.empty() &&
              !warned(neutral.points[3],"экстраполяц"),"Noion Ni extrapolation beyond gas data");
        for(const auto i:{0,1,2,4}) {
            const auto& pt=neutral.points[i];
            const auto& state=direct_state(pt);
            std::map<std::string,double> neutral_moles;
            for(const auto& item:state.amounts)neutral_moles[item.name]=item.moles;
            check(!state.ionized && neutral_moles.at("Ni")==.1 &&
                  std::abs(neutral_moles.at("Ni(c)")+.1-neutral_moles.at("Ar"))<1e-8 &&
                  warned(pt,"экстраполяц")==(i==1 || i==2) && !warned(pt,"не учтён"),
                  "Noion FIX nickel condensate or warning lost");
        }
        const auto prefix=std::string("<Ion<InSI")+(supplement?"<Incomp>":">")+axis+",T=";
        const auto suffix=std::string(",[Ni]=1,[Ar]=1,FIX=Ni-.1;")+
            (supplement?"\nAr,800,1500,50,5,0,0,0,0,0,-20000;\nEND":"");
        const auto hot=run(prefix+"5000"+suffix);
        const auto single=amounts(hot);
        check(warned(hot.points.at(0),"экстраполяц") && warned(hot.points.at(0),"4700") &&
              !warned(hot.points.at(0),"не учтён") && single.at("Ni")==.1 &&
              std::abs(single.at("Ni(c)")-(axis=="P=.1"?9.61821:9.94608))<.003 &&
              std::abs(single.at("Ni+")+single.at("Ar+")-single.at("e-"))<1e-8,
              "FIX Ni vapor should retain extrapolated BAS condensate");
        const auto series=run(prefix+"4700,5000,6000,6001,4700"+suffix);
        if(supplement) {
            const auto& names=hot.points.at(0).candidates;
            const auto manual=run(prefix+"5000"+suffix,names);
            const auto grid=run(prefix+"4700,5000"+suffix,names);
            check(manual.points.at(0).incomp_bas && grid.points.at(1).incomp_bas &&
                  warned(manual.points[0],"экстраполяц") && warned(grid.points[1],"экстраполяц") &&
                  amounts(manual)==single,"manual Ni(c) replay lost the original BAS fit");
            for(const auto& a:direct_state(grid.points[1]).amounts)
                check(std::abs(a.moles-single.at(a.name))<1e-9,"manual FIX Ni grid differs");
            const auto gas=run(prefix+"5000"+suffix,{"Ar","Ar+","Ni+","e-"});
            check(!warned(gas.points.at(0),"экстраполяц") && !amounts(gas).count("Ni(c)"),
                  "manual vapor-only calculation reported unused Ni(c)");
        }
        check(series.points.size()==5 && !series.points[3].error.empty() &&
              !warned(series.points[3],"экстраполяц"),"Ni extrapolation beyond gas data");
        for(const auto i:{0,1,2,4}) {
            const auto& pt=series.points.at(i);
            const auto& state=direct_state(pt);
            const bool extended=i==1 || i==2;
            check(warned(pt,"экстраполяц")==extended && state.max_kkt_residual<=1e-8 &&
                  std::abs(state.charge_residual_mol)<1e-8,"wrong FIX Ni extrapolation or balance");
            const auto source=std::find_if(pt.ion_species_sources.begin(),pt.ion_species_sources.end(),
                [](const auto& row){return row.species=="Ni(c)";});
            check(source!=pt.ion_species_sources.end() && source->source=="ASTRA.BAS" &&
                  source->maximum_K==4700 && source->extrapolated_to_K.has_value()==extended &&
                  (!extended || *source->extrapolated_to_K==state.temperature_K),
                  "original Ni(c) interval or extrapolation target lost");
            if(i==1)for(const auto& a:state.amounts)
                check(std::abs(a.moles-single.at(a.name))<1e-9,"FIX Ni point and grid differ");
        }
    }
    const auto replacement=run("<Ion<InSI<Incomp>P=.1,T=5000,5200,[Ni]=1,[Ar]=1,FIX=Ni-.1;\n"
                               "K*Ni,4900,5100,50,5,0,0,0,0,0,-20000;\nEND");
    check(replacement.points.size()==2 && replacement.points[0].output && replacement.points[1].output &&
          replacement.points[0].astra_overlays.at(0).active && !warned(replacement.points[0],"экстраполяц") &&
          !replacement.points[1].astra_overlays.at(0).active && warned(replacement.points[1],"экстраполяц") &&
          replacement.points[1].astra_overlays[0].kind=="replace" &&
          dos_report(replacement).find("вещество недоступно")==std::string::npos,
          "FIX Ni must prefer the active Incomp condensate");
    for(const std::string mode:{"Ion","Noion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto begin="<"+mode+"<InSI<Incomp>"+axis+",T=5200,";
        const auto end="FIX=Ni-1;\nAr,800,1500,50,5,0,0,0,0,0,-20000;\nEND";
        const auto excessive=run(begin+"(1%Ni),(99%Ar),"+end);
        check(excessive.points.at(0).incomp_bas && !warned(excessive.points[0],"экстраполяц") &&
              excessive.points[0].error.find("FIX exceeds")!=std::string::npos,"invalid FIX changed base");
        check(!excessive.points[0].inventory_valid && excessive.job.incomp_base &&
              dos_json(excessive).find("\"incomp_base\":")==std::string::npos &&
              dos_report(excessive).find("Основа Incomp —")==std::string::npos,
              "an invalid FIX must retain the job base without reporting point data");
        const auto bound=run(begin+"(5.86934%Ni),(94.13066%Ar),"+end);
        const auto grid=run(begin+"(N0%Ni),(94.13066%Ar),N0=5.86934,10,"+end);
        for(const auto* report:{&bound,&grid}) {
            const auto& pt=report->points.at(0);
            check(pt.incomp_bas && pt.output && !warned(pt,"экстраполяц") &&
                  std::find(pt.candidates.begin(),pt.candidates.end(),"Ni(c)")==pt.candidates.end(),
                  "extrapolated Ni(c) after exhausting Ni");
        }
        check(grid.points.size()==2 && grid.points[1].output && warned(grid.points[1],"экстраполяц"),
              "FIX Ni must use the free nickel in each composition");
    }
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto boundary=run("<Noion<Incomp>"+axis+
            ",T=371,371.01,372,(98%Ar),(2%Na),FIX=K*Na-.01,DEL=Na2;\nAr,300,6000,40,5,0,0,0,0,0,0;\nEND");
        const auto& middle=boundary.points.at(1);
        check(boundary.points.size()==3 && !middle.incomp_bas && !middle.output &&
              middle.error.find("ambiguous at the phase boundary")!=std::string::npos,
              "Incomp chose one of two NASA phases for a fixed condensate");
        for(size_t i:{0u,2u}) {
            const auto& point=boundary.points.at(i);
            check(point.incomp_bas && amount(direct_state(point),"Na(c)")==.01 &&
                  std::find(point.candidates.begin(),point.candidates.end(),"Na2")==point.candidates.end(),
                  "ambiguous NASA boundary changed neighboring BAS points");
        }
    }
    // A Li(c) gap switches one point to NASA while Na(L) is active.
    // The total inventory is the same, but the BAS name is Na(c).
    for(const std::string axis:{"P=.1","V=1"})for(const bool fixed:{false,true}) {
        const auto prefix="<Noion<Incomp>"+axis+",T=";
        const std::string constraint=fixed ? "FIX=K*Na-.01" : "DEL=K*Na";
        const std::string tail=","+constraint+";\nLi,300,6000,40,5,0,0,0,0,0,0;\nEND";
        const auto solo=run(prefix+"453.69,(98%Ar),(1%Na),(1%Li)"+tail);
        const auto series=run(prefix+"453.68,453.69,453.70,(98%Ar),(1%Na),(N0%Li),N0=0,1,0"+tail);
        check(series.points.size()==9,"Incomp lost a composition or temperature");
        for(size_t i=0;i<series.points.size();++i) {
            const auto& pt=series.points[i];
            const auto& state=direct_state(pt);
            check(pt.incomp_bas==(i!=4),"Incomp changed base for an unrelated point");
            if(i==4) {
                check(warned(pt,"NASA") && pt.candidates==solo.points.front().candidates &&
                      state.properties.enthalpy_J==direct_state(solo.points.front()).properties.enthalpy_J,
                      "Incomp ignored a condensed constraint in NASA");
                if(fixed)check(pt.fixed_species.size()==1 && pt.fixed_species[0].first=="Na(L)",
                               "missing active NASA phase in FIX report");
            }
            unsigned count=0;
            for(const auto& item:state.amounts)if(item.name=="Na(c)" || item.name=="Na(L)" || item.name=="Na(cr)") {
                check(fixed && item.moles==.01 && item.name==(i==4?"Na(L)":"Na(c)"),
                      "unexpected sodium phase in Incomp result");
                ++count;
            }
            check(count==(fixed?1u:0u),"Incomp lost the fixed sodium phase");
        }
    }
    // Li(c) has a gap at 453.69 K. It cannot form after all Li was
    // fixed as a gas, but a positive balance or FIX of Li(c) needs the fit.
    for(const std::string mode:{"Ion","Noion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto prefix="<"+mode+"<Incomp>"+axis+",T=";
        const std::string feed=",(.6941%Li),(99.3059%Ar),FIX=Li-1;\n";
        const std::string fit=",800,1500,50,5,0,0,0,0,0,-20000;\nEND";
        for(const std::string row:{"Ar","Li","K*Li"}) {
            const auto one=run(prefix+"453.69"+feed+row+fit);
            const auto series=run(prefix+"453.68,453.69,453.70"+feed+row+fit);
            check(one.points.at(0).incomp_bas && series.points.size()==3 && amounts(one).at("Li")==1,
                  "exhausted Li forced Incomp to NASA");
            for(const auto& pt:series.points)
                check(pt.incomp_bas && pt.output && pt.candidates==one.points[0].candidates &&
                      std::find(pt.candidates.begin(),pt.candidates.end(),"Li(c)")==pt.candidates.end(),
                      "Incomp required a condensate without free atoms");
            const auto replay=run(prefix+"453.69"+feed+row+fit,one.points[0].candidates);
            check(replay.points.at(0).incomp_bas && amounts(replay)==amounts(one),
                  "manual Incomp replay changed the base for bound Li");
        }
        if(mode=="Noion") {
            const auto manual=run(prefix+"1000,(N0%Li),(99.3059%Ar),N0=.6941,.8,FIX=Li-1;\nLi3"+fit,
                                  {"Ar","Li3","Li2"});
            check(manual.points.at(0).output && manual.points[0].candidates==std::vector<std::string>{"Ar"} &&
                  manual.points.at(1).output && manual.points[1].candidates.size()==3,
                  "shared manual list required an addition after exhausting its atoms");
        }
        const auto grid=run(prefix+"453.69,(N0%Li),(99.3059%Ar),N0=.6941,.8,.6,FIX=Li-1;\nAr"+fit);
        check(grid.points.size()==3 && grid.points[0].incomp_bas && grid.points[0].output &&
              !grid.points[1].incomp_bas && !grid.points[1].output &&
              grid.points[2].error.find("FIX exceeds")!=std::string::npos,
              "Incomp catalog selection did not use each free inventory");
        const auto phase=run(prefix+"453.68,453.69,(.6941%Li),(99.3059%Ar),FIX=K*Li-1;\nAr"+fit);
        check(phase.points.at(0).incomp_bas && !phase.points.at(1).incomp_bas && !phase.points[1].output,
              "FIX of condensate did not require its own fit");
    }
    {
        auto job=parse_dos("<Noion<Incomp>V=1,U=145.36277277590818,(.6941%Li),(99.3059%Ar),FIX=Li-1;\n"
                           "K*Li,800,1500,50,5,0,0,0,0,0,-20000;\nEND");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions options;
        options.t_min=450;
        options.t_max=460;
        const auto inverse=execute_dos(job,options,nasa_species());
        const auto& pt=inverse.points.at(0);
        check(pt.incomp_bas && pt.uv_result && std::abs(pt.uv_result->tv_result.temperature_K-453.69)<1e-4,
              "an inaccessible Incomp phase interrupted the fixed-gas inverse search");
    }
    const auto nickel=run("<Noion<Incomp>P=.1,T=4000,5000,4500,[Ni]=1,[Ar]=1;\n"
                          "Ar,300,6000,50,5,0,0,0,0,0,0;\nEND");
    check(nickel.points.size()==3,"missing Incomp nickel temperatures");
    for(std::size_t i=0;i<3;++i) {
        const auto& point=nickel.points[i];
        check(point.incomp_bas && point.error.empty(),"Incomp lost BAS nickel gas");
        bool phase=false,warning=false;
        for(const auto& name:point.candidates)if(name=="Ni(c)")phase=true;
        for(const auto& w:point.warnings)if(w.find("4700")!=std::string::npos)warning=true;
        check(phase==(i!=1) && warning==(i==1),"incorrect Incomp nickel phase or warning");
    }
}

// Project each product first. Subtracting the final element totals
// instead would erase trace phases next to the bulk mineral.
struct Balance {
    double plus{},minus{};
    void add(double amount) {
        if(amount>0)plus+=amount;
        else minus-=amount;
    }
    bool matches() const {
        return std::abs(plus-minus)<=1e-8*(plus>minus?plus:minus);
    }
    bool trace_matches() const {
        return plus>0 && minus>0 && std::abs(std::log(plus)-std::log(minus))<1e-8;
    }
};

void check_silicate_balances(const std::filesystem::path& path) {
    const auto ca=*element_index("Ca"),mg=*element_index("Mg"),si=*element_index("Si");
    const auto al=*element_index("Al"),o=*element_index("O");
    for(const bool magnesium:{true,false})for(const bool ion:{true,false})for(const bool volume:{false,true}) {
        const auto input=std::string(ion?"<Ion>":"<Noion>")+(volume?"V=1":"P=.1")+
            ",T=500,1000,1500,2000,2500,3000,(90%"+(magnesium?"CaMgSi2O6":"CaAl2Si2O8")+"),(10%Ar);";
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==6,
              "missing installed silicate series");
        const auto& feed=job.elements;
        // Keep the low part of 6*Mg. An ordinary subtraction gives zero.
        const double d=magnesium ? (feed[o]-6*feed[mg])-std::fma(6.,feed[mg],-6*feed[mg]) : 0.;
        if(magnesium)check(d==-std::ldexp(1.,-49),"unexpected silicate oxygen remainder");
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& point=report.points[i];
            const auto& state=direct_state(point);
            check(state.temperature_K==500*(i+1) && state.ionized==ion && state.max_kkt_residual<=1e-8 &&
                  state.input_element_moles==feed,"invalid silicate equilibrium or input");
            check(volume ? std::abs(state.properties.ideal_gas_volume_m3-1)<1e-8 :
                           std::abs(state.pressure_Pa/1e5-1)<1e-8,"wrong silicate pressure or volume");
            ElementVector total{};
            Balance charge,oxygen,silicon;
            oxygen.add(-d);
            double solid_si=0,forsterite=0;
            for(const auto& a:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,a.name);
                check(a.moles>=0 && a.charge==row.charge,"invalid silicate amount or charge");
                for(std::size_t e=0;e<element_count;++e)total[e]+=row.atoms[e]*a.moles;
                charge.add(row.charge*a.moles);
                const auto& b=row.atoms;
                oxygen.add((b[o]-b[ca]-(magnesium?b[mg]:1.5*b[al])-2*b[si])*a.moles);
                if(magnesium)silicon.add((b[si]-b[ca]-b[mg])*a.moles);
                if(a.name=="Si(c)")solid_si=a.moles;
                if(a.name=="Mg2SiO4(c)")forsterite=a.moles;
            }
            for(std::size_t e=0;e<element_count;++e)
                check(std::abs(total[e]-feed[e])<=1e-8*feed[e],"silicate feed balance failed");
            check(charge.matches(),"silicate charge balance failed");
            check(oxygen.matches(),"silicate oxygen projection failed");
            if(magnesium)check(silicon.matches(),"silicate silicon projection failed");
            if(magnesium && !volume && state.temperature_K==500)
                check(std::abs(solid_si/(-d/2)-1)<1e-3 && std::abs(forsterite/(-d/2)-1)<1e-3,
                      "500 K silicate trace phases were lost");
            if(magnesium && !volume && state.temperature_K==1500)
                check(std::abs(forsterite/5.2909e-10-1)<1e-3,"wrong 1500 K forsterite trace");
        }
    }
}

void check_undiluted_silicates(const std::filesystem::path& path) {
    for(const std::string formula:{"CaMgSi2O6","CaAl2Si2O8","CaMgSi3O8","CaMgSi2O7"})
    for(bool ion:{false,true})for(bool volume:{false,true}) {
        const auto input=std::string(ion?"<Ion>":"<Noion>")+(volume?"V=1":"P=.1")+
            ",T=500,1000,1500,2000,2500,3000,(100%"+formula+");";
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==6,"incomplete undiluted silicate series");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            check(state.input_element_moles==job.elements && state.max_kkt_residual<=1e-8 &&
                  std::abs(state.charge_residual_mol)<1e-8,"undiluted silicate equilibrium");
            ElementVector total{};
            double gas=0,forsterite=0;
            for(const auto& a:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,a.name);
                for(std::size_t e=0;e<element_count;++e)total[e]+=row.atoms[e]*a.moles;
                if(!row.condensed)gas+=a.moles;
                if(a.name=="Mg2SiO4(c)")forsterite=a.moles;
            }
            for(std::size_t e=0;e<element_count;++e)
                check(std::abs(total[e]-job.elements[e])<=1e-8*job.elements[e],"undiluted silicate atom balance");
            const auto t=state.temperature_K;
            if(volume)check(gas>0 && std::abs(state.pressure_Pa/(gas*gas_constant*t)-1)<1e-8,
                            "undiluted silicate vapor pressure");
            else check(std::abs(state.pressure_Pa/1e5-1)<1e-8,"undiluted silicate pressure");
            // The input oxygen deficit is smaller than one ulp of its total.
            if(!ion && !volume && formula=="CaMgSi3O8" && t>=2500)
                check(std::abs(gas/(t==2500?1.777293978e-15:1.942529378e-15)-1)<1e-7,
                      "trace silicate vapor lost at fixed pressure");
            if(!ion && formula=="CaMgSi2O7" && t==500)
                check(std::abs(forsterite/(volume?4.53877642e-52:4.05692532e-53)-1)<1e-6,
                      "excess oxygen hid the trace solid");
        }
    }
}

void check_alkali_vapor_remainders(const std::filesystem::path& path) {
    const auto na=*element_index("Na"),k=*element_index("K"),o=*element_index("O");
    const auto s=*element_index("S"),si=*element_index("Si");
    struct Sample { const char* input; double units; };
    for(bool ion:{false,true})for(const auto& sample:{
        Sample{"2000,(20%Na2S1O4),(80%K2S1O4);",1},
        Sample{"2000,(50%Na2S1O4),(50%K2S1O4);",2},
        Sample{"1200,1500,(20%Na2SiO3),(80%K2O);",-3}}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"P=.1,T="+sample.input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& feed=job.elements;
        const bool silicate=feed[si]>0;
        // Subtract the largest term first. Summing the two metal inventories
        // before subtraction would round away the entire vapor balance.
        const double excess=silicate ? feed[o]-.5*feed[k]-2*feed[si]-.5*feed[na] :
            feed[s]-.5*std::max(feed[na],feed[k])-.5*std::min(feed[na],feed[k]);
        check(excess==std::ldexp(sample.units,-52) && (silicate || feed[o]==4*feed[s]),
              "unexpected signed alkali vapor remainder");
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==(silicate?2u:1u),
              "missing alkali vapor series");
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& point=report.points[i];
            const auto& state=direct_state(point);
            check(state.input_element_moles==feed && state.ionized==ion && state.max_kkt_residual<=1e-8 &&
                  state.temperature_K==(silicate?1200+300*i:2000) && std::abs(state.pressure_Pa/1e5-1)<1e-8,
                  "alkali vapor equilibrium");
            std::set<std::string> remaining(point.candidates.begin(),point.candidates.end());
            check(remaining.size()==(silicate?(ion?44u:33u):(ion?57u:42u)) && remaining.size()==point.candidates.size(),
                  "incomplete alkali vapor catalog");
            ElementVector total{};
            Balance remainder,oxygen,charge;
            double gas=0;
            unsigned phases=0;
            for(const auto& item:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,item.name);
                const auto& b=row.atoms;
                check(remaining.erase(item.name)==1 && item.charge==row.charge && item.condensed==row.condensed &&
                      item.moles>=0,"unexpected alkali vapor product");
                for(std::size_t e=0;e<element_count;++e)total[e]+=b[e]*item.moles;
                if(row.condensed) {
                    if(item.moles>0)++phases;
                    continue;
                }
                gas+=item.moles;
                charge.add(row.charge*item.moles);
                remainder.add(((silicate?b[o]-2*b[si]:b[s])-.5*(b[na]+b[k]))*item.moles);
                if(!silicate)oxygen.add((b[o]-4*b[s])*item.moles);
            }
            for(std::size_t e=0;e<element_count;++e)
                check(std::abs(total[e]-feed[e])<=1e-8*feed[e],"alkali vapor atom balance");
            check(remaining.empty() && (silicate ?
                  phases==3 && amount(state,"Na2O(c)")>1 && amount(state,"K2O(c)")>1 && amount(state,"K2SiO3(c)")>1 :
                  phases==2 && amount(state,"Na2SO4(c)")>1 && amount(state,"K2SO4(c)")>1),
                  "missing alkali vapor product or wrong active phases");
            check(std::abs((remainder.plus-remainder.minus)/excess-1)<1e-8 && (silicate || oxygen.trace_matches()) &&
                  (ion?charge.trace_matches():charge.matches()),"alkali vapor signed balance or charge");
            const double expected=silicate?(i?1.33874e-15:1.32594e-15):sample.units*4.55045e-16;
            check(std::abs(gas/expected-1)<1e-3,"lost alkali vapor");
        }
    }
    // A trace condensate and a trace gas share two independent remainders.
    // Project every product before summation, including the minor solid.
    for(bool ion:{false,true}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+
            "P=.1,T=400,850,1500,(20%Na2SiO3),(80%K2SiO3);");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& feed=job.elements;
        const double oxygen=std::fma(-3.,feed[si],feed[o]),metal=feed[k]-2*feed[si]+feed[na];
        check(oxygen>0 && metal>0 && report.points.size()==3,"missing silicate trace series");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            Balance a,b;
            for(const auto& item:state.amounts) {
                const auto& atoms=find_species(point.output->snapshot->thermodynamic_data,item.name).atoms;
                a.add((atoms[o]-3*atoms[si])*item.moles);
                b.add((atoms[k]+atoms[na]-2*atoms[si])*item.moles);
            }
            check(state.input_element_moles==feed && state.max_kkt_residual<=1e-8 &&
                  std::abs((a.plus-a.minus)/oxygen-1)<1e-8 && std::abs((b.plus-b.minus)/metal-1)<1e-8 &&
                  amount(state,"O2")>8e-16 && amount(state,"KO2(c)")>4e-16 &&
                  amount(state,"Na2SiO3(c)")>1 && amount(state,"K2SiO3(c)")>5,
                  "lost a gas or condensate in the silicate trace balances");
        }
    }
    // The solid-only seed would require a negative K2Si4O9 amount.
    // Keep this phase as a candidate and compare the stable pair to ASTRA.
    for(bool ion:{false,true}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"P=.1,T=2000,(50%Na2SiO3),(50%K2O);");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(state.input_element_moles==job.elements && state.max_kkt_residual<=1e-8 &&
              amount(state,"K2Si4O9(c)")==0 && std::abs(amount(state,"Na2SiO3(c)")-2.714)<.0001 &&
              std::abs(amount(state,"K2SiO3(c)")-1.38222)<.0001 && std::abs(amount(state,"O2")-2.02907)<.0001,
              "wrong active silicates at 2000 K");
        if(ion)check(std::abs(state.properties.enthalpy_J/1000+3626.66)<.05,"ionized silicate enthalpy");
    }
}

void check_twenty_element_feed(const std::filesystem::path& path) {
    // All twenty elements of this ASTRA.4/pc input have nonzero feeds.
    // The change in Ba phase must leave the mixed alkali gases available.
    for(bool ion:{false,true}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+
            "P=.1,T=1000,2000,\r\n"
            "[He]=1,[Ne]=1,[Ar]=1,[Kr]=1,[Xe]=1,[Li]=1,[Na]=1,[K]=1,\r\n"
            "[Rb]=1,[Cs]=1,[Ca]=1,[Mg]=1,[Ba]=1,[Sr]=1,[Be]=1,[Cu]=1,\r\n"
            "[Ni]=1,[Mn]=1,[Fe]=1,[Co]=1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& cold=direct_state(report.points.at(0));
        const auto& hot=direct_state(report.points.at(1));
        for(const auto* state:{&cold,&hot}) {
            check(state->ionized==ion && state->input_element_moles==job.elements &&
                  state->max_kkt_residual<=1e-8 && std::abs(state->charge_residual_mol)<1e-8 &&
                  std::abs(amount(*state,"Ar")-.864339)<.00003,"large feed lost a carrier or balance");
            for(double err:state->element_residuals_mol)
                check(std::abs(err)<1e-8,"large feed element residual");
        }
        check(amount(cold,"Ba(c)")>.86 && amount(hot,"Ba(c)")==0 &&
              std::abs(amount(hot,"Co(c)")-.861771)<.00003 &&
              std::abs(amount(hot,"KRb")-(ion?.0003071:.0003072))<1e-7 &&
              std::abs(amount(hot,"K")-(ion?.862226:.862247))<.00003,
              "wrong phases or alkali products in large feed");
        if(ion)check(std::abs(amount(hot,"e-")-.0003622)<2e-7,"wrong large feed ionization");
    }
}

void check_competing_silicates(const std::filesystem::path& path) {
    // ASTRA.4/pc PrFull references for the two ionization modes at 0.1 MPa.
    // The initial solid set is infeasible. A released phase must remain
    // eligible for the subsequent stability check.
    struct Example {
        const char* input;
        const char* phase;
        double neutral,ionized,neutral_h,ionized_h;
    };
    for(bool ion:{false,true})for(const auto& sample:{
        Example{"3000,(20%K2SiO3),(80%FeO);","FeO(c)",10.9546,10.9538,-1114.49,-1108.43},
        Example{"2000,(20%CaAl2Si2O8),(80%K2O);","KAlO2(c)",1.43776,1.43776,-1855.17,-1854.99},
        Example{"3000,(50%CaAl2Si2O8),(50%K2O);","K2Si4O9(c)",.172821,.170518,-2958.45,-2931.47},
        Example{"2600,(65%CaAl2Si2O8),(35%K2O);","KAlO2(c)",4.67272,4.67272,-8776.12,-8775.97},
        Example{"3000,(90%CaAl2Si2O8),(10%K2O);","K2Si4O9(c)",.794351,.794231,-10224.4,-10223.0}}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"P=.1,T="+sample.input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(state.input_element_moles==job.elements && state.max_kkt_residual<=1e-8 &&
              state.ionized==ion && std::abs(state.charge_residual_mol)<1e-8 &&
              std::abs(amount(state,sample.phase)-(ion?sample.ionized:sample.neutral))<.0005 &&
              std::abs(state.properties.enthalpy_J/1000-(ion?sample.ionized_h:sample.neutral_h))<.3,
              "unverified phase change or wrong silicate equilibrium");
    }
    // At 10 MPa the upper vapor limit removes the just-added Na2O.
    // The other bound releases Na2SiO3 instead. Check the three stable
    // phases against ASTRA.4/pc (Ion, and both modes at 55%).
    for(bool ion:{false,true})for(int percent:{35,55}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"P=10,T=2800,("+
            std::to_string(percent)+"%Na2SiO3),("+std::to_string(100-percent)+"%K2O);");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(state.input_element_moles==job.elements && state.max_kkt_residual<=1e-8 &&
              state.ionized==ion && std::abs(state.charge_residual_mol)<1e-8 &&
              amount(state,"Na2SiO3(c)")==0 && amount(state,"K2O(c)")==0 &&
              std::abs(amount(state,"Na2O(c)")-(percent==35?1.46513:4.41147))<.0001 &&
              std::abs(amount(state,"KO2(c)")-(percent==35?(ion?1.40716:1.407406):.09471))<.0001 &&
              std::abs(amount(state,"K2SiO3(c)")-(percent==35?2.86735:4.50584))<.0001,
              "wrong active silicates at high pressure");
    }
    // The reported entropy and the exact calculated one have different
    // solution counts at the 3000 K join. A new search seed must preserve
    // each verified root, including the independent boundary probe.
    const auto inverse=[&](const std::string& value) {
        auto job=parse_dos("<Ion>P=.1,S="+value+",(20%K2SiO3),(80%FeO);");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    const auto rounded=inverse("3.43225");
    const auto& solution=rounded.points.at(0).ps_result;
    check(solution && std::abs(solution->tp_result.temperature_K-2999.985)<.001 &&
          solution->tp_result.max_kkt_residual<=1e-8 && std::abs(solution->tp_result.charge_residual_mol)<1e-8 &&
          std::abs(amount(solution->tp_result,"FeO(c)")-10.9538)<.001,
          "silicate entropy from the DOS report did not recover the ionized state");
    const auto exact=inverse("3.432280818415047");
    const auto& alternatives=exact.points.at(0).temperature_candidates;
    check(alternatives.size()==2 && alternatives[0].temperature_K==3000 &&
          alternatives[1].temperature_K>3000.0002 && alternatives[1].temperature_K<3000.0004,
          "lost distinct silicate entropy roots at the table boundary");
}

void check_mineral_traces(const std::filesystem::path& path) {
    const auto ca=*element_index("Ca"),ar=*element_index("Ar"),o=*element_index("O");
    for(bool ion:{false,true}) {
        const auto run=[&](const char* input,const char* metal,const char* center,double oxygens,
                           const char* primary,const char* secondary=nullptr) {
            auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==1,
                  "missing installed mineral point");
            const auto& point=report.points.front();
            const auto& state=direct_state(point);
            const auto& feed=job.elements;
            check(state.input_element_moles==feed && state.ionized==ion && state.max_kkt_residual<=1e-8,
                  "invalid mineral equilibrium or input");
            const auto m=*element_index(metal),x=*element_index(center);
            const bool mixed=feed[ca]>0;
            const bool carbonate=feed[*element_index("Mg")]>0 && feed[*element_index("C")]>0;
            ElementVector total{};
            Balance oxygen,metals,charge;
            // Preserve the exact input remainder even when O and r*X round to the same value.
            oxygen.add(std::fma(oxygens,feed[x],-feed[o]));
            std::map<std::string,double> n;
            unsigned solids=0;
            for(const auto& a:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,a.name);
                const auto& b=row.atoms;
                check(a.moles>=0 && a.charge==row.charge,"invalid mineral amount or charge");
                n[a.name]=a.moles;
                if(row.condensed && a.moles>0)++solids;
                for(std::size_t e=0;e<element_count;++e)total[e]+=b[e]*a.moles;
                charge.add(row.charge*a.moles);
                // MgCO3 splits into two abundant products. Subtract
                // both contributions before summing the oxygen traces.
                oxygen.add((carbonate?b[o]-2*b[x]-b[m]:b[o]-oxygens*b[x])*a.moles);
                metals.add((b[m]+b[ca]-(mixed || carbonate?1.:2.)*b[x])*a.moles);
            }
            for(std::size_t e=0;e<element_count;++e)
                check(std::abs(total[e]-feed[e])<=1e-8*feed[e],"mineral atom balance failed");
            check(charge.matches() && oxygen.trace_matches() && metals.trace_matches(),
                  "unbalanced mineral traces");
            check(n.at(primary)>1 && solids==(secondary?2u:1u) && (!secondary || n.at(secondary)>0),
                  "unexpected active mineral phases");
            if(carbonate) {
                const double co=input[0]=='V'?8.59088e-9:7.93803e-9;
                check(feed[m]==feed[x] && std::abs(n.at("CO2")-11.86044)<1e-5 &&
                      std::abs(n.at("MgO(c)")-11.86044)<1e-5 &&
                      std::abs(n.at("CO")/co-1)<1e-5 && std::abs(n.at("O2")*2/co-1)<1e-5,
                      "wrong carbon dioxide, oxide or vapor traces");
            } else if(mixed) {
                const bool diluted=feed[ar]>0;
                check(n.at(secondary)>1 &&
                      std::abs(std::log(n.at("Mg")/(diluted?8.881784e-16:1.17052755e-25)))<1e-5 &&
                      std::abs(std::log(n.at("SiO")/(diluted?8.881784e-16:1.16935277e-25)))<1e-5,
                      "wrong Mg or SiO trace at 800 K");
            } else if(secondary) {
                check(std::abs(std::log(n.at(metal)/(2*n.at(secondary))))<1e-5,
                      "wrong alkali vapor to disilicate ratio");
            }
        };
        if(!ion) {
            run("P=.1,T=800,(100%MgC1O3);","Mg","C",3,"MgO(c)");
            run("V=1,T=800,(100%MgC1O3);","Mg","C",3,"MgO(c)");
        }
        run("V=1,T=800,(100%K2C1O3);","K","C",3,"K2CO3(c)");
        run("P=.1,T=1800,(100%Na2C1O3);","Na","C",3,"Na2CO3(c)");
        run("P=.1,T=1800,(100%Rb2C1O3);","Rb","C",3,"Rb2CO3(c)");
        run("P=.1,T=1800,(100%Cs2C1O3);","Cs","C",3,"Cs2CO3(c)");
        if(ion)run("V=1,T=1000,(100%Na2S1O4);","Na","S",4,"Na2SO4(c)");
        run("V=1,T=1500,(100%Mg2SiO4);","Mg","Si",4,"Mg2SiO4(c)");
        run("V=1,T=500,(100%Na2SiO3);","Na","Si",3,"Na2SiO3(c)","Na2Si2O5(c)");
        run("V=1,T=1000,(100%Na2SiO3);","Na","Si",3,"Na2SiO3(c)","Na2Si2O5(c)");
        run("V=1,T=500,(100%K2SiO3);","K","Si",3,"K2SiO3(c)","K2Si2O5(c)");
        run("V=1,T=800,(100%CaMgSi2O6);","Mg","Si",3,"CaSiO3(c)","MgSiO3(c)");
        run("V=1,T=800,(90%CaMgSi2O6),(10%Ar);","Mg","Si",3,"CaSiO3(c)","MgSiO3(c)");
        run("P=.1,T=800,(90%CaMgSi2O6),(10%Ar);","Mg","Si",3,"CaSiO3(c)","MgSiO3(c)");
    }
}

void check_ternary_condensates(const std::filesystem::path& path) {
    for(const std::string mode:{"Noion","Ion"}) {
        auto job=parse_dos("<"+mode+">P=.1,T=300,1800,2400,(N0%Ca1N2O6),(N1%Ca3Ti2O7),(N2%Ba3P2O8),"
                           "N0=100,0,0,N1=0,100,0,N2=0,0,100;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==9,
              "missing ternary inventory series");
        const auto phases=[&](std::size_t i) {
            const auto& result=direct_state(report.points.at(i));
            check(result.max_kkt_residual<=1e-8,"unstable ternary phase");
            std::map<std::string,double> n;
            for(const auto& a:result.amounts)n[a.name]=a.moles;
            return n;
        };
        const auto nitrate=phases(0);
        check(nitrate.at("CaN2O6(c)")>6 && nitrate.at("CaO(c)")>0 && nitrate.at("CaO(c)")<1e-35 &&
              std::abs(nitrate.at("O2")/0x1p-50-1)<1e-8,"lost nitrate vapor or trace oxide");
        const auto titanate=phases(4);
        check(titanate.at("Ca3Ti2O7(c)")>3 && titanate.at("TiO(c)")==0x1p-49 &&
              titanate.at("CaO(c)")==0x1.cp-49 &&
              direct_state(report.points.at(4)).properties.ideal_gas_volume_m3==0,
              "trace oxides missing from fully condensed titanate");
        const auto phosphate=phases(8);
        check(phosphate.at("Ba3P2O8(c)")>1 && phosphate.at("O2")>1e-16 && phosphate.at("O2")<2e-16,
              "missing phosphate vapor");
    }
    // A bisection step at 1260 + 1/1024 K used to oscillate between
    // two pressure estimates when the inner vapor balances stopped early.
    auto job=parse_dos("<Ion>P=.01,S=1.8886906029256185,(100%Rb2C1O3);");
    apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
    DosOptions options;
    options.t_min=1259;
    options.t_max=1261.5;
    options.temperature_bounds_explicit=true;
    const auto report=execute_dos(job,options,nasa_species());
    const auto& point=report.points.at(0);
    check(point.ps_result && std::abs(point.ps_result->tp_result.temperature_K-1260)<.001,
          "failed to invert carbonate entropy over trace vapor");
    // Near saturation the pressure changes slowly with volume. All
    // pressure updates must fit within the shared iteration limit.
    auto cesium=parse_dos("<Ion>P=.1,T=2141.5,(100%Cs2C1O3);");
    apply_local_astra_catalog(cesium,path.parent_path()/"data"/"unused-index-test.txt");
    const auto at_limit=execute_dos(cesium,{},nasa_species());
    const auto& state=direct_state(at_limit.points.at(0));
    check(state.properties.ideal_gas_volume_m3>2e-15 && state.properties.ideal_gas_volume_m3<2.2e-15,
          "failed to resolve the saturated cesium carbonate vapor");
}

void check_constrained_vapor(const std::filesystem::path& path) {
    for(const bool ion:{false,true}) {
        const auto run=[&](const std::string& input) {
            auto job=parse_dos((ion?"<Ion>":"<Noion>")+input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS","unexpected constrained data source");
            return report;
        };
        const auto composition=[&](const DosPoint& pt) {
            const auto& state=direct_state(pt);
            check(state.max_kkt_residual<=1e-8 && state.ionized==ion,"invalid constrained phase state");
            std::map<std::string,double> n;
            Balance charge;
            for(const auto& a:state.amounts) {
                n[a.name]=a.moles;
                charge.add(a.charge*a.moles);
            }
            check(charge.matches(),"unbalanced constrained vapor");
            return n;
        };
        // Oxygen is prescribed in the vapor. The saturated trial with
        // condensed sulfur exceeds 0.1 MPa, including in the argon row.
        const auto sulfate=run("P=.1,T=850,(N0%Mg1S1O4),(N1%Ar),N0=100,99,N1=0,1,FIX=O2-.01;");
        for(unsigned i=0;i<2;++i) {
            const auto n=composition(sulfate.points.at(i));
            check(n.at("O2")==.01 && n.at("S(c)")==0 && n.at("MgSO4(c)")>8 &&
                  std::abs(n.at("SO2")-(i?.01999959:.01311054))<1e-7,"incorrect sulfate phases");
        }
        const auto titanate=run("P=.1,T=2400,(100%Sr1Ti1O3),FIX=O2-.01;");
        const auto n=composition(titanate.points.at(0));
        check(n.at("O2")==.01 && n.at("SrTiO3(c)")>5 && std::abs(n.at("TiO(c)")-.00999454)<1e-7,
              "wrong active oxides at fixed vapor pressure");
        const auto diluted=run("P=.1,T=2000,(99%Sr1Ti1O3),(1%Ar),FIX=O2-.01;");
        const auto with_argon=composition(diluted.points.at(0));
        check(with_argon.at("O2")==.01 && with_argon.at("Ar")>.25 &&
              std::abs(with_argon.at("TiO(c)")-.009999)<1e-7 && with_argon.at("Sr2TiO4(c)")==0,
              "carrier pressure did not release the limiting oxide");

        for(const bool volume:{false,true}) {
            const std::string axis=volume?"V=1":"P=.1";
            const auto fluoride=run(axis+(volume?",T=560,570":",T=850")+",(100%Mo1O2F2),DEL=O,O2;");
            check(fluoride.points.size()==(volume?2u:1u),"missing oxyfluoride point");
            for(const auto& pt:fluoride.points) {
                const auto gas=composition(pt);
                check(gas.at("MoO2F2")>6 && !gas.count("O") && !gas.count("O2"),"incorrect oxyfluoride vapor");
                Balance oxygen,fluorine;
                for(const auto& a:direct_state(pt).amounts) {
                    const auto& atoms=find_species(pt.output->snapshot->thermodynamic_data,a.name).atoms;
                    const double mo=atoms[*element_index("Mo")];
                    oxygen.add((atoms[*element_index("O")]-2*mo)*a.moles);
                    fluorine.add((atoms[*element_index("F")]-2*mo)*a.moles);
                }
                check(oxygen.trace_matches() && fluorine.trace_matches(),"unbalanced oxyfluoride traces");
                if(!volume)check(std::abs(gas.at("F")/1.87484760e-16-1)<1e-7,"incorrect fluorine trace");
            }
            if(!ion)continue;
            const auto steam=run(axis+",T=300,(20%H2O),(80%C1O2),DEL=H2O,K*H2O2;");
            const auto gas=composition(steam.points.at(0));
            check(!gas.count("H2O") && !gas.count("H2O2(c)") && gas.at("H2O2")>5.55 &&
                  gas.at("OH-")>0 && gas.at("HO2-")>0 && gas.at("H3O+")>0,"lost a trace ion after DEL");
        }
    }
}

void check_peroxide(const std::filesystem::path& path) {
    // At 300 K steam is excluded. Both the saturated and the gas-only
    // case should recover the input temperature within the P,S budget.
    for(const auto* input:{"<Ion>P=.1,S=5.347213094635675,(20%H2O),(80%C1O2),DEL=H2O,;",
                           "<Ion>P=.1,S=6.141792968393274,(20%H2O),(80%C1O2),DEL=H2O,K*H2O2;"}) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions options;
        options.t_min=299;
        options.t_max=301.5;
        const auto report=execute_dos(job,options,nasa_species());
        const auto& point=report.points.at(0);
        check(point.ps_result && std::abs(point.ps_result->tp_result.temperature_K-300)<.001,
              "peroxide P,S did not recover 300 K");
    }
    for(const bool ion:{false,true}) {
        const auto run=[&](const std::string& input) {
            auto job=parse_dos((ion?"<Ion>":"<Noion>")+input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS","peroxide source changed");
            return report;
        };
        // Ordinary direct calculations use a BAS text snapshot in Noion
        // and the ion catalog in Ion. Neither may lose the DEL on NASA.
        for(const std::string atom:{"C","Na","Mg"})for(const std::string axis:{"P=.1","V=.1"}) {
            const auto body=",["+atom+"]=1,[Ar]=1,DEL=K*"+atom+";";
            const auto grid=run(axis+",T=1000,9000,1100"+body);
            const auto nasa=execute_dos(parse_dos(std::string(ion?"<Ion>":"<Noion>")+axis+",T=9000"+body),
                                        {},nasa_species());
            check(grid.points.size()==3 && grid.excluded_species==std::vector<std::string>{atom+"(c)"} &&
                  grid.points.front().output && grid.points.back().output && warned(grid.points[1],"NASA"),
                  "lost BAS source or DEL across the hot point");
            const auto& hot=direct_state(grid.points[1]);
            check(hot.properties.enthalpy_J==direct_state(nasa.points.at(0)).properties.enthalpy_J &&
                  grid.points[1].candidates==nasa.points[0].candidates &&
                  std::none_of(hot.amounts.begin(),hot.amounts.end(),[](const auto& a){return a.condensed;}),
                  "condensate DEL on NASA changed the ordinary direct calculation");
        }
        // At fixed pressure the two peroxide phases coexist at 300 and
        // 350 K. DOSBox no longer prints the condensate at 400 K.
        const auto report=run("P=.1,T=300,350,400,(20%H2O),(80%C1O2),DEL=H2O;");
        check(report.points.size()==3,"missing peroxide temperatures");
        for(unsigned i=0;i<3;++i) {
            const auto& state=direct_state(report.points[i]);
            std::map<std::string,double> n;
            for(const auto& a:state.amounts)n[a.name]=a.moles;
            check(!n.count("H2O") && n.count("H2O2(c)") && n.count("H2O2"),"missing peroxide phase");
            const double condensed[]={5.47737,4.14361,0};
            const double vapor[]={.0734995,1.40725,5.55087};
            check(std::abs(n.at("H2O2(c)")-condensed[i])<.0002 &&
                  std::abs(n.at("H2O2")-vapor[i])<.0002,"incorrect peroxide partition");
        }
        // The exclusion is still meaningful for the lower-temperature
        // point when the next one has to switch to NASA.
        const auto hot=run("P=.1,T=300,6500,(100%H2O),DEL=K*H2O2;");
        check(hot.points.size()==2,"lost a peroxide DEL point across the BAS boundary");
        for(const auto& pt:hot.points) {
            const auto& state=direct_state(pt);
            check(std::none_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){
                return a.name=="H2O2(c)";
            }),"excluded peroxide condensate returned");
        }
        const auto& data=report.points[0].output->snapshot->thermodynamic_data;
        const auto& phase=find_species(data,"H2O2(c)");
        for(double t:{298.15,300.,1000.,3000.,6000.}) {
            const auto p=nasa_properties(phase,t);
            // Separate DOS runs with one mole of fixed condensate in
            // argon, subtracting the carrier at the same pressure.
            check(std::abs(p.cp_J_mol_K-89.3298)<.001 &&
                  std::abs(p.h_J_mol-(-187781.36+89.3298*(t-298.15)))<5 &&
                  std::abs(p.s_J_mol_K-(109.5963+89.3298*std::log(t/298.15)))<.02,
                  "unexpected condensed peroxide properties");
        }
        // Moving some H/O into a fixed phase releases carbon to methane.
        for(const auto* axis:{"P=.1","V=1"}) {
            const auto mix=run(std::string(axis)+",T=300,(20%H2O),(80%C1O2),FIX=K*H2O2-.1;");
            const auto& state=direct_state(mix.points.at(0));
            std::map<std::string,double> n;
            for(const auto& a:state.amounts)n[a.name]=a.moles;
            check(n.at("H2O2(c)")==.1 && std::abs(n.at("CH4")-.025)<.0001 &&
                  std::abs(n.at("H2O")-10.9517)<.001 && state.max_kkt_residual<=1e-8,
                  "incorrect gas after fixing condensed peroxide");
        }
        const auto fixed=run("V=1,T=300,1000,(5%H2O2),(95%Ar),FIX=K*H2O2-1;");
        for(const auto& pt:fixed.points) {
            const auto& state=direct_state(pt);
            check(std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){
                return a.name=="H2O2(c)" && a.moles==1;
            }),"lost the fixed peroxide condensate at specified volume");
        }
    }
}

void check_salt_traces(const std::filesystem::path& path) {
    const auto f=*element_index("F"),cl=*element_index("Cl"),na=*element_index("Na");
    const auto k=*element_index("K"),ca=*element_index("Ca"),mg=*element_index("Mg");
    // Independent 60-digit calculation from BAS at 500 and 800 K. Saturate
    // both salts and solve for the Cl and F potentials, admitting CaF2
    // when the unconstrained vapor would supersaturate it.
    struct Pair {
        const char *first,*second;
        std::size_t fluoride_metal;
        double gas[2],halogen[2],third_phase[2];
    };
    const Pair pairs[]{
        {"K1Cl","NaF",na,{1.92810790746e-14,4.42407794863e-6},{8.57580282950e-27,2.41256967547e-14},{}},
        {"NaCl","CaF2",ca,{3.45243962636e-15,1.56770075894e-6},{2.33760594424e-26,4.34032900605e-14},{}},
        {"MgF2","CaCl2",mg,{5.94133107783e-21,8.76296357959e-10},{2.87429226806e-30,2.54800920427e-16},
         {5.80042449530e-21,7.95584761295e-10}}
    };
    const double temperatures[]{500,800,1000};
    for(const auto& pair:pairs)for(bool ion:{false,true})for(bool volume:{false,true})for(bool diluted:{false,true}) {
        if(!volume && !diluted)continue;
        const auto portion=diluted?"(45%":"(50%";
        const auto input=std::string(ion?"<Ion>":"<Noion>")+(volume?"V=1":"P=.1")+",T=500,800,1000,"+
            portion+pair.first+"),"+portion+pair.second+(diluted?"),(10%Ar);":");");
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==3,
              "missing installed salt series");
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& point=report.points[i];
            const auto& state=direct_state(point);
            check(state.temperature_K==temperatures[i] && state.ionized==ion && state.max_kkt_residual<=1e-8 &&
                  state.input_element_moles==job.elements,"invalid salt equilibrium or input");
            Balance halogen,fluoride,charge;
            double gas=0,caf2=0;
            unsigned solids=0;
            for(const auto& a:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,a.name);
                const auto& b=row.atoms;
                check(a.moles>=0 && a.charge==row.charge,"invalid salt amount or charge");
                // Every neutral salt cancels in Q. Even a tiny third solid
                // contributes to the independent fluoride exchange balance.
                halogen.add((b[f]+b[cl]-b[na]-b[k]-2*(b[mg]+b[ca]))*a.moles);
                fluoride.add((b[f]-(pair.fluoride_metal==na?1.:2.)*b[pair.fluoride_metal])*a.moles);
                charge.add(row.charge*a.moles);
                if(!row.condensed)gas+=a.moles;
                else if(a.moles>0)++solids;
                if(a.name=="CaF2(c)")caf2=a.moles;
            }
            check(halogen.trace_matches() && fluoride.trace_matches() && charge.matches(),"unbalanced salt traces");
            if(!ion && !diluted && i<2) {
                const double third=pair.third_phase[i];
                check(std::abs(gas/pair.gas[i]-1)<1e-7 && std::abs(halogen.plus/pair.halogen[i]-1)<1e-7,
                      "wrong salt vapor or halogen trace");
                check(solids==(third>0?3u:2u) && (third==0 || std::abs(caf2/third-1)<1e-7),
                      "wrong active salt phases or CaF2 trace");
            }
        }
    }
}

// Exercise the phase check even when no private ASTRA.BAS is installed.
void check_compound_mx_ranges() {
    const auto covered=[](const std::string& formula,const std::string& name,double lo,double hi) {
        auto job=parse_dos("<Noion>P=.1,I=100,(100%"+formula+"),MX1=K*"+formula+";");
        const auto atoms=job.mixtures.front().components.front().atoms;
        auto catalog=std::make_shared<DosMxCatalog>();
        catalog->species={{name+"(c)",atoms,true,{{100,7000,{}}},false,0,""}};
        job.mx_catalog=catalog;
        DosOptions opts;
        opts.t_min=lo;
        opts.t_max=hi;
        return mx_catalog_gap(job,opts,{{job.elements},{}},nullptr).empty();
    };
    check(covered("SrCl2","SrCl2",300,1146) && covered("LiCl","LiCl",884,6000) &&
          covered("CuO","CuO",300,1400) && covered("TiCl4","TiCl4",300,2000),
          "MX lost a solid join, a single phase or a liquid interval");
    check(!covered("LiCl","LiCl",882,883) && !covered("LiCl","LiCl",883,884) &&
          !covered("LiCl","LiCl",885,6001) && !covered("CuO","CuO",1400,1401) &&
          !covered("TiCl4","TiCl4",240,300) && !covered("U3O8","U3O8",299,400),
          "MX extrapolated a compound phase");
    for(const auto& [formula,name,lo,hi]:std::vector<std::tuple<std::string,std::string,double,double>>{
            {"LiN1O3","LiNO3",525,526},{"Mg2SiO4","Mg2SiO4",2170,2171},{"SiC","SiC",3103,3105}}) {
        check(covered(formula,name,lo-1,lo-.001) && covered(formula,name,hi+.001,hi+1) &&
              !covered(formula,name,lo-1,lo) && !covered(formula,name,hi,hi+1) &&
              !covered(formula,name,lo+.1,hi-.1),"MX ignored overlapping compound phases");
    }
}

void check_single_component_solutions(const std::filesystem::path& path) {
    // All groups are pure, but the MX label must survive, even when a
    // different free condensate and a trace gas are present in the catalog.
    struct Example { std::string formula,component; int t; std::string trace; };
    const Example cases[]{
        {"BeS1O4","BeSO4(c)",400,"S8"},{"Na5Al3F14","Na5Al3F14(c)",400,"Al2"},
        {"CuO","CuO(c)",1200,""},{"Fe3O4","Fe3O4(c)",850,""},{"B2S3","B2S3(c)",850,""}
    };
    for(const auto& [formula,component,t,trace]:cases)
    for(const std::string mode:{"Noion","Ion"})for(bool volume:{false,true}) {
        const auto text="<"+mode+">"+(volume?"V=.1":"P=.1")+",T="+std::to_string(t)+
                        ",(10%"+formula+"),(90%Ar)";
        const auto run=[&](const std::string& suffix) {
            auto job=parse_dos(text+suffix+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return execute_dos(job,{},nasa_species());
        };
        const auto plain=run("");
        const auto grouped=run(",MX2=k*"+formula);
        const auto& point=grouped.points.at(0);
        const auto& state=direct_state(point);
        const auto& expected=direct_state(plain.points.at(0));
        check(grouped.job.mx_catalog && state.ideal_solution_model && state.ionized==(mode=="Ion") &&
              state.max_kkt_residual<1e-8 && state.amounts.size()==expected.amounts.size() &&
              std::abs(state.pressure_Pa/expected.pressure_Pa-1)<1e-9 &&
              std::abs(state.properties.enthalpy_J-expected.properties.enthalpy_J)<.001 &&
              amount(state,component)>0,"MX single-component equilibrium differs from pure phases");
        check(warned(point,"указаны следы")==!trace.empty(),"MX single-component trace warning");
        for(const auto& a:state.amounts) {
            check(a.solution_group==(a.name==component?2:0) && a.trace==(a.name==trace),
                  "MX single-component group or trace identity");
            if(!a.trace)check(std::abs(a.moles-amount(expected,a.name))<1e-8,"MX single-component amount");
        }
        if(component=="CuO(c)")check(amount(state,"Cu2O(c)")>0 && amount(state,"O2")>0,
                                      "MX single-component calculation lost competing phases");
    }
    // DOSBox at 850 K alone or after 1200 K gives 0.017959 mol/kg
    // of BS2. Its increasing sweep from 400 K misses the vaporization.
    for(const std::string temperatures:{"850","400,850,1200","1200,850,400"}) {
        auto job=parse_dos("<Noion>P=.1,T="+temperatures+",(10%B2S3),(90%Ar),MX1=k*B2S3;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(temperatures=="850"?0:1));
        check(state.temperature_K==850 && std::abs(amount(state,"BS2")-.017959)<.00001 &&
              std::abs(amount(state,"B2S3")-.0046114)<.000002 &&
              std::abs(amount(state,"B2S3(c)")-.832312)<.0002,"MX reused a previous temperature's vapor composition");
    }
}

void check_closed_mx_pair(const std::filesystem::path& path) {
    for(const std::string mode:{"Noion","Ion"}) {
        const auto run=[&](const std::string& axis,const std::string& oxygen,
                           const std::string& excluded="",const std::string& temperature="1100") {
            auto job=parse_dos("<"+mode+">"+axis+",T="+temperature+",[Ag]=1,[Ca]=1,[Cu]=1,[Mg]=1,[O]="+oxygen+
                ",MX1=k*MgO,k*CaO,MX2=k*Cu,k*Ag"+excluded+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS",
                  "closed solution pair lost the installed catalog");
            return report;
        };
        const auto verify=[](const Result& state) {
            for(const auto* phase:{"MgO(c)","CaO(c)","Cu(c)","Ag(c)"})
                check(std::abs(amount(state,phase)-3.734185723461142)<1e-10,"wrong closed solution amount");
            for(const auto& item:state.amounts)
                if(!item.solution_group)check(item.moles==0,"spurious phase in a closed solution pair");
            const auto& q=state.properties;
            check(!q.ideal_gas_volume_m3 && state.max_kkt_residual<1e-9 &&
                  std::abs(q.enthalpy_J+4160063.187013)<1e-5 && std::abs(q.entropy_J_per_K-1339.78825304)<1e-7 &&
                  std::abs(q.gibbs_energy_J+5633830.265355)<1e-5,"closed pair thermodynamics");
        };
        verify(direct_state(run("P=.1","2").points.at(0)));
        // A sub-ulp imbalance relative to the bulk still needs its own
        // pure phase. Calculate the difference on the actual kg basis.
        for(const auto* oxygen:{"1.9999999999999998","2.0000000000000004"}) {
            const auto report=run("P=.1",oxygen);
            const auto& state=direct_state(report.points.at(0));
            const auto& b=state.input_element_moles;
            const double excess=b[*element_index("O")]-2*b[*element_index("Mg")];
            check(excess!=0 && std::abs((amount(state,"Cu2O(c)")-amount(state,"Mg(c)"))/excess-1)<1e-10,
                  "lost oxygen excess or deficit in a closed solution pair");
        }
        // Independent fixed-volume activities. Neighboring representable
        // pressures straddle the requested volume by more than its tolerance.
        const auto saturated=run("V=.1","2");
        const auto& trace=direct_state(saturated.points.at(0));
        check(std::abs(trace.pressure_Pa/.006525349890354-1)<1e-10 &&
              std::abs(trace.properties.ideal_gas_volume_m3-.1)<1e-11 &&
              std::abs(amount(trace,"Ag")/7.10213377e-8-1)<1e-8 &&
              std::abs(amount(trace,"Cu")/3.258594073e-10-1)<1e-8 &&
              std::abs(amount(trace,"Mg")/8.31626487e-17-1)<1e-7 &&
              std::abs(amount(trace,"O2")/3.34594217e-17-1)<1e-7,
              "unresolved saturated vapor above oxide and alloy solutions");
        for(const auto* oxygen:{"1.9999999999999998","2.0000000000000004"}) {
            const auto report=run("V=.1",oxygen);
            const auto& state=direct_state(report.points.at(0));
            const auto& b=state.input_element_moles;
            const double excess=b[*element_index("O")]-2*b[*element_index("Mg")];
            check(excess>0 ? amount(state,"O2")>8e-16 : amount(state,"Mg")>8e-16,
                  "saturated gas lost the oxygen imbalance");
        }
        // Once most of the silver evaporates, the initial saturation
        // estimate exceeds the total amount available in the feed.
        const auto dilute=run("V=1e7","2.0000000000000004","","1200");
        const auto& warm=direct_state(dilute.points.at(0));
        check(std::abs(warm.pressure_Pa-.00487069302)<1e-10 &&
              std::abs(amount(warm,"Ag(c)")-.05754625)<1e-7,"wrong silver depletion at high volume");
        // Evaporation of traces of Mg and Ca requires a separate oxide
        // even though the original feed has exactly O = Mg + Ca.
        auto iron=parse_dos("<"+mode+">V=.1,T=600,1100,[Ni]=1,[Ca]=1,[Fe]=1,[Mg]=1,[O]=2,"
                            "MX1=k*MgO,k*CaO,MX2=k*Fe,k*Ni;");
        apply_local_astra_catalog(iron,path.parent_path()/"data"/"unused-index-test.txt");
        const auto oxides=execute_dos(iron,{},nasa_species());
        const auto& cold=direct_state(oxides.points.at(0));
        const auto& hot=direct_state(oxides.points.at(1));
        check(amount(cold,"Fe3O4(c)")>2e-35 && !amount(cold,"FeO(c)") &&
              amount(hot,"FeO(c)")>2e-16 && !amount(hot,"Fe3O4(c)"),"missing oxide in trace vapor");
        // At fixed V, a trace of inert gas cannot decide which alloy
        // components and oxide absorb the rest of the feed.
        const auto carrier=[&](const std::string& additions) {
            auto job=parse_dos("<"+mode+">V=1,T=1200,[Ni]=1,[Ca]=1,[Mn]=1,[Mg]=1,[O]=2,"+
                               additions+",MX1=k*MgO,k*CaO,MX2=k*Mn,k*Ni;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            return direct_state(report.points.at(0));
        };
        const auto argon=carrier("[Ar]=1e-6");
        check(std::abs(argon.pressure_Pa-.30453665121)<1e-10 &&
              std::abs(amount(argon,"Mn")/2.574758632e-5-1)<1e-8 &&
              std::abs(amount(argon,"Ar")/4.761603444e-6-1)<1e-8 &&
              std::abs(amount(argon,"MnO(c)")/1.352616777e-8-1)<1e-8,
              "argon trace displaced saturated manganese");
        if(mode=="Ion")check(amount(argon,"Ar+")>0 && amount(argon,"e-")>0,
                             "missing charge carriers in saturated vapor");
        const auto dilute_mix=carrier("[He]=1e-8,[Ne]=1e-6");
        check(std::abs(amount(dilute_mix,"Ne")/amount(dilute_mix,"He")-100)<1e-8 &&
              std::abs(amount(dilute_mix,"MnO(c)")/amount(argon,"MnO(c)")-1)<1e-8,
              "multiple trace carriers changed oxide saturation");
        const auto xenon=carrier("[Xe]=1e-6");
        check(amount(xenon,"Xe2")>0 && amount(xenon,"XeO3")>0 &&
              std::abs(xenon.pressure_Pa-.30453663054)<1e-10,"xenon vapor species lost in MX");
        // Once all gas and solid carriers on one side of O - Mg - Ca
        // are excluded, every carrier on the other side must be absent.
        // Keep its name in the result and retain the original gas order.
        const std::string no_metal=",DEL=Mg,Mg2,Ca,Ca2,K*Mg,K*Ca"+
            std::string(mode=="Ion"?",+1*Mg,+1*Ca":"");
        // Subtracting .1 or .9 mol of MgO from O and Mg separately
        // changes the rounded excess by one ulp in opposite directions.
        // Projecting the original feed and FIX together always gives zero.
        for(const auto* fixed:{".1",".9"}) {
            const std::string constraint=",FIX=MgO-"+std::string(fixed);
            const auto closed_fix=run("V=.1","2",constraint+no_metal);
            const auto& limited=direct_state(closed_fix.points.at(0));
            check(!amount(limited,"O2") && !amount(limited,"O") && !amount(limited,"AgO") &&
                  amount(limited,"MgO")==std::stod(fixed),"FIX manufactured oxygen above two solutions");
            const auto vapor_fix=run("V=.1","2",constraint);
            const auto& balanced=direct_state(vapor_fix.points.at(0));
            double positive=0,negative=0;
            for(const auto& item:balanced.amounts) {
                const auto& b=find_species(vapor_fix.job.mx_catalog->species,item.name).atoms;
                const double term=item.moles*(b[*element_index("O")]-b[*element_index("Ca")]-b[*element_index("Mg")]);
                if(term>0)positive+=term;
                else negative-=term;
            }
            check(positive>0 && std::abs(negative/positive-1)<1e-8,"FIX distorted a trace gas excess");
        }
        // A gas-only element gives an independent material balance.
        // Its positive amount cannot restore the missing side of O - Mg - Ca.
        const auto diluted=run("V=.1","2,[Ar]=1,[He]=1",no_metal);
        const auto& inert=direct_state(diluted.points.at(0));
        check(!amount(inert,"O2") && !amount(inert,"AgO") && amount(inert,"Ar")>3 &&
              amount(inert,"He")>3 && amount(inert,"Ag")>7e-8,"carrier hid a forced zero in oxide vapor");
        // At fixed pressure the gas volume must include both Ar and
        // the vapor over the two solutions. Confirm it independently with
        // the partial pressures of Ag, Cu, Cu2, MgO and CaO.
        for(bool tiny:{false,true}) {
            const std::string atoms=tiny ? "2,[Ar]=1e-8" : "2,[Ar]=1";
            const auto compressed=run("P=.1",atoms,no_metal);
            const auto& vapor=direct_state(compressed.points.at(0));
            const double volume=tiny ? 3.41525245452804e-9 : .297192129717270;
            const double silver=tiny ? 2.425558001991e-15 : 2.110698212381e-7;
            check(!amount(vapor,"O2") && !amount(vapor,"AgO") && vapor.max_kkt_residual<1e-9 &&
                  std::abs(vapor.properties.ideal_gas_volume_m3/volume-1)<1e-10 &&
                  std::abs(amount(vapor,"Ag")/silver-1)<1e-8,"wrong vapor volume at fixed pressure");
            const auto unrestricted=run("P=.1",atoms);
            const auto& natural=direct_state(unrestricted.points.at(0));
            const double oxygen=tiny ? 1.14272372e-24 : 9.94387678e-17;
            check(std::abs(amount(natural,"O2")/oxygen-1)<1e-6 && amount(natural,"AgO")>0,
                  "argon erased a free oxygen trace at fixed pressure");
        }
        // A small carrier pressure near saturation makes a plain
        // volume iteration too slow. The converged TV state must recover P.
        const std::string dilute_atoms="2,[Ar]=1e-8";
        const auto near_saturation=run("P=7e-9",dilute_atoms,no_metal);
        const auto& edge=direct_state(near_saturation.points.at(0));
        check(std::abs(edge.properties.ideal_gas_volume_m3-.71952989085)<1e-7 &&
              !amount(edge,"O2"),"pressure iteration lost the saturated solution");
        const auto back=run("V=.71952989085",dilute_atoms,no_metal);
        const auto& recovered=direct_state(back.points.at(0));
        check(std::abs(recovered.pressure_Pa/.007-1)<1e-9 &&
              std::abs(amount(recovered,"Ag")/amount(edge,"Ag")-1)<1e-7,
              "carrier vapor disagrees between pressure and volume calculations");
        // Below the alloy stability threshold both metals evaporate.
        // Confirm that the oxide solution and any separate oxide survive.
        const auto evaporated=run("P=1e-10","2,[Ar]=1",no_metal);
        const auto& dilute_gas=direct_state(evaporated.points.at(0));
        check(!amount(dilute_gas,"Ag(c)") && !amount(dilute_gas,"Cu(c)") &&
              amount(dilute_gas,"Ag")>3.24 && amount(dilute_gas,"Cu")>3.24 &&
              amount(dilute_gas,"MgO(c)")>3.24 && amount(dilute_gas,"CaO(c)")>3.24 &&
              !amount(dilute_gas,"O2") && dilute_gas.max_kkt_residual<1e-9,
              "inactive alloy prevented a stable oxide solution");
        if(mode=="Noion") {
            const auto oxidized=run("V=8e8","2,[Ar]=1",",DEL=O,O2,O3,CuO,AgO");
            const auto& gas_and_oxide=direct_state(oxidized.points.at(0));
            check(!amount(gas_and_oxide,"Cu(c)") && amount(gas_and_oxide,"Cu2O(c)")>2e-11 &&
                  std::abs((amount(gas_and_oxide,"Mg")+amount(gas_and_oxide,"Ca"))/
                           amount(gas_and_oxide,"Cu2O(c)")-1)<1e-8,
                  "alloy evaporation lost the trace Cu2O balance");
        }
        if(mode=="Ion") {
            // Include Ar+ once in the gas partition and in the full
            // balance check. O- shares the negative charge with e-.
            for(bool by_volume:{false,true}) {
                const auto charged=run(by_volume ? "V=.1" : "P=.1","2,[Ar]=1",",FIX=+1*Ar-.1");
                const auto& ion=direct_state(charged.points.at(0));
                const double silver=by_volume ? 7.10213375995e-8 : 2.17565368128e-7;
                const double negative_oxygen=by_volume ? 3.88001497432e-15 : 6.79024177552e-15;
                check(amount(ion,"Ar+")==.1 && std::abs(amount(ion,"Ar")-3.149454091712592)<1e-10 &&
                      std::abs(amount(ion,"e-")-.1)<1e-12 && std::abs(ion.charge_residual_mol)<1e-12 &&
                      std::abs(amount(ion,"O-")/negative_oxygen-1)<1e-7 &&
                      std::abs(amount(ion,"Ag")/silver-1)<1e-8,"wrong charged equilibrium above paired solutions");
                check(std::abs(ion.pressure_Pa/(by_volume ? 306338.02572976 : 100000.)-1)<1e-10 &&
                      std::abs(ion.properties.ideal_gas_volume_m3/(by_volume ? .1 : .30633803919404)-1)<1e-10 &&
                      std::abs(ion.properties.enthalpy_J+(by_volume ? 3411414.76172927 : 3411414.72056896))<1e-4 &&
                      std::abs(ion.properties.entropy_J_per_K-(by_volume ? 1739.61496811 : 1770.79239060))<1e-6,
                      "charged vapor pressure or thermodynamic properties");
                // The two positive amounts do not sum exactly to a
                // single double. Preserve both FIX values in either order.
                for(const auto* fix:{",FIX=+1*Ar-.1,+1*Mg-.01",",FIX=+1*Mg-.01,+1*Ar-.1"}) {
                    const auto two=run(by_volume ? "V=.1" : "P=.1","2,[Ar]=1",fix);
                    const auto& state=direct_state(two.points.at(0));
                    check(amount(state,"Ar+")==.1 && amount(state,"Mg+")==.01 &&
                          amount(state,"e-")>0 && std::abs(state.charge_residual_mol)<1e-12 &&
                          state.max_kkt_residual<1e-9,"lost cation in inexact FIX sum");
                }
                // Contributions of Mg and CuO(c) cancel exactly. Neither
                // fixed amount may hide a trace in the remaining feed.
                const auto mixed=run(by_volume ? "V=.1" : "P=.1","2,[Ar]=1",
                                     ",FIX=+1*Ar-.1,Mg-.125,K*CuO-.125");
                const auto& gas=direct_state(mixed.points.at(0));
                double deficit=0,excess=0;
                for(const auto& a:gas.amounts) {
                    if(a.name=="Mg" || a.name=="CuO(c)")continue;
                    const auto& b=find_species(mixed.job.mx_catalog->species,a.name).atoms;
                    const double term=a.moles*(b[*element_index("O")]-b[*element_index("Mg")]-b[*element_index("Ca")]);
                    if(term>0)excess+=term;
                    else deficit-=term;
                }
                check(amount(gas,"Ar+")==.1 && amount(gas,"Mg")==.125 && amount(gas,"CuO(c)")==.125 &&
                      excess>0 && excess<1e-15 && std::abs(deficit/excess-1)<1e-8,
                      "fixed cation and condensed oxide masked a trace imbalance");
            }
            // The first volume estimate may favor Mg(c) although the
            // converged pressure is just below its stability threshold.
            const auto magnesium=run("P=.02059,.02060,.025","2,[Xe]=1",",FIX=K*CuO-.01,+1*Xe-.1","850");
            const auto& absent=direct_state(magnesium.points.at(0));
            const auto& onset=direct_state(magnesium.points.at(1));
            const auto& present=direct_state(magnesium.points.at(2));
            check(!amount(absent,"Mg(c)") && amount(absent,"Mg")>0 &&
                  std::abs(amount(onset,"Mg(c)")-4.84563221e-6)<1e-12 &&
                  std::abs(amount(present,"Mg(c)")-.0017697004893)<1e-10,
                  "missed appearance of magnesium with a prescribed cation");
            for(const auto* phase:{&absent,&onset,&present})
                check(amount(*phase,"Xe+")==.1 && amount(*phase,"CuO(c)")==.01 &&
                      std::abs(phase->charge_residual_mol)<1e-12 && phase->max_kkt_residual<1e-9,
                      "pure oxide and fixed xenon ion changed at magnesium saturation");
        }
        const auto boundary=run("V=.1","2",no_metal);
        const auto& base=direct_state(boundary.points.at(0));
        check(!amount(base,"O") && !amount(base,"O2") && !amount(base,"CuO") &&
              amount(base,"Ag")>7e-8,"one-sided oxide vapor was not reduced");
        if(mode=="Ion")
            check(!amount(base,"O2-") && amount(base,"e-")>0,"ionized oxide reduction lost charge carriers");
        const auto excess=run("V=.1","2.0000000000000004",no_metal);
        check(amount(direct_state(excess.points.at(0)),"O2")>8e-16,"incorrectly removed residual oxygen");
        const auto deficit=run("V=.1","1.9999999999999998",no_metal);
        check(deficit.points.at(0).error.find("DEL")!=std::string::npos,"missing incompatible oxide diagnostic");
        const auto no_oxygen=run("V=.1","2",",DEL=O,O2,O3,CuO,AgO,K*Cu2O,K*CuO,K*Ag2O"+
            std::string(mode=="Ion"?",+1*O,-1*O,+1*O2,-1*O2":""));
        const auto& reverse=direct_state(no_oxygen.points.at(0));
        check(!amount(reverse,"Ca") && !amount(reverse,"Mg") &&
              std::abs(reverse.pressure_Pa/base.pressure_Pa-1)<1e-10,"opposite vapor constraint changed equilibrium");
        if(mode=="Noion") {
            const auto pinned=run("P=.1","2",",FIX=Mg-.125,K*CuO-.125,DEL=Mg2,Ca,Ca2,K*Mg,K*Ca");
            const auto& state=direct_state(pinned.points.at(0));
            check(amount(state,"Mg")==.125 && amount(state,"CuO(c)")==.125 && !amount(state,"CuO") &&
                  !amount(state,"O2") && amount(state,"Ag")>0,"MX reduction changed FIX or lost the vapor");
            const auto free_mg=run("V=.1","2",",DEL=Mg,Mg2,Ca,Ca2");
            const auto& other=direct_state(free_mg.points.at(0));
            check(amount(other,"Mg(c)")>1e-32 && amount(other,"O2")>0,"free solid cannot be omitted from balance");
        }
        if(mode=="Ion")continue;
        // Minimizing the gas partition along the remaining potential
        // gives 0.00652535 Pa. The middle of its feasible interval would
        // predict 0.00652652 Pa and reject the first gas-free point.
        verify(direct_state(run("P=6.526e-9","2").points.at(0)));
        const auto vapor=run("P=5e-9","2");
        const auto& gas=direct_state(vapor.points.at(0));
        check(std::abs(amount(gas,"Ag")-1.432143188)<1e-7 && std::abs(amount(gas,"Cu")-.010628513)<1e-8,
              "closed pair hid a stable vapor");
        const std::string no_gas=",DEL=O,O2,Cu,Cu2,CuO,Ag,AgO,O3,Mg,Mg2,MgO,Ca,Ca2,CaO";
        verify(direct_state(run("P=5e-9","2",no_gas).points.at(0)));
        const auto only_mx=no_gas+",K*CuO,K*Cu2O,K*Ag2O,K*Mg,K*Ca";
        verify(direct_state(run("P=.1","2",only_mx).points.at(0)));
        const auto impossible=run("P=.1","2.0000000000000004",only_mx);
        check(!impossible.points.at(0).error.empty(),"accepted an excess with no phase to absorb it");
    }
}

void check_binary_without_carrier(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(report.job.mx_catalog && state.max_kkt_residual<1e-9 &&
              std::abs(state.charge_residual_mol)<1e-11,"two-element solution failed equilibrium checks");
        return state;
    };
    // The projected excess Cu - 2O changes sign as the vapor grows.
    // Cu2O remains stable on both sides of solution disappearance.
    const std::string copper="T=1200,[Cu]=2,[O]=1,MX1=K*Cu,K*CuO";
    const auto solid=run("<Noion>P=.1,"+copper+";");
    check(solid.properties.ideal_gas_volume_m3==0 && std::abs(amount(solid,"Cu2O(c)")-6.98854019)<1e-8 &&
          amount(solid,"Cu(c)")==0 && amount(solid,"CuO(c)")==0,"missing pure copper oxide");
    const auto vapor=run("<Noion>V=.1,"+copper+";");
    check(std::abs(vapor.pressure_Pa-.007747085418)<1e-10 &&
          std::abs(amount(vapor,"Cu(c)")-2.7168328854e-7)<1e-15 &&
          std::abs(amount(vapor,"CuO(c)")-1.8757891526e-8)<1e-16,"copper vapor projection");
    for(const std::string mode:{"Ion","Noion"}) {
        const auto at=[&](const std::string& v){return run("<"+mode+">V="+v+","+copper+",FIX=Cu-.01;");};
        const auto lower_volume=at(".08593186"),large=at(".08593187");
        check(amount(lower_volume,"Cu(c)")>1e-11 && amount(lower_volume,"CuO(c)")>2e-10 &&
              amount(large,"Cu(c)")==0 && amount(large,"CuO(c)")==0 &&
              amount(large,"Cu2O(c)")>6.98 && amount(large,"Cu")==.01,"copper oxide stability boundary");
    }
    // Two atoms plus the independent FIX coordinate suffice here.
    const std::string oxides="[Fe]=5,[O]=7,MX1=K*Fe3O4,K*Fe2O3,FIX=";
    const auto ion=run("<Ion>V=.1,T=1200,"+oxides+"+1*Fe-.01;");
    check(amount(ion,"Fe+")==.01 && std::abs(ion.pressure_Pa-1995.476783)<1e-4 &&
          std::abs(amount(ion,"Fe3O4(c)")-2.52610155)<1e-7 &&
          std::abs(amount(ion,"Fe2O3(c)")-2.59610095)<1e-7 &&
          amount(ion,"O-")>0 && amount(ion,"O2-")>0 && amount(ion,"e-")<.01,
          "fixed iron cation lost the negative oxygen carriers");
    const auto gas=run("<Noion>V=.1,T=1200,"+oxides+"Fe-.01;");
    check(amount(gas,"Fe")==.01 && std::abs(gas.pressure_Pa-997.74126875)<1e-6 &&
          amount(gas,"Fe(c)")==0 && amount(gas,"FeO(c)")==0 &&
          std::abs(amount(gas,"O2")-5.76702587e-8)<1e-15,"iron oxide vapor equilibrium");
    const auto cold=run("<Noion>P=.1,T=400,"+oxides+"O2-.01;");
    check(amount(cold,"O2")==.01 && std::abs(cold.properties.ideal_gas_volume_m3-.0003325785047)<1e-12 &&
          std::abs(amount(cold,"Fe3O4(c)")-2.59610131159)<1e-9 &&
          std::abs(amount(cold,"Fe2O3(c)")-2.49610131159)<1e-9,
          "pressure balance over cold oxide solution");
}

void check_solution_ion_restarts(const std::filesystem::path& path) {
    for(bool volume:{false,true}) {
        const auto run=[&](const std::string& feed) {
            auto job=parse_dos(std::string("<Ion>")+(volume?"V=.1,":"P=.1,")+feed+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            const auto& state=direct_state(report.points.at(0));
            check(report.job.mx_catalog && state.max_kkt_residual<1e-9 &&
                  std::abs(state.charge_residual_mol)<1e-11 &&
                  (volume?std::abs(state.properties.ideal_gas_volume_m3-.1)<1e-11:state.pressure_Pa==100000.),
                  "projected solution restart failed equilibrium checks");
            return state;
        };
        // At the neutral seed Cl- takes nearly all negative charge.
        // The actual solution has excess chlorine at the rounding scale.
        const auto salt=run("T=400,(40%LiCl),(40%NaCl),(20%Ar),MX1=K*LiCl,K*NaCl,FIX=Ar-.1");
        const auto excess=amount(salt,"Cl-")-amount(salt,"Na")-amount(salt,"Li")-2*amount(salt,"Na2")-
                          2*amount(salt,"LiNa")-2*amount(salt,"Li2");
        check(std::abs(amount(salt,"e-")-4.906508461)<1e-9 &&
              std::abs(excess-std::ldexp(1.,-49))<1e-22 &&
              amount(salt,"LiCl(c)")>9 && amount(salt,"NaCl(c)")>6,
              "free chlorine balance lost in cold chloride solution");
        // Both components are in the span of MgSiO3 and Mg2SiO4.
        // The solution replaces the former, leaving the latter stable.
        const auto silicate=run("T=1700,(40%MgO),(40%SiO2),(20%Ar),MX1=K*MgO,K*SiO2,FIX=Ar-.1");
        check(amount(silicate,"MgSiO3(c)")==0 && std::abs(amount(silicate,"Mg2SiO4(c)")-4.82811)<1e-5 &&
              std::abs(amount(silicate,"MgO(c)")-.268254)<1e-5 && std::abs(amount(silicate,"SiO2(c)")-1.82920)<1e-5,
              "dependent silicate phase did not leave the active set");
        const auto iron=run("T=400,(40%Fe3O4),(40%Fe2O3),(20%Ar),MX1=K*Fe3O4,K*Fe2O3,FIX=+1*Ar-.1");
        check(amount(iron,"Ar+")==.1 && std::abs(amount(iron,"e-")-.1)<1e-12 &&
              std::abs(amount(iron,"Fe3O4(c)")-1.72761848655)<1e-9 &&
              std::abs(amount(iron,"Fe2O3(c)")-2.5048813876)<1e-9,
              "two-element oxide solution lost its independent carrier");
        const auto oxide=run("T=400,(40%MoO2),(40%W1O2),(20%Ar),MX1=K*MoO2,K*W1O2,FIX=Ar-.1");
        check(amount(oxide,"MoO3-")>0 && amount(oxide,"WO3-")>0 &&
              std::abs(amount(oxide,"MoO3-")+amount(oxide,"WO3-")-std::ldexp(1.,-51))<1e-24,
              "trial covariance underflow concealed a resolved ionized gas");
    }
}

void check_solution_without_atomic_gas(const std::filesystem::path& path) {
    for(bool volume:{false,true}) {
        const auto run=[&](const std::string& mode,const std::string& constraint) {
            auto job=parse_dos("<"+mode+">"+(volume?"V=.1,":"P=.1,")+
               "T=600,1100,1700,[K]=1,[Na]=1,[Cl]=2,[Ar]=1,MX1=k*K1Cl,k*NaCl,"+constraint+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.points.size()==3,"expected three salt states in ASTRA.BAS");
            for(const auto& pt:report.points) {
                const auto& state=direct_state(pt);
                check(state.max_kkt_residual<1e-9 &&
                      (volume?std::abs(state.properties.ideal_gas_volume_m3-.1)<1e-11:state.pressure_Pa==100000.),
                      "salt equilibrium without neutral atom failed");
            }
            return report;
        };
        // At 1100 K both chloride activities are their solution mole
        // fractions. Balancing the remaining K, Na and Cl and the charge
        // with those vapor pressures gives these independent values.
        const auto argon=run("Ion","FIX=Ar-.1");
        const auto& a=direct_state(argon.points[1]);
        check(amount(a,"Ar")==.1 && std::abs(amount(a,"Ar+")-5.682283050041)<1e-10 &&
              std::abs(amount(a,"e-")-(volume?5.642237109745:5.553539128671))<1e-9 &&
              std::abs(amount(a,"Cl-")-(volume?.040045940296:.128743921370))<1e-9 &&
              std::abs(amount(a,"NaCl(c)")-(volume?5.749998729341:5.673370033620))<1e-9 &&
              std::abs(a.charge_residual_mol)<1e-11 &&
              (volume?std::abs(a.pressure_Pa-1052302.962873070)<.0002:
                      std::abs(a.properties.ideal_gas_volume_m3-1.06160894783737)<1e-10),
              "remaining Ar must ionize and share its charge between electrons and chloride");
        // At 600 K the nearly stoichiometric neutral solution supplies
        // a vapor seed. The actual Ar+ inventory and fixed K+ must both
        // enter the final ion balance.
        const auto mixed=run("Ion","FIX=Ar-.1,+1*K-.01");
        const auto& ions=direct_state(mixed.points[0]);
        check(amount(ions,"Ar")==.1 && amount(ions,"K+")==.01 &&
              std::abs(amount(ions,"Ar+")-5.682283050041)<1e-10 &&
              std::abs(ions.charge_residual_mol)<1e-11 &&
              amount(ions,"Cl-")>0 && amount(ions,"e-")>0,
              "fixed and forced ions must both enter the salt balance");
        const auto metal=run("Ion","FIX=K-.01");
        const auto& k=direct_state(metal.points[1]);
        check(amount(k,"K")==.01 && std::abs(amount(k,"KCl(c)")-(volume?5.771246396328:5.766780193127))<1e-9 &&
              std::abs(amount(k,"Cl2")-(volume?.0049442666661:.00487252042713))<1e-11 &&
              std::abs(amount(k,"e-")/(volume?1.1110281111e-22:1.3689063193e-21)-1)<1e-7 &&
              std::abs(k.charge_residual_mol)<1e-21 &&
              (volume?std::abs(k.pressure_Pa-530343.230767997)<.0002:
                      std::abs(k.properties.ideal_gas_volume_m3-.53088367614693)<1e-10),
              "prescribed K must leave a chlorine excess and an electroneutral gas");
        for(const auto* mode:{"Noion","Ion"}) {
            const auto salt=run(mode,"FIX=K1Cl-.3");
            const auto& cold=direct_state(salt.points[0]);
            check(amount(cold,"KCl")==.3 && amount(cold,"Cl")>1e-22 && amount(cold,"K")>0 &&
                  amount(cold,"K")<1e-21,"KCl subtraction created an artificial vapor excess");
            const auto excluded=run(mode,"DEL=K");
            check(amount(direct_state(excluded.points[1]),"KCl(c)")>0,"excluded atom removed the salt");
        }
    }
}

void check_single_solution_fixed_ion(const std::filesystem::path& path) {
    for(bool volume:{false,true}) {
        const auto run=[&](const std::string& feed) {
            auto job=parse_dos(std::string("<Ion>")+(volume?"V=.1,":"P=.1,")+feed+",FIX=+1*Ar-.1;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS",
                  "single solution lost the installed catalog");
            for(const auto& pt:report.points) {
                const auto& state=direct_state(pt);
                check(amount(state,"Ar+")==.1 && std::abs(state.charge_residual_mol)<1e-12 &&
                      state.max_kkt_residual<1e-9 &&
                      (volume?std::abs(state.properties.ideal_gas_volume_m3-.1)<1e-11:state.pressure_Pa==100000.),
                      "fixed-ion solution charge, equilibrium or volume");
            }
            return report;
        };
        // At 1100 K the chemical potentials of the neutral gases and
        // both chlorides, together with the charge equation, give:
        const auto salts=run("T=600,1100,1700,[K]=1,[Na]=1,[Cl]=2,[Ar]=1,MX1=k*K1Cl,k*NaCl");
        const auto& ions=direct_state(salts.points.at(1));
        check(std::abs(amount(ions,"e-")-(volume?.094833298090:.088416181160))<1e-10 &&
              std::abs(amount(ions,"Cl-")-(volume?.005166701910:.011583818840))<1e-10 &&
              std::abs(amount(ions,"KCl(c)")-(volume?5.7801471915:5.7742174250))<1e-8 &&
              std::abs(amount(ions,"NaCl(c)")-(volume?5.7774795186:5.7691970196))<1e-8 &&
              std::abs(ions.pressure_Pa-(volume?538584.348449674:100000.))<.0002 &&
              (amount(direct_state(salts.points.at(2)),"NaCl(c)")>0)==volume,
              "halide equilibrium with one solution and fixed argon ion");
        // Stoichiometric spinel consumes almost the entire feed. At
        // 1100 K the small solution uses the Mg-rich root of
        // x(1-x)=exp(g_spinel-g_MgO-g_Al2O3), with energies in RT.
        const auto oxides=run("T=600,1100,1700,[Al]=2,[O]=4,[Mg]=1,[Ar]=1,MX1=k*Al2O3,k*MgO");
        const auto& trace=direct_state(oxides.points.at(1));
        const auto mg=amount(trace,"MgO(c)"),al=amount(trace,"Al2O3(c)");
        check(amount(direct_state(oxides.points.at(0)),"MgO(c)")>0 &&
              std::abs(amount(trace,"MgAl2O4(c)")-5.488062268169)<1e-9 &&
              std::abs(mg/(volume?1.82724314e-14:1.16699470e-14)-1)<1e-7 &&
              std::abs(mg/(mg+al)-.94006229035)<1e-9 &&
              (amount(direct_state(oxides.points.at(2)),"MgO(c)")>0)==volume,
              "lost trace of oxide solution near spinel");
        // Removing 0.3 mol of MgO cannot affect O-Mg-Ca. Separately
        // rounded balances would swamp the entire atomic vapor here.
        const auto pinned=run("T=600,850,1100,[Mg]=1,[Ca]=1,[O]=2,[Ar]=1,MX1=k*MgO,k*CaO,FIX=MgO-.3");
        for(const auto& pt:pinned.points) {
            const auto& ions=direct_state(pt);
            double excess=0,deficit=0;
            for(const auto& item:ions.amounts) {
                const auto& a=find_species(pinned.job.mx_catalog->species,item.name).atoms;
                const auto term=item.moles*(a[*element_index("O")]-a[*element_index("Mg")]-a[*element_index("Ca")]);
                if(term>0)excess+=term;
                else deficit-=term;
            }
            check(amount(ions,"MgO")==.3 && amount(ions,"O-")>0 &&
                  std::abs(deficit/excess-1)<1e-9,"lost oxygen trace after fixing MgO");
        }
        if(volume) {
            // A trial pressure is too close to saturation. The final
            // pressure and both liquid amounts are well resolved.
            const auto edge=run("T=2467.1219358,[Li]=1,[Na]=1,[Cl]=2,[Ar]=1,MX1=k*LiCl,k*NaCl");
            const auto& state=direct_state(edge.points.at(0));
            check(std::abs(state.pressure_Pa-3969145.544240)<.001 &&
                  std::abs(amount(state,"LiCl(c)")-2.44081671e-7)<2e-9 &&
                  std::abs(amount(state,"NaCl(c)")-3.41118929e-7)<2e-9,
                  "lost solution during pressure refinement near evaporation");
        }
    }
}

void check_paired_salt_solutions(const std::filesystem::path& path) {
    // Independent chemical-potential calculation at 1100 K. For X=F,Cl
    // eliminate lambda_X using sum_M exp(lambda_M+lambda_X-g_MX)=1.
    // The remaining gas balances determine even the small free atoms.
    for(const std::string mode:{"Noion","Ion"})for(bool volume:{false,true}) {
        const auto run=[&](const std::string& feed) {
            auto job=parse_dos("<"+mode+">"+(volume?"V=.1,":"P=.1,")+feed);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS",
                  "paired solutions lost the installed catalog");
            return report;
        };
        const auto salts=run("T=600,850,1100,[K]=1,[Na]=1,[Cl]=1,[F]=1,[Ar]=1,"
                             "MX1=k*K1F,k*NaF,MX2=k*K1Cl,k*NaCl;");
        check(salts.points.size()==3,"missing paired solution point");
        for(const auto& pt:salts.points) {
            const auto& state=direct_state(pt);
            double excess=0,deficit=0;
            for(const auto& a:state.amounts) {
                const auto& atoms=find_species(salts.job.mx_catalog->species,a.name).atoms;
                const double term=a.moles*(atoms[*element_index("K")]+atoms[*element_index("Na")]-
                                            atoms[*element_index("F")]-atoms[*element_index("Cl")]);
                if(term>0)excess+=term;
                else deficit-=term;
                const bool fluoride=a.name=="KF(c)" || a.name=="NaF(c)";
                const bool chloride=a.name=="KCl(c)" || a.name=="NaCl(c)";
                check(a.solution_group==(fluoride?1:chloride?2:0),"paired solution group changed");
            }
            check(excess>0 && std::abs(deficit/excess-1)<1e-9 &&
                  state.max_kkt_residual<=1e-9 && state.ionized==(mode=="Ion"),
                  "salt vapor trace or equilibrium residual");
        }
        const auto& state=direct_state(salts.points.back());
        check(std::abs(state.pressure_Pa-(volume?584616.7910093:100000.))<.0002 &&
              std::abs(state.properties.ideal_gas_volume_m3-(volume?.1:.58542682152149))<1e-9 &&
              std::abs(amount(state,"KF(c)")-(volume?1.1852990053:1.1844081269))<1e-8 &&
              std::abs(amount(state,"NaF(c)")-(volume?5.2046575348:5.2039408202))<1e-8 &&
              std::abs(amount(state,"KCl(c)")-(volume?5.2029362330:5.1938653724))<1e-8 &&
              std::abs(amount(state,"NaCl(c)")-(volume?1.1852069404:1.1838675130))<1e-8,
              "halide solution equilibrium");
        if(mode=="Noion")
            check(std::abs(amount(state,"K")/(volume?4.42269016e-10:2.58865010e-9)-1)<1e-8 &&
                  std::abs(amount(state,"Cl")/(volume?8.14811388e-10:4.77052289e-9)-1)<1e-8,
                  "lost atomic vapor over two salts");
        if(mode=="Ion") {
            // With fixed Ar+ the free gas has a net negative charge.
            // Independent halide activities and the charge equation give
            // both anions. Dropping even F- violates charge tolerance.
            const auto pinned=run("T=600,850,1100,[K]=1,[Na]=1,[Cl]=1,[F]=1,[Ar]=1,"
                                  "MX1=k*K1F,k*NaF,MX2=k*K1Cl,k*NaCl,FIX=+1*Ar-.1;");
            check(pinned.points.size()==3,"missing fixed-ion salt point");
            for(const auto& pt:pinned.points) {
                const auto& ions=direct_state(pt);
                check(amount(ions,"Ar+")==.1 && amount(ions,"F-")>0 &&
                      std::abs(ions.charge_residual_mol)<1e-12 && ions.max_kkt_residual<1e-9,
                      "invalid charge over two salt solutions");
            }
            const auto& ions=direct_state(pinned.points.back());
            check(std::abs(amount(ions,"e-")-(volume?.095851117036:.090182175086))<1e-10 &&
                  std::abs(amount(ions,"Cl-")-(volume?.0041488672067:.0098177876232))<1e-10 &&
                  std::abs(amount(ions,"F-")/(volume?1.57569280e-8:3.72908603e-8)-1)<1e-7 &&
                  std::abs(amount(ions,"KF(c)")-(volume?1.1858636411:1.1857240953))<1e-8 &&
                  std::abs(amount(ions,"KCl(c)")-(volume?5.2001210532:5.1870114980))<1e-8 &&
                  std::abs(ions.pressure_Pa-(volume?594142.01527352:100000.))<.0002 &&
                  std::abs(ions.properties.ideal_gas_volume_m3-(volume?.1:.59548748793645))<1e-9,
                  "fixed ion halide partition");
            // FIX of neutral K removes the atomic partial pressure
            // needed for its starting potential. The molecular gases
            // must still participate in the free material balances.
            for(const auto* extra:{"K-.01","+1*Na-.1"}) {
                const auto mixed=run("T=600,1100,[K]=1,[Na]=1,[Cl]=1,[F]=1,[Ar]=1,"
                    "MX1=k*K1F,k*NaF,MX2=k*K1Cl,k*NaCl,FIX=+1*Ar-.1,"+std::string(extra)+";");
                check(mixed.points.size()==2,"missing mixed FIX temperature");
                for(const auto& pt:mixed.points) {
                    const auto& gas=direct_state(pt);
                    check(amount(gas,"Ar+")==.1 && amount(gas,"KCl")>0 &&
                          (extra[0]=='K' ? amount(gas,"K")==.01 : amount(gas,"Na+")==.1) &&
                          std::abs(gas.charge_residual_mol)<1e-12 && gas.max_kkt_residual<1e-9,
                          "fixed gases changed in the molecular start");
                }
            }
        }
        // Removing the metal halide gases lets the ordinary Newton
        // start meet bulk tolerances with a spurious trace composition.
        const auto restricted=run("T=850,[K]=1,[Na]=1,[Cl]=1,[F]=1,[Ar]=1,"
            "MX1=k*K1F,k*NaF,MX2=k*K1Cl,k*NaCl,DEL=NaF,Na2F2,Na3F3,NaCl,Na2Cl2,Na3Cl3,"
            "Na2F1Cl,K1F,K2F2,K1Cl,K2Cl2,K2F1Cl,NaK1F2,NaK1Cl2,NaK1F1Cl;");
        const auto& vapor=direct_state(restricted.points.at(0));
        check(std::abs(amount(vapor,"K")/(volume?2.4210054e-14:1.0933754e-13)-1)<1e-6 &&
              std::abs(amount(vapor,"Cl")/(volume?3.8694382e-14:1.7475171e-13)-1)<1e-6,
              "bulk solution hid the metal or halogen vapor excess");
        // At 600 K both oxide activities are far from the pure-phase
        // seed. The excess Mn in the solution accounts for the oxygen
        // bound in Fe2O3. Subtracting bulk amounts would lose precision.
        const auto oxide=run("T=600,850,[Si]=1,[O]=3,[Fe]=2,[Mn]=1,[Ni]=1,[Ar]=4,"
                             "MX1=k*SiO2,k*Fe2O3,MX2=k*Mn,k*Fe,k*Ni;");
        const auto& cold=direct_state(oxide.points.at(0));
        check(std::abs(amount(cold,"Mn(c)")/amount(cold,"Fe2O3(c)")-3)<1e-6 &&
              std::abs(amount(cold,"Mn(c)")-7.65e-8)<1e-10 &&
              std::abs(amount(direct_state(oxide.points.at(1)),"Fe2O3(c)")-3.691e-6)<6e-8,
              "metal and oxide solutions failed at low temperature");
        // DOSBox at 600 K and 1400 K. The active nickel aluminide changes
        // while the same two solutions remain present.
        const auto al=run("T=600,1400,[Si]=1,[O]=3,[Fe]=2,[Mn]=1,[Ni]=1,[Ar]=4,[Al]=2,"
                          "MX1=k*Al2O3,k*SiO2,MX2=k*Mn,k*Fe,k*Ni;");
        const auto& low=direct_state(al.points.at(0));
        const auto& high=direct_state(al.points.at(1));
        check(std::abs(amount(low,"Ni(c)")-1.80295)<.00015 &&
              std::abs(amount(low,"SiO2(c)")-.0345391)<.00001 &&
              amount(low,"Ni3Al(c)")>.046 && !amount(low,"NiAl(c)") &&
              amount(high,"NiAl(c)")>.057 && !amount(high,"Ni3Al(c)") &&
              std::abs(amount(high,"SiO2(c)")-.0429055)<.00001,"oxide solution changed the alloy split");
        const auto alloy=run("T=1100,[Fe]=1,[Ni]=1,[K]=1,[Na]=1,[Ar]=1,[Cl]=2,"
                             "MX2=k*K1Cl,k*NaCl,MX1=k*Fe,k*Ni;");
        const auto& mixed=direct_state(alloy.points.at(0));
        check(std::abs(amount(mixed,"Fe(c)")-(volume?3.4784971256:3.4784970385))<1e-8 &&
              std::abs(amount(mixed,"KCl(c)")-(volume?3.4774596900:3.4751927304))<1e-8,
              "alloy and chloride solution equilibrium");
    }
}

void check_compound_coexistence(const std::filesystem::path& path) {
    // At equilibrium with spinel the two activities obey
    // x(1-x)=exp((g_spinel-g_alumina-g_magnesia)/RT).
    const double fractions[]={.000598693915,.006422886552,.026793255756,
                              .075589619437,.109049622376,.160497201113};
    const double spinel[]={3.91946,3.884,3.75313,3.38857,3.08599,2.50440};
    for(const std::string mode:{"Noion","Ion"})for(bool volume:{false,true})for(bool reverse:{false,true}) {
        const auto run=[&](const std::string& feed) {
            auto job=parse_dos("<"+mode+">"+(volume?"V=.1,":"P=.1,")+"T=400,600,850,1200,1400,1700,"+feed);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return execute_dos(job,{},nasa_species());
        };
        const auto report=run(reverse?"(40%MgO),(40%Al2O3),(20%Ar),MX2=K*MgO,K*Al2O3;":
                                     "(40%Al2O3),(40%MgO),(20%Ar),MX1=K*Al2O3,K*MgO;");
        check(report.job.mx_catalog && report.points.size()==6,"MX spinel catalog or grid");
        for(size_t i=0;i<6;++i) {
            const auto& state=direct_state(report.points.at(i));
            const double a=amount(state,"Al2O3(c)"),b=amount(state,"MgO(c)");
            check(std::abs(a/(a+b)-fractions[i])<1e-10 &&
                  std::abs(amount(state,"MgAl2O4(c)")-spinel[i])<.0002 &&
                  state.max_kkt_residual<=1e-9 && state.ionized==(mode=="Ion"),"MX spinel phase split");
            const auto& props=state.properties;
            double h=0,s=0,cp=0;
            ElementVector atoms{};
            for(const auto& item:state.amounts) {
                const auto& row=find_species(report.job.mx_catalog->species,item.name);
                const bool member=item.name=="Al2O3(c)" || item.name=="MgO(c)";
                check(item.solution_group==(member?(reverse?2:1):0),"MX spinel group mapping");
                if(!item.moles)continue;
                for(size_t e=0;e<element_count;++e)atoms[e]+=row.atoms[e]*item.moles;
                const auto q=nasa_properties(row,state.temperature_K);
                double log_activity=0;
                if(member)log_activity=std::log(item.moles/(a+b));
                else if(!item.condensed)log_activity=std::log(item.moles)+
                    std::log(gas_constant*state.temperature_K/(props.ideal_gas_volume_m3*standard_pressure));
                h+=item.moles*q.h_J_mol;
                s+=item.moles*(q.s_J_mol_K-gas_constant*log_activity);
                cp+=item.moles*q.cp_J_mol_K;
            }
            for(size_t e=0;e<element_count;++e)
                check(std::abs(atoms[e]-report.job.elements[e])<1e-9,"MX spinel element balance");
            check(std::abs(h-props.enthalpy_J)<1e-5 && std::abs(s-props.entropy_J_per_K)<1e-8 &&
                  std::abs(cp-props.frozen_heat_capacity_J_per_K)<1e-8 &&
                  std::abs(h-state.temperature_K*s-props.gibbs_energy_J)<1e-5,"MX spinel properties");
        }
    }
    // The Mg2SiO4 column consumes two MgO per SiO2. At 400 K
    // both silicates are stable and the solution disappears.
    for(const std::string mode:{"Noion","Ion"})for(bool volume:{false,true}) {
        auto job=parse_dos("<"+mode+">"+(volume?"V=.1":"P=.1")+
            ",T=400,1700,(40%MgO),(40%SiO2),(20%Ar),MX1=K*MgO,K*SiO2;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& cold=direct_state(report.points.at(0));
        const auto& hot=direct_state(report.points.at(1));
        check(amount(cold,"MgO(c)")==0 && amount(cold,"SiO2(c)")==0 &&
              std::abs(amount(cold,"MgSiO3(c)")-3.39004)<.0002 &&
              std::abs(amount(cold,"Mg2SiO4(c)")-3.26722)<.0002,"MX competing silicates");
        check(std::abs(amount(hot,"MgO(c)")-.268262)<.0002 &&
              std::abs(amount(hot,"SiO2(c)")-1.82915)<.0002 &&
              std::abs(amount(hot,"Mg2SiO4(c)")-4.82811)<.0002 && amount(hot,"MgSiO3(c)")==0,
              "MX 2:1 silicate split");
    }
}

void check_compound_activities(const std::filesystem::path& path) {
    // The neutral start supplies only the ratio. Both inverse modes
    // must recompute even very small charges on every accepted probe.
    for(const std::string target:{"U=-8990.5581359988246","S=2.6433949122086675"}) {
        auto job=parse_dos("<Ion>V=.1,"+target+",(40%Na2C1O3),(40%MgC1O3),(20%Ar),MX1=K*Na2C1O3,K*MgC1O3;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions opts;
        opts.t_min=599.9;
        opts.t_max=600.1;
        opts.temperature_bounds_explicit=true;
        const auto report=execute_dos(job,opts,nasa_species());
        const auto& point=report.points.at(0);
        const auto& state=job.uv?point.uv_result.value().tv_result:point.vs_result.value().tv_result;
        check(state.ionized && std::abs(state.temperature_K-600)<1e-5 &&
              std::abs(amount(state,"MgCO3(c)")-2.88968973)<1e-6 &&
              std::abs(amount(state,"MgO(c)")-1.85448650)<1e-6 &&
              std::abs(amount(state,"Na+")/1.638435297e-34-1)<1e-5 &&
              std::abs(amount(state,"e-")/amount(state,"Na+")-1)<1e-9,
              "MX neutral start replaced the final ion equilibrium");
    }
    // At low temperature two bulk carbonates leave vapor balances far
    // below the scale of their amounts. Check the original properties
    // independently to catch missing or double-counted mixing entropy.
    for(const std::string mode:{"Noion","Ion"})for(bool volume:{false,true}) {
        const auto run=[&](const std::string& tail) {
            auto job=parse_dos("<"+mode+">"+(volume?"V=.1,":"P=.1,")+tail);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return execute_dos(job,{},nasa_species());
        };
        const auto report=run("T=400,600,(40%Na2C1O3),(40%K2C1O3),(20%Ar),MX2=K*Na2C1O3,K*K2C1O3;");
        check(report.job.mx_catalog && report.points.size()==2,"MX carbonate catalog");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            const auto& props=state.properties;
            const double na=amount(state,"Na2CO3(c)"),k=amount(state,"K2CO3(c)");
            check(std::abs(na-3.77399)<.0001 && std::abs(k-2.89425)<.0001 &&
                  state.max_kkt_residual<1e-9 && state.ionized==(mode=="Ion"),"MX carbonate partition");
            double h=0,s=0;
            for(const auto& a:state.amounts) {
                const bool member=a.name=="Na2CO3(c)" || a.name=="K2CO3(c)";
                check(a.solution_group==(member?2:0),"MX carbonate phase index");
                if(!a.moles)continue;
                const auto& row=find_species(report.job.mx_catalog->species,a.name);
                const auto q=nasa_properties(row,state.temperature_K);
                double log_activity=0;
                if(member)log_activity=std::log(a.moles/(na+k));
                else if(!a.condensed)log_activity=std::log(a.moles)+
                    std::log(gas_constant*state.temperature_K/(props.ideal_gas_volume_m3*standard_pressure));
                h+=a.moles*q.h_J_mol;
                s+=a.moles*(q.s_J_mol_K-gas_constant*log_activity);
            }
            check(std::abs(h-props.enthalpy_J)<1e-5 && std::abs(s-props.entropy_J_per_K)<1e-8 &&
                  std::abs(h-state.temperature_K*s-props.gibbs_energy_J)<1e-5,"MX carbonate mixing properties");
        }
        const auto sulfates=run("T=400,(40%BeS1O4),(40%BaS1O4),(20%Ar),MX1=K*BeS1O4,K*BaS1O4;");
        const auto& point=sulfates.points.at(0);
        const auto& state=direct_state(point);
        check(amount(state,"BeSO4(c)")>3.8 && amount(state,"BaSO4(c)")>1.7 && warned(point,"S8") &&
              std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.trace && a.name=="S8";}),
              "MX sulfate gas trace");
        if(volume) {
            const auto nitrates=run("T=1700,(40%LiN1O3),(40%NaN1O3),(20%Ar),MX1=K*LiN1O3,K*NaN1O3;");
            const auto& vapor=direct_state(nitrates.points.at(0));
            check(amount(vapor,"LiNO3(c)")==0 && amount(vapor,"NaNO3(c)")==0 &&
                  amount(vapor,"Li2O(c)")>2.8 && amount(vapor,"NaO2(c)")>4.,
                  "MX missing inactive nitrates or competing oxides");
        }
    }
}

void check_compound_solutions(const std::filesystem::path& path) {
    // Independent DOSBox runs. PrM prints amounts for members of MX1.
    struct Pair { std::string axis,x,y; int t; double n1,n2; };
    const Pair pairs[]{
        {"P=.1","LiCl","NaCl",700,9.4353,6.8443},
        {"P=.1","LiCl","NaCl",1350,9.04933,6.65788},
        {"V=.1","LiCl","NaCl",1350,9.37101,6.81354},
        {"P=.1","CuO","Al2O3",1200,5.02103,3.92306},
        {"V=.1","CaCl2","MgCl2",1300,3.60402,4.18843}
    };
    for(const auto& [axis,x,y,t,n1,n2]:pairs) {
        auto job=parse_dos("<Noion>"+axis+",T="+std::to_string(t)+",(40%"+x+"),(40%"+y+
                           "),(20%Ar),MX1=k*"+x+",k*"+y+";");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& point=report.points.at(0);
        const auto& state=direct_state(point);
        check(report.job.mx_catalog && !point.astra_intervals.empty() && state.max_kkt_residual<1e-8 &&
              std::count_if(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.solution_group==1;})==2 &&
              std::abs(amount(state,x+"(c)")-n1)<.001 && std::abs(amount(state,y+"(c)")-n2)<.001,
              "MX salt or oxide solution differs from DOSBox");
    }
}

void check_metal_mx_ranges() {
    struct Reference { std::string symbol; double melting,lo=300,hi=6000; };
    const Reference metals[]{
        {"Ag",1235.08},{"Mn",1519.},{"Fe",1809.},{"Ni",1728.},{"Cu",1358.},
        {"Al",933.61},{"Cr",2130.},{"Ti",1944.},{"Co",1768.},{"Nb",2750.},
        {"Si",1690.,298.15},{"Ca",1115.,298.15},{"Li",453.69,298.15},
        {"Pb",600.65,300.,3600.},{"Rb",312.47,100.,2100.},{"Ba",1000.,80.}
    };
    for(const auto& [symbol,melting,minimum,maximum]:metals) {
        auto job=parse_dos("<Noion>P=.1,I=100,["+symbol+"]=1,[Ar]=1,MX1=K*"+symbol+";");
        auto catalog=std::make_shared<DosMxCatalog>();
        catalog->species={{symbol+"(c)",inputs({symbol}),true,{{50,6500,{}}},false,0,""}};
        job.mx_catalog=catalog;
        const auto covered=[&](double lo,double hi) {
            DosOptions opts;
            opts.t_min=lo;
            opts.t_max=hi;
            return mx_catalog_gap(job,opts,{{job.elements},{}},nullptr).empty();
        };
        check(covered(minimum,melting-.001) && covered(melting+.001,maximum),"MX lost verified metal phases");
        check(!covered(minimum-1,minimum+1) && !covered(melting-1,melting) && !covered(melting,melting+1) &&
              !covered(melting-1,melting+1) && !covered(maximum-1,maximum+1),"MX ambiguous metal phase accepted");
        catalog->species.front().intervals.front().maximum_K=melting+10;
        check(!covered(melting+1,melting+11),"MX phase reference extended BAS coverage");
    }
    check(std::none_of(nasa_species().begin(),nasa_species().end(),[](const auto& sp){
        return sp.name=="Ag(cr)" || sp.name=="Ag(L)";
    }),"MX Ag phase reference leaked into NASA products");
}

void check_metal_solutions(const std::filesystem::path& path) {
    // Independent DOSBox runs at 0.1 MPa. Match condensed amounts,
    // including pairs absent from the embedded thermodynamic subset.
    struct Pair { std::string left,right; int temperature; double n1,n2; };
    const Pair pairs[]{
        {"Co","Ni",2300,6.3328,6.33106},{"Ti","Cr",2400,7.14799,6.9956},
        {"Al","Zn",1100,7.55803,5.8292},{"Li","Ca",1500,8.31471,10.121}
    };
    for(const auto& [x,y,t,n1,n2]:pairs) {
        auto job=parse_dos("<Noion>P=.1,T="+std::to_string(t)+",["+x+"]=1,["+y+"]=1,[Ar]=1,MX1=k*"+x+",k*"+y+";");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(report.job.mx_catalog && state.max_kkt_residual<1e-8 &&
              std::abs(amount(state,x+"(c)")-n1)<.002 && std::abs(amount(state,y+"(c)")-n2)<.002,
              "MX solid/liquid reference or binary amount differs from DOSBox");
    }
    // Mn/Fe/Ni is the three-member MX2 example in the ASTRA manual.
    // DOSBox prints the mole fraction of an MX2 component with PrM.
    for(const std::string mode:{"Noion","Ion"})for(bool volume:{false,true})for(bool copper:{false,true}) {
        const std::string metal=copper?"Cu":"Mn";
        auto job=parse_dos("<"+mode+"<PrM>"+(volume?"V=.1":"P=.1")+",T=1200,2000,2300,"
            "[Fe]=1,[Ni]=1,["+metal+"]=1,[Ar]=1,MX2=k*"+metal+",k*Fe,k*Ni;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.points.size()==3,"MX missing metal series");
        const double fraction[]={.333333,copper?(volume?.333294:.333033):(volume?.332146:.323628),
                                  copper?(volume?.332970:.330097):(volume?.327260:.270417)};
        for(size_t i=0;i<3;++i) {
            const auto& p=report.points[i];
            const auto& state=direct_state(p);
            double total=0;
            for(const auto& a:state.amounts) {
                if(a.condensed)check(a.solution_group==2,"MX metal assigned to wrong solution");
                if(a.solution_group==2)total+=a.moles;
            }
            const auto component=metal+"(c)";
            const bool bas=mode=="Ion" ?
                std::any_of(p.ion_species_sources.begin(),p.ion_species_sources.end(),[&](const auto& source){
                    return source.species==component && source.source=="ASTRA.BAS";
                }) :
                std::any_of(p.astra_intervals.begin(),p.astra_intervals.end(),[&](const auto& source){
                    return source.species==component && source.active;
                });
            check(bas && state.ionized==(mode=="Ion") && state.max_kkt_residual<1e-8 &&
                  total>0 && std::abs(amount(state,component)/total-fraction[i])<3e-6,
                  "MX metal phase, catalog or mole fraction differs from DOSBox");
        }
    }
}

void check_silver_solution(const std::filesystem::path& path) {
    auto job=parse_dos("<Noion<PrFull>P=.00576435791868,T=600,850,1000,1200,1400,1450,1600,1800,1899,"
                       "[Ag]=1,[Ar]=1,MX1=K*Ag;");
    apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
    const auto report=execute_dos(job,{},nasa_species());
    check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS" &&
          report.status=="partial" && report.points.size()==9,"MX Ag series lost BAS");
    // DOSBox prints rounded amounts. Near the disappearance of Ag(c)
    // at 1899 K the vapor difference is about 0.00108 mol/kg.
    const double temperatures[]{600,850,1000,1200,1400,1450,1600,1800,1899};
    const double vapor[]{1.07e-16,1.840e-9,7.154e-7,.0001936,.0090474,.0198448,.156969,1.70102,6.65107};
    for(size_t i=0;i<report.points.size();++i) {
        const auto& point=report.points[i];
        const auto& state=direct_state(point);
        check(state.temperature_K==temperatures[i] && state.max_kkt_residual<=1e-8,"MX silver state");
        std::map<std::string,double> n;
        for(const auto& a:state.amounts) {
            check(a.solution_group==(a.name=="Ag(c)"?1:0),"MX Ag phase mapping");
            n[a.name]=a.moles;
        }
        check(n.size()==3 && n.at("Ag(c)")>0 && std::abs(n.at("Ag")/vapor[i]-1)<.003 &&
              std::abs(n.at("Ag")-vapor[i])<.0011,"MX Ag vapor disagrees with DOSBox");
        check(std::abs(n.at("Ag")+n.at("Ag(c)")-n.at("Ar"))<1e-8 &&
              std::abs(n.at("Ar")-6.76517)<.00002,"MX Ag or Ar balance");
        check(std::any_of(point.astra_intervals.begin(),point.astra_intervals.end(),
              [](const auto& row){return row.species=="Ag(c)" && row.active;}),"MX Ag properties source");
    }
}

void check_silicon_mx_ranges() {
    auto job=parse_dos("<Noion>P=.1,I=0,[Si]=2,[O]=1,MX1=K*Si,K*Si1O2;");
    auto catalog=std::make_shared<DosMxCatalog>();
    catalog->species={
        {"Si(c)",inputs({"Si"}),true,{{200,2500,{}}},false,0,""},
        {"SiO2(c)",inputs({"Si","O","O"}),true,{{200,2500,{}}},false,0,""}};
    job.mx_catalog=catalog;
    const auto covered=[&](double lo,double hi) {
        DosOptions opts;
        opts.t_min=lo;
        opts.t_max=hi;
        return mx_catalog_gap(job,opts,{{job.elements},{}},nullptr).empty();
    };
    check(covered(300,1500) && covered(1000,1500),"MX lost solid silicon or silica at a solid transition");
    check(!covered(299,300) && !covered(1500,1690) && !covered(1690,1750) &&
          !covered(1900,1996) && !covered(1996,2100),"MX accepted missing or ambiguous silicon phase data");
    check(covered(2000,2100),"MX lost the existing liquid silicon phases");
    const auto resolve=[&](double t) {
        return resolve_dos_mixtures(job,t,job.elements,{},catalog->species);
    };
    for(double t:{848.,1199.,1200.,1201.,2000.})
        check(resolve(t).source_to_catalog.size()==2,"MX failed to identify two matching phases");
    for(double t:{299.,1690.,1800.,1996.}) {
        bool rejected=false;
        try {(void)resolve(t);}catch(const std::runtime_error&){rejected=true;}
        check(rejected,"MX accepted unknown, ambiguous or mixed solid and liquid states");
    }
    check(std::none_of(nasa_species().begin(),nasa_species().end(),[](const auto& s) {
        return s.name=="Si(cr)" || s.name=="SiO2(a-qz)" || s.name=="SiO2(b-qz)" || s.name=="SiO2(b-crt)";
    }),"MX phase metadata changed the NASA product catalog");
}

void check_silicon_solution(const std::filesystem::path& path) {
    // At 1690 K the Si reference has both phases. Only this point needs
    // NASA, which has no SiO2 fit there. Neither solid/solid join is lost.
    const auto run=[&](const std::string& axis) {
        auto job=parse_dos("<Noion>V=.01,T="+axis+",[Si]=2,[O]=1,MX1=K*Si,K*SiO2;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    // When every state falls back, the phase responsible for that
    // decision can differ by temperature even in a single composition.
    for(const bool reversed:{false,true}) {
        const auto all=run(reversed?"1996,1690":"1690,1996");
        check(!all.job.mx_catalog && all.points.size()==2 && all.status=="partial",
              "MX all-NASA fallback should preserve the series");
        const auto& silicon=all.points[reversed?1:0];
        const auto& silica=all.points[reversed?0:1];
        check(!silicon.error.empty() && silica.output &&
              warned(silicon,"K*Si ") && !warned(silicon,"K*SiO2") &&
              warned(silica,"K*SiO2") && !warned(silica,"K*Si ") &&
              warned(silicon,"NASA") && warned(silica,"NASA"),
              "MX all-NASA series attributed another point's phase gap");
    }
    const auto mixed=run("848,1200,1690");
    check(mixed.job.mx_catalog && mixed.points.size()==3 && mixed.status=="partial",
          "MX silicon transition displaced the entire BAS series");
    for(size_t i=0;i<3;++i) {
        const auto single=run(i==0?"848":i==1?"1200":"1690");
        const auto& expected=single.points.at(0);
        const auto& point=mixed.points[i];
        check(!point.skipped && point.candidates==expected.candidates,"MX silicon series changed standalone candidates");
        if(i==2) {
            check(point.catalog==DosPoint::Catalog::nasa && warned(point,"NASA") &&
                  point.astra_intervals.empty() && !point.output && !expected.output &&
                  !expected.error.empty() && point.error==expected.error,"MX ambiguous Si point lost NASA failure");
            continue;
        }
        const auto& state=direct_state(point);
        const auto& reference=direct_state(expected);
        check(point.catalog==DosPoint::Catalog::bas && !warned(point,"NASA") && !point.astra_intervals.empty() &&
              state.temperature_K==(i==0?848:1200) && state.pressure_Pa==reference.pressure_Pa &&
              state.properties.enthalpy_J==reference.properties.enthalpy_J && state.amounts.size()==reference.amounts.size(),
              "MX solid join differs from standalone BAS result");
        for(size_t j=0;j<state.amounts.size();++j) {
            const auto& actual=state.amounts[j];
            const auto& wanted=reference.amounts[j];
            check(actual.name==wanted.name && actual.solution_group==wanted.solution_group && actual.moles==wanted.moles,
                  "MX silicon fallback affected neighboring product or phase");
        }
    }
    const double temperatures[]{1000,1200,1300,1400,1500};
    for(bool ion:{false,true})for(const std::string volume:{".01",".000001",".1"}) {
        auto job=parse_dos(std::string(ion?"<Ion<PrFull>":"<Noion<PrFull>")+"V="+volume+
                           ",T=1000,1200,1300,1400,1500,[Si]=2,[O]=1,MX1=K*Si,K*Si1O2;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS" &&
              report.status=="partial" && report.points.size()==5,"MX silicon series lost BAS");
        for(size_t i=0;i<5;++i) {
            const auto& point=report.points[i];
            const auto& state=direct_state(point);
            check(state.temperature_K==temperatures[i] && state.ideal_solution_model &&
                  state.ionized==ion && state.max_kkt_residual<=1e-8,"MX silicon equilibrium");
            double gas=0,positive=0,negative=0;
            std::map<std::string,double> solids;
            for(const auto& a:state.amounts) {
                if(!a.condensed)gas+=a.moles;
                if(a.charge>0)positive+=a.charge*a.moles;
                if(a.charge<0)negative-=a.charge*a.moles;
                if(a.solution_group) {
                    check(a.solution_group==1 && a.condensed && a.moles>0,"invalid MX silicon component");
                    solids[a.name]=a.moles;
                }
            }
            check(solids.size()==2 && solids.count("Si(c)") && solids.count("SiO2(c)"),
                  "missing MX silicon or silica");
            for(const auto& item:solids) {
                const bool from_bas=ion ?
                    std::any_of(point.ion_species_sources.begin(),point.ion_species_sources.end(),
                        [&](const auto& row){return row.species==item.first && row.source=="ASTRA.BAS";}) :
                    std::any_of(point.astra_intervals.begin(),point.astra_intervals.end(),
                        [&](const auto& row){return row.species==item.first && row.active;});
                check(from_bas,"MX silicon property source changed");
            }
            if(i==0 && volume==".01")
                check(std::abs(solids.at("Si(c)")-20.784144)<1e-6 &&
                      std::abs(solids.at("SiO2(c)")-6.928048)<1e-6,"MX silicon amounts at 1000 K");
            check(gas>0 && std::abs(state.properties.ideal_gas_volume_m3/job.volume_m3_kg-1)<1e-10 &&
                  std::abs(gas*gas_constant*state.temperature_K/(job.volume_m3_kg*state.pressure_Pa)-1)<1e-10,
                  "MX silicon vapor pressure");
            if(ion)check(positive>0 && std::abs(negative/positive-1)<1e-9,"MX silicon charge");
            for(double residual:state.element_residuals_mol)
                check(std::abs(residual)<1e-8,"MX silicon element balance");
        }
    }
}

void check_fluoride_solutions(const std::filesystem::path& path) {
    const auto f=*element_index("F"),na=*element_index("Na"),k=*element_index("K"),mg=*element_index("Mg");
    // Independent BAS equilibrium with both solution activities and the
    // signed F - Na - K - 2 Mg balance. For undiluted NaF/MgF2 the excess
    // is one half-ulp of the total F inventory, even though F-(Na+2 Mg)
    // rounds to zero. At fixed pressure this is the only source of gas.
    struct Case {
        const char* input;
        const char* second;
        double pressure,naf,other,excess;
    };
    const Case cases[]{
        {"P=.2,T=1300,(50%Na1F),(50%K1F),MX1=K*Na1F,K*K1F;","KF(c)",
         2e5,11.90811511657,8.60634033361,0},
        {"P=.2,T=1300,(45%Na1F),(45%K1F),(10%Ar),MX1=K*Na1F,K*K1F;","KF(c)",
         2e5,10.71582335524,7.74027187598,-0x1p-50},
        {"P=.2,T=1600,(50%Na1F),(50%Mg1F2),MX1=K*Na1F,K*Mg1F2;","MgF2(c)",
         2e5,11.90811511657,8.02544948360,0x1p-49},
        {"V=.01,T=1600,(50%Na1F),(50%Mg1F2),MX1=K*Na1F,K*Mg1F2;","MgF2(c)",
         1771.32627884,11.90657657271,8.02544028400,0x1p-49},
        {"V=.01,T=1600,(45%Na1F),(45%Mg1F2),(10%Ar),MX1=K*Na1F,K*Mg1F2;","MgF2(c)",
         3331885.51037,10.71576507239,7.22289533556,0x1p-49}
    };
    for(const auto& item:cases)for(bool ion:{false,true}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+item.input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.points.size()==1,"missing MX fluoride catalog");
        const auto& state=direct_state(report.points.front());
        // The small vapor pressure without a carrier depends on
        // ionization even when both solution amounts agree to 1e-9.
        const double pressure=job.tv && !ion && !job.elements[*element_index("Ar")] ?
                              1771.3262 : item.pressure;
        check(state.ionized==ion && state.ideal_solution_model && state.max_kkt_residual<1e-8 &&
              std::abs(state.pressure_Pa/pressure-1)<1e-8,"MX fluoride equilibrium");
        Balance fluoride,charge;
        fluoride.add(-item.excess);
        double gas=0;
        std::map<std::string,double> n;
        for(const auto& a:state.amounts) {
            const auto& b=find_species(report.job.mx_catalog->species,a.name).atoms;
            check(a.solution_group==((a.name=="NaF(c)" || a.name==item.second)?1:0) &&
                  a.moles>=0 && (ion || !a.charge),"invalid MX fluoride product");
            fluoride.add((b[f]-b[na]-b[k]-2*b[mg])*a.moles);
            charge.add(a.charge*a.moles);
            if(!a.condensed)gas+=a.moles;
            n[a.name]=a.moles;
        }
        for(double residual:state.element_residuals_mol)
            check(std::abs(residual)<1e-8,"MX fluoride element balance");
        check(fluoride.matches() && (ion && gas>0 ? charge.trace_matches() : charge.matches()),
              "MX fluoride trace or charge balance");
        check(std::abs(n.at("NaF(c)")-item.naf)<1e-8 && std::abs(n.at(item.second)-item.other)<1e-8,
              "MX fluoride solution amounts");
        if(job.tv)
            check(std::abs(state.properties.ideal_gas_volume_m3/.01-1)<1e-10 &&
                  std::abs(gas*gas_constant*state.temperature_K/(state.pressure_Pa*.01)-1)<1e-10,"MX fluoride EOS");
        else if(item.excess==0)
            check(gas==0 && state.properties.ideal_gas_volume_m3==0,"MX stoichiometric fluoride solution");
        else if(job.elements[mg]>0)
            check(std::abs(gas/1.63686899529e-15-1)<1e-7 && std::abs(n.at("F")/1.46838739819e-15-1)<1e-7 &&
                  std::abs(n.at("F2")/1.53984720607e-16-1)<1e-7,"MX lost excess fluorine");
        else if(ion)check(n.at("K+")>0 && n.at("F-")>0 && n.at("e-")>0,"MX fluoride missing ions");
    }
    // The small excess of alkali metal left by rounding cannot stay
    // gaseous at these temperatures. Check the separate pure phase.
    for(bool ion:{false,true})for(bool sodium:{false,true}) {
        const auto feed=sodium ? "(90%Na1F),(10%K1F)" : "(10%Na1F),(90%K1F)";
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"P=.1,T=500,900,"+feed+",MX2=K*K1F,K*Na1F;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==2,"MX fluoride phase count");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            const double excess=sodium ? 0x1p-49 : 0x1.8p-50;
            double metal=0;
            for(const auto& a:state.amounts) {
                if(a.name=="NaF(c)" || a.name=="KF(c)")check(a.solution_group==2 && a.moles>0,"MX2 salt identity");
                else if(a.name==(sodium?"Na(c)":"K(c)") && !a.solution_group)metal=a.moles;
                else check(a.moles==0,"unexpected vapor or pure solid in fluoride equilibrium");
            }
            check(state.max_kkt_residual<1e-9 && state.properties.ideal_gas_volume_m3==0 &&
                  std::abs(metal/excess-1)<1e-9,"MX lost pure trace metal");
        }
    }
}

void check_alkali_solution_fixed_vapor(const std::filesystem::path& path) {
    // PNoion0, PIon0, VNoion0 and VIon0 in DOSBox. The gas K is fixed,
    // while K(c) shares the alkali solution with Na(c).
    struct Reference { double t,p_MPa,v,k,na,vapor_na,nak; };
    const Reference dos[]{
        {850,.1,.70151,9.78561,9.67322,.10799,.0138722},
        {1000,.1,.909739,9.6272,8.6232,.930064,.172283},
        {1200,.1,1.68865,8.01011,2.51081,5.1666,1.78938},
        {850,6.9284,.01,9.79929,9.79866,.0015483,.0001978},
        {1000,8.16053,.01,9.79759,9.78685,.0108126,.0018995},
        {1200,9.86206,.01,9.78491,9.71343,.0638675,.0145798}
    };
    const auto calculate=[&](const std::string& source) {
        auto job=parse_dos(source);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS","MX gas FIX lost BAS");
        return report;
    };
    for(bool ion:{false,true}) {
        const auto run=[&](const std::string& axes) {
            auto report=calculate(std::string(ion?"<Ion<PrFull>":"<Noion<PrFull>")+axes+
                                  ",[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=K-.001;");
            check(report.fixed_species.size()==1 && report.fixed_species[0].first=="K" &&
                  report.fixed_species[0].second==.001,"MX lost the BAS gas FIX");
            return report;
        };
        for(bool volume:{false,true}) {
            const auto report=run(volume?"V=.01,T=850,1000,1200":"P=.1,T=850,1000,1200");
            check(report.points.size()==3,"missing MX gas FIX point");
            for(size_t i=0;i<3;++i) {
                const auto& ref=dos[(volume?3:0)+i];
                const auto& state=direct_state(report.points[i]);
                check(state.temperature_K==ref.t && state.ionized==ion && state.ideal_solution_model &&
                      state.max_kkt_residual<=1e-8 && state.input_element_moles==report.job.elements,
                      "MX gas FIX equilibrium or feed");
                Balance charge;
                ElementVector totals{};
                std::map<std::string,double> n;
                double gas=0;
                for(const auto& a:state.amounts) {
                    const auto& row=find_species(report.job.mx_catalog->species,a.name);
                    check(a.moles>=0 && a.condensed==row.condensed && a.charge==row.charge &&
                          a.solution_group==((a.name=="Na(c)" || a.name=="K(c)")?1:0) &&
                          n.emplace(a.name,a.moles).second,"invalid or duplicate MX gas FIX product");
                    if(!a.condensed)gas+=a.moles;
                    for(size_t e=0;e<element_count;++e)totals[e]+=a.moles*row.atoms[e];
                    charge.add(a.charge*a.moles);
                }
                for(size_t e=0;e<element_count;++e)
                    check(std::abs(totals[e]-report.job.elements[e])<1e-8,"MX gas FIX atom balance");
                check(n.at("K")==.001 && (ion?charge.trace_matches():charge.matches()) &&
                      std::abs(gas*gas_constant*ref.t/state.pressure_Pa-state.properties.ideal_gas_volume_m3)<1e-9,
                      "MX gas FIX amount, charge or volume");
                check(std::abs(state.pressure_Pa/(ref.p_MPa*1e6)-1)<4e-5 &&
                      std::abs(state.properties.ideal_gas_volume_m3/ref.v-1)<6e-5 &&
                      std::abs(n.at("K(c)")-ref.k)<1e-4 && std::abs(n.at("Na(c)")-ref.na)<1e-4 &&
                      std::abs(n.at("Na")-ref.vapor_na)<1e-4 && std::abs(n.at("NaK")-ref.nak)<1e-4,
                      "MX gas FIX differs from DOSBox");
                if(!ion && !volume && i==0) {
                    // Independent BAS sums include the fixed gas and mixing entropy.
                    const auto& p=state.properties;
                    check(std::abs(p.enthalpy_J-500368.20792)<1e-3 &&
                          std::abs(p.entropy_J_per_K-3756.57225266)<1e-6 &&
                          std::abs(p.gibbs_energy_J+2692718.20684)<1e-3 &&
                          std::abs(p.frozen_heat_capacity_J_per_K-778.79002505)<1e-6,
                          "MX fixed vapor thermodynamic properties");
                }
                if(volume || i!=1)continue;
                std::ostringstream axes;
                axes.precision(17);
                axes<<"V="<<state.properties.ideal_gas_volume_m3<<",T=1000";
                const auto replay=run(axes.str());
                const auto& tv=direct_state(replay.points.at(0));
                check(std::abs(tv.pressure_Pa/state.pressure_Pa-1)<1e-8 &&
                      std::abs(tv.properties.enthalpy_J/state.properties.enthalpy_J-1)<1e-8 &&
                      std::abs(tv.properties.entropy_J_per_K/state.properties.entropy_J_per_K-1)<1e-8,
                      "MX gas FIX P,T to V,T round trip changed pressure, H or S");
            }
        }
    }
    // These pairs of DOS spellings give identical states in DOSBox.
    for(const std::string name:{"K*Na","12*Na","Ar9,Na2","+2*Ar,Na2","Na2"}) {
        const auto report=calculate("<Noion>P=.1,T=850,1000,1200,[Ar]=1,[K]=1,[Na]=1,"
                                    "MX1=K*K,FIX=K-.001,DEL="+name+";");
        const bool condensed=name=="K*Na" || name=="12*Na";
        check(report.excluded_species==std::vector<std::string>{condensed?"Na(c)":"Na2"} &&
              report.points.size()==3,"MX DEL list did not retain only the active exclusion");
        const auto ignored=std::any_of(report.warnings.begin(),report.warnings.end(),
            [](const std::string& w){return w.find("DEL=Ar9")!=std::string::npos;});
        check(ignored==(name=="Ar9,Na2"),"missing or spurious MX DEL warning");
        for(size_t i=0;i<report.points.size();++i) {
            const auto& state=direct_state(report.points[i]);
            const double gas_del[]={516.181,927.013,1750.34};
            const double phase_del[]={1312.52,1534.47,1731.79};
            const auto& excluded=report.excluded_species.front();
            check(std::none_of(state.amounts.begin(),state.amounts.end(),
                  [&](const auto& a){return a.name==excluded;}) &&
                  std::abs(state.properties.enthalpy_J/1000-(condensed?phase_del[i]:gas_del[i]))<.04,
                  "MX DEL changed source or did not match DOSBox enthalpy");
        }
    }
    // DOSBox P,I / V,U / P,S / V,S controls from the same feed. In
    // particular, the entropies include K at its actual partial pressure.
    const char* axes[]{"P=.1,I=720.784","V=.01,U=524.774","P=.1,S=3.99273","V=.01,S=3.51048"};
    for(bool ion:{false,true})for(unsigned i=0;i<4;++i) {
        const auto report=calculate(std::string(ion?"<Ion>":"<Noion>")+axes[i]+
            ",[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=K-.001;");
        const auto& point=report.points.at(0);
        check(point.error.empty() && !point.skipped,"MX with gas FIX lost an inverse state");
        const auto& state=i==3 ? point.vs_result.value().tv_result : i==2 ? point.ps_result.value().tp_result :
            i==1 ? point.uv_result.value().tv_result :
            std::get<SingleSnapshot>(point.output.value().snapshot.value().result).hp_result.value().tp_result;
        const double reference=i==3 ? 999.997 : (i==2 && !ion) ? 999.999 : 1000;
        check(std::abs(state.temperature_K-reference)<.02 && state.ideal_solution_model &&
              state.ionized==ion && amount(state,"K")==.001 &&
              amount(state,"K(c)")>9 && amount(state,"Na(c)")>8 &&
              std::find(point.candidates.begin(),point.candidates.end(),"K")==point.candidates.end(),
              "MX inverse with fixed neutral gas differs from DOSBox");
    }
    // With neutral Ar fixed, the remaining Ar must be carried by Ar+.
    {
        const auto report=calculate("<Ion>P=.1,T=850,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=Ar-1;");
        const auto& state=direct_state(report.points.at(0));
        Balance charge;
        std::map<std::string,double> n;
        for(const auto& a:state.amounts) {
            check(n.emplace(a.name,a.moles).second,"duplicate MX argon product");
            charge.add(a.charge*a.moles);
        }
        check(state.ionized && state.ideal_solution_model && state.max_kkt_residual<=1e-8 &&
              n.at("Ar")==1 && std::abs(n.at("Ar+")-8.80045586)<1e-8 &&
              std::abs(n.at("e-")-8.80045586)<1e-8 && charge.trace_matches(),
              "MX neutral Ar FIX lost the charged carrier or electron");
    }
    const auto fixed_gas=calculate("<Noion>P=.1,T=1000,[K]=1,MX1=K*K,DEL=K*K,FIX=K-25.576559594662683;");
    check(amount(direct_state(fixed_gas.points.at(0)),"K")==25.576559594662683 &&
          std::any_of(fixed_gas.warnings.begin(),fixed_gas.warnings.end(),[](const auto& w) {
              return w.find("DEL=K*K исключает компонент")!=std::string::npos;
          }),"full FIX lost its gas or the MX exclusion warning");
    // DOSBox leaves a single sodium component in its original group.
    for(const std::string mode:{"<Noion>","<Ion>"})for(const bool second:{false,true}) {
        const auto report=calculate(mode+"P=.1,T=850,1000,1200,[Ar]=1,[K]=1,[Na]=1,"+
            (second?"MX1=K*K,MX2=K*Na":"MX1=K*K,K*Na")+",DEL=K*K;");
        check(report.job.mx_catalog && report.points.size()==3,"MX DEL lost the BAS series");
        for(size_t i=0;i<3;++i) {
            const auto& state=direct_state(report.points.at(i));
            check(std::abs(state.properties.enthalpy_J/1000-std::array<double,3>{1345.69,1892.92,2429.41}[i])<.06 &&
                  amount(state,"K")>8 && std::none_of(state.amounts.begin(),state.amounts.end(),[](const auto& a) {
                      return a.name=="K(c)";
                  }),"DEL did not remove only condensed potassium");
            const auto sodium=std::find_if(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.name=="Na(c)";});
            check(sodium!=state.amounts.end() && sodium->solution_group==(second?2u:1u) &&
                  std::abs(sodium->moles-std::array<double,3>{8.89936,3.85542,0}[i])<.0005,
                  "MX DEL changed sodium group or amount");
        }
    }
    // With only Na2 and NaK left in the vapor, use the mass-action
    // equations for their partial pressures and both atomic balances
    // as an independent reference. The solution disappears at 1418.2674 K.
    for(bool volume:{false,true}) {
        const auto report=calculate(std::string(volume?"<Noion>V=.01,T=400,850,1950":"<Noion>P=.1,T=850,1418,1425")+
            ",(3.9948%Ar),(50%K),(46.0052%Na),MX1=K*K,K*Na,FIX=Ar-1,DEL=K,Na;");
        struct Dimer { double na2,nak; };
        const Dimer dimers[]{
            {.000410497447036878,.00133199763136239},
            {3.61558671311685,12.7452194731344},
            {3.61144084442136,12.7882797973313},
            {1.07895242714342e-13,1.65518938068236e-12},
            {5.79832094488474e-5,.000188145555005051},
            {.278842901803699,.379742994019914}
        };
        check(report.points.size()==3,"MX molecular vapor series");
        for(size_t i=0;i<3;++i) {
            const auto& state=direct_state(report.points[i]);
            const auto& ref=dimers[i+(volume?3:0)];
            std::map<std::string,double> n;
            for(const auto& item:state.amounts)n.emplace(item.name,item.moles);
            const auto gas=1+n.at("Na2")+n.at("NaK");
            check(n.size()==5 && n.at("Ar")==1 && state.max_kkt_residual<=1e-8 &&
                  std::abs(n.at("Na2")/ref.na2-1)<1e-8 && std::abs(n.at("NaK")/ref.nak-1)<1e-8 &&
                  std::abs(n.at("Na(c)")+2*ref.na2+ref.nak-report.job.elements[*element_index("Na")])<1e-8 &&
                  std::abs(n.at("K(c)")+ref.nak-report.job.elements[*element_index("K")])<1e-8 &&
                  (volume || i!=2 || (n.at("K(c)")==0 && n.at("Na(c)")==0)) &&
                  std::abs(state.pressure_Pa/(volume ? gas*gas_constant*state.temperature_K/.01 : 1e5)-1)<1e-9,
                  "MX molecular vapor did not match mass action with fixed Ar");
        }
        // Free Ar must give the same result as prescribing its inventory.
        const auto pressure=volume?"V=.01":"P=.1";
        const std::string base=std::string("<Noion>")+pressure+",T=1700,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na,DEL=K,Na";
        const auto free=calculate(base+";");
        const auto pinned=calculate(base+",FIX=Ar-9.800455858403799;");
        const auto& state=direct_state(free.points.at(0));
        const auto& reference=direct_state(pinned.points.at(0));
        check(state.max_kkt_residual<=1e-8 && std::abs(state.pressure_Pa/reference.pressure_Pa-1)<1e-8,
              "free MX carrier pressure");
        for(const auto& a:state.amounts)
            check(std::abs(a.moles-amount(reference,a.name))<1e-8,"free MX carrier changed the solution");
    }
    // All gas is fixed. Only the two solution amounts remain free.
    for(bool volume:{false,true}) {
        const auto report=calculate(std::string(volume?"<Noion>V=.01":"<Noion>P=.1")+
                                    ",T=1000,[K]=1,[Na]=1,MX1=K*K,K*Na,FIX=K-.001,Na-.1,DEL=NaK,Na2;");
        const auto& state=direct_state(report.points.at(0));
        std::map<std::string,double> n;
        for(const auto& a:state.amounts) {
            check(a.solution_group==(a.condensed?1:0),"wrong MX group for fully fixed vapor");
            n.emplace(a.name,a.moles);
        }
        const double pv=.101*gas_constant*1000;
        check(state.ideal_solution_model && !state.ionized && state.max_kkt_residual<=1e-8 &&
              state.amounts.size()==4 && n.at("K")==.001 && n.at("Na")==.1 &&
              std::abs(n.at("K(c)")+.001-report.job.elements[*element_index("K")])<1e-8 &&
              std::abs(n.at("Na(c)")+.1-report.job.elements[*element_index("Na")])<1e-8 &&
              std::abs(state.pressure_Pa/(volume?pv/.01:1e5)-1)<1e-9 &&
              std::abs(state.properties.ideal_gas_volume_m3/(volume?.01:pv/1e5)-1)<1e-9,
              "MX did not preserve the all-fixed vapor and free solution");
    }
}

void check_alkali_solution_fixed_cations(const std::filesystem::path& path) {
    // The corresponding DOSBox jobs hang or lose charge balance. Check the
    // thermodynamic conditions independently from the returned amounts.
    struct Case { const char* text; std::vector<std::pair<std::string,double>> fixed; };
    const Case cases[]{
        {"+1*Ar-1",{{"Ar+",1}}},
        {"+1*K-.001",{{"K+",.001}}},
        {"+1*Na-.1",{{"Na+",.1}}},
        {"+1*K-.001,Ar-1",{{"K+",.001},{"Ar",1}}},
        {"+1*Ar-1,Ar-.1",{{"Ar+",1},{"Ar",.1}}},
        {"+1*K-.001,K-.001",{{"K+",.001},{"K",.001}}},
        {"K-.001,+1*K-.001,Na-.001,+1*Na-.001",{{"K",.001},{"K+",.001},{"Na",.001},{"Na+",.001}}}
    };
    const auto mass=[](const char* symbol){return atomic_mass_g_mol(*element_index(symbol)).value();};
    const double feed=1000/(mass("Ar")+mass("K")+mass("Na"));
    for(bool volume:{false,true})for(const auto& test:cases) {
        const bool both=test.fixed.size()==4;
        auto job=parse_dos(std::string("<Ion<InSI<PrSI<PrM<PrFull>\r\n")+(volume?"V=.01":"P=.1")+
            (both?",T=1450,1500,1800":",T=850,1000,1200")+",[Ar]=1,[K]=1,[Na]=1,\r\nMX1=K*K,K*Na,FIX="+test.text+";");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS" &&
              report.fixed_species==test.fixed && report.points.size()==3,"MX cation FIX source or constraints");
        const auto fixed=[&](const char* name) {
            return std::any_of(test.fixed.begin(),test.fixed.end(),[&](const auto& f){return f.first==name;});
        };
        size_t i=0;
        for(double t:both ? std::array<double,3>{1450,1500,1800} : std::array<double,3>{850,1000,1200}) {
            const auto& point=report.points[i++];
            if(fixed("Ar") && fixed("Ar+")) {
                check(!point.skipped && !point.output && point.error.find("нет свободного вещества с элементом Ar")!=std::string::npos,
                      "MX accepted unassigned Ar after fixing both carriers");
                continue;
            }
            const auto& state=direct_state(point);
            const auto& p=state.properties;
            check(state.ionized && state.ideal_solution_model && state.temperature_K==t &&
                  state.max_kkt_residual<=1e-8 && state.input_element_moles==job.elements,
                  "MX cation FIX equilibrium or feed");
            const double liquid=amount(state,"K(c)")+amount(state,"Na(c)");
            std::map<std::string,double> n,mu;
            double gas=0,h=0,s=0,cp=0;
            for(const auto& a:state.amounts) {
                const auto& row=find_species(report.job.mx_catalog->species,a.name);
                check(n.emplace(a.name,a.moles).second && a.moles>=0 && a.charge==row.charge &&
                      a.condensed==row.condensed && a.solution_group==(a.condensed?1:0),
                      "invalid or duplicate MX cation product");
                const auto q=nasa_properties(row,t);
                // Dimensionless potentials from partial pressures or solution
                // fractions. For an absent liquid retain its pure reference.
                double log_activity=0;
                if(!a.condensed) {
                    gas+=a.moles;
                    log_activity=std::log(a.moles*gas_constant*t/(p.ideal_gas_volume_m3*standard_pressure));
                } else if(liquid>0)log_activity=std::log(a.moles/liquid);
                const double entropy=q.s_J_mol_K-gas_constant*log_activity;
                mu[a.name]=(q.h_J_mol/t-entropy)/gas_constant;
                h+=a.moles*q.h_J_mol;
                s+=a.moles*entropy;
                cp+=a.moles*q.cp_J_mol_K;
            }
            for(const auto& [name,moles]:test.fixed)
                check(n.at(name)==moles,"MX cation FIX changed a prescribed amount");
            check(std::abs(n.at("Ar")+n.at("Ar+")-feed)<1e-8 &&
                  std::abs(n.at("Na")+n.at("Na+")+2*n.at("Na2")+n.at("NaK")+n.at("Na(c)")-feed)<1e-8 &&
                  std::abs(n.at("K")+n.at("K+")+2*n.at("K2+")+n.at("NaK")+n.at("K(c)")-feed)<1e-8,
                  "MX cation FIX atom balance");
            const double ions=n.at("Ar+")+n.at("Na+")+n.at("K+")+n.at("K2+");
            check(n.at("e-")>0 && std::abs(ions/n.at("e-")-1)<1e-9 &&
                  std::abs(state.charge_residual_mol)<1e-9*ions,"MX cation FIX charge balance");
            check((volume?std::abs(p.ideal_gas_volume_m3/.01-1)<1e-9:state.pressure_Pa==1e5) &&
                  std::abs(state.pressure_Pa*p.ideal_gas_volume_m3/(gas*gas_constant*t)-1)<1e-9,
                  "MX cation FIX gas equation");
            check(std::abs(h-p.enthalpy_J)<1e-5 && std::abs(s-p.entropy_J_per_K)<1e-8 &&
                  std::abs(h-t*s-p.gibbs_energy_J)<1e-5 && std::abs(cp-p.frozen_heat_capacity_J_per_K)<1e-9,
                  "MX cation FIX mixture properties");
            // Only free species participate in mass action. If K is fixed,
            // infer the K potential from NaK and Na instead of atomic K.
            // With both neutral gases fixed the free Na2 sets the sodium potential.
            const double na=fixed("Na")?mu.at("Na2")/2:mu.at("Na");
            const double k=fixed("K")?mu.at("NaK")-na:mu.at("K"),e=mu.at("e-");
            if(both && t>=1500) {
                // Independent balance and mass-action solution for the BAS gas
                // and liquid with the ASTRA electron. The liquid is K-rich at
                // 0.1 MPa, but close to equimolar at the specified volume.
                const double sodium=volume ? (t==1500 ? 9.633126474635 : 9.277120236709) :
                                             (t==1500 ? .114493405435 : .008269195083);
                check(std::abs(n.at("Na(c)")-sodium)<1e-8,"MX lost the active K/Na solution with fixed vapors");
            }
            check(std::abs(mu.at("Na2")-2*na)<1e-8 && std::abs(mu.at("NaK")-na-k)<1e-8 &&
                  std::abs(mu.at("K2+")+e-2*k)<1e-8 &&
                  (fixed("K+") || std::abs(mu.at("K+")+e-k)<1e-8) &&
                  (fixed("Na+") || std::abs(mu.at("Na+")+e-na)<1e-8) &&
                  (fixed("Ar") || fixed("Ar+") || std::abs(mu.at("Ar+")+e-mu.at("Ar"))<1e-8),
                  "MX cation FIX gas chemical potentials");
            const double dk=k-mu.at("K(c)"),dna=na-mu.at("Na(c)");
            check(liquid>0 ? std::abs(dk)<1e-8 && std::abs(dna)<1e-8 :
                  std::exp(dk)+std::exp(dna)<=1+1e-8,"MX cation FIX solution stability");
        }
    }
}

void check_alkali_solution_fixed_condensate(const std::filesystem::path& path) {
    // DOSBox P,T and V,T series at 1100, 1200, 1300 K. For metals compare
    // the vapors. In the chloride feed compare both solution components.
    struct Reference { double v_or_p_MPa,k,na,h_kJ,s_kJ_K,cp_kJ_K; };
    struct Series {
        std::string feed,fixed;
        bool chlorides;
        Reference pressure[3],volume[3];
    };
    const Series cases[]{
        {"[Ar]=1,[K]=1,[Na]=1,MX1=K*K,FIX=K*Na-1;","Na(c)",false,
         {{2.50414,9.19329,7.36373,2246.83,5.51373,.616214},
          {2.77349,9.43736,7.95563,2337.68,5.59288,.617301},
          {3.02958,9.57255,8.28271,2415.66,5.65535,.618461}},
         {{14.0181,.181232,1.34309,1307.77,3.80023,.707473},
          {15.76,.339124,1.72607,1417.32,3.88036,.71256},
          {17.6605,.567213,2.10268,1532.84,3.9576,.717809}}},
        {"[Ar]=1,[K]=1,[Na]=1,MX1=K*Na,FIX=K*K-1;","K(c)",false,
         {{2.49559,8.19754,8.17231,2258.73,5.51595,.618683},
          {2.76792,8.43886,8.84254,2352.73,5.59785,.620681},
          {3.02589,8.57312,9.214,2432.74,5.66195,.622825}},
         {{17.0711,7.79272,.0575773,1416.72,3.85453,.690832},
          {18.7045,7.50912,.128205,1502.87,3.91524,.69093},
          {20.418,7.23153,.249112,1594.65,3.97496,.691506}}},
        {"[Ar]=1,[K]=1,[Na]=1,[C]=.2,MX1=K*K,K*Na,FIX=K*C-1;","C(c)",false,
         {{2.45154,8.97913,7.24408,2235.59,5.41512,.648942},
          {2.71544,9.21862,7.82732,2329.3,5.49677,.650895},
          {2.9663,9.3513,8.14969,2410.42,5.56174,.65249}},
         {{8.87598,.0948744,.0274359,714.351,3.52372,.825825},
          {9.80991,.177181,.0612223,808.637,3.59759,.840759},
          {10.8413,.295704,.119243,910.66,3.67096,.858866}}},
        {"(40%K1Cl),(40%NaCl),(10%K),(10%Na),MX1=K*NaCl,K*K1Cl,FIX=K*Na-1;","Na(c)",true,
         {{.480425,6.62373,5.57738,-3596.25,3.40019,1.00602},
          {.553099,6.49766,5.66712,-3470.7,3.50945,1.00539},
          {.627174,6.34735,5.68639,-3340.5,3.61359,1.00205}},
         {{2.30835,5.57781,6.63178,-3798.35,3.10371,1.01971},
          {3.25615,6.24454,5.96441,-3641.85,3.23162,1.01138},
          {4.25719,6.71257,5.49436,-3490.92,3.3446,1.00208}}}
    };
    for(const auto& test:cases)for(bool ion:{false,true})for(bool volume:{false,true}) {
        auto job=parse_dos(std::string(ion?"<Ion":"<Noion")+"<InSI<PrSI<PrM<PrFull>\n"+
                           (volume?"V=.01":"P=.1")+",T=1100,1200,1300,"+test.feed);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS" &&
              report.fixed_species.size()==1 && report.fixed_species.front().first==test.fixed &&
              report.fixed_species.front().second==1 && report.points.size()==3,"MX lost fixed condensate");
        for(size_t i=0;i<3;++i) {
            const auto& ref=volume?test.volume[i]:test.pressure[i];
            const auto& state=direct_state(report.points[i]);
            const auto& p=state.properties;
            check(state.temperature_K==1100+100*i && state.ionized==ion && state.ideal_solution_model &&
                  state.input_element_moles==job.elements && state.max_kkt_residual<=1e-8 &&
                  state.gas_only_condensed_volume_ignored==volume,"MX fixed condensate state");
            Balance charge;
            ElementVector totals{};
            std::map<std::string,double> n;
            double gas=0;
            for(const auto& a:state.amounts) {
                const auto& row=find_species(report.job.mx_catalog->species,a.name);
                const bool member=test.chlorides ? a.name=="KCl(c)" || a.name=="NaCl(c)" :
                    (a.name=="K(c)" || a.name=="Na(c)") && a.name!=test.fixed;
                check(a.solution_group==(member?1:0) && a.condensed==row.condensed && a.charge==row.charge &&
                      a.moles>=0 && n.emplace(a.name,a.moles).second,"MX condensate in wrong phase or counted twice");
                if(!a.condensed)gas+=a.moles;
                charge.add(a.charge*a.moles);
                for(size_t e=0;e<element_count;++e)totals[e]+=row.atoms[e]*a.moles;
            }
            for(size_t e=0;e<element_count;++e)
                check(std::abs(totals[e]-job.elements[e])<1e-8,"MX condensate element balance");
            check(n.at(test.fixed)==1 && (ion?charge.trace_matches():charge.matches()) &&
                  std::abs(gas*gas_constant*state.temperature_K/(state.pressure_Pa*p.ideal_gas_volume_m3)-1)<1e-9 &&
                  (volume?std::abs(p.ideal_gas_volume_m3/.01-1)<1e-9:state.pressure_Pa==1e5),
                  "MX fixed condensate amount, charge or gas volume");
            check(std::abs((volume?state.pressure_Pa/1e6:p.ideal_gas_volume_m3)/ref.v_or_p_MPa-1)<4e-5 &&
                  std::abs(n.at(test.chlorides?"KCl(c)":"K")-ref.k)<.00015 &&
                  std::abs(n.at(test.chlorides?"NaCl(c)":"Na")-ref.na)<.00015 &&
                  std::abs(p.enthalpy_J-1000*ref.h_kJ)<40 && std::abs(p.entropy_J_per_K-1000*ref.s_kJ_K)<.06 &&
                  std::abs(p.frozen_heat_capacity_J_per_K-1000*ref.cp_kJ_K)<.02 &&
                  std::abs(p.gibbs_energy_J-p.enthalpy_J+state.temperature_K*p.entropy_J_per_K)<1e-6,
                  "MX fixed condensate differs from DOSBox or has inconsistent Gibbs energy");
            if(test.chlorides) {
                // Free metallic K disappears while both salts and fixed Na remain.
                const double free_k[]{1.83918,.833063,0};
                check(std::abs(n.at("K(c)")-(volume?free_k[i]:0))<.0002,"MX free K phase with fixed Na");
            } else if(test.fixed=="C(c)") {
                check(std::abs(n.at("Na2C2(c)")-.457506)<1e-5,"MX free carbide with fixed carbon");
                const double k[]{9.47434,9.38333,9.24865},na[]{8.62388,8.57636,8.4919};
                check(std::abs(n.at("K(c)")-(volume?k[i]:0))<1e-4 &&
                      std::abs(n.at("Na(c)")-(volume?na[i]:0))<1e-4,"MX metal solution with fixed carbon");
            }
        }
    }
}

void check_mx_carriers(const std::filesystem::path& path) {
    for(const std::string mode:{"Ion","Noion"}) {
        const auto run=[&](const std::string& axis,const std::string& feed) {
            auto job=parse_dos("<"+mode+">"+axis+","+feed+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions opts;
            opts.t_min=399.9;opts.t_max=400.1;opts.temperature_bounds_explicit=true;
            const auto report=execute_dos(job,opts,nasa_species());
            const auto& point=report.points.at(0);
            check(report.job.mx_catalog && !point.skipped && point.error.empty(),"MX independent gas carrier");
            const auto& state=job.ps ? point.ps_result.value().tp_result :
                job.uv ? point.uv_result.value().tv_result : job.vs ? point.vs_result.value().tv_result :
                job.hp ? std::get<SingleSnapshot>(point.output->snapshot->result).hp_result.value().tp_result :
                direct_state(point);
            check(state.temperature_K==400 && state.ionized==job.ionized && state.max_kkt_residual<=1e-8,
                  "MX carrier inverse temperature or equilibrium");
            // O - 4S cancels both sulfates. Even a 1e-12 mol error in
            // gas species could completely swamp this independent balance.
            const auto o=*element_index("O"),s=*element_index("S");
            Balance oxygen,charge;
            for(const auto& item:state.amounts) {
                const auto& atoms=find_species(report.job.mx_catalog->species,item.name).atoms;
                oxygen.add((atoms[o]-4*atoms[s])*item.moles);
                charge.add(item.moles*item.charge);
            }
            check(oxygen.trace_matches() && (job.ionized?charge.trace_matches():charge.matches()),
                  "MX carrier masked the sulfate vapor or charge balance");
            return state;
        };
        for(const std::string axis:{"P=.1,T=400","V=.1,T=400"}) {
            const std::string feed="(40%BaS1O4),(40%CaS1O4),(20%Ar),MX1=K*BaS1O4,K*CaS1O4,";
            const auto fixed=run(axis,feed+"FIX=Ar-5.006508460999299");
            const auto only=run(axis,feed+"DEL=+1*Ar");
            check(amount(fixed,"Ar")==5.006508460999299 &&
                  std::abs(amount(fixed,"SO2")/amount(only,"SO2")-1)<1e-8 &&
                  std::abs(amount(fixed,"O2")/amount(only,"O2")-1)<1e-8,
                  "MX independent carrier changed sulfate vapor");
        }
        for(const std::string axis:{"P=.1","V=.1"}) {
            auto job=parse_dos("<"+mode+">"+axis+",T=1500,(40%K),(59.99999999999601%Na),"
                               "(.0000000000039948%Ar),MX1=K*K,K*Na,FIX=Ar-.000000000001;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            const auto& state=direct_state(report.points.at(0));
            check(amount(state,"Ar")==1e-12 && state.max_kkt_residual<1e-8 &&
                  std::abs(state.pressure_Pa/(job.tv?1230886.:100000.)-1)<1e-6,
                  "small independent FIX lost outside the joint scaling range");
        }
        const std::string three="(25%BeS1O4),(25%BaS1O4),(25%CaS1O4),(25%Ar),MX1=K*BeS1O4,K*BaS1O4,K*CaS1O4";
        for(const std::string axis:{"P=.1,T=400","V=.1,T=400","P=.1,S=1.7364781986757976",
                                    "V=.1,S=1.6983378301373209","P=.1,I=-6983.353794452303","V=.1,U=-7004.167008175523"}) {
            const auto state=run(axis,three);
            check(std::count_if(state.amounts.begin(),state.amounts.end(),
                                [](const auto& a){return a.solution_group==1 && a.moles>0;})==3 &&
                  std::abs(amount(state,"BaSO4(c)")-1.07117026637)<1e-8 && amount(state,"SO2")>0,
                  "MX ternary sulfate composition");
        }
        const auto four=run("V=.1,T=400","(20%BeS1O4),(20%BaS1O4),(20%CaS1O4),(20%MgS1O4),(20%Ar),"
                                          "MX2=K*BeS1O4,K*BaS1O4,K*CaS1O4,K*MgS1O4");
        check(std::count_if(four.amounts.begin(),four.amounts.end(),
                            [](const auto& a){return a.solution_group==2 && a.moles>0;})==4,
              "MX quaternary sulfate composition");
        if(mode=="Ion")for(const std::string axis:{"P=.1","V=.1"}) {
            // A trial composition can underflow even though all three final fractions are normal.
            auto job=parse_dos("<Ion>"+axis+",T=300,(25%MgO),(25%Cr2O3),(25%CuO),(25%Ar),"
                               "MX1=K*MgO,K*Cr2O3,K*CuO,FIX=+1*Ar-.1;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            const auto& state=direct_state(report.points.at(0));
            check(state.max_kkt_residual<=1e-8 && amount(state,"Ar+")==.1 && std::abs(amount(state,"e-")-.1)<1e-10 &&
                  std::abs(amount(state,"CuO(c)")-3.142859298)<1e-8 &&
                  std::count_if(state.amounts.begin(),state.amounts.end(),
                                [](const auto& a){return a.solution_group==1 && a.moles>0;})==3,
                  "MX ternary oxide with a fixed ion");
        }
        const std::string pair="(40%BeS1O4),(40%CaS1O4),(10%Ar),(10%He),MX1=K*BeS1O4,K*CaS1O4,"
                               "FIX=Ar-2.5032542304996497,He-24.98374807187924";
        for(const std::string axis:{"P=.1,T=400","V=.1,T=400","P=.1,S=4.626012395744501",
                                    "V=.1,S=4.120292102190868","P=.1,I=-8655.25734718433","V=.1,U=-8746.673208435623"}) {
            const auto state=run(axis,pair);
            check(amount(state,"Ar")==2.5032542304996497 && amount(state,"He")==24.98374807187924 &&
                  std::abs(state.pressure_Pa/(axis.front()=='V'?914158.6125128843:100000.)-1)<1e-9 &&
                  std::abs(state.properties.enthalpy_J+8655257.34718433)<1e-4,
                  "MX carrier FIX, pressure or enthalpy");
        }
    }
}

void check_mx_fixed_traces(const std::filesystem::path& path) {
    // Si3 is normal as an amount, but its diluted fraction can still
    // be a trace. Cover separate (NH3) and joint (N2) gas balances.
    for(const std::string mode:{"Ion","Noion"})for(bool ammonia:{false,true}) {
        const std::string feed=ammonia ? "448,449,(40%MgO),(40%SiO2),(20%N1H3),MX1=K*MgO,K*SiO2,FIX=N1H3-11.743622625733096;" :
                                         "449,450,(40%MgO),(40%SiO2),(20%N2),MX1=K*MgO,K*SiO2,FIX=N2-7.139440410660613;";
        const auto name=ammonia?"NH3":"N2";
        auto job=parse_dos("<"+mode+">P=.1,T="+feed);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.points.size()==2,"MX dilution grid");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            const auto trace=state.temperature_K==(ammonia?448:449);
            check(amount(state,name)==(ammonia?11.743622625733096:7.139440410660613) && warned(point,"указаны следы")==trace &&
                  (amount(state,"Si3")==0)==trace,"MX gas dilution threshold or prescribed gas");
            for(const auto& a:state.amounts)if(a.name=="Si3")
                check(a.trace==trace && (!trace || (a.log_trace_moles>std::log(std::numeric_limits<double>::min()) &&
                      a.log_trace_moles-std::log(amount(state,name))<std::log(std::numeric_limits<double>::min()))),
                      "MX trace underflow in fraction only");
        }
    }
    const auto run=[&](const std::string& axis,const std::string& feed) {
        auto job=parse_dos("<Ion>"+axis+","+feed+";");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions opts;
        opts.t_min=399.9;opts.t_max=400.1;opts.temperature_bounds_explicit=true;
        const auto report=execute_dos(job,opts,nasa_species());
        const auto& point=report.points.at(0);
        check(report.job.mx_catalog && !point.skipped && point.error.empty() &&
              warned(point,"указаны следы"),"MX gas traces lost the result or warning");
        const auto& state=job.ps ? point.ps_result.value().tp_result :
            job.uv ? point.uv_result.value().tv_result : job.vs ? point.vs_result.value().tv_result :
            job.hp ? std::get<SingleSnapshot>(point.output->snapshot->result).hp_result.value().tp_result :
            direct_state(point);
        check(state.temperature_K==400 && state.ionized && state.max_kkt_residual<=1e-8 &&
              std::abs(state.charge_residual_mol)<1e-10,"MX gas traces changed equilibrium");
        const auto name=feed.find("+1*Ar")!=std::string::npos?"Ar+":"Ar";
        check(amount(state,name)==.1,"MX gas trace changed FIX");
        std::set<std::string> traces;
        for(const auto& item:state.amounts)if(item.trace) {
            check(!item.condensed && item.moles==0 && std::isfinite(item.log_trace_moles) &&
                  item.log_trace_moles<-700 && warned(point,item.name),"invalid MX trace");
            traces.insert(item.name);
        }
        check(dos_json(report).find("\"amount_mol\":null,\"trace\":true")!=std::string::npos &&
              dos_report(report).find("следы")!=std::string::npos,"missing MX trace in output");
        return traces;
    };
    const std::string salts="(40%Li2C1O3),(40%K2C1O3),(20%Ar),MX1=K*Li2C1O3,K*K2C1O3,FIX=+1*Ar-.1";
    for(const char* axis:{"P=.1,T=400","V=.1,T=400","P=.1,I=-9646.408949946435","V=.1,U=-9663.392099429735",
                          "P=.1,S=2.0741073634479044","V=.1,S=2.051620121585177"})
        check(run(axis,salts)==std::set<std::string>{"C4","C5","C2+"},"MX carbonate trace identities");
    check(run("P=.1,T=400","(40%MgO),(40%SiO2),(20%Ar),MX1=K*MgO,K*SiO2,FIX=Ar-.1")==
          std::set<std::string>{"Si3"},"MX oxide trace identity");
    check(run("V=.1,T=400","(40%BeS1O4),(40%BaS1O4),(20%Ar),MX1=K*BeS1O4,K*BaS1O4,FIX=Ar-.1")==
          std::set<std::string>{"S7","S8"},"MX sulfate trace identities");
}

void check_mx_exhausted_element(const std::filesystem::path& path) {
    const auto run=[&](const std::string& source,const DosOptions& opts=DosOptions{}) {
        auto job=parse_dos(source);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,opts,nasa_species());
    };
    const auto check_bas=[](const DosResult& report) {
        check(report.job.mx_catalog && report.job.local_astra_catalog_source=="ASTRA.BAS",
              "MX lost BAS because FIX exhausted a component");
        check(std::any_of(report.warnings.begin(),report.warnings.end(),
              [](const auto& w){return w.find("FIX")!=std::string::npos;}),
              "MX did not explain component removal after FIX");
    };
    // At 2250 K the phase of K is unavailable, but all K is fixed in the gas.
    const std::string feed=",(3.90983%K),(96.09017%Na),FIX=";
    const auto compare=[&](const std::string& prefix,const std::string& phase,const std::string& remaining,
                           const std::string& fixed,size_t count) {
        const auto reference=run(prefix+remaining);
        const auto report=run(prefix+phase+","+remaining);
        check_bas(report);
        check(reference.job.mx_catalog && report.points.size()==count && reference.points.size()==count,
              "MX exhausted component changed grid or reference catalog");
        for(size_t i=0;i<count;++i) {
            const auto& a=direct_state(report.points[i]);
            const auto& b=direct_state(reference.points[i]);
            check(a.temperature_K==b.temperature_K && amount(a,fixed)==1 &&
                  std::abs(a.properties.enthalpy_J-b.properties.enthalpy_J)<1e-4 &&
                  a.amounts.size()==b.amounts.size(),"MX exhausted component changed the direct state");
            for(const auto& item:b.amounts)
                check(std::abs(amount(a,item.name)-item.moles)<1e-8,"MX exhausted component changed products");
        }
    };
    compare("<Noion>P=.1,T=2250"+feed+"K-1,MX1=","K*K","K*Na;","K",1);
    compare("<Ion<Step>P=.1,T=2200,50,2250"+feed+"+1*K-1,MX1=","K*K","K*Na;","K+",2);
    compare("<Noion>P=.1,T=1000,(5.86934%Ni),(50%Na),(44.13066%K),FIX=Ni-1,MX1=",
            "K*Ni","K*K,K*Na;","Ni",1);
    // Targets from the corresponding BAS calculations with MX1=K*Na alone.
    DosOptions opts;
    opts.temperature_bounds_explicit=true;
    opts.t_min=2249.9;
    opts.t_max=2250.1;
    const char* axes[]{"P=.1,I=6312.533978890855","V=.1,U=5187.963765640666",
                       "P=.1,S=8.420874551147861","V=.1,S=6.772779381532785"};
    for(unsigned i=0;i<4;++i) {
        const auto report=run(std::string("<Noion>")+axes[i]+feed+"K-1,MX1=K*K,K*Na;",opts);
        check_bas(report);
        const auto& point=report.points.at(0);
        check(!point.skipped && point.error.empty(),"MX exhausted component blocked the inverse search");
        const auto& state=i==3 ? point.vs_result.value().tv_result : i==2 ? point.ps_result.value().tp_result :
            i==1 ? point.uv_result.value().tv_result :
            std::get<SingleSnapshot>(point.output.value().snapshot.value().result).hp_result.value().tp_result;
        check(std::abs(state.temperature_K-2250)<1e-4 && amount(state,"K")==1,
              "MX exhausted component changed the inverse temperature or FIX");
        const auto automatic=run(std::string("<Noion>")+axes[i]+feed+"K-1,MX1=K*K,K*Na;");
        check_bas(automatic);
        check(automatic.options.t_max==2300 && automatic.points.at(0).error.empty() &&
              std::any_of(automatic.warnings.begin(),automatic.warnings.end(),[](const auto& w){
                  return w.find("2300")!=std::string::npos && w.find("4000")!=std::string::npos;
              }),"MX shortened the sodium search at the unavailable K phase");
    }
    const auto partial=run("<Noion>P=.1,T=2250"+feed+"K-.9999,MX1=K*K,K*Na;");
    check(!partial.points.at(0).output && partial.points.at(0).error.find("K*K")!=std::string::npos,
          "MX skipped the phase check despite free K remaining after FIX");
}

void check_two_alkali_solutions(const std::filesystem::path& path) {
    // Independent BAS equilibrium at T=1200 K for two chlorides and
    // two metals. With Ar the salt solution can coexist with gas alone
    // or with both the gas and the metal solution at fixed volume.
    const auto fuel=[&](const std::string& axis,bool argon) {
        auto job=parse_dos("<Noion>"+axis+",T=1200,FUEL=("+std::string(argon?"K1Na1Ar":"K1Na")+
                           "),OX=(Cl2),ALPHA=.5,1,1.1,MX1=K*K,K*Na,MX2=K*NaCl,K*K1Cl;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    for(bool volume:{false,true})for(bool argon:{false,true}) {
        const auto report=fuel(volume?"V=.1":"P=.1",argon);
        check(report.job.mx_catalog && report.points.size()==3,"missing MX fuel series");
        for(size_t i=0;i<report.points.size();++i) {
            const auto& state=direct_state(report.points[i]);
            check(state.max_kkt_residual<=1e-8 && state.input_element_moles==report.job.fuel_points[i].elements,
                  "unverified MX fuel state");
            std::map<std::string,double> n;
            for(const auto& a:state.amounts)n.emplace(a.name,a.moles);
            if(i==0 && argon) {
                check(std::abs(n.at("KCl(c)")-(volume?5.260356945:4.677197819))<1e-7 &&
                      std::abs(n.at("NaCl(c)")-(volume?2.004433495:2.475419980))<1e-7 &&
                      std::abs(n.at("K(c)")-(volume?1.144734370:0))<1e-7 &&
                      std::abs(n.at("Na(c)")-(volume?3.961950994:0))<1e-7,
                      "MX returned the pure-phase seed instead of the two-solution equilibrium");
            }
            if(i==1) {
                const double excess=n.at("K")+n.at("Na")+2*(n.at("NaK")+n.at("Na2"));
                const double chlorine=n.at("Cl")+2*n.at("Cl2");
                check(excess==0 ? chlorine==0 : std::abs(chlorine/excess-1)<1e-7,
                      "MX gas trace imbalance at stoichiometric ALPHA");
                if(volume)check(std::abs(state.pressure_Pa-(argon?577539.865:620.953258))<.002 &&
                                std::abs(excess-1.44222e-8)<2e-13,"MX stoichiometric saturation pressure");
                else check((state.properties.ideal_gas_volume_m3==0)==!argon,
                           "MX gas-free pressure equilibrium");
            }
        }
    }
    // The total metal excess is only 1e-11 of the chlorine inventory.
    // Independent exchange equilibrium for two liquid binaries gives
    // these K fractions. Above saturation this tiny phase must survive.
    for(const std::string mode:{"Noion","Ion"}) {
        auto job=parse_dos("<"+mode+">P=.1,.2,T=1100,1150,1200,FUEL=(K1Na),OX=(Cl2),"
                           "ALPHA=.99999999999,MX1=K*K,K*Na,MX2=K*NaCl,K*K1Cl;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.points.size()==6,"MX trace metal pressure grid");
        const double fractions[]={.079006478913467,.089023614005799,.099177115005707};
        constexpr double excess=1.50382817309946404e-10;
        for(size_t i=0;i<6;++i) {
            const auto& state=direct_state(report.points[i]);
            std::map<std::string,double> n;
            for(const auto& a:state.amounts)n.emplace(a.name,a.moles);
            const double metals=n.at("K(c)")+n.at("Na(c)");
            check(state.max_kkt_residual<1e-8 && state.ionized==(mode=="Ion"),"MX trace equilibrium");
            if(i==1 || i==2)
                check(metals==0 && state.properties.ideal_gas_volume_m3>0,"unstable trace metal phase");
            else check(state.properties.ideal_gas_volume_m3==0 && std::abs(metals/excess-1)<1e-10 &&
                       std::abs(n.at("K(c)")/metals-fractions[i%3])<1e-10,"lost trace metal solution");
        }
    }
    // DOSBox d0 and d1 print identical series with the chloride group first.
    // Compare by species: the input order can change without renumbering MX.
    const char* forms[]{
        "MX2=K*NaCl,K*K1Cl,MX1=K*Na,K*K;",
        "MX2=K*NaCl,MX1=K*Na,MX2=K*K1Cl,MX1=K*K;",
        "MX1=K*K,K*Na,MX2=K*K1Cl,K*NaCl;"
    };
    struct Reference { double temperature,pressure_Pa,k,na,kcl,nacl; };
    const Reference dos[]{
        {1300,366425,.424124,2.67423,6.5599,5.62169},
        {1200,173972,.610518,4.36336,6.82836,5.3732},
        {1100,71397.9,.639206,5.41606,7.0693,5.13864}
    };
    for(bool ion:{false,true}) {
        std::map<std::string,double> reference[3];
        double pressures[3]{};
        for(unsigned form=0;form<4;++form) {
            const bool volume=form<3;
            const auto header=std::string(ion?"<Ion":"<Noion")+"<InSI<PrSI<PrM<PrFull>\n";
            auto job=parse_dos(header+(volume?"V=.1,T=1300,1200,1100,":"P=.1,T=1300,1100,")+
                               "(40%K1Cl),(40%NaCl),(10%K),(10%Na),\n"+forms[volume?form:0]);
            check(job.mixtures.size()==2 && job.mixtures[0].id==(form==2?1:2) &&
                  job.mixtures[0].components.size()==2 && job.mixtures[1].components.size()==2 &&
                  job.mixtures[0].components.front().atoms==(form==2?inputs({"K"}):inputs({"Na","Cl"})),
                  "MX continuation changed group or component order");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.points.size()==(volume?3:2),"missing dual MX BAS series");
            for(size_t i=0;i<report.points.size();++i) {
                const auto& state=direct_state(report.points[i]);
                const auto& expected=dos[volume?i:2*i];
                check(state.temperature_K==expected.temperature && state.input_element_moles==job.elements &&
                      state.ionized==ion && state.ideal_solution_model && state.max_kkt_residual<=1e-8,
                      "dual MX state order or equilibrium");
                Balance charge;
                double gas=0;
                ElementVector totals{};
                std::map<std::string,double> n;
                for(const auto& a:state.amounts) {
                    const auto& row=find_species(report.job.mx_catalog->species,a.name);
                    const unsigned group=(a.name=="Na(c)" || a.name=="K(c)")?1:
                                         (a.name=="NaCl(c)" || a.name=="KCl(c)")?2:0;
                    check(a.solution_group==group && a.moles>=0 && n.emplace(a.name,a.moles).second,
                          "incorrect dual MX product identity");
                    for(size_t e=0;e<element_count;++e)totals[e]+=row.atoms[e]*a.moles;
                    charge.add(a.charge*a.moles);
                    if(!a.condensed)gas+=a.moles;
                }
                for(size_t e=0;e<element_count;++e)
                    check(std::abs(totals[e]-job.elements[e])<1e-8,"dual MX element balance");
                check((ion && gas>0 ? charge.trace_matches() : charge.matches()) &&
                      std::abs(gas*gas_constant*state.temperature_K/state.pressure_Pa-
                               state.properties.ideal_gas_volume_m3)<1e-10,"dual MX charge or gas volume");
                if(!volume) {
                    check(state.pressure_Pa==1e5 && n.at("KCl(c)")>0 && n.at("NaCl(c)")>0 &&
                          (n.at("K(c)")>0)==(i==1) && (n.at("Na(c)")>0)==(i==1) && (gas>0)==(i==0),
                          "dual MX evaporation or all-condensed limit");
                    continue;
                }
                check(std::abs(state.properties.ideal_gas_volume_m3-.1)<1e-10,"dual MX requested volume");
                if(!ion)check(std::abs(state.pressure_Pa/expected.pressure_Pa-1)<3e-5 &&
                              std::abs(n.at("K(c)")-expected.k)<.00015 && std::abs(n.at("Na(c)")-expected.na)<.00015 &&
                              std::abs(n.at("KCl(c)")-expected.kcl)<.00015 && std::abs(n.at("NaCl(c)")-expected.nacl)<.00015,
                              "dual MX differs from DOSBox");
                if(!form) {reference[i]=n;pressures[i]=state.pressure_Pa;}
                else {
                    check(std::abs(state.pressure_Pa/pressures[i]-1)<1e-9 && n.size()==reference[i].size(),
                          "dual MX pressure or product count depends on input order");
                    for(const auto& item:n)
                        check(std::abs(item.second-reference[i].at(item.first))<1e-8,"dual MX composition depends on input order");
                }
            }
        }
    }
}

void check_halide_gas_traces(const std::filesystem::path& path) {
    const auto o=*element_index("O"),h=*element_index("H"),c=*element_index("C");
    const auto run=[&](bool ion,const std::string& input,const std::string& metal,int valence,
                       const std::string& vapor,double temperature,const std::string& halogen="Cl",
                       const std::pair<std::string,double>& fixed={}) {
        const auto m=*element_index(metal),x=*element_index(halogen);
        const auto salt_name=metal+halogen+(valence==2?"2":"");
        const auto solid=salt_name+"(c)";
        const auto gas_difference=[&](const ElementVector& b) {
            if(vapor=="O2")return 0.; // No independent gas ratio in pure oxygen.
            return b[h]+(vapor=="CO"?2.:4.)*b[c]-2*b[o];
        };
        auto job=parse_dos((ion?"<Ion>":"<Noion>")+input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && job.local_astra_index &&
              report.points.size()==1,"missing installed halide and gas catalog");
        const auto& point=report.points.front();
        const auto& state=direct_state(point);
        auto feed=job.elements;
        // The mass fraction 3.9948% exhausts exactly one mole of Ar.
        if(fixed.first=="Ar")feed[*element_index("Ar")]=1;
        check(point.catalog!=DosPoint::Catalog::nasa && (!ion || point.ion_catalog_kind=="local_astra_bas_unverified") &&
              state.temperature_K==temperature && state.ionized==ion && state.input_element_moles==feed &&
              state.max_kkt_residual<=1e-8,"invalid halide and gas equilibrium");
        auto expected=job.local_astra_index->intervals;
        if(input.find("DEL="+salt_name)!=std::string::npos)expected.erase(salt_name);
        if(!fixed.first.empty()) {
            check(report.fixed_species.size()==1 && report.fixed_species.front()==fixed,
                  "wrong installed halide FIX identity or amount");
            check(expected.erase(fixed.first)==1,"fixed species missing from installed halide catalog");
        }
        for(const auto& name:point.candidates)check(expected.erase(name)==1,"unexpected halide candidate");
        check(expected.empty(),"missing halide candidate");
        check(valence*feed[m]==feed[x] && gas_difference(feed)==0,"wrong halide feed ratios");
        ElementVector total{};
        Balance salt,gas,exchange,charge;
        std::map<std::string,double> n;
        for(const auto& a:state.amounts) {
            const auto& row=find_species(point.output->snapshot->thermodynamic_data,a.name);
            const auto& b=row.atoms;
            check(a.moles>=0 && a.charge==row.charge,"invalid halide amount or charge");
            for(std::size_t e=0;e<element_count;++e)total[e]+=b[e]*a.moles;
            // Combine coefficients before summing. In wet MgCl2 the HCl
            // and Mg(OH)2 terms otherwise hide a large relative error in the traces.
            const double ds=valence*b[m]-b[x],dg=gas_difference(b);
            salt.add(ds*a.moles);
            gas.add(dg*a.moles);
            exchange.add((ds+dg)*a.moles);
            charge.add(row.charge*a.moles);
            n[a.name]=a.moles;
        }
        if(!fixed.first.empty())check(n.at(fixed.first)==fixed.second,"fixed halide or inert amount changed");
        if(fixed.first==solid)check(n.at(salt_name)>0,"fixed condensate removed the free halide gas");
        else check(n.at(solid)>.5*feed[m],"missing bulk halide");
        check(n.at(vapor)>.1*feed[o],"missing bulk gas phase");
        if(vapor=="CO")check(n.at("C(c)")>1 && n.at("CO2")>1,"missing carbon or CO2 from CO");
        if(salt_name=="CaBr2")check(n.at("CaO2H2(c)")>1e-6 && n.at("HBr")>1e-5,
                                    "missing bromide hydrolysis products");
        if(metal=="Mg") {
            const double lower=halogen=="Cl"?.1:1e-8;
            check(n.at("MgO2H2(c)")>lower && n.at("H"+halogen)>lower,"missing halide hydrolysis products");
        }
        if(metal=="K")check(n.at("K+")>0 && n.at(halogen+"-")>0,"missing alkali halide ions");
        for(std::size_t e=0;e<element_count;++e)
            check(std::abs(total[e]-feed[e])<=1e-8*feed[e],"halide atom balance failed");
        check(salt.trace_matches(),"unbalanced metal/halogen traces");
        if(vapor!="O2") {
            check(gas.trace_matches(),vapor=="H2O"?"unbalanced H/O traces":"unbalanced C/O traces");
            check(exchange.trace_matches(),"unbalanced halide exchange traces");
        }
        check(ion?charge.trace_matches():charge.matches(),"unbalanced halide charge");
    };
    for(bool ion:{false,true})for(const std::string axis:{"P=.1","V=1"})for(bool diluted:{true,false}) {
        const auto mix=[&](const char* gas) {
            return std::string(diluted?"(45%":"(90%")+gas+(diluted?"),(45%Ar);":");");
        };
        run(ion,axis+",T=500,(10%NaCl),"+mix("H2O"),"Na",1,"H2O",500);
        run(ion,axis+",T=500,(10%NaCl),"+mix("C1O2"),"Na",1,"CO2",500);
        run(ion,axis+",T=1000,(10%CaCl2),"+mix("C1O"),"Ca",2,"CO",1000);
        run(ion,axis+",T=500,(10%MgCl2),"+mix("H2O"),"Mg",2,"H2O",500);
    }
    for(bool ion:{false,true})
        run(ion,"P=.1,T=500,(10%MgCl2),(90%H2O),DEL=MgCl2;","Mg",2,"H2O",500);
    // At 3.9948 mass percent, one mole of Ar binds the entire inert feed.
    // Fixed Ar and NaCl(c) each contribute zero to the exchange balance.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto prefix=axis+",T=500,(3.9948%Ar),(10%NaCl),";
        run(false,prefix+"(86.0052%H2O),FIX=Ar-1;","Na",1,"H2O",500,"Cl",{"Ar",1.});
        run(false,prefix+"(86.0052%C1O2),FIX=Ar-1;","Na",1,"CO2",500,"Cl",{"Ar",1.});
        run(false,axis+",T=500,(10%NaCl),(90%H2O),FIX=K*NaCl-.1;","Na",1,"H2O",500,"Cl",{"NaCl(c)",.1});
    }
    run(true,"P=.1,T=500,(10%K1Cl),(90%O2);","K",1,"O2",500);
    run(true,"V=1,T=500,(10%K1Cl),(45%O2),(45%Ar);","K",1,"O2",500);
    for(bool ion:{false,true}) {
        run(ion,"P=.1,T=500,(10%LiF),(45%H2O),(45%Ar);","Li",1,"H2O",500,"F");
        run(ion,"V=1,T=500,(10%NaF),(90%C1O2);","Na",1,"CO2",500,"F");
        run(ion,"P=.1,T=1000,(10%CaF2),(45%C1O),(45%Ar);","Ca",2,"CO",1000,"F");
        run(ion,"V=1,T=500,(10%MgF2),(45%H2O),(45%Ar);","Mg",2,"H2O",500,"F");
        run(ion,"P=.1,T=500,(10%MgF2),(90%H2O),DEL=MgF2;","Mg",2,"H2O",500,"F");
        run(ion,"P=.1,T=500,(10%CaBr2),(90%H2O),DEL=CaBr2;","Ca",2,"H2O",500,"Br");
        for(const std::string x:{"Br","I"}) {
            run(ion,"V=1,T=500,(10%Li"+x+"),(90%C1O2);","Li",1,"CO2",500,x);
            run(ion,"P=.1,T=500,(10%Na"+x+"),(45%H2O),(45%Ar);","Na",1,"H2O",500,x);
        }
    }
    run(true,"P=.1,T=500,(10%K1F),(90%O2);","K",1,"O2",500,"F");
    run(true,"P=.1,T=950,(89%LiCl),(1%C1O2),(10%Ar);","Li",1,"CO2",950);
}

void check_halide_vapor_exchange(const std::filesystem::path& path) {
    // At 1500 K the trial set BaBr2 + BaCl2 + LiCl would need a
    // negative amount of BaCl2 to account for the feed without gas.
    // The independently solved saturated vapor has two stable salts.
    const double volumes[]={.130703959828,.141748634404,.148118700532,.155205756934,.163163173962};
    for(const std::string mode:{"Noion","Ion"}) {
        const auto run=[&](const std::string& state) {
            auto job=parse_dos("<"+mode+">"+state+",(50%BaCl2),(50%LiBr);");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS","missing mixed salt data");
            return report;
        };
        const auto direct=run("P=.1,T=1450,1470,1480,1490,1500");
        check(direct.points.size()==5,"incomplete salt exchange series");
        for(size_t i=0;i<direct.points.size();++i) {
            const auto& state=direct_state(direct.points[i]);
            check(state.ionized==(mode=="Ion") && state.max_kkt_residual<=1e-9 &&
                  std::abs(state.properties.ideal_gas_volume_m3-volumes[i])<1e-9 &&
                  amount(state,"BaBr2(c)")>2 && amount(state,"LiCl(c)")>3 &&
                  amount(state,"BaCl2(c)")==0 && amount(state,"LiBr(c)")==0,
                  "wrong stable phases after salt exchange");
        }
        const auto& hot=direct_state(direct.points.back());
        check(std::abs(amount(hot,"BaBr2(c)")-2.399177329)<1e-8 &&
              std::abs(amount(hot,"LiCl(c)")-3.572473951)<1e-8,"wrong saturated salt amounts");
        const auto volume=run(mode=="Ion"?"V=.16316317425988325,T=1500":"V=.16316317396182356,T=1500");
        const auto& inverse=direct_state(volume.points.at(0));
        check(std::abs(inverse.pressure_Pa-100000)<1e-5,"saturated salt pressure mismatch");
        for(const auto& item:hot.amounts)
            check(std::abs(amount(inverse,item.name)-item.moles)<1e-9,"salt exchange changed at fixed volume");
    }
}

void check_mixed_halide_traces(const std::filesystem::path& path) {
    const auto o=*element_index("O"),h=*element_index("H"),c=*element_index("C");
    const auto li=*element_index("Li"),na=*element_index("Na"),k=*element_index("K"),cu=*element_index("Cu");
    const auto mg=*element_index("Mg"),ca=*element_index("Ca"),cl=*element_index("Cl"),f=*element_index("F");
    for(const auto* input:{
            "<Noion>V=1,T=500,(10%LiCl),(10%NaCl),(40%H2O),(40%Ar);",
            "<Noion>P=.1,T=500,(10%K1F),(10%NaCl),(80%H2O);",
            "<Noion>P=.1,T=500,(10%K1F),(10%NaCl),(80%C1O2);",
            "<Noion>V=1,T=500,(10%MgF2),(10%CaCl2),(80%H2O);",
            "<Noion>P=.1,T=500,[Na]=1,[Cu]=1,[Cl]=2,[H]=2,[O]=1;",
            "<Ion>V=1,T=500,(10%LiF),(10%MgF2),(40%C1O2),(40%Ar);"}) {
        const bool ion=std::string_view(input).substr(0,5)=="<Ion>";
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && job.local_astra_index &&
              report.points.size()==1,"missing installed mixed halide catalog");
        const auto& point=report.points.front();
        const auto& state=direct_state(point);
        const auto& feed=job.elements;
        check(point.catalog!=DosPoint::Catalog::nasa && state.temperature_K==500 && state.ionized==ion &&
              state.input_element_moles==feed && state.max_kkt_residual<=1e-8,"invalid mixed halide equilibrium");
        auto expected=job.local_astra_index->intervals;
        for(const auto& name:point.candidates)check(expected.erase(name)==1,"unexpected mixed halide candidate");
        check(expected.empty(),"missing mixed halide candidate");

        // (0,1,1) x (1,0,1) = (1,1,-1). Rounding Li + Na before subtracting
        // Cl would erase the chloride excess in the first feed.
        using Row=std::array<double,3>;
        const double target=detail::exact_centered_determinant(
            Row{feed[li],feed[na],feed[cl]},Row{0.,1.,1.},Row{1.,0.,1.},
            {Row{feed[k],feed[cu],feed[f]},Row{2*feed[mg],2*feed[ca],0.}});
        if(feed[li]>0 && feed[cl]>0)check(target==std::ldexp(-1.,-51),"wrong mixed halide feed residual");
        check(feed[h]+4*feed[c]==2*feed[o],"wrong mixed halide gas ratio");
        ElementVector total{};
        Balance salt,gas,exchange,charge;
        salt.add(-target);
        exchange.add(-target);
        std::map<std::string,double> n;
        for(const auto& a:state.amounts) {
            const auto& row=find_species(point.output->snapshot->thermodynamic_data,a.name);
            const auto& b=row.atoms;
            check(a.moles>=0 && a.charge==row.charge && (ion || !a.charge),"invalid mixed halide amount");
            charge.add(a.charge*a.moles);
            for(std::size_t e=0;e<element_count;++e)total[e]+=b[e]*a.moles;
            const double ds=b[li]+b[na]+b[k]+b[cu]+2*(b[mg]+b[ca])-b[f]-b[cl],dg=b[h]+4*b[c]-2*b[o];
            salt.add(ds*a.moles);
            gas.add(dg*a.moles);
            exchange.add((ds+dg)*a.moles);
            n[a.name]=a.moles;
        }
        for(std::size_t e=0;e<element_count;++e)
            check(std::abs(total[e]-feed[e])<=1e-8*feed[e],"mixed halide atom balance failed");
        check(ion?charge.trace_matches():charge.matches(),"mixed halide charge imbalance");
        if(feed[cu]>0)check(n.at("CuO(c)")>0 && n.at("Cu2O(c)")>0,"missing copper oxide phases");
        check(salt.trace_matches(),"unbalanced mixed metal/halogen traces");
        check(gas.trace_matches(),"unbalanced mixed halide gas traces");
        check(exchange.trace_matches(),"unbalanced mixed halide exchange traces");
        check(n.at(feed[h]>0?"H2O":"CO2")>.1*feed[o],"missing mixed halide gas phase");
        if(feed[k]>0)check(n.at("NaF(c)")>0 && n.at("KCl(c)")>0,"missing halide exchange phases");
    }
}

void check_binary_vapor_excess(const std::filesystem::path& path) {
    for(bool ion:{false,true}) {
        const auto run=[&](const std::string& input) {
            auto job=parse_dos((ion?"<Ion>":"<Noion>")+input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==1,
                  "missing binary BAS calculation");
            return report;
        };
        // At fixed pressure the stoichiometric feed is a pure condensate.
        // A small excess needs a vapor and selects a different gas composition
        // depending on which side of the stoichiometric ratio it lies.
        for(const auto* input:{"P=.05,T=3100,[Cr]=2,[O]=3;",
                               "P=.001,T=1500,[Nb]=2,[O]=5;",
                               "P=.001,T=1500,[Fe]=2,[O]=3;"}) {
            const auto pure=run(input);
            check(direct_state(pure.points[0]).properties.ideal_gas_volume_m3==0,
                  "gas introduced by rounding in a pure oxide");
        }
        for(const auto* src:{"P=.05,T=3100,[Cr]=2,[O]=3.00001;",
                             "P=.05,T=3100,[Cr]=2.00001,[O]=3;",
                             "P=1,T=3200,[Ni]=1,[O]=1.000000000001;",
                             "P=1,T=3200,[Ni]=1,[O]=1.00000000000001;"}) {
            const auto report=run(src);
            const auto& point=report.points[0];
            const auto& state=direct_state(point);
            const auto o=*element_index("O"),ni=*element_index("Ni");
            const auto metal=state.input_element_moles[ni]>0 ? ni : *element_index("Cr");
            const double a=metal==ni?1:2,b=metal==ni?1:3;
            const auto& feed=state.input_element_moles;
            const double excess=std::fma(-b,feed[metal],a*feed[o]);
            double gas_excess=0,solid=0;
            for(const auto& item:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,item.name);
                if(item.condensed) {
                    if(item.moles>0)check(item.name==(metal==ni?"NiO(c)":"Cr2O3(c)"),"unexpected binary solid");
                    solid+=item.moles;
                } else gas_excess+=item.moles*(a*row.atoms[o]-b*row.atoms[metal]);
            }
            check(excess!=0 && solid>0 && state.properties.ideal_gas_volume_m3>0 &&
                  state.max_kkt_residual<=1e-8 && std::abs(gas_excess/excess-1)<1e-8,
                  "incorrect gas excess on a BAS pressure plateau");
        }
    }
}

void check_trace_condensate_in_vapor(const std::filesystem::path& path) {
    // At 0.1 MPa, the dominant gas has exactly the feed composition.
    // Reference amounts use independent high-precision BAS balances
    // with the active condensate fixing one chemical potential.
    for(bool ion:{false,true})for(bool mo:{false,true}) {
        auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"P=.1,T=500,850,"+
                           (mo?"[Mo]=1,[Cl]=4;":"[Pd]=1,[F]=2;"));
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==2,
              "missing BAS molecular vapor results");
        const auto metal=*element_index(mo?"Mo":"Pd"),halogen=*element_index(mo?"Cl":"F");
        for(size_t i=0;i<2;++i) {
            const auto& point=report.points[i];
            const auto& state=direct_state(point);
            Balance traces;
            double solid=0;
            for(const auto& item:state.amounts) {
                const auto& row=find_species(point.output->snapshot->thermodynamic_data,item.name);
                traces.add(item.moles*(row.atoms[halogen]-(mo?4:2)*row.atoms[metal]));
                if(!item.condensed || !item.moles)continue;
                check(item.name==(mo?"MoCl2(c)":"Pd(c)"),"unexpected trace condensate");
                solid+=item.moles;
            }
            const double expected=mo ? (i==0?4.19733504682e-8:0.) : (i==0?1.20331681038e-26:5.32724367827e-15);
            check(traces.trace_matches() && state.max_kkt_residual<=1e-8 &&
                  std::abs(solid-expected)<=1e-8*expected,"incorrect trace condensate in molecular vapor");
        }
    }
}

void check_bromide_vapor(const std::filesystem::path& path) {
    // BAS has the molecular gas, but no matching molecular solid.
    // The FMA remainder of the normalized feed is larger than the
    // Br and Br2 contribution for Nb and comparable to it for B.
    for(bool nb:{true,false}) {
        auto job=parse_dos(nb ? "<Noion>V=1,T=400,[Nb]=1,[Br]=5;" : "<Noion>V=1,T=500,[B]=1,[Br]=3;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& point=report.points.at(0);
        const auto& state=direct_state(point);
        const auto metal=*element_index(nb?"Nb":"B"),br=*element_index("Br");
        const double ratio=nb?5:3;
        const auto& feed=state.input_element_moles;
        Balance balance;
        balance.add(-std::fma(-ratio,feed[metal],feed[br]));
        double solid=0;
        for(const auto& item:state.amounts) {
            const auto& row=find_species(point.output->snapshot->thermodynamic_data,item.name);
            balance.add(item.moles*(row.atoms[br]-ratio*row.atoms[metal]));
            if(item.name==(nb?"Nb(c)":"B(c)"))solid=item.moles;
        }
        const double pressure=nb?6753.87262409:16594.21014868;
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && balance.trace_matches() &&
              solid>0 && solid<1e-13 && state.max_kkt_residual<=1e-8 &&
              std::abs(state.pressure_Pa/pressure-1)<1e-8,"incorrect bromide vapor trace balance");
    }
}

void check_multicomponent_saturation(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS","missing BAS saturation data");
        return report;
    };
    // Independent high-precision reference, using the normalized binary64
    // feed. 2O - Li - Na - K - 4Si cancels all four active silicates.
    const std::string silicates="(35%Na2SiO3),(30%K2SiO3),(35%Li2SiO3),(1%Ar);";
    const auto report=run("<Noion>V=1,T=500,850,1000,1300,1800,"+silicates);
    constexpr double disilicate[]={1.18963470237e-42,8.24390454109e-12,4.14014895922e-9,
                                   1.16961521251e-5,0.0134048223838};
    check(report.points.size()==5,"silicate grid incomplete");
    for(size_t i=0;i<5;++i) {
        const auto& state=direct_state(report.points[i]);
        std::map<std::string,double> n;
        for(const auto& item:state.amounts)n[item.name]=item.moles;
        check(state.max_kkt_residual<=1e-8 && n.at("Li2SiO3(c)")>3 && n.at("Na2SiO3(c)")>2 &&
              n.at("K2SiO3(c)")>1 && std::abs(n.at("K2Si2O5(c)")/disilicate[i]-1)<1e-7,
              "incorrect trace disilicate");
        if(i==2)check(std::abs(state.pressure_Pa-2060.71431608)<1e-6 &&
                      std::abs(n.at("K")/7.45883995848e-9-1)<1e-7,"incorrect silicate vapor");
    }
    // When the simplex leaves a zero artificial variable, one extra
    // metal phase can still be required by the original inventory.
    for(const std::string mode:{"Noion","Ion"})for(const std::string rule:{"",",DEL=Na,Al,Cl"}) {
        const auto series=run("<"+mode+">P=.1,T=300,(50%NaCl),(50%AlCl3)"+rule+";");
        const auto& state=direct_state(series.points.at(0));
        std::map<std::string,double> n;
        for(const auto& item:state.amounts)n[item.name]=item.moles;
        const double excess=n.at("Na(c)")+3*n.at("Al(c)");
        check(n.at("NaCl(c)")>8 && n.at("AlCl3(c)")>3 && n.at("Cl2")==0 &&
              std::abs(excess/0x1p-51-1)<1e-8 && state.max_kkt_residual<=1e-8,
              "missing metal after ternary salt condensation");
    }
    // The excess F forms F- and Ar+ when the neutral F carriers
    // are excluded or fixed. Mg and MgF are below the numeric range.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto series=run("<Ion>"+axis+",T=300,(1%Ar),(50%K1F),(50%MgF2),DEL=F,FIX=K-.02,F2-.01;");
        const auto& state=direct_state(series.points.at(0));
        std::map<std::string,double> n;
        std::set<std::string> traces;
        for(const auto& item:state.amounts) {
            n[item.name]=item.moles;
            if(item.trace)traces.insert(item.name);
        }
        check(traces.count("Mg") && traces.count("MgF") && n.at("e-")>0 &&
              std::abs(n.at("F-")/0x1p-49-1)<1e-8 && std::abs(n.at("Ar+")/n.at("F-")-1)<1e-9 &&
              n.at("F2")==.01 && n.at("K")==.02,"trace bound from an ion and the electron");
    }
    // Even without FIX, neutral salt vapor can be much larger than
    // either side of the excess after the charge contribution cancels.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto series=run("<Ion>"+axis+",T=300,(1%Ar),(50%K1Cl),(50%NaCl),DEL=K,Na,Cl;");
        std::map<std::string,double> n;
        for(const auto& item:direct_state(series.points.at(0)).amounts)n[item.name]=item.moles;
        const double metal=2*(n.at("Na2")+n.at("NaK"))+n.at("K2+")+n.at("e-");
        const double halogen=2*n.at("Cl2")+n.at("Ar+");
        check(halogen>0 && std::abs(metal/halogen-1)<1e-8,"shared chlorine trace after DEL");
    }
    // With no free Cl or Cl2, the Na + K - Cl balance forces all
    // unpaired metals to zero only when its input is exactly zero.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto amounts=[](const DosPoint& point,bool exact) {
            std::map<std::string,double> n;
            for(const auto& item:direct_state(point).amounts) {
                if(exact && (item.name=="Na2" || item.name=="NaK" || item.name=="Na(c)" || item.name=="K(c)"))
                    check(item.moles==0 && !item.trace,"nonzero metal at exact chlorine balance");
                else n[item.name]=item.moles;
            }
            return n;
        };
        const auto input="<Noion>"+axis+",T=500,850,1000,1200,1500,2000,2400,3000,3500,4000,"
                         "(55%K1Cl),(35%NaCl),(10%Ar),DEL=K,Na,Cl,Cl2";
        const auto series=run(input+";");
        const auto control=run(input+",Na2,NaK,K*Na,K*K;");
        check(series.points.size()==10 && control.points.size()==10,"incomplete neutral chloride grid");
        for(size_t i=0;i<10;++i) {
            const auto n=amounts(series.points[i],true);
            const auto expected=amounts(control.points[i],true);
            check(series.points[i].catalog!=DosPoint::Catalog::nasa && n.at("NaKCl2")>0 &&
                  n.size()==expected.size() && n.at("Ar")>0,"incorrect BAS chloride products");
            for(const auto& item:expected)
                check(std::abs(n.at(item.first)-item.second)<=1e-8*item.second,"chloride amount changed after DEL");
        }
        const auto grid=run("<Noion>"+axis+",T=1000,(N0%K1Cl),(N1%NaCl),(10%Ar),"
                            "N0=40,55,80,N1=50,35,10,DEL=K,Na,Cl,Cl2;");
        check(grid.points.size()==3,"incomplete chloride composition grid");
        for(size_t i=0;i<3;++i) {
            const auto n=amounts(grid.points[i],i==1);
            if(i==1)continue;
            const double excess=i==0 ? 0x1p-50 : 0x1p-51;
            check(n.at("Na2")>0 && n.at("NaK")>0 &&
                  std::abs(2*(n.at("Na2")+n.at("NaK"))/excess-1)<1e-8,"lost positive chloride metal excess");
        }
    }
    // Chlorine in excess has no free carrier. A later feasible mixture
    // must keep its own balance regardless of the previous failure.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto all=run("<Noion>"+axis+",T=500,1000,2000,4000,(N0%K1Cl),(N1%NaCl),(10%Ar),"
                           "N0=45,55,N1=45,35,DEL=K,Na,Cl,Cl2;");
        check(all.points.size()==8,"incomplete chloride excess series");
        for(size_t i=0;i<4;++i) {
            const auto& p=all.points[i];
            check(!p.output && !p.skipped && p.error.find("Избыток Cl")!=std::string::npos &&
                  p.error.find("8.8817842e-16")!=std::string::npos &&
                  all.points[i+4].error.empty() && !all.points[i+4].skipped,
                  "infeasible chloride balance was not isolated to its own mixture");
        }
        check(dos_json(all).find("Избыток Cl")!=std::string::npos &&
              dos_report(all).find("Избыток Cl")!=std::string::npos,"chloride excess missing from reports");
    }
    // Fixing the entire inert gas removes Ar from the free equations.
    // The remaining salt balance still needs all three free elements.
    for(const std::string mode:{"Noion","Ion"}) {
        const auto series=run("<"+mode+">P=.1,T=900,(3.9948%Ar),(48.0026%K1Cl),(48.0026%NaCl),FIX=Ar-1;");
        std::map<std::string,double> n;
        for(const auto& item:direct_state(series.points.at(0)).amounts)n[item.name]=item.moles;
        const double metal=n.at("K")+n.at("Na")+2*(n.at("Na2")+n.at("NaK"))+
                           (mode=="Ion" ? n.at("K2+")+n.at("e-") : 0.);
        const double halogen=n.at("Cl")+2*n.at("Cl2")+0x1p-50;
        check(n.at("Ar")==1 && std::abs(metal/halogen-1)<1e-8,"shared chlorine after inert FIX");
    }
    // The projected RHS includes the original FIX terms before rounding
    // individual free inventories. Both metals share one chlorine pool.
    {
        const auto series=run("<Noion>P=.1,T=1100,(50%K1Cl),(50%NaCl),FIX=K-.01,Na-.01,Cl-.02;");
        std::map<std::string,double> n;
        for(const auto& item:direct_state(series.points.at(0)).amounts)n[item.name]=item.moles;
        const double excess=2*(n.at("Na2")+n.at("NaK")-n.at("Cl2"));
        check(std::abs(excess/0x1p-50-1)<1e-8,"shared chlorine excess lost after FIX");
    }
    {
        const auto series=run("<Ion>P=.1,T=300,1100,2400,(1%Ar),(50%K1Cl),(50%NaCl),DEL=Cl,FIX=K-.02,Cl2-.01;");
        check(series.points.size()==3,"missing ionized shared halide points");
        for(const auto& point:series.points) {
            std::map<std::string,double> n;
            for(const auto& item:direct_state(point).amounts)n[item.name]=item.moles;
            const double excess=n.at("Na")+2*(n.at("Na2")+n.at("NaK"))+n.at("K2+")+n.at("e-");
            check(n.at("Ar+")>0 && std::abs(excess/n.at("Ar+")-1)<1e-8 &&
                  n.at("K")==.02 && n.at("Cl2")==.01,"dominant K+ and Cl- masked trace imbalance");
        }
    }
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto bromide=run("<Ion>"+axis+",T=300,(1%Ar),(50%NaBr),(50%AlBr3),DEL=Br,FIX=Na-.02,Br2-.01;");
        std::map<std::string,double> n;
        for(const auto& item:direct_state(bromide.points.at(0)).amounts)n[item.name]=item.moles;
        check(n.at("Br2")==.01 && std::abs(n.at("Br2(c)")/(5*0x1p-53)-1)<1e-8 &&
              n.at("NaBr(c)")>4 && n.at("AlBr3(c)")>1,"trace Br2 phase removed before refinement");
        const auto fluoride=run("<Ion>"+axis+",T=300,(1%Ar),(50%LiF),(50%ZnF2),DEL=F,FIX=Li-.02,F2-.01;");
        n.clear();
        for(const auto& item:direct_state(fluoride.points.at(0)).amounts)n[item.name]=item.moles;
        check((n.at("Zn(c)")>0)==(axis=="P=.1") &&
              std::abs((n.at("Zn(c)")+n.at("Zn"))/0x1p-50-1)<1e-8,
              "unresolved zinc excess with incomplete initial basis");
    }
    // Two saturated salts compete for the same metal after a neutral FIX.
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto series=run("<"+mode+">"+axis+",T=300,500,(50%K1F),(50%K1Cl),DEL=K,FIX=F2-.01,Cl2-.01;");
        check(series.points.size()==2,"missing two-salt FIX points");
        for(const auto& pt:series.points) {
            const auto& state=direct_state(pt);
            std::map<std::string,double> n;
            for(const auto& item:state.amounts)n[item.name]=item.moles;
            check(!n.count("K") && n.at("F2")==.01 && n.at("Cl2")==.01 &&
                  std::abs(n.at("K(c)")-.04)<1e-10 && n.at("KCl(c)")>6 && n.at("KF(c)")>8 &&
                  state.max_kkt_residual<=1e-8,"shared metal balance after FIX");
        }
    }
    // F + Cl - K leaves exactly 2^-50 moles after the three FIX entries.
    // The two active salts cancel in this projection, leaving trace vapor.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto series=run("<Noion>"+axis+",T=300,(50%K1F),(50%K1Cl),FIX=K-.02,F-.01,Cl-.01;");
        const auto& state=direct_state(series.points.at(0));
        std::map<std::string,double> n;
        for(const auto& item:state.amounts)n[item.name]=item.moles;
        const double excess=2*(n.at("F2")+n.at("Cl2")+n.at("ClF"))+4*n.at("ClF3")+6*n.at("ClF5");
        const double kcl=axis.front()=='V'?1.385406479902812e-29:1.3822692465719193e-32;
        check(n.at("K(c)")==0 && std::abs(excess/0x1p-50-1)<1e-8 &&
              std::abs(n.at("KCl")/kcl-1)<1e-7,"trace vapor after shared FIX");
    }
    // The total gas rounds to FIX alone. Na2 and Cl2 remain resolvable
    // and balance each other, even though ClF5 underflows.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto series=run("<Noion>"+axis+",T=300,(50%NaF),(50%NaCl),FIX=Na-.02,F-.01,Cl-.01;");
        const auto& state=direct_state(series.points.at(0));
        std::map<std::string,double> n;
        bool trace=false;
        for(const auto& item:state.amounts) {
            n[item.name]=item.moles;
            if(item.name=="ClF5")trace=item.trace;
        }
        const double cl2=axis.front()=='V'?4.75267889935e-75:4.74191652536e-78;
        check(trace && n.at("Na(c)")==0 && std::abs(n.at("Cl2")/cl2-1)<1e-8 &&
              std::abs(n.at("Na2")/cl2-1)<1e-8,"rounded gas lost a trace balance");
    }
    // With no K atom or dimer, the only carrier of the remaining
    // potassium excess is the pure solid, even above salt saturation.
    {
        const auto series=run("<Noion>P=.1,T=1700,(50%K1F),(50%K1Cl),DEL=K,FIX=F2-.01,Cl2-.01;");
        const auto& state=direct_state(series.points.at(0));
        std::map<std::string,double> n;
        for(const auto& item:state.amounts)n[item.name]=item.moles;
        check(!n.count("K") && n.at("KCl(c)")==0 && n.at("KF(c)")==0 &&
              std::abs(n.at("K(c)")-.04-n.at("F")-n.at("Cl")-2*n.at("ClF"))<1e-12,
              "missing solid after evaporation of both salts");
    }
    // At 300 K the two bulk calcium salts consume all but 2^-51
    // moles of halogen. Both the vapor and the plasma must balance.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto series=run("<Ion>"+axis+",T=300,(1%Ar),(50%CaBr2),(50%CaI2),DEL=Br,I,FIX=Ca-.02,Br2-.02;");
        const auto& state=direct_state(series.points.at(0));
        std::map<std::string,double> n;
        for(const auto& item:state.amounts)n[item.name]=item.moles;
        check(std::abs((n.at("I2")+n.at("IBr"))/0x1p-52-1)<1e-8 &&
              n.at("Ca+")>0 && std::abs((n.at("I-")+n.at("Br-"))/n.at("Ca+")-1)<1e-9 &&
              n.at("CaBr2(c)")>2 && n.at("CaI2(c)")>1,"cold ionized salt vapor");
    }
    {
        const auto series=run("<Ion>P=.1,T=1500,(50%LiF),(50%LiI),DEL=F,I,FIX=Li-.01;");
        std::map<std::string,double> n;
        for(const auto& item:direct_state(series.points.at(0)).amounts)n[item.name]=item.moles;
        check(n.at("LiI(c)")==0 && n.at("LiF(c)")>18 && n.at("LiI")>1 &&
              n.at("Li")==.01 && std::abs(n.at("I2")-.005)<1e-7,"exhausted salt phase retained");
    }
    // Without a free potassium atom or dimer, potassium condensate
    // must balance the free halogen after KX and K2X2 cancel.
    for(const std::string axis:{"P=.1","V=1"})for(const std::string carrier:{"","(1%Ar),"}) {
        for(const std::string halogen:{"Cl","F","Br","I"})for(const std::string rule:{
            "DEL=K,"+halogen,"FIX=K-.01,"+halogen+"-.01","FIX=K-.02,"+halogen+"2-.01"}) {
            const auto series=run("<Noion>"+axis+",T=2000,"+carrier+"(100%K1"+halogen+"),"+rule+";");
            check(series.points.size()==1,"missing potassium salt point");
            const auto& state=direct_state(series.points.front());
            std::map<std::string,double> n;
            for(const auto& item:state.amounts)n[item.name]=item.moles;
            const bool atom=rule.find("K-.02")!=std::string::npos;
            const auto excess=atom ? n.at(halogen) : 2*n.at(halogen+"2");
            check(excess>0 && std::abs(n.at("K(c)")/excess-1)<1e-8 && n.at("K"+halogen)>0 &&
                  n.at("K"+halogen+"(c)")==0 && state.max_kkt_residual<=1e-8,
                  "one-sided potassium salt vapor lost its trace solid");
            if(rule.find("DEL")==0)check(!n.count("K") && !n.count(halogen),"excluded atom returned");
            else check(n.at("K")== (atom ? .02 : .01) && n.at(atom ? halogen+"2" : halogen)==.01,
                       "potassium salt FIX changed");
        }
    }
    // At equal fixed C and O2 the inventory remaining for dissociation
    // is still exactly stoichiometric, even in a diluted gas.
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto start="<"+mode+">"+axis+",T=300,700,1000,1500,(1%Ar),(100%C1O2),";
        const auto series=run(start+"FIX=C-.01,O2-.01;");
        check(series.points.size()==4,"incomplete fixed C/O2 series");
        for(const auto& pt:series.points) {
            const auto& state=direct_state(pt);
            std::map<std::string,double> n;
            for(const auto& item:state.amounts)n[item.name]=item.moles;
            check(n.at("C")==.01 && n.at("O2")==.01 && n.at("CO")>0 &&
                  n.at("O")>0 && n.at("C(c)")==0 && state.max_kkt_residual<=1e-8,
                  "fixed C/O2 changed the free gas balance");
        }
    }
    // At 300 K the free vapor is smaller than half an ulp of fixed O2.
    // Two independent condensed phases constrain the remaining inventory.
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=.1"}) {
        const auto series=run("<"+mode+">"+axis+",T=300,(100%MgO),FIX=O2-.01;");
        check(series.points.size()==1,"missing fixed oxygen point");
        const auto& state=direct_state(series.points.front());
        std::map<std::string,double> n;
        for(const auto& item:state.amounts) {
            n[item.name]=item.moles;
            if(item.name=="O3" || item.name=="O2+")check(item.trace,"missing oxygen trace");
        }
        check(n.count("O3") && n.at("O2")==.01 && std::abs(n.at("Mg(c)")-.02)<1e-12 &&
              n.at("MgO(c)")>24 && n.at("Mg")>0 && state.max_kkt_residual<=1e-8,
              "fixed oxygen lost the Mg/MgO balance");
        if(mode=="Ion")check(n.count("O2+") && n.at("Mg+")>0 &&
            std::abs(n.at("e-")/n.at("Mg+")-1)<1e-8,"wrong charge above Mg/MgO");
    }
    // A fixed carbon atom leaves an oxygen excess. With DEL instead,
    // free CO and O2 must retain the 2:1 dissociation ratio.
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto start="<"+mode+">"+axis+",T=300,450,(100%C1O2),(1%Ar)";
        for(bool fix:{false,true}) {
            const auto series=run(start+(fix?",FIX=C-.01;":",DEL=C;"));
            check(series.points.size()==2,"diluted CO2 grid incomplete");
            for(const auto& pt:series.points) {
                const auto& state=direct_state(pt);
                std::map<std::string,double> n;
                bool trace=false;
                for(const auto& item:state.amounts) {
                    n[item.name]=item.moles;
                    if(item.name=="C5")trace=item.trace;
                }
                check(state.max_kkt_residual<=1e-8 && n.at("O2")>0 && n.at("CO")>0 &&
                      trace==(fix || state.temperature_K==300),"diluted carbon trace or equilibrium lost");
                if(fix)check(n.at("C")==.01 && std::abs(n.at("O2")-.01)<1e-10,"fixed carbon oxygen excess");
                else check(!n.count("C") && std::abs(n.at("CO")/n.at("O2")-2)<1e-6,"carbon exclusion balance");
            }
        }
    }
    // The carrier is the only allowed source of Ar. Fixing all of it
    // must preserve even the small dissociation products in H2O and CO2.
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=1"})
    for(const std::string feed:{"H2O","C1O2"}) {
        const auto start="<"+mode+">"+axis+",T=300,330,500,700,850,(100%"+feed+"),(1%Ar)"+
                         (mode=="Ion"?",DEL=+1*Ar":"");
        const auto free=run(start+";");
        const auto fixed=run(start+",FIX=Ar-0.24784695351481678;");
        check(fixed.points.size()==5 && free.points.size()==5,"fixed gas molecular grid incomplete");
        for(size_t i=0;i<5;++i) {
            const auto& state=direct_state(fixed.points.at(i));
            const auto& expected=direct_state(free.points.at(i));
            std::map<std::string,double> n;
            std::set<std::string> traces;
            for(const auto& item:state.amounts) {
                n[item.name]=item.moles;
                if(item.trace)traces.insert(item.name);
            }
            if(feed=="C1O2" && i<2)check(traces.count("C5"),"cold CO2 lost its trace marker");
            check(n.at("Ar")==0.24784695351481678 && n.at(feed=="H2O"?"H2":"CO")>0 &&
                  state.max_kkt_residual<=1e-8 && state.ionized==(mode=="Ion") &&
                  std::abs(state.pressure_Pa/expected.pressure_Pa-1)<1e-8,
                  "incorrect molecular balance with fixed Ar");
            for(const auto& item:expected.amounts)
                check(item.trace==(traces.count(item.name)!=0) &&
                      (item.moles==0 ? n.at(item.name)==0 : std::abs(n.at(item.name)/item.moles-1)<1e-6),
                      "fixed Ar changed molecular dissociation");
        }
    }
    for(const std::string mode:{"Noion","Ion"}) {
        const auto end=std::string(",(25%Ar)")+(mode=="Ion"?",DEL=+1*Ar":"");
        for(const bool fix:{false,true}) {
            const auto suffix=end+(fix?",FIX=Ar-5.0065084609992994;":";");
            const auto oxides=run("<"+mode+">P=.1,T=350,(35%MgSiO3),(30%CaSiO3),(35%Al2SiO5)"+suffix);
            const auto& state=direct_state(oxides.points.at(0));
            // (O - Mg - Ca - 2Si - 3Al/2)/2 from the binary64 feed.
            std::map<std::string,double> n;
            bool trace=false;
            for(const auto& item:state.amounts) {
                n[item.name]=item.moles;
                if(item.name=="Si3")trace=item.trace;
            }
            check(trace && std::abs(n.at("O2")/0x1.4p-50-1)<1e-8 && state.max_kkt_residual<=1e-8,
                  "silicate excess masked by bulk phases");
            const auto carbonates=run("<"+mode+">P=.7,T=300,450,(35%CaC1O3),(30%MgC1O3),(35%Na2C1O3)"+suffix);
            for(const auto& pt:carbonates.points) {
                const auto& result=direct_state(pt);
                n.clear();
                for(const auto& item:result.amounts)n[item.name]=item.moles;
                check(n.at("MgO(c)")>0 && n.at("CO2")>0 &&
                      std::abs(n.at("MgO(c)")-n.at("CO2")-0x1p-50)<1e-8*n.at("CO2") &&
                      result.max_kkt_residual<=1e-8,"trace carbonate balance lost in phase refinement");
            }
        }
    }
    for(bool fix:{false,true}) {
        const auto oxides=run(std::string("<Ion>P=.7,T=450,(35%MgSiO3),(30%CaSiO3),(35%Al2SiO5),(25%Ar),DEL=+1*Ar")+
                              (fix?",FIX=Ar-5.0065084609992994;":";"));
        const auto& state=direct_state(oxides.points.at(0));
        check(std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.name=="Si3" && a.trace;}),
              "trace fraction omitted the fixed gas from the total");
        const auto carbonates=run(std::string("<Ion>V=1,T=330,(35%CaC1O3),(30%MgC1O3),(35%Na2C1O3),(1%He),DEL=+1*He")+
                                  (fix?",FIX=He-2.4736384229583406;":";"));
        const auto& mix=direct_state(carbonates.points.at(0));
        std::map<std::string,double> n;
        for(const auto& item:mix.amounts)n[item.name]=item.moles;
        // Exact (O - Mg - Ca - Na/2 - 2C)/2 after mass normalization.
        check(std::abs(n.at("O2")/0x1p-50-1)<1e-8 && n.at("CO")<1e-23 && mix.max_kkt_residual<=1e-8,
              "free carrier masked the oxygen excess in four condensed phases");
    }
    // Prescribing the entire neutral Ar inventory leaves the same free
    // problem as automatic Ar with no other allowed carrier of that element.
    for(const std::string mode:{"Noion","Ion"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto start="<"+mode+">"+axis+",T=500,850,1000,1300,1800,"+
            silicates.substr(0,silicates.size()-1);
        const auto free=run(start+(mode=="Ion"?",DEL=+1*Ar;":";"));
        const auto fixed=run(start+",FIX=Ar-0.24784695351481678;");
        check(fixed.points.size()==5 && free.points.size()==5,"incomplete fixed Ar series");
        for(size_t i=0;i<5;++i) {
            const auto& state=direct_state(fixed.points[i]);
            const auto& expected=direct_state(free.points[i]);
            std::map<std::string,double> n;
            for(const auto& item:state.amounts)n[item.name]=item.moles;
            check(n.at("Ar")==.24784695351481678 && n.size()==expected.amounts.size() &&
                  state.max_kkt_residual<=1e-8 && state.ionized==(mode=="Ion"),"invalid fixed Ar equilibrium");
            for(const auto& item:expected.amounts)
                check(std::abs(n.at(item.name)-item.moles)<1e-8,"independent FIX changed silicates");
        }
    }
    const auto carrier=run("<Noion>P=.1,T=1000,1800,(35%MgSiO3),(30%CaSiO3),(35%Al2SiO5),(1%Ar),FIX=Ar-0.24784695351481678;");
    for(size_t i=0;i<2;++i) {
        const auto& state=direct_state(carrier.points.at(i));
        double vapor=0,sio=0;
        for(const auto& item:state.amounts) {
            if(!item.condensed && item.name!="Ar")vapor+=item.moles;
            if(item.name=="SiO")sio=item.moles;
        }
        check(std::abs(vapor/(i==0?2.22628316992e-16:1.21674576217e-7)-1)<1e-8 &&
              std::abs(sio/(i==0?3.09773786745e-22:7.1707793634e-8)-1)<1e-8,"free vapor with fixed Ar");
    }
    // A small positive gas amount in these two feeds can be missed
    // by rounding the LP right-hand side in the opposite column order.
    for(const std::string input:{"P=.7,T=1300,(35%Na2SiO3),(30%K2SiO3),(35%Li2SiO3);",
                                 "P=.7,T=500,(35%CaC1O3),(30%MgC1O3),(35%Na2C1O3);"}) {
        const auto automatic=run("<Noion>"+input);
        auto names=automatic.points.at(0).candidates;
        std::reverse(names.begin(),names.end());
        auto job=parse_dos("<Noion<Incomp>"+input+"\nO,100,200,25,5,0,0,0,0,0,0;\nEND");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions options;
        options.candidates=names;
        const auto manual=execute_dos(job,options,nasa_species());
        const auto v=direct_state(automatic.points[0]).properties.ideal_gas_volume_m3;
        check(v>0 && v<1e-14 &&
              std::abs(direct_state(manual.points.at(0)).properties.ideal_gas_volume_m3/v-1)<1e-8,
              "trace vapor depends on candidate order");
    }
    const auto dry=run("<Noion>P=.7,T=500,850,1000,(35%NaF),(30%LiF),(35%K1F);");
    check(dry.points.size()==3,"missing fully condensed fluoride result");
    for(const auto& point:dry.points)
        check(direct_state(point).properties.ideal_gas_volume_m3==0,"spurious vapor in fluoride mixture");

    const auto minerals=run("<Noion>V=1,T=1000,1737,1738,1800,(35%MgSiO3),(30%CaSiO3),(35%Al2SiO5),(1%Ar);");
    check(minerals.points.size()==4,"mineral grid incomplete");
    for(size_t i=0;i<4;++i) {
        const auto& state=direct_state(minerals.points[i]);
        std::map<std::string,double> n;
        for(const auto& item:state.amounts)n[item.name]=item.moles;
        check((i<2 ? n.at("MgSiO3(c)")>3 && n.at("Mg2SiO4(c)")==0
                   : n.at("MgSiO3(c)")==0 && n.at("Mg2SiO4(c)")>1.7) &&
              n.at("SiO2(c)")>2 && n.at("Al2O3(c)")>2 && n.at("CaSiO3(c)")>2,
              "incorrect phase selection across magnesium silicate transition");
    }
    for(const bool ion:{false,true}) {
        const auto pressure=run(std::string(ion?"<Ion>":"<Noion>")+"P=.7,T=850,1500,1700,"+silicates);
        check(pressure.points.size()==3,"missing pressure grid");
        for(const auto& point:pressure.points) {
            const auto& state=direct_state(point);
            check(state.ionized==ion && state.max_kkt_residual<=1e-8 &&
                  state.properties.ideal_gas_volume_m3>0,"invalid silicate pressure result");
        }
    }
}

void check_gap_hints(const std::filesystem::path& path) {
    // At 320 and 500 K the inputs lie on opposite sides of a small hole
    // between two BAS fits. A single 300-1000 K retry cannot cover both.
    for(const bool volume:{false,true}) {
        auto job=parse_dos(volume
            ? "<Noion>V=1,S=3.337423183878053,3.5656040168904224,(50%Na1Cl),(50%Ar),FIX=K*Na1Cl-.5;"
            : "<Noion>P=.1,S=4.097238191677206,4.543879019498455,(50%Li1F),(50%Ar),FIX=K*Li1F-.5;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto first=execute_dos(job,{},nasa_species());
        check(first.points.size()==2,"gap test lost a target");
        for(size_t i=0;i<2;++i) {
            const auto& original=first.points[i];
            const auto& hint=original.temperature_hint;
            const double expected=i==0?320:500;
            check(!original.error.empty() && !original.ps_result && !original.vs_result &&
                  hint && !hint->nasa_fallback && std::abs(hint->temperature_K-expected)<.001,
                  "missing BAS hint on one side of a gap");
            DosOptions retry;
            retry.t_min=hint->lower_K;
            retry.t_max=hint->upper_K;
            retry.temperature_bounds_explicit=true;
            const auto repeated=execute_dos(job,retry,nasa_species());
            const auto& point=repeated.points.at(i);
            check(point.error.empty() && !point.temperature_hint && !repeated.points.at(1-i).temperature_hint &&
                  (volume?point.vs_result.has_value():point.ps_result.has_value()),"gap hint not reproducible");
            const auto& state=volume?point.vs_result->tv_result:point.ps_result->tp_result;
            check(std::abs(state.temperature_K-hint->temperature_K)<1e-6,"gap hint changed on replay");
        }
        check(first.points[0].temperature_hint->upper_K<first.points[1].temperature_hint->lower_K,
              "hint spanned a gap in the BAS data");
    }
}

// Compact reference values from DOSBox runs of the demonstration inputs.
// Use the installed catalog only. Keep the executable, BAS and reports local.
void check_remaining_alkali(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    for(const std::string metal:{"K","Na"}) {
        const std::string other=metal=="K"?"Na":"K";
        const std::string feed=std::string(",T=")+(metal=="K"?"2250":"2301")+
            ",(50%Ar),(50%"+metal+"),(N0%"+other+"),N0=0,5,0,MX2=K*"+other+",K*"+metal;
        for(const std::string mode:{"Ion","Noion"})for(const std::string axis:{"P=.1,50,.1","V=1,.01,1"}) {
            const auto source="<"+mode+">"+axis+feed;
            const auto series=run(source+";");
            const auto excluded=run(source+",DEL=K*"+other+";");
            check(series.points.size()==9 && excluded.points.size()==9,"missing rows in MX alkali series");
            for(const auto* report:{&series,&excluded}) {
                for(std::size_t i=0;i<9;++i) {
                    const auto& p=report->points[i];
                    if(i/3==1 && report==&series) {
                        check(!p.error.empty() && !p.output,"two-component solution lost phase requirement");
                    } else if(i%3==1) {
                        check(!p.output && p.error.find("отсутствие конденсата")!=std::string::npos,
                              "unidentified alkali condensate accepted at high pressure");
                    } else {
                        const auto& s=direct_state(p);
                        check(amount(s,metal+"(c)")==0 && warned(p,"чистый конденсат") &&
                              (i/3==1 || s.properties.enthalpy_J==direct_state(series.points[0]).properties.enthalpy_J),
                              "inactive component affected pure-phase equilibrium");
                    }
                }
            }
        }
    }
    const auto fixed=run("<Noion>P=.1,T=2250,(3.90983%K),(2.298977%Na),(93.791193%Ar),FIX=Na-1,MX1=K*Na,K*K;");
    const auto& p=fixed.points.at(0);
    check(amount(direct_state(p),"Na")==1 && amount(direct_state(p),"K(c)")==0 &&
          warned(p,"чистый конденсат"),"fully fixed Na still counted as a component of MX1");
}

void check_oxide_mx(const std::filesystem::path& path) {
    const std::string feed="[Si]=1,[O]=3,[Fe]=2,[Mn]=1,[Ni]=1,[Ar]=4,";
    const std::string pair="MX1=K*SiO2,K*FeO,MX2=K*Mn,K*Fe,K*Ni;";
    const auto prepare=[&](const std::string& input) {
        auto job=parse_dos("<Noion>"+input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return job;
    };
    const auto run=[&](const std::string& input) {
        return execute_dos(prepare(input),{},nasa_species());
    };
    auto direct=prepare("P=.1,T=600,"+feed+pair);
    check(bool(direct.mx_catalog),"oxide pair missing BAS catalog");
    if(!direct.mx_catalog->sha256)return; // No file fingerprint on this platform.
    for(const bool volume:{false,true}) {
        const auto report=run(std::string(volume?"V=.1":"P=.1")+",T=600,850,1000,1200,1400,2400,3300,"+feed+pair);
        const auto text=dos_report(report),json=dos_json(report);
        check(report.status=="partial" && report.points.size()==7 &&
              text.find("ЧАСТИЧНЫЙ РЕЗУЛЬТАТ. Для фазы компонента MX")!=std::string::npos &&
              text.find("Fe.947O")!=std::string::npos && json.find("\"status\":\"partial\",\"result\":")!=std::string::npos,
              "unverified oxide group lost partial status");
        // DOS ASTRA, PrM, mol/kg. At 3300 K and fixed P the group disappears.
        const double expected[]={.000026,.0009864,.0036455,.0126074,volume?.0306739:.0306783,
                                 volume?.473304:.856953,volume?2.04613:0.};
        for(std::size_t i=0;i<report.points.size();++i) {
            const auto& point=report.points[i];
            const auto& state=direct_state(point);
            check(point.partial_mx && !point.has_full_result() &&
                  std::any_of(point.warnings.begin(),point.warnings.end(),[](const auto& w) {
                      return w.find("MX1")!=std::string::npos && w.find("фазу FeO")!=std::string::npos;
                  }) && std::abs(amount(state,"FeO(c)")-expected[i])<2e-7+1.5e-4*expected[i] &&
                  std::all_of(state.element_residuals_mol.begin(),state.element_residuals_mol.end(),
                              [](double r){return std::abs(r)<1e-9;}) && state.max_kkt_residual<1e-9,
                  "oxide pair lost warning, equilibrium or balance");
        }
    }
    const auto flipped=run("P=.1,T=600,1600,1996,1200,"+feed+"MX2=K*FeO,K*SiO2,MX1=K*Mn,K*Fe,K*Ni;");
    check(flipped.points.size()==4 && flipped.points[0].partial_mx &&
          flipped.points[1].error.find("MX1")!=std::string::npos && !flipped.points[1].partial_mx &&
          !flipped.points[2].error.empty() && !flipped.points[2].partial_mx && flipped.points[3].partial_mx &&
          dos_json(flipped).find("MX2. Для SiO2")!=std::string::npos,
          "oxide pair bypassed other phase checks or blocked later states");
    const auto gap=[](const DosJob& job) {
        return mx_catalog_gap(job,{},{{job.elements},{}},nullptr,600.).find("Fe.947O")!=std::string::npos;
    };
    auto altered=std::make_shared<DosMxCatalog>(*direct.mx_catalog);
    altered->sha256=std::string(64,'0');
    direct.mx_catalog=altered;
    check(gap(direct) && gap(prepare("P=.1,T=600,"+feed+"MX1=K*SiO2,K*FeO,K*Ar2;")) &&
          gap(prepare("P=.1,T=600,"+feed+"DEL=K*SiO2,"+pair)),
          "oxide exception accepted a different catalog, extra or excluded component");
    const auto inverse=prepare("P=.1,I=-2630,"+feed+"MX1=K*FeO,K*SiO2;");
    check(gap(inverse),"oxide exception entered inverse search");
}

void check_lime_solution(const std::filesystem::path& path) {
    const std::string feed=",(50%SiO2),(30%Al2O3),(20%CaO),";
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    // Section 5.5 of INSTR.DOC, with the original MX1 component order.
    const auto example=run("<PRP<LAST<1-5<10-10>Dat=15.08.90,var=ТЕСТ,P=.1,T=3000"+
                           feed+"MX1=k*SiO2,k*Al2O3,k*CaO;");
    check(example.job.mx_catalog && example.points.size()==1,"missing MX catalog for the manual example");
    if(!example.job.mx_catalog->sha256)return;
    const auto& state=direct_state(example.points.front());
    check(example.points.front().partial_mx && !example.points.front().has_full_result() &&
          std::abs(amount(state,"CaO(c)")-.0617597)<1e-5 && std::abs(amount(state,"CaSiO3(c)")-3.50461)<.00015 &&
          dos_json(example).find("CaO включён")!=std::string::npos && dos_report(example).find("CaO включён")!=std::string::npos,
          "ternary oxide solution or phase caveat missing");
    for(const std::string mode:{"Ion","Noion"}) {
        const auto near=run("<"+mode+">P=.1,T=3150,3172,3180,3200"+feed+"MX1=K*SiO2,K*Al2O3,K*CaO;");
        check(near.points.size()==4 && near.points[0].partial_mx && near.points[1].partial_mx &&
              near.points[2].has_full_result() && near.points[3].has_full_result(),
              "ternary restart changed the CaO phase check");
        const auto& cold=direct_state(near.points[0]);
        check(std::abs(cold.pressure_Pa-1e5)<1e-8 && std::abs(amount(cold,"CaO(c)")-.0719157)<1e-5 &&
              std::abs(amount(cold,"CaSiO3(c)")-3.49446)<.00015 && cold.max_kkt_residual<1e-9 &&
              cold.properties.ideal_gas_volume_m3>0 && cold.properties.ideal_gas_volume_m3<1e-12 &&
              direct_state(near.points[3]).properties.ideal_gas_volume_m3>.5,
              "ternary restart must recompute the requested pressure including trace vapor");
        const auto report=run("<"+mode+">V=.1,T=2200,2400,2600,2800,3000,3100,3200,3300"+
                              feed+"MX2=K*CaO,K*Al2O3,K*SiO2;");
        check(report.status=="partial" && report.points.size()==8 && !report.points[0].partial_mx &&
              report.points[0].error.find("MX2")!=std::string::npos,"accepted solid alumina or stopped the series");
        // DOS ASTRA, V = 0.1 m3/kg. Pure CaO is liquid at the last two temperatures.
        const double pressure[]={197.3,1400.7,7435.3,31239.2,59416.9,108036,188201};
        for(std::size_t i=1;i<report.points.size();++i) {
            const auto& point=report.points[i];
            const auto& s=direct_state(point);
            const bool assumed=i<=5;
            check(point.partial_mx==assumed && point.has_full_result()!=assumed &&
                  std::any_of(point.warnings.begin(),point.warnings.end(),[](const auto& w) {
                      return w.find("MX2")!=std::string::npos && w.find("CaO включён")!=std::string::npos;
                  })==assumed && s.ionized==(mode=="Ion") && std::abs(s.pressure_Pa/pressure[i-1]-1)<.0002 &&
                  std::abs(s.properties.ideal_gas_volume_m3-.1)<1e-11 &&
                  std::abs(s.charge_residual_mol)<1e-9 && s.max_kkt_residual<1e-9 &&
                  std::all_of(s.element_residuals_mol.begin(),s.element_residuals_mol.end(),
                              [](double x){return std::abs(x)<1e-9;}),"ternary volume, phase or balance");
        }
    }
}

void check_unknown_mx_condensate(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    const std::string feed="<Noion>V=.01,T=1300,(99%K68.1Na31.9),(1%Ar),";
    const std::string na="K*Na(1.414$0.001125$0$0)",k="K*K(.262$.000878$0$0)";
    // Ni(c) exists in the installed catalog. It must not be dropped
    // because NASA lacks that record or a phase check could fail later.
    auto third=parse_dos("<Noion>V=.01,T=1300,(98%K68.1Na31.9),(1%Ar),(1%Ni),MX1="+na+","+k+",K*Ni;");
    apply_local_astra_catalog(third,path.parent_path()/"data"/"unused-index-test.txt");
    check(third.mx_catalog && find_species(third.mx_catalog->species,"Ni(c)").condensed,
          "empirical third component missing from test catalog");
    bool refused=false;
    try {(void)execute_dos(third,{},nasa_species());}
    catch(const std::runtime_error& error) {
        refused=std::string(error.what()).find("неидеальный MX")!=std::string::npos;
    }
    check(refused,"known third component dropped from empirical MX");
    const auto control=run(feed+"MX1="+na+","+k+";");
    check(control.job.mx_catalog && control.points.size()==1 && control.points[0].empirical_mx_result,
          "empirical MX control missing");
    const auto& reference=*control.points[0].empirical_mx_result;
    for(const auto& mx:{"MX1="+na+",K*Ar2,"+k, "MX1="+na+","+k+",MX2=K*Ar2",
                        "MX1="+na+","+k+",K*Ar2,DEL=+2*Ar"}) {
        const auto test=run(feed+mx+";");
        check(test.job.mx_catalog && test.points.size()==1 && test.points[0].empirical_mx_result &&
              std::count_if(test.warnings.begin(),test.warnings.end(),[](const auto& w) {
                  return w.find("отсутствует в базе")!=std::string::npos && w.find("K*Ar2")!=std::string::npos;
              })==1,"missing empirical MX component changed the catalog or lost its warning");
        const auto& state=*test.points[0].empirical_mx_result;
        check(state.pressure_Pa==reference.pressure_Pa && state.correction_J_mol==reference.correction_J_mol &&
              state.amounts.size()==reference.amounts.size(),"empirical MX correction changed");
        for(std::size_t i=0;i<state.amounts.size();++i)
            check(state.amounts[i].name==reference.amounts[i].name && state.amounts[i].moles==reference.amounts[i].moles,
                  "missing empirical component changed composition");
    }
    for(const std::string axis:{"P=.1","V=.1"}) {
        const auto start="<Noion>"+axis+",T=850,1200,2400,[Mn]=1,[Ni]=1,[Fe]=1,[Ar]=2,MX1=K*Mn,K*Fe,K*Ni";
        const auto plain=run(start+";");
        const auto extra=run(start+",K*Ar2;");
        check(extra.job.mx_catalog && extra.points.size()==3 && plain.points.size()==3 &&
              std::count_if(extra.warnings.begin(),extra.warnings.end(),[](const auto& w) {
                  return w.find("отсутствует в базе")!=std::string::npos && w.find("K*Ar2")!=std::string::npos;
              })==1,"missing MX component switched the base or lost its warning");
        for(std::size_t i=0;i<3;++i) {
            const auto& expected=direct_state(plain.points[i]);
            const auto& actual=direct_state(extra.points[i]);
            check(expected.properties.enthalpy_J==actual.properties.enthalpy_J &&
                  expected.amounts.size()==actual.amounts.size(),"unknown MX component changed the state");
            for(const auto& item:expected.amounts)
                check(item.moles==amount(actual,item.name),"unknown MX component changed equilibrium");
        }
    }
}

void check_dos_examples(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos(input);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };

    // A pressure series can alternate between zero and positive gas volume.
    // Only the all-condensed point needs to fall back to mol/kg.
    for(const std::string mode:{"PrC","PrR","PrP"})for(const std::string ion:{"Ion","Noion"}) {
        const auto report=run("<"+ion+"<"+mode+">P=.1,T=500,1500,(100%Na),DEL=Na2;");
        const auto text=dos_report(report);
        const auto solid=text.find("Газовой фазы нет. Состав в моль/кг.");
        const auto units=mode=="PrC"?"частиц/см³":mode=="PrR"?"объёмная доля":"парциальное давление";
        check(report.points.size()==2 && amount(direct_state(report.points[0]),"Na(c)")>43 &&
              amount(direct_state(report.points[1]),"Na")>43 && solid!=std::string::npos &&
              text.find("СОСТАВ, моль/кг",solid)!=std::string::npos && text.find(units,solid)!=std::string::npos,
              "gas-free point suppressed requested gas units in subsequent point");
    }
    // A missing neutral DEL cannot suppress BAS for the other ALPHA rows.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto source="<Noion>"+axis+",T=6500,1000,3000,FUEL=(Ni),OX=(O2),ALPHA=1,2";
        const auto expected=run(source+";");
        const auto report=run(source+",DEL=Ar9,He9;");
        check(report.points.size()==6 && report.job.local_astra_catalog_source=="ASTRA.BAS" &&
              report.excluded_species.empty() && std::count_if(report.warnings.begin(),report.warnings.end(),
                  [](const auto& w){return w.find("пропущено.")!=std::string::npos && w.find("DEL=")!=std::string::npos;})==2,
              "skipping unknown DEL changed the FUEL/OX catalog");
        for(size_t i=0;i<6;++i) {
            const auto& p=report.points[i];
            const auto& ref=expected.points.at(i);
            check(p.candidates==ref.candidates && p.error==ref.error && p.catalog==ref.catalog,
                  "skipped FUEL/OX exclusion changed fallback");
            if(i%3)check(direct_state(p).properties.enthalpy_J==direct_state(ref).properties.enthalpy_J,
                         "valid nickel point lost after a missing fuel product");
        }
    }
    // At 1690 K only the row with silicon needs NASA. Cu requires BAS.
    for(const std::string mode:{"Ion","Noion"})for(bool reverse:{false,true}) {
        const auto source="<"+mode+">P=.1,T=1200,1690,1750,[Ar]=1,[Si]=N0,[Cu]=N1,";
        const auto series=run(source+(reverse?"N0=0,1,N1=1,0":"N0=1,0,N1=0,1")+",MX1=K*Si;");
        check(series.points.size()==6 && series.job.mx_catalog,"missing Si/Cu MX series");
        const auto& cu=series.points.at(reverse?1:4);
        const auto& si=series.points.at(reverse?4:1);
        check(si.catalog==DosPoint::Catalog::nasa && warned(si,"NASA") &&
              cu.catalog==DosPoint::Catalog::bas && !warned(cu,"NASA") &&
              (mode=="Ion"?!cu.ion_species_sources.empty():!cu.astra_intervals.empty()) &&
              amount(direct_state(cu),"Cu(c)")>9 && std::abs(direct_state(cu).properties.enthalpy_J/1000-798.624)<.01,
              "unrelated MX composition forced copper onto NASA");
    }
    // No mixing term for a singleton. Check stable gas against the BAS
    // condensate, then reject the higher pressure at which it is present.
    for(const std::string mode:{"Ion","Noion"})for(const std::string metal:{"K","Na"}) {
        for(const std::string axis:{"P=.1,50,.1","V=1,.01,1"}) {
            const auto series=run("<"+mode+">"+axis+",T="+(metal=="K"?"2250":"2301")+
                                  ",(50%Ar),(50%"+metal+"),MX1=K*"+metal+";");
            check(series.job.mx_catalog && series.points.size()==3,"singleton MX lost BAS");
            const auto& p=series.points[0];
            const auto& state=direct_state(p);
            check(amount(state,metal+"(c)")==0 && warned(p,"чистый конденсат") &&
                  (mode=="Ion"?!p.ion_species_sources.empty():!p.astra_intervals.empty()) &&
                  !series.points[1].output && series.points[1].error.find("отсутствие конденсата")!=std::string::npos &&
                  direct_state(series.points[2]).properties.enthalpy_J==state.properties.enthalpy_J,
                  "unverified MX phase allowed or affected a later gas point");
            if(mode=="Noion" && axis.front()=='P')
                check(std::abs(amount(state,metal)-(metal=="K"?12.7884:21.6783))<.0002 &&
                      std::abs(state.properties.enthalpy_J/1000-(metal=="K"?2166.22:3763.54))<.03,
                      "pure-phase stability result differs from DOSBox");
        }
    }

    // DEMO1: normalize the 106 input parts before replacing the specified I.
    const auto acetylene=run("<inSI<prte<prm<ion>\r\nvar=demo1,p=.1,I=0,(26%C2H2[226.75]),(80%O2[0]);");
    const auto& point=acetylene.points.at(0);
    check(point.output && point.output->snapshot && acetylene.implicit_astra_electron,
          "DEMO1 missing automatic ionized BAS solution");
    const auto& hp=std::get<SingleSnapshot>(point.output->snapshot->result).hp_result.value();
    check(std::abs(hp.target_enthalpy_J-226750.*26/106)<1e-8 &&
          std::abs(hp.tp_result.temperature_K-3173.24)<.02 &&
          std::abs(amount(hp.tp_result,"CO")-11.8128)<.001 &&
          std::abs(amount(hp.tp_result,"H2O")-5.72481)<.001 &&
          dos_report(acetylene).find("H, ккал/кг = 13.293")!=std::string::npos,"DEMO1 composition or units");

    // DEMO2 and EXAMPLE1 share the first three states. Explicit and default
    // ionization must select the same products despite the print directives.
    const auto full=run("<Insi<Prsi<Ion<Step<Prm<Pr0> VAR=Gas properties,p=.01,T=4000,-500,2000,(20%C1O2),(80%O2);");
    const auto short_run=run("<Step<Prfull>VAR=Gas properties,p=.01,T=4000,-500,3000,(20%C1O2),(80%O2);");
    check(full.points.size()==5 && short_run.points.size()==3 &&
          full.implicit_astra_electron && short_run.implicit_astra_electron,"DEMO2/EXAMPLE1 series");
    const double co[]={4.49076,4.1648,2.61417,.519767,.0205337};
    for(size_t i=0;i<5;++i) {
        const auto& state=direct_state(full.points.at(i));
        check(state.temperature_K==4000-500*i && std::abs(amount(state,"CO")-co[i])<.001 &&
              amount(state,"e-")>0 && std::abs(state.charge_residual_mol)<1e-8,"DEMO2 descending Step");
        if(i==0)check(std::abs(amount(state,"e-")-.0000224)<5e-8,"EXAMPLE1 electron amount");
        if(i<3) {
            const auto& other=direct_state(short_run.points.at(i));
            check(full.points[i].candidates==short_run.points[i].candidates &&
                  state.amounts.size()==other.amounts.size(),"EXAMPLE1 candidate list");
            for(const auto& item:state.amounts)
                check(item.moles==amount(other,item.name),"print mode changed EXAMPLE1 equilibrium");
        }
    }

    // The manual uses the same feed to illustrate DEL and FIX. DEL=N2
    // removes the neutral gas, not N2+ or the other nitrogen carriers.
    for(const std::string mode:{"","<Ion>","<Noion>"}) {
        const auto feed=mode+"P=2,I=1573,(100%N2H4),";
        const auto excluded=run(feed+"DEL=N2;");
        const auto& original=excluded.points.at(0);
        const auto& hint=original.temperature_hint;
        check(!original.error.empty() && hint && !hint->nasa_fallback &&
              hint->lower_K==700 && hint->upper_K==1900,"DEL=N2 manual example lost BAS retry");
        DosOptions opts;
        opts.t_min=hint->lower_K;
        opts.t_max=hint->upper_K;
        opts.temperature_bounds_explicit=true;
        const auto retry=execute_dos(excluded.job,opts,nasa_species());
        const auto fixed=run(feed+"FIX=N1H3-19.503;");
        for(const auto* report:{&retry,&fixed}) {
            const bool del=report==&retry;
            const auto& p=report->points.at(0);
            check(p.error.empty() && p.output && p.output->snapshot &&
                  report->job.local_astra_catalog_source=="ASTRA.BAS","manual DEL/FIX result missing");
            const auto& state=std::get<SingleSnapshot>(p.output->snapshot->result).hp_result.value().tp_result;
            const auto has=[&](const char* name) {
                return std::find(p.candidates.begin(),p.candidates.end(),name)!=p.candidates.end();
            };
            check(has("N2")!=del && has("N2+")== (mode!="<Noion>") && has("HN3") &&
                  std::abs(state.temperature_K-(del?800.655:1238.34))<.01 &&
                  std::abs(state.charge_residual_mol)<1e-8 && state.max_kkt_residual<=1e-8,
                  "manual DEL/FIX selection or equilibrium");
            if(del)check(std::abs(state.temperature_K-hint->temperature_K)<1e-6 &&
                         std::abs(amount(state,"HN3")-7.80151)<.0001,"manual DEL=N2 product");
            else check(std::abs(amount(state,"NH3")-19.503)<1e-10,"manual FIX amount changed");
        }
    }

    // Composition examples in INSTR.DOC, evaluated in DOSBox at the
    // indicated pressures or volumes. No explicit product list is supplied.
    struct Example {
        const char* input;
        size_t count;
        const char* first;
        double low;
        const char* second;
        double high;
    };
    for(const auto& sample:std::vector<Example>{
        {"<Ion>P=.1,T=500,4000,[NA]=1,[N]=1,[O]=5;",41,"NaNO3(c)",8.54749,"Na+",.213866},
        {"<Noion>V=1,T=1000,3000,(1%AL2SIO5),(3%O2),(5%MGO);",28,"MgAl2O4(c)",.685676,"MgO",.0971079},
        {"<Noion>P=.1,T=1000,3000,[N]=27.324,[CL]=75.02,[P]=.056;",15,"PCl3",.0183946,"Cl",24.1918},
        {"<Ion>V=1,T=1200,3500,(75%N53.91O14.48AR0.3204),(25%C1H1.956);",129,"C(c)",7.209,"HCN",2.25994},
        {"<Ion>V=1,T=3000,4000,(75%Al[0.0$2700]),(15%NaCl[-7031$2165]),\r\n"
         "(1%MgC1O3[-13001$2960]),(3%CuS1O4[-4831.2$3600]);",153,"Al(c)",14.63,"e-",.0289114}
    }) {
        const auto report=run(sample.input);
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==2,
              "manual composition series");
        for(size_t i=0;i<2;++i) {
            const auto& p=report.points.at(i);
            const auto& state=direct_state(p);
            check(p.candidates.size()==sample.count && state.max_kkt_residual<=1e-8 &&
                  std::abs(state.charge_residual_mol)<1e-8,"manual composition automatic selection");
            check(std::abs(amount(state,i?sample.second:sample.first)-(i?sample.high:sample.low))<.0005,
                  "manual composition equilibrium");
        }
    }

    // EXAMPLE2 lists even the absent phases. Compare its entire candidate set
    // and gas and condensate amounts from a five-point DOSBox series.
    const auto alloy=run("<NOION<PRFULL>var=Alloy,P=.1,T=3000,3050,3100,3150,3200,"
                         "(36.5%Si),(5%Ar),(63.5%Ca8 P4 O37.28 Nb2 Fe7.14 Si3.57);");
    const std::set<std::string> products={
        "O","O2","O3","Ar","P(c)","P","P2","P3","P4","PO","PO2","P2O3","P2O4","P2O5","P3O6",
        "P4O6","P4O7","P4O8","P4O9","P4O10(c)","P4O10","Si(c)","Si","Si2","Si3","SiO","SiO2(c)","SiO2",
        "Fe(c)","Fe","FeO(c)","FeO","FeO2","Fe2O3(c)","Fe3O4(c)","Fe2SiO4(c)","Nb(c)","Nb","NbO(c)",
        "NbO","NbO2(c)","NbO2","Nb2O5(c)","Ca(c)","Ca","Ca2","CaO(c)","CaO","CaP2O6(c)","Ca2P2O7(c)",
        "Ca3P2O8(c)","CaSiO3(c)","Ca2SiO4(c)","Ca3Si2O7(c)"};
    const double sio[]={13.0486,13.0434,13.0366,13.0277,13.0164};
    const double nb[]={.69804,.696466,.694108,.690638,.685623};
    check(alloy.job.local_astra_catalog_source=="ASTRA.BAS" && alloy.points.size()==5,"EXAMPLE2 BAS series");
    for(size_t i=0;i<5;++i) {
        const auto& names=alloy.points[i].candidates;
        check(names.size()==54 && std::set<std::string>(names.begin(),names.end())==products,
              "EXAMPLE2 candidate list");
        const auto& state=direct_state(alloy.points[i]);
        check(state.temperature_K==3000+50*i && state.pressure_Pa==100000 &&
              std::abs(amount(state,"SiO")-sio[i])<.0004 && std::abs(amount(state,"Nb(c)")-nb[i])<.00002,
              "EXAMPLE2 gas or condensate amount");
        check(state.max_kkt_residual<=1e-8,"EXAMPLE2 equilibrium");
        for(double residual:state.element_residuals_mol)
            check(std::abs(residual)<=1e-8,"EXAMPLE2 element balance");
    }

    // The small gap between sodium fits forces just the middle FUEL/OX
    // point onto NASA. FIX must follow the active phase in that catalog.
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto base="<Noion>"+axis+",T=371,371.01,371.02,FUEL=(Na1";
        for(const std::string element:{"C","K","Mg"}) {
            const std::string phase=element=="C"?"C(gr)":element=="K"?"K(L)":"Mg(cr)";
            const auto input=base+element+"1Ar),OX=(O2),ALPHA=1,"+
                (element=="C"?"DEL=Na2,":"")+"FIX=K*"+element+"-.1"+(element=="Mg"?",Na-.01;":";");
            const auto series=run(input);
            const auto nasa=execute_dos(parse_dos(input),{},nasa_species());
            check(series.points.size()==3 && nasa.points.size()==3 &&
                  series.fixed_species.at(0).first==element+"(c)","FUEL/OX lost shared BAS assignment");
            for(size_t i:{0u,2u}) {
                const auto& p=series.points[i];
                check(p.catalog==DosPoint::Catalog::bas && p.fixed_species.empty() &&
                      std::abs(amount(direct_state(p),element+"(c)")-.1)<1e-12,
                      "FUEL/OX phase fallback changed a neighboring BAS point");
            }
            const auto& p=series.points[1];
            const auto& state=direct_state(p);
            const auto& expected=direct_state(nasa.points[1]);
            check(p.catalog==DosPoint::Catalog::nasa && warned(p,"NASA") &&
                  p.fixed_species.size()==series.fixed_species.size() && p.fixed_species.at(0).first==phase &&
                  std::abs(amount(state,phase)-.1)<1e-12 && p.candidates==nasa.points[1].candidates &&
                  state.properties.enthalpy_J==expected.properties.enthalpy_J && state.pressure_Pa==expected.pressure_Pa,
                  "FUEL/OX phase FIX differs from direct NASA point");
            if(element=="Mg")check(std::abs(amount(state,"Na")-.01)<1e-12,"NASA phase fallback lost gas FIX");
        }
        const auto single=run("<Noion>"+axis+",T=371.01,FUEL=(Na1K1Ar),OX=(O2),ALPHA=1,FIX=K*K-.1;");
        check(single.job.local_astra_catalog_source.empty() && single.fixed_species.at(0).first=="K(L)" &&
              dos_report(single).find("K*K (K(L))")!=std::string::npos &&
              dos_json(single).find("\"resolved\":\"K(c)\"")==std::string::npos,
              "NASA-only FUEL/OX header reports unused BAS phase");
        const auto unavailable=run(base+"C1Ar),OX=(O2),ALPHA=1,FIX=K*Na-.1;");
        check(unavailable.points.at(1).error.find("Na(c)")!=std::string::npos,
              "FUEL/OX silently dropped an unavailable mandatory condensate");
    }

    // Exercise both modes with a shorter Ar fit in a private copy. A
    // valid Na(c) constraint should not become a free or missing Na(L).
    for(const std::string mode:{"<Ion>","<Noion>"})for(const std::string axis:{"P=.1","V=1"}) {
        auto job=parse_dos(mode+axis+",T=350,600,350,[Na]=1,[Ar]=5,FIX=K*Na-.25;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        auto& snapshot=job.ionized?job.ionized_bas_species:job.astra_user_species;
        check(bool(snapshot),"missing BAS phase fallback fixture");
        auto shortened=std::make_shared<std::vector<Species>>(*snapshot);
        for(auto& row:*shortened)if(row.name=="Ar")row.intervals.back().maximum_K=500;
        snapshot=shortened;
        const auto report=execute_dos(job,{},nasa_species());
        const auto& p=report.points.at(1);
        check(std::abs(amount(direct_state(report.points.at(0)),"Na(c)")-.25)<1e-12 &&
              std::abs(amount(direct_state(report.points.at(2)),"Na(c)")-.25)<1e-12 &&
              std::abs(amount(direct_state(p),"Na(L)")-.25)<1e-12 && warned(p,"NASA"),
              "phase fallback lost Na FIX or changed a neighboring state");
        if(job.ionized)check(std::any_of(p.ion_species_sources.begin(),p.ion_species_sources.end(),
                [](const auto& fit){return fit.species=="Na(L)" && fit.source=="NASA9_pinned";}),
                "ion source report lost the fixed NASA liquid");
    }

    // BAS has the nitrate ion, but only NASA has the neutral NO3 gas.
    for(const std::string mode:{"<Ion>","<Noion>"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto base=mode+axis+",T=2500,3500,FUEL=(H2),OX=(N1O2),ALPHA=1,FIX=";
        const auto input=base+"N1O3-.1;";
        const auto fuel=run(input);
        const auto nasa=execute_dos(parse_dos(input),{},nasa_species());
        check(fuel.job.local_astra_catalog_source.empty() && !fuel.job.local_astra_index &&
              fuel.status=="complete" && fuel.points.size()==2 && nasa.points.size()==2 &&
              std::any_of(fuel.warnings.begin(),fuel.warnings.end(),[](const auto& w){
                  return w.find("FIX")!=std::string::npos && w.find("N1O3")!=std::string::npos &&
                         w.find("NASA")!=std::string::npos;
              }),"missing FUEL/OX neutral FIX did not select NASA with a warning");
        for(size_t i=0;i<fuel.points.size();++i) {
            const auto& p=fuel.points[i];
            const auto& state=direct_state(p);
            const auto& expected=direct_state(nasa.points[i]);
            check(state.ionized==(mode=="<Ion>") && std::abs(amount(state,"NO3")-.1)<1e-12 &&
                  p.candidates==nasa.points[i].candidates && p.astra_intervals.empty() &&
                  state.properties.enthalpy_J==expected.properties.enthalpy_J &&
                  state.pressure_Pa==expected.pressure_Pa,"FUEL/OX neutral FIX differs from NASA");
        }
        const auto available=run(base+"N1O2-.1;");
        check(available.job.local_astra_catalog_source=="ASTRA.BAS" && available.points.size()==2,
              "FUEL/OX neutral FIX available in both catalogs lost BAS");
        for(const auto& p:available.points)
            check(std::abs(amount(direct_state(p),"NO2")-.1)<1e-12,"FUEL/OX BAS lost neutral NO2 FIX");
    }
    // A different formula order, phase or a missing feed element cannot be fixed by switching catalogs.
    for(const std::string name:{"O3N","K*N1O3","C1O2"}) {
        auto job=parse_dos("<Ion>P=.1,T=2500,FUEL=(H2),OX=(N1O2),ALPHA=1,FIX="+name+"-.1;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        check(job.local_astra_catalog_source=="ASTRA.BAS","wrong FUEL/OX FIX identity selected NASA");
    }

    // C3O2 is absent from the bundled NASA data. Never discard an active
    // exclusion or unfix the gas when resolving the ALPHA feed.
    for(const std::string mode:{"<Ion>","<Noion>"})for(const std::string axis:{"P=.1","V=1"}) {
        const auto base=mode+axis+",T=1000,2500,FUEL=(C),OX=(O2),ALPHA=.5,2,";
        for(bool fixed:{false,true}) {
            const auto fuel=run(base+(fixed?"FIX=C3O2-.1;":"DEL=C3O2;"));
            check(fuel.points.size()==4 && fuel.job.local_astra_catalog_source=="ASTRA.BAS","FUEL/OX constraints lost BAS");
            const auto& first=direct_state(fuel.points.front());
            const double expected=axis=="P=.1" ? (fixed?-4512.98:-4535.25) : (fixed?-4926.52:-4951.62);
            check(std::abs(first.properties.enthalpy_J/1000.-expected)<.04,"FUEL/OX constrained enthalpy");
            for(const auto& p:fuel.points) {
                const auto& state=direct_state(p);
                if(fixed)check(std::abs(amount(state,"C3O2")-.1)<1e-12,"FUEL/OX fixed amount lost");
                else check(std::none_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.name=="C3O2";}),
                           "FUEL/OX excluded gas returned");
            }
        }
        const auto mixed=run(mode+axis+",T=3000,6500,1000,FUEL=(C),OX=(O2),ALPHA=1;");
        check(mixed.points.size()==3,"FUEL/OX temperature count");
        for(size_t i=0;i<3;++i)
            check(mixed.points[i].output && warned(mixed.points[i],"NASA")==(i==1),
                  "FUEL/OX local fallback affected adjacent points");
    }
    // Ni has no products in the built-in catalog. DOSBox at ALPHA=.5
    // reports 2.07358 mol/kg of Ni and 0.0532665 mol/kg of NiO.
    {
        const auto nickel=run("<Noion>P=.1,T=3000,FUEL=(NiAr10),OX=(O2),ALPHA=0,.5,1;");
        check(nickel.job.local_astra_catalog_source=="ASTRA.BAS" && nickel.points.size()==2 &&
              nickel.job.fuel_points.size()==2,"missing nickel FUEL/OX series");
        for(size_t i=0;i<2;++i) {
            const auto& p=nickel.points[i];
            const auto& state=direct_state(p);
            check(p.fuel_index==i && p.catalog!=DosPoint::Catalog::nasa &&
                  state.input_element_moles==nickel.job.fuel_points[i].elements &&
                  amount(state,"NiO")>0,"incorrect FUEL/OX nickel feed or product source");
            if(i==0)check(std::abs(amount(state,"Ni")-2.07358)<.0001 &&
                          std::abs(amount(state,"NiO")-.0532665)<.00001,
                          "nickel FUEL/OX amounts diverged from DOSBox");
        }
    }

    // Check both ends of BAS coverage. Each ALPHA can return to
    // BAS after the point at which the whole feed needed NASA.
    for(const std::string mode:{"V=1","P=.1"})
    for(const std::string tail:{"1","1,DEL=O3",".75,FIX=H2-.1"})
    for(const std::string temp:{"250","9000"}) {
        const auto input="<Noion>"+mode+",T=1000,"+temp+",1100,FUEL=(H2),OX=(O2),ALPHA=.5,"+tail+";";
        const auto mixed=run(input);
        const auto nasa=execute_dos(parse_dos(input),{},nasa_species());
        check(mixed.job.local_astra_catalog_source=="ASTRA.BAS" && mixed.points.size()==6 &&
              nasa.points.size()==6,"incomplete FUEL/OX volume series");
        for(size_t i=0;i<6;++i) {
            const auto& p=mixed.points[i];
            const auto& state=direct_state(p);
            const bool fallback=i%3==1;
            check(p.fuel_index==i/3 && p.catalog==(fallback?DosPoint::Catalog::nasa:DosPoint::Catalog::bas) &&
                  warned(p,"NASA")==fallback,"FUEL/OX catalog change leaked to neighboring points");
            if(fallback) {
                const auto& expected=direct_state(nasa.points[i]);
                check(p.candidates==nasa.points[i].candidates && p.astra_intervals.empty() &&
                      state.properties.enthalpy_J==expected.properties.enthalpy_J &&
                      state.pressure_Pa==expected.pressure_Pa,"incomplete FUEL/OX NASA fallback");
            } else check(amount(state,"H2O")>0 && !p.astra_intervals.empty(),
                         "FUEL/OX failed to prefer installed BAS for water");
        }
    }

    {
        const auto all=run("<Noion>P=.1,T=250,9000,FUEL=(H2),OX=(O2),ALPHA=1;");
        check(all.job.local_astra_catalog_source.empty() && !all.job.local_astra_index &&
              all.status=="complete" && all.points.size()==2,"stale BAS data after full NASA fallback");
        for(const auto& p:all.points)
            check(p.output && warned(p,"NASA") && p.astra_intervals.empty(),"unmarked FUEL/OX fallback");
        const auto series=run("<Noion>P=.1,T=5000,9000,3000,FUEL=(NiAr10),OX=(O2),ALPHA=.5;");
        check(series.points.size()==3 && series.points[0].output && warned(series.points[0],"Ni(c)") &&
              series.points[1].error.find("Ni")!=std::string::npos && !series.points[1].output &&
              series.points[2].output && !warned(series.points[2],"NASA"),
              "FUEL/OX must resume BAS after missing NASA nickel");
    }

    // K/Na solution from a fuel pair. DOSBox, with P varying fastest,
    // lists NaK and Na2O(c) in addition to the two solution components.
    const std::string fuel=",FUEL=(K1Na),OX=(O2Ar),ALPHA=.1,.2,MX1=k*Na,k*K;";
    const auto mix=run("<Noion<PrFull>P=.1,P=.2,T=1000"+fuel);
    check(mix.job.mx_catalog && mix.points.size()==4 && mix.status=="partial","MX ALPHA/P series lost BAS");
    const double k[]={14.6402,15.0231,13.1343,13.9994};
    const double na[]={12.028,12.1281,8.39453,8.57491};
    const double gas[]={.022977,.0078399,.0444404,.0144825};
    for(size_t i=0;i<4;++i) {
        const auto& state=direct_state(mix.points[i]);
        check(mix.points[i].fuel_index==i/2 && state.temperature_K==1000 &&
              std::abs(state.pressure_Pa-100000*(1+i%2))<1e-6 &&
              std::abs(amount(state,"K(c)")-k[i])<.0002 &&
              std::abs(amount(state,"Na(c)")-na[i])<.0002 &&
              std::abs(amount(state,"Na2O(c)")-(i<2?1.52242:2.88673))<.00002 &&
              std::abs(amount(state,"NaK")-gas[i])<.00001,"MX fuel composition or series order");
    }
    // Around 1100 K the solution is present at ALPHA=.1 and absent at
    // ALPHA=.2. A gas plus pure phases is only a starting approximation.
    for(const std::string mode:{"Noion","Ion"}) {
        const auto temps=run("<"+mode+">P=.1,T=1000,1100,1150"+fuel);
        check(temps.job.mx_catalog && temps.points.size()==6,"MX ALPHA/T series lost BAS");
        for(size_t i=0;i<6;++i) {
            const auto& state=direct_state(temps.points[i]);
            const double expected[]={1000,1100,1150};
            check(state.temperature_K==expected[i%3] && state.max_kkt_residual<=1e-8 &&
                  std::abs(state.charge_residual_mol)<1e-8,"MX fuel temperature or equilibrium");
            for(double residual:state.element_residuals_mol)
                check(std::abs(residual)<=1e-8,"MX fuel balance");
            if(i==1)check(std::abs(amount(state,"Na(c)")-.706543)<.0001 &&
                          std::abs(amount(state,"K(c)")-.343246)<.0001,"MX solution lost on restart");
            if(i==2 || i>=4)check(amount(state,"Na(c)")==0 && amount(state,"K(c)")==0 &&
                                  amount(state,"Na2O(c)")>1.5,"MX solution persisted after evaporation");
        }
    }
    // DOSBox pressure and Na in the solution after DEL leaves only
    // the two metals as condensates. Ar has its own gas balance.
    for(const std::string mode:{"Noion","Ion"}) {
        const auto ox=run("<"+mode+">V=1,T=1100,1150,FUEL=(K1Na),OX=(O2Ar),ALPHA=.1,.2,"
                          "MX1=k*Na,k*K,DEL=K*Na2O,K*K2O,K*Na1O2,K*K1O2,K*Na2O2,K*K2O2;");
        check(ox.job.mx_catalog && ox.points.size()==4,"MX carrier with oxide exclusions");
        const double pressures[]={120138,168679,131460,178806};
        const double sodium[]={10.2827,7.28031,8.7977,5.47152};
        for(size_t i=0;i<4;++i) {
            const auto& state=direct_state(ox.points[i]);
            check(state.ionized==(mode=="Ion") && state.max_kkt_residual<1e-8 &&
                  std::abs(state.pressure_Pa-pressures[i])<3 &&
                  std::abs(state.properties.ideal_gas_volume_m3-1)<2e-10 &&
                  std::abs(amount(state,"Na(c)")-sodium[i])<.0004 &&
                  amount(state,"Na2O")>0 && amount(state,"K2O")>0,"MX carrier pressure and composition");
            for(const auto& item:state.amounts)
                check(!item.condensed || item.solution_group==1,"excluded oxide in MX result");
        }
    }
    // T is stored separately from ALPHA. The cold point of every fuel
    // composition must use BAS even after a failed hot NASA point.
    const auto fallback=run("<Noion>P=.1,.2,T=1000,2500"+fuel);
    const auto hot=run("<Noion>P=.1,.2,T=2500"+fuel);
    check(fallback.job.mx_catalog && fallback.points.size()==8 && fallback.status=="partial" && hot.points.size()==4,
          "MX fuel fallback displaced the entire series");
    for(size_t i=0;i<8;++i) {
        const auto& point=fallback.points[i];
        check(point.fuel_index==i/4 && !point.skipped,"MX fallback lost fuel composition or order");
        if(i%2) {
            const auto& single=hot.points[i/2];
            check(point.catalog==DosPoint::Catalog::nasa && warned(point,"NASA") && point.astra_intervals.empty() &&
                  !point.output && !single.error.empty() && point.error==single.error,"MX fuel hot point did not use NASA");
        } else {
            check(point.catalog==DosPoint::Catalog::bas && !warned(point,"NASA") && !point.astra_intervals.empty() &&
                  direct_state(point).properties.enthalpy_J==direct_state(mix.points[i/2]).properties.enthalpy_J,
                  "MX fuel fallback changed a neighboring BAS result");
        }
    }

    const auto grid=run("<Noion<PrFull>V=.01,.02,T=1200,1300,(N0%K),(N1%Na),N0=40,60,N1=60,40,MX1=K*K,K*Na;");
    check(grid.job.mx_catalog && grid.points.size()==8,"MX N/V/T series");
    const double pressures[]={.207638,.414564,.207391,.413972,.245628,.474987,.245336,.474324};
    const double potassium[]={10.1238,10.0472,10.0178,9.86578,15.1731,15.0508,15.0012,14.7581};
    for(size_t i=0;i<8;++i) {
        const auto& state=direct_state(grid.points.at(i));
        check(grid.points[i].composition_index==i/4 && state.temperature_K==1200+100*(i%2) &&
              std::abs(state.properties.ideal_gas_volume_m3-.01*(1+i/2%2))<1e-10 &&
              std::abs(state.pressure_Pa/1e6-pressures[i])<.0001 &&
              std::abs(amount(state,"K(c)")-potassium[i])<.0002,"MX N/V/T pressure or condensate");
    }
}

void check_nasa_job_exclusions(const std::filesystem::path& path) {
    const auto run=[&](const std::string& input) {
        auto job=parse_dos("<Ion>"+input+";");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        return execute_dos(job,{},nasa_species());
    };
    auto fixed=parse_dos("<Ion>P=.1,I=2291,[K]=1,[Ar]=1,[Ni]=N0,N0=1,0,DEL=+1*Ni,FIX=-1*K-.001;");
    apply_local_astra_catalog(fixed,path.parent_path()/"data"/"unused-index-test.txt");
    const auto inputs=prepare_dos_segment_inputs(fixed,nasa_species());
    check(inputs.size()==2 && inputs[0].input_error.find("+1*Ni")!=std::string::npos &&
          inputs[1].input_error.empty() && inputs[1].excluded_species.empty() && inputs[1].fixed_species.size()==1,
          "segmented FIX search lost the feed-specific Ni+ check");
    // K2 selects NASA for the entire job. A verified, absent ion does
    // not affect the other exclusions. NASA still has to cover the feed.
    {
        const std::string start="P=.1,T=3000,[N]=4,[O]=2,[K]=1,DEL=K2";
        const auto control=run(start);
        const auto actual=run(start+",+1*N1O2");
        check(actual.excluded_species==std::vector<std::string>{"K2","NO2+"} &&
              direct_state(actual.points.at(0)).properties.enthalpy_J==
              direct_state(control.points.at(0)).properties.enthalpy_J &&
              actual.missing_nasa_exclusions==std::vector<std::string>{"+1*N1O2"},
              "BAS-only ion changed the NASA job or lost the warning");
    }
    {
        const auto grid=run("P=.1,T=9000,[N]=4,[O]=N0,N0=2,0,DEL=+1*N1O2");
        for(unsigned i=0;i<2;++i) {
            (void)direct_state(grid.points.at(i));
            check(warned(grid.points[i],"DEL=+1*N1O2 пропущено")==(!i),
                  "BAS ion warning must be limited to affected mixtures");
        }
        const auto air=run("P=831.679,T=14665.1,(80%N2),(20%O2),"
                           "DEL=N3,N1O2,N2O,N2O3,N2O4,N2O5,O3,-1*O2,+1*N1O2,-1*N1O2,-1*N1O3,+1*N2O");
        const auto& hot=air.points.at(0);
        check(hot.ion_catalog_kind=="NASA9_pinned" && warned(hot,"DEL=N3 пропущено") &&
              warned(hot,"DEL=+1*N1O2 пропущено") &&
              std::abs(amount(direct_state(hot),"N2")-12.02978)<.0001,
              "hot air lost a valid DEL or the missing NASA ion diagnostic");
    }
    for(const std::string axis:{"P=.1","V=1"}) {
        const auto prefix=axis+",T=2500,3000,[K]=1,[Ar]=1,";
        const auto reference=run(prefix+"DEL=K2");
        const auto solo=run(prefix+"DEL=K2,+1*Ni");
        check(solo.excluded_species==std::vector<std::string>{"K2","Ni+"} &&
              solo.job.local_astra_catalog_source.empty(),"lost verified Ni+ on a job-wide switch to NASA");
        for(bool reverse:{false,true}) {
            const auto grid=run(prefix+"[Ni]=N0,N0="+(reverse?"1,0":"0,1")+",DEL=+1*Ni01,K2");
            check(grid.points.size()==4 && grid.excluded_species==std::vector<std::string>{"Ni+","K2"},
                  "mixed DEL order changed on NASA switch");
            for(unsigned i=0;i<2;++i) {
                const auto& expected=direct_state(reference.points.at(i));
                for(const auto* p:{&solo.points.at(i),&grid.points.at((reverse?2:0)+i)}) {
                    const auto& state=direct_state(*p);
                    check(state.properties.enthalpy_J==expected.properties.enthalpy_J &&
                          state.pressure_Pa==expected.pressure_Pa && p->candidates==reference.points[i].candidates &&
                          std::find(p->candidates.begin(),p->candidates.end(),"K2")==p->candidates.end(),
                          "inactive Ni+ changed K/Ar or re-enabled K2");
                }
                const auto& failed=grid.points.at((reverse?0:2)+i);
                check(!failed.output && !failed.skipped && failed.error.find("+1*Ni01")!=std::string::npos,
                      "missing Ni products did not get a row error");
            }
        }
        const auto repeated=run(prefix+"DEL=K2,+1*Ni,+1*Ni01");
        check(repeated.excluded_species==solo.excluded_species && repeated.points.size()==2 &&
              std::any_of(repeated.warnings.begin(),repeated.warnings.end(),[](const auto& w) {
                  return w.find("Повтор DEL=+1*Ni01")!=std::string::npos;
              }),"repeated ion changed the exclusion list on a NASA switch");
        bool rejected=false;
        try {(void)run(prefix+"DEL=K2,+2*Ni");}
        catch(const std::runtime_error& e) {rejected=std::string(e.what()).find("DEL")!=std::string::npos;}
        check(rejected,"unknown ion accepted");
    }
}

void check_uv_composition_hints(const std::filesystem::path& path,bool ion) {
    // The N5/N2 example in the ASTRA manual has two hot solutions.
    // The original errors must survive both the scan and the hint retry.
    auto job=parse_dos(std::string(ion?"<Ion>":"<Noion>")+"V=.01,U=0,\n"
        "(N5%N1H4ClO4[-588.7]),(21.32%Al[0]),(N2%C23.H48O4[-81.5]),\n"
        "N5=61.7,62.5,N2=16.98,15;");
    apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
    DosOptions options;
    options.uv_temperature_auto=true;
    const auto automatic=execute_dos(job,options,nasa_species());
    options.uv_temperature_auto=false;
    options.temperature_bounds_explicit=true;
    options.t_min=4000;
    options.t_max=6000;
    const auto replay=execute_dos(job,options,nasa_species());
    check(automatic.points.size()==2 && replay.points.size()==2 && replay.implicit_astra_electron==ion,
          "N5/N2 composition count or BAS electron");
    for(size_t i=0;i<2;++i) {
        const auto& original=automatic.points[i];
        const auto& hint=original.temperature_hint;
        const auto& point=replay.points[i];
        check(hint && !hint->nasa_fallback && hint->lower_K==4000 && hint->upper_K==6000 &&
              !original.error.empty() && !original.uv_result && !original.skipped,"N5/N2 missing BAS hint");
        const double expected=ion ? (i==0 ? 4313.30 : 4448.72) : (i==0 ? 4313.54 : 4449.01);
        check(point.uv_result && point.error.empty() && replay.job.inverse_bas_species &&
              std::abs(point.uv_result->tv_result.temperature_K-hint->temperature_K)<1e-6 &&
              std::abs(hint->temperature_K-expected)<.01,"N5/N2 BAS replay");
    }
}

void check_zirconium_hint(const std::filesystem::path& path) {
    // ASTRA EXAMPLE5. Preserve the default bracket until the user applies
    // the suggested range, then use the same BAS snapshot and electron.
    auto job=parse_dos("<INTE<PRTE<PRFULL<PRP>V=.0583,U=0,[Zr]=1,[O]=2;");
    apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
    const auto first=execute_dos(job,{},nasa_species());
    const auto& hint=first.points.at(0).temperature_hint;
    check(hint && !first.points[0].error.empty() && !hint->nasa_fallback &&
          hint->lower_K==4000 && hint->upper_K==6000,"missing EXAMPLE5 BAS hint");
    DosOptions options;
    options.t_min=hint->lower_K;
    options.t_max=hint->upper_K;
    options.temperature_bounds_explicit=true;
    const auto repeated=execute_dos(job,options,nasa_species());
    const auto& point=repeated.points.at(0);
    check(point.uv_result && point.error.empty() && repeated.implicit_astra_electron &&
          point.ion_catalog_kind=="local_astra_bas_unverified","EXAMPLE5 BAS retry failed");
    const auto& state=point.uv_result->tv_result;
    check(state.amounts.size()==16 && std::abs(state.temperature_K-hint->temperature_K)<1e-6 &&
          std::abs(state.temperature_K-5936.88)<.1 && std::abs(state.pressure_Pa/98066.5-63.3972)<.01 &&
          std::abs(state.charge_residual_mol)<1e-8 && state.max_kkt_residual<=1e-8,"EXAMPLE5 equilibrium");
}

// Optional audit of a user-supplied catalog. Neither the file nor its
// thermodynamic coefficients are necessary for the regular CTest suite.
void check_nosol_alkali(const std::filesystem::path& path) {
    for(bool ion:{false,true}) {
        const auto prepare=[&](const std::string& input) {
            auto job=parse_dos((ion?"<Ion<NoSol>":"<Noion<NoSol>")+input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            check(bool(job.nosol_catalog),"missing NoSol alkali catalog");
            return job;
        };
        const auto run=[](const DosJob& job) {
            auto report=execute_dos(job,{},nasa_species());
            check(report.status=="partial" && report.job.local_astra_catalog_source=="ASTRA.BAS" &&
                  report.no_sol && report.no_sol->model.find("ASTRA.BAS")!=std::string::npos,
                  "NoSol alkali polynomial source lost");
            return report;
        };
        for(bool sodium:{false,true}) {
            const auto inverse=run(prepare(sodium?"V=.01,U=1120,(100%Na);":"V=.01,U=1120,(100%K);"));
            const auto& pt=inverse.points.at(0);
            check(pt.uv_result && pt.error.empty() &&
                  std::abs(pt.uv_result->tv_result.temperature_K-(sodium?1365.733:1630.678))<.02,
                  "NoSol V,U did not recover the alkali temperature");
        }
        // The inverse search must keep a separate species table for
        // each feed, including the additional automatic U search.
        for(const auto& sample:std::vector<std::tuple<std::string,double,double>>{
                {"V=.01,U=600",1099.95368,1346.41170},
                {"P=10,I=900",1381.95930,1561.80242},
                {"P=10,S=3.1",1222.65635,1607.57570},
                {"V=.01,S=3.1",1169.22360,1540.39726}}) {
            const auto& [axes,argon,potassium]=sample;
            const auto series=prepare(axes+",(N0%Ar),(80%K),N0=20,0;");
            DosOptions opts;
            if(series.uv)opts.uv_temperature_auto=true;
            else {opts.temperature_bounds_explicit=true;opts.t_min=1000;opts.t_max=1800;}
            const auto report=execute_dos(series,opts,nasa_species());
            check(report.points.size()==2 && report.points[0].catalog==DosPoint::Catalog::nasa &&
                  report.points[1].catalog==DosPoint::Catalog::bas,"NoSol inverse feed changed catalog");
            for(const auto& pt:report.points) {
                check(pt.error.empty(),"NoSol mixed inverse point failed");
                const auto& state=series.uv ? pt.uv_result.value().tv_result :
                    series.vs ? pt.vs_result.value().tv_result : series.ps ? pt.ps_result.value().tp_result :
                    std::get<SingleSnapshot>(pt.output.value().snapshot.value().result).hp_result.value().tp_result;
                check(std::abs(state.temperature_K-(pt.index?potassium:argon))<.001,
                      "NoSol inverse mixed feed differs from standalone");
            }
        }
        if(!ion) {
            DosOptions opts;
            opts.uv_temperature_auto=true;
            const auto retry=execute_dos(prepare("V=.01,U=100,(N0%Ar),(80%K),N0=20,0;"),opts,nasa_species());
            check(!retry.segment_analysis_json.empty() && retry.points.at(0).temperature_hint &&
                  std::abs(retry.points[0].temperature_hint->temperature_K-390.24536)<.001 &&
                  retry.points.at(1).uv_result && !dos_report(retry).empty(),"lost mixed NoSol UV retry");
            // The same band can include a different liquid for each feed.
            const auto hinted=execute_dos(prepare("P=.1,I=-800,20,(N0%K),(N1%Na),(N2%Ar),N0=100,0,40,0,N1=0,100,0,0,N2=0,0,60,100;"),{},nasa_species());
            const auto check_fit=[&](size_t index,const std::string& name,double minimum) {
                const auto& p=hinted.points.at(index);
                const auto& fits=p.temperature_hint.value().extrapolations;
                check(fits.size()==1 && fits[0].liquid_name==name && fits[0].extrapolated_minimum_K==minimum &&
                      warned(p,"экстраполяция "+name),"NoSol retry used another feed's extrapolation");
            };
            check_fit(0,"K(c)",300);
            check_fit(2,"Na(c)",300);
            check_fit(5,"K(L)",100);
            check(hinted.points.at(7).temperature_hint.value().extrapolations.empty() &&
                  !warned(hinted.points.at(7),"экстраполяция") && hinted.no_sol->minimum_K==1000 &&
                  dos_report(hinted).find("экстраполяция K(L) от 336.86 до 100 К по NASA")!=std::string::npos &&
                  dos_json(hinted).find("\"extrapolations\":[{\"liquid\":\"K(L)\"")!=std::string::npos,
                  "NoSol retry changed the primary range or reported the wrong source");
            // Below the BAS gas cutoff the whole retry runs on NASA, but the
            // argon mixture was already using that model in the original grid.
            for(size_t ar:{0u,1u}) {
                const auto grid=prepare(std::string("V=.01,U=-14.037566234785205,(40%K),(N0%Ar),N0=")+
                                        (ar?"0,60;":"60,0;"));
                const auto cold=execute_dos(grid,opts,nasa_species());
                const auto& point=cold.points.at(ar);
                const auto& hint=point.temperature_hint;
                const auto& other=cold.points.at(1-ar);
                check(point.catalog==DosPoint::Catalog::nasa && hint && !hint->nasa_fallback &&
                      hint->lower_K==100 && hint->upper_K==300 && std::abs(hint->temperature_K-298.1499)<1e-5 &&
                      other.catalog==DosPoint::Catalog::bas && other.temperature_hint &&
                      std::abs(other.temperature_hint->temperature_K-988.12655)<.001,
                      "NoSol lost the verified cold NASA interval in a mixed grid");
                DosOptions manual;
                manual.temperature_bounds_explicit=true;
                manual.t_min=hint->lower_K;
                manual.t_max=hint->upper_K;
                const auto repeated=execute_dos(grid,manual,nasa_species());
                const auto& solved=repeated.points.at(ar);
                check(solved.uv_result && solved.uv_result->tv_result.temperature_K==hint->temperature_K,
                      "NoSol cold interval does not reproduce the proposed solution");
            }
            const auto fixed=run(prepare("V=.01,U=900,(N0%Ar),(80%K),N0=20,0,FIX=K-.1;"));
            check(std::abs(fixed.points.at(0).uv_result.value().tv_result.temperature_K-1484.57187)<.001 &&
                  std::abs(fixed.points.at(1).uv_result.value().tv_result.temperature_K-1557.59466)<.001,
                  "NoSol inverse FIX changed between NASA and BAS");
        }
        // BAS contains K2+ but not neutral K2. A mandatory K2 must use
        // NASA even when the other K/Na products have verified BAS fits.
        for(const bool volume:{false,true}) {
            const std::string start=std::string(ion?"<Ion<NoSol>":"<Noion<NoSol>")+(volume?"V=.1,":"P=.1,");
            const auto calculate=[&](const std::string& axis,const DosOptions& opts) {
                auto job=parse_dos(start+axis+",(N0%Na),(N1%K),N0=100,40,0,N1=0,60,100,FIX=K02-.1,DEL=Na2;");
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                check(!job.nosol_catalog && std::any_of(job.warnings.begin(),job.warnings.end(),[](const auto& w) {
                    return w.find("NASA")!=std::string::npos && w.find("FIX")!=std::string::npos &&
                           w.find("K02")!=std::string::npos;
                }),"NoSol failed to report the NASA-only neutral FIX");
                auto report=execute_dos(job,opts,nasa_species());
                check(report.points.size()==3 && report.points[0].error.find("FIX")!=std::string::npos &&
                      report.points[1].error.empty(),"NoSol NASA-only FIX leaked across compositions");
                return report;
            };
            const auto direct=calculate("T=1500",{});
            const auto& state=direct_state(direct.points[1]);
            check(amount(state,"K2")==.1 && amount(direct_state(direct.points[2]),"K2")==.1,
                  "NoSol lost the prescribed neutral K2");
            for(const auto& item:state.amounts)check(item.name!="Na2","NoSol fallback lost DEL=Na2");
            DosOptions opts;
            opts.temperature_bounds_explicit=true;
            opts.t_min=1000;
            opts.t_max=1900;
            for(const bool entropy:{false,true}) {
                std::ostringstream axis;
                axis<<std::setprecision(17);
                if(entropy)axis<<"S="<<state.properties.entropy_J_per_K/1000;
                else if(volume)axis<<"U="<<(state.properties.enthalpy_J-.1*state.pressure_Pa)/1000;
                else axis<<"I="<<state.properties.enthalpy_J/1000;
                const auto inverse=calculate(axis.str(),opts);
                const auto& point=inverse.points[1];
                const auto& recovered=volume ?
                    (entropy ? point.vs_result.value().tv_result : point.uv_result.value().tv_result) :
                    (entropy ? point.ps_result.value().tp_result :
                     std::get<SingleSnapshot>(point.output.value().snapshot.value().result).hp_result.value().tp_result);
                check(amount(recovered,"K2")==.1 && std::abs(recovered.temperature_K-1500)<.001,
                      "NoSol inverse lost the NASA-only FIX or the temperature");
            }
        }
        // The BAS directory for pure K cannot determine which constraints
        // apply to a neighboring Na/Ar row in the NASA liquid snapshot.
        for(const std::string coord:{"V=1","P=.1"}) {
            const std::string base=std::string(ion?"<Ion<NoSol>":"<Noion<NoSol>")+coord+",T=1000,";
            // Adding a compatible pure Na feed must keep BAS available to it.
            const auto three=run(prepare(coord+",T=1000,(N0%K),(N1%Na),(N2%Ar),N0=100,0,0,N1=0,80,100,N2=0,20,0,FIX=Na-.1;"));
            check(three.points.size()==3 && !three.points[0].error.empty() &&
                  three.points[1].catalog==DosPoint::Catalog::nasa && three.points[2].catalog==DosPoint::Catalog::bas &&
                  amount(direct_state(three.points[1]),"Na")==.1 && amount(direct_state(three.points[2]),"Na")==.1,
                  "NoSol FIX displaced the BAS model for compatible pure Na");
            for(const std::string op:{"DEL=K*Na","DEL=K*Na,Na2","FIX=K*Na-.1","FIX=Na-.1"}) {
                const auto ref=execute_dos(parse_dos(base+"(80%Na),(20%Ar),"+op+";"),{},nasa_species());
                const auto& expected=ref.points.at(0);
                for(const bool reverse:{false,true}) {
                    const auto columns=reverse ? "N0=0,100,N1=80,0,N2=20,0" : "N0=100,0,N1=0,80,N2=0,20";
                    auto job=parse_dos(base+"(N0%K),(N1%Na),(N2%Ar),"+columns+","+op+";");
                    apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                    const auto grid=execute_dos(job,{},nasa_species());
                    const auto& pure=grid.points.at(reverse?1:0);
                    const auto& mixed=grid.points.at(reverse?0:1);
                    check(grid.points.size()==2 && mixed.error.empty() && mixed.candidates==expected.candidates &&
                          direct_state(mixed).properties.enthalpy_J==direct_state(expected).properties.enthalpy_J,
                          "NoSol Na/Ar affected by adjacent K-only directory");
                    if(op.front()=='F') {
                        check(pure.error.find("FIX")!=std::string::npos && pure.error.find("Na")!=std::string::npos &&
                              amount(direct_state(mixed),op=="FIX=Na-.1"?"Na":"Na(L)")==.1,
                              "NoSol failed to isolate an infeasible FIX");
                    } else {
                        check(pure.error.empty() && pure.catalog==DosPoint::Catalog::bas &&
                              mixed.catalog==DosPoint::Catalog::nasa,"NoSol DEL changed the alkali source");
                        for(const auto& a:direct_state(mixed).amounts)
                            check(a.name!="Na(L)" && (op=="DEL=K*Na" || a.name!="Na2"),
                                  "NoSol DEL left a product active in the mixed feed");
                    }
                    check(!dos_report(grid).empty() && !dos_json(grid).empty(),"NoSol mixed constraint report");
                }
            }
        }
        // The middle feed has no atoms. Reusing the same temperature
        // must not apply the helium mixture's NASA model to pure sodium.
        for(const std::string coord:{"V=1","P=.1"}) {
            const std::string base=coord+",T=1000,6500,";
            auto series=prepare(base+"(N0%He),(N1%Na),N0=20,0,0,N1=80,0,80,DEL=Na2;");
            if(series.tv)series.print_mode=DosPrintMode::volume_fraction;
            const auto grid=run(series);
            const auto sodium=run(prepare(base+"(80%Na),DEL=Na2;"));
            const auto helium=parse_dos((ion?"<Ion<NoSol>":"<Noion<NoSol>")+base+"(20%He),(80%Na),DEL=Na2;");
            const auto reference=execute_dos(helium,{},nasa_species());
            check(grid.points.size()==6 && !grid.points[2].error.empty() && !grid.points[3].error.empty() &&
                  grid.points[0].catalog==DosPoint::Catalog::nasa && warned(grid.points[0],"NASA") &&
                  grid.points[4].catalog==DosPoint::Catalog::bas && !warned(grid.points[4],"NASA") &&
                  grid.points[5].catalog==DosPoint::Catalog::nasa && warned(grid.points[5],"NASA"),
                  "NoSol N row inherited a neighboring source");
            for(size_t i=0;i<2;++i) {
                for(const auto offset:{0u,4u}) {
                    const auto& actual=grid.points[i+offset];
                    const auto& single=(offset?sodium:reference).points[i];
                    check(actual.candidates==single.candidates &&
                          direct_state(actual).properties.enthalpy_J==direct_state(single).properties.enthalpy_J,
                          "NoSol N point differs from isolated feed");
                }
            }
            check(!dos_report(grid).empty() && dos_json(grid).find("transformed_NASA9_pinned")!=std::string::npos,
                  "missing liquid molar mass or mixed NoSol source");
        }
        if(!ion) {
            const auto failed=execute_dos(prepare("V=1,S=-9999,(40%K),(60%Na),FIX=K*Na-.1;"),{},nasa_species());
            check(failed.points.size()==1 && !failed.points[0].error.empty() && !failed.points[0].temperature_hint,
                  "NoSol entropy hint replaced the original failure");
        }
        const auto inactive=run(prepare("V=.1,T=1000,6500,(100%K),DEL=Xe2;"));
        check(!warned(inactive.points[0],"DEL=Xe2") && warned(inactive.points[1],"DEL=Xe2"),
              "NoSol lost the warning for the absent NASA gas");
        const auto excluded=run(prepare("V=.1,T=500,6500,1000,(40%K),(60%Na),DEL=Ar9,K*Na;"));
        check(excluded.points.size()==3 && excluded.excluded_species==std::vector<std::string>{"Na(c)"} &&
              excluded.job.exclusions.size()==1 && excluded.job.exclusions[0].source_name=="K*Na",
              "NoSol DEL lost its input name");
        for(const auto& pt:excluded.points) {
            const auto& state=direct_state(pt);
            for(const auto& a:state.amounts)
                check(a.name!="Na(L)" && a.name!="Na(c)","NoSol fallback restored a deleted condensate");
        }
        const auto pinned=run(prepare("V=.1,T=500,6500,1000,(40%K),(60%Na),FIX=K*Na-.1;"));
        check(pinned.points.size()==3 && !pinned.points[1].error.empty() && warned(pinned.points[1],"NASA") &&
              amount(direct_state(pinned.points[0]),"Na(c)")==.1 && amount(direct_state(pinned.points[2]),"Na(c)")==.1,
              "NoSol FIX at an uncovered temperature displaced the rest of the series");
        const auto direct_del=run(prepare("P=.1,T=1300,(40%K),(60%Na),DEL=NaK;"));
        const auto direct_fix=run(prepare("V=.1,T=1300,(40%K),(60%Na),FIX=K*Na-.1;"));
        for(bool volume:{false,true}) {
            const auto& pt=(volume ? direct_fix : direct_del).points.at(0);
            const auto& prop=direct_state(pt).properties;
            const double energy=prop.enthalpy_J-(volume ? direct_state(pt).pressure_Pa*prop.ideal_gas_volume_m3 : 0.);
            auto input=prepare((volume?"V=.1,U=":"P=.1,I=")+std::to_string(energy/1000)+
                               ",(40%K),(60%Na),"+(volume?"FIX=K*Na-.1;":"DEL=NaK;"));
            DosOptions limited;
            limited.t_min=1250;limited.t_max=1350;limited.temperature_bounds_explicit=true;
            const auto reverse=execute_dos(input,limited,nasa_species());
            const auto& recovered=reverse.points.at(0);
            check(recovered.error.empty() && recovered.candidates==pt.candidates,
                  "NoSol inverse candidates include DEL or neutral FIX");
            const auto& state=volume ? recovered.uv_result.value().tv_result :
                std::get<SingleSnapshot>(recovered.output.value().snapshot.value().result).hp_result.value().tp_result;
            check(std::abs(state.temperature_K-1300)<.001 && (!volume || amount(state,"Na(c)")==.1),
                  "NoSol inverse constraint or recovered temperature");
        }
        const auto mixed=run(prepare("V=.01,T=6500,500,6500,(40%K),(60%Na);"));
        const auto cold=run(prepare("V=.01,T=500,(40%K),(60%Na);"));
        const auto hot=execute_dos(prepare("V=.01,T=6500,(40%K),(60%Na);"),{},nasa_species());
        check(mixed.points.size()==3 && mixed.points[1].catalog==DosPoint::Catalog::bas &&
              !warned(mixed.points[1],"NASA") &&
              direct_state(mixed.points[1]).properties.enthalpy_J==direct_state(cold.points[0]).properties.enthalpy_J,
              "NoSol hot NASA temperature displaced the BAS fit at 500 K");
        for(auto index:{0,2}) {
            const auto& pt=mixed.points[index];
            check(pt.catalog==DosPoint::Catalog::nasa && warned(pt,"NASA") && pt.astra_intervals.empty() &&
                  pt.ion_species_sources.empty() && pt.candidates==hot.points[0].candidates &&
                  direct_state(pt).properties.enthalpy_J==direct_state(hot.points[0]).properties.enthalpy_J,
                  "NoSol fallback differs from an independent NASA calculation");
        }
        if(!ion) {
            DosOptions opts;
            opts.uv_temperature_auto=true;
            const auto below=execute_dos(prepare("V=.01,U=124.24717986609,[Na]=1;"),opts,nasa_species());
            check(below.status=="partial" && !below.segment_analysis_json.empty() &&
                  below.points.at(0).temperature_hint && std::abs(below.points[0].temperature_hint->temperature_K-900)<.001 &&
                  below.no_sol && below.no_sol->minimum_K<300,
                  "NoSol automatic V,U search lost the liquid below 1000 K");
            const double lower=298.14996337890625;
            for(const auto& [axes,expected]:std::vector<std::pair<std::string,double>>{
                    {"V=.01,U=-1120.3876781722547,[K]=1;",lower},
                    {"V=.01,S=.410676074162868,[K]=1;",299.},
                    {"V=.01,S=1.1327897472415891,[Na]=1,DEL=Na2;",299.},
                    {"V=.01,S=.67805799242727838,[K]=1,[Na]=1,DEL=NaK;",299.}}) {
                const auto input=prepare(axes);
                DosOptions automatic;
                automatic.uv_temperature_auto=input.uv;
                const auto hinted=execute_dos(input,automatic,nasa_species());
                const auto& hint=hinted.points.at(0).temperature_hint;
                check(hint && hint->lower_K==lower && hint->upper_K==300 && !hint->nasa_fallback &&
                      !hint->extrapolations.empty() && hint->extrapolations.front().extrapolated_minimum_K==lower &&
                      warned(hinted.points[0],"до 298.14996337890625 К по верхнему полиному ASTRA.BAS") &&
                      std::abs(hint->temperature_K-expected)<.00001 &&
                      dos_report(hinted).find("полиномы конденсатов продолжены")!=std::string::npos,
                      "NoSol lost the BAS gas cutoff, verified interval or extrapolation warning");
                DosOptions manual;
                manual.temperature_bounds_explicit=true;
                manual.t_min=300;manual.t_max=1000;
                const auto bounded=execute_dos(input,manual,nasa_species());
                const auto& point=bounded.points.at(0);
                check(!point.temperature_hint && !point.uv_result && !point.vs_result,
                      "NoSol ignored an explicit lower temperature bound");
            }
        }
        const auto job=prepare("V=.0001,T=500,2201,2301,(40%K),(60%Na);");
        const auto direct=run(job);
        const double temperatures[]{500,2201,2301};
        const auto& extensions=direct.no_sol->extrapolations;
        check(direct.points.size()==3 && extensions.size()==2,"incomplete NoSol alkali series");
        for(bool sodium:{false,true}) {
            const std::string name=sodium?"Na(c)":"K(c)";
            const double edge=sodium?2300:2200;
            const auto& raw=find_species(job.nosol_catalog->species,name).intervals;
            check(raw.size()==3 && raw.back().minimum_K==edge && raw.back().maximum_K==6000 &&
                  std::any_of(extensions.begin(),extensions.end(),[&](const auto& fit) {
                      return fit.liquid_name==name && fit.original_minimum_K==edge && fit.extrapolated_minimum_K==500;
                  }),"NoSol changed a source table or omitted its continuation");
            for(size_t i=0;i<direct.points.size();++i) {
                const auto& pt=direct.points[i];
                const double t=temperatures[i];
                const auto& state=direct_state(pt);
                const auto covers=[&](const auto& row){
                    return row.species==name && row.minimum_K==edge && row.maximum_K==6000 &&
                           (t<edge ? row.extrapolated_to_K==t : !row.extrapolated_to_K);
                };
                check(state.temperature_K==t && state.ionized==ion &&
                      (ion ? std::any_of(pt.ion_species_sources.begin(),pt.ion_species_sources.end(),covers)
                           : std::any_of(pt.astra_intervals.begin(),pt.astra_intervals.end(),covers)),
                      "NoSol alkali point lost its source interval");
                const auto* fit=thermo_interval_at(find_species(pt.output->snapshot->thermodynamic_data,name),t);
                check(fit && fit->coefficients==raw.back().coefficients,"NoSol did not use the upper polynomial");
            }
        }
    }
}

void check_shock_bas(const std::filesystem::path& path,std::string bytes) {
    // Preserve the full directory but invalidate an Ar coefficient in a
    // private copy. Loading Ag in the same grid must retry by composition.
    TestSandbox sandbox;
    const auto broken=sandbox.path()/"ASTRA.BAS";
    sandbox.reserve_file(broken);
    word(bytes,69,3,0x7fc00000);
    {
        std::ofstream out(broken,std::ios::binary);
        out.write(bytes.data(),static_cast<std::streamsize>(bytes.size()));
        out.close();
        check(bool(out),"could not write the partial BAS fixture");
    }
    using Catalog=DosPoint::Catalog;
    const auto run=[&](const std::string& text,DosOptions opts={}) {
        auto job=parse_dos(text);
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        check(bool(job.shock_catalog),"automatic PS/WS did not select installed ASTRA.BAS");
        opts.shock_temperature_auto=job.shock_velocity_m_s && !opts.temperature_bounds_explicit;
        return execute_dos(job,opts,nasa_species());
    };
    const auto matches=[](const DosPoint& p,double temperature) {
        return p.shock_result && p.error.empty() &&
            std::abs(p.shock_result->tp_result.temperature_K-temperature)<.02;
    };
    const auto prefix=std::string("<Noion<Shock>P=.1,I=600,V=2.5,");
    const auto sodium=prefix+"WS=500,(100%Na),FIX=Na-1,DEL=Na2;";
    DosOptions limited;
    limited.temperature_bounds_explicit=true;
    limited.t_min=650;limited.t_max=700;
    for(const auto& options:{DosOptions{},limited}) {
        const auto report=run(sodium,options);
        const auto& point=report.points.at(0);
        check(point.catalog==Catalog::bas && point.partial_shock && matches(point,687.704) &&
              amount(point.shock_result->tp_result,"Na")==1 &&
              std::abs(amount(point.shock_result->tp_result,"Na(c)")-42.49761)<1e-5 &&
              std::abs(point.shock_result->hugoniot_residual_J_kg)<.01,
              "WS lost the condensate with all gas prescribed by FIX");
    }
    limited.t_min=720;limited.t_max=850;
    check(!run(sodium,limited).points.at(0).shock_result,"WS escaped explicit bounds with only fixed gas");
    for(bool ws:{true,false}) {
        const auto condition=std::string(ws?"WS=500":"PS=.3");
        for(const auto* mode:{"Noion","Ion"}) {
            const auto fixed=run(std::string("<")+mode+"<Shock>P=.1,I=600,V=2.5,"+condition+",(100%N2),FIX=N-.1;");
            const auto& post=fixed.points.at(0);
            check(post.catalog==Catalog::bas && matches(post,ws?1105.599:1124.949) &&
                  amount(post.shock_result->tp_result,"N")==.1 &&
                  std::find(post.candidates.begin(),post.candidates.end(),"N")==post.candidates.end() &&
                  std::abs(post.shock_result->hugoniot_residual_J_kg)<.1,
                  "Shock lost FIX, the energy balance or the installed gas catalog");
        }
        const auto unassigned=run(prefix+condition+",(3.9948%Ar),(96.0052%He),FIX=Ar-.1;");
        const auto& bad=unassigned.points.at(0);
        check(!bad.shock_result && bad.catalog==Catalog::bas &&
              bad.error.find("Ar. Остаток 0.9 моль/кг")!=std::string::npos &&
              std::any_of(bad.warnings.begin(),bad.warnings.end(),[](const auto& text) {
                  return text.find("NASA")!=std::string::npos && text.find("Ar. Остаток 0.9 моль/кг")!=std::string::npos;
              }),"Shock lost the unassigned element in the BAS or NASA diagnostic");
        // Ag has no compatible cation. With all atoms consumed by
        // neutral FIX the result must not depend on a second row with Ar.
        const auto ag=std::string("<Ion<Shock>P=.1,I=2700,V=2.5,")+condition+",";
        const std::string fix=",FIX=Ag-9.270572791610503;";
        for(const auto* feed:{"(100%Ag)","(N0%Ag),N0=100","(N0%Ag),(N1%Ar),N0=100,0,N1=0,100"}) {
            const auto full=run(ag+feed+fix);
            const auto& row=full.points.at(0);
            check(row.catalog==Catalog::bas && matches(row,ws?1614.19242:2191.60074) &&
                  !row.shock_result->tp_result.ionized && amount(row.shock_result->tp_result,"Ag")==9.270572791610503 &&
                  std::abs(row.shock_result->hugoniot_residual_J_kg)<.001,
                  "Shock lost the fully prescribed neutral composition without a cation");
            if(full.points.size()>1)check(!full.points.at(1).error.empty() && !full.points.at(1).shock_result,
                                         "excess Ag in a different row bypassed FIX validation");
        }
        // The extra dimer covers colder temperatures than the fixed
        // gas, but no silver remains available to form that dimer.
        for(const auto* feed:{"(100%Ag)","(N0%Ag),(N1%Ar),N0=100,0,N1=0,100"}) {
            auto job=parse_dos("<Ion<Shock<Incomp>P=.1,I=2700,V=2.5,"+condition+","+
                               feed+fix+"\nAg2,200,6000,45,5,0,0,0,0,0,-20000;\nEND");
            const auto& source=job.composition_points.size()>1 ? broken : path;
            apply_local_astra_catalog(job,source.parent_path()/"data"/"unused-index-test.txt");
            DosOptions options;
            options.shock_temperature_auto=ws;
            const auto full=execute_dos(job,options,nasa_species());
            const auto& row=full.points.at(0);
            check(row.incomp_bas && matches(row,ws?1614.19242:2191.60074) &&
                  row.candidates.empty() && amount(row.shock_result->tp_result,"Ag")==9.270572791610503,
                  "Incomp changed the WS bracket for a fully fixed neutral gas");
        }
        const auto missing=run(ag+"(N0%Ar),(N1%Lu),N0=100,0,N1=0,100;");
        check(missing.points.at(1).error.find(ws?"WS:":"PS:")!=std::string::npos,
              "missing gas data diagnostic names the wrong Shock condition");
        // A directory-only identity is a valid DEL, but is absent from
        // the smaller catalog used to plan PS and WS temperature bands.
        const auto ni=prefix+condition+",(98%Ar),(2%Ni)";
        const auto inactive=run(ni+",DEL=N3,K*C;");
        check(inactive.excluded_species==std::vector<std::string>{"N3","C(c)"} &&
              inactive.points.at(0).catalog==Catalog::bas &&
              matches(inactive.points.at(0),ws?2275.764:2191.462),
              "inactive BAS exclusions must not block Shock");
        const auto disabled=run(ni+",DEL=+1*Ar,+1*N;");
        check(disabled.excluded_species==std::vector<std::string>{"Ar+","N+"} &&
              disabled.points.at(0).catalog==Catalog::bas &&
              matches(disabled.points.at(0),ws?2275.764:2191.462) &&
              disabled.points.at(0).candidates==inactive.points.at(0).candidates,
              "a disabled ion must not move Noion Shock to NASA");
        const auto selected=run(ni+",DEL=Ni;");
        const auto mixed=run(ni+",DEL=N3,Ni;");
        const auto& after=mixed.points.at(0);
        check(mixed.excluded_species==std::vector<std::string>{"N3","Ni"} &&
              selected.points.at(0).shock_result && after.catalog==Catalog::bas &&
              matches(after,selected.points.at(0).shock_result->tp_result.temperature_K) &&
              std::find(after.candidates.begin(),after.candidates.end(),"Ni")==after.candidates.end() &&
              amount(after.shock_result->tp_result,"Ni(c)")>0,
              "an inactive Shock DEL must not mask an active gas exclusion");
        const auto variable=run(prefix+condition+",(N0%Ar),(N1%Ni),N0=100,98,N1=0,2,DEL=N3;");
        check(variable.points.size()==2 && variable.points[0].catalog==Catalog::bas &&
              variable.points[1].catalog==Catalog::bas && matches(variable.points[1],ws?2275.764:2191.462),
              "an inactive Shock DEL must not change the source in a series");
        const auto al=run(prefix+condition+",(98%Ar),(2%Al),DEL=Al;");
        const auto& p=al.points.at(0);
        check(al.status=="partial" && p.catalog==Catalog::bas && al.job.local_astra_catalog_sha256 &&
              al.excluded_species==std::vector<std::string>{"Al"} && matches(p,ws?2237.897:2153.5) &&
              amount(p.shock_result->tp_result,"Al(c)")>0 &&
              p.shock_result->tp_result.gas_only_condensed_volume_ignored,
              "Shock DEL=Al must retain the BAS condensate");
        const auto series=run("<Shock<Noion>P=.1,I=600,6000,12000,V=2.5,"+condition+",(80%N2),(20%O2);");
        const auto& pts=series.points;
        check(pts.size()==3 && pts[0].catalog==Catalog::bas && pts[1].catalog==Catalog::bas &&
              pts[2].catalog==Catalog::nasa && warned(pts[2],"NASA") &&
              matches(pts[0],ws?1162.097:1178.326) && matches(pts[1],ws?4379.299:4030.467) &&
              matches(pts[2],ws?6629.0:6058.41),"Shock NASA fallback must be confined to the missing state");
        const auto text=dos_report(series);
        check(text.find("Термоданные точки — ASTRA.BAS")!=std::string::npos &&
              text.find("Термоданные точки — NASA9_pinned")!=std::string::npos &&
              dos_json(series).find("mixed_pinned_nasa_astra_unverified")!=std::string::npos,
              "mixed Shock sources are missing from the report");
    }
    const auto blocked=run("<Noion<Shock>P=.1,I=12000,V=2.5,WS=500,(98%Ar),(2%Al),DEL=Al;");
    const auto& missed=blocked.points.at(0);
    check(missed.catalog==Catalog::bas && !missed.error.empty() && missed.shock_segment_search &&
          warned(missed,"NASA") && warned(missed,"Участок (") && warned(missed,"данными для Al") &&
          warned(missed,"решения по энергии") &&
          !warned(missed,"Partially covered species"),"failed retry reported the initial NASA scan instead of the segment failures");
    const auto oxygen=run(prefix+"WS=500,(98%Ar),(2%O2),DEL=O,O2;");
    check(matches(oxygen.points.at(0),1961.85),"Shock BAS oxygen exclusions changed");
    const auto argon=prefix+"WS=500,(100%Ar);";
    DosOptions opts;
    opts.temperature_bounds_explicit=true;
    opts.t_min=2350;opts.t_max=2360;
    check(matches(run(argon,opts).points.at(0),2354.778),"BAS WS did not refine a bounded pressure grid");
    opts.t_min=2600;opts.t_max=2700;
    const auto missing=run(argon,opts);
    const auto& failed=missing.points.at(0);
    check(!failed.shock_result && !failed.error.empty() && failed.catalog==Catalog::bas &&
          failed.shock_pressure_trace && warned(failed,"NASA") && warned(failed,"unbracketed"),
          "failed NASA retry lost the original bounded BAS diagnostics");
    const auto ion=run("<Shock<Ion>P=.1,I=600,V=2.5,WS=500,(80%N2),(20%O2);");
    check(ion.implicit_astra_electron && ion.options.t_max<100000 && ion.options.t_min>1 &&
          matches(ion.points.at(0),1162.097) && dos_json(ion).find("NASA9 ion catalog")==std::string::npos,
          "Shock BAS ion source or temperature limits came from the wrong table");
    const auto high=run("<Shock<Ion>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2);");
    check(matches(high.points.at(0),14020.44) && high.thermodynamic_data.kind=="NASA9_pinned" &&
          !high.implicit_astra_electron && !high.job.local_astra_catalog_sha256 &&
          dos_json(high).find("Использована встроенная база NASA")!=std::string::npos,
          "high temperature Shock must switch sources without retaining BAS metadata");
}

// Keep large batches of DosJob/DosResult fixtures in separate stack
// frames. The solver can itself perform nested catalog and range checks.
void check_installed_catalog(const std::filesystem::path& path) {
    std::ifstream input(path,std::ios::binary);
    check(input.good(),"could not open ASTRA.BAS");
    const std::string bytes{std::istreambuf_iterator<char>(input),{}};
    check(matches_astra_bas_index(bytes),"unexpected ASTRA.BAS directory");
    check(matches_astra_bas_peroxide_fit(bytes),"unexpected H2O2(c) coefficients");
    check(matches_astra_bas_nitrate_fits(bytes),"unexpected N2H4O3(c) coefficients");
    check_isolated_transitions(path,bytes);
    check_condensed_transitions(path,bytes);
    check_inverse_table_gap(path);
    check_nickel_entropy(path);
    check_nitrate_transitions(path);
    check_nosol_alkali(path);
    check_shock_bas(path,bytes);
    {
        const auto run=[&](const std::string& feed,bool nosol) {
            auto job=parse_dos(std::string(nosol?"<Noion<NoSol<Incomp>":"<Noion<Incomp>")+
                "P=.1,T=500,1000,2000,"+feed+";\nHe,200,6000,45,5,0,0,0,0,0,0;\nEND");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            check(bool(job.incomp_base),"missing BAS overlay for NoSol test");
            return execute_dos(job,{},nasa_species());
        };
        const auto normal=run("[He]=1,[Ar]=1",false);
        const auto gases=run("[He]=1,[Ar]=1",true);
        check(gases.points.size()==3 && dos_report(gases).find("NoSol")!=std::string::npos,
              "gas-only NoSol supplement lost conditions or warning");
        for(size_t i=0;i<3;++i)
            check(gases.points[i].incomp_bas && gases.points[i].candidates==normal.points[i].candidates &&
                  direct_state(gases.points[i]).properties.enthalpy_J==direct_state(normal.points[i]).properties.enthalpy_J,
                  "NoSol changed inert Incomp products or gas fits");
        bool blocked=false;
        try {(void)run("[He]=1,[Ni]=1",true);}
        catch(const std::runtime_error& e) {
            const std::string message=e.what();
            blocked=message.find("NoSol")!=std::string::npos && message.find("ASTRA.BAS")!=std::string::npos &&
                    message.find("Ni")!=std::string::npos;
        }
        check(blocked,"NoSol missed a condensate supplied only by the installed BAS");
    }
    {
        auto job=parse_dos("<Ion>P=.1,T=2500,[Xe]=1,[K]=1,FIX=-1*K-.001,DEL=Xe2;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(report.excluded_species==std::vector<std::string>{"Xe2"} &&
              std::count_if(report.warnings.begin(),report.warnings.end(),[](const auto& warning){
                  return warning.find("DEL=Xe2")!=std::string::npos && warning.find("NASA")!=std::string::npos;
              })==1 && std::none_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){return a.name=="Xe2";}),
              "FIX fallback to NASA lost the BAS-only DEL identity or warning");
    }
    for(std::size_t slot=236;slot<=240;++slot) {
        auto edited=bytes;
        word(edited,slot,3,0x7fc00000);
        check(matches_astra_bas_index(edited) && !matches_astra_bas_nitrate_fits(edited),
              "directory alone must not validate the transition fits");
    }
    auto changed=bytes;
    word(changed,10,3,0x7fc00000);
    check(matches_astra_bas_index(changed) && !matches_astra_bas_peroxide_fit(changed),
          "directory alone must not validate the peroxide fit");
    const auto filtered=decode_astra_bas_index(changed,{inputs({"H","O"})},false,true,{"H2O2(c)"});
    check(!filtered.index.intervals.count("H2O2(c)") && filtered.index.intervals.count("H2O2"),
          "excluded peroxide fit affected the remaining catalog");
    auto bad=bytes;
    word(bad,4207,18,0);
    check(!matches_astra_bas_index(bad),"missing last directory record went undetected");
    bad=bytes;
    word(bad,0,1,0);
    check(!matches_astra_bas_index(bad),"changed interval went undetected");
    ElementVector feed{};
    for(std::size_t e=0;e<element_count;++e)if(atomic_mass_g_mol(e))feed[e]=1;
    const auto raw=decode_astra_bas_index(bytes,{feed},false,false);
    const auto groups=group_astra_records(raw.species,false,{},&raw.index);
    check(raw.species.size()==3855 && groups.size()==2349,"incorrect full neutral inventory");
    const auto all=decode_astra_bas_index(bytes,{feed},true,true);
    check(all.species.size()==2522 && all.index.intervals.size()==2522,"incorrect full ion inventory");
    for(const std::string element:{"As","Dy","Ho","Tm","Lu"})
        check(!all.index.intervals.count(element) && all.index.condensed_intervals(element+"(c)")>0,
              "incorrect carrier for element without neutral atomic gas");
    for(const auto* name:{"As2","As3","As4","Bi","BI","Bi2","BI2","Bi3","BI3","Hf","HF"})
        check(find_species(all.species,name).atoms==formula_atoms(name),"ambiguous catalog formula");
    std::size_t positive=0,negative=0,solids=0;
    for(const auto& row:all.species) {
        check(all.index.intervals.at(row.name)==row.intervals.size(),"wrong indexed interval count");
        positive+=row.charge>0;
        negative+=row.charge<0 && row.name!="e-";
        solids+=row.condensed;
        for(const auto& part:row.intervals)validate_astra_properties(row,(part.minimum_K+part.maximum_K)/2);
    }
    check(positive==116 && negative==56 && solids==705,"incorrect phase or charge counts");
    // Adding an independent metal mixture must not change the validated
    // phase set of the H/N/O point in the same job.
}

void check_installed_series(const std::filesystem::path& path) {
    if(path.filename()=="ASTRA.BAS") {
        // A dormant Tfr must not switch ordinary jobs to NASA.
        for(const auto* input:{"<Noion>P=.1,T=1000,Tfr=800,[Se]=1;",
                               "<Noion>P=.1,T=1000,Tfr=800,(N0%He),(N1%Ar),N0=20,30,N1=80,70;"}) {
            auto job=parse_dos(input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS" &&
                  report.points.size()==(job.composition_points.empty()?1u:2u),"Tfr disabled ASTRA.BAS");
            for(const auto& point:report.points)(void)direct_state(point);
        }
        check_high_temperature(path);
        check_fixed_vapor(path);
        check_fixed_vapor_in_argon(path);
        check_fixed_salt_balances(path);
        check_excluded_vapor(path);
        check_incomp_tables(path);
        check_incomp_boundaries(path);
        check_incomp_mx_inverse(path);
        check_neutral_fix_sources(path);
        check_molecular_carriers_after_fix(path);
        for(bool volume:{false,true})check_anion_after_neutral_fix(path,volume);
        check_silicate_balances(path);
        check_undiluted_silicates(path);
        check_alkali_vapor_remainders(path);
        check_competing_silicates(path);
        check_twenty_element_feed(path);
        check_mineral_traces(path);
        check_ternary_condensates(path);
        check_constrained_vapor(path);
        check_peroxide(path);
        check_salt_traces(path);
        check_silver_solution(path);
        check_metal_solutions(path);
        check_compound_solutions(path);
        check_compound_activities(path);
        check_closed_mx_pair(path);
        check_single_solution_fixed_ion(path);
        check_solution_without_atomic_gas(path);
        check_solution_ion_restarts(path);
        check_binary_without_carrier(path);
        check_paired_salt_solutions(path);
        check_compound_coexistence(path);
        check_single_component_solutions(path);
        for(const std::string element:{"Dy","Ho","Tm"}) {
            auto job=parse_dos("<Ion>P=.1,T=4000,5000,6000,["+element+"]=1;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.points.size()==3 && report.job.local_astra_catalog_source=="ASTRA.BAS",
                  "pure charged vapor data source");
            for(size_t i=0;i<report.points.size();++i) {
                const auto& state=direct_state(report.points[i]);
                const bool gas=i==2 || (i==1 && element=="Tm");
                const double inventory=1000./atomic_mass_g_mol(*element_index(element)).value();
                std::map<std::string,double> n;
                for(const auto& a:state.amounts)n[a.name]=a.moles;
                check(n.size()==3 && std::abs(n.at(element+"+")-(gas?inventory:0))<1e-9 &&
                      std::abs(n.at("e-")-n.at(element+"+"))<1e-9 &&
                      std::abs(n.at(element+"(c)")-(gas?0:inventory))<1e-9,
                      "pure charged vapor amounts");
                check(state.ionized && state.max_kkt_residual<=1e-8 &&
                      std::abs(state.properties.ideal_gas_volume_m3-
                               2*n.at("e-")*gas_constant*state.temperature_K/100000)<1e-9,
                      "pure charged vapor pressure and equilibrium");
            }
        }
        check_silicon_solution(path);
        check_fluoride_solutions(path);
        check_alkali_solution_fixed_vapor(path);
        check_alkali_solution_fixed_cations(path);
        check_alkali_solution_fixed_condensate(path);
        check_mx_carriers(path);
        check_mx_fixed_traces(path);
        check_mx_exhausted_element(path);
        check_two_alkali_solutions(path);
        check_halide_gas_traces(path);
        check_halide_vapor_exchange(path);
        check_mixed_halide_traces(path);
        check_remaining_alkali(path);
        check_oxide_mx(path);
        check_lime_solution(path);
        check_unknown_mx_condensate(path);
        check_dos_examples(path);
        check_nasa_job_exclusions(path);
        check_zirconium_hint(path);
        for(bool ion:{false,true})check_uv_composition_hints(path,ion);
        check_gap_hints(path);
        check_binary_vapor_excess(path);
        check_trace_condensate_in_vapor(path);
        check_bromide_vapor(path);
        check_multicomponent_saturation(path);
        for(const auto* state:{"P=.1,T=3000","V=1,T=3000","P=.1,I=1500","V=1,U=1500","P=.1,S=5","V=1,S=5"}) {
            for(const auto* name:{"KRb","RbK","KRb01,KRb","KRb,KRb01","Rb01K01,RbK","RbK,Rb01K01"}) {
                auto job=parse_dos(std::string("<Noion>")+state+",(10%K1Rb),(90%Ar),DEL="+name+";");
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                check(job.local_astra_catalog_source=="ASTRA.BAS","missing K/Rb catalog");
                check_krb_error(job,nasa_species(),true);
            }
        }
        for(const auto* name:{"K1Rb","K01Rb01"}) {
            auto corrected=parse_dos(std::string("<Noion>P=.1,T=3000,(10%K1Rb),(90%Ar),DEL=")+name+";");
            apply_local_astra_catalog(corrected,path.parent_path()/"data"/"unused-index-test.txt");
            const auto excluded=execute_dos(corrected,{},nasa_species());
            check(excluded.excluded_species==std::vector<std::string>{"KRb"} && excluded.points.size()==1 &&
                  excluded.points.front().output,"DEL=K1Rb did not remove the intended species");
        }
        for(const bool reverse:{false,true})for(const auto* axis:{"P=.1","V=1"}) {
            const auto variables=reverse ? "N0=0,100,N1=100,0;" : "N0=100,0,N1=0,100;";
            auto ion=parse_dos(std::string("<Ion>")+axis+",T=3000,(N0%Se),(N1%Cu),"+variables);
            apply_local_astra_catalog(ion,path.parent_path()/"data"/"unused-index-test.txt");
            const auto charged=execute_dos(ion,{},nasa_species());
            check(ion.ionized && charged.points.size()==2 && charged.points[!reverse].output &&
                  charged.points[reverse].error.find("нет положительного иона")!=std::string::npos,
                  "composition without a cation must retain its Ion error and leave Cu intact");
            auto neutral=parse_dos(std::string("<Noion>")+axis+",T=3000,5000,(N0%Ni),(N1%Ar),"+variables);
            apply_local_astra_catalog(neutral,path.parent_path()/"data"/"unused-index-test.txt");
            const auto series=execute_dos(neutral,{},nasa_species());
            const std::size_t ni=reverse ? 2 : 0;
            check(series.points.size()==4 && series.points[ni].output &&
                  series.points[ni+1].output && warned(series.points[ni+1],"Ni(c)") &&
                  series.points[2-ni].output && series.points[3-ni].output && !warned(series.points[3-ni],"Ni(c)"),
                  "missing Ni(c) interval must affect only the hot Ni composition");
        }
        for(const auto* mode:{"Noion","Ion"})for(const std::string element:{"Dy","Ho","Tm","Lu"}) {
            auto job=parse_dos(std::string("<")+mode+">V=1,T=1000,3000,(N0%"+element+"),(N1%Ar),N0=100,90,N1=0,10;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.points.size()==4,"wrong composition grid size");
            for(std::size_t i=0;i<report.points.size();++i) {
                const bool partial=i<2 && (element=="Lu" || std::string_view(mode)=="Noion");
                const auto& point=report.points[i];
                check(point.error.empty() && point.condensate_tv.has_value()==partial &&
                      point.output.has_value()!=partial,"pure phase report altered a gas mixture");
            }
        }
        struct Constraint { const char* text; const char* removed; const char* fixed; };
        const Constraint cases[]{
            {"[Hf]=1,[H]=1,[F]=1,DEL=Hf,FIX=H1F-.01","Hf","HF"},
            {"[Hf]=1,[H]=1,[F]=1,DEL=H1F,FIX=Hf-.01","HF","Hf"},
            {"[Bi]=1,[B]=1,[I]=1,DEL=B1I,FIX=Bi-.01","BI","Bi"},
            {"[Bi]=1,[B]=1,[I]=1,DEL=Bi,FIX=B1I-.01","Bi","BI"}
        };
        for(const auto& item:cases)for(const auto* axis:{"P=.1","V=1"}) {
            auto job=parse_dos(std::string("<Noion>")+axis+",T=2000,3000,4000,"+item.text+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==3 &&
                  report.excluded_species==std::vector<std::string>{item.removed} &&
                  report.fixed_species.size()==1 && report.fixed_species.front().first==item.fixed,
                  "DEL or FIX conflated an element and a compound");
            for(const auto& point:report.points)
                check(point.error.empty() && point.output,"constrained catalog mixture failed");
        }
        // With a gas made almost entirely of CO2 or K2CO3 at the first
        // Newton step, the carrier equation can be numerically singular.
        // Compare selected amounts against DOSBox including loss of the
        // liquid solution at 1200 K under fixed pressure.
        for(const auto* mode:{"<Noion>P=.1", "<Ion>P=.1", "<Noion>V=.01"}) {
            const bool volume=std::string_view(mode).find("V=")!=std::string_view::npos;
            for(bool binary:{false,true}) {
                auto source=std::string(mode)+",T=850,1200,[C]=1,[O]=1,[Ar]=1,"+
                    (binary?"[K]=1,[Na]=1,MX1=K*K,K*Na;":"MX2=K*C;");
                auto job=parse_dos(source);
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                const auto grid=execute_dos(job,{},nasa_species());
                check(grid.job.mx_catalog && grid.points.size()==2,"MX installed series");
                for(unsigned i=0;i<2;++i) {
                    const auto& state=direct_state(grid.points[i]);
                    check(state.ideal_solution_model && state.max_kkt_residual<1e-8,"MX verification");
                    std::map<std::string,double> solution;
                    for(const auto& a:state.amounts)if(a.solution_group) {
                        check(a.solution_group==(binary?1:2),"MX solution group changed");
                        solution[a.name]=a.moles;
                    }
                    if(!binary) {
                        const double carbon=volume?(i?4.82966:7.24861):(i?.134895:6.07697);
                        check(solution.size()==1 && std::abs(solution.at("C(c)")-carbon)<.0001,"MX2 carbon amount");
                    } else {
                        const double potassium=volume?(i?3.40598:2.55861):(i?0:2.34765);
                        const double sodium=volume?(i?6.60619:7.68693):(i?0:7.502);
                        check(solution.size()==2 && std::abs(solution.at("K(c)")-potassium)<.0003 &&
                              std::abs(solution.at("Na(c)")-sodium)<.0003,"MX1 alkali amounts");
                        if(i && !volume)check(solution.at("K(c)")==0 && solution.at("Na(c)")==0,"unstable MX1");
                    }
                }
            }
        }
        // ZrS2 and ZrSi2 are missing from the built-in catalog. They
        // exhaust the bulk inventory and leave no stable MX solution.
        // Project out both phases before comparing the trace quantities.
        auto mx=parse_dos("<Noion>P=1,T=500,850,[Zr]=1,[Si]=1,[S]=1,[Ar]=4,MX1=k*Zr,k*SiS;");
        apply_local_astra_catalog(mx,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(mx,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==2,
              "installed MX catalog missing");
        for(const auto& point:report.points){
            check(point.output && point.output->snapshot,"missing MX output");
            const auto& state=*std::get<SingleSnapshot>(point.output->snapshot->result).tp_result;
            double plus=0,minus=0;
            std::map<std::string,double> amounts;
            for(const auto& a:state.amounts){
                amounts[a.name]=a.moles;
                const auto& atoms=find_species(report.job.mx_catalog->species,a.name).atoms;
                const double delta=2*atoms[*element_index("Zr")]-atoms[*element_index("Si")]-atoms[*element_index("S")];
                if(delta>0)plus+=delta*a.moles;
                if(delta<0)minus-=delta*a.moles;
            }
            check(amounts.at("ZrS2(c)")>1 && amounts.at("ZrSi2(c)")>1 &&
                  amounts.at("Zr(c)")==0 && amounts.at("SiS(c)")==0,"unstable solution reported");
            check(plus>0 && minus>0 && std::abs(plus/minus-1)<1e-8,"unbalanced MX traces");
        }
        for(const auto* prefix:{"<Noion>P=.1,T=3000,", "<Ion>P=.1,T=3000,", "<Noion>P=.1,I=1500,"}) {
            auto job=parse_dos(std::string(prefix)+"(N0%H2O),(N1%N2),(N2%Cu),N0=50,0,N1=50,0,N2=0,100;");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            check(job.local_astra_index && job.composition_points.size()==2,"missing mixed series index");
            const auto& names=job.local_astra_index->intervals;
            check(names.count("Cu") && names.count("H2O2") && names.count("H2O2(c)") && names.at("N2H4O3(c)")==5,
                  "mixed series changed H/N/O phase selection");
        }
    }
}

void check_installed_mx(const std::filesystem::path& path) {
    // Default bounds may be limited to the range with known liquid K
    // and Na. Explicit bounds, even if numerically identical, are binding.
    {
        const auto run=[&](const std::string& input,const DosOptions& opts) {
            auto job=parse_dos(input);
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            return execute_dos(job,opts,nasa_species());
        };
        const std::string input="<Ion>V=.01,U=973.848,[K]=1,[Na]=1,MX1=K*K,K*Na;";
        const auto limited=run(input,{});
        check(limited.status=="partial" && limited.job.mx_catalog &&
              limited.points.at(0).uv_result && std::abs(limited.points[0].uv_result->tv_result.temperature_K-1200)<.05 &&
              std::any_of(limited.warnings.begin(),limited.warnings.end(),[](const auto& w) {
                  return w.find("2200 < T ≤ 4000")!=std::string::npos;
              }),"MX default range did not retain the available BAS interval");
        DosOptions manual;
        manual.temperature_bounds_explicit=true;
        const auto explicit_range=run(input,manual);
        for(const std::string mode:{"<Ion>","<Noion>"})for(bool entropy:{false,true}) {
            const auto source=mode+"P=.1,"+(entropy?"S=5.17928":"I=-5701.5")+",[Na]=2,[F]=1,MX2=K*Na1F,K*Na;";
            const auto fluoride=run(source,{});
            const auto& pt=fluoride.points.at(0);
            check(fluoride.status=="partial" && fluoride.job.mx_catalog && pt.has_full_result() &&
                  fluoride.options.t_min==std::nextafter(1269.,2300.) && fluoride.options.t_max==2300 &&
                  std::any_of(fluoride.warnings.begin(),fluoride.warnings.end(),[](const auto& w) {
                      return w.find("1000 ≤ T ≤ 1269")!=std::string::npos && w.find("2300 < T ≤ 4000")!=std::string::npos;
                  }),"missing bounds or BAS data for the Na/NaF solution");
            const auto& state=entropy?pt.ps_result->tp_result:
                std::get<SingleSnapshot>(pt.output->snapshot->result).hp_result->tp_result;
            check(std::abs(state.temperature_K-1400)<.006 && amount(state,"NaF(c)")>15 &&
                  amount(state,"Na(c)")>3,"Na/NaF inversion differs from DOSBox");
            const auto bound=run(source,manual);
            check(bound.options.t_min==1000 && bound.options.t_max==4000 &&
                  !bound.points.at(0).temperature_hint,"manual MX range was replaced");
        }
        for(const std::string mode:{"Ion","Noion"})for(bool reverse:{false,true}) {
            const auto source="<"+mode+">P=.1,I=-5701.5,5226.4337744,[Na]=2,[F]=N0,N0="+
                              (reverse?"0,1":"1,0")+",MX2=K*Na1F,K*Na;";
            const auto mixed=run(source,{});
            const auto& salt=mixed.points.at(reverse?2:0);
            const auto& pure=mixed.points.at(reverse?1:3);
            check(mixed.job.mx_catalog && mixed.points.size()==4 && salt.has_full_result() && pure.has_full_result() &&
                  warned(salt,"1000 ≤ T ≤ 1269") && !warned(pure,"1269") && warned(pure,"2300 < T ≤ 4000") &&
                  mixed.options.t_min==1000 && mixed.options.t_max==4000,"MX inverse bounds leaked to another feed");
            const auto temperature=[](const auto& p){
                return std::get<SingleSnapshot>(p.output->snapshot->result).hp_result->tp_result.temperature_K;
            };
            check(std::abs(temperature(salt)-1400)<.006 && std::abs(temperature(pure)-1200)<.001,
                  "NaF phase transition erased a valid Na solution");
        }
        check(!explicit_range.job.mx_catalog && explicit_range.options.t_max==4000,
              "MX shortened explicitly requested bounds");
        const auto gap=run("<Ion>V=1,U=-1207.51,[C]=1,[O]=1,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;",{});
        const auto& point=gap.points.at(0);
        check(!point.error.empty() && !point.uv_result && !point.alternative_count() &&
              warned(point,"1200 К U = -1207.51516") && warned(point,"1200.0000000000002 К U = -1207.50788"),
              "MX must report the verified energies across the jump, without interpolating");
        check(dos_json(gap).find("скачок U")!=std::string::npos && dos_report(gap).find("скачок U")!=std::string::npos,
              "MX jump missing from report");
    }
    // At 1200 K C(c) changes fit. A change of active phases elsewhere
    // in the search interval must not erase the verified boundary state.
    // In the alkali mixture only K and Na belong to the solution. A
    // separate Na2O(c) fit must not force a switch to NASA.
    for(const std::string prefix:{"<Noion>P=.1","<Ion>P=.1","<Noion>V=.01"}) {
        const bool volume=prefix.find("V=")!=std::string::npos;
        for(bool alkali:{false,true}) {
            if(alkali && prefix!="<Noion>P=.1")continue;
            const std::string feed=alkali ? ",[C]=1,[O]=1,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;"
                                         : ",[C]=1,[O]=1,[Ar]=1,MX1=K*C;";
            const auto run=[&](DosJob job,const DosOptions& opts) {
                apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
                auto result=execute_dos(job,opts,nasa_species());
                check(result.job.mx_catalog && result.job.local_astra_catalog_source=="ASTRA.BAS" &&
                      result.points.size()==1,"MX inverse phase search lost the BAS catalog");
                return result;
            };
            const auto direct=run(parse_dos(prefix+",T=1200"+feed),{});
            const auto& reference=direct_state(direct.points.front());
            DosOptions opts;
            opts.t_min=alkali?1100:1000;
            opts.t_max=alkali?1300:4000;
            opts.temperature_bounds_explicit=true;
            for(bool entropy:{false,true}) {
                if(alkali && entropy)continue;
                auto job=parse_dos(prefix+(entropy?",S=0":volume?",U=0":",I=0")+feed);
                // Keep the full precision of the direct calculation at the join.
                if(entropy)job.entropy_kJ_kg_K=reference.properties.entropy_J_per_K/1000;
                else if(volume)job.internal_energy_kJ_kg=(reference.properties.enthalpy_J-
                                                         reference.pressure_Pa*job.volume_m3_kg)/1000;
                else job.enthalpy_kJ_kg=reference.properties.enthalpy_J/1000;
                const auto inverse=run(job,opts);
                const auto& point=inverse.points.front();
                check(point.error.empty() && !point.skipped,"MX inverse lost a verified temperature");
                const auto& state=entropy ? (volume?point.vs_result.value().tv_result:point.ps_result.value().tp_result)
                    : volume ? point.uv_result.value().tv_result
                    : std::get<SingleSnapshot>(point.output.value().snapshot.value().result).hp_result.value().tp_result;
                check(state.temperature_K==1200 && state.ideal_solution_model,"MX inverse missed the exact BAS join");
                if(!alkali)check(warned(point,"активных фаз"),"MX inverse did not report the unverified phase interval");
            }
        }
    }
    // Identical trial temperatures at a second pressure or volume need
    // new equilibrium states, including their own active phase sets.
    for(bool volume:{false,true}) {
        auto job=parse_dos(volume ?
            "<Noion>V=.01,.02,S=4.4772076291655383,[C]=1,[O]=1,[Ar]=1,MX1=K*C;" :
            "<Ion>P=.1,.2,S=6.3977684206685597,[C]=1,[O]=1,[Ar]=1,MX1=K*C;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.points.size()==2 && report.job.mx_catalog,"missing MX series endpoints");
        for(size_t i=0;i<2;++i) {
            const auto& point=report.points[i];
            const auto& state=volume ? point.vs_result.value().tv_result : point.ps_result.value().tp_result;
            const double expected=i==0 ? 1200 : volume ? 1105.01076 : 1448.60306;
            check(std::abs(state.temperature_K-expected)<.001 && warned(point,"активных фаз"),
                  "MX series reused a different point's equilibrium or lost a phase warning");
            if(volume)check(std::abs(state.properties.ideal_gas_volume_m3-.01*(i+1))<1e-10,"MX series volume");
            else check(state.pressure_Pa==1e5*(i+1),"MX series pressure");
        }
    }
    // A numerical failure elsewhere in the bracket must be reported
    // without discarding the independently verified solution at 1200 K.
    for(bool volume:{false,true}) {
        auto job=parse_dos(volume ?
            "<Noion>V=.01,U=-2013.7933181253882,[C]=1,[O]=1,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;" :
            "<Noion>P=.1,S=6.0980601141210489,[K]=1,[Na]=1,MX1=K*K,K*Na;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions opts;
        opts.t_min=1000;
        opts.t_max=2000;
        opts.temperature_bounds_explicit=true;
        const auto report=execute_dos(job,opts,nasa_species());
        const auto& point=report.points.at(0);
        check(point.error.empty() && !point.skipped && warned(point,"на участке") &&
              warned(point,volume?"singular":"меняется набор активных фаз") && warned(point,"Поиск здесь не завершён"),
              "MX numerical failure lost the root or did not identify the unverified interval");
        const auto& state=volume ? point.uv_result.value().tv_result : point.ps_result.value().tp_result;
        check(std::abs(state.temperature_K-1200)<1e-5 && state.max_kkt_residual<=1e-8,
              "MX numerical failure changed the verified solution");
    }
    // Two nearby entropy roots must survive an unrelated singularity.
    // The full output must not turn either into an unambiguous answer.
    {
        auto job=parse_dos("<Ion>V=.01,S=3.4379530135797096,[C]=1,[O]=1,[Ar]=1,[K]=1,[Na]=1,MX1=K*K,K*Na;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        DosOptions opts;
        opts.t_min=1000;
        opts.t_max=2000;
        opts.temperature_bounds_explicit=true;
        const auto report=execute_dos(job,opts,nasa_species());
        const auto& point=report.points.at(0);
        const auto& roots=point.temperature_candidates;
        check(!point.vs_result && !point.skipped && point.error.find("несколько решений")!=std::string::npos &&
              roots.size()==2 && roots[0].temperature_K==1200 && roots[1].temperature_K>1200 &&
              roots[1].temperature_K<1200.00001,"MX failed to retain both roots across a phase change");
        for(const auto& state:roots) {
            check(state.max_kkt_residual<=1e-8 && std::abs(state.properties.ideal_gas_volume_m3-.01)<1e-10 &&
                  std::abs(state.properties.entropy_J_per_K-job.entropy_kJ_kg_K*1000)<1e-4,
                  "MX alternative failed volume or entropy verification");
        }
        const auto text=dos_report(report),json=dos_json(report);
        check(warned(point,"меняется набор активных фаз") && text.find("Найденные варианты")!=std::string::npos &&
              text.find("Поиск здесь не завершён")!=std::string::npos &&
              json.find("Поиск здесь не завершён")!=std::string::npos &&
              report.implicit_astra_electron && json.find("\"implicit_electron\"")!=std::string::npos &&
              json.find("\"temperature_candidates\"")!=std::string::npos &&
              json.find("\"result\":")==std::string::npos,"MX alternatives lost in text or JSON");
    }
    // At 1900 K the stability of the gas (Ag) or condensate (Ag/Ar) is
    // indeterminate. Incompatible MX components leave only pure phases.
    // Preserve roots before and after the melting point of silver.
    for(bool carrier:{false,true})for(const double expected:{850.,1450.})for(bool entropy:{true,false}) {
        const std::string prefix=carrier?"<Noion>P=.00576435791868,":"<Noion>P=.002882178959483827,";
        const std::string feed=carrier?",[Ag]=1,[Ar]=1,MX1=K*Zr,K*SiS;":",[Ag]=1,MX1=K*Zr,K*SiS;";
        const auto run=[&](DosJob job) {
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions opts;
            opts.t_min=550;
            opts.t_max=1900;
            opts.temperature_bounds_explicit=true;
            return execute_dos(job,opts,nasa_species());
        };
        const auto reference=run(parse_dos(prefix+"T="+std::to_string(expected)+feed));
        const auto& properties=direct_state(reference.points.at(0)).properties;
        auto job=parse_dos(prefix+(entropy?"S=0":"I=0")+feed);
        if(entropy)job.entropy_kJ_kg_K=properties.entropy_J_per_K/1000;
        else job.enthalpy_kJ_kg=properties.enthalpy_J/1000;
        const auto report=run(job);
        const auto& point=report.points.at(0);
        check(report.job.mx_catalog && point.error.empty() && !point.skipped && warned(point,"1900 К") &&
              warned(point,carrier?"устойчивость конденсата":"устойчивость газовой фазы") && warned(point,"Поиск здесь не завершён"),
              "MX lost the verified Ag state or its saturation warning");
        const auto& state=entropy ? point.ps_result.value().tp_result :
            std::get<SingleSnapshot>(point.output.value().snapshot.value().result).hp_result.value().tp_result;
        check(std::abs(state.temperature_K-expected)<1e-4 && state.max_kkt_residual<=1e-8 &&
              (state.properties.ideal_gas_volume_m3>0)==carrier && !state.ideal_solution_model,
              "MX pure Ag solution changed after an indeterminate phase probe");
    }
    // The zero-potential gas is almost entirely Al2O3. Retrying from
    // the neutral solution must still solve the charged equilibrium.
    for(const std::string extra:{"",",MX2=K*CaO"}) {
        auto job=parse_dos("<Ion>P=.1,T=3000,(50%SiO2),(30%Al2O3),(20%CaO),MX1=K*SiO2,K*Al2O3"+extra+";");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& state=direct_state(report.points.at(0));
        check(report.job.mx_catalog && state.ionized && state.ideal_solution_model && state.max_kkt_residual<=1e-8 &&
              std::abs(amount(state,"SiO2(c)")-4.7552)<.0002 &&
              std::abs(amount(state,"Al2O3(c)")-2.94229)<.0002 &&
              std::abs(amount(state,"CaSiO3(c)")-3.56637)<.0002 && amount(state,"CaO(c)")==0,
              "MX oxide condensates after charged restart");
        for(double residual:state.element_residuals_mol)
            check(std::abs(residual)<1e-8,"MX oxide element balance");
        double positive=0,negative=0;
        for(const auto& a:state.amounts) {
            if(a.charge>0)positive+=a.charge*a.moles;
            if(a.charge<0)negative-=a.charge*a.moles;
            if(a.name=="SiO2(c)" || a.name=="Al2O3(c)")check(a.solution_group==1,"lost MX1 oxide");
        }
        check(amount(state,"e-")>0 && positive>0 && std::abs(negative/positive-1)<1e-9,
              "MX neutral start replaced the final ion balance");
    }
    // A pressure probe at 7536.40095 Pa used to cycle at 850 K.
    // Reinitialising from the solution must keep a positive vapour.
    for(const std::string mode:{"Noion","Ion"}) {
        auto job=parse_dos("<"+mode+">V=.01,T=850,900,950,[K]=1,[Na]=1,MX1=K*K,K*Na;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.points.size()==3,"MX volume grid lost the catalog");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            check(state.ionized==job.ionized && state.ideal_solution_model && state.max_kkt_residual<=1e-8 &&
                  std::abs(state.properties.ideal_gas_volume_m3-.01)<1e-11,"MX volume near saturation");
            if(state.temperature_K==850)check(std::abs(state.pressure_Pa-7536.6)<1,"MX saturation pressure");
            double positive=0,negative=0,liquid=0;
            for(const auto& a:state.amounts) {
                if(a.charge>0)positive+=a.charge*a.moles;
                if(a.charge<0)negative-=a.charge*a.moles;
                if(a.solution_group==1)liquid+=a.moles;
            }
            check(liquid>30 && (!job.ionized || (positive>0 && std::abs(negative/positive-1)<1e-9)),
                  "MX volume lost liquid or charge balance");
        }
    }
    // At zero gas potentials the associated vapour Na3F3 can overwhelm
    // both balance rows. A condensed Na/NaF start must still recover gas.
    for(const std::string mode:{"Noion","Ion"})for(const std::string group:{"MX1=K*Na,K*Na1F","MX2=K*Na1F,K*Na"}) {
        const auto run_salt=[&](const std::string& input) {
            auto job=parse_dos("<"+mode+">"+input+","+group+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.points.size()==1,"Na/NaF MX catalog");
            const auto& state=direct_state(report.points.front());
            check(state.ionized==job.ionized && state.ideal_solution_model && state.max_kkt_residual<1e-8,
                  "Na/NaF MX equilibrium");
            double positive=0,negative=0;
            std::map<std::string,double> solution;
            for(const auto& a:state.amounts) {
                if(a.charge>0)positive+=a.charge*a.moles;
                if(a.charge<0)negative-=a.charge*a.moles;
                if(a.solution_group==(group[2]=='1'?1:2))solution.emplace(a.name,a.moles);
            }
            check(solution.size()==2 && solution.at("Na(c)")>0 && solution.at("NaF(c)")>0,"Na/NaF group");
            if(job.ionized && state.properties.ideal_gas_volume_m3>0)
                check(positive>0 && std::abs(negative/positive-1)<1e-9,"Na/NaF charge");
            for(double residual:state.element_residuals_mol)
                check(std::abs(residual)<1e-8,"Na/NaF element balance");
            if(state.temperature_K==1400)
                check(std::abs(solution.at("Na(c)")-3.60976)<.0001 &&
                      std::abs(solution.at("NaF(c)")-15.3548)<.0001,"Na/NaF DOS amounts");
            return state;
        };
        const auto gas=run_salt("P=.1,T=1400,[Na]=2,[F]=1");
        check(std::abs(gas.properties.ideal_gas_volume_m3-1.33016)<.0001,"Na/NaF vapour volume");
        const auto dense=run_salt("V=.000001,T=1300,[Na]=10,[F]=1");
        check(std::abs(dense.properties.ideal_gas_volume_m3/1e-6-1)<1e-10 &&
              std::abs(dense.pressure_Pa-277122)<1,"Na/NaF dense pressure");
        const auto condensed=run_salt("P=1,T=1300,[Na]=2,[F]=1");
        check(condensed.properties.ideal_gas_volume_m3==0,"Na/NaF unstable gas");
    }
    // At 700 K adjacent log pressures used to straddle the requested
    // volume outside the EOS tolerance. Verify both component orders.
    for(const std::string mode:{"Noion","Ion"})for(const std::string group:{"MX1=K*K,K*Na","MX2=K*Na,K*K"}) {
        const std::map<std::string,double> pressures={
            {"[K]=1,[Na]=1",577.78591443},{"[K]=1,[Na]=2",421.39403827},{"[K]=2,[Na]=1",733.41737967}};
        for(const auto& [feed,pressure]:pressures) {
            auto job=parse_dos("<"+mode+">V=.001,T=700,"+feed+","+group+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            const auto report=execute_dos(job,{},nasa_species());
            check(report.job.mx_catalog && report.points.size()==1,"MX low pressure catalog");
            const auto& state=direct_state(report.points.front());
            check(state.ionized==job.ionized && state.temperature_K==700 && state.ideal_solution_model &&
                  std::abs(state.pressure_Pa/pressure-1)<1e-8 && state.max_kkt_residual<1e-9,
                  "MX low pressure equilibrium");
            double gas=0,positive=0,negative=0;
            unsigned liquid=0;
            for(const auto& a:state.amounts) {
                if(!a.condensed)gas+=a.moles;
                if(a.charge>0)positive+=a.charge*a.moles;
                if(a.charge<0)negative-=a.charge*a.moles;
                if(a.solution_group==(group[2]=='1'?1:2) && a.moles>0)++liquid;
            }
            check(liquid==2 && std::abs(gas*gas_constant*700/(state.pressure_Pa*.001)-1)<1e-10 &&
                  std::abs(state.properties.ideal_gas_volume_m3/.001-1)<1e-10,"MX low pressure EOS");
            for(double residual:state.element_residuals_mol)
                check(std::abs(residual)<1e-9,"MX low pressure element balance");
            if(job.ionized)check(positive>0 && std::abs(negative/positive-1)<1e-9,"MX low pressure charge");
        }
    }
    // Both alkalis are bound in carbonates apart from vapour traces.
    // Preserve the original group number and order even at zero amount.
    for(const std::string prefix:{"<Noion>P=.1","<Noion>P=1","<Ion>P=.1","<Ion>P=1","<Noion>V=.01"}) {
        auto job=parse_dos(prefix+",T=400,450,500,700,750,[C]=1,[O]=3,[Ar]=1,[K]=1,[Na]=1,MX2=K*Na,K*K;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.mx_catalog && report.points.size()==5,"MX cold carbonate grid lost the catalog or a point");
        for(const auto& point:report.points) {
            const auto& state=direct_state(point);
            check(state.ideal_solution_model && state.max_kkt_residual<=1e-8 && state.pressure_Pa>0,
                  "MX cold carbonate equilibrium");
            if(job.tv)check(std::abs(state.properties.ideal_gas_volume_m3-.01)<1e-11,"MX cold gas volume");
            else check(state.pressure_Pa==(prefix.find("P=1")!=std::string::npos?1e6:1e5),
                       "MX cold gas pressure");
            std::map<std::string,double> n;
            double positive=0,negative=0;
            check(warned(point,"указаны следы")== (state.temperature_K<=500),"MX cold trace warning");
            std::set<std::string> traces;
            for(const auto& a:state.amounts) {
                if(a.trace)traces.insert(a.name);
                n[a.name]=a.moles;
                check(a.solution_group==((a.name=="Na(c)" || a.name=="K(c)")?2:0),"MX cold phase mapping");
                if(a.charge>0)positive+=a.charge*a.moles;
                if(a.charge<0)negative-=a.charge*a.moles;
            }
            std::set<std::string> expected;
            if(state.temperature_K<=500)expected.insert("C5");
            if(state.temperature_K<=450)expected.insert("C4");
            if(job.ionized && state.temperature_K==400)expected.insert("C2+");
            check(traces==expected,"MX changed the identity of a cold gas trace");
            if(job.ionized)check(positive>0 && std::abs(negative/positive-1)<1e-9,"MX cold charge balance");
            check(n.at("Na(c)")==0 && n.at("K(c)")==0 && n.at("Na")>0 && n.at("K")>0 &&
                  std::abs(n.at("K2CO3(c)")-3.08556)<.00002 && std::abs(n.at("Na2CO3(c)")-3.08556)<.00002,
                  "MX cold carbonate or inactive solution amount");
        }
    }
    for(const std::string group:{"MX1=K*C","MX1=K*Zr,K*SiS","MX1=K*K,K*Na"}) {
        const auto run=[&](const std::string& axis) {
            auto job=parse_dos("<Ion>P=.1,"+axis+",[C]=1,[O]=3,[Ar]=1,[K]=1,[Na]=1,"+group+";");
            apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
            DosOptions opts;
            opts.t_min=449.9;
            opts.t_max=450.1;
            opts.temperature_bounds_explicit=true;
            const auto report=execute_dos(job,opts,nasa_species());
            const auto& point=report.points.at(0);
            check(point.error.empty() && warned(point,"C4, C5") && warned(point,"указаны следы"),
                  "MX pure or binary trace diagnostic");
            const auto& state=job.ps ? point.ps_result.value().tp_result : direct_state(point);
            check(state.temperature_K==450 && state.max_kkt_residual<=1e-8,"MX trace state lost");
        };
        run("T=450");
        run("S=2.2212801892711322");
    }
    // At an intermediate pressure the projected carbonate leaves the
    // active set. Both runs must still find the stable phases at V=.01.
    for(bool hot:{false,true}) {
        auto job=parse_dos(hot ?
            "<Noion>V=.01,T=1700,[C]=1,[O]=1,[Ar]=1,[K]=1,[Na]=2,MX1=K*K,K*Na;" :
            "<Noion>V=.01,T=1500,[C]=1,[O]=1,[Ar]=1,[K]=2,[Na]=2,MX1=K*K,K*Na;");
        apply_local_astra_catalog(job,path.parent_path()/"data"/"unused-index-test.txt");
        const auto report=execute_dos(job,{},nasa_species());
        check(report.job.local_astra_catalog_source=="ASTRA.BAS" && report.points.size()==1,
              "MX alkali volume test lost the installed catalog");
        const auto& state=direct_state(report.points.at(0));
        check(state.ideal_solution_model && state.max_kkt_residual<1e-8 &&
              std::abs(state.properties.ideal_gas_volume_m3-.01)<1e-11,
              "MX alkali volume equilibrium");
        std::map<std::string,double> solution;
        double carbonate=0;
        for(const auto& a:state.amounts) {
            if(a.solution_group==1)solution[a.name]=a.moles;
            if(a.name==(hot?"Na2CO3(c)":"K2CO3(c)"))carbonate=a.moles;
        }
        check(carbonate>1 && std::abs(solution.at("K(c)")-(hot?5.45987:6.42557))<.0003 &&
              std::abs(solution.at("Na(c)")-(hot?7.96433:9.79364))<.0003,
              "MX alkali solution or carbonate lost after pressure search");
    }
}

void check_installed(const std::filesystem::path& path) {
    check_installed_catalog(path);
    check_installed_series(path);
    check_installed_mx(path);
    std::cout << "Indexed 2521 BAS species plus the pinned electron\n";
}
} // namespace

int main(int argc,char** argv) try {
    check_atomic_masses();
    const auto bytes = fixture();
    check(!matches_astra_bas_index(bytes), "synthetic catalog passed the installed-file check");
    check_formulas(bytes);
    check_mixed_sources(bytes);
    check_order(bytes);
    check_ions(bytes);
    check_damage(bytes);
    check_pure_condensate_report(bytes);
    check_incomp_tables();
    check_metal_mx_ranges();
    check_compound_mx_ranges();
    check_silicon_mx_ranges();
    if(argc==2)check_installed(std::filesystem::u8path(argv[1]));
    std::cout << "ASTRA binary catalog index checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
