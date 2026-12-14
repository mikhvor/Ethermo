#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include "dos_parser.hpp"
#include "dos_report.hpp"
#include "local_astra_catalog.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <initializer_list>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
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

void check_formulas(const std::string& bytes) {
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
    word(bad, 62, 19, 1000000);
    rejects(bad, inputs({"Ag", "Ar"}), "zero charge on indexed cation accepted", true);
}
// Optional audit of a user-supplied catalog. Neither the file nor its
// thermodynamic coefficients are necessary for the regular CTest suite.
void check_installed(const std::filesystem::path& path) {
    std::ifstream input(path,std::ios::binary);
    check(input.good(),"could not open ASTRA.BAS");
    const std::string bytes{std::istreambuf_iterator<char>(input),{}};
    check(matches_astra_bas_index(bytes),"unexpected ASTRA.BAS directory");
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
    check(raw.species.size()==3327 && groups.size()==2058,"incorrect full neutral inventory");
    const auto all=decode_astra_bas_index(bytes,{feed},true,true);
    check(all.species.size()==2201 && all.index.intervals.size()==2201,"incorrect full ion inventory");
    std::size_t positive=0,negative=0,solids=0;
    for(const auto& row:all.species) {
        check(all.index.intervals.at(row.name)==row.intervals.size(),"wrong indexed interval count");
        positive+=row.charge>0;
        negative+=row.charge<0 && row.name!="e-";
        solids+=row.condensed;
        for(const auto& part:row.intervals)validate_astra_properties(row,(part.minimum_K+part.maximum_K)/2);
    }
    check(positive==92 && negative==50 && solids==589,"incorrect phase or charge counts");
    // Adding an independent metal mixture must not change the validated
    // phase set of the H/N/O point in the same job.
    if(path.filename()=="ASTRA.BAS") {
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
            check(names.count("Cu") && names.count("H2O2") && !names.count("H2O2(c)") && !names.count("N2H4O3(c)"),
                  "mixed series changed H/N/O phase selection");
        }
    }
    std::cout << "Indexed 2200 BAS species plus the pinned electron\n";
}
} // namespace

int main(int argc,char** argv) try {
    const auto bytes = fixture();
    check(!matches_astra_bas_index(bytes), "synthetic catalog passed the installed-file check");
    check_formulas(bytes);
    check_order(bytes);
    check_ions(bytes);
    check_damage(bytes);
    if(argc==2)check_installed(std::filesystem::u8path(argv[1]));
    std::cout << "ASTRA binary catalog index checks passed\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
