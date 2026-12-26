#include "mx_resolver.hpp"
#include <iostream>
#include <stdexcept>
#include <algorithm>
using namespace ethermo;
namespace {
void check(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
template<class F> void reject(F f,const char* msg){try{f();}catch(const std::runtime_error&){return;}throw std::runtime_error(msg);}
void zirconium_phases(const std::vector<Species>& data) {
 const auto metals=parse_dos("<Noion>P=.1,T=850,[Mg]=1,[Zr]=1,[Ar]=4,MX1=k*Mg,k*Zr;");
 const auto candidates=automatic_candidates(metals.elements,850,850,false,data);
 const auto alpha=resolve_dos_mixtures(metals,850,metals.elements,candidates,data);
 check(alpha.mixtures.size()==1 && alpha.mixtures[0].species==std::vector<std::string>{"Mg(cr)","Zr(a)"},
       "alpha zirconium missing from solid solution");
 check(std::find(alpha.pure_candidates.begin(),alpha.pure_candidates.end(),"Zr(a)")==alpha.pure_candidates.end() &&
       std::find(alpha.pure_candidates.begin(),alpha.pure_candidates.end(),"Ar")!=alpha.pure_candidates.end(),
       "zirconium solution changed pure candidates incorrectly");
 // CaO remains crystalline across both zirconium transitions.
 const auto oxide=parse_dos("<Noion>P=.1,T=1400,[Ca]=1,[O]=1,[Zr]=1,[Ar]=4,MX2=k*Zr,k*CaO;");
 const auto beta=resolve_dos_mixtures(oxide,1400,oxide.elements,{"Zr(b)","CaO(cr)","Ar"},data);
 check(beta.mixtures.size()==1 && beta.mixtures[0].id==2 &&
       beta.mixtures[0].species==std::vector<std::string>{"Zr(b)","CaO(cr)"},"beta zirconium missing from solid solution");
 for(double t:{1135.,2125.}) {
  std::string error;
  try {resolve_dos_mixtures(oxide,t,oxide.elements,{},data);}
  catch(const std::runtime_error& e) {error=e.what();}
  check(error.find("ambiguous phases")!=std::string::npos,"ambiguous zirconium transition not detected");
 }
 for(double t:{1000.,1400.})
  reject([&]{resolve_dos_mixtures(metals,t,metals.elements,{},data);},"solid zirconium mixed with liquid magnesium");
 const auto liquid=resolve_dos_mixtures(metals,2200,metals.elements,{"Mg(L)","Zr(L)","Ar"},data);
 check(liquid.mixtures.size()==1 && liquid.mixtures[0].species==std::vector<std::string>{"Mg(L)","Zr(L)"},
       "liquid zirconium no longer recognized");
 for(const auto* name:{"Mg(a)","Mg(b)"}) {
  std::vector<Species> other{find_species(data,"Mg(cr)"),find_species(data,"Zr(a)")};
  other.front().name=name;
  reject([&]{resolve_dos_mixtures(metals,850,metals.elements,{},other);},"unrelated polymorph accepted as solid");
 }
}
void phase_diagnostics(const std::vector<Species>& data) {
 const auto mixed=parse_dos("<Noion>P=.1,T=2100,[Si]=1,[Ca]=1,[O]=6,[Al]=2,MX1=k*CaO,MX2=k*SiO2,k*Al2O3;");
 std::string error;
 try {resolve_dos_mixtures(mixed,2100,mixed.elements,{},data);}
 catch(const std::runtime_error& e) {error=e.what();}
 check(error.find("MX mixes liquid and solid phases")!=std::string::npos &&
       error.find("MX2")!=std::string::npos && error.find("2100")!=std::string::npos &&
       error.find("k*SiO2 (жидкость)")!=std::string::npos &&
       error.find("k*Al2O3 (твёрдая фаза)")!=std::string::npos &&
       error.find("CaO")==std::string::npos,"wrong group, components or temperature in mixed phase diagnostic");

 auto job=parse_dos("<Noion>P=.1,T=2400,[Fe]=1,[O]=1,[Ar]=1,MX1=K*FeO;");
 auto catalog=std::make_shared<DosMxCatalog>();
 auto oxide=find_species(data,"FeO");
 oxide.name="FeO(c)";
 oxide.condensed=true;
 catalog->species.push_back(oxide);
 job.mx_catalog=catalog;
 const auto gap=mx_catalog_gap(job,{},{{job.elements},{}},nullptr,2400.);
 check(gap.find("K*FeO")!=std::string::npos && gap.find("NASA")!=std::string::npos &&
       gap.find("Fe.947O")!=std::string::npos,"missing FeO phase reference not explained");
 auto base=std::make_shared<DosOverlayFallback>();
 base->rows=catalog->species;
 job.incomp_base=base;
 job.astra_user_species=std::make_shared<const std::vector<Species>>();
 check(missing_mx_overlay_component(job,job.elements,2400,nullptr).find("Fe.947O")!=std::string::npos,
       "Incomp lost the FeO phase diagnostic");
 base->rows.clear();
 job.mx_catalog.reset();
 check(missing_mx_overlay_component(job,job.elements,2400,nullptr).empty(),
       "Fe.947O or gaseous FeO mistaken for an available FeO condensate");
 auto sodium=parse_dos("<Noion>P=.1,T=900,[Na]=1,MX1=K*Na;");
 sodium.mx_catalog=catalog;
 sodium.incomp_base=base;
 sodium.astra_user_species=job.astra_user_species;
 const auto missing=missing_mx_overlay_component(sodium,sodium.elements,900,nullptr);
 check(missing.find("K*Na")!=std::string::npos && missing.find("Fe.947O")==std::string::npos &&
       !mx_catalog_gap(sodium,{},{{sodium.elements},{}},nullptr,900.).empty(),
       "missing BAS component did not request the available NASA condensate");
 // A known component outside its interval is not absent from both catalogs.
 oxide.intervals={oxide.intervals.back()};
 oxide.intervals.front().minimum_K=2500;
 base->rows.push_back(oxide);
 check(!missing_mx_overlay_component(job,job.elements,900,nullptr).empty(),
       "inactive FeO row mistaken for a missing component");
}
void remaining_alkali(const std::vector<Species>& data) {
 auto catalog=std::make_shared<DosMxCatalog>();
 for(const std::string metal:{"K","Na"}) {
  auto row=find_species(data,metal);
  row.name=metal+"(c)";
  row.condensed=true;
  catalog->species.push_back(row);
 }
 const std::string start="<Noion>P=.1,T=2250,[K]=1,[Ar]=1,";
 for(const auto& end:{"MX1=K*K,K*Na;","[Na]=1,MX1=K*Na,K*K,DEL=K*Na;","MX1=K*Ar2,K*K;"}) {
  auto job=parse_dos(start+end);
  job.mx_catalog=catalog;
  check(mx_catalog_gap(job,{},{{job.elements},{}},nullptr,2250.).empty(),"inactive Na blocked a pure K stability check");
  const auto resolved=resolve_dos_mixtures(job,2250,job.elements,{"K(c)"},catalog->species);
  check(resolved.mixtures.size()==1 && resolved.mixtures.front().species==std::vector<std::string>{"K(c)"} &&
        resolved.require_absent==resolved.mixtures.front().species,"K accepted without requiring zero condensate");
 }
 auto mixed=parse_dos(start+"[Na]=1,MX1=K*K,K*Na;");
 mixed.mx_catalog=catalog;
 check(!mx_catalog_gap(mixed,{},{{mixed.elements},{}},nullptr,2250.).empty(),
       "unknown K phase allowed in a two-component solution");
}
void ordered_components() {
 const std::string source="<Noion<Incomp>P=.1,T=900,[C]=1,[S]=2,[Cs]=2,MX1=K*Cs02C01S02";
 const std::string fit=",300,6000,45,5,0,0,0,0,0,0;";
 const auto rows=";Cs"+fit+"K*C1S2Cs2"+fit;
 const std::vector<std::string> candidates{"C1S2Cs2(c)"};
 for(const std::string control:{"",",DEL=K*C1S2Cs2",",FIX=K*C1S2Cs2-.1"}) {
  const auto absent=parse_dos(source+control+rows+"END");
  const auto result=resolve_dos_mixtures(absent,900,absent.elements,candidates,*absent.astra_user_species);
  check(result.mixtures.empty() && result.pure_candidates==candidates &&
        std::any_of(result.warnings.begin(),result.warnings.end(),[](const auto& w){
            return w.find("отсутствует в базе")!=std::string::npos;
        }),"different formula order matched MX, DEL or FIX");
  const auto present=parse_dos(source+control+rows+"K*Cs2C1S2"+fit+"END");
  bool checked=false;
  try {resolve_dos_mixtures(present,900,present.elements,candidates,*present.astra_user_species);}
  catch(const std::runtime_error& e){checked=std::string(e.what()).find("NASA")!=std::string::npos;}
  check(checked,"different formula order bypassed MX phase verification");
 }
 const auto both=parse_dos(source+",K*C1S2Cs2,DEL=K*Cs2C1S2,1*C01S02Cs02"+rows+"K*Cs2C1S2"+fit+"END");
 const auto excluded=resolve_dos_mixtures(both,900,both.elements,candidates,*both.astra_user_species);
 check(excluded.mixtures.empty() && excluded.pure_candidates.empty(),"different MX rows treated as duplicates");
}
void run(){
 ordered_components();
 const auto& data=nasa_species();
 zirconium_phases(data);
 phase_diagnostics(data);
 remaining_alkali(data);
 const auto job=parse_dos("<Noion>P=.1,T=1300,[Na]=1,[K]=1,MX1=k*Na,k*K;");
 const auto r=resolve_dos_mixtures(job,1300,job.elements,{"Na","K","Na(L)","K(L)","KNa"},data);
 check(r.mixtures.size()==1 && r.mixtures[0].species==std::vector<std::string>{"Na(L)","K(L)"},"liquid resolution failed");
 check(r.source_to_catalog.size()==2 && r.source_to_catalog[0]==std::make_pair(std::string("k*Na"),std::string("Na(L)")),"source mapping missing");
 check(r.pure_candidates==std::vector<std::string>{"Na","K","KNa"},"pure phase not replaced");
 check(!r.warnings.empty(),"unverified miscibility warning missing");
 reject([&]{resolve_dos_mixtures(job,371.01,job.elements,{},data);},"ambiguous transition accepted");
 const auto solids=resolve_dos_mixtures(job,300,job.elements,{"Na(cr)","K(cr)"},data);
 check(solids.mixtures[0].species==std::vector<std::string>{"Na(cr)","K(cr)"},"solid solution rejected");
 reject([&]{resolve_dos_mixtures(job,340,job.elements,{},data);},"mixed liquid and solid accepted");
 const auto mixed=parse_dos("<Noion>P=.1,T=2100,[Si]=1,[O]=3,[Al]=2,MX1=k*SiO2,k*Al2O3;");
 reject([&]{resolve_dos_mixtures(mixed,2100,mixed.elements,{},data);},"liquid silica mixed with solid alumina");
 const auto oxides=parse_dos("<Noion>P=.1,T=900,[Zr]=1,[Al]=2,[O]=5,MX1=k*ZrO2,k*Al2O3;");
 const auto zirconia=resolve_dos_mixtures(oxides,900,oxides.elements,{},data);
 check(zirconia.mixtures[0].species==std::vector<std::string>{"ZrO2(III)","Al2O3(a)"},"solid oxide phases");
 const auto salts=parse_dos("<Noion>P=.1,T=490,[K]=2,[Na]=2,[S]=2,[O]=8,MX1=k*K2S1O4,k*Na2S1O4;");
 const auto sulfates=resolve_dos_mixtures(salts,490,salts.elements,{},data);
 check(sulfates.mixtures[0].species==std::vector<std::string>{"K2SO4(II)","Na2SO4(IV)"},"solid sulfate phases");
 const auto absent=parse_dos("<Noion>P=.1,T=1300,[Na]=1,[Fe]=1,[O]=1,MX1=k*Na,k*FeO;");
 const auto missing=resolve_dos_mixtures(absent,1300,absent.elements,{"Na(L)"},data);
 check(missing.mixtures.size()==1 && missing.mixtures[0].species==std::vector<std::string>{"Na(L)"},"missing component changed group");
 check(std::any_of(missing.warnings.begin(),missing.warnings.end(),[](const auto& w){return w.find("k*FeO")!=std::string::npos;}),"missing component not reported");
 const auto duplicate=parse_dos("<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,k*Si1;");
 reject([&]{resolve_dos_mixtures(duplicate,2100,duplicate.elements,{},data);},"normalized duplicate accepted");
 const auto cross=parse_dos("<Noion>P=.1,T=2100,[Si]=1,MX1=k*Si,MX2=k*Si1;");
 reject([&]{resolve_dos_mixtures(cross,2100,cross.elements,{},data);},"cross-group duplicate accepted");
 auto fixed=job;fixed.fixed_species.push_back({"k*Na",job.mixtures[0].components[0].atoms,true,1,0,false});
 reject([&]{resolve_dos_mixtures(fixed,1300,fixed.elements,{},data);},"FIX conflict accepted");
 const std::string prefix="<Noion>P=.1,T=1300,[Na]=1,[K]=1,MX1=k*Na,k*K,";
 const auto pinned=parse_dos(prefix+"FIX=12*Na-.1;");
 reject([&]{resolve_dos_mixtures(pinned,1300,pinned.elements,{},data);},"numeric FIX conflict accepted");
 for(const std::string del:{"K*Na","12*Na","k*Na1"}) {
  const auto excluded=parse_dos(prefix+"DEL="+del+";");
  // The omitted sodium phase need not be identified even at a melting point.
  const auto partial=resolve_dos_mixtures(excluded,371.01,job.elements,{"Na","K","Na(cr)","Na(L)","K(L)"},data);
  check(partial.mixtures.size()==1 && partial.mixtures[0].species==std::vector<std::string>{"K(L)"} &&
        partial.source_to_catalog.size()==1 && partial.source_to_catalog.front().second=="K(L)" &&
        partial.pure_candidates==std::vector<std::string>{"Na","K"},"DEL retained a sodium phase or lost a gas");
  check(std::any_of(partial.warnings.begin(),partial.warnings.end(),[&](const auto& w){
   return w.find("DEL="+del)!=std::string::npos && w.find("MX1")!=std::string::npos;
  }),"missing DEL warning for the solution component");
 }
 const auto gas_del=parse_dos(prefix+"DEL=Na;");
 check(resolve_dos_mixtures(gas_del,1300,job.elements,{},data).mixtures.at(0).species==r.mixtures[0].species,
       "excluding a gas changed its condensate");
 const auto repeated=parse_dos(prefix+"MX2=k*Na1,DEL=k*Na;");
 reject([&]{resolve_dos_mixtures(repeated,1300,repeated.elements,{},data);},"DEL hid a repeated MX component");
 auto zero_coefficients=job;zero_coefficients.mixtures[0].components[0].coefficients=std::array<double,4>{0,0,0,0};
 check(resolve_dos_mixtures(zero_coefficients,1300,zero_coefficients.elements,{},data).mixtures[0].species==r.mixtures[0].species,"zero ideal coefficients rejected");
 auto nonideal=job;nonideal.mixtures[0].components[0].coefficients=std::array<double,4>{0,0,.001,0};
 reject([&]{resolve_dos_mixtures(nonideal,1300,nonideal.elements,{},data);},"nonideal coefficients ignored");
 nonideal.exclusions=parse_dos(prefix+"DEL=k*K;").exclusions;
 reject([&]{resolve_dos_mixtures(nonideal,1300,nonideal.elements,{},data,nullptr,true);},"DEL changed an empirical MX group");
 auto no_k=job.elements;no_k[*element_index("K")]=0;
 const auto filtered=resolve_dos_mixtures(job,1300,no_k,{"Na(L)","K(L)"},data);
 check(filtered.mixtures[0].species==std::vector<std::string>{"Na(L)"},"incompatible element not filtered");
 ElementVector empty{};
 const auto no_components=resolve_dos_mixtures(job,1300,empty,{},data);
 check(no_components.mixtures.empty() && std::any_of(no_components.warnings.begin(),no_components.warnings.end(),[](const auto& w){return w.find("не осталось доступных компонентов")!=std::string::npos;}),"empty group warning misrepresents exclusion");
 const auto start=CalculationBudget::Clock::now(), deadline=start+std::chrono::seconds(1);
 unsigned checks=0;
 CalculationBudget budget(deadline,[&](){return ++checks>=20 ? deadline : start;});
 bool interrupted=false;
 try {(void)resolve_dos_mixtures(job,1300,job.elements,{"Na","K","Na(L)","K(L)"},data,&budget);}
 catch(const CalculationCancelled& e){interrupted=e.reason()==CalculationCancelled::Reason::deadline;}
 check(interrupted && checks==20,"MX resolution ignored deadline inside catalog scan");
 checks=0;
 CalculationBudget selection_budget(deadline,[&](){return ++checks>=20 ? deadline : start;});
 interrupted=false;
 try {(void)automatic_candidates(job.elements,1200,1400,false,data,&selection_budget);}
 catch(const CalculationCancelled& e){interrupted=e.reason()==CalculationCancelled::Reason::deadline;}
 check(interrupted && checks==20,"MX candidate selection ignored deadline inside catalog scan");
 checks=0;
 CalculationBudget ion_selection_budget(deadline,[&](){return ++checks>=20 ? deadline : start;});
 interrupted=false;
 try {(void)automatic_ion_candidates(job.elements,1200,1400,data,{},&ion_selection_budget);}
 catch(const CalculationCancelled& e){interrupted=e.reason()==CalculationCancelled::Reason::deadline;}
 check(interrupted && checks==20,"ion MX candidate selection ignored deadline inside catalog scan");
}
}
int main(){try{run();std::cout<<"MX resolver tests: PASS\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
