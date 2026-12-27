#include "command.hpp"
#include "dos_parser.hpp"
#include "dos_report.hpp"
#include "json_test.hpp"
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
using namespace ethermo;
static void check(bool ok, const char* message) { if(!ok) throw std::runtime_error(message); }
static const Json& find_amount(const Json& root, const std::string& name) {
    for(const auto& item:root.object.at("species").array) if(item.object.at("name").text==name) return item;
    throw std::runtime_error("species missing: "+name);
}
static double amount(const Json& root,const std::string& name) {return find_amount(root,name).object.at("amount_mol").number;}
static double total(const Json& root) { double n=0; for(const auto& item:root.object.at("species").array) n+=item.object.at("amount_mol").number; return n; }
static double gas_fraction(const Result& result,const std::string& name) {
    double sum=0,n=-1;for(const auto& a:result.amounts) {if(!a.condensed)sum+=a.moles;if(a.name==name)n=a.moles;}
    if(n<=0 || sum<=0)throw std::runtime_error("missing positive gas: "+name);return n/sum;
}
static void relative(double value,double expected,double tolerance,const char* label) {
    if(!(value>0) || std::abs(value/expected-1)>tolerance)throw std::runtime_error(label);
}
int main() { try {
    const auto& data=nasa_species();
    check(data.size()==449,"unexpected pinned NASA catalog size");
    const auto& extended=nasa_species_with_del_n2();
    check(extended.size()==451 && is_nasa_catalog(data) && is_nasa_catalog(extended),
          "unexpected DEL=N2 catalog");
    for(const auto* name:{"N3","HN3"}) {
        const auto& gas=find_species(extended,name);
        check(!gas.condensed && gas.charge==0 && gas.intervals.front().minimum_K==300 &&
              gas.intervals.back().maximum_K==6000,"DEL=N2 gas outside verified intervals");
        for(const auto& row:data)check(row.name!=name,"DEL=N2 gas in default catalog");
    }
    const auto mass=[](const char* symbol) { const auto index=element_index(symbol); if(!index) throw std::runtime_error("unknown element"); const auto value=atomic_mass_g_mol(*index); if(!value) throw std::runtime_error("missing atomic mass"); return *value; };
    check(mass("C")==12.0107 && mass("H")==1.00794 && mass("O")==15.9994 && mass("N")==14.0067,"legacy CHON masses changed");
    check(mass("Fe")==55.845 && mass("Si")==28.0855 && mass("Cl")==35.453 && mass("Co")==58.9332,"NASA atomic mass mismatch");
    check(mass("Rn")==222.0176 && mass("U")==238.02891,"source radioactive atomic masses");
    check(!atomic_mass_g_mol(*element_index("Og")) && !atomic_mass_g_mol(element_count),"unavailable mass must remain unavailable");
    {
        check(mass("Kr")==83.8 && mass("Xe")==131.293,"source atomic masses of Kr and Xe");
        for(const auto& item:std::vector<std::pair<std::string,std::string>>{{"He","He+"},{"Ne","Ne+"},{"Kr","Kr+"},{"Xe","Xe+"}}) {
            const auto idx=*element_index(item.first);
            for(const auto& name:{item.first,item.second}) {
                const auto& species=find_species(data,name);
                check(!species.condensed && species.atoms[idx]==1 && species.charge==(name==item.first?0:1),"noble gas identity");
                const double low=name==item.first?300.:298.15;
                check(species.intervals.front().minimum_K==low && species.intervals.back().maximum_K==20000.,"noble gas range");
                (void)nasa_properties(species,low);(void)nasa_properties(species,20000.);
                bool rejected=false;try{(void)nasa_properties(species,std::nextafter(low,0.));}catch(const std::runtime_error&){rejected=true;}
                check(rejected,"noble gas below range accepted");
                rejected=false;try{(void)nasa_properties(species,std::nextafter(20000.,INFINITY));}catch(const std::runtime_error&){rejected=true;}
                check(rejected,"noble gas above range accepted");
            }
        }
        ElementVector atoms{};atoms[*element_index("He")]=1;atoms[*element_index("Ne")]=2;
        const auto neutral=automatic_candidates(atoms,12000,12000,false,data);
        check(std::set<std::string>(neutral.begin(),neutral.end())==std::set<std::string>{"He","Ne"},"noble neutral candidates");
        const auto ions=automatic_ion_candidates(atoms,12000,12000,data);
        check(std::set<std::string>(ions.begin(),ions.end())==std::set<std::string>{"He","Ne","He+","Ne+","e-"},"noble ion candidates");
        validate_ion_candidates(atoms,12000,ions,data);
        Request req{12000,100000,atoms,ions,true};
        const auto out=solve(req,data);double gas=0,charge=0;
        for(const auto& a:out.amounts){gas+=a.moles;charge+=a.moles*a.charge;}
        check(std::abs(charge)<1e-8 && out.max_kkt_residual<1e-8,"noble gas charge/KKT");
        for(const char* element:{"He","Ne"})check(std::abs(out.element_residuals_mol[*element_index(element)])<1e-9,"noble gas atom balance");
        check(std::abs(gas*gas_constant*12000/(100000*out.properties.ideal_gas_volume_m3)-1)<1e-9,"noble gas EOS");
        for(const char* element:{"He","Ne","Kr","Xe"}) {
            ElementVector one{};one[*element_index(element)]=1;
            for(double t:{298.15,299.,std::nextafter(300.,0.)}) {
                bool rejected=false;try{(void)automatic_ion_candidates(one,t,t,data);}catch(const std::runtime_error&){rejected=true;}
                check(rejected,"ionized auto accepted missing noble neutral");
            }
            const auto covered=automatic_ion_candidates(one,300,300,data);
            check(std::find(covered.begin(),covered.end(),element)!=covered.end(),"ionized auto missing covered neutral");
            const auto excluded=automatic_ion_candidates(one,299,299,data,{element});
            check(std::find(excluded.begin(),excluded.end(),std::string(element)+"+")!=excluded.end(),"explicit DEL neutral rejected");
            validate_ion_candidates(one,299,{std::string(element)+"+","e-"},data,false);
            auto filtered=data;filtered.erase(std::remove_if(filtered.begin(),filtered.end(),[&](const Species& s){return s.name==element;}),filtered.end());
            const auto intentional=automatic_ion_candidates(one,299,299,filtered,{element},nullptr,&data);
            check(std::find(intentional.begin(),intentional.end(),std::string(element)+"+")!=intentional.end(),"filtered DEL must use complete catalog");
        }
        for(const char* element:{"C","Cl","Al","Zr","Na","K"}) {
            ElementVector one{};one[*element_index(element)]=1;
            bool rejected=false;try{(void)automatic_ion_candidates(one,299,299,data);}catch(const std::runtime_error&){rejected=true;}
            check(rejected,"ionized auto accepted element without covered neutral carrier");
            (void)automatic_ion_candidates(one,300,300,data);
        }
        ElementVector hc{};hc[*element_index("H")]=1;hc[*element_index("Cl")]=1;
        bool incomplete=false;try{(void)automatic_ion_candidates(hc,299,299,data,{"Cl"});}catch(const std::runtime_error&){incomplete=true;}
        check(incomplete,"DEL atomic Cl must not hide uncovered compatible HCl");
        auto no_atomic_cl=data;no_atomic_cl.erase(std::remove_if(no_atomic_cl.begin(),no_atomic_cl.end(),[](const Species& s){return s.name=="Cl";}),no_atomic_cl.end());
        const auto molecular=automatic_ion_candidates(hc,1000,1000,no_atomic_cl);
        check(std::find(molecular.begin(),molecular.end(),"HCl")!=molecular.end(),"covered HCl should carry chlorine");
        const auto fixed_job=parse_dos("<Ion>P=.1,T=12000,(100%He),FIX=He-1;");
        const auto fixed_result=execute_dos(fixed_job,{},data);
        check(fixed_result.status=="complete" && fixed_result.points.size()==1 && fixed_result.points[0].error.empty(),"partial neutral He FIX rejected");
        auto extended=data;auto he2=find_species(data,"He");he2.name="He2";he2.atoms[*element_index("He")]=2;extended.push_back(he2);
        ElementVector helium{};helium[*element_index("He")]=1;
        auto filtered=extended;filtered.erase(std::remove_if(filtered.begin(),filtered.end(),[](const Species& s){return s.name=="He";}),filtered.end());
        bool missing_other=false;try{(void)automatic_ion_candidates(helium,299,299,filtered,{},nullptr,&extended,{{"He",.1}});}catch(const std::runtime_error&){missing_other=true;}
        check(missing_other,"partial FIX must not hide another uncovered neutral carrier");
        ElementVector mixed=atoms;mixed[*element_index("H")]=2;mixed[*element_index("O")]=1;
        const auto mixed_names=automatic_candidates(mixed,3000,3000,false,data);
        for(const char* name:{"He","Ne","H2O","H","O"})
            check(std::find(mixed_names.begin(),mixed_names.end(),name)!=mixed_names.end(),"noble H/O mixture candidate missing");
        Request mixed_req{3000,100000,mixed,mixed_names,false};
        const auto mixed_result=solve(mixed_req,data);
        check(mixed_result.max_kkt_residual<1e-8,"noble H/O mixture KKT");
        for(const char* name:{"He","Ne","H","O"})check(std::abs(mixed_result.element_residuals_mol[*element_index(name)])<1e-8,"noble H/O balance");
        HPRequest hp{100000,out.properties.enthalpy_J,10000,16000,atoms,ions};hp.ionized=true;
        const auto recovered_hp=solve_hp(hp,data);
        check(std::abs(recovered_hp.tp_result.temperature_K-12000)<.1,"noble ion HP inverse");
        UVRequest uv{out.properties.ideal_gas_volume_m3,out.properties.enthalpy_J-100000*out.properties.ideal_gas_volume_m3,10000,16000,atoms,ions,true};
        const auto recovered_uv=solve_uv(uv,data);
        check(std::abs(recovered_uv.tv_result.temperature_K-12000)<.1,"noble ion UV inverse");
    }
    {
        check(mass("K")==39.0983 && mass("Na")==22.98977,"alkali atomic masses");
        struct Alkali {const char* name;const char* element;double low,high,atoms;bool condensed;int charge;};
        const Alkali entries[]={{"K","K",300,20000,1,false,0},{"K2","K",300,6000,2,false,0},
            {"Na","Na",300,20000,1,false,0},{"Na2","Na",300,6000,2,false,0},
            {"K(cr)","K",300,336.86,1,true,0},{"K(L)","K",336.86,2200,1,true,0},
            {"Na(cr)","Na",300,371.01,1,true,0},{"Na(L)","Na",371.01,2300,1,true,0},
            {"K+","K",298.15,20000,1,false,1},{"Na+","Na",298.15,20000,1,false,1},
            {"K-","K",298.15,20000,1,false,-1},{"K2+","K",298.15,3000,2,false,1},
            {"Na-","Na",298.15,20000,1,false,-1}};
        for(const auto& entry:entries){
            const auto& sp=find_species(data,entry.name);
            check(sp.atoms[*element_index(entry.element)]==entry.atoms && sp.condensed==entry.condensed && sp.charge==entry.charge,"alkali identity");
            check(sp.intervals.front().minimum_K==entry.low && sp.intervals.back().maximum_K==entry.high,"alkali interval");
            (void)nasa_properties(sp,entry.low);(void)nasa_properties(sp,entry.high);
            bool rejected=false;try{(void)nasa_properties(sp,std::nextafter(entry.low,0.));}catch(const std::runtime_error&){rejected=true;}
            check(rejected,"alkali below range accepted");
            rejected=false;try{(void)nasa_properties(sp,std::nextafter(entry.high,INFINITY));}catch(const std::runtime_error&){rejected=true;}
            check(rejected,"alkali above range accepted");
        }
        ElementVector elements{};elements[*element_index("Na")]=1;elements[*element_index("K")]=1;
        const auto& mixed=find_species(data,"KNa");
        check(mixed.atoms[*element_index("K")]==1 && mixed.atoms[*element_index("Na")]==1 && !mixed.condensed && mixed.charge==0 && mixed.intervals.front().minimum_K==300 && mixed.intervals.back().maximum_K==6000,"KNa identity and interval");
        const auto candidates=automatic_candidates(elements,1300,1300,false,data);
        for(const auto* name:{"K","K2","Na","Na2","KNa","K(L)","Na(L)"})
            check(std::find(candidates.begin(),candidates.end(),name)!=candidates.end(),"alkali auto candidate missing");
        const auto ionic=automatic_ion_candidates(elements,1300,1300,data);
        for(const auto* name:{"K+","Na+","K-","K2+","Na-","e-"})
            check(std::find(ionic.begin(),ionic.end(),name)!=ionic.end(),"alkali ion auto candidate missing");
    }
    {
        // Check the formulas independently of the extractor's NASA spelling.
        struct Record {const char* name; double low,high; int charge=0;};
        const auto verify=[&](std::initializer_list<std::pair<const char*,int>> formula,
                              std::initializer_list<Record> records) {
            ElementVector atoms{};
            for(const auto& [symbol,count]:formula)atoms[*element_index(symbol)]=count;
            for(const auto& row:records) {
                const auto& sp=find_species(data,row.name);
                check(sp.atoms==atoms && sp.charge==row.charge &&
                      sp.condensed==(sp.name.find('(')!=std::string::npos),"Ca/Ti/Co NASA identity");
                double previous=row.low;
                for(const auto& fit:sp.intervals) {
                    check(fit.minimum_K==previous && fit.maximum_K>previous,"Ca/Ti/Co NASA interval");
                    (void)nasa_properties(sp,previous);
                    previous=fit.maximum_K;
                }
                check(previous==row.high,"Ca/Ti/Co NASA range");
                (void)nasa_properties(sp,row.high);
            }
        };
        verify({{"Ca",1}},{{"Ca+",298.15,20000,1},{"Ca(a)",298.15,716},{"Ca(b)",716,1115}});
        verify({{"Ca",1},{"O",1}},{{"CaO+",298.15,20000,1},{"CaO(L)",3172,6000}});
        verify({{"Ca",1},{"Cl",1}},{{"CaCl",300,6000},{"CaCl+",298.15,6000,1}});
        verify({{"Ca",1},{"Cl",2}},{{"CaCl2",300,6000},{"CaCl2(cr)",100,1048},{"CaCl2(L)",1048,6000}});
        verify({{"Ti",1}},{{"Ti",300,20000},{"Ti+",298.15,20000,1},{"Ti-",298.15,20000,-1},
                           {"Ti(a)",300,1156},{"Ti(b)",1156,1944},{"Ti(L)",1944,6000}});
        verify({{"Ti",1},{"O",1}},{{"TiO",300,20000},{"TiO+",298.15,20000,1},{"TiO(a)",300,1265},
                                   {"TiO(b)",1265,1810},{"TiO(c)",1810,2030},{"TiO(L)",2030,6000}});
        verify({{"Ti",1},{"O",2}},{{"TiO2",300,6000},{"TiO2(cr)",300,2185},{"TiO2(L)",2185,6000}});
        verify({{"Ti",2},{"O",3}},{{"Ti2O3(I)",300,464},{"Ti2O3(I')",464,2110},{"Ti2O3(L)",2110,6000}});
        verify({{"Ti",3},{"O",5}},{{"Ti3O5(a)",298.15,448},{"Ti3O5(b)",448,2050},{"Ti3O5(L)",2050,6000}});
        verify({{"Ti",4},{"O",7}},{{"Ti4O7(cr)",300,1960},{"Ti4O7(L)",1960,6000}});
        verify({{"Co",1}},{{"Co",300,20000},{"Co+",298.15,20000,1},{"Co-",298.15,20000,-1},
                           {"Co(a)",300,700.1},{"Co(b)",700.1,1768},{"Co(L)",1768,6000}});
        const auto& beta=find_species(data,"Co(b)").intervals;
        check(beta.size()==4 && beta[0].maximum_K==800 && beta[1].maximum_K==1394 &&
              beta[2].maximum_K==1400,"Co(b) must retain both fits on each side of the lambda transition");
        check(find_species(data,"CO").atoms[*element_index("Co")]==0,"carbon monoxide interpreted as cobalt");
        // Cantera 3.2 NASA9 evaluations using the original pinned input.
        struct Sample {const char* name; double t,cp,h;};
        const Sample samples[]={
            {"Ca(a)",300,25.770403092105,47.656188910830},
            {"CaCl+",1500,37.884104493722,511825.461120019},
            {"CaCl2(cr)",800,81.659547140933,-756746.997055119},
            {"CaCl2(L)",1500,99.494544115442,-661142.596515650},
            {"Ti3O5(a)",300,154.390734088138,-2456703.629514044},
            {"TiO+",2500,38.941586991151,765698.132789887},
            {"TiO(L)",2500,69.999601088789,-350051.315595705},
            {"Co(b)",750,31.503252689731,13286.599916247},
            {"Co(b)",1250,45.632964550486,32008.795404532},
            {"Co(b)",1397,49.601171910043,39394.989549170},
            {"Co(b)",1500,39.732830503940,43690.834513163}};
        for(const auto& row:samples) {
            const auto p=nasa_properties(find_species(data,row.name),row.t);
            check(std::abs(p.cp_J_mol_K-row.cp)<1e-8 && std::abs(p.h_J_mol-row.h)<1e-5,
                  "Ca/Ti/Co NASA9 properties versus Cantera");
        }
    }
    {
        // Cantera NASA9 values from the pinned source, at 800 K for crystals
        // and 1500 K for gases and liquids. Units are J/(mol K) and J/mol.
        struct Chloride {const char* name;const char* metal;int count;bool condensed;double low,high,cp,h;};
        const Chloride salts[]={
            {"KCl","K",1,false,300,6000,38.7650411408,-168960.514569},
            {"K2Cl2","K",2,false,300,6000,83.0443247669,-516060.547697},
            {"NaCl","Na",1,false,300,6000,38.5891112012,-136209.756063},
            {"Na2Cl2","Na",2,false,300,6000,82.9719639235,-465490.447624},
            {"KCl(cr)","K",1,true,300,1044,59.2042756784,-408793.798363},
            {"KCl(L)","K",1,true,1044,6000,71.9995896973,-334505.730458},
            {"NaCl(cr)","Na",1,true,300,1074,60.0681850879,-383771.655227},
            {"NaCl(L)","Na",1,true,1074,6000,67.8996130582,-309172.631843}};
        for(const auto& row:salts) {
            const auto& sp=find_species(data,row.name);
            ElementVector atoms{};
            atoms[*element_index(row.metal)]=atoms[*element_index("Cl")]=row.count;
            check(sp.atoms==atoms && sp.condensed==row.condensed && sp.charge==0,"alkali chloride identity");
            check(!sp.intervals.empty() && sp.intervals.front().minimum_K==row.low &&
                  sp.intervals.back().maximum_K==row.high,"alkali chloride range");
            const auto props=nasa_properties(sp,row.high<1500?800:1500);
            check(std::abs(props.cp_J_mol_K-row.cp)<1e-8 && std::abs(props.h_J_mol-row.h)<1e-5,
                  "alkali chloride NASA9 properties");
        }
    }
    {
        ElementVector atoms{}; atoms[*element_index("Na")]=1; atoms[*element_index("O")]=1; atoms[*element_index("H")]=1;
        const auto candidates=automatic_candidates(atoms,2000,2000,false,data);
        for(const auto* name:{"NaH","NaO","NaOH","Na2O","Na2O2","Na2O2H2","NaOH(L)","Na2O(L)"})
            check(std::find(candidates.begin(),candidates.end(),name)!=candidates.end(),"alkali hydroxide candidate missing");
        for(const auto* name:{"NaOH(c)","NaOH(L)"}) {
            const auto& s=find_species(data,name);
            check(s.condensed && s.charge==0 && s.atoms[*element_index("Na")]==1 && s.atoms[*element_index("O")]==1 && s.atoms[*element_index("H")]==1,"NaOH phase identity");
            (void)nasa_properties(s,594);
        }
        const auto boundary=automatic_candidates(atoms,594,594,false,data);
        for(const auto* name:{"NaOH(c)","NaOH(L)"})
            check(std::find(boundary.begin(),boundary.end(),name)!=boundary.end(),"phase transition candidate omitted");
        bool rejected=false;try{(void)nasa_properties(find_species(data,"NaOH(c)"),std::nextafter(594.,INFINITY));}catch(const std::runtime_error&){rejected=true;}
        check(rejected,"NaOH phase extrapolated beyond transition");
        std::string partial;try{(void)automatic_candidates(atoms,580,610,false,data);}catch(const std::runtime_error& e){partial=e.what();}
        check(partial.find("NaOH")!=std::string::npos,"phase transition omitted from range diagnostic");
    }
    {
        ElementVector zirconium{};zirconium[*element_index("Zr")]=1;zirconium[*element_index("O")]=2;
        std::string message;try{(void)automatic_candidates(zirconium,1000,4000,false,data);}catch(const std::runtime_error& e){message=e.what();}
        check(message.find("Automatic HP/UV")!=std::string::npos && message.find("[1000, 4000]")!=std::string::npos,"partial-data diagnostic missing bracket");
        for(const auto* phase:{"Zr(a)","Zr(b)","Zr(L)","ZrO2(III)","ZrO2(II)","ZrO2(I)","ZrO2(L)"})
            check(message.find(phase)!=std::string::npos,"partial-data diagnostic omitted Zr phase");
        for(const auto* value:{"1135","1445","2125","2620","2983"})check(message.find(value)!=std::string::npos,"partial-data diagnostic omitted boundary");
        check(message.find("[condensed, charge 0]")!=std::string::npos && message.find("does not guarantee convergence")!=std::string::npos,"partial-data diagnostic omitted phase or limitation");
        const auto covered=automatic_candidates(zirconium,1500,2000,false,data);
        check(std::find(covered.begin(),covered.end(),"ZrO2(II)")!=covered.end(),"narrow Zr range coverage rejected");
        bool boundary_rejected=false;try{(void)automatic_candidates(zirconium,1500,2125,false,data);}catch(const std::runtime_error&){boundary_rejected=true;}
        check(boundary_rejected,"inclusive phase boundary silently omitted");
        auto modified=data;for(auto& species:modified)if(species.name=="O+")species.intervals={Interval{2200,2800,species.intervals[1].coefficients}};
        std::string ion_error;try{(void)automatic_ion_candidates(zirconium,2100,2900,modified);}catch(const std::runtime_error& e){ion_error=e.what();}
        check(ion_error.find("O+ [gas, charge 1]")!=std::string::npos,"partial ion missing from ionized diagnostic");
        std::string neutral_error;try{(void)automatic_candidates(zirconium,2100,2900,false,modified);}catch(const std::runtime_error& e){neutral_error=e.what();}
        check(neutral_error.find("O+ [gas, charge 1]")==std::string::npos,"neutral diagnostic included ion");
        auto local=std::vector<Species>{find_species(data,"H2")};auto partial=local[0];partial.name="H999";partial.atoms={0,999,0,0};
        partial.intervals={Interval{2200,2400,partial.intervals[1].coefficients},Interval{2500,2800,partial.intervals[1].coefficients}};local.push_back(partial);
        std::string gap_error;try{(void)automatic_candidates({0,2,0,0},2100,2900,false,local);}catch(const std::runtime_error& e){gap_error=e.what();}
        check(gap_error.find("[2200, 2400], [2500, 2800]")!=std::string::npos && gap_error.find("2400, 2500")!=std::string::npos,"partial-data diagnostic hid an internal gap");
        auto job=parse_dos("<Noion>P=.1,I=0,[H]=2,DEL=H999;");DosOptions options;options.t_min=2100;options.t_max=2900;
        job.enthalpy_kJ_kg=solve(Request{2500,100000,job.elements,{"H2"}},local).properties.enthalpy_J/1000;
        const auto allowed=execute_dos(job,options,local);
        check(allowed.status=="complete" && allowed.excluded_species==std::vector<std::string>{"H999"},"DEL species incorrectly blocked auto coverage");
        const auto fixed=execute_dos(parse_dos("<Noion>P=.1,I=0,[H]=2,FIX=H999-.001;"),options,local);
        check(fixed.status=="failed" && fixed.points.size()==1 && fixed.points[0].error.find("H999")!=std::string::npos &&
              fixed.points[0].error.find("Automatic HP/UV")==std::string::npos,"fixed data range was not checked separately");
        auto enormous=local;enormous[1].name=std::string(20000,'X');std::string bounded;
        try{(void)automatic_candidates({0,2,0,0},2100,2900,false,enormous);}catch(const std::runtime_error& e){bounded=e.what();}
        check(bounded.size()<1000 && bounded.find("diagnostic exceeds 16384 bytes")!=std::string::npos && bounded.find("no equilibrium was calculated")!=std::string::npos,"partial-data diagnostic was not bounded explicitly");
    }
    {
        // Independent Cantera NASA9 property evaluations at 2000 K.
        struct Record {const char* name;double c,h,n,o,cp,enthalpy,entropy;};
        const Record records[]={
            {"C2H",2,1,0,0,62.36044734239703,658620.5588554922,310.2761019977574},
            {"CH3O",1,3,0,1,99.18407366387945,154376.4326899907,378.85997916345434},
            {"HCCO",2,1,0,1,79.6745885499608,296824.2193578253,372.38944955200634},
            {"HNCO",1,1,1,1,77.09296843922382,-3532.355982993917,357.1114967550217},
            {"HNC",1,1,1,0,57.38209472238147,281355.72854843835,297.74054431267746},
            {"NCO",1,0,1,1,60.32658933720458,225227.9330234812,330.6872528714023},
            {"CH3CN",2,3,1,0,120.43725329379468,233361.40502021214,409.4275842164778}
        };
        for(const auto& item:records) {
            const auto& s=find_species(data,item.name);
            check(!s.condensed && s.charge==0 && s.atoms[*element_index("C")]==item.c && s.atoms[*element_index("H")]==item.h &&
                  s.atoms[*element_index("N")]==item.n && s.atoms[*element_index("O")]==item.o,"expanded CHON composition");
            check(s.intervals.size()==2 && s.intervals[0].minimum_K==300 && s.intervals[0].maximum_K==1000 &&
                  s.intervals[1].minimum_K==1000 && s.intervals[1].maximum_K==6000,"expanded CHON ranges");
            const auto p=nasa_properties(s,2000);
            check(std::abs(p.cp_J_mol_K-item.cp)<1e-8 && std::abs(p.h_J_mol-item.enthalpy)<1e-6 &&
                  std::abs(p.s_J_mol_K-item.entropy)<1e-8,"expanded CHON properties versus Cantera");
            ElementVector atoms{};atoms[*element_index("C")]=item.c;atoms[*element_index("H")]=item.h;atoms[*element_index("N")]=item.n;atoms[*element_index("O")]=item.o;
            const auto below=automatic_candidates(atoms,299,299,true,data),at=automatic_candidates(atoms,300,300,true,data);
            check(std::find(below.begin(),below.end(),item.name)==below.end() && std::find(at.begin(),at.end(),item.name)!=at.end(),"expanded CHON automatic temperature selection");
            const auto reference=solve(Request{1050,100000,atoms,{item.name}},data);
            HPRequest hp{100000,reference.properties.enthalpy_J,900,1100,atoms,{item.name}};
            check(std::abs(solve_hp(hp,data).tp_result.temperature_K-1050)<.001,"expanded CHON HP continuity");
            UVRequest uv{reference.properties.ideal_gas_volume_m3,reference.properties.enthalpy_J-reference.pressure_Pa*reference.properties.ideal_gas_volume_m3,900,1100,atoms,{item.name},false};
            check(std::abs(solve_uv(uv,data).tv_result.temperature_K-1050)<.001,"expanded CHON UV continuity");
            hp.minimum_K=299;hp.maximum_K=301;bool rejected=false;try{(void)solve_hp(hp,data);}catch(const std::runtime_error&){rejected=true;}check(rejected,"expanded CHON HP range accepted");
            uv.minimum_K=299;uv.maximum_K=301;rejected=false;try{(void)solve_uv(uv,data);}catch(const std::runtime_error&){rejected=true;}check(rejected,"expanded CHON UV range accepted");
        }
        DosOptions opts;opts.candidates={"H2","N2","C","HCN","HNC"};
        for(const auto& pair:std::vector<std::pair<std::string,std::string>>{{"H1C1N","HCN"},{"H1N1C","HNC"}}) {
            const auto job=parse_dos("<Noion>P=.1,T=2500,[H]=2,[C]=2,[N]=2,DEL="+pair.first+";");
            const auto result=execute_dos(job,opts,data);
            check(result.excluded_species==std::vector<std::string>{pair.second},"HCN/HNC DOS spelling distinction");
            const auto fixed=execute_dos(parse_dos("<Noion>P=.1,T=2500,[H]=2,[C]=2,[N]=2,FIX="+pair.first+"-.1;"),opts,data);
            check(fixed.fixed_species.size()==1 && fixed.fixed_species[0].first==pair.second && fixed.fixed_species[0].second==.1,"HCN/HNC DOS fixed spelling distinction");
        }
    }
    {
        // Pinned NASA9 records; independent Cantera 3.2 at 2000 K.
        struct Hydrocarbon {const char* name;double c,h,cp,enthalpy,entropy;};
        for(const auto& item:std::vector<Hydrocarbon>{{"C2H5",2,5,136.6524294559409,302014.2359081294,425.9355245101321}}) {
            const auto& s=find_species(data,item.name);
            check(!s.condensed && s.charge==0 && s.atoms[*element_index("C")]==item.c && s.atoms[*element_index("H")]==item.h,"hydrocarbon composition");
            check(s.intervals.size()==2 && s.intervals[0].minimum_K==300 && s.intervals[0].maximum_K==1000 &&
                  s.intervals[1].minimum_K==1000 && s.intervals[1].maximum_K==6000,"hydrocarbon NASA ranges");
            const auto p=nasa_properties(s,2000);
            check(std::abs(p.cp_J_mol_K-item.cp)<1e-8 && std::abs(p.h_J_mol-item.enthalpy)<1e-6 &&
                  std::abs(p.s_J_mol_K-item.entropy)<1e-8,"hydrocarbon NASA properties versus Cantera");
            check(std::isfinite(nasa_properties(s,300).g_rt) && std::isfinite(nasa_properties(s,6000).g_rt),"hydrocarbon inclusive endpoints");
            for(double temp:{299.,6001.}) {
                bool rejected=false;try {(void)nasa_properties(s,temp);}catch(const std::runtime_error&){rejected=true;}
                check(rejected,"hydrocarbon temperature extrapolation accepted");
            }
            ElementVector element{};element[*element_index("C")]=item.c;element[*element_index("H")]=item.h;
            HPRequest hp{100000,0,299,301,element,{item.name}};
            bool hp_rejected=false;try {(void)solve_hp(hp,data);}catch(const std::runtime_error&){hp_rejected=true;}
            check(hp_rejected,"HP accepted partially covered hydrocarbon");
            UVRequest uv{1,0,299,301,element,{item.name},false};
            bool uv_rejected=false;try {(void)solve_uv(uv,data);}catch(const std::runtime_error&){uv_rejected=true;}
            check(uv_rejected,"UV accepted partially covered hydrocarbon");
            // C2H5 crosses 1000 K within the existing strict continuity
            // tolerance; an automatic addition must not reject this bracket.
            const auto reference=solve(Request{1050,100000,element,{item.name}},data);
            hp.minimum_K=900;hp.maximum_K=1100;hp.enthalpy_J=reference.properties.enthalpy_J;
            check(std::abs(solve_hp(hp,data).tp_result.temperature_K-1050)<.001,"continuous hydrocarbon HP bracket rejected");
            uv.minimum_K=900;uv.maximum_K=1100;uv.volume_m3=reference.properties.ideal_gas_volume_m3;
            uv.internal_energy_J=reference.properties.enthalpy_J-reference.pressure_Pa*uv.volume_m3;
            check(std::abs(solve_uv(uv,data).tv_result.temperature_K-1050)<.001,"continuous hydrocarbon UV bracket rejected");
        }
        ElementVector atoms{};atoms[*element_index("C")]=3;atoms[*element_index("H")]=8;
        const auto old_candidates=automatic_candidates(atoms,299,299,true,data);
        const auto at_300=automatic_candidates(atoms,300,300,true,data);
        for(const auto* name:{"C2H5"}) {
            check(std::find(old_candidates.begin(),old_candidates.end(),name)==old_candidates.end(),"hydrocarbon selected below data range");
            check(std::find(at_300.begin(),at_300.end(),name)!=at_300.end(),"hydrocarbon missing from automatic candidates");
        }
        auto gas=automatic_candidates(atoms,1800,2200,true,data);
        // These reference values use the earlier C/H candidate set.
        gas.erase(std::remove(gas.begin(),gas.end(),"C2H"),gas.end());
        const auto tp=solve(Request{2000,1e7,atoms,gas},data);
        const auto mol=[&](const Result& r,const char* name){for(const auto& x:r.amounts)if(x.name==name)return x.moles;throw std::runtime_error("missing hydrocarbon result");};
        relative(mol(tp,"C2H5"),.0006346944782301837,1e-6,"C2H5 TP versus VCS");
        check(tp.max_kkt_residual<1e-8 && std::abs(tp.element_residuals_mol[0])<3e-9 && std::abs(tp.element_residuals_mol[1])<8e-9,"hydrocarbon TP balance and KKT");
        HPRequest hp{1e7,309468.6927216671,1800,2200,atoms,gas};
        const auto hp_out=solve_hp(hp,data);
        check(std::abs(hp_out.tp_result.temperature_K-2000)<.01 && std::abs(hp_out.enthalpy_residual_J)<=1.00001e-8*hp_out.energy_scale_J,"hydrocarbon HP versus VCS");
        relative(mol(hp_out.tp_result,"C2H5"),.0006346944785468478,1e-5,"hydrocarbon HP composition versus VCS");
        UVRequest uv{.003660260127244659,272866.09144922055,1800,2200,atoms,gas,false};
        const auto uv_out=solve_uv(uv,data);
        check(std::abs(uv_out.tv_result.temperature_K-2000)<.01 && std::abs(uv_out.internal_energy_residual_J)<=1.00001e-8*uv_out.energy_scale_J,"hydrocarbon UV versus VCS");
        relative(mol(uv_out.tv_result,"C2H5"),.0006346944810149464,1e-5,"hydrocarbon UV composition versus VCS");
        auto expanded=automatic_candidates(atoms,2000,2000,true,data),previous=expanded;
        previous.erase(std::remove(previous.begin(),previous.end(),"C2H5"),previous.end());
        const auto before=solve(Request{2000,1e7,atoms,previous},data),after=solve(Request{2000,1e7,atoms,expanded},data);
        check(mol(after,"C2H5")>6e-4 && std::abs(mol(after,"CH4")-mol(before,"CH4"))>2e-4,"expanded candidate set had no observed effect");
    }
    {
        // NASA9 source metadata and independently evaluated Cantera 3.2
        // thermodynamic properties at 2500 K; all amounts are neutral gases.
        struct Nho {const char* name;double h,n,o,cp,enthalpy,entropy;};
        const Nho records[]={
            {"HNO",1,1,1,65.96269779436578,217716.20860145788,320.43828139289786},
            {"HNO2",1,1,2,79.53172923265271,77912.17108422829,393.372850490965},
            {"N2H2",2,2,0,88.01308358474334,365571.85379780625,345.6751502291997},
            {"NO3",0,1,3,81.98462571095745,238492.02231886907,403.08984077527145},
            {"N2O3",0,2,3,102.26000789182986,296479.81742441404,506.74520435989984},
            {"N2O5",0,2,5,147.16855926456046,314576.82184555667,629.2561414736733}
        };
        for(const auto& item:records) {
            const auto& s=find_species(data,item.name);
            check(!s.condensed && s.charge==0 && s.atoms[*element_index("H")]==item.h &&
                  s.atoms[*element_index("N")]==item.n && s.atoms[*element_index("O")]==item.o,"NHO species metadata");
            check(s.intervals.size()==2 && s.intervals[0].minimum_K==300 && s.intervals[0].maximum_K==1000 &&
                  s.intervals[1].minimum_K==1000 && s.intervals[1].maximum_K==6000,"NHO NASA ranges");
            const auto p=nasa_properties(s,2500);
            check(std::abs(p.cp_J_mol_K-item.cp)<1e-8 && std::abs(p.h_J_mol-item.enthalpy)<1e-6 &&
                  std::abs(p.s_J_mol_K-item.entropy)<1e-8,"NHO NASA properties versus Cantera");
            check(std::isfinite(nasa_properties(s,300).g_rt) && std::isfinite(nasa_properties(s,6000).g_rt),"NHO NASA inclusive endpoints");
            for(double temp:{299.,6001.}) {
                bool rejected=false;try {(void)nasa_properties(s,temp);}catch(const std::runtime_error&){rejected=true;}
                check(rejected,"NHO temperature extrapolation accepted");
            }
            ElementVector element{};element[*element_index("H")]=item.h;element[*element_index("N")]=item.n;element[*element_index("O")]=item.o;
            const auto reference=solve(Request{1050,100000,element,{item.name}},data);
            HPRequest hp{100000,reference.properties.enthalpy_J,900,1100,element,{item.name}};
            check(std::abs(solve_hp(hp,data).tp_result.temperature_K-1050)<.001,"continuous NHO HP bracket rejected");
            UVRequest uv{reference.properties.ideal_gas_volume_m3,reference.properties.enthalpy_J-reference.pressure_Pa*reference.properties.ideal_gas_volume_m3,900,1100,element,{item.name},false};
            check(std::abs(solve_uv(uv,data).tv_result.temperature_K-1050)<.001,"continuous NHO UV bracket rejected");
            hp.minimum_K=299;hp.maximum_K=301;
            bool hp_rejected=false;try {(void)solve_hp(hp,data);}catch(const std::runtime_error&){hp_rejected=true;}
            check(hp_rejected,"HP accepted partially covered NHO species");
            uv.minimum_K=299;uv.maximum_K=301;
            bool uv_rejected=false;try {(void)solve_uv(uv,data);}catch(const std::runtime_error&){uv_rejected=true;}
            check(uv_rejected,"UV accepted partially covered NHO species");
        }
        ElementVector atoms{};atoms[*element_index("H")]=4;atoms[*element_index("N")]=4;atoms[*element_index("O")]=4;
        const auto candidates=automatic_candidates(atoms,300,4000,false,data);
        for(const auto& item:records)check(std::find(candidates.begin(),candidates.end(),item.name)!=candidates.end(),"NHO automatic selection omitted species");
        const auto tp=solve(Request{2500,100000,atoms,candidates},data);
        const auto mol=[&](const Result& r,const char* name){for(const auto& x:r.amounts)if(x.name==name)return x.moles;throw std::runtime_error("missing NHO result");};
        relative(mol(tp,"HNO"),2.208549356388218e-6,1e-6,"HNO TP versus VCS");
        relative(mol(tp,"HNO2"),1.9091511446142692e-6,1e-6,"HNO2 TP versus VCS");
        relative(mol(tp,"N2H2"),4.0821110111714807e-13,1e-6,"N2H2 TP versus VCS");
        relative(mol(tp,"NO3"),1.4806092140973188e-10,1e-6,"NO3 TP versus VCS");
        relative(mol(tp,"N2O3"),1.4062502327892108e-12,1e-6,"N2O3 TP versus VCS");
        relative(mol(tp,"N2O5"),3.8138183137534805e-20,1e-6,"N2O5 TP versus VCS");
        check(tp.max_kkt_residual<1e-8 && std::abs(tp.element_residuals_mol[1])<4e-9 &&
              std::abs(tp.element_residuals_mol[2])<4e-9 && std::abs(tp.element_residuals_mol[3])<4e-9,"NHO TP balance and KKT");
        HPRequest hp{100000,-8128.457864856697,300,4000,atoms,candidates};
        const auto hp_out=solve_hp(hp,data);
        check(std::abs(hp_out.tp_result.temperature_K-2500)<.01 && std::abs(hp_out.enthalpy_residual_J)<=1.00001e-8*hp_out.energy_scale_J,"NHO HP versus VCS");
        UVRequest uv{1.0545732397252652,-113585.78183738321,300,4000,atoms,candidates,false};
        const auto uv_out=solve_uv(uv,data);
        check(std::abs(uv_out.tv_result.temperature_K-2500)<.01 && std::abs(uv_out.internal_energy_residual_J)<=1.00001e-8*uv_out.energy_scale_J,"NHO UV versus VCS");
        // The exact same broad search worked before the addition; its target
        // was produced by the previous candidate set at 2500 K.
        hp.enthalpy_J=-8129.021280368884;
        check(std::abs(solve_hp(hp,data).tp_result.temperature_K-2499.99858)<.02,"NHO HP previous broad bracket regressed");
        uv.volume_m3=1.0545736660241352;uv.internal_energy_J=-113586.3878827824;
        check(std::abs(solve_uv(uv,data).tv_result.temperature_K-2499.99822)<.02,"NHO UV previous broad bracket regressed");
        const auto ion_candidates=automatic_ion_candidates(atoms,1800,3000,data);
        auto ion_tp=solve(Request{2500,100000,atoms,ion_candidates,true},data);
        relative(mol(ion_tp,"HNO"),2.208549361233684e-6,1e-6,"ionized NHO HNO versus VCS");
        relative(mol(ion_tp,"HNO2"),1.909151154037625e-6,1e-6,"ionized NHO HNO2 versus VCS");
        relative(mol(ion_tp,"e-"),1.6983497518518609e-9,1e-6,"ionized NHO electron versus VCS");
        double positive=0,negative=0;
        for(const auto& item:ion_tp.amounts) {if(item.charge>0)positive+=item.charge*item.moles;else negative-=item.charge*item.moles;}
        check(positive>0 && negative>0 && std::abs(positive-negative)<1e-9*std::max(positive,negative) && ion_tp.max_kkt_residual<1e-8,"ionized NHO charge and KKT");
        HPRequest ion_hp{100000,-8128.455662204478,1800,3000,atoms,ion_candidates,"user_direct",{},true};
        check(std::abs(solve_hp(ion_hp,data).tp_result.temperature_K-2500)<.01,"ionized NHO HP versus VCS");
        UVRequest ion_uv{1.0545732401197576,-113585.77967418024,1800,3000,atoms,ion_candidates,true};
        check(std::abs(solve_uv(ion_uv,data).tv_result.temperature_K-2500)<.01,"ionized NHO UV versus VCS");
    }
    // Independent Cantera 3.2 VCS with the same NASA9 gases at 300 K and
    // 1 bar. H/O is deliberately sampled close to the H2O stoichiometry.
    struct ColdCase {double h,h2,o2;};
    const ColdCase cold_cases[]={
        {1.99,3.27621436398823e-39,.0025062656641604035},
        {2-1e-10,3.288559193764379e-35,2.5000002069134268e-11},
        {2-1e-14,3.289874355088102e-33,2.4980018054065975e-15},
        {2,3.781469199542215e-27,1.8907331423497898e-27},
        {2+1e-14,5.107025913275693e-15,1.036609653000818e-51},
        {2+1e-10,5.000000413451855e-11,1.0814620676897518e-59},
        {2.01,.004975124378109348,1.0814622466509251e-75}
    };
    for(const auto& item:cold_cases) {
        ElementVector atoms{};atoms[*element_index("H")]=item.h;atoms[*element_index("O")]=1;
        Request req{300,100000,atoms,automatic_candidates(atoms,300,300,false,data)};
        const auto result=solve(req,data);
        relative(gas_fraction(result,"H2"),item.h2,2e-7,"cold H2 versus Cantera");
        relative(gas_fraction(result,"O2"),item.o2,2e-7,"cold O2 versus Cantera");
        check(result.max_kkt_residual<1e-8 && std::abs(result.element_residuals_mol[*element_index("H")])<item.h*1e-9 &&
              std::abs(result.element_residuals_mol[*element_index("O")])<1e-9,"cold H/O element balance and KKT");
        double pos=0,neg=0;
        for(const auto& amount:result.amounts) {
            const auto& s=find_species(data,amount.name);
            const double d=s.atoms[*element_index("H")]-item.h*s.atoms[*element_index("O")];
            if(d>0)pos+=amount.moles*d;else neg-=amount.moles*d;
        }
        check(pos>0 && neg>0 && std::abs(std::log(pos)-std::log(neg))<1e-8,"cold H/O centered trace balance");
        const auto mu=[&](const char* n){return nasa_properties(find_species(data,n),300).g_rt+std::log(gas_fraction(result,n));};
        check(std::abs(mu("H2O")-mu("H2")-.5*mu("O2"))<1e-8,"cold water mass action");
        check(std::abs(2*mu("OH")-mu("H2")-mu("O2"))<1e-8,"cold OH mass action");
    }
    {
        ElementVector atoms{};atoms[*element_index("H")]=2;atoms[*element_index("O")]=1;
        // A strictly positive gas-only state cannot satisfy this ratio if the
        // only non-water candidate contributes positive centered imbalance.
        bool rejected=false;try {(void)solve(Request{300,100000,atoms,{"H2O","H2"}},data);}catch(const std::runtime_error&){rejected=true;}
        check(rejected,"cold infeasible positive gas mixture accepted");
        auto with_solid=data;Species solid{"TEST_H2O_solid",atoms,true,{},true,-500,"controlled"};with_solid.push_back(solid);
        auto names=automatic_candidates(atoms,300,300,false,data);names.push_back(solid.name);
        bool returned=false;Result phase_result{};
        try {phase_result=solve(Request{300,100000,atoms,names},with_solid);returned=true;}catch(const std::runtime_error&){}
        if(returned) {
            const auto it=std::find_if(phase_result.amounts.begin(),phase_result.amounts.end(),[&](const Amount& x){return x.name==solid.name;});
            check(it!=phase_result.amounts.end() && it->moles>0 && phase_result.max_kkt_residual<1e-8,"unstable excluded solid in cold calculation");
        }
    }
    {
        // Cantera 3.2 VCS, pinned NASA9, CH4+2 O2, 1000 K/10 bar.
        // The determinant 4 C+H-2 O removes the two dominant products
        // exactly; its tiny positive/negative groups must balance relatively.
        ElementVector atoms{};atoms[*element_index("C")]=1;atoms[*element_index("H")]=4;atoms[*element_index("O")]=4;
        const auto names=automatic_candidates(atoms,1000,1000,false,data);
        const auto result=solve(Request{1000,1e6,atoms,names},data);
        for(const auto& item:std::vector<std::pair<const char*,double>>{{"H2O",.66666654740837},{"CO2",.33333328701854936},{"H2",8.006548087740002e-8},{"O2",5.2792155628373205e-8},{"CO",2.7918062401496915e-8},{"OH",4.795740522222212e-9}})
            relative(gas_fraction(result,item.first),item.second,1e-7,"cold CHO versus Cantera");
        double pos=0,neg=0;
        for(const auto& item:result.amounts) {
            const auto& s=find_species(data,item.name);
            const double d=4*s.atoms[*element_index("C")]+s.atoms[*element_index("H")]-2*s.atoms[*element_index("O")];
            if(d>0)pos+=item.moles*d;else neg-=item.moles*d;
        }
        check(pos>0 && neg>0 && std::abs(std::log(pos)-std::log(neg))<1e-8,"cold CHO trace balance");
        check(result.max_kkt_residual<1e-8 && std::abs(result.element_residuals_mol[*element_index("C")])<1e-9 &&
              std::abs(result.element_residuals_mol[*element_index("H")])<4e-9 && std::abs(result.element_residuals_mol[*element_index("O")])<4e-9,"cold CHO balance and KKT");
        const auto graphite=std::find_if(result.amounts.begin(),result.amounts.end(),[](const Amount& a){return a.name=="C(gr)";});
        check(graphite!=result.amounts.end() && graphite->moles==0,"cold CHO lost graphite stability check");
        // The ordinary solver formerly returned this point with a 7.18e-8
        // relative error in the hidden three-element trace direction.
        const auto warm=solve(Request{1400,1e6,atoms,automatic_candidates(atoms,1400,1400,false,data)},data);
        pos=0;neg=0;
        for(const auto& item:warm.amounts) {
            const auto& s=find_species(data,item.name);
            const double d=4*s.atoms[*element_index("C")]+s.atoms[*element_index("H")]-2*s.atoms[*element_index("O")];
            if(d>0)pos+=item.moles*d;else neg-=item.moles*d;
        }
        check(pos>0 && neg>0 && std::abs(std::log(pos)-std::log(neg))<1e-8,"warm CHO trace balance");
        // Same model on either side of the stoichiometric manifold.
        for(double oxygen:{3.9999,3.99999999,3.999999999999,4.000000000001,4.00000001,4.0001,4.1}) {
            auto input=atoms;input[*element_index("O")]=oxygen;
            const auto shifted=solve(Request{1000,1e6,input,automatic_candidates(input,1000,1000,false,data)},data);
            check(shifted.max_kkt_residual<1e-8 && std::abs(shifted.element_residuals_mol[*element_index("O")])<oxygen*1e-9,"shifted cold CHO balance");
        }
        // Make graphite strongly favourable: a gas-only fallback must never
        // silently report it absent. A conservative numerical refusal is valid.
        auto unstable_data=data;
        for(auto& species:unstable_data)if(species.name=="C(gr)")for(auto& interval:species.intervals)interval.coefficients[8]+=1000;
        bool succeeded=false;Result unstable{};
        try{unstable=solve(Request{1000,1e6,atoms,names},unstable_data);succeeded=true;}catch(const std::runtime_error&){}
        if(succeeded) {
            const auto phase=std::find_if(unstable.amounts.begin(),unstable.amounts.end(),[](const Amount& a){return a.name=="C(gr)";});
            check(phase!=unstable.amounts.end() && phase->moles>0 && unstable.max_kkt_residual<1e-8,"cold gas incorrectly excluded active graphite");
        }
        // Fractional binary64 stoichiometries must not acquire false signs
        // when equal determinant terms cancel exactly or nearly exactly.
        Species a{"A",{.5,1,0,0},false,{},true,0,"controlled"};
        Species b{"B",{1,0,1.5,0},false,{},true,0,"controlled"};
        Species c{"D",{0,2,1.5,0},false,{},true,0,"controlled"};
        Species solid{"fractional-solid",{.25,.5,.75,0},true,{},true,100,"controlled"};
        const std::vector<Species> fractional{a,b,c,solid};
        for(double oxygen:{3.0,std::nextafter(3.0,0.0),std::nextafter(3.0,4.0)}) {
            ElementVector inventory{};inventory[*element_index("C")]=1.5;inventory[*element_index("H")]=3;inventory[*element_index("O")]=oxygen;
            const auto state=solve(Request{1000,1e5,inventory,{"A","B","D","fractional-solid"}},fractional);
            for(const auto& x:state.amounts)if(!x.condensed)check(std::abs(x.moles-1)<1e-8,"fractional three-element balance");
            check(state.max_kkt_residual<1e-8,"fractional three-element KKT");
        }
    }
    // Cantera 3.2 Gibbs; ideal gas, same pinned NASA9 records, 1 bar, 3000 K.
    const auto chlorine=execute_command({"--temperature","3000","--pressure-pa","100000","--element","H=2","--element","Cl=2"},data);
    check(chlorine.exit_code==0,"H/Cl failed"); const auto hcl=parse(chlorine.text);
    check(std::abs(amount(hcl,"H2")/total(hcl)-0.09009456764077542)<1e-8,"H2 mole fraction versus Cantera");
    check(std::abs(amount(hcl,"Cl2")/total(hcl)-0.0005629279733156309)<1e-8,"Cl2 mole fraction versus Cantera");
    check(amount(hcl,"HCl")>1.0,"HCl missing from product");
    const auto argon=execute_command({"--temperature","3000","--pressure-pa","100000","--element","Ar=1","--element","Cl=2"},data);
    check(argon.exit_code==0,"Ar/Cl failed"); const auto ar=parse(argon.text);
    check(std::abs(amount(ar,"Ar")-1)<1e-9,"argon balance");
    check(std::abs(amount(ar,"Ar")/total(ar)-0.33492750471784455)<1e-8,"Ar mole fraction versus Cantera");
    check(std::abs(amount(ar,"Cl2")/total(ar)-0.004782514153533666)<1e-8,"Cl2 mole fraction versus Cantera");
    for(auto temp: {1000,2326,2328,3000}) {
        // Exact stoichiometry permits one mole of alumina without vapor.
        // Confirm the phase on both sides of the 2327 K transition.
        const auto output=execute_command({"--temperature",std::to_string(temp),"--pressure-pa","100000",
                                           "--element","Al=2","--element","O=3"},data);
        const auto value=parse(output.text);
        check(output.exit_code==0 && value.object.at("max_kkt_residual").number<1e-8,"stoichiometric Al/O KKT");
        check(value.object.at("properties").object.at("ideal_gas_volume_m3").number==0 && total(value)==1 &&
              amount(value,temp<2327?"Al2O3(a)":"Al2O3(L)")==1,"stoichiometric Al/O phase or spurious gas");
    }
    // Independent VCS with oxygen excess preserves coverage of valid solid
    // and liquid alumina equilibria around the 2327 K phase boundary.
    struct Alumina {int t;double oxygen,atom,alumina,al2;};
    for(const auto& item:std::vector<Alumina>{{2326,.49855883046081334,.002882026102403498,.9999999974230658,3.09e-25},
                                             {2328,.49854235786140194,.0029149691901402164,.9999999973305091,3.39e-25},
                                             {3000,.4717600915470025,.05648951239511189,.9999779976037181,3.66e-15}}) {
        const auto output=execute_command({"--temperature",std::to_string(item.t),"--pressure-pa","100000","--element","Al=2","--element","O=4"},data);
        const auto value=parse(output.text);
        check(output.exit_code==0 && std::abs(amount(value,"O2")-item.oxygen)<1e-8 && std::abs(amount(value,"O")-item.atom)<1e-8,"oxygen-rich Al/O gas versus VCS");
        check(std::abs(amount(value,item.t<2327?"Al2O3(a)":"Al2O3(L)")-item.alumina)<1e-8 && value.object.at("max_kkt_residual").number<1e-8,"oxygen-rich Al/O phase versus VCS");
        const double al2=amount(value,"Al2");
        check(al2>0 && std::abs(al2/item.al2-1)<.01,"trace Al2 is retained against VCS");
    }
    {
        ElementVector atoms{};atoms[*element_index("Al")]=2;atoms[*element_index("O")]=4;
        const auto candidates=automatic_candidates(atoms,3000,3000,false,data);
        Request req{3000,100000,atoms,candidates};
        bool singular=false;
        try {(void)solve_with_iteration_limit(req,data,1000);}
        catch(const TPNumericalError& e){singular=std::string(e.what()).find("Numerically singular equilibrium system")!=std::string::npos;}
        check(singular,"fallback control must reproduce the original singular Newton system");
        bool limited=false;
        try {(void)solve_with_iteration_limit(req,data,0);}
        catch(const TPNumericalError&){limited=true;}
        check(limited,"iteration-limit seam must not invoke fallback");
        CalculationBudget budget;budget.cancel();req.budget=&budget;
        bool cancelled=false;
        try {(void)solve(req,data);}catch(const CalculationCancelled&){cancelled=true;}
        check(cancelled,"fallback must propagate cancellation");
        // Measure the validated Newton attempt, then expire the same deadline
        // precisely when the fallback begins. This exercises the hand-off
        // without relying on elapsed wall time or slowing the test suite.
        using Clock=CalculationBudget::Clock;
        const auto start=Clock::time_point{},deadline=start+std::chrono::seconds(1);
        size_t probes=0;
        CalculationBudget count_budget(deadline,[&]{++probes;return start;});req.budget=&count_budget;
        try {(void)solve_with_iteration_limit(req,data,1000);}catch(const TPNumericalError&){}
        check(probes>0,"singular Newton path must check the supplied deadline");
        size_t calls=0;
        CalculationBudget expiring(deadline,[&]{return ++calls>probes?deadline:start;});req.budget=&expiring;
        bool expired=false;
        try {(void)solve(req,data);}catch(const CalculationCancelled& e){expired=e.reason()==CalculationCancelled::Reason::deadline;}
        check(expired && calls>probes,"fallback must use the caller deadline");
    }
    for(double carbon:{.5,1001.0}) {
        // API supports finite non-integer and large species coefficients;
        // exact-sign verification must not blanket-reject either case.
        Species c_h{"CHx",{carbon,1,0,0},false,{},true,0,"controlled"};
        Species hydrogen{"H",{0,1,0,0},false,{},true,0,"controlled"};
        Request req{1000,100000,{carbon,2,0,0},{"CHx","H"}};
        const auto result=solve(req,{c_h,hydrogen});
        check(std::abs(gas_fraction(result,"CHx")-.5)<1e-10 && std::abs(gas_fraction(result,"H")-.5)<1e-10,"general stoichiometry regression");
    }
    // Cantera 3.2 VCS TP, identical NASA9 data and pure phases at 1 bar;
    // initial element inventory Zr=0.1 mol and O=2 mol, no ions.
    for (const int temp : {3500,5900}) {
        const auto output=execute_command({"--temperature",std::to_string(temp),"--pressure-pa","100000","--element","Zr=0.1","--element","O=2"},data);
        check(output.exit_code==0,"Zr/O equilibrium failed"); const auto value=parse(output.text);
        const bool condensed=temp==3500;
        check(std::abs(amount(value,"O2")-(condensed?0.6834983606604751:0.005626114677006932))<1e-8,"Zr/O O2 versus Cantera");
        check(std::abs(amount(value,"ZrO")-(condensed?5.1179044243299826e-05:0.05433896967730652))<1e-8,"Zr/O ZrO versus Cantera");
        check(std::abs(amount(value,"ZrO2")-(condensed?0.013396005726399407:0.0030415980503552997))<1e-8,"Zr/O ZrO2 versus Cantera");
        check(std::abs(amount(value,"ZrO2(L)")-(condensed?0.08655281391333859:0.0))<1e-8,"Zr/O condensed phase versus Cantera");
        check(std::abs(value.object.at("element_residuals_mol").object.at("O").number)<1e-9,"Zr/O oxygen balance");
        check(std::abs(value.object.at("element_residuals_mol").object.at("Zr").number)<1e-9,"Zr/O zirconium balance");
        check(value.object.at("max_kkt_residual").number<1e-8,"Zr/O KKT");
    }
    // ASTRA EXAMPLE2 input; Cantera 3.2 Gibbs at the same T,p with identical
    // pinned NASA9 records and pure condensed phases, on the 1 kg basis.
    const auto job=parse_dos("<NOION<PRFULL> var=Alloy,P=.1,T=3100,(36.5%Si),(5%Ar),(63.5%Ca8 P4 O37.28 Nb2 Fe7.14 Si3.57);");
    const auto alloy=execute_dos(job,DosOptions{},data);
    check(alloy.status=="complete" && alloy.points.size()==1 && alloy.points[0].output,"EXAMPLE2 alloy failed");
    const auto result=parse(alloy.points[0].output->text);
    check(std::abs(amount(result,"SiO")-13.03668404694297)<1e-7,"EXAMPLE2 SiO versus Cantera");
    check(std::abs(amount(result,"Nb(L)")-0.6940098102632161)<1e-7,"EXAMPLE2 Nb(L) versus Cantera");
    check(std::abs(amount(result,"P2")-0.5442365967052766)<1e-7,"EXAMPLE2 P2 versus Cantera");
    check(result.object.at("max_kkt_residual").number<1e-8,"EXAMPLE2 KKT");
    for (const char* symbol : {"Si","Ar","Ca","P","O","Nb","Fe"}) {
        const auto idx=element_index(symbol); check(idx.has_value(),"EXAMPLE2 element missing");
        const auto residual=result.object.at("element_residuals_mol").object.at(symbol).number;
        check(std::abs(residual)<=job.elements[*idx]*1e-9,"EXAMPLE2 element balance");
    }
    // EXAMPLE4 NASA9 records: phase, charge, composition and range.
    for(const auto& item:std::vector<std::pair<std::string,std::pair<bool,int>>>{
        {"Mg",{false,0}},{"Mg2",{false,0}},{"MgCl",{false,0}},{"MgCl2",{false,0}},
        {"Mg(cr)",{true,0}},{"Mg(L)",{true,0}},{"MgCl2(cr)",{true,0}},{"MgCl2(L)",{true,0}},
        {"Mg+",{false,1}},{"MgCl+",{false,1}},{"C4",{false,0}},{"C5",{false,0}},
        {"CCl",{false,0}},{"C2Cl6",{false,0}}}) {
        const auto& sp=find_species(data,item.first);
        check(sp.condensed==item.second.first && sp.charge==item.second.second,"EXAMPLE4 phase/charge");
    }
    const auto& magnesium_chloride=find_species(data,"MgCl2(L)");
    check(magnesium_chloride.atoms[*element_index("Mg")]==1 && magnesium_chloride.atoms[*element_index("Cl")]==2,"MgCl2 composition");
    check(magnesium_chloride.intervals.front().minimum_K==987 && magnesium_chloride.intervals.back().maximum_K==6000,"MgCl2 liquid range");
    const auto& magnesium_ion=find_species(data,"MgCl+");
    check(magnesium_ion.atoms[*element_index("Mg")]==1 && magnesium_ion.atoms[*element_index("Cl")]==1 && magnesium_ion.intervals.front().minimum_K==298.15 && magnesium_ion.intervals.back().maximum_K==20000,"MgCl+ composition/range");
    // Cantera 3.2 VCS TP at independently obtained HP roots. Same pinned
    // NASA9 and all compatible phases/ions; condensed molar volumes set to
    // 1e-20 m3/kmol to reproduce the ideal gas + volume-free phases model.
    struct Example4 {int p;double low,t,mgcl2,liquid,graphite,ion;};
    for(const auto& x:std::vector<Example4>{{10,2400,2541.189909,5.456759035274503,1.1839655199850752,14.767151134743393,1.832461933054414e-6},
                                               {30,2800,2868.886399,3.0412002154930478,3.5670561758807073,14.76714382464417,6.9425532299862e-6}}) {
        const auto job4=parse_dos("<Ion>I=-322,P="+std::to_string(x.p)+",[Mg]=5,[C]=6,[Cl]=6;");
        DosOptions opt;opt.t_min=x.low;opt.t_max=3200;
        const auto result4=execute_dos(job4,opt,data);
        check(result4.status=="complete" && result4.points[0].output,"EXAMPLE4 ionized HP");
        const auto& hp=*std::get<SingleSnapshot>(result4.points[0].output->snapshot->result).hp_result;
        check(std::abs(hp.tp_result.temperature_K-x.t)<0.01,"EXAMPLE4 HP temperature");
        const auto out=parse(result4.points[0].output->text).object.at("tp_result");
        check(std::abs(amount(out,"MgCl2")-x.mgcl2)<1e-4 && std::abs(amount(out,"MgCl2(L)")-x.liquid)<1e-4 && std::abs(amount(out,"C(gr)")-x.graphite)<1e-4,"EXAMPLE4 VCS condensed and gas amounts");
        check(std::abs(amount(out,"Mg+")-x.ion)<1e-8,"EXAMPLE4 VCS ion amount");
        check(std::abs(hp.tp_result.charge_residual_mol)<1e-8 && hp.tp_result.max_kkt_residual<1e-7,"EXAMPLE4 charge and KKT");
        for(const char* el:{"Mg","C","Cl"}) check(std::abs(hp.tp_result.element_residuals_mol[*element_index(el)])<1e-7,"EXAMPLE4 element balance");
    }
    std::cout << "Expanded NASA species verified\n";return 0;
 } catch(const std::exception& e){std::cerr << e.what() << '\n';return 1;} }
