#include "dos_parser.hpp"
#include "dos_report.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
using namespace ethermo;
void check(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
void reject(const std::string& s){try{(void)parse_dos(s);}catch(const std::runtime_error& e){check(std::string(e.what()).find("line ")!=std::string::npos,"error position missing");return;}throw std::runtime_error("invalid mode accepted: "+s);}
static void check_assignment_diagnostics(){
 const auto expect=[](const std::string& source,const std::string& hint) {
  try{(void)parse_dos(source);}
  catch(const std::runtime_error& e) {
   check(std::string(e.what()).find(hint)!=std::string::npos,"missing DOS field diagnostic");
   return;
  }
  throw std::runtime_error("invalid DOS field accepted");
 };
 const std::string base="<Noion>P=.1,T=1500,";
 expect(base+"[He]=1,[Ar]=1,[He]=1;","Элемент [He] задан повторно");
 expect(base+"[HE]=1,[Ar]=1,\r\n  [he]=2;","line 2, column 3: Элемент [He] задан повторно");
 expect(base+"[He]=N0,[Ar]=1,[HE]=0,N0=1,2;","[He]=N0");
 expect("<Noion<Inbibl>P=.1,I=300,[Ar]=1,[ar]=2;\nAr,250,450,50,5,0,0,0,0,0,-20000;\nEND",
        "Элемент [Ar] задан повторно");
 const auto extended=parse_dos(base+"FUXX=(H2),OXI=(O2),ALPX=1;");
 const auto regular=parse_dos(base+"FU=(H2),OX=(O2),AL=1;");
 check(extended.elements==regular.elements && extended.warnings.size()==regular.warnings.size()+3,
       "two-letter fields did not preserve the feed or warn for each extension");
 const auto repeated=parse_dos(base+"FUN=(H2),FU=(H2),FUEL=(H2),OX=(O2),OX=(O2),ALPHA=1;");
 check(repeated.elements==regular.elements && repeated.fuel_points.size()==1 &&
       std::count_if(repeated.warnings.begin(),repeated.warnings.end(),[](const auto& w){return w.find("учтены один раз")!=std::string::npos;})==2,
       "duplicate FUEL and OX should leave one mixture and one warning per component");
 expect(base+"FUN=(H2),FU=(C1H4),OX=(O2),ALPHA=1;","Повтор FUEL");
 expect(base+"FU=(H2),FUEL=(H2[0]),OX=(O2),ALPHA=1;","Повтор FUEL");
 expect(base+"FU=(H2),OX=(O2[1]),OX=(O2[1$0]),ALPHA=1;","Повтор OX");
 const auto missing=parse_dos("<Noion<NoSol>P=.1,I=100,200,FUEL=(H2[400]),OX=(O2),ALPHA=1;");
 check(!missing.energy_series_override && !missing.fuel_points.at(0).energy_kJ_kg &&
       missing.fuel_thermal_axis=="I" && missing.fuel_thermal_values==std::vector<double>({100,200}) &&
       std::any_of(missing.warnings.begin(),missing.warnings.end(),[](const auto& w){return w.find("Использовано заданное I")!=std::string::npos;}),
       "incomplete NoSol enthalpies lost the requested I values or warning");
 const std::string shock="<Noion<Shock>P=.1,I=600,V=2.5,";
 for(const auto* values:{"PS=.3,\r\n .4,","PS=.3,PS=.4,"})
    check(parse_dos(shock+values+"(100%Ar);").shock_targets==std::vector<double>({.3,.4}),"Shock PS list lost");
 check(parse_dos(shock+"WS=500,600,WS=700,(100%Ar);").shock_targets==std::vector<double>({500,600,700}),"Shock WS list lost");
 expect(shock+"WS=0,-1,(100%Ar);","положительное WS");
 expect(shock+"PS=0,.1,(100%Ar);","PS > P");
 check(parse_dos(shock+"PS=.3,(100%Ar),;").shock_final_pressure_MPa==.3,"Shock field separator lost");
}
static void check_trailing_commas(){
 // Optional separators finish a complete input field. They do not add
 // list entries, and the original text remains available in the report.
 for(const std::string source:{"<Noion>P=.1,T=1000,(100%He)","<Noion>P=.1,T=1000,[He]=1",
      "<Noion>P=.1,[He]=1,T=1000","<Noion>P=.1,[He]=1,T=1000,2000","<Noion<Step>P=.1,[He]=1,T=1000,500,2000",
      "<Noion>P=.1,T=1000,(N0%He),(80%Ar),N0=20,50","P=.1,T=1000,N0=1,2,[He]=N0",
      "<Noion>P=.1,T=1000,[Ar]=1,DEL=Ar2","<Noion>P=.1,T=1000,[Ar]=1,DEL=Ar2,+1*Ar",
      "P=.1,T=1000,[Ar]=1,FIX=Ar-.1,+1*Ar-.01",
      "<Noion>P=.1,T=1000,[He]=1,VAR=Гелий","<Noion<NoSol>V=1,T=1200,(100%Na)",
      "<Noion>P=.1,T=1300,(50%NaCl),(50%K1Cl),MX1=k*NaCl,k*K1Cl",
      "P=.1,T=1000,FUEL=(H2),OX=(O2),ALPHA=1,2","P=.1,T=1000,ALPHA=1,FUEL=(H2),OX=(O2)",
      "P=1,T=1000,[N]=2,PA=.1,KP","<Frex>P=1,T=3000,[N]=2,PA=.1,Tfr=2000",
      "<Shock>P=.1,I=1,V=1,[N]=2,WS=1500"}) {
  const auto base=parse_dos(source+";");
  for(const std::string ending:{",;",",,;",", \r\n ,\t, ;","\r\n\t,;","\t ;"}) {
   const auto job=parse_dos(source+ending);
   check(job.source==source+ending && job.elements==base.elements && job.values==base.values &&
         job.warnings==base.warnings && job.composition_points.size()==base.composition_points.size() &&
         job.exclusions.size()==base.exclusions.size() && job.fixed_species.size()==base.fixed_species.size() &&
         job.mixtures.size()==base.mixtures.size() && job.fuel_points.size()==base.fuel_points.size() &&
         job.nozzle_conditions_MPa==base.nozzle_conditions_MPa && job.freeze_temperature_K==base.freeze_temperature_K &&
         job.shock_velocity_m_s==base.shock_velocity_m_s,"trailing comma changed the job");
  }
 }
 const std::string table="<Noion<Inbibl>P=.1,T=1000,[He]=1,,;\r\nHe,300,2000,40,5,0,0,0,0,0,0;ENDEND";
 const auto catalog=parse_dos(table);
 check(catalog.source==table && catalog.astra_user_species && catalog.astra_user_species->size()==1,
       "trailing commas in the header swallowed a thermodynamic table");
 for(const std::string invalid:{"P=.1,T=1000,[He]=,;","P=.1,[He]=1,T=,,;","P=.1,[He]=1,T=1000,,2000,;",
      "P=.1,T=1000,,[He]=1,;","P=.1,T=1000,[Ar]=1,DEL=,;","P=.1,T=1000,[Ar]=1,DEL=Ar2,,Ar3,;",
      "P=.1,T=1000,[Ar]=1,FIX=Ar-,;","P=.1,T=1000,[Ar]=1,FIX=Ar-.1,,+1*Ar-.01,;",
      "P=.1,T=1000,(N0%He),N0=,;","<Step>P=.1,[He]=1,T=1000,500,;","P=.1,T=1000,[He]=1,,"})
  reject(invalid);
}
static void check_fuel_tables(){
 const std::string rows="\nH2,300,6000,40,5,0,0,0,0,0,0;\nO2,300,6000,40,5,0,0,0,0,0,0;\n";
 const std::string grid="P=.1,.2,T=1000,1500,FUEL=(H2),OX=(O2),ALPHA=.5,2";
 const auto reject_job=[](const DosJob& invalid,const char* message){
  try{(void)execute_dos(invalid,{},nasa_species());}catch(const std::runtime_error&){return;}
  throw std::runtime_error(message);
 };
 for(const std::string mode:{"Inbibl","Incomp"}){
  const bool overlay=mode=="Incomp";
  const auto prefix="<Noion<"+mode+">";
  const auto table=rows+(overlay?"END":"ENDEND");
  const auto job=parse_dos(prefix+grid+";"+table);
  check(job.astra_user_database==!overlay && job.astra_overlay_database==overlay &&
        job.astra_user_species && job.astra_user_species->size()==2 && !job.ionized &&
        job.fuel && job.oxidizer && job.components.empty() && job.composition_points.empty() &&
        job.fuel_points.size()==2 && job.elements==job.fuel_points.front().elements &&
        job.elements!=job.fuel_points.back().elements,"invalid FUEL/OX table or composition");
  check(job.axis=="ALPHA" && job.values==std::vector<double>{.5,2} &&
        job.fuel_thermal_axis=="P" && job.fuel_thermal_values==std::vector<double>{.1,.2} &&
        job.axis2=="T" && job.values2==std::vector<double>{1000,1500},"FUEL/OX table axes");
  const auto result=execute_dos(job,{},nasa_species());
  check(result.points.size()==8,"wrong FUEL/OX table grid size");
  for(size_t i=0;i<result.points.size();++i){
   const auto& point=result.points[i];
   const auto& mixture=job.fuel_points[i/4];
   check(point.fuel_index==i/4 && point.value==job.values[i/4] &&
         point.value2==job.fuel_thermal_values[i/2%2] && point.value3==job.values2[i%2] &&
         point.input_elements==mixture.elements && point.oxidizer_fuel_ratio==mixture.oxidizer_fuel_ratio,
         "FUEL/OX table point lost its ALPHA, thermal coordinates or composition");
   if(!overlay)check(point.output.has_value(),"private FUEL/OX table point failed");
  }
  for(const std::string extra:{"[H]=1","(100%H2)","(N0%H2),N0=20,50"})
   reject(prefix+grid+","+extra+";"+table);
  auto broken=job;broken.elements=job.fuel_points.back().elements;
  reject_job(broken,"FUEL/OX table accepted incorrect initial composition");
  broken=job;broken.fuel_points.back().elements=job.elements;
  reject_job(broken,"FUEL/OX table accepted composition from another ALPHA");
  broken=job;broken.values.back()=3;
  reject_job(broken,"FUEL/OX table accepted mismatched ALPHA");
  broken=job;broken.fuel_thermal_axis=job.axis2;
  reject_job(broken,"FUEL/OX table accepted duplicate thermal axes");
  broken=job;broken.components.emplace_back();
  reject_job(broken,"FUEL/OX table accepted extra mass portion");
 }
 const std::string step="<Noion<Inbibl<Step>V=1,2,T=1000,10,";
 const std::string fuel=",FUEL=(H2),OX=(O2),ALPHA=.5,2;"+rows+"ENDEND";
 const auto limit=parse_dos(step+"1630"+fuel);
 check(limit.fuel_thermal_axis=="V" && limit.axis2=="T" && limit.values2.size()==64 &&
       limit.values2.back()==1630 && limit.fuel_points.size()==2,"private FUEL/OX Step grid truncated");
 reject(step+"1640"+fuel);
 const auto inverse=parse_dos("<Noion<Incomp>V=1,2,U=0,-4000,FUEL=(H2[-1000]),OX=(O2[-4000]),ALPHA=.5,2;"+rows+"ENDEND");
 check(inverse.astra_user_database && !inverse.astra_overlay_database && inverse.uv &&
       inverse.fuel_thermal_axis=="V" && inverse.fuel_thermal_values==std::vector<double>{1,2} &&
       inverse.axis2.empty() && inverse.values2.empty() && inverse.energy_series_override &&
       inverse.energy_series_override->axis=="U" &&
       inverse.energy_series_override->requested_values_kJ_kg==std::vector<double>{0,-4000} &&
       inverse.fuel_points.size()==2 && inverse.fuel_points[0].energy_kJ_kg!=inverse.fuel_points[1].energy_kJ_kg,
       "private Incomp lost the V axis or retained U instead of per-ALPHA energies");
 auto broken=inverse;broken.fuel_points.back().energy_kJ_kg=inverse.fuel_points.front().energy_kJ_kg;
 reject_job(broken,"private Incomp accepted energy from another ALPHA");
}
static void check_mixed_nozzle_conditions() {
 using Conditions=std::vector<std::optional<double>>;
 const auto by_temperature=parse_dos("<InTE>T=1500,2000,P=3,1,PA=1,[Ar]=1;");
 check(by_temperature.axis2=="P" && minimum_chamber_pressure(by_temperature)==.0980665 &&
       maximum_chamber_pressure(by_temperature)==3*.0980665 &&
       by_temperature.nozzle_conditions_MPa==Conditions{.0980665},"PA valid only for the higher pressure in InTE");
 const auto by_pressure=parse_dos("P=.3,.2,T=2000,PA=.21,[Ar]=1;");
 check(minimum_chamber_pressure(by_pressure)==.2 && maximum_chamber_pressure(by_pressure)==.3 &&
       by_pressure.nozzle_conditions_MPa==Conditions{.21},"PA valid only for the first chamber");
 const auto fuel=parse_dos("P=.2,.4,T=2000,PA=.3,FUEL=(H2),OX=(O2),ALPHA=1,2;");
 check(fuel.fuel_thermal_axis=="P" && minimum_chamber_pressure(fuel)==.2 &&
       maximum_chamber_pressure(fuel)==.4,"ALPHA axis must not replace the chamber pressure range");
 const auto mixed=parse_dos("<Frex>PA=.4,.2,.1,PA=.4,KP,.1,P=.2,T=2000,[Ar]=1;");
 check(mixed.nozzle_conditions_MPa==Conditions{.4,.2,.1,.4,std::nullopt,.1} &&
       mixed.nozzle_exit_pressures_MPa==std::vector<double>{.4,.2,.1,.4,.1},"PA lost invalid or repeated entries");
 check(parse_dos("P=.2,T=2000,PA=.2,KP,.3,[Ar]=1;").nozzle_conditions_MPa==Conditions{.2,std::nullopt,.3},
       "KP alone can make a PA list usable");
 check(parse_dos("P=.2,T=2000,PA=.2,.1,.3,[Ar]=1;").nozzle_conditions_MPa==Conditions{.2,.1,.3},
       "mixed numeric PA list");
 for(const std::string kind:{"FOTH","DOTH"}) {
  const std::string prefix="<InTE>P=2,T=2000,[Ar]=1,"+kind+"=";
  const auto ratios=parse_dos(prefix+".5,1,2,.25,.5;");
  check(ratios.nozzle_ratio_conditions==Conditions{.5,1,2,.25,.5},"mixed ratios must stay dimensionless and unsquared");
  check(parse_dos(prefix+".1,KP;").nozzle_ratio_conditions==Conditions{.1,std::nullopt},"KP with subunit ratio");
  check(parse_dos(prefix+".1,1;").nozzle_ratio_conditions==Conditions{.1,1},"critical ratio with subunit ratio");
  reject(prefix+".1,.9;");
  check(parse_dos(prefix+"KP,0,-1e200;").nozzle_ratio_conditions==Conditions{std::nullopt,0.,-1e200},
        "nonpositive conditions must be retained without squaring");
  check(parse_dos(prefix+"2,-.5,0;").nozzle_ratio_conditions==Conditions{2.,-.5,0.},"nonpositive ratios with numeric outlet");
  reject(prefix+"0;");
  reject(prefix+"0,-2,.99;");
 }
 const auto signed_pa=parse_dos("<InTE>P=2,T=2000,PA=0,-1,1,0,[Ar]=1;");
 check(signed_pa.nozzle_conditions_MPa==Conditions{0.,-.0980665,.0980665,0.} &&
       signed_pa.nozzle_exit_pressures_MPa==std::vector<double>{0.,-.0980665,.0980665,0.},
       "InTE lost zero or negative pressure");
 check(parse_dos("P=.2,T=2000,PA=0,KP,-.1,[Ar]=1;").nozzle_conditions_MPa==Conditions{0.,std::nullopt,-.1},
       "KP with no positive PA");
 const auto tiny=parse_dos("<InTE>P=2,T=2000,PA=-1e-320,0,1e-320,[Ar]=1;");
 check(tiny.nozzle_exit_pressures_MPa.at(0)<0 && tiny.nozzle_exit_pressures_MPa.at(2)>0,
       "nonzero InTE pressures rounded to zero");
 reject("<InTE>P=2,T=2000,PA=1e-323,KP,[Ar]=1;");
 reject("<InTE>P=2,T=2000,PA=-1e-323,KP,[Ar]=1;");
 reject("P=.2,T=2000,PA=-.1,0,.2,[Ar]=1;");
 reject("P=.035,T=2000,PA=.034999999999999996,[Ar]=1;");
 reject("P=.2,T=2000,PA=0,[Ar]=1;");
 reject("P=.2,T=2000,PA=.1,1e305,[Ar]=1;");
 reject("P=.2,T=2000,PA=.1,-1e305,[Ar]=1;");
 reject("P=.2,T=2000,DOTH=1e200,KP,[Ar]=1;");
 reject("P=.2,.3,T=2000,PA=.3,.4,[Ar]=1;");
 reject("<InTE>T=1500,2000,P=3,1,PA=3,[Ar]=1;");
}
int main(){try{
 check_assignment_diagnostics();
 check_trailing_commas();
 check_fuel_tables();
 // A repeated N assignment continues that column independently of
 // how the chamber, nozzle sections or solutions are specified.
 for(const std::string prefix:{"<Noion>P=.2,T=2000,PA=.1,","<Noion<Frex>P=.2,T=2000,PA=.1,",
    "<Noion>P=.2,I=2000,FOTH=2,","<Noion>P=.2,T=2000,DOTH=1.1,",
    "<Noion>P=.1,T=1300,MX1=k*NaCl,k*K1Cl,","<Noion>V=1,T=1300,MX2=k*NaCl,k*K1Cl,"}) {
  const auto base=prefix+(prefix.find("MX")==std::string::npos ? "(N0%N2),(N9%O2)," : "(N0%NaCl),(N9%K1Cl),");
  const auto combined=parse_dos(base+"N0=20,50,50,N9=80,50,50;");
  const auto split=parse_dos(base+"N0=20,N9=80,\r\nN0=50,50,N9=50,N9=50;");
  check(split.composition_points.size()==3 && combined.composition_points.size()==3,"continued N length");
  for(size_t n=0;n<3;++n) {
   const auto& point=split.composition_points[n];
   check(point.variables==combined.composition_points[n].variables &&
         point.elements==combined.composition_points[n].elements,"continued N assignment reordered");
  }
  const auto shorter=parse_dos(base+"N0=20,N9=80,N0=50;");
  check(shorter.composition_points.size()==1 && shorter.warnings.size()>combined.warnings.size(),
        "missing partial N warning");
  reject(base+"N0=20,N9=80,N0=-50,N9=50;");
  reject(base+"N0=1,2,3,4,5,6,7,8,9,10,N9=1,N0=11,12,13,14,15,16,17,18,19,20,21;");
 }
 const std::string nosol="<Noion<NoSol>P=.1,.2,T=1000,1200,1300,1400,1500,1600,1700,1800,"
                         "(N0%K),(80%Na),N0=1,2,3,4,5,6,7,8,N0=9,10,11,12,13,14,15,16";
 const auto limit=parse_dos(nosol+";");
 check(limit.composition_points.size()==16 && dos_composition_point_limit(limit)==256,"NoSol grid limit");
 reject(nosol+",17;");
 const auto nosol_fuel=parse_dos("<Noion<NoSol<Step>V=1,2,T=1000,10,1630,FUEL=(C),OX=(O2),ALPHA=.25,.5;");
 check(nosol_fuel.no_sol && nosol_fuel.fuel_thermal_axis=="V" && nosol_fuel.values2.size()==64 &&
       nosol_fuel.fuel_points.size()==2 && dos_composition_point_limit(nosol_fuel)==256,"NoSol fuel grid");
 reject("<Noion<NoSol<Step>V=1,2,T=1000,10,1640,FUEL=(C),OX=(O2),ALPHA=.25,.5;");
 reject("<Noion<NoSol>P=.1,T=1200,(0%He),(0%Ar);");
 const auto zero_del=parse_dos("<Noion<NoSol>P=.1,T=1200,(0%He),(100%Ar),DEL=He;");
 check(zero_del.exclusions.at(0).source_name=="He" && zero_del.elements==parse_dos("<Noion>P=.1,T=1200,(100%Ar);").elements,
       "NoSol DEL changed the zero-mass portion");
 reject("<Noion<NoSol>P=.1,T=1200,[N]=1,(0%He),(100%Ar);");
 const auto empty_part=parse_dos("<Noion<NoSol>P=.1,I=1000,1200,(0%He[0]),(100%Ar[800]);");
 check(empty_part.energy_series_override && empty_part.energy_series_override->effective_value_kJ_kg==800 &&
       empty_part.values.empty(),"NoSol replaced I with zero-mass portion");
 const auto by_mass=parse_dos("<Noion<NoSol>V=1,U=800,1000,(40%Ar[500]),(60%Ar[1000]);");
 check(by_mass.energy_series_override && by_mass.energy_series_override->effective_value_kJ_kg==800 &&
       by_mass.values.empty(),"NoSol repeated portions replace U");
 reject("<Noion<NoSol<Step>V=1,U=1,1,257,(100%Ar[800]);");
 const std::string spaced="<No ion>P=. 2,T=2000,P A=.1,(100%N 2);";
 const auto spaced_job=parse_dos(spaced);
 check(spaced_job.source==spaced && !spaced_job.ionized && spaced_job.pressure_MPa==.2 && spaced_job.nozzle_exit_pressures_MPa[0]==.1 && spaced_job.components[0].formula=="N2","spaced DOS tokens");
 const auto numeric_spaces=parse_dos("<Noion>P=+ . 2,T=2 0 0 0,PA=1 e - 1,(100%N2);");
 check(numeric_spaces.pressure_MPa==.2 && numeric_spaces.temperature_K==2000 && numeric_spaces.nozzle_exit_pressures_MPa[0]==.1,"spaced numbers");
 auto metadata_spaces=parse_dos("<Noion>VAR=hello world,DATA=2020 10 01,P=.2,T=2000,(100%N2);");
 check(metadata_spaces.source.find("hello world")!=std::string::npos,"metadata source changed");
 const std::string wrapped_input="<Noion<PrM>\r\nP=.\r\n1,T=3\r\n\r\n00,[H\r\ne]=1,VA\r\nR=Гелий\r\n на стенде,DATA=25/01-91;";
 const auto wrapped_job=parse_dos(wrapped_input);
 const auto helium=parse_dos("<Noion<PrM>P=.1,T=300,[He]=1;");
 check(wrapped_job.source==wrapped_input && wrapped_job.elements==helium.elements &&
       wrapped_job.pressure_MPa==helium.pressure_MPa && wrapped_job.temperature_K==helium.temperature_K,
       "wrapped DOS values, identifiers or final label");
 const auto middle_label=parse_dos("<Noion>P=.1,DAT=25/01-91,VAR=Гелий\n, T=300,[He]=1;");
 check(middle_label.elements==helium.elements && middle_label.temperature_K==300, "interleaved DOS labels");
 const std::string angle_label="<Noion>VAR=,P=.1,T=300,[He]=1,VAR=до<Incomp>после,DATA=;";
 const auto labelled_job=parse_dos(angle_label);
 check(labelled_job.elements==helium.elements && labelled_job.source==angle_label &&
       !labelled_job.astra_user_species && !dos_record_terminator(angle_label),
       "literal angle brackets in a label selected a catalog");
 const auto continued_pressure=parse_dos("<Noion>P=.1,T=300,[He]=1,P=.2,VAR=;");
 check(continued_pressure.axis=="P" && continued_pressure.values==std::vector<double>({.1,.2}) &&
       continued_pressure.temperature_K==300,"pressure continuation after composition and before VAR");
 for(const std::string token:{"Pr\r\nFull","P\nrFull","Pr\nBad","S\r\ntep"}) {
  bool hint=false;
  try{(void)parse_dos("<Noion<"+token+">P=.1,T=1000,500,2500,[Ar]=1;");}
  catch(const std::runtime_error& e){hint=std::string(e.what()).find("Первые три буквы")!=std::string::npos;}
  check(hint,"missing hint for broken directive prefix");
 }
 const auto spaced_names=parse_dos("<No ion<Pr Full<S tep>P=.1,T=1000,500,2500,[Ar]=1;");
 check(spaced_names.print_full_composition && !spaced_names.ionized && spaced_names.values.size()==4,
       "ordinary spaces within a single line changed directive semantics");
 reject("<No\r\nion>P=.1,T=300,[He]=1;");
 const std::string wrapped_directives="<Noi\r\non<Pr F\r\nu ll<Ste\np>\r\nP=.1,T=1000,500,2500,[Ar]=1;";
 const auto continued=parse_dos(wrapped_directives);
 check(continued.source==wrapped_directives && !continued.ionized && continued.print_full_composition &&
       continued.values==std::vector<double>({1000,1500,2000,2500}),"wrapped directive after full abbreviation");
 reject("<Noi\r\nonx>P=.1,T=300,[He]=1;");
 reject("<Ste\r\nxyz>P=.1,T=1000,500,2500,[Ar]=1;");
 reject("<St\nep>P=.1,T=1000,500,2500,[Ar]=1;");
 reject("<Noion>P=.1,T=3E\r\n2,[He]=1;");
 reject("<Noion>P=.1,T=300,[He]=1,DATA=one\r\nVAR=two;");
 for(const std::string label:{"VA","DA","DAV","VAL"})reject("<Noion>"+label+"=q,P=.1,T=300,[He]=1;");
 for(const std::string label:{"DATUM","DATAFILE","VARIATION","VARIABLE","VARX"}) {
  const auto tagged=parse_dos("<Noion>"+label+"=до<Incomp>после,P=.1,T=300,[He]=1;");
  check(tagged.elements==helium.elements && !tagged.astra_user_species &&
        std::count_if(tagged.warnings.begin(),tagged.warnings.end(),[&](const auto& w){return w.find(label+" прочитано как ")!=std::string::npos;})==1,
        "nonstandard metadata name changed the mixture or lost the warning");
 }
 for(const std::string label:{"VAR","VARI","VARIANT","DAT","DATA","DATE"}) {
  const auto prefix="<Noion>P=.1,"+label+"=Гелий";
  const auto source=prefix+"\t \r\n\t, T=300,[He]=1;";
  const auto job=parse_dos(source);
  check(job.source==source && job.elements==helium.elements && job.temperature_K==300 &&
        std::none_of(job.warnings.begin(),job.warnings.end(),[](const auto& w){return w.find("Нестандартное имя")!=std::string::npos;}),
        "misread a standard label or indentation before a metadata separator");
  reject(prefix+"\tстенд, T=300,[He]=1;");
  reject(prefix+"\r\n\tT=300,[He]=1;");
 }
 for(const std::string mode:{"<Noion>","<Ion>",""})
 for(const std::string state:{"P=.1,T=300","V=1,T=300","P=.1,I=300","V=1,U=1000","P=.1,S=11.6","V=1,S=10.65"}) {
  const std::string source=mode+state+",[He]=1,VAR=Гелий;";
  const auto clean=parse_dos(source);
  const auto tagged=parse_dos(source+"trailing");
  check(tagged.source==source && tagged.elements==helium.elements && tagged.ionized==(mode!="<Noion>") &&
        tagged.pressure_MPa==clean.pressure_MPa && tagged.volume_m3_kg==clean.volume_m3_kg &&
        tagged.temperature_K==clean.temperature_K && tagged.enthalpy_kJ_kg==clean.enthalpy_kJ_kg &&
        tagged.internal_energy_kJ_kg==clean.internal_energy_kJ_kg && tagged.entropy_kJ_kg_K==clean.entropy_kJ_kg_K,
        "ordinary tail changed the effective source or conditions");
  const auto& warning=tagged.warnings;
  check(warning.size()==clean.warnings.size()+1 &&
        warning.back().find("первой точкой с запятой")!=std::string::npos &&
        warning.back().find("пропущен")!=std::string::npos,"missing ordinary tail warning");
  const auto eof=decode_dos_document(source+"\x1aignored");
  check(eof.ignored_after_eof && eof.text==source && parse_dos(eof.text).warnings==clean.warnings,
        "Ctrl+Z must preserve the complete job without a semicolon warning");
  reject(source+'\0'+"extra");
 }
 for(const std::string source:{"<Ion>V=1,T=300,[He]=1,DEL=Ar;","P=.1,I=300,[He]=1,FIX=He-.1;",
                               "<Noion>V=1,T=1000,[He]=1,DEL=Ar;","<Noion>P=.1,T=1000,[He]=1,FIX=He-.1;"}) {
  const auto tagged=parse_dos(source+"trailing");
  check(tagged.source==source && tagged.warnings.size()==parse_dos(source).warnings.size()+1,
        "FIX/DEL suffix changed the effective source or omitted the warning");
  reject(source+"note"+'\0'+"extra");
  reject(source+"note\x1aignored");
  bool refused=false;
  try{(void)decode_dos_document(source+"note\x1aignored");}catch(const std::runtime_error&){refused=true;}
  check(refused,"a text note enabled a binary Ctrl+Z trailer for FIX/DEL");
 }
 bool wrapped_error=false;
 try{(void)parse_dos("<Noion>P=.1,T=3\r\n0X,[He]=1;");}
 catch(const std::runtime_error& e){wrapped_error=std::string(e.what()).find("line 2, column 2:")!=std::string::npos;}
 check(wrapped_error,"wrapped input diagnostic lost its physical line or column");
 bool spaced_error=false;try{(void)parse_dos("<No ion>\nP=.  X,T=2000,(100%N2);");}catch(const std::runtime_error& e){spaced_error=std::string(e.what()).find("line 2, column 6:")!=std::string::npos;}
 check(spaced_error,"spaced input error location");
 auto spaced_directives=parse_dos("<Pr 0<10-20<Noion>P=.2,T=2000,(100%N2);");
 bool pr0_warning=false, diagnostic_warning=false;
 for(const auto& warning:spaced_directives.warnings){pr0_warning|=warning.find("Pr0")!=std::string::npos;diagnostic_warning|=warning.find("итерац")!=std::string::npos;}
 check(pr0_warning && diagnostic_warning && !spaced_directives.ionized,"spaced PR0 and iteration range");
 const std::string indented="<P\tr \t0<10-20<Noion>P=.2,T=2000,(100%N2);";
 const auto tabbed=parse_dos(indented);
 check(tabbed.source==indented && tabbed.warnings==spaced_directives.warnings &&
       tabbed.elements==spaced_directives.elements && !tabbed.ionized,"tab before the zero in Pr0");
 reject("<Pr\t\r\n0<Noion>P=.2,T=2000,(100%N2);");
 reject("<Pr\t00<Noion>P=.2,T=2000,(100%N2);");
 for(const std::string range:{"1 0-20","010-0 1 5","0 1 0 - 0 1 5","0\n10-015"}) {
  bool explained=false;
  try{(void)parse_dos("<Noion<"+range+">P=.2,T=2000,(100%N2);");}
  catch(const std::runtime_error& e){explained=std::string(e.what()).find("<010-015>")!=std::string::npos;}
  check(explained,"split iteration number lacks a correction");
 }
 check(parse_dos("<Pr0<010 - 020<Noion>P=.2,T=2000,(100%N2);").warnings==spaced_directives.warnings,
       "spacing around an iteration separator");
 auto n=parse_dos("<Noion>PA=.08,.05,P=.1,T=1000,[N]=2;");
 auto frozen=parse_dos("<Noion<Frex>P=.2,T=2000,PA=.1,.05,(100%N2);");
 check(frozen.frozen_nozzle && frozen.nozzle_conditions_MPa.size()==2 && *frozen.nozzle_conditions_MPa[1]==.05,"Frex PA parse");
 auto frozen_technical=parse_dos("<Noion<InTE<Frex>P=10,T=2000,PA=2,1,(100%N2);");
 check(frozen_technical.frozen_nozzle && std::abs(*frozen_technical.nozzle_conditions_MPa[0]-.196133)<1e-12,"Frex technical pressure");
 const std::string tfr_source="<Noion<Frex>P=.2,T=3500,PA=.05,.15,Tfr=3300,(50%H2),(50%O2);";
 const auto tfr=parse_dos(tfr_source);
 check(tfr.source==tfr_source && tfr.freeze_temperature_K && *tfr.freeze_temperature_K==3300 && tfr.nozzle_conditions_MPa.size()==2,"Frex Tfr and source");
 const auto tfr_te=parse_dos("<InTE<Frex>P=10,T=3500,Tfr=3300,PA=1,(100%N2);");
 check(tfr_te.freeze_temperature_K && *tfr_te.freeze_temperature_K==3300,"Tfr remains Kelvin in technical units");
 const auto tfr_above=parse_dos("<Frex>P=1,T=1000,PA=.1,Tfr=2000,[N]=2;");
 check(tfr_above.freeze_temperature_K && *tfr_above.freeze_temperature_K==2000,"Tfr above chamber reaches solver");
 const auto tfr_repeat=parse_dos("<Frex>P=1,T=1000,PA=.1,Tfr=600,Tfr=700,[N]=2;");
 bool repeat_warning=false;for(const auto& warning:tfr_repeat.warnings)repeat_warning|=warning.find("Tfr")!=std::string::npos;
 check(tfr_repeat.freeze_temperature_K && *tfr_repeat.freeze_temperature_K==700 && repeat_warning,"last Tfr wins with warning");
 const auto ignored_tfr=parse_dos("P=1,T=1000,Tfr=800,[N]=2;");
 bool ignored_warning=false;for(const auto& warning:ignored_tfr.warnings)ignored_warning|=warning.find("Tfr")!=std::string::npos;
 check(!ignored_tfr.frozen_nozzle && ignored_tfr.freeze_temperature_K && *ignored_tfr.freeze_temperature_K==800 && ignored_warning,"Tfr without Frex retained with warning");
 check(ordinary_dos_mode(ignored_tfr) && !ordinary_dos_mode(tfr),"Tfr changed the calculation mode");
 const auto tfr_pressures=parse_dos("<Noion>P=.1,P=.2,T=1000,Tfr=0,[Ar]=1;");
 check(tfr_pressures.axis=="P" && tfr_pressures.values==std::vector<double>{.1,.2},
       "ignored Tfr blocked repeated pressures");
 const auto tfr_step=parse_dos("<Noion<Step>P=.1,T=500,1,756,Tfr=0,[Ar]=1;");
 check(tfr_step.axis=="T" && tfr_step.values.size()==257 && tfr_step.values.back()==756,
       "ignored Tfr changed the ordinary Step limit");
 const auto tfr_zero=parse_dos("<Noion>V=1,T=2000,Tfr=800,(0%He),(100%Ar);");
 check(tfr_zero.elements==parse_dos("<Noion>V=1,T=2000,(100%Ar);").elements,
       "ignored Tfr blocked a zero portion");
 for(const auto* source:{"<Frex>P=1,T=1000,PA=KP,.1,Tfr=0,[N]=2;","<Frex>P=1,T=1000,FOTH=2,Tfr=0,[N]=2;","<Frex>P=1,T=1000,DOTH=2,Tfr=0,[N]=2;"}) {
  const auto zero=parse_dos(source);check(zero.freeze_temperature_K && *zero.freeze_temperature_K==0,"zero Tfr preserves Frex mode");
 }
 for(const auto* source:{"<Frex>P=1,T=1000,PA=.1,Tfr=-1,[N]=2;","P=1,T=1000,Tfr=1e999,[N]=2;",
  "<Frex<Shock>P=1,I=1,V=1,WS=2,Tfr=800,[N]=2;","<Frex>P=1,T=1000,PA=KP,Tfr=800,FIX=K*N2-.1,[N]=2;",
  "<Frex>P=1,T=1000,FOTH=2,Tfr=800,MX1=k*Na,[Na]=1;","<Frex>P=1,T=1000,PA=KP,Tfr=800,FOTH=2,[N]=2;"})reject(source);
 const auto tfr_kp=parse_dos("<Noion<Frex>P=.2,T=3500,Tfr=3400,PA=.05,KP,.15,KP,(50%H2),(50%O2);");
 check(tfr_kp.freeze_temperature_K && *tfr_kp.freeze_temperature_K==3400 && tfr_kp.nozzle_conditions_MPa.size()==4 &&
       *tfr_kp.nozzle_conditions_MPa[0]==.05 && !tfr_kp.nozzle_conditions_MPa[1] && *tfr_kp.nozzle_conditions_MPa[2]==.15 &&
       !tfr_kp.nozzle_conditions_MPa[3],"Tfr KP input order");
 const auto tfr_kp_above=parse_dos("<Noion<Frex>P=.2,T=3500,Tfr=3500.1,PA=KP,.05,(50%H2),(50%O2);");
 check(tfr_kp_above.freeze_temperature_K && *tfr_kp_above.freeze_temperature_K==3500.1 &&
       !tfr_kp_above.nozzle_conditions_MPa[0],"Tfr above chamber with KP reaches solver");
 const auto tfr_area=parse_dos("<Frex>P=1,T=1000,Tfr=800,FOTH=2,KP,4,[N]=2;");
 check(tfr_area.freeze_temperature_K && *tfr_area.freeze_temperature_K==800 && tfr_area.nozzle_ratio_kind==DosNozzleRatioKind::area &&
       tfr_area.nozzle_ratio_conditions.size()==3 && *tfr_area.nozzle_ratio_conditions[0]==2 && !tfr_area.nozzle_ratio_conditions[1] &&
       *tfr_area.nozzle_ratio_conditions[2]==4,"Tfr FOTH input order");
 const auto tfr_diameter=parse_dos("<InTE<Frex>P=10,T=3500,DOTH=KP,2,Tfr=3400,(100%N2);");
 check(tfr_diameter.freeze_temperature_K && *tfr_diameter.freeze_temperature_K==3400 && tfr_diameter.nozzle_ratio_kind==DosNozzleRatioKind::diameter &&
       tfr_diameter.nozzle_ratio_conditions.size()==2 && !tfr_diameter.nozzle_ratio_conditions[0] && *tfr_diameter.nozzle_ratio_conditions[1]==2,
       "Tfr DOTH technical units");
 const auto tfr_fuel=parse_dos("<Noion<Frex>P=.2,T=3500,Tfr=3400,PA=KP,.05,FUEL=(H2),OX=(O2),ALPHA=1,2;");
 check(tfr_fuel.axis=="ALPHA" && tfr_fuel.fuel_points.size()==2 && tfr_fuel.freeze_temperature_K && *tfr_fuel.freeze_temperature_K==3400,
       "Tfr critical fuel series");
 auto frozen_kp=parse_dos("<Frex>P=1,T=1000,PA=.1,KP,.2,[N]=2;");
 for(const std::string key:{"PA","FOTH","DOTH"}) {
  const auto prefix="<Noion>P=5,T=2000,"+key+"=";
  const auto joined=parse_dos(prefix+"KP,2,KP,(100%N2);");
  const auto wrapped=parse_dos(prefix+"K\r\n P,2,k \np,(100%N2);");
  check(joined.nozzle_conditions_MPa==wrapped.nozzle_conditions_MPa &&
        joined.nozzle_ratio_conditions==wrapped.nozzle_ratio_conditions,"wrapped nozzle KP");
 }
 reject("<Noion>P=1,T=2000,PA=.1,K\nPX,[N]=2;");
 check(frozen_kp.frozen_nozzle && frozen_kp.nozzle_conditions_MPa.size()==3 && *frozen_kp.nozzle_conditions_MPa[0]==.1 && !frozen_kp.nozzle_conditions_MPa[1] && *frozen_kp.nozzle_conditions_MPa[2]==.2,"Frex PA KP mixed order");
 auto frozen_kp_first=parse_dos("<Frex>P=1,T=1000,PA=KP,.1,[N]=2;");
 check(frozen_kp_first.frozen_nozzle && !frozen_kp_first.nozzle_conditions_MPa[0] && *frozen_kp_first.nozzle_conditions_MPa[1]==.1,"Frex KP first");
 auto frozen_area=parse_dos("<Frex>P=1,T=1000,FOTH=2,KP,4,[N]=2;");
 check(frozen_area.frozen_nozzle && frozen_area.nozzle_ratio_kind==DosNozzleRatioKind::area && *frozen_area.nozzle_ratio_conditions[0]==2 && !frozen_area.nozzle_ratio_conditions[1] && *frozen_area.nozzle_ratio_conditions[2]==4,"Frex FOTH order");
 auto frozen_diameter=parse_dos("<InTE<Frex>P=10,T=1000,DOTH=KP,2,[N]=2;");
 check(frozen_diameter.frozen_nozzle && frozen_diameter.nozzle_ratio_kind==DosNozzleRatioKind::diameter && !frozen_diameter.nozzle_ratio_conditions[0] && *frozen_diameter.nozzle_ratio_conditions[1]==2,"Frex DOTH technical units");
 auto frozen_fuel=parse_dos("<Noion<Frex>P=.2,T=2000,PA=KP,.1,FUEL=(H2),OX=(O2),ALPHA=1,2;");
 check(frozen_fuel.frozen_nozzle && frozen_fuel.axis=="ALPHA" && frozen_fuel.fuel_points.size()==2 && !frozen_fuel.nozzle_conditions_MPa[0],"Frex fuel ALPHA series");
 for(const auto* x:{"<Frex>P=1,T=1000,[N]=2;","<Frex<Shock>P=1,I=1,V=1,PS=2,[N]=2;","<Frex>P=1,T=1000,PA=KP,.1,FOTH=2,[N]=2;","<Frex>P=1,T=1000,FOTH=.9,[N]=2;","<Frex>P=1,T=1000,DOTH=1,2,3,4,5,6,7,[N]=2;","<Frex>P=1,T=1000,PA=KP,FIX=K*N2-.1,[N]=2;"})reject(x);
 auto fuel_nozzle=parse_dos("<Noion>P=.2,T=2000,PA=KP,.1,FUEL=(H2),OX=(O2),ALPHA=1,2;");
 check(fuel_nozzle.axis=="ALPHA" && fuel_nozzle.fuel_points.size()==2 && fuel_nozzle.nozzle_conditions_MPa.size()==2,"fuel nozzle parse");
 const auto shock_fuel=parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,WS=500,FUEL=(H2[900]),OX=(O2[600]),ALPHA=.5,0,1,2;");
 check(shock_fuel.shock && shock_fuel.axis=="ALPHA" && shock_fuel.values==std::vector<double>{.5,1,2} &&
       shock_fuel.fuel_points.size()==3 && shock_fuel.fuel_points.front().energy_kJ_kg>shock_fuel.fuel_points.back().energy_kJ_kg &&
       shock_fuel.fuel_thermal_axis.empty() && shock_fuel.enthalpy_kJ_kg==600,"Shock must retain the input I and each fuel mixture");
 const auto shock_n=parse_dos("<Noion<Shock>P=.1,I=600,V=2.5,PS=.3,(N0%He[900]),(N1%Ar[600]),N0=20,N1=80;");
 check(shock_n.shock && shock_n.composition_points.size()==1 && shock_n.composition_points.front().energy_kJ_kg==660 &&
       shock_n.composition_points.front().elements==parse_dos("P=.1,T=1000,(20%He),(80%Ar);").elements,"Shock N feed");
 const auto alpha_grid=parse_dos("<Noion<Shock>P=.1,I=0,2,V=1,WS=1,FUEL=(H2),OX=(O2),ALPHA=1;");
 check(alpha_grid.fuel_thermal_axis=="I" && alpha_grid.fuel_thermal_values==std::vector<double>{0,2},
       "Shock with one ALPHA lost the enthalpy list");
 check(supports_shock_grid(parse_dos("<Noion<Shock>P=.1,.3,I=0,2,V=1,PS=.3,FUEL=(H2),OX=(O2),ALPHA=1;")),
       "a bad PS pair blocked the valid ALPHA states");
 reject("<Noion<Shock<Step>P=.1,I=1,1,129,V=1,WS=1,FUEL=(H2[900]),OX=(O2[600]),ALPHA=.5,1;");
 reject("<Noion<Shock>P=.1,I=0,V=1,WS=1,FUEL=(H2),OX=(O2),ALPHA=1,(N0%Ar),N0=1;");
 (void)parse_dos("<Noion<Shock>P=.1,I=0,V=1,WS=1,FUEL=(H2),OX=(O2),ALPHA=1,FIX=H2-.1;");
 reject("<Shock>P=.1,I=0,V=1,WS=1,[Ar]=1,FIX=+1*Ar-.1;");
 reject("<Noion<Shock>P=.1,I=0,V=1,PS=1,[Na]=1,FIX=K*Na-.1;");
 const auto stepped_fuel=parse_dos("<Noion<Step>P=.2,T=2000,10,2100,PA=.1,FUEL=(H2),OX=(O2),ALPHA=1,2;");
 check(stepped_fuel.fuel_thermal_axis=="T" && stepped_fuel.fuel_thermal_values.size()==11,"fuel nozzle Step");
 check(!n.shock && n.nozzle_exit_pressures_MPa.size()==2 && n.nozzle_exit_pressures_MPa[1]==.05 && n.axis.empty(),"PA parse");
 check(n.nozzle_conditions_MPa.size()==2 && *n.nozzle_conditions_MPa[0]==.08 && *n.nozzle_conditions_MPa[1]==.05,"numeric PA order");
 auto kp=parse_dos("<Noion>PA=kP,.03,KP,P=.1,T=1000,[N]=2;");
 check(kp.nozzle_conditions_MPa.size()==3 && !kp.nozzle_conditions_MPa[0] && *kp.nozzle_conditions_MPa[1]==.03 && !kp.nozzle_conditions_MPa[2] && kp.nozzle_exit_pressures_MPa.size()==1,"KP and numeric order");
 auto kp_exact=parse_dos("P=1,T=1000,PA=KP,.1,KP,[N]=2;");
 check(kp_exact.nozzle_conditions_MPa.size()==3 && !kp_exact.nozzle_conditions_MPa[0] && *kp_exact.nozzle_conditions_MPa[1]==.1 && !kp_exact.nozzle_conditions_MPa[2],"KP .1 KP order");
 auto reversed=parse_dos("P=.1,T=1000,PA=.03,KP,[N]=2;");
 check(reversed.nozzle_conditions_MPa.size()==2 && *reversed.nozzle_conditions_MPa[0]==.03 && !reversed.nozzle_conditions_MPa[1],"KP reverse order");
 auto single=parse_dos("P=.1,T=1000,PA=KP,[N]=2;");
 check(single.nozzle_conditions_MPa.size()==1 && !single.nozzle_conditions_MPa[0] && single.nozzle_exit_pressures_MPa.empty(),"KP only");
 auto nt=parse_dos("<InTE<Noion>I=10,[N]=2,PA=1,2,P=10;");
 check(nt.hp && std::abs(nt.enthalpy_kJ_kg-41.84)<1e-10 && std::abs(nt.nozzle_exit_pressures_MPa[1]-.196133)<1e-12,"PA technical units");
 auto kte=parse_dos("<InTE<Noion>P=10,T=1000,PA=KP,2,[N]=2;");
 check(kte.nozzle_conditions_MPa.size()==2 && !kte.nozzle_conditions_MPa[0] && std::abs(*kte.nozzle_conditions_MPa[1]-.196133)<1e-12,"KP technical units");
 auto area=parse_dos("P=1,T=1000,FOTH=KP,2,1,KP,[N]=2;");
 check(area.nozzle_ratio_kind==DosNozzleRatioKind::area && area.nozzle_ratio_conditions.size()==4 && !area.nozzle_ratio_conditions[0] && *area.nozzle_ratio_conditions[1]==2 && *area.nozzle_ratio_conditions[2]==1 && !area.nozzle_ratio_conditions[3] && area.nozzle_conditions_MPa.empty(),"FOTH order and kind");
 auto diameter=parse_dos("<InTE>P=10,T=1000,DOTH=1.5,KP,[N]=2;");
 check(diameter.nozzle_ratio_kind==DosNozzleRatioKind::diameter && diameter.nozzle_ratio_conditions.size()==2 && *diameter.nozzle_ratio_conditions[0]==1.5 && !diameter.nozzle_ratio_conditions[1],"DOTH dimensionless in technical units");
 for(const auto* x:{"P=1,T=1000,FOTH=.99,[N]=2;","P=1,T=1000,DOTH=0,[N]=2;","P=1,T=1000,FOTH=1e999,[N]=2;","P=1,T=1000,FOTH=2,PA=.1,[N]=2;","P=1,T=1000,PA=.1,DOTH=2,[N]=2;","P=1,T=1000,FOTH=2,DOTH=2,[N]=2;","P=1,T=1000,FOTH=1,2,3,4,5,6,7,[N]=2;","<Shock>P=1,I=1,V=1,WS=2,DOTH=2,[N]=2;","P=1,T=1000,FOTH=2,FIX=K*N2-.1,[N]=2;","V=1,I=1000,DOTH=2,[N]=2;"})reject(x);
 const auto volume_diameter=parse_dos("V=1,T=1000,DOTH=2,[N]=2;");
 check(volume_diameter.tv && volume_diameter.volume_m3_kg==1 &&
       volume_diameter.nozzle_ratio_kind==DosNozzleRatioKind::diameter &&
       volume_diameter.nozzle_ratio_conditions.size()==1 && *volume_diameter.nozzle_ratio_conditions[0]==2,
       "DOTH with a specified chamber volume");
 auto s=parse_dos("<Shock<Noion>V=.085,PS=50,[N]=2,I=.1,P=.01;");
 check(s.shock && s.shock_final_pressure_MPa && *s.shock_final_pressure_MPa==50 && s.hp && s.volume_m3_kg==.085 && s.axis.empty(),"shock parse");
 auto st=parse_dos("<InTE<Shock>I=1,P=2,V=.1,PS=4,(100%N2);");
 check(st.shock && std::abs(st.pressure_MPa-.196133)<1e-12 && std::abs(*st.shock_final_pressure_MPa-.392266)<1e-12 && std::abs(st.enthalpy_kJ_kg-4.184)<1e-12,"shock technical units");
 const auto component_ps=parse_dos("<Shock<Noion>P=.1,I=0,V=2.5,PS=.3,(40%N2[500]),(10%O2[1000]);");
 check(component_ps.shock && component_ps.enthalpy_kJ_kg==600 && component_ps.volume_m3_kg==2.5 &&
       component_ps.shock_final_pressure_MPa==.3,"Shock PS did not normalize component enthalpies");
 const auto component_ws=parse_dos("<Shock<InTE>P=.1,I=0,V=2.5,WS=500,(80%N2[500 $ 1.25]),(20%O2[1000 $ 1.43]);");
 check(component_ws.shock && std::abs(component_ws.enthalpy_kJ_kg-600*4.184)<1e-10 &&
       component_ws.volume_m3_kg==2.5 && component_ws.shock_velocity_m_s==500,"Shock WS component units or volume");
 const auto portions=parse_dos("<Shock>P=.1,V=2.5,I=0,PS=.3,(40%N2[400]),(40%N2[600]),(20%O2[1000]);");
 check(portions.shock_third_i && portions.enthalpy_kJ_kg==0 && portions.components.size()==3 &&
       portions.elements==component_ps.elements,"lost separate Shock portions");
 const auto zero=parse_dos("<Shock>P=.1,V=2.5,I=600,WS=500,(0%He),(80%N2[0]),(20%O2[0]);");
 check(zero.enthalpy_kJ_kg==600 && zero.elements==component_ps.elements && zero.components[0].normalized_percent==0,
       "zero portion affected the Shock feed or completeness of its energies");
 reject("<Shock>P=.1,V=2.5,I=600,WS=500,(0%He),(0%N2);");
 reject("P=.1,T=2000,PA=.05,(0%He);");
 auto sw=parse_dos("<Shock<Noion>WS=1500,V=.085,[N]=2,I=.1,P=.01;");
 check(sw.shock && sw.shock_velocity_m_s && *sw.shock_velocity_m_s==1500 && !sw.shock_final_pressure_MPa && sw.hp && sw.axis.empty(),"shock WS parse");
 const auto pressure_grid=parse_dos("<Noion<Shock<Step>P=.1,.15,I=700,-50,600,V=2.5,PS=.3,(100%Ar);");
 check(pressure_grid.values==std::vector<double>{.1,.15} && pressure_grid.values2==std::vector<double>{700,650,600} &&
       pressure_grid.axis=="P" && pressure_grid.axis2=="I","Shock Step grid order");
 const auto pressure_repeat=parse_dos("<Noion<Shock>P=.1,.1,P=.15,I=600,600,V=2.5,PS=.3,(100%Ar);");
 check(pressure_repeat.values==std::vector<double>{.1,.15} && pressure_repeat.axis2.empty(),"Shock adjacent duplicate coordinates");
 reject("<Shock<Noion<Step>P=.1,.15,I=1,1,129,V=2.5,PS=.3,(100%Ar[600]);");
 const auto exact_limit=parse_dos("<Shock<Noion<Step>P=.1,.15,I=1,1,128,V=2.5,PS=.3,(100%Ar[600]);");
 check(exact_limit.values.size()==2 && exact_limit.energy_series_override && exact_limit.energy_series_override->requested_values_kJ_kg.size()==128,"Shock source limit");
 const auto volume_grid=parse_dos("<Noion<Shock>V=2.5,3,I=300,700,P=.1,WS=500,(100%Ar[600]);");
 check(volume_grid.axis=="V" && volume_grid.values==std::vector<double>{2.5,3} && volume_grid.axis2.empty() &&
       volume_grid.energy_series_override && volume_grid.enthalpy_kJ_kg==600,"Shock replaced volume with energy");
 for(const auto* x:{"<Shock>V=2.5,0,I=0,P=.1,PS=.3,[Ar]=1;","<Shock>P=.1,I=600,1e307,V=2.5,WS=500,[Ar]=1;",
                    "<Shock>V=2,3,P=.3,.4,I=600,PS=.3,[Ar]=1;","<Shock>P=.1,.2,I=600,V=2.5,0,WS=500,(N0%Ar),N0=100,50;",
                    "<Shock<Step>P=.1,I=0,1,256,V=2.5,WS=500,[Ar]=1;"})reject(x);
 // 2 pressures x 4 energies x 2 volumes x 4 targets x 4 compositions.
 const std::string shock_limits="<Noion<Shock<Step>P=.1,.2,I=100,100,400,V=2,3,PS=.3,.4,.5,.6,";
 for(const auto* tail:{"(N0%Ar),N0=10,20,30,40;","(N0%Ar[600]),N0=10,20,30,40;",
                       "FUEL=(H2),OX=(O2),ALPHA=.5,1,1.5,2;"}) {
    const auto full=parse_dos(shock_limits+tail);
    check(supports_shock_grid(full) && full.shock_third_axis=="V" &&
          full.shock_third_values==std::vector<double>({2,3}) && full.shock_targets.size()==4,
          "Shock lost a dimension at the 256-point limit");
 }
 reject(shock_limits+"(N0%Ar),N0=10,20,30,40,50;");
 reject(shock_limits+"(N0%Ar[600]),N0=10,20,30,40,50;");
 reject(shock_limits+"FUEL=(H2),OX=(O2),ALPHA=.5,1,1.5,2,2.5;");
 auto swt=parse_dos("<InTE<Shock>I=1,P=2,V=.1,WS=1500,(100%N2);");
 check(swt.shock && swt.shock_velocity_m_s && *swt.shock_velocity_m_s==1500 && std::abs(swt.enthalpy_kJ_kg-4.184)<1e-12 && std::abs(swt.pressure_MPa-.196133)<1e-12,"shock WS technical units");
 for(const auto* x:{"<Shock>P=1,I=0,V=1,WS=0,[N]=2;","<Shock>P=1,I=0,V=1,WS=-1,[N]=2;","<Shock>P=1,I=0,V=1,WS=1e999,[N]=2;","<Shock>P=1,I=0,V=1,WS=2,WS=,[N]=2;","<Shock>P=1,I=0,V=0,WS=2,[N]=2;","P=1,T=1000,WS=2,[N]=2;","<Shock>P=1,I=0,V=1,PS=2,WS=3,[N]=2;","<Shock>P=1,I=0,V=1,WS=3,PA=.1,[N]=2;","<Shock>P=1,2,I=0,V=1,-2,WS=3,[N]=2;"})reject(x);
 for(const auto* x:{"<Shock>P=1,I=0,V=1,[N]=2;","<Shock>P=1,I=0,V=1,PS=.9,[N]=2;","<Shock>P=1,I=0,V=0,PS=2,[N]=2;","<Shock>P=1,I=0,V=1,PS=2,WS=3,[N]=2;","P=1,T=1000,PS=2,[N]=2;","<Shock>P=1,I=0,V=1,PS=2,PA=.1,[N]=2;","<Shock>P=1,I=0,V=1,PS=2,PS=,[N]=2;","<Shock>P=3,4,I=0,V=1,PS=3,[N]=2;","<Shock>P=1,V=1,PS=2,(100%N2[1]);","P=1,T=1000,PA=KPjunk,[N]=2;","P=1,T=1000,PA=KP,,[N]=2;","P=1,T=1000,PA=KP,.1,KP,.2,KP,.3,KP,[N]=2;","<Shock>P=1,I=0,V=1,PS=2,PA=KP,[N]=2;","P=1,T=1000,PA=KP,FIX=K*N2-.1,[N]=2;","P=1,T=1000,PA=1,[N]=2;","P=1,T=1000,PA=0,[N]=2;","P=1,T=1000,PA=.1,.2,.3,.4,.5,.6,.7,[N]=2;","P=1,T=1000,PA=.1,MX1=k*Na,[Na]=1;","P=1,T=1000,PA=.1,FIX=K*N2-.1,[N]=2;","<Shock>P=1,I=0,V=1,WS=2,(N1%N2),N0=100,50;"})reject(x);
 for(const std::string kind:{"FOTH","DOTH","PA"}) {
    const auto request="P=10,T=2000,"+kind+"=2,KP,"+kind+"=3,[Ar]=1;";
    const auto combined=parse_dos(request);
    const auto& conditions=kind=="PA"?combined.nozzle_conditions_MPa:combined.nozzle_ratio_conditions;
    check(conditions==std::vector<std::optional<double>>{2,std::nullopt,3},"lost repeated nozzle condition");
    reject("P=10,T=2000,"+kind+"=2,3,4,5,6,7,"+kind+"=8,[Ar]=1;");
    const auto constant=parse_dos("<Step>P=10,T=2000,1,2000,"+kind+"=2,[Ar]=1;");
    check(constant.axis.empty() && constant.temperature_K==2000,"single chamber Step");
    const auto variable=parse_dos("P=10,I=1800,"+kind+"=2,(0%He),(40%N2[400]),(N0%N2[600]),(20%O2[1000]),N0=40,0;");
    check(variable.composition_points.size()==2 && variable.composition_points[0].elements==component_ps.elements &&
          variable.composition_points[1].elements && variable.composition_points[1].components.size()==4 &&
          variable.composition_points[0].energy_kJ_kg==1800 && variable.composition_points[1].energy_kJ_kg==1800,
          "nozzle N grid lost the portions or explicit I");
 }
 const auto grid=parse_dos("<Noion<Step>P=.2,P=.2,.3,T=2000,250,2500,PA=.1,(N0%He),(80%Ar),N0=20,50;");
 check(grid.composition_points.size()==2 && grid.axis=="P" && grid.axis2=="T" &&
       grid.values==std::vector<double>{.2,.3} && grid.values2==std::vector<double>{2000,2250,2500},
       "nozzle P,T,Step,N grid");
 const auto by_energy=parse_dos("<InTE>I=200,300,P=3,4,PA=1,(100%Ar[250]);");
 check(by_energy.energy_series_override && by_energy.energy_series_override->requested_values_kJ_kg.size()==2 &&
       by_energy.axis=="P" && by_energy.axis2.empty() && std::abs(by_energy.enthalpy_kJ_kg-1046)<1e-10 &&
       std::abs(by_energy.values.at(1)-.392266)<1e-12,"chamber replaced I list and InTE pressures");
 reject("<Noion<Step>P=.2,.3,T=2000,1,2064,PA=.1,(N0%He),(80%Ar),N0=20,50;");
 check_mixed_nozzle_conditions();
 const auto n_nozzle=parse_dos("P=1,T=1000,PA=.1,(N1%N2),N1=100;");
 check(n_nozzle.composition_points.size()==1 && n_nozzle.nozzle_conditions_MPa.size()==1,"single N nozzle parse");
 const auto n_nozzle_series=parse_dos("P=1,T=1000,PA=.1,(N1%N2),N1=100,90;");
 check(n_nozzle_series.composition_points.size()==2 && n_nozzle_series.nozzle_conditions_MPa.size()==1,"N nozzle series parse");
 check(parse_dos("<NoSol>P=1,T=1000,PA=.1,[N]=2;").no_sol,"NoSol nozzle parse");
 const auto gas_shock=parse_dos("<NoSol<Shock>P=1,I=0,V=1,WS=2,[N]=2;");
 check(gas_shock.no_sol && gas_shock.shock && gas_shock.shock_velocity_m_s==2,"NoSol Shock parse");
 reject("<NoSol<Shock>P=1,I=0,V=1,PS=2,WS=2,[N]=2;");
 auto old=parse_dos("<Noion>P=.1,T=1000,[N]=2;");check(!old.shock && old.nozzle_exit_pressures_MPa.empty() && !old.shock_final_pressure_MPa && !old.shock_velocity_m_s,"ordinary changed");
 auto conflict=parse_dos("<Noion>P=.2,T=2000,PA=KP,[N]=2;");
 conflict.nozzle_exit_pressures_MPa.push_back(.1);bool conflict_rejected=false;
 try{(void)execute_dos(conflict,{},nasa_species());}catch(const std::runtime_error& e){conflict_rejected=std::string(e.what()).find("несогласованные условия")!=std::string::npos;}
 check(conflict_rejected,"conflicting direct nozzle representations accepted");
 for(const auto& source:{"<Noion>P=.2,T=2000,[N]=2;","<Noion<Shock>P=.1,I=1,V=.1,WS=100,[N]=2;"}) {
  auto invalid=parse_dos(source);invalid.frozen_nozzle=true;bool rejected=false;
  try{(void)execute_dos(invalid,{},nasa_species());}catch(const std::runtime_error&){rejected=true;}
  check(rejected,"direct API accepted invalid Frex combination");
 }
 auto malformed_fuel=fuel_nozzle;malformed_fuel.values[0]=42;bool malformed_fuel_rejected=false;
 try{(void)execute_dos(malformed_fuel,{},nasa_species());}catch(const std::runtime_error&){malformed_fuel_rejected=true;}
 check(malformed_fuel_rejected,"mismatched direct nozzle fuel points accepted");
 auto crossed_fuel=fuel_nozzle;crossed_fuel.fuel_points[0].elements=crossed_fuel.fuel_points[1].elements;
 bool crossed_rejected=false;try{(void)execute_dos(crossed_fuel,{},nasa_species());}catch(const std::runtime_error&){crossed_rejected=true;}
 check(crossed_rejected,"direct nozzle accepted composition from another ALPHA");
 auto bad_energy=parse_dos("<Noion>P=.2,I=0,PA=.1,FUEL=(H2[-2000]),OX=(O2[1000]),ALPHA=1,2;");
 bad_energy.fuel_points[0].energy_kJ_kg=bad_energy.fuel_points[1].energy_kJ_kg;
 bool bad_energy_rejected=false;try{(void)execute_dos(bad_energy,{},nasa_species());}catch(const std::runtime_error&){bad_energy_rejected=true;}
 check(bad_energy_rejected,"direct nozzle accepted enthalpy from another ALPHA");
 auto crossed_u=parse_dos("<Noion>V=1,U=0,FUEL=(H2[-1000]),OX=(O2[-4000]),ALPHA=1,2;");
 crossed_u.fuel_points[0].energy_kJ_kg=crossed_u.fuel_points[1].energy_kJ_kg;
 bool crossed_u_rejected=false;try{(void)execute_dos(crossed_u,{},nasa_species());}catch(const std::runtime_error&){crossed_u_rejected=true;}
 check(crossed_u_rejected,"direct UV accepted component energy from another ALPHA");
 auto invalid_kind=parse_dos("<Noion>P=.2,T=2000,FOTH=2,[N]=2;");
 invalid_kind.nozzle_ratio_kind=static_cast<DosNozzleRatioKind>(999);bool invalid_kind_rejected=false;
 try{(void)execute_dos(invalid_kind,{},nasa_species());}catch(const std::runtime_error&){invalid_kind_rejected=true;}
 check(invalid_kind_rejected,"invalid direct nozzle ratio kind accepted");
 for(const double invalid:{-1.,std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity()}) {
  auto job=parse_dos("<Noion<Frex>P=.2,T=2000,PA=.1,[N]=2;");job.freeze_temperature_K=invalid;bool rejected=false;
  try{(void)execute_dos(job,{},nasa_species());}catch(const std::runtime_error&){rejected=true;}
  check(rejected,"invalid direct Tfr accepted");
 }
 auto unsupported_tfr=parse_dos("<Noion>P=.2,T=2000,[N]=2;");
 unsupported_tfr.frozen_nozzle=true;unsupported_tfr.freeze_temperature_K=1500;bool unsupported_tfr_rejected=false;
 try{(void)execute_dos(unsupported_tfr,{},nasa_species());}catch(const std::runtime_error&){unsupported_tfr_rejected=true;}
 check(unsupported_tfr_rejected,"direct API accepted Frex Tfr without nozzle");
 auto stray=parse_dos("<Noion>P=.2,T=2000,[N]=2;");stray.shock_final_pressure_MPa=.3;
 bool stray_rejected=false;try{(void)execute_dos(stray,{},nasa_species());}catch(const std::runtime_error& e){stray_rejected=std::string(e.what()).find("PS требует")!=std::string::npos;}
 check(stray_rejected,"direct nozzle API ignored shock pressure without Shock");
 auto invalid_ws=parse_dos("<Noion<Shock>P=.1,I=1,V=.1,WS=100,[N]=2;");
 invalid_ws.shock_velocity_m_s=std::numeric_limits<double>::quiet_NaN();bool nan_rejected=false;
 try{(void)execute_dos(invalid_ws,{},nasa_species());}catch(const std::runtime_error&){nan_rejected=true;}
 check(nan_rejected,"direct shock API accepted NaN WS");
 auto legacy=parse_dos("<Noion>P=.2,T=2000,PA=.1,[N]=2;");legacy.nozzle_conditions_MPa.clear();
 DosOptions options;options.candidates={"N2"};options.t_min=1000;options.t_max=2200;
 check(execute_dos(legacy,options,nasa_species()).status=="complete","legacy numeric nozzle API changed");
 std::cout<<"DOS nozzle and shock parser checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
