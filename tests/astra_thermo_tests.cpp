#include "astra_thermo.hpp"
#include "astra_bas.hpp"
#include "dos_parser.hpp"
#include "dos_report.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <functional>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
using namespace ethermo;
namespace {
void check(bool v,const char* why){if(!v)throw std::runtime_error(why);}
void rejects(const std::function<void()>& f,const std::string& reason){try{f();}catch(const std::exception& e){if(std::string(e.what()).find(reason)!=std::string::npos)return;throw;}throw std::runtime_error("expected rejection: "+reason);}
bool close(double a,double b){return std::abs(a-b)<=1e-10*std::max(1.,std::abs(b));}
void check_astra_transitions() {
    // Artificial fits give H/R = n*T + k, S/R = n*log(T) + c. The real
    // coefficients remain in the user's binary catalog.
    Species phase{};
    phase.name="N2H4O3(c)";
    phase.reference="local_astra_bas_unverified";
    phase.condensed=true;
    phase.intervals={{300,399,{0,0,2,0,0,0,0,10,1}}, {399,500,{0,0,3,0,0,0,0,40,4}}};
    check(astra_transition_boundaries(phase).empty() && thermo_interval_at(phase,399)==&phase.intervals[0] &&
          close(nasa_properties(phase,399.25).cp_J_mol_K,3*gas_constant),
          "same name without verified transition fits must keep standard selection");
    phase.astra_transition_fits=std::make_shared<const std::vector<Interval>>(phase.intervals);
    const double start=std::nextafter(398.f,400.f),resume=std::nextafter(399.f,400.f);
    check(astra_transition_boundaries(phase)==std::vector<double>{start,399,resume,400} &&
          thermo_interval_at(phase,399)==&phase.intervals[1],"ASTRA transition cuts and join ownership");
    const auto blended=[](const Species& row,double t,double join) {
        const auto p=nasa_properties(row,t);
        const double w=(t-join+1.)/2;
        const double h=gas_constant*(2*t+10+w*(t+30));
        const double s=gas_constant*(2*std::log(t)+1+w*(std::log(t)+3));
        check(close(p.h_J_mol,h) && close(p.s_J_mol_K,s) &&
              close(p.cp_J_mol_K,gas_constant*(t+30)/2) &&
              close(p.g_rt,(h-t*s)/(gas_constant*t)),"wrong ASTRA transition properties");
    };
    for(double t:{start,398.999,std::nextafter(399.,398.),resume,399.001,std::nextafter(400.,399.)})
        blended(phase,t,399);
    for(double t:{398.,std::nextafter(start,398.)})
        check(close(nasa_properties(phase,t).cp_J_mol_K,2*gas_constant),"transition started below its lower cut");
    for(double t:{399.,std::nextafter(resume,399.),400.}) {
        const auto p=nasa_properties(phase,t);
        check(close(p.cp_J_mol_K,3*gas_constant) && close(p.h_J_mol,(3*t+40)*gas_constant) &&
              close(p.s_J_mol_K,(3*std::log(t)+4)*gas_constant),"expected the upper fit alone");
    }
    auto clipped=phase;
    clipped.intervals.resize(1);
    clipped.intervals[0].minimum_K=398.5;
    blended(clipped,398.999,399);
    rejects([&]{nasa_properties(clipped,398.25);},"outside data interval");
    rejects([&]{nasa_properties(clipped,399.25);},"outside data interval");
    auto replacement=phase;
    replacement.reference="user_supplied_astra_unverified";
    replacement.intervals[0].astra_row=0;
    check(thermo_interval_at(replacement,399)==&replacement.intervals[0] &&
          close(nasa_properties(replacement,399).cp_J_mol_K,2*gas_constant),
          "an Incomp row at the join must override both source fits");
    blended(replacement,399.5,399);
    check(astra_transition_boundaries(replacement)==std::vector<double>{resume,400},
          "an inactive BAS fit must not introduce false inverse roots");

    // The displayed 357.25 K is already one float above the actual BAS join.
    const double join=std::nextafter(357.25f,0.f);
    phase.intervals[0].maximum_K=phase.intervals[1].minimum_K=join;
    phase.astra_transition_fits=std::make_shared<const std::vector<Interval>>(phase.intervals);
    blended(phase,356.25,join);
    blended(phase,357.25,join);
}
void check_catalog_header_comments() {
    const std::string row = "He,300,2000,40,5,0,0,0,0,0,0;";
    // The catalog directive must not shift errors later on the same line.
    for (const std::string name : {"Inb","Inbibl","In co mp","Inc","In\tbibl","Inb<Inc","Incomp<Inbibl"}) {
        const auto prefix="<Noion<"+name+">VAR=He,T=";
        const auto source=prefix+"?,P=.1,[He]=1;\r\n"+row+"\r\nENDEND";
        rejects([&]{parse_dos(source);},"line 1, column "+std::to_string(prefix.size()+1)+": expected decimal number");
    }
    for (bool overlay : {false,true}) {
        const std::string head = overlay ? "<Noion<Incomp>P=.1,T=1000,[He]=1;" : "<Noion<Inbibl>P=.1,T=1000,[He]=1;";
        const std::string marker = overlay ? "END" : "ENDEND";
        const auto table = "\r\n"+row+"\r\n"+marker;
        const auto control = parse_dos(head+table);
        const std::string wrapped=overlay?"<Noi\non<Inc\r\nomp>":"<Noi\non<Inbi\r\nbl>";
        const auto continued=wrapped+"P=.1,T=1000,[He]=1;"+table;
        const auto parsed=parse_dos(continued);
        check(parsed.source==continued && parsed.astra_user_database==control.astra_user_database &&
              parsed.astra_overlay_database==control.astra_overlay_database && parsed.elements==control.elements &&
              dos_record_terminator(continued)==dos_record_terminator(head),"continued private catalog selector");
        for(const std::string newline:{"\n","\r","\r\n"}) {
            const std::string selector=overlay?"Incomp":"Inbibl";
            const auto body="P=.1,T=1000,[He]=1;"+table;
            const auto split="<Ion< \t"+newline+selector+"<"+newline+"Noion>"+body;
            const auto neutral=parse_dos(split);
            check(!neutral.ionized && neutral.source==split && neutral.warnings==control.warnings &&
                  dos_record_terminator(split)==dos_record_terminator(head),
                  "line break after '<' must preserve the catalog and final Noion");
            if(overlay)
                check(parse_dos("<Noion<Incomp<"+newline+"Ion>"+body).ionized,
                      "line break after '<' must preserve the final Ion");
        }
        rejects([&]{parse_dos(wrapped+"P=.1,T=?,[He]=1;"+table);},
                overlay?"line 3, column 12:":"line 3, column 11:");
        rejects([&]{parse_dos("<Noion<In\r\nbibl>P=.1,T=1000,[He]=1;"+table);},"directive abbreviation");
        for (const auto& comment : {" комментарий;", " проба, серия 2;", " замер P=0.1",
                                    " sample, series 2;", " reading P=0.1", " примечание; конец;",
                                    " # проба", " (серия 2)", "10:30", "OK", "endurance"}) {
            const auto source = head+comment+table;
            const auto annotated = parse_dos(source+"\r\nвторое задание");
            check(annotated.source == source && annotated.warnings.size() == control.warnings.size()+2,
                  "header annotation and ignored text after the marker must be reported independently");
            check(annotated.astra_user_species->size() == 1 && annotated.astra_overlay_database == overlay &&
                  annotated.astra_user_species->front().intervals.front().coefficients ==
                  control.astra_user_species->front().intervals.front().coefficients, "wrong annotated catalog");
        }
        const auto split = parse_dos(head+"He\n"+row.substr(2)+"\n"+marker);
        check(split.warnings == control.warnings && split.astra_user_species->front().name == "He",
              "compact formula continuing on the next line must remain data");
        for (const auto& damaged : {"He,300,ошибка;", "He,x;", "unknown,300,xx;", "P=.2,T=1500;", "He;", "END;"})
            rejects([&]{parse_dos(head+damaged+table);},overlay ? "Incomp: запись 1" : "Inbibl: запись 1");
        rejects([&]{parse_dos(head+" помета\r\n"+marker);},"count");
        rejects([&]{parse_dos(head+"\r\nпомета;"+table);},"fields");
    }
}
void check_catalog_directives() {
    const std::string body="P=.1,T=1000,[H]=1;\nH,300,6000,45,5,0,0,0,0,0,0;\n";
    for(const auto& [head,incomp]:std::vector<std::pair<std::string,bool>>{
            {"<Noion<Inbibl>",false},{"<Inb<Noion>",false},{"<Noion<Incomp>",true},
            {"<Noion<Incomp<Inbibl>",true},{"<Noion<Inbibl<Incomp>",true},
            {"<Inb<Noion<Inc>",true},{"<In co mp>\r\n<Noion<\nInb\nibl>",true}}) {
        for(const std::string end:{"END","ENDEND"}) {
            const auto text=head+body+end;
            const bool overlay=incomp && end=="END";
            check(dos_record_terminator(head)==AstraRecordTerminator::end &&
                  extract_dos_report_input("Исходные данные\n"+text+"\n")==text,
                  "catalog directives must accept both report markers");
            const auto job=parse_dos(text);
            check(job.source==text && job.astra_overlay_database==overlay &&
                  job.astra_user_database!=overlay && !job.ionized,
                  "only Incomp with END may select a supplement");
            const auto report=execute_dos(job,{},nasa_species());
            const auto& point=report.points.at(0);
            check(point.error.empty() && point.output &&
                  (std::find(point.candidates.begin(),point.candidates.end(),"H2")!=point.candidates.end())==overlay,
                  "only Incomp with END may add molecular hydrogen to the supplied H table");
        }
    }
    for(const std::string head:{"<Noion<Incomp<Inc>","<Noion<Inbibl><In b>",
            "<Inb<Inc<Noion<INB>","<Incomp<Inbibl<Inc\r\nomp>"}) {
        const auto text=head+body+"ENDEND";
        rejects([&]{parse_dos(text);},"Уберите повтор");
        rejects([&]{extract_dos_report_input("Исходные данные\n"+text+"\n");},"Уберите повтор");
    }
}
void check_condensed_entropy() {
    const std::string table=",(50%C),(50%Ar);\r\n"
        "C,300,6000,40,5,0,0,0,0,0,1000;\r\n"
        "K*C,300,6000,52,5,0,0,0,0,0,1000;\r\n"
        "Ar,300,6000,50,5,0,0,0,0,0,0;\r\n";
    for(bool overlay:{false,true})for(bool volume:{false,true}) {
        const std::string prefix=overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
        const auto inputs=volume ? "V=1,S=10.1972,10.8019,11.3273" : "P=.1,S=10.2016,10.8674,11.4461";
        const auto job=parse_dos(prefix+inputs+table+(overlay?"END":"ENDEND"));
        DosOptions opts;opts.t_min=500;opts.t_max=3500;
        const auto result=execute_dos(job,opts,nasa_species());
        check(result.points.size()==3 && result.status=="partial","unexpected private entropy series");
        const double expected[]={1000,1800,3000};
        for(size_t i=0;i<result.points.size();++i) {
            const auto& point=result.points[i];
            check(volume ? bool(point.vs_result) : bool(point.ps_result),"private entropy search failed");
            const auto& state=volume ? point.vs_result->tv_result : point.ps_result->tp_result;
            check(std::abs(state.temperature_K-expected[i])<1.,"private entropy temperature");
            check(state.gas_only_condensed_volume_ignored==volume,"private volume approximation");
            check(std::any_of(state.amounts.begin(),state.amounts.end(),[](const auto& a){
                return a.name=="C(c)" && a.condensed && a.moles>41.;
            }),"private entropy calculation omitted carbon phase");
            const double target=volume ? point.vs_result->target_entropy_J_per_K : point.ps_result->target_entropy_J_per_K;
            check(std::abs(state.properties.entropy_J_per_K-target)<.0002,"private entropy residual");
        }
        if(volume) {
            check(dos_json(result).find("gas_only_condensed_volume_ignored")!=std::string::npos,"missing V,S volume flag");
            check(dos_report(result).find("Заданный объём относится к газу")!=std::string::npos,"missing V,S volume warning");
        }
    }
}
void check_private_table_fields() {
    const std::string fields=",300,6000,45.5,5,0,0,0,0,0,1000;";
    const auto helium=parse_astra_thermo_records("He"+fields+"ENDEND").front();
    for(const std::string source:{"Inbibl","Incomp"})for(const std::string end:{"ENDEND","END"}) {
        const auto first="<Noion<"+source+">P=.1,T=1000,[He]=1;\r\nHe,300,\r\n6000,40,5,0,0,0,0,0,0;\r\n";
        const auto check_second=[&](const std::string& row,const std::string& reason) {
            rejects([&]{parse_dos(first+row+"\r\n"+end);},source+": запись 2 — "+reason);
        };
        check_second("H\r\ne2"+fields,"запишите название вещества");
        check_second("He2,300,6000,40,5,0,0,0,0,0,?;","invalid numeric field");
        check_second("He2,300,6000,40;","expected formula and ten numeric fields");
        check_second("He2,300,6000,40,5,1e308,0,0,0,0,0;","coefficient conversion overflow");
    }
    for (bool overlay : {false,true}) {
        const std::string mode=overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
        const std::string end=overlay ? "\r\nEND" : "\r\nENDEND";
        const auto head=mode+"P=.1,T=1000,(50%C),(50%Ar);";
        const auto job=parse_dos(head+"K * C"+fields+"\r\nC"+fields+"Ar"+fields+end);
        const auto& rows=*job.astra_user_species;
        const auto groups=group_astra_records(rows,overlay);
        check(groups.size()==3 && !groups.front().original && job.astra_overlay_database==overlay,
              "K* must create a separate condensed phase alongside its gas");
        const auto& solid=find_species(rows,"C(c)");
        const auto& gas=find_species(rows,"C");
        check(solid.condensed && !gas.condensed && solid.atoms==gas.atoms && !solid.charge &&
              solid.reference=="user_supplied_astra_unverified","invalid K* phase or source");
        check(close(nasa_properties(gas,1000).s_J_mol_K-nasa_properties(solid,1000).s_J_mol_K,
                    gas_constant*std::log(101325./100000.)),"gas pressure correction applied to K*");
        const auto spaced=parse_dos(mode+"P=.1,T=1000,[He]=1;H e,3 00,60\r\n00,4 5 .\r\n5,5,0,0,0,0,0,1000;"+end);
        const auto& row=spaced.astra_user_species->at(0);
        check(row.name=="He" && row.intervals[0].minimum_K==300 && row.intervals[0].maximum_K==6000 &&
              row.intervals[0].coefficients==helium.intervals[0].coefficients,"spaces or wrapped numbers changed a fit");
        rejects([&]{parse_dos(head+"H\r\ne"+fields+"\r\nC"+fields+"Ar"+fields+end);},"в одной строке");
        for (const auto* invalid : {"C(c)","K*C(c)","K*","+0*C","K*+1*C","+1*K*C"})
            rejects([&]{parse_dos(head+invalid+fields+"\r\nC"+fields+"Ar"+fields+end);},"formula");
    }
    const auto salt=parse_astra_thermo_records("k*NaCl"+fields+"ENDEND").front();
    check(salt.name=="NaCl(c)" && salt.condensed && salt.atoms==astra_formula_atoms("NaCl"),
          "lowercase k* or multi-element formula lost");
    auto invalid=helium;
    invalid.condensed=true;
    rejects([&]{validate_astra_user_species({invalid});},"unsupported");

    const auto ions=parse_astra_thermo_records("+2*Ar"+fields+"-1*Ar"+fields+"ЭЛ.ГAЗ"+fields+"ENDEND");
    const auto lower_a=parse_astra_thermo_records("+1 * Ar"+fields+"ЭЛ.ГaЗ"+fields+"ENDEND");
    check(find_species(lower_a,"e-").charge==-1,"lowercase Latin a in the electron record");
    for(const std::string alias:{"e-","эл.гaз","эл.газ","ЭЛ.ГАЗ","Эл.ГAз"})
        rejects([&]{parse_astra_thermo_records("+1*Ar"+fields+alias+fields+"ENDEND");},"ЭЛ.ГAЗ");
    for(const std::string field:{"+1*\nAr","+1\r\n*Ar"})
        rejects([&]{parse_astra_thermo_records(field+fields+"ENDEND");},"в одной строке");
    for(const std::string constraint:{"FIX=ЭЛ.ГAЗ-.01","DEL=эл.гaз"})
        rejects([&]{parse_dos("<Ion>P=.1,T=3000,[Ar]=1,"+constraint+";");},"e- или эл.газ");
    const auto& cation=find_species(ions,"Ar+2");
    const auto& electron=find_species(ions,"e-");
    check(cation.charge==2 && cation.atoms==astra_formula_atoms("Ar") &&
          find_species(ions,"Ar-").charge==-1 && electron.charge==-1 && electron.atoms==ElementVector{},
          "incorrect charge or formula in a private table");
    check(!find_astra_overlay_species_with_checkpoint(cation,{}),"Ar+2 must not replace Ar+");
    check(resolve_astra_overlay_species(electron).name=="e-","electron replacement lost");
    validate_astra_overlay(ions);
    invalid=cation;
    invalid.charge=1;
    rejects([&]{validate_astra_user_species({invalid});},"charge");
    invalid=electron;
    invalid.atoms=helium.atoms;
    rejects([&]{validate_astra_user_species({invalid});},"atoms");
    for (const auto* bad : {"+*Ar","--1*Ar","-0*Ar","+999999999999999*Ar","+1*Ar-"})
        rejects([&]{parse_astra_thermo_records(bad+fields+"ENDEND");},"Inbibl");
    const auto argon="<Inbibl>P=.1,T=1000,[Ar]=1;Ar"+fields;
    auto charged_fix=parse_dos("<Ion<Inbibl>P=.1,T=1000,[Ar]=1,FIX=+1*Ar-.1;Ar"+fields+
                               "+1*Ar"+fields+"ЭЛ.ГAЗ"+fields+"ENDEND");
    const auto fixed_report=execute_dos(charged_fix,{},nasa_species());
    check(fixed_report.points.size()==1 && fixed_report.points.front().output.has_value(),"Inbibl cation FIX");
    charged_fix.ionized=false;
    rejects([&]{execute_dos(charged_fix,{},nasa_species());},"Inbibl");
    const auto implicit=parse_dos(argon+"+1*Ar"+fields+"ENDEND");
    const auto auto_ion=execute_dos(implicit,{},nasa_species());
    check(auto_ion.implicit_astra_electron && auto_ion.points.at(0).output &&
          implicit.astra_user_species->size()==2,"automatic electron must be independent of input rows");
    std::string limit=argon;
    for(int i=1;i<128;++i)limit+="+1*Ar"+fields;
    const auto full=parse_dos(limit+"ENDEND");
    const auto at_limit=execute_dos(full,{},nasa_species());
    check(at_limit.implicit_astra_electron && at_limit.points.at(0).output &&
          full.astra_user_species->size()==128,"automatic electron displaced a private row");
    rejects([&]{parse_dos(argon+"-1*Ar"+fields+"ЭЛ.ГAЗ"+fields+"ENDEND");},"положительный");
}
void check_padded_condensed_intervals() {
    const std::string low=",300,1000,60,7,0,0,0,0,0,0;";
    const std::string high=",1000,1200,60,8,0,0,0,0,0,0;";
    for (bool overlay : {false,true}) {
        const std::string mode=overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
        const auto head=mode+"P=.1,T=1000,[C]=1;C,300,1200,40,5,0,0,0,0,0,0;";
        const auto end=overlay ? "END" : "ENDEND";
        for (const std::string alias : {"K*C01","K*C001"}) {
            for (bool reverse : {false,true}) {
                const auto phases=reverse ? alias+high+"K*C"+low : "K*C"+low+alias+high;
                const auto job=parse_dos(head+phases+end);
                const auto& rows=*job.astra_user_species;
                const auto groups=group_astra_records(rows,overlay);
                check(groups.size()==2 && groups[0].rows.size()==1 && groups[1].rows.size()==2 &&
                      groups[1].name==rows[1].name && !groups[1].original,
                      "padded carbon intervals must share one phase separate from the gas");
                const auto inverse=astra_inverse_species(rows,groups[1],overlay,300,1200);
                const auto probe=[&](double t,unsigned expected) {
                    const auto direct=select_astra_records(rows,t,overlay);
                    const auto* fit=thermo_interval_at(inverse,t);
                    check(direct.at(1).active_row==expected && fit && fit->astra_row==expected,
                          "wrong padded condensate interval in direct or inverse calculation");
                };
                probe(900,reverse ? 2 : 1);
                probe(1000,2); // The last source row wins at a common condensate endpoint.
                probe(1100,reverse ? 1 : 2);
            }
            rejects([&]{parse_dos(head+"K*C"+low+alias+low+end);},"duplicate");
        }
        const auto compounds=parse_astra_thermo_records("K*CoC1O"+low+"K*Co01C01O01"+high+
                                                        "K*C01O01Co"+high+"K*CoC02O"+high+"ENDEND");
        const auto groups=group_astra_records(compounds,overlay);
        check(groups.size()==3 && groups.front().rows==std::vector<std::size_t>{0,1},
              "padded condensates must retain element order and atom counts");
    }
}
void check_private_condensed_intervals() {
    struct Probe { double t; unsigned row; };
    const auto below=[](double t){return std::nextafter(t,0.);};
    const auto above=[](double t){return std::nextafter(t,t+1.);};
    const auto solid=[](const std::string& prefix,const std::string& bounds_and_f1) {
        return prefix+"*Ar,"+bounds_and_f1+",5,0,0,0,0,0,1000;\r\n";
    };
    for (bool overlay : {false,true}) {
        const std::string mode=overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
        const auto head=mode+"P=.1,T=1000,(80%Ar),(20%He);\r\n"
            "Ar,300,6000,40,5,0,0,0,0,0,1000;\r\nHe,300,6000,50,5,0,0,0,0,0,0;\r\n";
        const auto end=overlay ? "END" : "ENDEND";
        const auto verify=[&](const std::string& phases,std::initializer_list<Probe> probes) {
            const auto job=parse_dos(head+phases+end);
            const auto& rows=*job.astra_user_species;
            const auto groups=group_astra_records(rows,overlay);
            check(job.astra_overlay_database==overlay && groups.size()==3 && !groups.back().original &&
                  groups.back().rows.size()==rows.size()-2,"condensate labels must share one separate phase");
            const auto inverse=astra_inverse_species(rows,groups.back(),overlay,300,6000);
            check(inverse.name=="Ar(c)" && inverse.condensed && !inverse.charge &&
                  inverse.atoms==rows.front().atoms && !rows.front().condensed,"invalid neutral argon phase");
            for (const auto& probe:probes) {
                const auto direct=select_astra_records(rows,probe.t,overlay);
                check(direct.back().active_row==probe.row,"wrong direct condensed source row");
                const auto* fit=thermo_interval_at(inverse,probe.t);
                check(fit && fit->astra_row==probe.row,"wrong inverse condensed source row");
                const auto expected=nasa_properties(rows.at(probe.row),probe.t);
                const auto actual=nasa_properties(inverse,probe.t);
                check(close(actual.s_J_mol_K,expected.s_J_mol_K) && close(actual.g_rt,expected.g_rt) &&
                      close(actual.h_J_mol,expected.h_J_mol),"condensed phase properties differ from source row");
            }
        };
        for (const auto* prefix:{"K","0","1","2","01","10"})
            verify(solid(prefix,"300,6000,52"),{{300,2},{1000,2},{6000,2}});
        rejects([&]{parse_dos(head+solid("К","300,6000,52")+end);},"Кириллическая буква «К»");
        rejects([&]{parse_dos(head+solid("К","300,6000,52")+end);},"латинскую «K»");

        // DOS uses the first strict interior fit, or the last matching endpoint
        // when no interior fit covers T. Row numbers include the two gas rows.
        for (const auto* second:{"K","2"}) {
            const auto low=solid("1","300,1500,48"), high=solid(second,"1500,6000,52");
            verify(low+high,{{below(1500),2},{1500,3},{above(1500),3}});
            verify(high+low,{{below(1500),3},{1500,3},{above(1500),2}});
            verify(solid("1","300,6000,48")+solid(second,"300,6000,52"),
                   {{300,3},{above(300),2},{1000,2},{below(6000),2},{6000,3}});
        }
        const auto outer=solid("K","300,6000,52"), inner=solid("K","1000,2000,48");
        verify(inner+outer,{{below(1000),3},{1000,3},{above(1000),2},
                            {below(2000),2},{2000,3},{above(2000),3}});
        verify(outer+inner,{{300,2},{1000,2},{1500,2},{2000,2},{6000,2}});
        verify(solid("K","1500,6000,52")+solid("K","300,2000,48"),
               {{below(1500),3},{1500,3},{above(1500),2},{below(2000),2},{2000,2},{above(2000),2}});
        verify(solid("K","300,6000,48")+solid("K","300,6000,50")+outer,
               {{300,4},{above(300),2},{below(6000),2},{6000,4}});

        // Only the exact endpoint uses the second polynomial. Incomp
        // extrapolates the first one below 1500 K, so the endpoint must
        // remain visible even when both open intervals have the same fit.
        const auto table=head.substr(head.find(",(80%Ar)"))+
            solid("1","1500,6000,48")+solid("K","1500,6000,52")+end;
        DosOptions opts;
        opts.t_min=1490;
        opts.t_max=1510;
        for(bool volume:{false,true}) {
            const auto target=volume ? "V=1,S=12.74193262042931" : "P=.1,S=13.503076967270252";
            const auto result=execute_dos(parse_dos(mode+target+table),opts,nasa_species());
            const auto& point=result.points.at(0);
            const auto& state=volume ? point.vs_result.value().tv_result : point.ps_result.value().tp_result;
            check(state.temperature_K==1500,"missed isolated endpoint root");
            const auto check_active=[](const auto& rows) {
                return rows.size()==4 && !rows[2].active && rows[3].active && rows[3].species=="Ar(c)";
            };
            check(overlay ? check_active(point.astra_overlays) : check_active(point.astra_intervals),
                  "inverse report selected the wrong condensate row");
        }
    }
}
void check_series_api() {
    const std::string records = "He,300,1200,40,5,0,0,0,0,0,0;";
    for (bool overlay : {false, true}) {
        const std::string mode = overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
        auto job = parse_dos(mode + "P=.1,T=400,800,[He]=1;" + records + (overlay ? "END" : "ENDEND"));
        check(job.axis == "T" && job.values == std::vector<double>{400, 800}, "incorrect temperature axis");
        auto editable = std::make_shared<std::vector<Species>>(*job.astra_user_species);
        job.astra_user_species = editable;
        const auto result = execute_dos(job, {}, nasa_species());
        check(result.points.size() == 2 && result.points[0].output && result.points[1].output,
              "temperature list results missing");
        (*editable)[0].intervals[0].maximum_K = 1300;
        check(result.job.astra_user_species->at(0).intervals[0].maximum_K == 1200, "series snapshot was aliased");

        auto cancelled = std::make_shared<CancellationState>();
        cancelled->cancel();
        try {
            (void)execute_dos(job, {}, nasa_species(), {solve, solve_hp}, cancelled);
            throw std::runtime_error("cancelled series executed");
        } catch (const CalculationCancelled& e) {
            check(e.reason() == CalculationCancelled::Reason::cancelled, "wrong stop reason");
        }

        auto invalid = job;
        invalid.values.back() = std::numeric_limits<double>::quiet_NaN();
        rejects([&]{execute_dos(invalid, {}, nasa_species());}, "coordinate");
        invalid = job;
        invalid.axis2 = "T";
        invalid.values2 = {500, 700};
        rejects([&]{execute_dos(invalid, {}, nasa_species());}, "axes");
        invalid.axis2 = "P";
        invalid.values2.assign(129, .1); // 2 temperatures x 129 pressures
        rejects([&]{execute_dos(invalid, {}, nasa_species());}, "too many");
        invalid = job;
        invalid.axis.clear();
        rejects([&]{execute_dos(invalid, {}, nasa_species());}, "axis");
        invalid = job;
        invalid.axis = "P";
        invalid.values.back() = 1e308; // finite MPa, unrepresentable in Pa
        rejects([&]{execute_dos(invalid, {}, nasa_species());}, "coordinate");
    }
}
void check_inverse_catalog_intervals() {
    const auto nested=parse_astra_thermo_records(
        "He,900,1400,40,7,0,0,0,0,0,1000;"
        "Ar,300,3000,40,6,0,0,0,0,0,0;"
        "He,300,3000,40,5,0,0,0,0,0,0;"
        "He,1000,1200,40,9,0,0,0,0,0,0;ENDEND");
    const auto group=group_astra_records(nested,false).front();
    const auto he=astra_inverse_species(nested,group,false,1000,1300);
    check(he.name=="He" && he.intervals.size()==3 && he.intervals.front().minimum_K==300 &&
          he.intervals.back().maximum_K==3000,"hidden fit split a polynomial or inverse bounds clipped the catalog");
    check(he.intervals[0].maximum_K==900 && he.intervals[1].minimum_K==900 &&
          he.intervals[1].maximum_K==1400 && he.intervals[2].minimum_K==1400,"wrong clipped interval order");
    const auto verify=[&](double t,unsigned row) {
        const auto* fit=thermo_interval_at(he,t);
        const auto p=nasa_properties(he,t), expected=nasa_properties(nested.at(row),t);
        check(fit && fit->astra_row==row && close(p.cp_J_mol_K,expected.cp_J_mol_K) &&
              close(p.h_J_mol,expected.h_J_mol) && close(p.s_J_mol_K,expected.s_J_mol_K),
              "inverse search lost first covering row at an overlap");
    };
    verify(std::nextafter(900.,0.),2);
    verify(900,0);
    verify(1100,0);
    verify(1400,0);
    verify(std::nextafter(1400.,2000.),2);
    check(crosses_thermo_boundary(he,900,300,900) && !crosses_thermo_boundary(he,900,900,1400) &&
          !crosses_thermo_boundary(he,1400,900,1400) && crosses_thermo_boundary(he,1400,1400,3000),
          "inverse continuity check ignored endpoint ownership");
    rejects([&]{astra_inverse_species(nested,group,false,300,2000,[]{throw std::runtime_error("stop inverse");});},
            "stop inverse");

    // At 1000 K the pinned catalog owns the right interval. The replacement
    // owns both of its endpoints, even when it begins after the search bracket.
    const auto replacement=parse_astra_thermo_records("h2,1400,1900,60,8,0,0,0,0,0,2000;END",AstraRecordTerminator::end);
    const auto h2=astra_inverse_species(replacement,group_astra_records(replacement,true).front(),true,500,1300);
    const auto& original=find_species(nasa_species(),"H2");
    check(h2.name=="H2" && h2.atoms==original.atoms && h2.intervals.front().minimum_K==original.intervals.front().minimum_K &&
          h2.intervals.back().maximum_K==original.intervals.back().maximum_K,"Incomp lost canonical name or NASA domain");
    for (double t : {std::nextafter(1000.,0.),1000.,std::nextafter(1400.,0.),std::nextafter(1900.,2000.)}) {
        const auto* active=thermo_interval_at(h2,t);
        check(active && active->coefficients==thermo_interval_at(original,t)->coefficients,
              "Incomp replacement changed the pinned NASA interval outside its bounds");
    }
    for (double t : {1400.,1900.})
        check(close(nasa_properties(h2,t).cp_J_mol_K,8*4.184),"NASA shadowed an exact Incomp endpoint");

    const auto added=parse_astra_thermo_records(
        "H3,600,900,40,5,0,0,0,0,0,0;H3,600,1000,40,6,0,0,0,0,0,0;"
        "H3,1800,2200,40,7,0,0,0,0,0,0;H3,1700,2200,40,8,0,0,0,0,0,0;END",AstraRecordTerminator::end);
    for (bool overlay : {false,true}) {
        const auto h3=astra_inverse_species(added,group_astra_records(added,overlay).front(),overlay,400,2600);
        check(!thermo_interval_at(h3,1200) && !thermo_interval_at(h3,399) && !thermo_interval_at(h3,2601) &&
              close(nasa_properties(h3,1000).cp_J_mol_K,6*4.184) && close(nasa_properties(h3,1700).cp_J_mol_K,8*4.184),
              "new species bridged an internal gap or lost an endpoint");
        if (overlay)
            check(close(nasa_properties(h3,400).cp_J_mol_K,5*4.184) && close(nasa_properties(h3,2600).cp_J_mol_K,7*4.184),
                  "Incomp must extend the first row at tied exterior bounds");
        else check(!thermo_interval_at(h3,400) && !thermo_interval_at(h3,2600),"Inbibl unexpectedly extrapolated");
    }
    check(added.front().intervals.front().minimum_K==600 && added[2].intervals.front().maximum_K==2200,
          "inverse search modified original user rows");
}
void check_halide_exchange_traces(const std::string& halogen) {
    // Artificial fits. HX and NaOH dominate the separate element balances
    // but cancel exactly in Na - X + H - 2O, leaving 2 H2 - 4 O2.
    const auto salt="Na"+halogen,acid="H1"+halogen;
    const auto run=[&](const std::string& mix,const std::string& extra) {
        const auto job=parse_dos(
            "<Noion<Inbibl>P=.1,T=1000,(10%"+salt+"),"+mix+";\n"+extra+
            "H2O,300,2000,12,5,0,0,0,0,0,0;\nK*"+salt+",300,2000,12,5,0,0,0,0,0,0;\n"+
            acid+",300,2000,12,5,0,0,0,0,0,20000;\nNaO1H,300,2000,12,5,0,0,0,0,0,20000;\n"
            "H2,300,2000,12,5,0,0,0,0,0,60000;\nO2,300,2000,12,5,0,0,0,0,0,60000;\nENDEND");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& point=report.points.at(0);
        check(point.error.empty() && point.output && point.output->snapshot,"halide exchange failed");
        const auto& state=std::get<SingleSnapshot>(point.output->snapshot->result).tp_result.value();
        std::map<std::string,double> n;
        for(const auto& a:state.amounts)n[a.name]=a.moles;
        const auto inventory=job.elements[*element_index(halogen)];
        const double vapor=n.count(salt)?n.at(salt):0;
        const double solid=n.count(salt+"(c)")?n.at(salt+"(c)"):0;
        check(state.max_kkt_residual<=1e-8 && solid+vapor>.99*inventory &&
              close(solid+vapor+n.at(acid),inventory) && n.at("H2O")>40 &&
              n.at(acid)>1e-4 && close(n.at(acid),n.at("NaO1H")),"wrong halide equilibrium");
        check(n.at("H2")>0 && n.at("H2")<1e-10 && n.at("O2")>0 &&
              std::abs(std::log(n.at("H2")/(2*n.at("O2"))))<1e-8,"unbalanced H2 and O2 traces");
        return n;
    };
    const auto pure=run("(90%H2O)","");
    check(pure.at(acid)>1e-3 && pure.at(salt+"(c)")>0,"missing bulk salt");
    const auto inert=run("(86.0052%H2O),(3.9948%Ar),FIX=Ar-1","Ar,300,2000,12,5,0,0,0,0,0,0;\n");
    check(inert.at("Ar")==1,"inert FIX changed");
    const auto row=salt+",300,2000,12,5,0,0,0,0,0,0;\n";
    const auto fixed=run("(90%H2O),FIX=K*"+salt+"-.1",row);
    check(fixed.at(salt+"(c)")==.1 && fixed.at(salt)>0,"salt FIX changed");
    const auto excluded=run("(90%H2O),DEL=K*"+salt,row);
    check(!excluded.count(salt+"(c)") && excluded.at(salt)>0,"salt DEL changed");
}

void check_mixed_salt_exchange() {
    // All metal hydroxides and hydrogen halides cancel in the combined
    // balance. Check the surviving traces without an installed catalog.
    for(bool shared:{true,false}) {
        const std::string halogen=shared?"Cl":"F";
        const std::string feed=shared?"[Cl]=2":"[Cl]=1,[F]=1";
        const std::string extra=shared?"":"H1F,300,2000,12,5,0,0,0,0,0,20000;\n";
        const auto job=parse_dos(
            "<Noion<Inbibl>P=.1,T=1000,[Na]=1,[K]=1,"+feed+",[H]=50,[O]=25;\n"
            "H2O,300,2000,12,5,0,0,0,0,0,0;\nK*Na"+halogen+",300,2000,12,5,0,0,0,0,0,0;\n"
            "K*K1Cl,300,2000,12,5,0,0,0,0,0,0;\nK1O1H,300,2000,12,5,0,0,0,0,0,20000;\n"
            "H1Cl,300,2000,12,5,0,0,0,0,0,20000;\nNaO1H,300,2000,12,5,0,0,0,0,0,20000;\n"+
            extra+"H2,300,2000,12,5,0,0,0,0,0,60000;\nO2,300,2000,12,5,0,0,0,0,0,60000;\nENDEND");
        const auto report=execute_dos(job,{},nasa_species());
        const auto& p=report.points.at(0);
        check(p.error.empty() && p.output && p.output->snapshot,"two-salt equilibrium failed");
        const auto& state=std::get<SingleSnapshot>(p.output->snapshot->result).tp_result.value();
        std::map<std::string,double> n;
        for(const auto& a:state.amounts)n[a.name]=a.moles;
        check(n.at("Na"+halogen+"(c)")>1 && n.at("K1Cl(c)")>1 &&
              n.at("H1Cl")>1e-3 && (shared || n.at("H1F")>1e-3),"missing mixed salt products");
        check(n.at("H2")>0 && n.at("H2")<1e-10 && n.at("O2")>0 &&
              std::abs(std::log(n.at("H2")/(2*n.at("O2"))))<1e-8,"mixed salt exchange lost traces");
    }
}

void check_vt_catalog_states() {
    // Artificial constant-Cp helium fits: a discontinuity makes wrong row selection observable.
    const std::string lower = "He,300,1000,40,5,0,0,0,0,0,1000;";
    const std::string upper = "He,1000,2000,55,8,0,0,0,0,0,3000;";
    const auto state = [](const DosPoint& point) -> const Result& {
        if (!point.error.empty()) throw std::runtime_error("VT catalog point failed: "+point.error);
        check(point.output && point.output->snapshot, "VT catalog result snapshot missing");
        const auto* single = std::get_if<SingleSnapshot>(&point.output->snapshot->result);
        check(single && single->tp_result, "VT catalog equilibrium result missing");
        return *single->tp_result;
    };
    const double helium_moles=1000. / *atomic_mass_g_mol(*element_index("He"));
    const auto verify_properties = [helium_moles](const Result& value, double volume, double temperature, bool high) {
        const double cp = high ? 8.0 : 5.0, hf = high ? 3000.0 : 1000.0, f1 = high ? 55.0 : 40.0;
        check(value.amounts.size()==1 && value.amounts[0].name=="He" &&
              close(value.amounts[0].moles,helium_moles) && !value.amounts[0].condensed, "VT helium balance");
        check(close(value.temperature_K,temperature) && close(value.pressure_Pa,helium_moles*gas_constant*temperature/volume) &&
              close(value.properties.ideal_gas_volume_m3,volume), "VT helium equation of state");
        check(close(value.properties.frozen_heat_capacity_J_per_K,helium_moles*cp*4.184) &&
              close(value.properties.enthalpy_J,helium_moles*(cp*temperature+hf)*4.184), "VT selected the wrong source heat capacity or enthalpy");
        // Evaluate directly in the source convention, p0=1 atm, independently of NASA conversion.
        const double entropy=helium_moles*((f1+cp*(std::log(temperature/10000.)+1))*4.184-
                             gas_constant*std::log(value.pressure_Pa/101325.));
        check(close(value.properties.entropy_J_per_K,entropy) &&
              close(value.properties.gibbs_energy_J,value.properties.enthalpy_J-temperature*entropy),
              "VT source entropy or standard-pressure conversion lost");
    };
    for (bool overlay : {false,true}) {
        const std::string mode=overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
        const std::string marker=overlay ? "END" : "ENDEND";
        const auto source=mode+"V=.5,T=1000,[He]=1;"+lower+upper+marker;
        const auto job=parse_dos(source);
        check(job.tv && job.pressure_MPa==0 && job.volume_m3_kg==.5 && supports_astra_thermo_state(job),
              "VT source must specify positive V and no input pressure");
        const auto result=execute_dos(job,{},nasa_species());
        check(result.status=="partial" && result.job.source==source && result.job.astra_user_species &&
              result.thermodynamic_data.kind==(overlay ? "mixed_pinned_nasa_astra_unverified" : "user_supplied_astra_unverified"),
              "VT catalog source or partial status lost");
        verify_properties(state(result.points.at(0)),.5,1000,false);
        const auto reversed=execute_dos(parse_dos(mode+"V=.5,T=1000,[He]=1;"+upper+lower+marker),{},nasa_species());
        verify_properties(state(reversed.points.at(0)),.5,1000,true);
        const auto technical=parse_dos((overlay ? "<Noion<Incomp<InTE>" : "<Noion<Inbibl<InTE>")+
                                      std::string("V=.5,T=1000,[He]=1;")+lower+upper+marker);
        verify_properties(state(execute_dos(technical,{},nasa_species()).points.at(0)),.5,1000,false);

        for (bool temperature_first : {false,true}) {
            const auto grid=parse_dos(mode+(temperature_first ? "T=900,1000,1100,V=.5,1," : "V=.5,1,T=900,1000,1100,")+
                                      "[He]=1;"+lower+upper+marker);
            const auto series=execute_dos(grid,{},nasa_species());
            check(series.points.size()==6, "VT catalog Cartesian series lost points");
            for (std::size_t i=0;i<series.points.size();++i) {
                const double temperature=900+100*static_cast<double>(temperature_first ? i/2 : i%3);
                const double volume=(temperature_first ? i%2 : i/3)==0 ? .5 : 1.;
                const auto& point=series.points[i];
                const auto& tv=state(point);
                verify_properties(tv,volume,temperature,temperature>1000);
                if (overlay) check(point.astra_overlays.size()==2 &&
                    point.astra_overlays[0].active==(temperature<=1000) &&
                    point.astra_overlays[1].active==(temperature>1000), "VT point overlay selection lost");
                else check(point.astra_intervals.size()==2 &&
                    point.astra_intervals[0].active==(temperature<=1000) &&
                    point.astra_intervals[1].active==(temperature>1000), "VT point source interval selection lost");
                auto pt=parse_dos(mode+"P=.1,T=1000,[He]=1;"+lower+upper+marker);
                pt.pressure_MPa=tv.pressure_Pa/1e6;
                pt.temperature_K=temperature;
                const auto counterpart=execute_dos(pt,{},nasa_species());
                const auto& matched=state(counterpart.points.at(0));
                check(close(matched.pressure_Pa,tv.pressure_Pa) &&
                      close(matched.properties.ideal_gas_volume_m3,volume) &&
                      close(matched.properties.enthalpy_J,tv.properties.enthalpy_J) &&
                      close(matched.properties.entropy_J_per_K,tv.properties.entropy_J_per_K) &&
                      close(matched.properties.frozen_heat_capacity_J_per_K,tv.properties.frozen_heat_capacity_J_per_K),
                      "PT at recovered pressure disagrees with VT external thermodynamics");
            }
            for (double invalid_volume : {0.,-.5,std::numeric_limits<double>::quiet_NaN(),
                                          std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()}) {
                auto invalid=grid;
                (temperature_first ? invalid.values2 : invalid.values).back()=invalid_volume;
                rejects([&]{execute_dos(invalid,{},nasa_species());},"");
                invalid=job;
                invalid.volume_m3_kg=invalid_volume;
                rejects([&]{execute_dos(invalid,{},nasa_species());},"");
            }
        }
        auto invalid=job;
        invalid.pressure_MPa=.1;
        rejects([&]{execute_dos(invalid,{},nasa_species());},"");
        for (const char* volume : {"0","-.5","nan","inf","1e309"})
            rejects([&]{parse_dos(mode+"V="+volume+",T=1000,[He]=1;"+lower+upper+marker);},"");
        invalid=job;
        invalid.ionized=true;
        if(overlay) {
            check(supports_astra_thermo_state(invalid),"Incomp END must provide missing ions");
            invalid.installed_astra_overlay=true;
        }
        rejects([&]{execute_dos(invalid,{},nasa_species());},"");
        const auto fixed=parse_dos(mode+"V=.5,T=1000,[He]=1,FIX=He-.5;"+lower+upper+marker);
        check(fixed.fixed_species.size()==1 && fixed.fixed_species.front().moles_per_kg==.5,"table FIX amount");
        rejects([&]{parse_dos(mode+"V=.5,T=1000,[He]=1,FIX=+1*He-.5;"+lower+upper+marker);},"charged FIX");
        const auto mx=mode+"V=.5,T=1000,[He]=1,MX1=k*He;"+lower+upper+marker;
        if(overlay) {
            const auto group=parse_dos(mx);
            check(group.mixtures.size()==1 && group.astra_overlay_database && group.tv,
                  "Incomp END must retain the MX group at fixed volume");
        } else rejects([&]{parse_dos(mx);},"");
    }
}
void check_constraint_formula_order() {
    // Dropping unit indices and case would turn both orders into COCO or CS2CS2.
    const std::string fit=",300,6000,45,5,0,0,0,0,0,0;";
    const auto exercise=[&](const std::string& header,const std::string& atoms,const std::string& end,
                            const std::string& other,const std::string& target,const std::string& padded,bool ion) {
        const std::string prefix=ion?"+1*":"",suffix=ion?"+":"";
        for(bool fixed:{false,true}) {
            const std::string op=fixed?"FIX":"DEL";
            const auto input=header+op+"="+prefix+padded+(fixed?"-.1;":";")+atoms+prefix+other+fit;
            rejects([&]{execute_dos(parse_dos(input+end),{},nasa_species());},op+" species is unavailable");
            const auto result=execute_dos(parse_dos(input+prefix+target+fit+end),{},nasa_species());
            const auto& point=result.points.at(0);
            check(point.output && std::find(point.candidates.begin(),point.candidates.end(),other+suffix)!=point.candidates.end(),
                  "constraint must leave the differently ordered formula available");
            if(fixed)check(result.fixed_species.size()==1 && result.fixed_species.front().first==target+suffix &&
                           result.fixed_species.front().second==.1,"FIX must respect element order and leading zeros");
            else check(result.excluded_species==std::vector<std::string>{target+suffix},
                       "DEL must respect element order and leading zeros");
        }
    };
    const auto cobalt="C"+fit+"O"+fit+"Co"+fit;
    exercise("<Noion<Inbibl>P=.1,T=3000,[C]=1,[O]=1,[Co]=1,",cobalt,"ENDEND","C1O1Co","CoC1O","Co01C01O01",false);
    exercise("<Ion<Inbibl>P=.1,T=3000,[C]=1,[O]=1,[Co]=1,",cobalt+"+1*Co"+fit,"ENDEND","C1O1Co","CoC1O","Co01C01O01",true);
    exercise("<Noion<Incomp>P=.1,T=3000,[C]=1,[S]=2,[Cs]=2,","C"+fit+"S"+fit+"Cs"+fit,"END","C1S2Cs2","Cs2C1S2","Cs02C01S02",false);
}
}
int main(){try{
 check_astra_transitions();
 check_catalog_header_comments();
 check_catalog_directives();
 check_constraint_formula_order();
 check_private_table_fields();
 check_padded_condensed_intervals();
 check_private_condensed_intervals();
 check_condensed_entropy();
 check_series_api();
 check_inverse_catalog_intervals();
 for(const char* halogen:{"Cl","F","Br","I"})check_halide_exchange_traces(halogen);
 check_mixed_salt_exchange();
 check_vt_catalog_states();
 const auto original_validator=&validate_astra_overlay;
 const auto original_resolver=&resolve_astra_overlay_species;
 check(original_validator && original_resolver,"Incomp existing API addressability");
 const std::string source="<Noion<Inbibl>P=.101325,T=1000,[H]=2;\nH,300,6000,40,5,0,0,0,0,0,0;\nH2,300,6000,60,7,0,0,0,0,0,2000;\nENDEND";
 auto job=parse_dos(source);check(job.astra_user_database && job.astra_user_species && job.source==source,"snapshot/source missing");
 check(job.astra_user_species->size()==2,"wrong snapshot size");
 const auto& h=find_species(*job.astra_user_species,"H");const auto& h2=find_species(*job.astra_user_species,"H2");
 auto p=nasa_properties(h,1000);check(close(p.h_J_mol,5000*4.184),"H enthalpy");
 check(close(p.cp_J_mol_K,5*4.184),"H heat capacity");
 check(close(p.s_J_mol_K,(40+5*std::log(.1)+5)*4.184+gas_constant*std::log(101325./100000.)),"H entropy and pressure correction");
 p=nasa_properties(h2,1000);check(close(p.h_J_mol,9000*4.184),"H2 enthalpy");
 const auto be=parse_astra_thermo_records("Be,298,4000,44.746,4.873,.000012,-.003,1.13,-2.617,2.74,31064;ENDEND");
 p=nasa_properties(be[0],298.15);check(std::abs(p.h_J_mol/4.184-32547.)<3,"Be enthalpy");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,0,0;");},"ENDEND");
 const std::string first_range="H,300,6000,40,5,0,0,0,0,0,0;";
 const std::string second_range="H,6000,9000,50,5,0,0,0,0,0,0;";
 const auto joined=parse_astra_thermo_records(second_range+first_range+"ENDEND");
 check(joined.size()==2 && joined[0].intervals[0].minimum_K==6000 &&
       joined[1].intervals[0].minimum_K==300,"source range order changed");
 check(parse_astra_thermo_records(first_range+first_range+"ENDEND").size()==2,"identical source rows lost");
 for (const bool overlay : {false,true}) {
     const std::string head=overlay ? "<Noion<Incomp>" : "<Noion<Inbibl>";
     auto input=parse_dos(head+"P=.1,T=1000,[H]=1;"+second_range+first_range+(overlay?"END":"ENDEND"));
     auto editable=std::make_shared<std::vector<Species>>(*input.astra_user_species);
     input.astra_user_species=editable;
     const auto result=execute_dos(input,{},nasa_species());
     check(result.status=="partial" && result.points.at(0).output.has_value(),"range snapshot execution failed");
     (*editable)[0].intervals[0].minimum_K=9001;
     check(result.job.astra_user_species->at(0).intervals[0].minimum_K==6000 &&
           result.job.astra_user_species->at(1).intervals[0].minimum_K==300,"range snapshot lost source data");
     rejects([&]{execute_dos(input,{},nasa_species());},"interval");
 }
 std::string range_rows;
 for (int i=0;i<128;++i)
     range_rows+="H,"+std::to_string(300+i)+","+std::to_string(301+i)+",40,5,0,0,0,0,0,0;";
 check(parse_astra_thermo_records(range_rows+"ENDEND").size()==128,"128 ranges of one species");
 rejects([&]{parse_astra_thermo_records(range_rows+"H,428,429,40,5,0,0,0,0,0,0;ENDEND");},"too many");
 {
    const auto row=astra_species_from_fields("H",{300,6000,40,5,0,0,0,0,0,0},AstraRecordSource::binary_catalog);
    std::vector<Species> binary(astra_bas_neutral_row_limit(),row);
    check(binary.size()>128 && group_astra_records(binary,false).size()==1,"full binary interval budget rejected");
    rejects([&]{group_astra_records(binary,true);},"record count");
    rejects([&]{validate_astra_record_count(binary,false);},"record count");
    const auto condensed=[](double t){
        return astra_species_from_fields("C",{t,t+1000,40,5,0,0,0,0,0,0},AstraRecordSource::binary_condensed_carbon);
    };
    auto with_carbon=binary;
    for (const double t : {300.,1300.,2300.}) with_carbon.push_back(condensed(t));
    const auto groups=select_astra_records(with_carbon,1300,false);
    check(groups.size()==2 && groups.back().active_row==binary.size(),"first C(c) range at shared endpoint");
    rejects([&]{validate_astra_record_count(with_carbon,false);},"record count");
    rejects([&]{group_astra_records({condensed(300),condensed(1300),condensed(2300)},true);},"record count");
    rejects([&]{group_astra_records({condensed(300)},false);},"record count");
    rejects([&]{parse_astra_thermo_records("C(c),300,6000,40,5,0,0,0,0,0,0;ENDEND");},"formula");
    rejects([&]{astra_species_from_fields("O",{300,6000,40,5,0,0,0,0,0,0},AstraRecordSource::binary_condensed_carbon);},"unsupported");
    binary.push_back(row);
    rejects([&]{group_astra_records(binary,false);},"record count");
    binary.resize(129);
    binary.back()=joined.front();
    rejects([&]{group_astra_records(binary,false);},"record count");
    rejects([&]{validate_astra_record_count({},true);},"record count");
 }
 rejects([]{parse_astra_thermo_records("H,300,6000,NaN,5,0,0,0,0,0,0;ENDEND");},"numeric");
 for(const auto* sign:{"+-1","++1","--1"}) {
  const std::string row=std::string("H,300,6000,40,")+sign+",0,0,0,0,0,0;ENDEND";
  rejects([&]{parse_astra_thermo_records(row);},"numeric");
 }
 check(parse_astra_thermo_records("H,+300,+6000,40,+5,0,0,0,0,0,-1;ENDEND").size()==1,"valid signed numbers");
 // Some C++ libraries reject subnormal input at parsing; where supported,
 // verify that a representable f7 cannot disappear in NASA conversion.
 {const std::string tiny="1e-313";double value{};const auto r=std::from_chars(tiny.data(),tiny.data()+tiny.size(),value,std::chars_format::general);
  if(r.ec==std::errc{} && r.ptr==tiny.data()+tiny.size() && value!=0)
   rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,1e-313,0;ENDEND");},"underflow");}
 rejects([]{parse_astra_thermo_records("H,300,6000,1e-20,0,0,0,0,0,0,0;ENDEND");},"contribution");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,1e-300,0,0,0,1e300;ENDEND");},"contribution");
 rejects([]{parse_astra_thermo_records("H,0,6000,40,5,0,0,0,0,0,0;ENDEND");},"interval");
 rejects([]{parse_astra_thermo_records("H,300,6000,40,5,0,0,0,0,0,0;ENDEND garbage");},"ENDEND");
 for (const std::string flag:{"<Inbibl>","<Ion<Inbibl>","<Inbibl<Ion>","<Noion<Ion<Inbibl>"})
 for (const std::string end:{"END","ENDEND"}) {
  const auto neutral=parse_dos(flag+"P=.1,T=1000,[H]=2;H,300,6000,40,5,0,0,0,0,0,0;"+end);
  check(!neutral.ionized && neutral.astra_user_database && neutral.astra_user_species->size()==1 &&
        std::any_of(neutral.warnings.begin(),neutral.warnings.end(),[](const auto& w){return w.find("Ion")!=w.npos;}),
        "Inbibl must keep the private neutral catalog even with Ion");
 }
 rejects([]{parse_dos("<Noion<Inbibl>P=.1,T=7000,[H]=2;H,300,6000,40,5,0,0,0,0,0,0;ENDEND");},"outside");
 auto bad=*job.astra_user_species;bad[0].charge=1;rejects([&]{validate_astra_user_species(bad);},"unsupported");
 bad=*job.astra_user_species;bad[0].atoms[0]=1;rejects([&]{validate_astra_user_species(bad);},"disagree");
 const std::string record="H2,300,1200,60,7,0,0,0,0,0,2000;";
 for(const auto& mode:std::vector<std::pair<std::string,std::string>>{{"Inbibl","ENDEND"},{"Inbibl","END"},{"Incomp","END"},{"Incomp","ENDEND"}}) {
  const auto prefix="<Noion<"+mode.first;
  const auto body=",T=1000,[H]=2;"+record+mode.second;
  const auto si=parse_dos(prefix+"<InSI>P=.0980665"+body);
  const bool overlay = mode.first == "Incomp" && mode.second == "END";
  check(si.astra_overlay_database == overlay && si.astra_user_database == !overlay,
        "catalog origin must match the directive and terminator");
  const auto header=prefix+"<InSI>P=.0980665,T=1000,[H]=2;";
  const auto complete=record.substr(0,record.size()-1);
  for(const auto* suffix:{",;",",,;",", \r\n ,\t, ;"}) {
   const auto text=header+complete+suffix+"\r\nH,300,1200,40,5,0,0,0,0,0,0,;"+mode.second;
   const auto parsed=parse_dos(text);
   check(parsed.source==text && parsed.astra_overlay_database==overlay && parsed.astra_user_database==!overlay &&
         parsed.astra_user_species->size()==2 && parsed.astra_user_species->at(1).name=="H" &&
         parsed.astra_user_species->front().intervals.front().coefficients==
             si.astra_user_species->front().intervals.front().coefficients,
         "trailing commas changed the table or its last coefficient");
  }
  for(const auto* bad:{"H2,300,1200,60,,0,0,0,0,0,2000,;","H2,300,1200,60,7,0,0,0,0,0,,;",
                       "H2,300,1200,60,7,0,0,0,0,0,1e-,;"})
   rejects([&]{parse_dos(header+bad+mode.second);},"numeric");
  for(const auto* extra:{",0,;",",,2000,;",", \r\n ,bad;"})
   rejects([&]{parse_dos(header+complete+extra+mode.second);},"ten numeric fields");
  rejects([&]{parse_dos(header+complete+",;"+mode.second+",");},"expected END");
  const auto source = prefix+"<InSI>P=.0980665"+body;
  for(const auto& ending : {"\n", "\r", "\r\n"}) {
   const auto second = parse_dos(source+" \t"+ending+"P=.2,T=1500,[He]=1;");
   check(second.source == source && second.warnings.size() == si.warnings.size()+1 &&
         second.astra_overlay_database == overlay && second.astra_user_species->size() == 1,
         "job must stop at the catalog marker before a second input line");
  }
  rejects([&]{parse_astra_thermo_block(record+mode.second+"\nnotes",AstraRecordTerminator::end);},"expected END");
  rejects([&]{parse_dos(source+" notes\n");},"expected END");
  rejects([&]{parse_dos(prefix+">P=.1,T=1000,[He]=1;He,300,bad,40,5,0,0,0,0,0,0;\n"+mode.second+"\nnotes");},"numeric");
  const auto te=parse_dos(prefix+"<InTE>P=1"+body);
  const auto last_si=parse_dos(prefix+"<InTE<InSI>P=.0980665"+body);
  const auto last_te=parse_dos(prefix+"<InSI<InTE>P=1"+body);
  check(close(si.pressure_MPa,.0980665) && close(si.pressure_MPa,te.pressure_MPa) &&
        close(si.pressure_MPa,last_si.pressure_MPa) && close(si.pressure_MPa,last_te.pressure_MPa),"InTE pressure and switch order");
  rejects([&]{parse_dos(prefix+"<InTE>P=1e308"+body);},"invalid or unrepresentable state value");
  try { (void)parse_dos(prefix+"<InTE>P=1e-323"+body); throw std::logic_error("underflow accepted"); }
  catch(const std::runtime_error&) {}
 }

 for(const char* temperature:{"300","1200","1201"}) {
  const auto text=std::string("<Noion<Incomp>P=.101325,T=")+temperature+",[H]=2;"+record+"END";
  const auto overlay=parse_dos(text);
  check(overlay.astra_overlay_database&&!overlay.astra_user_database && overlay.astra_user_species && overlay.astra_user_species->size()==1 && overlay.source==text,"Incomp snapshot");
  validate_astra_overlay(*overlay.astra_user_species);
 }
 rejects([&]{parse_astra_thermo_records(record+"END");},"ENDEND");
 rejects([&]{parse_dos("<Noion<Inbibl>P=.1,T=1201,[H]=2;"+record+"END");},"outside");
 {
  const std::string ion="+1*Ar,300,6000,35,5,0,0,0,0,0,10000;";
  const std::string base="<Noion<Incomp>P=.1,T=1000,[Ar]=1;";
  rejects([&]{parse_dos(base+"END");},"invalid species record count");
  rejects([&]{parse_dos(base+"+1*Ar,300,6000,35,5,0,0,0,0,10000;END");},"ten numeric fields");
  for(const std::string table:{"Inbibl","Incomp"})
   rejects([&]{parse_dos("<Noion<"+table+">P=.1,T=1000,[Ar]=1;"+ion+"ENDEND");},"нет нейтральных");
  rejects([&]{parse_dos("<Noion<Incomp>P=.1,T=1000,[Ar]=1,FIX=+1*Ar-.1;"+ion+"END");},"charged FIX");
  auto empty=parse_dos(base+record+"END");
  empty.astra_user_species=std::make_shared<const std::vector<Species>>();
  rejects([&]{execute_dos(empty,{},nasa_species());},"invalid species record count");
 }
 auto repeated=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"+record+record+"END");
 check(repeated.astra_user_species->size()==2,"Incomp identical source rows lost");
 const auto lowercase=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;h2,300,1200,60,7,0,0,0,0,0,2000;END");
 check(lowercase.astra_user_species->front().name=="h2" && resolve_astra_overlay_species(lowercase.astra_user_species->front()).name=="H2","Incomp lowercase resolution");
 const auto case_result=execute_dos(parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"
     "H2,300,1200,60,7,0,0,0,0,0,2000;h2,300,1200,60,7,0,0,0,0,0,2000;END"),{},nasa_species());
 check(case_result.astra_overlays.at(0).active && !case_result.astra_overlays.at(1).active &&
       case_result.astra_overlays.at(1).canonical_species=="H2","case-insensitive repeated H2");
 {
  const std::string head="<Noion<Incomp>P=.1,T=1000,";
  const std::string fit=",300,1200,60,7,0,0,0,0,0,2000;";
  const auto pair=[&](std::string input,std::string symbol,std::string canonical,
                      std::string compound,std::string nasa) {
   for(bool reverse:{false,true}) {
    const auto job=parse_dos(head+input+";"+(reverse?compound:symbol)+fit+
                             (reverse?symbol:compound)+fit+"END");
    const auto& rows=*job.astra_user_species;
    const auto groups=select_astra_records(rows,1000,true,{},&job.elements);
    check(groups.size()==2,"Incomp merged element and compound");
    const size_t e=reverse?1:0,c=1-e;
    check(groups[e].active_row==e && groups[c].active_row==c &&
          rows[e].atoms==formula_atoms(canonical) &&
          rows[c].atoms==astra_formula_atoms(compound) &&
          rows[e].atoms!=rows[c].atoms,"Incomp lost distinct atoms or active rows");
    const auto* element=groups[e].original;
    check((canonical=="Co" ? element && element->name=="Co" && element->atoms==rows[e].atoms : !element) &&
          astra_inverse_species(rows,groups[e],true,300,1200).name==canonical,
          "Incomp element replaced NASA compound or lost canonical spelling");
    const auto* original=groups[c].original;
    check(nasa.empty() ? !original :
          original && original->name==nasa && original->atoms==rows[c].atoms,
          "Incomp compound matched wrong NASA species");
   }
  };
  pair("[Co]=1,[C]=1,[O]=1","CO","Co","C1O","CO");
  pair("[Bi]=1,[B]=1,[I]=1","BI","Bi","B1I","");
  pair("[Hf]=1,[H]=1,[F]=1","HF","Hf","H1F","HF");
  for(const std::string symbol:{"Co","CO"}) {
   const auto result=execute_dos(parse_dos(head+"[Co]=1;"+symbol+fit+"END"),{},nasa_species());
   check(result.astra_overlay && result.astra_overlay->active && result.astra_overlay->species==symbol &&
         result.points.at(0).output && result.points.at(0).candidates==std::vector<std::string>{"Co","Co(b)"},
         "Incomp cobalt confused with carbon monoxide");
  }
  rejects([&]{parse_dos(head+"[C]=1,[O]=1;CO"+fit+"END");},"C1O");
  rejects([&]{parse_dos(head+"[C]=1,[O]=1;CO1"+fit+"END");},"C1O");
  rejects([&]{parse_dos(head+"[C]=1,[O]=1;CO2"+fit+"END");},"C1O2");
  rejects([&]{parse_dos("<Ion<Incomp>P=.1,T=1000,[C]=1,[O]=1;+1*CO"+fit+"END");},"+1*C1O");
  const auto cation=parse_dos("<Ion<Incomp>P=.1,T=1000,[Co]=1,[C]=1,[O]=1;+1*CO"+fit+"+1*C1O"+fit+"END");
  const auto ions=group_astra_records(*cation.astra_user_species,true);
  check(ions.size()==2 && ions[0].name=="Co+" && ions[1].name=="CO+","Incomp merged charged Co and C1O");
  rejects([&]{parse_dos(head+"[C]=1,[O]=1;CO"+fit+"END");},"ambiguous");
 }
 rejects([]{parse_dos("<Noion<Incomp>P=.1,T=1000,[N]=1,[O]=1;NO,300,1200,60,7,0,0,0,0,0,2000;END");},"Atomic mass unavailable for No");
 for(const auto& item:std::vector<std::pair<std::string,std::string>>{{"C1O","CO"},{"N1O","NO"},{"H1C1N","HCN"},{"H1N1C","HNC"}}) {
  const auto x=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"+item.first+",300,1200,60,7,0,0,0,0,0,2000;END");
  check(resolve_astra_overlay_species(x.astra_user_species->front()).name==item.second,"Incomp normalized ordered identifier");
 }
 const auto added=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;H3,300,1200,60,7,0,0,0,0,0,2000;END");
 check(!find_astra_overlay_species_with_checkpoint(added.astra_user_species->front(),{}),"new Incomp species identified");
 const auto multi=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;H,300,1000,40,6,0,0,0,0,0,1000;H2,800,1200,60,7,0,0,0,0,0,2000;END");
 check(multi.astra_user_species && multi.astra_user_species->size()==2,"Incomp multiple records");
 validate_astra_overlay(*multi.astra_user_species);
 {
  const std::string first=",300,1000,60,7,0,0,0,0,0,0;";
  const std::string next=",1000,1200,60,8,0,0,0,0,0,0;";
  const std::string tie=",300,1000,60,9,0,0,0,0,0,0;";
  for(const std::string mode:{"Inbibl","Incomp"})for(const std::string end:{"ENDEND","END"}) {
   const auto head="<Noion<"+mode+">P=.1,T=1000,1100,[Ar]=1,[H]=2;";
   const auto job=parse_dos(head+"Ar"+first+"Ar01"+next+"H2"+first+"H02"+next+end);
   const auto& rows=*job.astra_user_species;
   const bool overlay=mode=="Incomp" && end=="END";
   auto groups=select_astra_records(rows,1000,overlay);
   check(groups.size()==2 && groups[0].active_row==0 && groups[1].active_row==2,
         "padded gas alias changed first-fit precedence at a shared boundary");
   locate_astra_intervals(rows,1100,groups,{});
   check(groups[0].active_row==1 && groups[1].active_row==3,"padded gas intervals not merged");
   const auto tied=parse_dos("<Noion<"+mode+">P=.1,T=800,[He]=1;HE1"+first+"He"+tie+end);
   const auto& tied_rows=*tied.astra_user_species;
   const auto selected=select_astra_records(tied_rows,800,overlay);
   check(selected.size()==1 && selected.front().active_row==0 &&
         std::any_of(tied.warnings.begin(),tied.warnings.end(),[](const auto& w){
          return w.find("HE1")!=w.npos && w.find("первая строка")!=w.npos;
         }),"tied gas aliases must retain first fit and warn");
   const auto inverse=astra_inverse_species(tied_rows,selected.front(),overlay,500,900);
   check(close(nasa_properties(inverse,800).h_J_mol,7*4.184*800),"tied inverse fit did not use first alias");
  }
  const auto charged=parse_dos("<Ion<Inbibl>P=.1,T=1000,[Ar]=1;Ar"+first+"+1*Ar"+first+"+1*Ar01"+next+"ENDEND");
  const auto groups=group_astra_records(*charged.astra_user_species,false);
  check(groups.size()==2 && groups[1].rows.size()==2,"gas aliases lost charge distinction");
  rejects([&]{parse_dos("<Noion<Inbibl>P=.1,T=1000,[Ar]=1;K*Ar"+first+"K*Ar01"+tie+"ENDEND");},"duplicate");
 }
 auto oversized=*multi.astra_user_species;
 while(oversized.size()<129)oversized.push_back(oversized.front());
 rejects([&]{validate_astra_overlay(oversized);},"count");
 std::vector<Species> valid128;
 for(const auto& original:nasa_species()) {
  if(original.condensed || original.charge!=0 || original.synthetic)continue;
  try {
   auto parsed=parse_astra_thermo_records(original.name+",300,1200,60,7,0,0,0,0,0,0;END",AstraRecordTerminator::end);
   validate_astra_overlay(parsed);
   if(resolve_astra_overlay_species(parsed.front()).name!=original.name)continue;
   valid128.push_back(parsed.front());
   if(valid128.size()==128)break;
  } catch(const std::exception&) {}
 }
 check(valid128.size()==128,"Incomp 128 distinct records fixture");
 validate_astra_overlay(valid128);
 std::vector<Species> new128;
 for(int i=1000;i<1128;++i) {
  auto parsed=parse_astra_thermo_records("H"+std::to_string(i)+",300,1200,60,7,0,0,0,0,0,0;END",AstraRecordTerminator::end);
  check(!find_astra_overlay_species_with_checkpoint(parsed.front(),{}),"Incomp new synthetic fixture must be absent");
  new128.push_back(parsed.front());
 }
 validate_astra_overlay(new128);
 size_t checkpoints=0;bool interrupted=false;
 try {validate_astra_overlay_with_checkpoint(valid128,[&]{if(++checkpoints==500)throw std::runtime_error("stop validation");});}
 catch(const std::runtime_error& e){interrupted=std::string(e.what())=="stop validation";}
 check(interrupted && checkpoints==500,"Incomp validation cancellation");
 for(const std::string flag:{"<Incomp>","<Noion<Incomp<Ion>","<Ion<Incomp>"}) {
  const auto supplement=parse_dos(flag+"P=.1,T=1000,[H]=2;"+record+"END");
  check(supplement.astra_overlay_database && supplement.ionized,"Incomp END must use default or last Ion");
 }
 check(!parse_dos("<Ion<Incomp<Noion>P=.1,T=1000,[H]=2;"+record+"END").ionized,
       "last Noion must apply to the supplement");
 const auto without_h2=parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2,DEL=H2;"+record+"END");
 const auto atomic_h=execute_dos(without_h2,{},nasa_species());
 check(atomic_h.excluded_species==std::vector<std::string>{"H2"} && atomic_h.points.at(0).output &&
       atomic_h.points.at(0).candidates==std::vector<std::string>{"H"},"Incomp DEL must exclude NASA H2 as well");
 bad=*parse_dos("<Noion<Incomp>P=.1,T=1000,[H]=2;"+record+"END").astra_user_species;
 bad[0].atoms[0]=1;rejects([&]{validate_astra_overlay(bad);},"disagree");
 bad.clear();rejects([&]{validate_astra_overlay(bad);},"count");
 check(decode_dos(source,"cp866")==source,"cp866 ascii decode");
 std::cout<<"ASTRA user thermodynamics parser checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
