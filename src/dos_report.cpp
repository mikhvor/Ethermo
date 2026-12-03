#include "dos_report.hpp"
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <algorithm>
#ifdef _WIN32
#include <windows.h>
#endif
namespace ethermo {
namespace {
std::string q(const std::string& s) {
    std::ostringstream o; o << '"';
    for(unsigned char c:s) { switch(c) { case '"': o << "\\\""; break; case '\\': o << "\\\\"; break; case '\n': o << "\\n"; break; case '\r': o << "\\r"; break; case '\t': o << "\\t"; break; default: if(c<32) o << "\\u00" << std::hex << std::setw(2) << std::setfill('0') << int(c) << std::dec; else o << char(c); } }
    return o.str()+'"';
}
}
std::string decode_dos(const std::string& b,const std::string& encoding) {
    if(b.size()>1024*1024) throw std::runtime_error("DOS input exceeds 1 MiB");
    if(encoding=="utf8") {
        for(size_t i=0;i<b.size();) {
            unsigned char c=static_cast<unsigned char>(b[i]); size_t n; unsigned code;
            if(c<0x80){++i;continue;} else if(c>=0xc2&&c<=0xdf){n=2;code=c&31;} else if(c>=0xe0&&c<=0xef){n=3;code=c&15;} else if(c>=0xf0&&c<=0xf4){n=4;code=c&7;} else throw std::runtime_error("Invalid UTF-8 input");
            if(i+n>b.size()) throw std::runtime_error("Invalid UTF-8 input");
            for(size_t j=1;j<n;j++){unsigned char d=static_cast<unsigned char>(b[i+j]);if((d&0xc0)!=0x80)throw std::runtime_error("Invalid UTF-8 input");code=(code<<6)|(d&63);}
            if((n==3&&code<0x800)||(n==4&&code<0x10000)||(code>=0xd800&&code<=0xdfff)||code>0x10ffff)throw std::runtime_error("Invalid UTF-8 input"); i+=n;
        }
        return b;
    }
    if(encoding!="cp866") throw std::runtime_error("DOS encoding must be utf8 or cp866");
#ifdef _WIN32
    if(b.empty()) return {};
    int n=MultiByteToWideChar(866,0,b.data(),static_cast<int>(b.size()),nullptr,0);
    if(!n) throw std::runtime_error("CP866 decoding failed");
    std::wstring w(n,L'\0'); MultiByteToWideChar(866,0,b.data(),static_cast<int>(b.size()),&w[0],n);
    int k=WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,w.data(),n,nullptr,0,nullptr,nullptr);
    if(!k) throw std::runtime_error("CP866 conversion failed");
    std::string result(k,'\0'); WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,w.data(),n,&result[0],k,nullptr,nullptr); return result;
#else
    throw std::runtime_error("CP866 decoding is unavailable on this platform");
#endif
}
DosResult execute_dos(const DosJob& job,const DosOptions& opts,const std::vector<Species>& data,const CommandSolvers& solvers) {
    DosResult result; result.job=job; result.options=opts; result.warnings=job.warnings;
    result.thermodynamic_data=thermodynamic_data_provenance(data);
    result.warnings.push_back("Равновесие ограничено выбранными веществами и фазами; отсутствие графита в списке не доказывает отсутствия сажи.");
    if(job.hp) result.warnings.push_back("Условия и стандартное состояние заданной энтальпии не проверены.");
    const auto values=job.values.empty()?std::vector<double>{0}:job.values;
    for(size_t i=0;i<values.size();++i) {
        DosPoint point; point.index=i; if(!job.values.empty()) point.value=values[i];
        try {
            double p=job.pressure_MPa,t=job.temperature_K;
            if(job.axis=="P") p=values[i]; else if(job.axis=="T") t=values[i];
            ParsedCommand request; request.hp=job.hp;
            request.tp={t,p*1e6,job.elements,opts.candidates};
            if(job.hp) request.hp_request={p*1e6,job.enthalpy_kJ_kg*1000,opts.t_min,opts.t_max,job.elements,opts.candidates,"user_direct",{}};
            point.output=execute_single_with_solvers(request,data,solvers);
        } catch(const std::exception& e) {point.error=e.what();}
        result.points.push_back(std::move(point));
    }
    size_t success=0; for(const auto& p:result.points) if(p.output) ++success;
    result.status=success==result.points.size()?"complete":success?"partial":"failed"; return result;
}
std::string dos_json(const DosResult& r) {
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(17);
    const auto& provenance=r.thermodynamic_data;
    o<<"{\"kind\":\"dos_job\",\"status\":"<<q(r.status)
     <<",\"thermodynamic_data\":{\"kind\":"<<q(provenance.kind)
     <<",\"revision\":"<<(provenance.revision?q(*provenance.revision):"null")
     <<",\"upstream_sha256\":"<<(provenance.upstream_sha256?q(*provenance.upstream_sha256):"null")
     <<",\"standard_pressure_Pa\":"<<provenance.standard_pressure_Pa<<"},\"input\":{\"encoding\":"<<q(r.encoding)<<",\"source_text\":"<<q(r.job.source)<<",\"element_moles\":{";
    for(size_t i=0;i<4;i++){if(i)o<<',';o<<q(std::string(1,elements[i]))<<':'<<r.job.elements[i];}
    o<<"},\"basis_kg\":1,\"pressure_unit\":\"MPa\",\"enthalpy_unit\":\"kJ/kg\"},\"candidates\":[";
    for(size_t i=0;i<r.options.candidates.size();i++){if(i)o<<',';o<<q(r.options.candidates[i]);}
    o<<"],\"warnings\":[";for(size_t i=0;i<r.warnings.size();i++){if(i)o<<',';o<<q(r.warnings[i]);}o<<"],\"points\":[";
    for(size_t i=0;i<r.points.size();i++){const auto& p=r.points[i];if(i)o<<',';o<<"{\"index\":"<<p.index<<",\"parameter\":"<<(p.value?q(r.job.axis):"null")<<",\"value\":"; if(p.value)o<<*p.value;else o<<"null"; if(p.output)o<<",\"status\":\"ok\",\"result\":"<<p.output->text;else o<<",\"status\":\"error\",\"error\":"<<q(p.error);o<<'}';}o<<"]}"; return o.str();
}
std::string dos_report(const DosResult& r) {
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(12);
    const auto& provenance=r.thermodynamic_data;
    o<<"ИСХОДНЫЕ ДАННЫЕ\n"<<r.job.source<<"\nБазис: 1 кг\n"
     <<"Термодинамические данные: "<<provenance.kind
     <<"\nСтандартное давление модели, Па = "<<provenance.standard_pressure_Pa
     <<"\nРедакция: "<<(provenance.revision?*provenance.revision:"неизвестно")
     <<"\nSHA-256 исходных данных: "<<(provenance.upstream_sha256?*provenance.upstream_sha256:"неизвестно")
     <<"\nЭлементы, моль/кг: ";
    for(size_t i=0;i<4;i++) o<<elements[i]<<'='<<r.job.elements[i]<<' ';
    o<<"\nВыбранные вещества и фазы: ";for(const auto& c:r.options.candidates)o<<c<<' ';
    o<<"\n"; if(!r.job.components.empty()) o<<"Сумма исходных долей: "<<r.job.percentage_sum<<"%\n"; for(const auto& c:r.job.components)o<<c.formula<<": исходно "<<c.original_percent<<"%, нормировано "<<c.normalized_percent<<"%\n";
    for(const auto& w:r.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    for(const auto& p:r.points) {
        o<<"\nХАРАКТЕРИСТИКИ РАВНОВЕСИЯ — СИ\nТочка "<<p.index+1; if(p.value)o<<"  "<<r.job.axis<<" = "<<*p.value; o<<'\n';
        if(!p.output){o<<"ОШИБКА: "<<p.error<<'\n';continue;}
        const auto& snap=*p.output->snapshot; const auto& single=std::get<SingleSnapshot>(snap.result);
        const Result& v=single.hp_result?single.hp_result->tp_result:*single.tp_result; const auto& a=v.properties;
        o<<"P, МПа = "<<v.pressure_Pa/1e6<<"\nT, K = "<<v.temperature_K<<"\nH, кДж/кг = "<<a.enthalpy_J/1000<<"\nS, кДж/(кг K) = "<<a.entropy_J_per_K/1000<<"\nG, кДж/кг = "<<a.gibbs_energy_J/1000<<"\nCp замороженная, кДж/(кг K) = "<<a.frozen_heat_capacity_J_per_K/1000<<"\nОбъём идеального газа без объёма конденсированных фаз, м3/кг = "<<a.ideal_gas_volume_m3<<"\nCp равновесная, k, скорость звука: недоступно\nСОСТАВ, моль/кг\n";
        for(const auto& x:v.amounts)o<<x.name<<(x.condensed?" [конденсированная]":" [газ]")<<" = "<<x.moles<<'\n';
        o<<"Невязка KKT = "<<v.max_kkt_residual<<"\nНевязки элементов, моль на базис 1 кг: ";
        for(size_t i=0;i<4;i++)o<<elements[i]<<'='<<v.element_residuals_mol[i]<<' ';o<<'\n';
        if(single.hp_result)o<<"Невязка энтальпии, Дж на базис 1 кг = "<<single.hp_result->enthalpy_residual_J<<'\n';
        for(const auto& w:snap.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    }
    o<<"\nСтатус: "<<r.status<<'\n';return o.str();
}
std::string command_report(const CommandOutput& out) {
    if(!out.snapshot) throw std::runtime_error("Результат недоступен для отчёта");
    const auto& snap=*out.snapshot;
    std::ostringstream o; o.imbue(std::locale::classic()); o<<std::setprecision(12);
    o<<"РЕЗУЛЬТАТ: "<<snap.kind<<"\nСтатус: "<<snap.status<<'\n';
    for(const auto& w:snap.warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';
    const auto show=[&](const Result& v,std::optional<double> m) {
        bool mass=m && std::isfinite(*m) && *m>0; double k=mass?*m:1.0; const auto& a=v.properties;
        o<<"P, Па = "<<v.pressure_Pa<<"  T, K = "<<v.temperature_K<<'\n';
        if(mass) o<<"Базис, кг = "<<*m<<"\nH, кДж/кг = "<<a.enthalpy_J/(1000*k)<<"\nS, кДж/(кг K) = "<<a.entropy_J_per_K/(1000*k)<<"\nG, кДж/кг = "<<a.gibbs_energy_J/(1000*k)<<"\nCp замороженная, кДж/(кг K) = "<<a.frozen_heat_capacity_J_per_K/(1000*k)<<"\nОбъём идеального газа без объёма конденсированных фаз, м3/кг = "<<a.ideal_gas_volume_m3/k<<'\n';
        else o<<"Массовый базис недоступен; экстенсивные величины SI\nH, Дж = "<<a.enthalpy_J<<"\nS, Дж/K = "<<a.entropy_J_per_K<<"\nG, Дж = "<<a.gibbs_energy_J<<"\nCp замороженная, Дж/K = "<<a.frozen_heat_capacity_J_per_K<<"\nОбъём идеального газа, м3 = "<<a.ideal_gas_volume_m3<<'\n';
        o<<"Cp равновесная, k, скорость звука: недоступно\nСостав, "<<(mass?"моль/кг":"моль")<<":\n";
        for(const auto& x:v.amounts)o<<x.name<<(x.condensed?" [конденсированная]":" [газ]")<<" = "<<x.moles/k<<'\n';
        o<<"Невязка KKT = "<<v.max_kkt_residual<<"\nНевязки элементов, моль: ";for(double x:v.element_residuals_mol)o<<x<<' ';o<<'\n';
    };
    const auto points=[&](const std::vector<AnalysisPoint>& ps,const char* axis){for(const auto& p:ps){o<<"\nТочка "<<p.index+1; if(axis)o<<"  "<<axis; o<<" = "<<p.axis_value<<'\n';if(p.hp_result){o<<"Статус: ok\nЦелевая энтальпия, Дж = "<<p.hp_result->target_enthalpy_J<<"\nНевязка энтальпии, Дж = "<<p.hp_result->enthalpy_residual_J<<'\n';for(const auto& w:p.hp_result->warnings)o<<"ПРЕДУПРЕЖДЕНИЕ: "<<w<<'\n';show(p.hp_result->tp_result,element_basis_kg(p.element_moles));}else if(p.tp_result){o<<"Статус: ok\n";show(*p.tp_result,element_basis_kg(p.element_moles));}else o<<"Статус: error\nОШИБКА: "<<p.error<<'\n';}};
    const auto mass_inputs=[&](const ParsedCommand& request) {
        if(request.has_mass) for(const auto& c:request.mass.components) {
            o<<"Исходный материал: "<<c.component<<"; масса, кг = "<<c.mass_kg<<"; фаза: "<<(c.phase.empty()?"неизвестно":c.phase)<<"; источник: "<<(c.source.empty()?"неизвестно":c.source)<<"; смесь: "<<(c.mixture?"да":"нет")<<"; пользовательская энтальпия: "<<(c.user_enthalpy_used?"да":"нет")<<'\n';
            if(!c.mixture){o<<"Атомная формула: ";for(size_t i=0;i<4;i++)o<<elements[i]<<'='<<c.elemental_formula[i]<<' ';o<<'\n';}
        }
    };
    if(const auto* s=std::get_if<SingleSnapshot>(&snap.result)) {
        o<<"Выбранные вещества и фазы: "; for(const auto& name:(s->request.hp?s->request.hp_request.candidates:s->request.tp.candidates))o<<name<<' '; o<<"\nРавновесие ограничено выбранными веществами; отсутствие графита не доказывает отсутствия сажи.\n";
        const auto& candidates=s->request.hp?s->request.hp_request.candidates:s->request.tp.candidates;
        if(snap.imported_catalog) {
            o<<"Импортированные записи пользователя; совместимость стандартных состояний не проверена.\nSHA-256: "<<snap.imported_catalog->sha256()<<'\n';
            for(const auto& item:snap.imported_catalog->imports()) {
                o<<"Импорт: "<<item.id<<"; выбран кандидат: "<<(std::find(candidates.begin(),candidates.end(),item.id)!=candidates.end()?"да":"нет")<<"\nИсточник: "<<(item.source.empty()?"неизвестно":item.source)<<"\nЛицензия: "<<(item.license.empty()?"неизвестно":item.license)<<"\nСтандартное состояние: "<<(item.reference_state.empty()?"неизвестно":item.reference_state)<<"\nДиапазоны, K: ";
                if(item.intervals_K.empty()) o<<"неизвестно";
                for(const auto& interval:item.intervals_K)o<<'['<<interval[0]<<", "<<interval[1]<<"] ";o<<'\n';
            }
        }
        mass_inputs(s->request);
        if(s->hp_result) {show(s->hp_result->tp_result,snap.basis_kg);o<<"Невязка энтальпии, Дж = "<<s->hp_result->enthalpy_residual_J<<'\n';}
        else if(s->tp_result)show(*s->tp_result,snap.basis_kg);
        if(s->transport) {
            const auto& t=*s->transport; o<<"Транспортная модель: "<<t.model<<'\n';
            auto property=[&](const char* label,const TransportProperty& p){o<<label<<": "<<p.status; if(p.value)o<<" = "<<*p.value; if(!p.reason.empty())o<<" ("<<p.reason<<')';o<<'\n';};
            property("Вязкость, Па с",t.viscosity); property("Замороженная теплопроводность, Вт/(м K)",t.frozen_thermal_conductivity);
            for(const auto& source:t.sources)o<<"Источник: "<<source.reference<<" "<<source.source_url<<" "<<source.revision<<" "<<source.license<<'\n';
        }
    } else if(const auto* a=std::get_if<AnalysisSnapshot>(&snap.result)) {
        const auto& candidates=a->map_request?a->map_request->candidates:a->request.tp.candidates;
        o<<"Выбранные вещества и фазы: "; for(const auto& name:candidates)o<<name<<' '; o<<'\n';
        mass_inputs(a->request);
        if(a->series_request) {
            if(snap.input_args.empty()) o<<"Исходный ввод недоступен\n";
            else {
                const std::vector<std::string> valued={"--series-axis","--series-start","--series-end","--series-count","--temperature","--pressure-pa","--enthalpy-j","--t-min","--t-max","--mass","--species","--element","--candidates"};
                bool incomplete=false, found=false, user_enthalpies=false;
                size_t mass_count=0; std::vector<std::string> seen;
                for(size_t i=0;i<snap.input_args.size();) {
                    const auto& key=snap.input_args[i++];
                    if(key=="--use-user-enthalpies" || key=="--assume-additive-acid") {if(key=="--use-user-enthalpies")user_enthalpies=true;continue;}
                    if(std::find(valued.begin(),valued.end(),key)==valued.end() || i==snap.input_args.size()) {incomplete=true;break;}
                    seen.push_back(key);
                    const auto& value=snap.input_args[i++];
                    if(key=="--species" || key=="--element" || key=="--mass") {
                        const auto eq=value.find('=');
                        if(eq==std::string::npos || eq==0 || eq+1==value.size()) {incomplete=true;break;}
                        found=true;
                        if(key=="--mass") ++mass_count;
                        o<<"Исходный ввод: "<<key.substr(2)<<"; "<<value.substr(0,eq)<<" = "<<value.substr(eq+1)<<(key=="--mass"?" кг":" моль")<<"; ввод пользователя, не проверено\n";
                    }
                }
                const auto has=[&](const char* key){return std::find(seen.begin(),seen.end(),key)!=seen.end();};
                for(const char* key:{"--series-axis","--series-start","--series-end","--series-count","--candidates"}) if(!has(key)) incomplete=true;
                if(a->series_request->axis==SeriesAxis::tp_temperature && !has("--pressure-pa")) incomplete=true;
                if(a->series_request->axis==SeriesAxis::tp_pressure && !has("--temperature")) incomplete=true;
                if(a->series_request->axis==SeriesAxis::hp_pressure && ((!has("--enthalpy-j") && !user_enthalpies) || !has("--t-min") || !has("--t-max"))) incomplete=true;
                if(a->request.has_mass && mass_count!=a->request.mass.components.size()) incomplete=true;
                if(incomplete || !found) o<<"Исходный ввод неполон\n";
            }
            const char* axis=a->series_request->axis==SeriesAxis::tp_temperature?"T, K":"P, Па";
            points(a->result.points,axis);
        } else if(a->map_request) points(a->result.points,"x (безразмерная доля)");
        else {o<<"Ось анализа недоступна\n";points(a->result.points,nullptr);}
    }
    else if(const auto* g=std::get_if<GridResult>(&snap.result)) {
        const auto& provenance=g->thermodynamic_data;
        o<<"Термодинамические данные: "<<provenance.kind
         <<"\nСтандартное давление, Па = "<<provenance.standard_pressure_Pa
         <<"\nРедакция: "<<(provenance.revision?*provenance.revision:"неизвестно")
         <<"\nSHA-256 исходных данных: "<<(provenance.upstream_sha256?*provenance.upstream_sha256:"неизвестно")<<'\n';
        for(const auto& p:g->points){o<<"x = "<<p.x<<" T = "<<p.temperature_K<<'\n';points({p.analysis},nullptr);}
    }
    else if(const auto* r=std::get_if<RelaxResult>(&snap.result)) {o<<"Условная координата, не физическое время: "<<r->tau<<"\nG, Дж = "<<r->G_J<<'\n';for(const auto& species:r->species)o<<species.name<<" = "<<species.amount_mol<<" моль\n";if(r->diagnostics.reason)o<<"Причина: "<<*r->diagnostics.reason<<'\n';}
    else if(const auto* catalog=std::get_if<SpeciesCatalogResult>(&snap.result)) {
        for(const auto& e:catalog->entries) {
            o<<"\n"<<e.id<<" ["<<e.phase<<"]\nАтомы: "; for(size_t i=0;i<4;i++)o<<elements[i]<<'='<<e.atoms[i]<<' ';
            o<<"\nДиапазоны, K: ";for(const auto& range:e.intervals_K)o<<'['<<range[0]<<", "<<range[1]<<"] ";
            o<<"\nИсточник: "<<e.source<<"\nURL: "<<(e.source_url?*e.source_url:"недоступно")<<"\nРедакция: "<<(e.revision?*e.revision:"недоступно")
             <<"\nЛицензия: "<<e.license<<"\nСтандартное состояние: "<<e.reference_state<<"\nПроисхождение: "<<e.origin<<"\np0, Па: "<<e.p0_Pa
             <<"\nЕдиницы: T="<<e.units.temperature<<", P="<<e.units.pressure<<", Cp="<<e.units.heat_capacity<<", H="<<e.units.enthalpy<<", S="<<e.units.entropy<<", G="<<e.units.gibbs_energy<<", NASA9="<<e.units.nasa9_basis<<'\n';
        }
        if(snap.imported_catalog)o<<"Импорт SHA-256: "<<snap.imported_catalog->sha256()<<"\nИмпортированные данные предоставлены пользователем; совместимость стандартных состояний не проверена.\n";
    }
    else if(const auto* materials=std::get_if<MaterialsCatalogResult>(&snap.result)) {
        for(const auto& e:materials->materials) {
            o<<"\n"<<e.id<<" ["<<e.phase<<"]\n";
            if(e.mixture) {o<<"Массовые доли: ";for(const auto& part:e.components)o<<part.id<<'='<<part.mass_fraction<<' ';}
            else {o<<"Атомы: ";for(size_t i=0;i<4;i++)o<<elements[i]<<'='<<e.atoms[i]<<' ';}
            o<<"\nЭнтальпия, кДж/кг: ";if(e.enthalpy_kJ_kg)o<<*e.enthalpy_kJ_kg;else o<<"не задана";
            o<<"\nСостояние энтальпии: "<<(e.enthalpy_phase?*e.enthalpy_phase:"не задано")<<"\nИсточник: "<<e.source<<"\nЛицензия: "<<e.license<<'\n';
        }
    }
    return o.str();
}
}
