#include "mx_resolver.hpp"
#include "astra_thermo.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <locale>
#include <set>
#include <sstream>
#include <stdexcept>

namespace ethermo {
namespace {
// Preserve atom order (isomers may share a formula) while normalizing numeric
// stoichiometry exactly as the existing DOS FIX/DEL catalog resolver does.
std::string spelling(const std::string& value) {
    std::ostringstream out; out.imbue(std::locale::classic()); out<<std::setprecision(17);
    for(size_t i=0;i<value.size();) {
        char c=value[i];
        if((c>='0'&&c<='9')||c=='.') {
            const auto begin=i;
            while(i<value.size()&&((value[i]>='0'&&value[i]<='9')||value[i]=='.'))++i;
            if(i<value.size()&&(value[i]=='e'||value[i]=='E')) {
                auto e=i+1;if(e<value.size()&&(value[e]=='+'||value[e]=='-'))++e;
                if(e<value.size()&&value[e]>='0'&&value[e]<='9') {i=e+1;while(i<value.size()&&value[i]>='0'&&value[i]<='9')++i;}
            }
            double n{};const auto parsed=std::from_chars(value.data()+begin,value.data()+i,n,std::chars_format::general);
            if(parsed.ec!=std::errc{}||parsed.ptr!=value.data()+i||!std::isfinite(n))throw std::runtime_error("Invalid MX formula spelling");
            if(n!=1)out<<n;
        } else {out<<static_cast<char>(c>='a'&&c<='z'?c-'a'+'A':c);++i;}
    }
    return out.str();
}
std::string source_formula(const std::string& name) {
    const auto prefix=astra_condensed_prefix(name);
    if(!prefix || prefix==name.size())throw std::runtime_error("Invalid condensed MX component: "+name);
    return spelling(name.substr(prefix));
}
bool covers(const Species& s,double t,const CalculationBudget* budget) {
    return std::any_of(s.intervals.begin(),s.intervals.end(),[&](const Interval& v){if(budget)budget->checkpoint();return t>=v.minimum_K&&t<=v.maximum_K;});
}
bool conflict(const std::string& formula,const ElementVector& atoms,const std::string& name,const ElementVector& other,bool condensed,int charge,bool electron) {
    return condensed && charge==0 && !electron && atoms==other && source_formula(name)==formula;
}
}

ResolvedDosMixtures resolve_dos_mixtures(const DosJob& job,double t,const ElementVector& active_elements,const std::vector<std::string>& candidates,const std::vector<Species>& data,const CalculationBudget* budget,bool allow_nonideal) {
    const auto checkpoint=[&](){if(budget)budget->checkpoint();};checkpoint();
    if(!std::isfinite(t)||t<=0)throw std::runtime_error("Invalid MX temperature");
    for(double n:active_elements)if(!std::isfinite(n)||n<0)throw std::runtime_error("Invalid MX element inventory");
    ResolvedDosMixtures result;result.pure_candidates=candidates;
    std::set<std::pair<std::string,ElementVector>> source_names;
    std::set<std::string> resolved_names;
    std::set<unsigned> group_ids;
    for(const auto& group:job.mixtures) {
        checkpoint();
        if((group.id!=1&&group.id!=2)||!group_ids.insert(group.id).second)throw std::runtime_error("Invalid or duplicate MX group");
        ResolvedDosMixture resolved;resolved.id=group.id;
        for(const auto& component:group.components) {
            checkpoint();
            if(component.coefficients && std::any_of(component.coefficients->begin(),component.coefficients->end(),
                [&](double value){return !std::isfinite(value) || (!allow_nonideal && value!=0);}))
                throw std::runtime_error("Nonideal MX coefficients are not supported");
            const auto formula=source_formula(component.source_name);
            bool incompatible=false,has_atoms=false;
            for(size_t e=0;e<element_count;++e) {
                if(!std::isfinite(component.atoms[e])||component.atoms[e]<0)throw std::runtime_error("Invalid MX component composition");
                if(component.atoms[e]>0)has_atoms=true;
                if(component.atoms[e]>0 && active_elements[e]==0)incompatible=true;
            }
            if(!has_atoms)throw std::runtime_error("Empty MX component composition");
            if(!source_names.emplace(formula,component.atoms).second)throw std::runtime_error("Duplicate MX component: "+component.source_name);
            for(const auto& fixed:job.fixed_species) {
                checkpoint();
                if(conflict(formula,component.atoms,fixed.source_name,fixed.atoms,fixed.condensed,fixed.charge,fixed.electron))throw std::runtime_error("MX component conflicts with FIX: "+component.source_name);
            }
            for(const auto& excluded:job.exclusions) {
                checkpoint();
                if(conflict(formula,component.atoms,excluded.source_name,excluded.atoms,excluded.condensed,excluded.charge,excluded.electron))throw std::runtime_error("MX component conflicts with DEL: "+component.source_name);
            }
            if(incompatible) {result.warnings.push_back("Компонент MX исключён: входной состав не содержит его элементов: "+component.source_name);continue;}
            std::vector<const Species*> matches,at_temperature;
            for(const auto& s:data) {
                checkpoint();
                if(s.synthetic||!s.condensed||s.charge||s.atoms!=component.atoms)continue;
                const auto p=s.name.find('(');
                if(p==std::string::npos||spelling(s.name.substr(0,p))!=formula)continue;
                matches.push_back(&s);if(covers(s,t,budget))at_temperature.push_back(&s);
            }
            if(matches.empty()) {result.warnings.push_back("Компонент MX отсутствует в базе и исключён: "+component.source_name);continue;}
            if(at_temperature.empty())throw std::runtime_error("MX component has no data at requested temperature: "+component.source_name);
            if(at_temperature.size()!=1)throw std::runtime_error("MX component has ambiguous phases at requested temperature: "+component.source_name);
            const auto& chosen=*at_temperature.front();
            if(!resolved_names.insert(chosen.name).second)throw std::runtime_error("Duplicate resolved MX species: "+chosen.name);
            resolved.species.push_back(chosen.name);
            result.source_to_catalog.emplace_back(component.source_name,chosen.name);
            result.pure_candidates.erase(std::remove_if(result.pure_candidates.begin(),result.pure_candidates.end(),[&](const std::string& n){checkpoint();return n==chosen.name;}),result.pure_candidates.end());
        }
        if(resolved.species.size()>1) {
            std::string kind;
            for(const auto& name:resolved.species) {
                checkpoint();
                const auto suffix=name.substr(name.rfind('('));
                // In the pinned NASA subset these suffixes distinguish
                // solid polymorphs. In other catalogs (c) can also stand
                // for a condensate without identifying its aggregate state.
                static const std::set<std::string> nasa_solids{
                    "(gr)","(a)","(b)","(c)","(I)","(II)","(III)","(IV)","(V)"};
                const bool solid=suffix=="(cr)" || (&data==&nasa_species() && nasa_solids.count(suffix));
                const std::string current=suffix=="(L)"?"liquid":solid?"solid":"";
                if(current.empty())throw std::runtime_error("MX component phase state is unknown: "+name);
                if(!kind.empty() && kind!=current)throw std::runtime_error("MX mixes liquid and solid phases");
                kind=current;
            }
            result.warnings.push_back(allow_nonideal ? "Физическая смешиваемость компонентов MX не подтверждена; модель экспериментальная." : "Физическая смешиваемость компонентов MX не подтверждена; предполагается идеальный раствор.");
        }
        if(!resolved.species.empty())result.mixtures.push_back(std::move(resolved));
        else result.warnings.push_back("Раствор MX"+std::to_string(group.id)+" исключён: не осталось доступных компонентов.");
    }
    return result;
}
}
