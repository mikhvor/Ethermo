#include "formula_spelling.hpp"
#include "astra_thermo.hpp"
#include "dos_parser.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string_view>

namespace ethermo {
namespace {
std::string trim(std::string_view x) {
    const auto space=[](char c){return c==' '||c=='\t'||c=='\r'||c=='\n';};
    while(!x.empty()&&space(x.front()))x.remove_prefix(1);
    while(!x.empty()&&space(x.back()))x.remove_suffix(1);
    return std::string(x);
}
std::string upper(std::string x) {for(char& c:x)if(c>='a'&&c<='z')c=char(c-'a'+'A');return x;}
double number(const std::string& s) {
    if(s.empty())throw std::runtime_error("Inbibl: empty numeric field");
    double v{};const char* start=s.data();const char* end=start+s.size();
    if(*start=='+') {
        ++start;
        if(start==end || *start=='+' || *start=='-')
            throw std::runtime_error("Inbibl: invalid numeric field");
    }
    auto parsed=std::from_chars(start,end,v,std::chars_format::general);
    if(start==end||parsed.ec!=std::errc{}||parsed.ptr!=end||!std::isfinite(v))
        throw std::runtime_error("Inbibl: invalid numeric field");
    return v;
}
double checked_scale(double value,double factor) {
    const double result=value*factor;
    if(!std::isfinite(result)||(value!=0 && factor!=0 && result==0))
        throw std::runtime_error("Inbibl: coefficient conversion overflow or underflow");
    return result;
}
double checked_add(double a,double b) {
    const double result=a+b;
    if(!std::isfinite(result)||(a!=0 && b!=0 && (result==a || result==b)))
        throw std::runtime_error("Inbibl: coefficient contribution cannot be represented");
    return result;
}
}
void validate_astra_user_species(const std::vector<Species>& species) {
    if(species.empty()||species.size()>128)throw std::runtime_error("Inbibl: invalid species count");
    std::set<std::string> seen;
    for(const auto& sp:species) {
        if(sp.name.empty()||sp.name.size()>32||!std::all_of(sp.name.begin(),sp.name.end(),[](char c){return (c>='A'&&c<='Z')||(c>='a'&&c<='z')||(c>='0'&&c<='9');}))
            throw std::runtime_error("Inbibl: invalid neutral gas formula");
        if(!seen.insert(upper(sp.name)).second)throw std::runtime_error("Inbibl: duplicate species or multiple intervals");
        if(sp.condensed||sp.charge!=0||sp.synthetic||sp.reference!="user_supplied_astra_unverified"||sp.intervals.size()!=1)
            throw std::runtime_error("Inbibl: unsupported species data");
        const auto atoms=astra_formula_atoms(sp.name);
        if(atoms!=sp.atoms)throw std::runtime_error("Inbibl: species formula and atoms disagree");
        double mass=0;
        for(size_t i=0;i<atoms.size();++i)if(atoms[i]>0) {
            const auto m=atomic_mass_g_mol(i);
            if(!m)throw std::runtime_error("Inbibl: atomic mass unavailable");
            mass+=atoms[i]* *m;
        }
        if(!std::isfinite(mass)||mass<=0)throw std::runtime_error("Inbibl: invalid molar mass");
        const auto& in=sp.intervals.front();
        if(!std::isfinite(in.minimum_K)||!std::isfinite(in.maximum_K)||in.minimum_K<=0||in.maximum_K<=in.minimum_K||in.maximum_K>1e6||in.origin!=IntervalOrigin::source)
            throw std::runtime_error("Inbibl: invalid temperature interval");
        if(!std::all_of(in.coefficients.begin(),in.coefficients.end(),[](double x){return std::isfinite(x);}))
            throw std::runtime_error("Inbibl: invalid coefficients");
    }
}
void validate_astra_overlay(const std::vector<Species>& species) {
    validate_astra_overlay_with_checkpoint(species,{});
}
void validate_astra_overlay_with_checkpoint(const std::vector<Species>& species,const std::function<void()>& checkpoint) {
    validate_astra_user_species(species);
    std::set<std::string> canonical;
    std::set<std::string> spellings;
    for (const auto& item : species) {
        if(checkpoint)checkpoint();
        if(!spellings.insert(formula_spelling(item.name)).second)
            throw std::runtime_error("Incomp: duplicate species or multiple intervals");
        const auto* original=find_astra_overlay_species_with_checkpoint(item,checkpoint);
        if(original && !canonical.insert(original->name).second)
            throw std::runtime_error("Incomp: duplicate species or multiple intervals");
    }
}
const Species& resolve_astra_overlay_species(const Species& replacement) {
    return resolve_astra_overlay_species_with_checkpoint(replacement,{});
}
const Species& resolve_astra_overlay_species_with_checkpoint(const Species& replacement,const std::function<void()>& checkpoint) {
    const auto* found=find_astra_overlay_species_with_checkpoint(replacement,checkpoint);
    if(!found)throw std::runtime_error("Incomp: Unknown existing neutral gas with matching atoms");
    return *found;
}
const Species* find_astra_overlay_species_with_checkpoint(const Species& replacement,const std::function<void()>& checkpoint) {
    const Species* match=nullptr;
    for(const auto& candidate:nasa_species()) {
        if(checkpoint)checkpoint();
        if(candidate.condensed || candidate.charge!=0 || candidate.synthetic)continue;
        if(formula_spelling(candidate.name)!=formula_spelling(replacement.name))continue;
        if(candidate.atoms!=replacement.atoms)throw std::runtime_error("Incomp: ambiguous formula spelling and atoms");
        if(match)throw std::runtime_error("Incomp: ambiguous neutral gas identifier");
        match=&candidate;
    }
    return match;
}
std::vector<Species> parse_astra_thermo_records(const std::string& records,AstraRecordTerminator terminator) {
    if(records.size()>1024*1024)throw std::runtime_error("Inbibl: data exceeds 1 MiB");
    if(terminator!=AstraRecordTerminator::end && terminator!=AstraRecordTerminator::endend)
        throw std::runtime_error("ASTRA thermodynamics: invalid terminator");
    std::vector<Species> result;std::set<std::string> seen;size_t pos=0;
    while(true) {
        const auto semi=records.find(';',pos);
        if(semi==std::string::npos) {
            if(upper(trim(std::string_view(records).substr(pos)))!=(terminator==AstraRecordTerminator::end?"END":"ENDEND"))
                throw std::runtime_error(terminator==AstraRecordTerminator::end?"Incomp: expected END after records":"Inbibl: expected ENDEND after records");
            break;
        }
        const auto row=std::string_view(records).substr(pos,semi-pos);pos=semi+1;
        std::vector<std::string> fields;size_t a=0;
        for(;;) {const auto b=row.find(',',a);fields.push_back(trim(row.substr(a,b==std::string_view::npos?b:b-a)));if(b==std::string_view::npos)break;a=b+1;}
        if(fields.size()!=11)throw std::runtime_error("Inbibl: expected formula and ten numeric fields");
        const auto& id=fields[0];
        if(id.empty()||id.size()>32||!std::all_of(id.begin(),id.end(),[](char c){return (c>='A'&&c<='Z')||(c>='a'&&c<='z')||(c>='0'&&c<='9');}))
            throw std::runtime_error("Inbibl: invalid neutral gas formula");
        if(!seen.insert(upper(id)).second)throw std::runtime_error("Inbibl: duplicate species or multiple intervals");
        if(result.size()>=128)throw std::runtime_error("Inbibl: too many species");
        const auto atoms=astra_formula_atoms(id);
        std::array<double,10> v{};for(size_t i=0;i<v.size();++i)v[i]=number(fields[i+1]);
        if(v[0]<=0||v[1]<=v[0]||v[1]>1e6)throw std::runtime_error("Inbibl: invalid temperature interval");
        const double k=4.184/gas_constant;
        const auto f1=v[2],f2=v[3],f3=v[4],f4=v[5],f5=v[6],f6=v[7],f7=v[8],hf=v[9];
        const auto enthalpy=checked_add(checked_scale(hf,k),checked_scale(f4,-k*1e4));
        const auto entropy=checked_add(checked_scale(f1,k),checked_scale(f2,k*(1-std::log(10000.))));
        std::array<double,9> c{checked_scale(f3,k*2e8),0,checked_scale(f2,k),checked_scale(f5,k*2e-4),checked_scale(f6,k*6e-8),checked_scale(f7,k*12e-12),0,enthalpy,checked_add(entropy,std::log(101325./100000.))};
        result.push_back({id,atoms,false,{{v[0],v[1],c}},false,0,"user_supplied_astra_unverified"});
    }
    validate_astra_user_species(result);
    return result;
}
}
