#pragma once
#include <charconv>
#include <iomanip>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>

namespace ethermo {
// Formula atoms alone cannot distinguish isomers.  Preserve atom order and
// numeric stoichiometry when matching an ASTRA name to a catalog label.
inline std::string formula_spelling(const std::string& value) {
    std::ostringstream out; out.imbue(std::locale::classic()); out<<std::setprecision(17);
    for(size_t i=0;i<value.size();) {
        const char c=value[i];
        if((c>='0'&&c<='9')||c=='.') {
            const size_t start=i;
            while(i<value.size()&&((value[i]>='0'&&value[i]<='9')||value[i]=='.'))++i;
            if(i<value.size()&&(value[i]=='e'||value[i]=='E')) {
                size_t exponent=i+1;if(exponent<value.size()&&(value[exponent]=='+'||value[exponent]=='-'))++exponent;
                if(exponent<value.size()&&value[exponent]>='0'&&value[exponent]<='9') {i=exponent+1;while(i<value.size()&&value[i]>='0'&&value[i]<='9')++i;}
            }
            double n{};const auto parsed=std::from_chars(value.data()+start,value.data()+i,n,std::chars_format::general);
            if(parsed.ec!=std::errc{}||parsed.ptr!=value.data()+i)throw std::runtime_error("Invalid species formula spelling");
            if(n!=1)out<<n;
        } else {out<<static_cast<char>(c>='a'&&c<='z'?c-'a'+'A':c);++i;}
    }
    return out.str();
}
// Charge suffixes and phase labels are not part of an ASTRA formula.
inline bool catalog_formula_matches(std::string name,bool condensed,int charge,const std::string& spelling) {
    if(condensed)name=name.substr(0,name.find('('));
    if(charge) {
        const auto magnitude=charge>0?static_cast<long long>(charge):-static_cast<long long>(charge);
        const auto suffix=std::string(charge>0?"+":"-")+(magnitude==1?"":std::to_string(magnitude));
        if(name.size()<=suffix.size() || name.compare(name.size()-suffix.size(),suffix.size(),suffix)!=0)return false;
        name.resize(name.size()-suffix.size());
    }
    return formula_spelling(name)==spelling;
}
} // namespace ethermo
