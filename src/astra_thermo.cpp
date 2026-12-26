#include "formula_spelling.hpp"
#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include "dos_parser.hpp"
#include "dos_coordinate.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace ethermo {
// Match the ASTRA electron name in either Cyrillic case without locale state.
AstraElectronSpelling astra_electron_spelling(std::string_view value) {
    // The original CP866 thermodynamic record has a Latin A.
    if(value=="ЭЛ.ГAЗ" || value=="ЭЛ.ГaЗ")return AstraElectronSpelling::record;
    if(value.size()>std::string_view("эл.газ").size())return AstraElectronSpelling::other;
    std::string lowered;
    for(size_t i=0;i<value.size();++i) {
        const auto c=static_cast<unsigned char>(value[i]);
        if(c==0xd0 && i+1<value.size()) {
            const auto next=static_cast<unsigned char>(value[i+1]);
            if(next>=0x90 && next<=0x9f) { lowered.push_back(static_cast<char>(0xd0));lowered.push_back(static_cast<char>(next+0x20));++i;continue; }
            if(next>=0xa0 && next<=0xaf) { lowered.push_back(static_cast<char>(0xd1));lowered.push_back(static_cast<char>(next-0x20));++i;continue; }
        }
        lowered.push_back(static_cast<char>(c>='A'&&c<='Z'?c-'A'+'a':c));
    }
    if(lowered=="эл.газ" || lowered=="e-")return AstraElectronSpelling::constraint;
    if(lowered=="эл.гaз")return AstraElectronSpelling::mistyped_record;
    return AstraElectronSpelling::other;
}
void normalize_astra_product_prefix(std::string& name) {
    const auto at=name.find(astra_printed_star);
    if(at==name.npos || at==0)return;
    const bool phase=(at==1 && (name[0]=='K' || name[0]=='k')) ||
        name.find_first_not_of("0123456789")==at;
    const bool ion=at>1 && (name[0]=='+' || name[0]=='-') &&
        name.find_first_not_of("0123456789",1)==at;
    if(phase || ion)name.replace(at,astra_printed_star.size(),1,'*');
}
std::optional<AstraFormulaTypo> astra_formula_typo(std::string_view field) {
    // INSTR.DOC contains lookalikes, including Cyrillic К in K*Al2O3.
    // Report the original letter and position without guessing the substance.
    constexpr std::string_view similar="АВЕКМНОРСТУХаеорсух";
    constexpr std::string_view latin="ABEKMHOPCTYXaeopcyx";
    static_assert(similar.size()==2*latin.size());
    for(auto at=field.find_first_of("\xD0\xD1");at!=field.npos;at=field.find_first_of("\xD0\xD1",at+1)) {
        const auto letter=field.substr(at,2);
        if(letter.size()!=2 || ((letter<"А" || letter>"я") && letter!="Ё" && letter!="ё"))continue;
        std::string message="Кириллическая буква «"+std::string(letter)+"» в формуле. ";
        const auto match=similar.find(letter);
        if(match!=similar.npos)message+="Введите латинскую «"+std::string(1,latin[match/2])+"».";
        else message+="Используйте латинские буквы.";
        return AstraFormulaTypo{at,std::move(message)};
    }
    return std::nullopt;
}
std::size_t astra_condensed_prefix(std::string_view id) {
    if(id.size()>=2 && (id[0]=='K' || id[0]=='k') && id[1]=='*')return 2;
    // Without an explicit sign DOS treats a decimal prefix as K*, not a charge.
    const auto star=id.find_first_not_of("0123456789");
    return star!=id.npos && star>0 && id[star]=='*' ? star+1 : 0;
}

namespace {
constexpr char bas_reference[] = "local_astra_bas_unverified";
std::string_view trimmed(std::string_view x) {
    const auto space=[](char c){return c==' '||c=='\t'||c=='\r'||c=='\n';};
    while(!x.empty()&&space(x.front()))x.remove_prefix(1);
    while(!x.empty()&&space(x.back()))x.remove_suffix(1);
    return x;
}
std::string trim(std::string_view x) {
    return std::string(trimmed(x));
}
std::string astra_field(std::string_view field, bool numeric) {
    auto value=trim(field);
    // DOS ignores spaces within a name or number, but only numbers can
    // continue inside a token on the next physical line.
    value.erase(std::remove_if(value.begin(),value.end(),[numeric](char c) {
        return c==' ' || (numeric && (c=='\r'||c=='\n'));
    }),value.end());
    if(!numeric)normalize_astra_product_prefix(value);
    return value;
}
std::string ion_suffix(int charge) {
    const auto magnitude=charge>0 ? static_cast<long long>(charge) : -static_cast<long long>(charge);
    return std::string(charge>0 ? "+" : "-")+(magnitude==1 ? "" : std::to_string(magnitude));
}
int parse_charge(std::string& id) {
    if(id.empty() || (id.front()!='+' && id.front()!='-'))return 0;
    const auto star=id.find('*');
    if(star==std::string::npos || star<=1 || star+1>=id.size())
        throw std::runtime_error("Inbibl: expected signed charge, * and formula");
    int magnitude=0;
    const auto parsed=std::from_chars(id.data()+1,id.data()+star,magnitude);
    if(parsed.ec!=std::errc{} || parsed.ptr!=id.data()+star || magnitude<=0)
        throw std::runtime_error("Inbibl: invalid charge in formula");
    const int charge=id.front()=='-'?-magnitude:magnitude;
    id.erase(0,star+1);
    return charge;
}
bool valid_formula(std::string_view id) {
    return !id.empty() && id.size()<=32 &&
           id.find_first_not_of("ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789")==id.npos;
}
std::string upper(std::string x) {for(char& c:x)if(c>='a'&&c<='z')c=char(c-'a'+'A');return x;}
// Validated ASTRA text names can omit a unit after a two-letter symbol
// or the final element. Make those units explicit so C1O and CO stay
// distinct, without changing the order, charge or phase of a source row.
std::string table_identity(const std::string& name) {
    std::string key;
    std::size_t pos=0;
    const auto letter=[&] {return pos<name.size() && name[pos]>='A' && name[pos]<='Z';};
    while(letter()) {
        key+=name[pos++];
        if(letter())key+=name[pos++];
        auto start=pos;
        while(pos<name.size() && name[pos]>='0' && name[pos]<='9')++pos;
        if(start==pos)key+='1';
        else {
            // Leading zeroes do not change the atom count.
            while(start+1<pos && name[start]=='0')++start;
            key.append(name,start,pos-start);
        }
    }
    key.append(name,pos);
    return key;
}
// A new ASTRA gas can have the same raw label as a different NASA
// molecule (CO means cobalt in ASTRA). Preserve order and indices,
// but give two-letter elements their conventional case in the solver.
std::string added_gas_name(std::string name) {
    const auto letters=upper(name);
    const auto letter=[&](size_t i){return i<letters.size() && letters[i]>='A' && letters[i]<='Z';};
    for(size_t i=0;letter(i);) {
        if(letter(i+1)) {
            // Only a pair of valid one-letter symbols can also be read
            // as two atoms. Leave unambiguous source labels (XE2) intact.
            if(element_index(letters.substr(i,1)) && element_index(letters.substr(i+1,1))) {
                name[i]=letters[i];
                name[i+1]=static_cast<char>(letters[i+1]-'A'+'a');
            }
            i+=2;
        } else ++i;
        while(i<name.size() && name[i]>='0' && name[i]<='9')++i;
    }
    return name;
}
bool padded_index(const std::string& name) {
    for(std::size_t i=1;i<name.size();++i)
        if(name[i]=='0' && name[i-1]>='A' && name[i-1]<='Z')return true;
    return false;
}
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
void validate_record(const Species& sp,const AstraBasIndex* index) {
    if((sp.charge && (sp.condensed || sp.reference!=astra_text_reference)) || sp.synthetic || !sp.astra_point_fits.empty() ||
       (sp.reference!=astra_text_reference && sp.reference!=bas_reference) || sp.intervals.size()!=1)
        throw std::runtime_error("Inbibl: unsupported species data");
    auto formula=sp.name;
    const bool electron=sp.name=="e-" && sp.charge==-1;
    if(sp.charge && !electron) {
        const auto suffix=ion_suffix(sp.charge);
        if(formula.size()<=suffix.size() || formula.compare(formula.size()-suffix.size(),suffix.size(),suffix)!=0)
            throw std::runtime_error("Inbibl: unsupported ion name or charge");
        formula.resize(formula.size()-suffix.size());
    }
    if(sp.condensed) {
        if(formula.size()<=3 || formula.compare(formula.size()-3,3,"(c)")!=0 ||
           (sp.reference==bas_reference && !(index ? index->condensed_intervals(sp.name) : astra_bas_condensed_intervals(sp.name))))
            throw std::runtime_error("Inbibl: unsupported species data");
        formula.resize(formula.size()-3);
    }
    if(!electron && !valid_formula(formula))throw std::runtime_error("Inbibl: invalid formula");
    const auto atoms=electron ? ElementVector{} : sp.reference==bas_reference ? formula_atoms(formula) : astra_formula_atoms(formula);
    if(atoms!=sp.atoms)throw std::runtime_error("Inbibl: species formula and atoms disagree");
    double mass=0;
    for(size_t i=0;i<atoms.size();++i)if(atoms[i]>0) {
        const auto m=atomic_mass_g_mol(i);
        if(!m)throw std::runtime_error("Inbibl: atomic mass unavailable");
        mass+=atoms[i]* *m;
    }
    if(!electron && (!std::isfinite(mass)||mass<=0))throw std::runtime_error("Inbibl: invalid molar mass");
    const auto& in=sp.intervals.front();
    if(!std::isfinite(in.minimum_K)||!std::isfinite(in.maximum_K)||in.minimum_K<=0||in.maximum_K<=in.minimum_K||in.maximum_K>1e6||in.origin!=IntervalOrigin::source)
        throw std::runtime_error("Inbibl: invalid temperature interval");
    if(!std::all_of(in.coefficients.begin(),in.coefficients.end(),[](double x){return std::isfinite(x);}))
        throw std::runtime_error("Inbibl: invalid coefficients");
}
}
void validate_astra_record_count(const std::vector<Species>& rows, bool allow_binary,const AstraBasIndex* index) {
    if(index) {
        if(!allow_binary || rows.empty() || rows.size()>4113)
            throw std::runtime_error("ASTRA.BAS: invalid indexed row count");
        std::map<std::string,std::size_t> counts;
        for(const auto& row:rows) {
            if(row.reference!=bas_reference || row.charge || row.condensed!=(index->condensed_intervals(row.name)>0))
                throw std::runtime_error("ASTRA.BAS: unexpected indexed row");
            ++counts[row.name];
        }
        if(counts!=index->intervals)throw std::runtime_error("ASTRA.BAS: incomplete indexed rows");
        return;
    }
    if (rows.empty() || rows.size() > astra_bas_neutral_row_limit() + astra_bas_condensed_row_limit())
        throw std::runtime_error("Inbibl: invalid species record count");
    const std::size_t condensed = std::count_if(rows.begin(), rows.end(), [](const Species& row) { return row.condensed; });
    if (rows.size() <= max_astra_thermo_records && (!condensed ||
        std::all_of(rows.begin(),rows.end(),[](const Species& row){return row.reference==astra_text_reference;}))) return;
    if (allow_binary && condensed <= astra_bas_condensed_row_limit() &&
        rows.size() - condensed <= astra_bas_neutral_row_limit() &&
        std::all_of(rows.begin(), rows.end(), [](const Species& row) { return row.reference == bas_reference; })) {
        std::map<std::string,std::size_t> counts;
        for (const auto& row:rows) if(row.condensed)++counts[row.name];
        for (const auto& entry:counts) if(astra_bas_condensed_intervals(entry.first)!=entry.second)
            throw std::runtime_error("Inbibl: invalid species record count for "+entry.first);
        return;
    }
    throw std::runtime_error("Inbibl: invalid species record count");
}
bool same_astra_table_gas(const Species& first, const Species& second) {
    return !first.condensed && !second.condensed && first.charge==second.charge && first.atoms==second.atoms &&
           table_identity(upper(first.name))==table_identity(upper(second.name));
}
std::vector<AstraSpeciesRows> group_astra_records(const std::vector<Species>& records, bool overlay,
                                            const std::function<void()>& checkpoint,const AstraBasIndex* index,
                                            std::vector<std::string>* warnings) {
    validate_astra_record_count(records, !overlay,index);
    std::map<std::string, std::size_t> by_name;
    std::set<const Species*> replaced;
    std::vector<AstraSpeciesRows> groups;
    for (std::size_t i = 0; i < records.size(); ++i) {
        if (checkpoint) checkpoint();
        const auto& row = records[i];
        validate_record(row,index);
        // BAS encodes individual atomic numbers. CO and Co are distinct.
        const auto name = index ? row.name : upper(row.name);
        const bool text=row.reference==astra_text_reference;
        // Preserve ASTRA token boundaries (Co vs C1O) before matching NASA.
        const auto key=text ? table_identity(name) : name;
        const auto entry = by_name.emplace(key, groups.size());
        if (entry.second) {
            groups.emplace_back();
            auto& current=groups.back();
            current.name=row.name;
            if (overlay) {
                current.original=find_astra_overlay_species_with_checkpoint(row, checkpoint);
                if(current.original) {
                    if(!replaced.insert(current.original).second)
                        throw std::runtime_error("Inbibl/Incomp: duplicate species with alternate spelling");
                    current.name=current.original->name;
                } else if(!row.condensed) current.name=added_gas_name(row.name);
            }
        }
        auto& group = groups[entry.first->second];
        bool warned=false;
        if(text)for(auto previous:group.rows) {
            const auto& prior=records[previous];
            const auto other=upper(prior.name);
            if(other==name)continue; // Exact or case-only repeats retain source precedence.
            const auto& a=prior.intervals.front();
            const auto& b=row.intervals.front();
            const bool same_range=a.minimum_K==b.minimum_K && a.maximum_K==b.maximum_K;
            if(prior.atoms!=row.atoms || prior.charge!=row.charge || prior.condensed!=row.condensed ||
               (row.condensed && (padded_index(other) || padded_index(name) || same_range)))
                throw std::runtime_error("Inbibl/Incomp: duplicate species with alternate spelling");
            if(warnings && !warned && same_range) {
                warnings->push_back("Inbibl/Incomp: "+prior.name+" и "+row.name+
                    " обозначают один газ в одинаковом интервале температур. Используется первая строка.");
                warned=true;
            }
        }
        group.rows.push_back(i);
    }
    return groups;
}
namespace {
std::optional<std::size_t> active_astra_row(const std::vector<Species>& records, const AstraSpeciesRows& group,
                                           double t, const std::function<void()>& checkpoint) {
    std::optional<std::size_t> endpoint;
    for (auto index:group.rows) {
        if (checkpoint) checkpoint();
        const auto& row=records.at(index);
        const auto& range=row.intervals.at(0);
        if (t<range.minimum_K || t>range.maximum_K) continue;
        // Text condensates prefer the first strict interior. If every
        // matching row is at an endpoint, the last of those rows wins.
        if (t==range.maximum_K && astra_transition_join(row,t)) {
            endpoint=index;
            continue;
        }
        if (!row.condensed || row.reference!=astra_text_reference ||
            (t>range.minimum_K && t<range.maximum_K)) return index;
        endpoint=index;
    }
    return endpoint;
}
}
Species astra_inverse_species(const std::vector<Species>& records, const AstraSpeciesRows& group,
                              bool overlay, double lo, double hi, const std::function<void()>& checkpoint) {
    if (group.rows.empty() || (group.original && !overlay))
        throw std::runtime_error("Inbibl/Incomp: invalid species group");
    if (!std::isfinite(lo) || !std::isfinite(hi) || lo<=0 || hi<lo)
        throw std::runtime_error("Inbibl/Incomp: invalid search bounds");
    Species result=records.at(group.rows.front());
    result.name=group.name;
    result.intervals.clear();
    const bool phase_edges=result.condensed && result.reference==astra_text_reference && group.rows.size()>1;
    std::vector<double> edges;
    // Put the source fits in descending precedence. A replacement has the
    // canonical NASA name and uses the original fits outside all user rows.
    std::vector<Interval> fits;
    for (auto index : group.rows) {
        if (checkpoint) checkpoint();
        fits.push_back(records.at(index).intervals.at(0));
        fits.back().astra_row=static_cast<unsigned>(index);
        if(phase_edges) {
            // Incomp may extend the outer fit below. Retain the original
            // endpoints as distinct probes even after extrapolation.
            edges.push_back(fits.back().minimum_K);
            edges.push_back(fits.back().maximum_K);
        }
    }
    if (group.original) {
        result.astra_transition_fits=group.original->astra_transition_fits;
        const auto& original=group.original->intervals;
        fits.insert(fits.end(),original.rbegin(),original.rend());
    } else if (overlay) {
        // Strict comparisons preserve the first row at tied exterior bounds.
        auto& first=*std::min_element(fits.begin(),fits.end(),[](const auto& a,const auto& b) {
            return a.minimum_K<b.minimum_K;
        });
        auto& last=*std::max_element(fits.begin(),fits.end(),[](const auto& a,const auto& b) {
            return a.maximum_K<b.maximum_K;
        });
        first.minimum_K=(std::min)(first.minimum_K,lo);
        last.maximum_K=(std::max)(last.maximum_K,hi);
    }

    for (const auto& fit : fits) {
        edges.push_back(fit.minimum_K);
        edges.push_back(fit.maximum_K);
    }
    std::sort(edges.begin(),edges.end());
    edges.erase(std::unique(edges.begin(),edges.end()),edges.end());
    auto previous=fits.end();
    for (std::size_t i=1;i<edges.size();++i) {
        if (checkpoint) checkpoint();
        const double left=edges[i-1],right=edges[i];
        // Compare both bounds instead of sampling a midpoint, which can
        // round to an endpoint owned by a different fit.
        const auto active=std::find_if(fits.begin(),fits.end(),[&](const auto& fit) {
            return fit.minimum_K<=left && fit.maximum_K>=right;
        });
        if (active!=fits.end()) {
            if (phase_edges || active!=previous) {
                result.intervals.push_back(*active);
                result.intervals.back().minimum_K=left;
            }
            result.intervals.back().maximum_K=right;
        }
        previous=active;
    }
    if(phase_edges) {
        for(double t:edges) {
            const auto row=active_astra_row(records,group,t,checkpoint);
            if(!row)continue;
            const auto* normal=thermo_interval_at(result,t);
            if(!normal || normal->astra_row==*row)continue;
            auto edge=records.at(*row).intervals.front();
            edge.minimum_K=edge.maximum_K=t;
            edge.astra_row=static_cast<unsigned>(*row);
            result.astra_point_fits.push_back(edge);
        }
    }
    return result;
}
void validate_astra_user_species(const std::vector<Species>& species) {
    (void)group_astra_records(species, false);
}
void validate_astra_overlay(const std::vector<Species>& species) {
    validate_astra_overlay_with_checkpoint(species,{});
}
void validate_astra_overlay_with_checkpoint(const std::vector<Species>& species,const std::function<void()>& checkpoint) {
    (void)group_astra_records(species, true, checkpoint);
}
void locate_astra_intervals(const std::vector<Species>& records, double temperature_K,
                           std::vector<AstraSpeciesRows>& groups, const std::function<void()>& checkpoint) {
    if (!std::isfinite(temperature_K) || temperature_K <= 0) throw std::runtime_error("Inbibl: invalid temperature");
    for (auto& group : groups)
        group.active_row=active_astra_row(records,group,temperature_K,checkpoint);
}
void validate_astra_properties(const Species& row, double temperature_K) {
    const auto props = nasa_properties(row, temperature_K);
    if (!std::isfinite(props.cp_J_mol_K) || !std::isfinite(props.h_J_mol) ||
        !std::isfinite(props.s_J_mol_K) || !std::isfinite(props.g_rt))
        throw std::runtime_error("Inbibl: invalid thermodynamic properties");
}
std::string astra_interval_gap_message(const std::string& source, const std::vector<Species>& records,
                                       const AstraSpeciesRows& group, double temperature_K) {
    // Source rows need not be sorted. A single min/max span would hide
    // missing data between two fits. Bound the diagnostic to one on each side.
    const Interval* below=nullptr;
    const Interval* above=nullptr;
    for (const auto i:group.rows) {
        const auto& fit=records.at(i).intervals.at(0);
        if (fit.maximum_K<temperature_K && (!below || fit.maximum_K>below->maximum_K)) below=&fit;
        if (fit.minimum_K>temperature_K && (!above || fit.minimum_K<above->minimum_K)) above=&fit;
    }
    const auto range=[](const Interval& fit) {
        return report_coordinate(fit.minimum_K)+"–"+report_coordinate(fit.maximum_K)+" К";
    };
    auto message=source+": temperature outside supplied intervals for "+group.name+
                 ". При "+report_coordinate(temperature_K)+" К нет данных для "+group.name+".";
    if (below && above) return message+" Ближайшие интервалы "+range(*below)+" и "+range(*above)+".";
    if (below || above) return message+" Ближайший интервал "+range(below ? *below : *above)+".";
    return message;
}
std::vector<AstraSpeciesRows> select_astra_records(const std::vector<Species>& records,
        double temperature_K, bool overlay, const std::function<void()>& checkpoint,
        const ElementVector* input_elements) {
    auto groups = group_astra_records(records, overlay, checkpoint);
    if (input_elements) groups.erase(std::remove_if(groups.begin(),groups.end(),[&](const AstraSpeciesRows& group) {
        return !dos_species_compatible(records[group.rows.front()].atoms,*input_elements);
    }),groups.end());
    locate_astra_intervals(records, temperature_K, groups, checkpoint);
    for (const auto& group : groups) {
        if (group.active_row) validate_astra_properties(records[*group.active_row], temperature_K);
        else if (!overlay) {
            throw std::runtime_error(astra_interval_gap_message("Inbibl",records,group,temperature_K));
        }
    }
    return groups;
}
const Species& resolve_astra_overlay_species(const Species& replacement) {
    return resolve_astra_overlay_species_with_checkpoint(replacement,{});
}
const Species& resolve_astra_overlay_species_with_checkpoint(const Species& replacement,const std::function<void()>& checkpoint) {
    const auto* found=find_astra_overlay_species_with_checkpoint(replacement,checkpoint);
    if(!found)throw std::runtime_error("Incomp: Unknown existing gas with matching charge and atoms");
    return *found;
}
const Species* find_astra_overlay_species_with_checkpoint(const Species& replacement,const std::function<void()>& checkpoint) {
    if(replacement.condensed)return nullptr; // K* adds a phase, never replaces the gas.
    const Species* match=nullptr;
    const auto spelling=formula_spelling(replacement.name);
    for(const auto& candidate:nasa_species()) {
        if(checkpoint)checkpoint();
        if(candidate.condensed || candidate.charge!=replacement.charge || candidate.synthetic)continue;
        if(candidate.atoms!=replacement.atoms || formula_spelling(candidate.name)!=spelling)continue;
        if(match)throw std::runtime_error("Incomp: ambiguous gas identifier");
        match=&candidate;
    }
    return match;
}
std::optional<AstraRecordTerminator> read_astra_terminator(std::string_view token, AstraRecordTerminator allowed) {
    if (token.size() != 6 && token.size() != 3) return std::nullopt;
    const auto word = upper(std::string(token));
    if (word == "ENDEND") return AstraRecordTerminator::endend;
    if (word == "END" && allowed == AstraRecordTerminator::end) return AstraRecordTerminator::end;
    return std::nullopt;
}
bool is_astra_catalog_header_comment(std::string_view tail) {
    if (!tail.empty() && tail.back() == '\r') tail.remove_suffix(1);
    if (std::any_of(tail.begin(),tail.end(),[](unsigned char c){ return c < ' ' && c != '\t'; })) return false;
    const auto is_data = [](std::string_view field) {
        if (field.front() == '<' || field.front() == '[' ||
            (field.front() == '(' && field.find('%') != field.npos)) return true;
        const auto sep = field.find_first_of(",=");
        // Never discard a complete row with a malformed phase or ion prefix.
        if (std::count(field.begin(),field.end(),',') >= 10) return true;
        const auto name = sep!=field.npos && field[sep]=='=' ? trim(field.substr(0,sep)) : astra_field(field.substr(0,sep),false);
        if (astra_condensed_prefix(name) || astra_electron_spelling(name)==AstraElectronSpelling::record ||
            (!name.empty() && (name.front()=='+' || name.front()=='-') && name.find('*')!=std::string::npos)) return true;
        if (!valid_formula(name)) return false;
        if (sep != field.npos) {
            if (field[sep] == '=') return true;
            auto value = trimmed(field.substr(sep+1,field.find(',',sep+1)-sep-1));
            if (!value.empty() && value.front() == '+') value.remove_prefix(1);
            if (!value.empty()) {
                double ignored{};
                const auto parsed = std::from_chars(value.data(),value.data()+value.size(),ignored);
                if (parsed.ptr == value.data()+value.size()) return true;
            }
        } else if (read_astra_terminator(name,AstraRecordTerminator::end)) return true;
        // A valid bare formula can continue on the next line, even before its first comma.
        try { (void)astra_formula_atoms(name); return true; }
        catch (const std::runtime_error&) { return false; }
    };
    bool has_text = false;
    while (!tail.empty()) {
        const auto semi = tail.find(';');
        const auto field = trimmed(tail.substr(0,semi));
        if (!field.empty()) {
            if (is_data(field)) return false;
            has_text = true;
        }
        if (semi == tail.npos) break;
        tail.remove_prefix(semi+1);
    }
    return has_text;
}
std::size_t astra_job_catalog_extent(std::string_view records, AstraRecordTerminator allowed) {
    std::size_t start = 0;
    while ((start = records.find_first_not_of(" \t\r\n",start)) != records.npos) {
        const auto end = records.find_first_of(" \t\r\n,;",start);
        if (read_astra_terminator(records.substr(start,end-start),allowed)) {
            const auto next = records.find_first_not_of(" \t",end);
            if (next != records.npos && (records[next] == '\r' || records[next] == '\n') &&
                records.find_first_not_of(" \t\r\n",next) != records.npos) return end;
            break;
        }
        const auto semi = records.find(';',start);
        if (semi == records.npos) break;
        start = semi+1;
    }
    return records.size();
}
Species astra_species_from_fields(const std::string& raw_id, const std::array<double,10>& v, AstraRecordSource source,
                                 const AstraBasIndex* index) {
    const auto prefix=source==AstraRecordSource::text ? astra_condensed_prefix(raw_id) : 0;
    const bool text_condensed=prefix!=0;
    const auto spelling=source==AstraRecordSource::text ? astra_electron_spelling(raw_id) : AstraElectronSpelling::other;
    const bool electron=spelling==AstraElectronSpelling::record;
    if(source==AstraRecordSource::text && raw_id.find_first_of("\r\n")!=raw_id.npos)
        throw std::runtime_error("Inbibl: запишите название вещества вместе с зарядом и формулой в одной строке.");
    auto id=raw_id.substr(prefix);
    const int charge=electron ? -1 : source==AstraRecordSource::text && !text_condensed ? parse_charge(id) : 0;
    if(!electron && !valid_formula(id)) {
        if(spelling==AstraElectronSpelling::constraint || spelling==AstraElectronSpelling::mistyped_record)
            throw std::runtime_error("Inbibl: для электрона используйте ЭЛ.ГAЗ с латинской A. Остальные буквы должны быть заглавными русскими.");
        if(source==AstraRecordSource::text) {
            if(const auto typo=astra_formula_typo(raw_id))
                throw std::runtime_error("Inbibl: "+raw_id+". "+typo->message);
        }
        throw std::runtime_error("Inbibl: invalid formula");
    }
    const bool binary_condensed=source==AstraRecordSource::binary_condensed || source==AstraRecordSource::binary_condensed_carbon;
    if((source==AstraRecordSource::binary_condensed_carbon && id!="C") ||
       (binary_condensed && !(index ? index->condensed_intervals(id+"(c)") : astra_bas_condensed_intervals(id+"(c)"))))
        throw std::runtime_error("ASTRA.BAS: unsupported condensed species");
    const bool condensed=text_condensed || binary_condensed;
    const auto atoms=electron ? ElementVector{} : source==AstraRecordSource::text ? astra_formula_atoms(id) : formula_atoms(id);
    if(!std::all_of(v.begin(),v.end(),[](double value){return std::isfinite(value);}))
        throw std::runtime_error("Inbibl: invalid numeric field");
    if(v[0]<=0||v[1]<=v[0]||v[1]>1e6)throw std::runtime_error("Inbibl: invalid temperature interval");
    const double k=4.184/gas_constant;
    const auto f1=v[2],f2=v[3],f3=v[4],f4=v[5],f5=v[6],f6=v[7],f7=v[8],hf=v[9];
    const auto enthalpy=checked_add(checked_scale(hf,k),checked_scale(f4,-k*1e4));
    const auto entropy=checked_add(checked_scale(f1,k),checked_scale(f2,k*(1-std::log(10000.))));
    // The ideal gas pressure conversion does not apply to a condensed phase.
    const double s0=condensed ? entropy : checked_add(entropy,std::log(101325./100000.));
    std::array<double,9> c{checked_scale(f3,k*2e8),0,checked_scale(f2,k),checked_scale(f5,k*2e-4),checked_scale(f6,k*6e-8),checked_scale(f7,k*12e-12),0,enthalpy,s0};
    const auto name=electron ? "e-" : condensed ? id+"(c)" : charge ? id+ion_suffix(charge) : id;
    return {name,atoms,condensed,{{v[0],v[1],c}},false,0,source==AstraRecordSource::text ? astra_text_reference : bas_reference,charge};
}
const Species& astra_default_electron() {
    // The automatic ASTRA.4/pc electron uses Phi = f1 + f2 ln(x) + f4/x,
    // x = T/10000. Use the same standard pressure conversion as text fits.
    static const Species electron=[] {
        auto row=astra_species_from_fields("ЭЛ.ГAЗ",{1,100000,17.471,4.9682,0,0.1456,0,0,0,0},AstraRecordSource::text);
        row.reference=astra_electron_reference;
        return row;
    }();
    return electron;
}

AstraThermoBlock parse_astra_thermo_block(const std::string& records, AstraRecordTerminator allowed,
                                         std::vector<std::string>* warnings, bool inbibl_header) {
    // The marker is not known when reporting a malformed record.
    const std::string source=inbibl_header || allowed==AstraRecordTerminator::endend ? "Inbibl" : "Incomp";
    if(records.size()>1024*1024)throw std::runtime_error(source+": data exceeds 1 MiB");
    if(allowed!=AstraRecordTerminator::end && allowed!=AstraRecordTerminator::endend)
        throw std::runtime_error("ASTRA thermodynamics: invalid terminator");
    std::vector<Species> result;size_t pos=0;
    while(true) {
        const auto semi=records.find(';',pos);
        if(semi==std::string::npos) {
            const auto marker = read_astra_terminator(trim(std::string_view(records).substr(pos)),allowed);
            if(!marker)
                throw std::runtime_error(source+(allowed==AstraRecordTerminator::end?": expected END or ENDEND after records":": expected ENDEND after records"));
            (void)group_astra_records(result,false,{},nullptr,warnings);
            return {std::move(result), *marker};
        }
        auto row=std::string_view(records).substr(pos,semi-pos);pos=semi+1;
        // Count every required field, including empty ones. Only separators
        // following the tenth number can be ignored before the semicolon.
        std::array<std::string,11> fields;
        size_t count=0;
        while(count<fields.size()) {
            const auto comma=row.find(',');
            fields[count]=astra_field(row.substr(0,comma),count!=0);
            ++count;
            if(comma==row.npos) {row={};break;}
            row.remove_prefix(comma+1);
        }
        try {
            if(count!=fields.size() || row.find_first_not_of(", \t\r\n")!=row.npos)
                throw std::runtime_error("expected formula and ten numeric fields");
            if(result.size()>=max_astra_thermo_records)throw std::runtime_error("too many species records");
            std::array<double,10> v{};
            for(size_t i=0;i<v.size();++i)v[i]=number(fields[i+1]);
            result.push_back(astra_species_from_fields(fields.front(),v,AstraRecordSource::text));
        } catch(const std::runtime_error& error) {
            std::string_view detail=error.what();
            constexpr std::string_view prefix="Inbibl: ";
            if(detail.substr(0,prefix.size())==prefix)detail.remove_prefix(prefix.size());
            throw std::runtime_error(source+": запись "+std::to_string(result.size()+1)+" — "+std::string(detail));
        }
    }
}
std::vector<Species> parse_astra_thermo_records(const std::string& records, AstraRecordTerminator terminator) {
    return parse_astra_thermo_block(records,terminator).species;
}
}
