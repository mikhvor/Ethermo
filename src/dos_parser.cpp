#include "dos_parser.hpp"
#include "dos_coordinate.hpp"
#include "astra_thermo.hpp"
#include "formula_spelling.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cctype>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace ethermo {
namespace {
std::string upper(std::string s) {
    for(char& c:s) if(c>='a'&&c<='z') c=static_cast<char>(c-'a'+'A');
    return s;
}
double molar_mass(const ElementVector& a,std::string_view astra_formula={}) {
    double m=0; for(size_t i=0;i<a.size();i++) if(a[i]>0) {
        const auto mass=atomic_mass_g_mol(i);
        if(!mass) {
            std::string message="Atomic mass unavailable for "+std::string(element_symbols[i]);
            if(element_symbols[i]=="No" && !astra_formula.empty()) {
                message+=". В формуле "+std::string(astra_formula)+" сочетание No означает нобелий. "
                         "Для азота и кислорода укажите N1O";
                // Only suggest a complete spelling when there is a single
                // occurrence. In MnONo, for example, the first NO spans Mn and O.
                const auto letters=upper(std::string(astra_formula));
                const auto pos=letters.find("NO");
                if(pos!=std::string::npos && pos==letters.rfind("NO") && letters.size()>2) {
                    std::string corrected(astra_formula);
                    const bool next_symbol=pos+2<letters.size() && letters[pos+2]>='A' && letters[pos+2]<='Z';
                    corrected.replace(pos,2,next_symbol ? "N1O1" : "N1O");
                    message+=". Проверьте запись "+corrected;
                }
                message+=".";
            }
            throw std::runtime_error(message);
        }
        m+=a[i]*(*mass);
    }
    if(!std::isfinite(m)||m<=0) throw std::runtime_error("Invalid or unrepresentable molar mass");
    return m;
}

// ASTRA first forms 1 kg from the percentage components, then adds the bracketed moles.
double add_mixed_elements(const ElementVector& supplied, ElementVector& inventory,
                          std::vector<DosComponent>& components) {
    double input_mass_kg = 1;
    for(size_t i=0;i<supplied.size();++i) if(supplied[i]>0) {
        const auto mass = atomic_mass_g_mol(i);
        if(!mass) throw std::runtime_error("Atomic mass unavailable for "+std::string(element_symbols[i]));
        input_mass_kg += supplied[i] * (*mass / 1000);
    }
    if(!std::isfinite(input_mass_kg)) throw std::runtime_error("Mixed input mass cannot be represented");
    for(size_t i=0;i<inventory.size();++i) {
        const double sum = inventory[i] + supplied[i];
        if(inventory[i]>0 && supplied[i]>0 && (sum==inventory[i] || sum==supplied[i]))
            throw std::runtime_error("Mixed elemental contribution cannot be represented");
        inventory[i] = sum / input_mass_kg;
        if(!std::isfinite(inventory[i]) || (sum>0 && inventory[i]==0))
            throw std::runtime_error("Normalized mixed element amount cannot be represented");
    }
    for(auto& c:components) if(c.normalized_percent>0) {
        c.normalized_percent /= input_mass_kg;
        if(c.normalized_percent==0) throw std::runtime_error("Normalized mixed mass fraction cannot be represented");
    }
    return input_mass_kg;
}

std::optional<size_t> insensitive_element(const std::string& symbol) {
    const auto target=upper(symbol);
    for(size_t i=0;i<element_count;++i) if(upper(std::string(element_symbols[i]))==target) return i;
    return std::nullopt;
}
bool digit(char c) { return c>='0'&&c<='9'; }
std::string directive_name(const std::string& abbreviation) {
    static const std::set<std::string> known={"INSI","INTE","LIST","STEP","PRSI","PRTE","PRFULL","PRDOM","ION","NOION","PRM","PRP","PRR","PRC","PR0","DIF","INBIBL","INCOMP","NOSOL","FREX","SHOCK","CONTR","LAST"};
    static const std::set<std::string> supported={"ION","NOION","INSI","INTE","PRSI","PRTE","PRM","PRR","PRP","PRC","PR0","PRFULL","PRDOM","STEP","LIST","CONTR","LAST","DIF","SHOCK","FREX","NOSOL"};
    if(abbreviation.size()<3) throw std::runtime_error(
        "directive abbreviation must have at least three letters. Проверьте написание команды. Первые три буквы должны быть на одной строке.");
    std::string match;
    for(const auto& item:known) if(item.compare(0,abbreviation.size(),abbreviation)==0) {
        if(!match.empty()) throw std::runtime_error("ambiguous directive "+abbreviation);
        match=item;
    }
    if(match.empty() || !supported.count(match)) throw std::runtime_error("unsupported directive "+abbreviation);
    return match;
}
bool abbreviation_of(const std::string& prefix,const std::string& full) {
    return prefix.size()>=3 && prefix.size()<=full.size() && full.compare(0,prefix.size(),prefix)==0;
}
struct AstraHeader {
    struct Selector { std::size_t begin,end; };
    std::optional<Selector> incomp,inbibl;
    std::optional<AstraRecordTerminator> terminator;
    bool noion{},nosol{};

    bool skip_selector(std::size_t& pos) const {
        if(incomp && pos==incomp->begin)pos=incomp->end;
        else if(inbibl && pos==inbibl->begin)pos=inbibl->end;
        else return false;
        return true;
    }
};
// DOS recognizes a directive by at least three letters on the same
// line. A continuation can finish that name but cannot change its prefix.
std::string directive_token(const std::string& text,size_t& pos,size_t end) {
    const auto letter=[](char c){return (c>='A'&&c<='Z')||(c>='a'&&c<='z');};
    std::string token;
    while(pos<end) {
        // The catalog scan and the full parser must both skip line
        // breaks after '<', before the three-letter prefix starts.
        const bool inside_prefix=!token.empty() && token.size()<3;
        const auto next=text.find_first_not_of(inside_prefix?" \t":" \t\r\n",pos);
        if(next>=end)break;
        // The zero in Pr0 follows the same spacing and line-break
        // rules as the third letter of the other directives.
        if(text[next]=='0' && token.size()==2 && upper(token)=="PR") {
            pos=next+1;
            return "PR0";
        }
        if(!letter(text[next]))break;
        token+=text[next];
        pos=next+1;
    }
    return upper(std::move(token));
}
class Parser {
    const std::string& s; size_t pos{};
    DosFormulaSyntax syntax;
    std::vector<size_t>* number_breaks;
    std::vector<size_t>* temperature_breaks;
public:
    Parser(const std::string& input,DosFormulaSyntax formula_syntax,std::vector<size_t>* breaks,
           std::vector<size_t>* temperatures=nullptr)
        :s(input),syntax(formula_syntax),number_breaks(breaks),temperature_breaks(temperatures) {}
    [[noreturn]] void fail(const std::string& msg) const {
        size_t line=1,col=1;
        // Input has been decoded to UTF-8 before parsing. Count each Unicode
        // code point once, not once per continuation byte (tabs count once).
        for(size_t i=0;i<pos&&i<s.size();++i) {
            const auto byte=static_cast<unsigned char>(s[i]);
            if(byte=='\n') {++line;col=1;}
            else if((byte&0xC0)!=0x80) ++col;
        }
        throw std::runtime_error("line "+std::to_string(line)+", column "+std::to_string(col)+": "+msg);
    }
    bool electron_name(std::string_view value) const {
        const auto spelling=astra_electron_spelling(value);
        if(spelling==AstraElectronSpelling::record || spelling==AstraElectronSpelling::mistyped_record)
            fail("Для DEL и FIX укажите e- или эл.газ с русской «а». Имя ЭЛ.ГAЗ с латинской A используется в таблице.");
        return spelling==AstraElectronSpelling::constraint;
    }
    void ws() { while(pos<s.size()&&(s[pos]==' '||s[pos]=='\t'||s[pos]=='\r'||s[pos]=='\n')) ++pos; }
    bool take(char c) { ws(); if(pos<s.size()&&s[pos]==c){++pos;return true;} return false; }
    void expect(char c) { if(!take(c)) fail(std::string("expected '")+c+"'"); }
    std::string name(bool allow_line_breaks = false) {
        ws(); std::string result;
        const auto letter=[](char c){return (c>='A'&&c<='Z')||(c>='a'&&c<='z');};
        while(pos<s.size() && letter(s[pos])) {
            result+=s[pos++];
            const auto next=s.find_first_not_of(allow_line_breaks ? " \r\n" : " ",pos);
            if(next<s.size() && letter(s[next]))pos=next;
        }
        if(result.empty()) fail("expected identifier"); return upper(result);
    }
    // The nozzle examples in INSTR.DOC use Latin KP. The surrounding
    // prose also contains Cyrillic КР, which DOS rejects even in a list.
    void check_nozzle_kp() {
        const auto start=pos;
        const bool russian_k=s.compare(start,2,"К")==0 || s.compare(start,2,"к")==0;
        if(!russian_k && (start==s.size() || (s[start]!='K' && s[start]!='k')))return;
        const auto second=s.find_first_not_of(" \r\n\t",start+(russian_k?2:1));
        if(second==s.npos)return;
        const bool russian_p=s.compare(second,2,"Р")==0 || s.compare(second,2,"р")==0;
        if(!russian_p && (!russian_k || (s[second]!='P' && s[second]!='p')))return;
        const auto end=s.find_first_not_of(" \r\n\t",second+(russian_p?2:1));
        if(end!=s.npos && s[end]!=',' && s[end]!=';')return;
        pos=russian_k?start:second;
        fail("Кириллическая буква «"+s.substr(pos,2)+"» в обозначении горла сопла. Введите KP латинскими буквами.");
    }
    void note_number_breaks(size_t begin,size_t end) {
        if(number_breaks)
            for(size_t i=begin;i<end;++i)
                if(s[i]=='\n' && (number_breaks->empty() || number_breaks->back()<i))number_breaks->push_back(i);
    }
    double number(std::string* literal=nullptr) {
        ws(); std::string token;
        const auto start=pos;
        bool wrapped = false;
        bool exponent = false;
        const auto spaces = [&]() {
            while (pos < s.size()) {
                const char c = s[pos];
                if (c != ' ') {
                    if (exponent || (c != '\r' && c != '\n')) break;
                    wrapped = true;
                }
                ++pos;
            }
        };
        const auto digits=[&]() {bool any=false;while(pos<s.size() && digit(s[pos])) {token+=s[pos++];any=true;spaces();}return any;};
        if(pos<s.size()&&(s[pos]=='+'||s[pos]=='-')) {token+=s[pos++];spaces();}
        bool have=digits();
        if(pos<s.size()&&s[pos]=='.') {token+=s[pos++];spaces();have=digits()||have;}
        if(!have) fail("expected decimal number");
        if(pos<s.size()&&(s[pos]=='e'||s[pos]=='E')) {
            // Exponent notation is an Ethermo extension and belongs on one line.
            if (wrapped) fail("line break in exponent notation");
            exponent = true;
            token+=s[pos++];spaces();
            if(pos<s.size()&&(s[pos]=='+'||s[pos]=='-')){token+=s[pos++];spaces();}
            if(!digits())fail("invalid exponent");
        }
        double v{}; const char* b=token.data(); const char* e=b+token.size();
        if(*b=='+') ++b;
        auto result=std::from_chars(b,e,v,std::chars_format::general);
        if(result.ec!=std::errc{}||result.ptr!=e||!std::isfinite(v)) fail("number out of range");
        if(v==0) { bool nonzero=false; for(char c:token) {if(c=='e'||c=='E')break;if(c>='1'&&c<='9')nonzero=true;} if(nonzero)fail("number underflow"); }
        if(number_breaks) {
            // Column 76 can hide the first or last digit even if the
            // remaining token is a valid number. peek() may already have
            // consumed the gap after '=' or the amount separator in FIX.
            const auto before=start ? s.find_last_not_of(" \t\r\n",start-1) : std::string::npos;
            if(before!=std::string::npos && s[before]!=',' && (digit(s[start]) || s[start]=='.'))
                note_number_breaks(before+1,start);
            const auto next=s.find_first_not_of(" \t\r\n",pos);
            note_number_breaks(start,next==std::string::npos?s.size():next);
        }
        if(literal)*literal=std::move(token);
        return v;
    }
    // In FIX, '-' separates the amount unless it belongs to a charge or
    // coefficient. Inspect the input before formula_character removes gaps.
    bool fix_exponent_minus() const {
        const auto marker=s.find_last_not_of(' ',pos-1);
        if(marker==std::string::npos || marker==0 || (s[marker]!='e' && s[marker]!='E'))return false;
        const auto mantissa=s.find_last_not_of(' ',marker-1);
        const auto first=s.find_first_not_of(' ',pos+1);
        if(mantissa==std::string::npos || first>=s.size() || !digit(s[first]))return false;
        // A trailing decimal point is legal before the exponent (K10.E-1).
        const auto last=s[mantissa]=='.' && mantissa>0 ? s.find_last_not_of(' ',mantissa-1) : mantissa;
        if(last==std::string::npos || !digit(s[last]))return false;
        // A compact exponent already allowed a wrap after its first digit.
        // Keep that spelling, but accept new spaced exponents on one line only.
        if(mantissa==pos-2 && first==pos+1)return true;
        auto end=first+1;
        while(end<s.size() && (digit(s[end]) || s[end]==' '))++end;
        const auto next=s.find_first_not_of(" \t\r\n",end);
        return next==std::string::npos || !digit(s[next]);
    }
    // A clipped coefficient can look complete: He2 followed by Ar on
    // the next line also prints this way when column 76 contained a zero.
    bool unpaired_formula_letter=false;
    void formula_character(std::string& result) {
        const char c=s[pos++];
        result+=c;
        const auto gap=pos;
        ws();
        if(!number_breaks)return;
        // ASTRA pairs adjacent letters from the start of each run. Single
        // letters must have an index before another element. In CaT|i the
        // preceding pair is Ca, so the gap cannot split off an At atom.
        const auto letter=[](char v){return (v>='a' && v<='z') || (v>='A' && v<='Z');};
        unpaired_formula_letter=letter(c) && (result.size()==1 || !unpaired_formula_letter);
        if(gap==pos || pos==s.size())return;
        const char next=s[pos];
        // Leave the sign and the final digit of a charge prefix alone.
        if(next=='*' || s.compare(pos,astra_printed_star.size(),astra_printed_star)==0)return;
        // A whole subscript can disappear between two element symbols
        // (He2Ar) or immediately before a formula delimiter (FIX=H2-.1).
        // A split inside Ar or He cannot hide an index between A/r or H/e.
        const auto index_at_gap=[&] {
            if(!letter(c) || s.find_first_not_of(" \t",gap)==pos)return false;
            if(unpaired_formula_letter && !insensitive_element(std::string(1,c)))return false;
            if(!letter(next))return true;
            const auto after=s.find_first_not_of(" \t\r\n",pos+1);
            // H|e2Ar may also be H1e2Ar in the original file.
            if((next=='e' || next=='E') && after!=s.npos && digit(s[after]))return true;
            if(after==s.npos || !letter(s[after]))return bool(insensitive_element(std::string(1,next)));
            return bool(insensitive_element(std::string{next,s[after]}));
        };
        const bool exponent_sign=(c=='+' || c=='-') && result.size()>1;
        const bool decimal=c=='.' && result.size()>1 && digit(result[result.size()-2]);
        if(digit(c) || decimal || ((letter(c) || exponent_sign) && (digit(next) || next=='.')) || index_at_gap())
            note_number_breaks(gap,pos);
    }
    void check_formula_letters(size_t start,size_t end) {
        if(const auto typo=astra_formula_typo(std::string_view(s).substr(start,end-start))) {
            pos=start+typo->offset;
            fail(typo->message);
        }
    }
    std::string formula() {
        ws(); std::string result;
        const auto start=pos;
        while(pos<s.size() && s[pos]!=')' && s[pos]!='[')formula_character(result);
        check_formula_letters(start,pos);
        if(result.empty()) fail("expected formula"); return result;
    }
    bool done() { ws(); return pos==s.size(); }
    // Called only after a complete field. Extra commas are valid before
    // the job terminator, never between assignments or list values.
    bool next_assignment() {
        if(take(';'))return false;
        expect(',');
        const auto next=peek();
        if(next!=',' && next!=';')return true;
        const auto first_empty=pos;
        while(take(',')) {}
        if(take(';'))return false;
        pos=first_empty;
        fail("empty assignment or list item");
    }
    char peek() {ws();return pos<s.size()?s[pos]:'\0';}
    void metadata() {
        ws();
        while (pos < s.size() && s[pos] != ',' && s[pos] != ';') {
            const auto c = static_cast<unsigned char>(s[pos]);
            if (c == '\t') {
                // Indentation before a field separator is outside the label.
                const auto next = s.find_first_not_of(" \t\r\n", pos);
                if (next < s.size() && (s[next] == ',' || s[next] == ';')) return;
            }
            if ((c < ' ' && c != '\r' && c != '\n') || c == '=') fail("invalid metadata");
            ++pos;
        }
    }
    DosJob parse(const AstraHeader* catalog=nullptr);
};
}

static ElementVector parse_formula_composition(const std::string& f,DosFormulaSyntax syntax,
                                                std::vector<size_t>* order=nullptr) {
    if(f.empty()) throw std::runtime_error("Empty formula");
    ElementVector a{}; size_t p=0;
    std::string corrected;
    size_t last=0;
    while(p<f.size()) {
        std::string symbol;
        if(syntax==DosFormulaSyntax::astra) {
            if(!std::isalpha(static_cast<unsigned char>(f[p])) || static_cast<unsigned char>(f[p])>=128)
                throw std::runtime_error("Expected element symbol in ASTRA formula");
            symbol+=f[p++];
            if(p<f.size() && ((f[p]>='A'&&f[p]<='Z') || (f[p]>='a'&&f[p]<='z')) && insensitive_element(symbol+f[p])) symbol+=f[p++];
        } else {
            if(f[p]<'A'||f[p]>'Z') throw std::runtime_error("Expected uppercase element symbol in formula");
            symbol+=f[p++];
            if(p<f.size() && f[p]>='a' && f[p]<='z') symbol+=f[p++];
            // In KRb the R begins Rb, even though KR alone can mean Kr.
            else if(p<f.size() && f[p]>='A' && f[p]<='Z' && !(p+1<f.size() && f[p+1]>='a' && f[p+1]<='z') &&
                    !element_index(std::string(1,f[p])) && insensitive_element(symbol+f[p]))
                symbol+=static_cast<char>(f[p++]-'A'+'a');
        }
        const auto k=syntax==DosFormulaSyntax::astra?insensitive_element(symbol):element_index(symbol);
        if(!k) throw std::runtime_error("Unknown element symbol: "+symbol);
        size_t start=p; while(p<f.size()&&digit(f[p])) ++p;
        if(p<f.size()&&f[p]=='.') { ++p; while(p<f.size()&&digit(f[p])) ++p; }
        if(p>start&&p<f.size()&&(f[p]=='e'||f[p]=='E')) {
            size_t exponent=p+1;
            const bool sign=exponent<f.size()&&(f[exponent]=='+'||f[exponent]=='-');
            if(sign) ++exponent;
            if(exponent<f.size()&&digit(f[exponent])) {
                p=exponent+1; while(p<f.size()&&digit(f[p]))++p;
            } else if(sign || exponent==f.size()) throw std::runtime_error("Invalid formula exponent");
            // Otherwise E begins the next element, e.g. Er, Eu or Es.
        }
        double n=1;
        if(start<p) { const char* b=f.data()+start; const char* e=f.data()+p; auto r=std::from_chars(b,e,n,std::chars_format::general); if(r.ec!=std::errc{}||r.ptr!=e||!std::isfinite(n)||n<=0)throw std::runtime_error("Invalid formula coefficient"); }
        if(syntax==DosFormulaSyntax::astra && symbol.size()==1 && start==p && p<f.size()) {
            // Complete the example for the diagnostic only (KOH needs two
            // explicit ones). Never use this spelling to calculate a feed.
            corrected.append(f,last,p-last);
            corrected+='1';
            last=p;
        }
        if(order)order->push_back(*k);
        const double previous=a[*k], sum=previous+n;
        if(!std::isfinite(sum))throw std::runtime_error("Formula overflow");
        if(previous>0 && (sum==previous || sum==n))throw std::runtime_error("Formula elemental contribution cannot be represented");
        a[*k]=sum;
    }
    if(!corrected.empty()) {
        corrected.append(f,last);
        throw std::runtime_error("В формуле "+f+" после однобуквенного символа перед следующим элементом "
                                 "нужен индекс. Если атом один, укажите 1. Проверьте запись "+corrected+".");
    }
    return a;
}
static ElementVector parse_formula(const std::string& f,DosFormulaSyntax syntax) {
    auto atoms=parse_formula_composition(f,syntax);
    molar_mass(atoms,syntax==DosFormulaSyntax::astra ? std::string_view(f) : std::string_view{});
    return atoms;
}
ElementVector formula_atoms(const std::string& f) {return parse_formula(f,DosFormulaSyntax::conventional);}
ElementVector astra_formula_atoms(const std::string& f) {return parse_formula(f,DosFormulaSyntax::astra);}

AstraFormulaIdentity astra_formula_identity(const std::string& formula) {
    AstraFormulaIdentity key;
    key.first=formula_spelling(formula);
    parse_formula_composition(formula,DosFormulaSyntax::astra,&key.second);
    return key;
}

bool dos_product_name_matches(const Species& row,const std::string& formula) {
    if(!catalog_formula_matches(row.name,row.condensed,row.charge,formula_spelling(formula)))return false;
    if(row.reference!=astra_text_reference)return true;
    const auto name=row.name.substr(0,row.name.find_first_of("(+-"));
    if(name==formula)return true;
    // Removing unit indices erases the difference between CoC1O and
    // C1O1Co, even though these rows have exactly the same inventory.
    // The catalog can also rename a replacement to its NASA or BAS label.
    std::vector<size_t> expected,actual;
    parse_formula_composition(formula,DosFormulaSyntax::astra,&expected);
    for(const auto syntax:{DosFormulaSyntax::astra,DosFormulaSyntax::conventional}) {
        actual.clear();
        try {
            if(parse_formula_composition(name,syntax,&actual)==row.atoms)return expected==actual;
        } catch(const std::runtime_error&) {
            // A catalog label such as CH4 needs conventional tokenization.
        }
    }
    return false;
}

std::string grouped_astra_formula(const std::string& formula) {
    std::vector<size_t> order;
    const auto atoms=parse_formula_composition(formula,DosFormulaSyntax::astra,&order);
    const auto end=std::unique(order.begin(),order.end());
    if(end==order.end())return {};
    order.erase(end,order.end());
    std::array<bool,element_count> seen{};
    std::string result;
    for(const auto i:order) {
        // Keep separate runs distinct, e.g. CH3OCH3 cannot be regrouped
        // into a formula for a different isomer.
        if(seen[i] || atoms[i]!=std::floor(atoms[i]) || atoms[i]>std::numeric_limits<unsigned>::max())return {};
        seen[i]=true;
        result+=element_symbols[i];
        if(atoms[i]!=1 || (element_symbols[i].size()==1 && i!=order.back()))
            result+=std::to_string(static_cast<unsigned>(atoms[i]));
    }
    return result;
}

std::string astra_formula_from_conventional(const std::string& formula) {
    const auto atoms=formula_atoms(formula);
    try {
        if (astra_formula_atoms(formula)==atoms) return formula;
    } catch (const std::runtime_error&) {
        // A valid conventional formula may require explicit coefficients in ASTRA.
    }
    std::ostringstream text;
    text.imbue(std::locale::classic());
    text<<std::setprecision(std::numeric_limits<double>::max_digits10);
    for (std::size_t i=0; i<atoms.size(); ++i)
        if (atoms[i]>0) text<<element_symbols[i]<<atoms[i];
    auto encoded=text.str();
    if (astra_formula_atoms(encoded)!=atoms)
        throw std::runtime_error("Cannot represent conventional formula in ASTRA syntax");
    return encoded;
}

// Signed ASTRA.4/pc ALPHA coefficients, not the charge or phase of a product.
// See docs/research/dos-alpha-series.md for the DOSBox checks.
static int astra_fuel_valence(std::string_view element) {
    static constexpr std::pair<std::string_view,int> values[]={
        {"O",-2},
        {"F",-1}, {"Cl",-1}, {"Br",-1}, {"I",-1},
        {"He",0}, {"N",0}, {"Ne",0}, {"Ar",0}, {"Kr",0}, {"Xe",0}, {"Rn",0},
        {"H",1}, {"Li",1}, {"Na",1}, {"K",1}, {"Rb",1}, {"Ag",1}, {"Cs",1}, {"Pu",1},
        {"Be",2}, {"Mg",2}, {"Ca",2}, {"Cu",2}, {"Zn",2}, {"Sr",2}, {"Cd",2}, {"Ba",2}, {"Hg",2},
        {"B",3}, {"Al",3}, {"Cr",3}, {"Fe",3}, {"Co",3}, {"Ni",3}, {"Ga",3}, {"Y",3}, {"In",3},
        {"La",3}, {"Ce",3}, {"Pr",3}, {"Nd",3}, {"Pm",3}, {"Sm",3}, {"Eu",3}, {"Gd",3}, {"Tb",3},
        {"Dy",3}, {"Ho",3}, {"Er",3}, {"Tm",3}, {"Yb",3}, {"Lu",3}, {"Tl",3}, {"Th",3}, {"U",3},
        {"C",4}, {"Si",4}, {"S",4}, {"Sc",4}, {"Ti",4}, {"Ge",4}, {"Se",4}, {"Zr",4}, {"Pd",4},
        {"Sn",4}, {"Sb",4}, {"Te",4}, {"Hf",4}, {"Pb",4},
        {"P",5}, {"V",5}, {"As",5}, {"Nb",5}, {"Ta",5}, {"Bi",5},
        {"Mo",6}, {"W",6},
        {"Mn",7},
    };
    for(const auto& [symbol,value]:values)if(symbol==element)return value;
    throw std::runtime_error("FUEL/OX: неизвестна валентность ASTRA для "+std::string(element));
}

double dos_component_energy(const std::vector<DosComponent>& components,double percent_sum) {
    // Keep the low parts of the rounded mass-weighted contributions. A
    // small term may become the entire result when two large terms cancel.
    const auto add=[](std::vector<double>& parts,double value) {
        size_t used=0;
        for(double term:parts) {
            if(std::abs(value)<std::abs(term))std::swap(value,term);
            const double sum=value+term;
            if(!std::isfinite(sum))throw std::runtime_error("mixture energy overflow");
            const double error=term-(sum-value);
            if(error!=0)parts[used++]=error;
            value=sum;
        }
        parts.resize(used);
        if(value!=0)parts.push_back(value);
    };
    std::vector<double> parts;
    double positive=0,negative=0;
    for(const auto& c:components) {
        if(!c.enthalpy_kJ_kg)throw std::runtime_error("missing component energy");
        if(c.original_percent==0 || *c.enthalpy_kJ_kg==0)continue;
        const double term=(c.original_percent/percent_sum)*(*c.enthalpy_kJ_kg);
        if(!std::isfinite(term) || term==0)
            throw std::runtime_error("component energy contribution cannot be represented");
        add(parts,term);
        auto& smallest=term>0 ? positive : negative;
        if(!smallest || std::abs(term)<std::abs(smallest))smallest=term;
    }
    const double energy=std::accumulate(parts.begin(),parts.end(),0.);
    // The final rounded energy must still respond to each contribution.
    // By monotonicity only the smallest term of each sign needs testing.
    for(double term:{positive,negative})if(term!=0) {
        auto rest=parts;
        add(rest,-term);
        if(std::accumulate(rest.begin(),rest.end(),0.)==energy)
            throw std::runtime_error("component energy contribution cannot be represented in mixture sum");
    }
    if(!std::isfinite(energy*1000))throw std::runtime_error("mixture energy cannot be converted to joules");
    return energy;
}

DosFuelPoint calculate_dos_fuel_point(const DosFuelComponent& fuel,const DosFuelComponent& oxidizer,double alpha) {
    const auto fail=[](const char* message) -> void { throw std::runtime_error(message); };
    for(const auto* component:{&fuel,&oxidizer})
        if(component->density && (!component->energy_kJ_kg || !std::isfinite(*component->density) || *component->density<0))
            fail("Invalid FUEL/OX density");
    const auto& f=fuel.atoms;const auto& ox=oxidizer.atoms;
    for(size_t k=0;k<element_count;++k) {
        if(!std::isfinite(f[k]) || !std::isfinite(ox[k]) || f[k]<0 || ox[k]<0)fail("Invalid FUEL/OX elemental amount");
    }
    const auto product=[&](double a,double b) {
        const double value=a*b;
        if(!std::isfinite(value) || (a!=0 && b!=0 && value==0))fail("ALPHA contribution cannot be represented");
        return value;
    };
    const auto sum=[&](double a,double b) {
        const double value=a+b;
        if(!std::isfinite(value) || (a!=0 && b!=0 && (value==a || value==b)))fail("ALPHA contribution cannot be represented in sum");
        return value;
    };
    // Use oxygen equivalents to retain the original arithmetic for CHON.
    // Sum each sign separately so near cancellation cannot change the role
    // of a component based on the order of its elements.
    const auto oxygen_balance=[&](const ElementVector& atoms) {
        double required=0,supplied=0;
        for(size_t k=0;k<element_count;++k)if(atoms[k]>0) {
            const int v=astra_fuel_valence(element_symbols[k]);
            if(v>0)required=sum(required,product(0.5*v,atoms[k]));
            if(v<0)supplied=sum(supplied,product(-0.5*v,atoms[k]));
        }
        const double balance=sum(required,-supplied);
        const double magnitude=std::max(required,supplied);
        if(magnitude>0 && std::abs(balance)/magnitude<=8*std::numeric_limits<double>::epsilon())
            fail("ALPHA valence sum is too close to zero to determine its sign safely");
        return balance;
    };
    const double demand=oxygen_balance(f), oxidizer_balance=oxygen_balance(ox);
    if(demand<=0)fail("FUEL must have a positive sum of ASTRA valences");
    if(oxidizer_balance>=0)fail("OX must have a negative sum of ASTRA valences");
    const double available=-oxidizer_balance;
    const double fm=molar_mass(f),om=molar_mass(ox);
    if(!std::isfinite(alpha)||alpha<=0)fail("ALPHA must be positive");
    const double n=product(alpha,demand)/available, ox_mass=product(n,om), r=ox_mass/fm;
    if(!std::isfinite(n)||n<=0||!std::isfinite(r)||r<=0)fail("ALPHA mixture ratio cannot be represented");
    const double mass=sum(fm,ox_mass), scale=1000/mass;
    if(!std::isfinite(scale)||scale<=0)fail("ALPHA mixture mass cannot be represented");
    DosFuelPoint point;point.alpha=alpha;point.oxidizer_fuel_ratio=r;
    for(size_t k=0;k<element_count;++k) {
        const double amount=product(sum(f[k],product(n,ox[k])),scale);
        point.elements[k]=amount;
    }
    if(fuel.energy_kJ_kg && oxidizer.energy_kJ_kg) {
        const double wf=fm/mass, wo=ox_mass/mass;
        if(wf<=0 || wo<=0)fail("ALPHA mass fraction cannot be represented");
        const double hf=product(wf,*fuel.energy_kJ_kg), ho=product(wo,*oxidizer.energy_kJ_kg);
        const double h=sum(hf,ho);
        if(!std::isfinite(h*1000))fail("ALPHA mixture energy cannot be represented");point.energy_kJ_kg=h;
    }
    return point;
}


std::vector<std::string> dos_default_candidates() {return {"O2","H2","H2O","H","O","OH","CO","CO2","CH4","N2","N","NO","NO2","NH3"};}

static std::vector<std::string> select_candidates(const ElementVector& atoms, double lo, double hi, bool gas_only, const std::vector<Species>& data, bool ionized, const CalculationBudget* budget=nullptr,
        const std::vector<std::pair<std::string,double>>* ws_fixed=nullptr,
        const std::vector<std::string>* excluded=nullptr,const std::vector<std::string>* segmented_gases=nullptr) {
    const bool strict_gas_coverage=ws_fixed!=nullptr;
    const auto checkpoint=[&](){if(budget)budget->checkpoint();};checkpoint();
    std::vector<std::string> names;
    std::vector<const Species*> partial;
    std::set<double> boundaries;
    for (const auto& species : data) {
        checkpoint();
        if (species.synthetic || (!ionized && species.charge!=0) || (gas_only && species.condensed) || (excluded && std::find(excluded->begin(),excluded->end(),species.name)!=excluded->end())) continue;
        if (!dos_species_compatible(species.atoms,atoms)) continue;
        if(species.charge!=0 && species.condensed) throw std::runtime_error("Ionized condensed phases are unsupported: "+species.name);
        if(segmented_gases && !species.condensed &&
           std::find(segmented_gases->begin(),segmented_gases->end(),species.name)!=segmented_gases->end()) {
            names.push_back(species.name);
            continue;
        }
        auto ranges=species.intervals;
        std::sort(ranges.begin(),ranges.end(),[](const Interval& a,const Interval& b){return a.minimum_K<b.minimum_K;});
        if(lo<hi && (!gas_only || strict_gas_coverage))for(const auto& range:ranges) {
            checkpoint();
            if(std::isfinite(range.minimum_K) && range.minimum_K>lo && range.minimum_K<hi)boundaries.insert(range.minimum_K);
            if(std::isfinite(range.maximum_K) && range.maximum_K>lo && range.maximum_K<hi)boundaries.insert(range.maximum_K);
        }
        double covered=lo; bool started=false;
        for (const auto& range:ranges) {
            checkpoint();
            if(range.maximum_K<covered) continue;
            if(range.minimum_K>covered) break;
            started=true; covered=std::max(covered,range.maximum_K);
            if(covered>=hi) break;
        }
        if(started && covered>=hi) names.push_back(species.name);
        else if(lo<hi && (!gas_only || strict_gas_coverage)) {
            // Silently omitting a species available for only part of an HP
            // bracket can produce a false equilibrium. Until temperature-
            // dependent HP selection is implemented, reject such a bracket.
            const bool overlaps=std::any_of(ranges.begin(),ranges.end(),[&](const Interval& r){
                checkpoint();
                return r.maximum_K>=lo && r.minimum_K<=hi;
            });
            if(overlaps)partial.push_back(&species);
        }
    }
    if(!partial.empty()) {
        // Build a bounded complete diagnostic. If it does not fit, report
        // explicitly that details could not be displayed; never silently
        // drop entries or relax the full-bracket coverage requirement.
        constexpr size_t limit=16384;
        std::string message;bool truncated=false;
        const auto append=[&](const std::string& part) {
            if(truncated)return;
            if(part.size()>limit-message.size()){truncated=true;return;}
            message+=part;
        };
        const auto number=[](double value){std::ostringstream o;o.imbue(std::locale::classic());o<<std::setprecision(17)<<value;return o.str();};
        append(std::string(strict_gas_coverage?"Automatic WS":"Automatic HP/UV")+" cannot assess all compatible species across requested bracket ["+number(lo)+", "+number(hi)+"] K. Partially covered species:");
        for(const auto* species:partial) {
            checkpoint();
            append("\n  ");append(species->name);append(species->condensed?" [condensed":" [gas");
            append(", charge "+std::to_string(species->charge)+"]: ");
            for(size_t i=0;i<species->intervals.size();++i) {
                checkpoint();
                if(i)append(", ");
                append("["+number(species->intervals[i].minimum_K)+", "+number(species->intervals[i].maximum_K)+"]");
            }
            append(" K");
        }
        append("\nInterior data boundaries (K): ");
        if(boundaries.empty())append("none");
        bool first=true;for(double boundary:boundaries){checkpoint();if(!first)append(", ");append(number(boundary));first=false;}
        append(". Intervals include their endpoints; multiple phases may apply at a boundary. Data coverage does not guarantee convergence, physical validity or a root. Species outside a narrowed bracket are not assessed.");
        if(truncated)message=std::string(strict_gas_coverage?"Automatic WS":"Automatic HP/UV")+" cannot assess compatible species across the full bracket; complete data diagnostic exceeds 16384 bytes ("+std::to_string(partial.size())+" partially covered records). Narrow the bracket to inspect the data; no equilibrium was calculated.";
        PartialCoverageError failure(message);
        failure.interior_K.assign(boundaries.begin(),boundaries.end());
        throw failure;
    }
    // The WS pressure can come entirely from FIX. The interval planner
    // must still check whether the free atoms form stable condensates.
    if(names.empty() && ws_fixed && !ws_fixed->empty())
        throw PartialCoverageError("Shock WS. Помимо газов FIX нет свободных газов на всём интервале. См. результаты проверки конденсатов по участкам.");
    if(names.empty()) throw EmptyCandidateSet("No compatible species with data across the temperature range");
    return names;
}

std::vector<std::string> mx_interval_union(const ElementVector& atoms,double lo,double hi,bool ionized,
        const std::vector<Species>& data,const std::vector<std::string>& gases,const CalculationBudget* budget) {
    return select_candidates(atoms,lo,hi,false,data,ionized,budget,nullptr,nullptr,&gases);
}

std::vector<std::string> automatic_candidates(const ElementVector& atoms, double lo, double hi, bool gas_only, const std::vector<Species>& data,const CalculationBudget* budget) {
    return select_candidates(atoms,lo,hi,gas_only,data,false,budget);
}

// Only selected rows may validate charge carriers. The unfiltered catalog
// identifies the source for diagnostics when FIX or DEL removed rows.
static void validate_selected_ions(const ElementVector& atoms,double t,const std::vector<std::string>& names,
        const std::vector<Species>& data,const std::vector<Species>& catalog,bool require_atomic_ions,
        const std::vector<std::string>& explicitly_excluded,const CalculationBudget* budget,
        const std::vector<std::pair<std::string,double>>& fixed_species) {
    const auto checkpoint=[&](){if(budget)budget->checkpoint();};checkpoint();
    const std::vector<std::pair<std::string,std::string>> supported{{"C","C+"},{"H","H+"},{"O","O+"},{"N","N+"},{"Ar","Ar+"},{"Cl","Cl+"},{"Al","Al+"},{"Zr","Zr+"},{"Mg","Mg+"},{"Na","Na+"},{"K","K+"},{"He","He+"},{"Ne","Ne+"},{"F","F+"},{"S","S+"},{"Kr","Kr+"},{"Xe","Xe+"},
        {"Ca","Ca+"},{"Ti","Ti+"},{"Co","Co+"}};
    auto validate=[&](const std::string& name,int charge,std::optional<size_t> element) {
        if(std::find_if(names.begin(),names.end(),[&](const std::string& n){checkpoint();return n==name;})==names.end()) throw IonCoverageError("Ionized model requires candidate "+name);
        const auto it=std::find_if(data.begin(),data.end(),[&](const Species& s){checkpoint();return s.name==name;});
        if(it==data.end())throw std::runtime_error("Unknown or unavailable species: "+name);
        const auto& s=*it;
        if(s.synthetic||s.condensed||s.charge!=charge) throw std::runtime_error("Invalid ionized species record: "+name);
        for(size_t i=0;i<atoms.size();++i) if(s.atoms[i]!=(element && *element==i?1.0:0.0)) throw std::runtime_error("Invalid ionized species composition: "+name);
        (void)nasa_properties(s,t);
    };
    validate("e-",-1,std::nullopt);
    // A private table defines its own charge carriers. It can contain a
    // multiply charged ion or a neutral diluent without an atomic cation.
    // Keep the installed catalog's per-element requirements separate.
    if(std::all_of(data.begin(),data.end(),[&](const Species& row){
        checkpoint();
        return row.reference==astra_text_reference ||
               (row.name=="e-" && row.reference==astra_electron_reference);
    })) {
        // A fixed cation can consume the last atom of its element. Its
        // charge still belongs to the mixture, outside the free inventory.
        const bool positive=std::any_of(fixed_species.begin(),fixed_species.end(),[&](const auto& entry){
            checkpoint();
            const auto& row=find_species(data,entry.first);
            return entry.second>0 && row.charge>0 && !row.condensed && thermo_interval_at(row,t);
        }) || std::any_of(names.begin(),names.end(),[&](const std::string& name){
            checkpoint();
            const auto& row=find_species(data,name);
            return row.charge>0 && !row.condensed && dos_species_compatible(row.atoms,atoms) &&
                   thermo_interval_at(row,t);
        });
        if(!positive)throw std::runtime_error("Inbibl: нет подходящего положительного иона для баланса заряда.");
        return;
    }
    const auto bas_ion=[&](const std::string& name) {
        return std::any_of(data.begin(),data.end(),[&](const Species& row){
            return row.name==name && row.reference=="local_astra_bas_unverified";
        });
    };
    // The full DOS catalog does not have an atomic cation for every
    // element (e.g. silver in argon). Require the actual charge carriers
    // from this snapshot instead of imposing NASA's list of atomic ions.
    // Replacing a BAS row with an Incomp fit does not switch the remaining
    // catalog to NASA. Require an actual BAS record in the merged data.
    if(std::any_of(data.begin(),data.end(),[](const Species& row){
        return row.reference=="local_astra_bas_unverified";
    }) && std::all_of(data.begin(),data.end(),[](const Species& row){
        return row.name=="e-" || row.reference=="local_astra_bas_unverified" ||
               row.reference==astra_text_reference || row.reference=="user_supplied_astra_extrapolated_unverified";
    })) {
        bool positive=false;
        for(const auto& row:data) {
            checkpoint();
            if(!row.charge || row.name=="e-")continue;
            // A bound cation still carries charge after FIX has consumed
            // its last atom. It is not a candidate for the free inventory.
            const auto fixed=std::find_if(fixed_species.begin(),fixed_species.end(),
                                         [&](const auto& item){return item.first==row.name;});
            if(fixed!=fixed_species.end()) {
                if(fixed->second>0 && row.charge>0 && !row.condensed && thermo_interval_at(row,t))positive=true;
                continue;
            }
            if(!dos_species_compatible(row.atoms,atoms))continue;
            const bool found=std::find(names.begin(),names.end(),row.name)!=names.end();
            if(require_atomic_ions && !found &&
               std::find(explicitly_excluded.begin(),explicitly_excluded.end(),row.name)==explicitly_excluded.end())
                throw IonCoverageError("Ionized model requires candidate "+row.name);
            if(found && row.charge>0 && thermo_interval_at(row,t))positive=true;
        }
        if(!positive)throw IonCoverageError("ASTRA.BAS: нет положительного иона для баланса заряда.");
        return;
    }
    for(size_t i=0;i<atoms.size();++i) if(atoms[i]>0) {
        checkpoint();
        // The DOS chloride catalog contains Cl- and no Cl+. Retain the
        // positive-ion requirement of the built-in NASA catalog separately.
        if(element_symbols[i]=="Cl" && bas_ion("Cl-")) {
            if(require_atomic_ions)validate("Cl-",-1,i);
            continue;
        }
        if(element_symbols[i]=="Li" || element_symbols[i]=="Ca") {
            const auto cation=std::string(element_symbols[i])+"+";
            if(bas_ion(cation)) {
                if(require_atomic_ions)validate(cation,1,i);
                continue;
            }
        }
        const auto it=std::find_if(supported.begin(),supported.end(),[&](const auto& entry){return element_symbols[i]==entry.first;});
        if(it==supported.end()) {
            const bool nasa=require_atomic_ions && is_nasa_catalog(catalog);
            std::string message=nasa ? "Во встроенной базе NASA не хватает" : "Не хватает";
            message+=" данных для ионизации элемента "+std::string(element_symbols[i])+".";
            if(nasa)message+=" Для обычного расчёта проверьте установку ASTRA.BAS рядом с программой.";
            throw std::runtime_error(message);
        }
        // A user may intentionally exclude this individual ion via ASTRA DEL.
        // Only that exact, resolved exclusion exempts it; unknown/missing data
        // must still fail. The solver verifies charge carriers and rank.
        if(require_atomic_ions && std::find(explicitly_excluded.begin(),explicitly_excluded.end(),it->second)==explicitly_excluded.end()) validate(it->second,1,i);
    }
}

void validate_ion_candidates(const ElementVector& atoms, double t, const std::vector<std::string>& names, const std::vector<Species>& data, bool require_atomic_ions, const std::vector<std::string>& explicitly_excluded,const CalculationBudget* budget,const std::vector<std::pair<std::string,double>>& fixed_species) {
    validate_selected_ions(atoms,t,names,data,data,require_atomic_ions,explicitly_excluded,budget,fixed_species);
}

void validate_automatic_neutral_coverage(const ElementVector& atoms,const std::vector<std::string>& names,const std::vector<Species>& data,const std::vector<std::string>& explicitly_excluded,const std::vector<std::pair<std::string,double>>& fixed_species,const CalculationBudget* budget,bool gas_only) {
    // At least one compatible neutral carrier must actually cover the complete
    // range for each free element. Explicit DEL or FIX of every compatible
    // neutral carrier permits a deliberately restricted candidate set.
    for(size_t e=0;e<atoms.size();++e) if(atoms[e]>0) {
        bool any=false,all_excluded=true,covered=false;
        for(const auto& species:data) {
            if(budget)budget->checkpoint();
            if(species.synthetic || species.charge!=0 || (gas_only && species.condensed) || species.atoms[e]<=0)continue;
            bool compatible=true;
            for(size_t k=0;k<atoms.size();++k)if(species.atoms[k]>0 && atoms[k]<=0)compatible=false;
            if(!compatible)continue;
            any=true;
            const bool excluded=std::find(explicitly_excluded.begin(),explicitly_excluded.end(),species.name)!=explicitly_excluded.end();
            const bool fixed=std::any_of(fixed_species.begin(),fixed_species.end(),[&](const auto& entry){return entry.first==species.name;});
            if(!excluded && !fixed) {
                all_excluded=false;
                if(std::find(names.begin(),names.end(),species.name)!=names.end())covered=true;
            }
        }
        if(!covered && !(any && all_excluded))
            throw IonCoverageError("Ionized automatic selection has no covered neutral carrier for element "+std::string(element_symbols[e]));
    }
}
std::vector<std::string> automatic_ion_candidates(const ElementVector& atoms, double lo, double hi, const std::vector<Species>& data, const std::vector<std::string>& explicitly_excluded,const CalculationBudget* budget,const std::vector<Species>* complete_catalog,const std::vector<std::pair<std::string,double>>& fixed_species) {
    auto names=select_candidates(atoms,lo,hi,false,data,true,budget);
    const auto& catalog=complete_catalog?*complete_catalog:data;
    validate_automatic_neutral_coverage(atoms,names,catalog,explicitly_excluded,fixed_species,budget);
    validate_selected_ions(atoms,lo,names,data,catalog,true,explicitly_excluded,budget,fixed_species);
    if(hi!=lo)validate_selected_ions(atoms,hi,names,data,catalog,true,explicitly_excluded,budget,fixed_species);
    return names;
}
std::vector<std::string> automatic_ws_gas_candidates(const ElementVector& atoms,double lo,double hi,bool ionized,const std::vector<Species>& data,const std::vector<std::string>& excluded,const CalculationBudget* budget,const std::vector<Species>& complete_catalog,const std::vector<std::pair<std::string,double>>& fixed_species) {
    auto names=select_candidates(atoms,lo,hi,true,data,ionized,budget,&fixed_species,&excluded);
    if(ionized) {
        validate_automatic_neutral_coverage(atoms,names,complete_catalog,excluded,fixed_species,budget,true);
        validate_ion_candidates(atoms,lo,names,data,true,excluded,budget,fixed_species);
        if(hi!=lo)validate_ion_candidates(atoms,hi,names,data,true,excluded,budget,fixed_species);
    }
    return names;
}

template<class Rows,class Entries>
static DosFixedInventory subtract_fixed(const ElementVector& input,const Rows& fixed_species,Entries entries) {
    DosFixedInventory inventory{input,input};
    if(fixed_species.empty())return inventory;
    ElementVector used{};
    for(const auto& fixed:fixed_species) {
        const auto [atoms,moles]=entries(fixed);
        for(size_t e=0;e<element_count;++e) {
            const double amount=atoms[e]*moles, sum=used[e]+amount;
            if(!std::isfinite(amount)||!std::isfinite(sum) ||
               (atoms[e]>0 && moles>0 && amount==0) ||
               (used[e]>0 && amount>0 && (sum==used[e]||sum==amount)))
                throw std::runtime_error("FIX element amount cannot be represented");
            used[e]=sum;
        }
    }
    for(size_t e=0;e<element_count;++e) {
        auto& b=inventory.total[e];
        if(!std::isfinite(b)||b<0)throw std::runtime_error("FIX exceeds input element balance");
        // Converting mass percentages and summing FIX use different
        // rounding paths. At exhaustion use the same total for candidate
        // selection and for the solver's subtraction. Never snap to zero
        // for a missing element, a zero FIX, or a difference in charge.
        if(b>0 && used[e]>0 && std::nextafter(std::nextafter(b,used[e]),used[e])==used[e])
            b=used[e];
        if(used[e]>b)throw std::runtime_error("FIX exceeds input element balance. Элемент "+
            std::string(element_symbols[e])+". Для FIX нужно "+report_coordinate(used[e])+
            " моль/кг, в составе "+report_coordinate(b)+" моль/кг. Не хватает "+
            report_coordinate(used[e]-b)+" моль/кг.");
        inventory.free[e]=b-used[e];
        if(used[e]>0 && inventory.free[e]==b)throw std::runtime_error("FIX element remainder cannot be represented");
    }
    return inventory;
}

DosFixedInventory dos_fixed_inventory(const ElementVector& input,const std::vector<std::pair<std::string,double>>& fixed_species,const std::vector<Species>& data) {
    return subtract_fixed(input,fixed_species,[&](const auto& fixed) {
        return std::pair<const ElementVector&,double>{find_species(data,fixed.first).atoms,fixed.second};
    });
}

DosFixedInventory dos_fixed_inventory(const ElementVector& input,const std::vector<DosFixed>& fixed_species) {
    return subtract_fixed(input,fixed_species,[](const DosFixed& fixed) {
        return std::pair<const ElementVector&,double>{fixed.atoms,fixed.moles_per_kg};
    });
}

bool dos_species_compatible(const ElementVector& species_atoms, const ElementVector& input_elements) {
    for (std::size_t i=0; i<species_atoms.size(); ++i)
        if (species_atoms[i]>0 && input_elements[i]<=0) return false;
    return true;
}

static bool without_shock_or_nozzle(const DosJob& job) {
    // Tfr is retained for reporting but is effective only with Frex.
    return !job.shock && !job.frozen_nozzle &&
           !job.shock_final_pressure_MPa && !job.shock_velocity_m_s &&
           job.nozzle_exit_pressures_MPa.empty() && job.nozzle_conditions_MPa.empty() &&
           !job.nozzle_ratio_kind && job.nozzle_ratio_conditions.empty();
}

static bool ordinary_conditions_except_nosol(const DosJob& job,bool allow_mixtures=false) {
    return without_shock_or_nozzle(job) &&
           job.fuel_thermal_axis.empty() && job.fuel_thermal_values.empty() &&
           (allow_mixtures || job.mixtures.empty()) &&
           !job.fuel && !job.oxidizer && job.fuel_points.empty();
}

bool ordinary_dos_mode(const DosJob& job) {
    return !job.no_sol && ordinary_conditions_except_nosol(job);
}

// FUEL/OX changes how the atoms and target energy are obtained, not
// the equilibrium constraints. Keep catalog and grid eligibility separate.
bool ordinary_or_fuel_equilibrium(const DosJob& job) {
    return ordinary_dos_mode(job) || (job.fuel && job.oxidizer && !job.no_sol &&
        job.mixtures.empty() && without_shock_or_nozzle(job));
}

const std::vector<Species>& dos_nasa_species(const DosJob& job) {
    if(!job.exclusions.empty() && ordinary_or_fuel_equilibrium(job) &&
       !job.installed_astra_overlay && !job.astra_overlay_database &&
       (!job.astra_user_database || job.local_astra_catalog_source=="ASTRA.BAS")) {
        static const auto nitrogen=formula_atoms("N2");
        for(const auto& item:job.exclusions)
            if(!item.charge && !item.condensed && !item.electron && item.atoms==nitrogen &&
               formula_spelling(item.source_name)=="N2")return nasa_species_with_del_n2();
    }
    return nasa_species();
}

bool has_nonideal_mx(const DosJob& job) {
    for(const auto& group:job.mixtures)for(const auto& member:group.components)
        if(member.coefficients && std::any_of(member.coefficients->begin(),member.coefficients->end(),
                                             [](double x){return x!=0;}))return true;
    return false;
}

bool direct_fuel_state(const DosJob& job) {
    return job.fuel && job.oxidizer && !job.fuel_points.empty() && job.axis=="ALPHA" &&
           !job.hp && !job.uv && !job.ps && !job.vs && !job.energy_series_override &&
           job.composition_points.empty() && job.components.empty() && ordinary_or_fuel_equilibrium(job);
}

bool direct_noion_fuel(const DosJob& job) {
    return direct_fuel_state(job) && !job.ionized && job.exclusions.empty() && job.fixed_species.empty();
}

bool ordinary_dos_conditions(const DosJob& job) {
    const bool explicit_table=(job.astra_user_database || job.astra_overlay_database) &&
                              !job.installed_astra_overlay && job.local_astra_catalog_source.empty();
    const bool installed_del=job.installed_astra_overlay && job.astra_overlay_database &&
        !job.ionized && !job.hp && !job.uv && !job.ps && !job.vs && job.fixed_species.empty() &&
        std::none_of(job.exclusions.begin(),job.exclusions.end(),[](const auto& item){
            return item.condensed;
        });
    return ordinary_dos_mode(job) && (explicit_table || installed_del ||
        (job.exclusions.empty() && job.fixed_species.empty()));
}

// Grid layout is independent of the catalog ultimately used for a job.
// Keep private tables, text supplements and job tails separate.
static bool supports_constrained_grid(const DosJob& job) {
    if(job.installed_astra_overlay || job.astra_overlay_database ||
       (job.astra_user_database && job.local_astra_catalog_source!="ASTRA.BAS") ||
       (job.fixed_species.empty() && job.exclusions.empty()) ||
       (!ordinary_dos_mode(job) && !direct_fuel_state(job)))return false;
    const auto neutral=[](const auto& entry){return entry.charge==0 && !entry.electron;};
    return std::all_of(job.fixed_species.begin(),job.fixed_species.end(),[&](const auto& entry){
               if(neutral(entry))return true;
               // The installed directory carries singly charged gases.
               // Its electron is supplied separately from the ionic rows.
               return job.ionized && !entry.condensed && (entry.charge==1 || entry.charge==-1);
           }) &&
           std::all_of(job.exclusions.begin(),job.exclusions.end(),[&](const auto& entry){
               if(neutral(entry))return true;
               // NASA resolves both electron aliases. Under Ion the
               // charge check belongs to each point, after applying FIX.
               if(entry.electron)return job.local_astra_catalog_source.empty();
               // Resolve a Noion exclusion before deciding whether it
               // names an installed ion, a NASA ion or neither.
               if(!job.ionized && job.local_astra_catalog_source.empty())return true;
               if(entry.charge!=1 && entry.charge!=-1)return false;
               return job.ionized ||
                   (job.local_astra_catalog_source=="ASTRA.BAS" &&
                   std::any_of(job.inactive_bas_exclusions.begin(),job.inactive_bas_exclusions.end(),
                       [&](const auto& row){return row.atoms==entry.atoms && row.charge==entry.charge;}));
           });
}

bool supports_constrained_bas(const DosJob& job) {
    return supports_constrained_grid(job) &&
           std::none_of(job.exclusions.begin(),job.exclusions.end(),[](const auto& entry){return entry.electron;});
}

static bool ordinary_dos_state(const DosJob& job) {
    return !job.energy_series_override && ordinary_dos_conditions(job);
}

bool ordinary_dos_temperature_state(const DosJob& job) {
    return !job.hp && !job.uv && !job.ps && !job.vs && ordinary_dos_state(job);
}

bool supports_dos_job_tail(const DosJob& job) {
    // A physical trailer after DOS Ctrl+Z may contain arbitrary bytes.
    // Keep its eligibility separate from a decoded note after ';'.
    return !job.astra_user_database && !job.astra_overlay_database &&
           !job.no_sol && ordinary_conditions_except_nosol(job,true) &&
           job.exclusions.empty() && job.fixed_species.empty();
}

static bool has_charged_fix(const DosJob& job) {
    return std::any_of(job.fixed_species.begin(),job.fixed_species.end(),[](const DosFixed& f){return f.charge!=0;});
}

bool astra_table_nozzle(const DosJob& job) {
    return (job.astra_user_database || job.astra_overlay_database) && !job.installed_astra_overlay &&
        job.local_astra_catalog_source.empty() && !job.shock &&
        (!job.nozzle_conditions_MPa.empty() || !job.nozzle_exit_pressures_MPa.empty() || job.nozzle_ratio_kind);
}

// The conditions and grid are parsed before the END marker. The final
// validation below requires the supplement and its underlying catalog.
static bool ideal_table_mx(const DosJob& job) {
    return !job.mixtures.empty() && !job.no_sol && without_shock_or_nozzle(job) &&
           !has_nonideal_mx(job) &&
           !job.installed_astra_overlay && job.local_astra_catalog_source.empty() &&
           (job.astra_overlay_database || (job.astra_user_database && !job.astra_user_species));
}

bool supports_astra_thermo_state(const DosJob& job) {
    // An explicit catalog follows the FUEL/OX conditions. It determines
    // the product source only after the parser has read END or ENDEND.
    const bool fuel_table=job.fuel && job.oxidizer && !job.fuel_points.empty() &&
        ordinary_or_fuel_equilibrium(job) && (job.astra_user_database || job.astra_overlay_database) &&
        !job.installed_astra_overlay && job.local_astra_catalog_source.empty() &&
        job.components.empty() && job.composition_points.empty() && job.axis=="ALPHA";
    if(job.astra_user_database && job.local_astra_catalog_source=="ASTRA.BAS" && direct_noion_fuel(job))
        return !job.installed_astra_overlay && job.temperature_K>0;
    const bool table_shock=job.shock && (job.astra_user_database || job.astra_overlay_database) &&
        !job.installed_astra_overlay && job.local_astra_catalog_source.empty() && job.hp &&
        !job.no_sol && job.mixtures.empty() && neutral_gas_fixes(job) && supports_shock_grid(job);
    const bool table_nozzle=astra_table_nozzle(job) && !job.no_sol &&
        job.mixtures.empty() && neutral_gas_fixes(job);
    const bool table_mx=ideal_table_mx(job);
    if (!table_shock && !table_nozzle && !fuel_table && !table_mx && !ordinary_dos_conditions(job)) return false;
    // The parser checks the grid before the table determines ionization.
    if (job.astra_user_species && !job.ionized && has_charged_fix(job))return false;
    if(job.ionized) {
        if(!job.astra_user_species || job.installed_astra_overlay || !job.local_astra_catalog_source.empty())return false;
        // END can obtain the charge carriers from the underlying gas catalog.
        if(!job.astra_overlay_database && (!job.astra_user_database ||
           std::none_of(job.astra_user_species->begin(),job.astra_user_species->end(),
                        [](const Species& row){return row.charge>0;})))return false;
    }
    if ((table_nozzle || table_mx) && !job.hp && !job.uv && !job.ps && !job.vs)return job.temperature_K>0 && !job.energy_series_override;
    if (fuel_table && !job.hp && !job.uv && !job.ps && !job.vs)
        return !job.energy_series_override && job.temperature_K>0;
    if (ordinary_dos_temperature_state(job)) return true;
    return !job.tv && job.hp+job.uv+job.ps+job.vs==1 && job.temperature_K==0 &&
           (!job.energy_series_override || job.hp || job.uv);
}

static constexpr std::size_t extended_point_limit=20*10*10;

struct DosStep {
    std::string axis;
    double start{}, increment{}, end{};
    bool technical_units{};
    std::size_t exact_end{}; // Exact decimal step count, saturated at the point limit.
    int decimal_power{};
    struct Tail { int carry{}; bool nonzero{}; };
    std::vector<Tail> tails{};
    std::vector<std::pair<int,int>> digits{}; // Signed start and increment, least significant first.
};

constexpr long long step_radix=1'000'000'000;

// Return zero for a fractional count. Any exact count beyond the point
// limit only needs to be distinguished from a fractional one.
static std::size_t decimal_step_count(std::vector<long long>& distance,std::vector<long long>& stride) {
    constexpr auto base=step_radix;
    while(!stride.empty() && !stride.back())stride.pop_back();
    while(!distance.empty() && !distance.back())distance.pop_back();
    if(stride.empty() || distance.size()<stride.size())return 0;

    // Long division needs only one quotient block for a valid Step.
    // More blocks distinguish oversized integers from fractional ranges.
    std::size_t index=0;
    distance.push_back(0);
    for(std::size_t end=distance.size()-1;end>=stride.size();--end) {
        const auto offset=end-stride.size();
        const auto subtract=[&](long long multiplier,bool apply) {
            long long debt=0;
            for(std::size_t i=0;i<stride.size();++i) {
                auto& part=distance[offset+i];
                const auto diff=part-multiplier*stride[i]-debt;
                debt=(base-1-diff)/base;
                if(apply)part=diff+debt*base;
            }
            return debt<=distance[end];
        };
        long long low=0,high=base;
        while(high-low>1) {
            const auto candidate=(low+high)/2;
            if(subtract(candidate,false))low=candidate;
            else high=candidate;
        }
        if(low)subtract(low,true);
        if(low && !index)index=offset ? extended_point_limit : (std::min)(extended_point_limit,static_cast<std::size_t>(low));
    }
    if(std::any_of(distance.begin(),distance.begin()+stride.size(),[](long long x){return x!=0;}))return 0;
    return index;
}

// Test the decimal equation start + n * increment = end. Subtracting
// rounded endpoints or rounding a subnormal increment can change n.
static std::size_t exact_step_end(DosStep& step, std::array<std::string,3>& tokens) {
    if(step.increment==0)return 0;
    std::array<int,3> factor{1,1,-1},power{};
    int lo=0,hi=0;
    for(std::size_t k=0;k<tokens.size();++k) {
        auto& digits=tokens[k]; // Already checked by Parser::number, at most 1 MiB.
        if(digits.front()=='-')factor[k]=-factor[k];
        if(digits.front()=='-' || digits.front()=='+')digits.erase(0,1);
        const auto e=digits.find_first_of("eE");
        if(e!=std::string::npos) {
            // A zero mantissa may carry an arbitrarily large exponent.
            if(digits.find_first_of("123456789")>=e) {digits="0";continue;}
            const char* first=digits.data()+e+1;
            if(*first=='+')++first;
            if(std::from_chars(first,digits.data()+digits.size(),power[k]).ec!=std::errc{})return 0;
            digits.resize(e);
        }
        const auto dot=digits.find('.');
        if(dot!=std::string::npos) {
            power[k]-=static_cast<int>(digits.size()-dot-1);
            digits.erase(dot,1);
        }
        const auto first=digits.find_first_not_of('0');
        if(first==std::string::npos) {digits.clear();continue;}
        digits.erase(0,first);
        while(digits.back()=='0') {digits.pop_back();++power[k];}
        lo=(std::min)(lo,power[k]);
        hi=(std::max)(hi,power[k]+static_cast<int>(digits.size()));
    }
    const auto signed_digit=[&](std::size_t k,int p) {
        const auto offset=static_cast<std::size_t>(p-power[k]);
        return offset<tokens[k].size() ? factor[k]*(tokens[k][tokens[k].size()-1-offset]-'0') : 0;
    };
    // Form the positive distance and stride in base 10^9. A quotient
    // computed from doubles can even be zero for 10,000 exact steps when
    // both endpoints round to the same value. Keep the remainder so a
    // nonintegral progression retains the original DOS rounding rule.
    constexpr auto base=step_radix;
    const auto block=[&](std::size_t k,int p) {
        long long value=0;
        for(int i=p+8;i>=p;--i)value=value*10+signed_digit(k,i);
        return value;
    };
    const int direction=step.increment>0 ? 1 : -1;
    std::vector<long long> distance,stride;
    long long carry=0;
    for(int p=lo;p<hi;p+=9) {
        const auto diff=carry-direction*(block(0,p)+block(2,p));
        carry=diff/base-(diff%base<0);
        distance.push_back(diff-carry*base);
        stride.push_back(direction*block(1,p));
    }
    if(carry<0)return 0;
    if(carry)distance.push_back(carry);
    const auto index=decimal_step_count(distance,stride);
    if(index<=1 || index>=extended_point_limit)return index;

    // Every binary64 rounding midpoint is an integer multiple of
    // 10^-1075. Keep the carry into that position and one sticky digit
    // per coordinate. Process a long fractional tail just once in blocks.
    constexpr int cutoff=std::numeric_limits<double>::min_exponent-
                         std::numeric_limits<double>::digits-1;
    if(lo<cutoff) {
        step.tails.resize(index);
        for(int p=cutoff-9*((cutoff-lo+8)/9);p<cutoff;p+=9) {
            const auto a=block(0,p),d=block(1,p);
            for(std::size_t i=1;i<index;++i) {
                auto& tail=step.tails[i];
                const auto value=a+static_cast<long long>(i)*d+tail.carry;
                // Floor division leaves a nonnegative fractional part.
                tail.carry=static_cast<int>(value/base-(value%base<0));
                if(value%base)tail.nonzero=true;
            }
        }
        step.digits.emplace_back(0,0); // Sticky digit just below cutoff.
        lo=cutoff;
    }
    step.decimal_power=lo-(step.tails.empty()?0:1);
    for(int p=lo;p<hi;++p)step.digits.emplace_back(signed_digit(0,p),signed_digit(1,p));
    return index;
}

// Round each decimal coordinate once, as if supplied in a List. Near a
// table boundary even one ULP can change the selected thermodynamic data.
static double decimal_step_value(const DosStep& step,int index) {
    std::string literal(step.digits.size(),'0');
    const auto write=[&](int sign) {
        int carry=0;
        if(!step.tails.empty()) {
            const auto& tail=step.tails.at(index);
            carry=sign*(10*tail.carry+tail.nonzero);
        }
        auto out=literal.rbegin();
        for(const auto& [a,d]:step.digits) {
            carry+=sign*(a+index*d);
            const int digit=(carry%10+10)%10;
            *out++=static_cast<char>('0'+digit);
            carry=(carry-digit)/10;
        }
        return carry;
    };
    // Both endpoints fit in this width, so a borrow denotes a negative result.
    if(write(1)<0) {write(-1);literal.insert(literal.begin(),'-');}
    literal+='e';
    literal+=std::to_string(step.decimal_power);
    double result{};
    const auto end=literal.data()+literal.size();
    const auto parsed=std::from_chars(literal.data(),end,result,std::chars_format::general);
    if(parsed.ec!=std::errc{} || parsed.ptr!=end)throw std::invalid_argument("Step value out of range");
    return result;
}

static double state_unit_factor(const std::string& axis, bool technical) {
    if(!technical)return 1;
    if(axis=="P")return 0.0980665;
    return axis=="I" || axis=="U" || axis=="S" ? 4.184 : 1;
}

static std::vector<double> expand_step(const DosStep& step, std::size_t limit) {
    const double a=step.start,d=step.increment,b=step.end;
    if(!std::isfinite(a) || !std::isfinite(d) || !std::isfinite(b) ||
       d==0 || (a<b && d<0) || (a>b && d>0))throw std::invalid_argument("invalid Step range");
    if(step.exact_end>=limit)throw std::invalid_argument("too many points");
    const double direction=std::copysign(std::numeric_limits<double>::infinity(),d);
    const double bound=std::nextafter(std::nextafter(b,direction),direction);
    std::vector<double> values;
    for(std::size_t i=0;;++i) {
        double v;
        if(i==0)v=a;
        else if(i==step.exact_end)v=b;
        else if(!step.digits.empty())v=decimal_step_value(step,static_cast<int>(i));
        else v=std::fma(static_cast<double>(i),d,a);
        if(!std::isfinite(v))throw std::invalid_argument("Step overflow");
        if(!step.exact_end) {
            if(d>0 ? v>bound : v<bound)break;
            if(d>0 ? v>b : v<b)v=b; // Include a boundary rounded by at most two ULPs.
        }
        if(!values.empty() && (d>0 ? v<=values.back() : v>=values.back()))
            throw std::invalid_argument("Step does not advance at this magnitude");
        if(i>=limit)throw std::invalid_argument("too many points");
        values.push_back(v);
        if(step.exact_end ? i==step.exact_end : v==b)break;
    }
    return values;
}

static bool valid_grid_axes(const DosJob& job,bool single) {
    const char* coordinate = job.tv || job.uv || job.vs ? "V" : "P";
    const char* thermal = job.hp ? "I" : job.uv ? "U" : (job.ps || job.vs) ? "S" : "T";
    const auto& first=job.axis=="ALPHA"?job.fuel_thermal_axis:job.axis;
    const auto& first_values=job.axis=="ALPHA"?job.fuel_thermal_values:job.values;
    if(single) {
        if((first!=coordinate && first!=thermal) || !job.axis2.empty() || !job.values2.empty())return false;
    } else if (!((first==coordinate && job.axis2==thermal) || (first==thermal && job.axis2==coordinate))) return false;
    if ((job.hp || job.uv) && (!single || first==thermal)) {
        // A complete set of component energies replaces the mixture energy.
        // It cannot define an independent I or U axis as well.
        if(job.fuel && job.oxidizer && job.fuel->energy_kJ_kg && job.oxidizer->energy_kJ_kg)return false;
        if (!job.components.empty() && std::all_of(job.components.begin(),job.components.end(),
                [](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();})) return false;
    }
    const auto valid_axis = [](const std::string& axis, const std::vector<double>& values) {
        return values.size() >= 2 && std::all_of(values.begin(),values.end(),[&](double value) {
            if (axis=="I" || axis=="U" || axis=="S") return std::isfinite(value*1000);
            return std::isfinite(value) && value > 0 && (axis!="P" || std::isfinite(value*1e6));
        });
    };
    return valid_axis(first,first_values) && (single || valid_axis(job.axis2,job.values2));
}

// MX and NoSol change how phases are selected within each point.
static bool phase_grid_mode(const DosJob& job) {
    if(!ordinary_conditions_except_nosol(job,true))return false;
    if((job.astra_user_database || job.astra_overlay_database) && !ideal_table_mx(job))return false;
    if (job.no_sol) return job.mixtures.empty();
    return !job.mixtures.empty() &&
        std::all_of(job.fixed_species.begin(),job.fixed_species.end(),[](const auto& f){
            return f.charge>=0 && !f.electron;
        });
}

static bool independent_dos_axes(const DosJob& job, bool single) {
    // Applying a DEL or FIX to each composition does not couple the two
    // axes. The same layout is checked before and after catalog loading.
    const bool constrained=supports_constrained_grid(job);
    if (job.energy_series_override || (!ordinary_dos_conditions(job) && !constrained && !phase_grid_mode(job)) ||
        job.hp+job.uv+job.tv+job.ps+job.vs>1) return false;
    if ((job.astra_user_species || job.astra_user_database || job.astra_overlay_database) &&
        !(constrained && job.astra_user_database && job.local_astra_catalog_source=="ASTRA.BAS") &&
        !supports_astra_thermo_state(job)) return false;
    return valid_grid_axes(job,single);
}

bool supports_dos_composition_grid(const DosJob& job) {
    return independent_dos_axes(job,false);
}

bool valid_shock_target(const DosJob& job,double initial_MPa,double target) {
    return job.shock_final_pressure_MPa ? target*1e6>initial_MPa*1e6 && std::isfinite(target*1e6)
                                        : target>0 && std::isfinite(target);
}
bool neutral_gas_fixes(const DosJob& job) {
    return std::all_of(job.fixed_species.begin(),job.fixed_species.end(),[](const auto& entry) {
        return !entry.charge && !entry.electron && !entry.condensed;
    });
}

bool supports_shock_grid(const DosJob& job) {
    if(!job.shock || !job.hp || job.tv || job.uv || job.ps || job.vs ||
       job.step || job.composition_points.size()>20 ||
       bool(job.shock_final_pressure_MPa)==bool(job.shock_velocity_m_s))return false;
    const bool fuel=!job.fuel_points.empty();
    if(fuel) {
        if(!job.fuel || !job.oxidizer || !job.composition_points.empty() || !job.components.empty() ||
           job.axis!="ALPHA" || job.elements!=job.fuel_points.front().elements)return false;
    } else if(job.fuel || job.oxidizer || !job.fuel_thermal_axis.empty() || !job.fuel_thermal_values.empty())return false;
    const auto& first=fuel?job.fuel_thermal_axis:job.axis;
    const auto& values1=fuel?job.fuel_thermal_values:job.values;
    if(first.empty() ? !job.axis2.empty() : first==job.axis2)return false;
    if(!job.shock_third_axis.empty() && (job.shock_third_axis==first || job.shock_third_axis==job.axis2 ||
       (job.shock_third_axis=="I")!=job.shock_third_i))return false;
    const bool complete=fuel ? (job.fuel->energy_kJ_kg && job.oxidizer->energy_kJ_kg) :
        (!job.components.empty() && std::all_of(job.components.begin(),job.components.end(),
            [](const auto& c){return c.enthalpy_kJ_kg.has_value();}));
    if(job.shock_third_i && (first=="I" || job.axis2=="I"))return false;
    if(complete && !job.shock_third_i && (!job.axis2.empty() || first=="I"))return false;
    double minimum_pressure=job.pressure_MPa;
    const auto valid=[&](const std::string& axis,const std::vector<double>& values) {
        if(axis.empty())return values.empty();
        if(values.size()<2 || values.size()>256)return false;
        if(axis=="P") {
            minimum_pressure=*(std::min_element)(values.begin(),values.end());
            return values.front()==job.pressure_MPa && std::all_of(values.begin(),values.end(),
                [](double v){return v>0 && std::isfinite(v*1e6);});
        }
        if(axis=="I")return values.front()==job.enthalpy_kJ_kg &&
            std::all_of(values.begin(),values.end(),[](double v){return std::isfinite(v*1000);});
        if(axis=="V")return values.front()==job.volume_m3_kg &&
            std::all_of(values.begin(),values.end(),[](double v){return v>0 && std::isfinite(v);});
        return false;
    };
    if(!valid(first,values1) || !valid(job.axis2,job.values2) || !valid(job.shock_third_axis,job.shock_third_values))return false;
    auto remaining=dos_composition_point_limit(job);
    for(const auto count:{values1.size(),job.values2.size(),job.composition_points.size(),job.fuel_points.size()})
        if(count)remaining/=count;
    if(!remaining)return false;
    const double target=job.shock_final_pressure_MPa?*job.shock_final_pressure_MPa:*job.shock_velocity_m_s;
    if(job.shock_targets.empty())return valid_shock_target(job,minimum_pressure,target);
    // A bad pair is a point error. Reject the job only when no combination
    // of the independent lists can satisfy the shock condition.
    return job.shock_targets.size()>=2 && job.shock_targets.front()==target &&
        std::all_of(job.shock_targets.begin(),job.shock_targets.end(),[&](double value){
            return std::isfinite(job.shock_final_pressure_MPa ? value*1e6 : value);
        }) && std::any_of(job.shock_targets.begin(),job.shock_targets.end(),[&](double value){
            return valid_shock_target(job,minimum_pressure,value);
        });
}

bool supports_nozzle_grid(const DosJob& job) {
    // Compositions vary outside the chamber grid. Each outlet belongs
    // to the current chamber and does not add another state axis.
    if(job.nozzle_conditions_MPa.empty() && job.nozzle_exit_pressures_MPa.empty() && !job.nozzle_ratio_kind)return false;
    if(job.shock || job.hp+job.tv+job.ps+job.uv+job.vs>1 || !job.mixtures.empty() ||
       !neutral_gas_fixes(job) || job.fuel || job.oxidizer || !job.fuel_points.empty() ||
       ((job.astra_user_species || job.astra_user_database || job.astra_overlay_database) && !astra_table_nozzle(job)))return false;
    if(job.energy_series_override && (!job.hp || job.axis!="P" || !job.axis2.empty()))return false;
    return valid_grid_axes(job,job.axis2.empty());
}

static const std::vector<double>* chamber_pressure_series(const DosJob& job) {
    if(job.fuel_thermal_axis=="P" && !job.fuel_thermal_values.empty())return &job.fuel_thermal_values;
    if(job.axis=="P" && !job.values.empty())return &job.values;
    if(job.axis2=="P" && !job.values2.empty())return &job.values2;
    return nullptr;
}

double minimum_chamber_pressure(const DosJob& job) {
    const auto* series=chamber_pressure_series(job);
    return series ? *std::min_element(series->begin(),series->end()) : job.pressure_MPa;
}

double maximum_chamber_pressure(const DosJob& job) {
    const auto* series=chamber_pressure_series(job);
    return series ? *std::max_element(series->begin(),series->end()) : job.pressure_MPa;
}

double nozzle_pressure_bound_Pa(const DosJob& job) {
    // At fixed V the chamber solver determines P for each composition.
    // select_outlets checks the actual bound after the solve.
    return (job.tv || job.uv || job.vs) ? std::numeric_limits<double>::infinity() :
                                          maximum_chamber_pressure(job)*1e6;
}

static bool matches_step(const DosStep& step,const std::vector<double>& values) {
    // The public API accepts mutable DosJob objects. Check the actual series
    // against the progression before granting the larger Step allowance.
    if(values.size()>extended_point_limit)return false;
    try {
        const auto raw=expand_step(step,values.size());
        const double factor=state_unit_factor(step.axis,step.technical_units);
        return std::equal(raw.begin(),raw.end(),values.begin(),values.end(),
                          [factor](double v,double converted){return v*factor==converted;});
    } catch(const std::invalid_argument&) {
        return false;
    }
}

static bool valid_step_series(const DosJob& job) {
    if(!job.step)return false;
    const bool single=job.axis2.empty();
    if(job.energy_series_override) {
        // The second parameter may be the energy saved for the report,
        // or the independent P/V progression left after the substitution.
        const auto& replaced=*job.energy_series_override;
        if(!single || !job.values2.empty() || !ordinary_dos_mode(job) ||
           job.astra_user_database || job.astra_overlay_database || job.astra_user_species ||
           (job.hp==job.uv) || job.tv || job.ps || job.vs || replaced.axis!=(job.hp?"I":"U") ||
           (!job.axis.empty() && job.axis!=(job.hp?"P":"V")))return false;
        if(job.step->axis==replaced.axis)
            return job.values.size()<=10 && matches_step(*job.step,replaced.requested_values_kJ_kg);
        return job.step->axis==job.axis && replaced.requested_values_kJ_kg.size()<=10 &&
               matches_step(*job.step,job.values);
    }
    return (single || job.values.size()<=10) && job.step->axis==(single?job.axis:job.axis2) &&
           independent_dos_axes(job,single) && matches_step(*job.step,single?job.values:job.values2);
}

// While expanding Step the axes have been parsed, but the DosJob flags
// and fuel_points have not yet been populated.
static bool extended_fuel_mode(const DosJob& job,bool direct) {
    // An installed ASTRA.BAS also sets astra_user_database. It does not
    // turn the original fuel grid into an Inbibl or Incomp request.
    return job.fuel && job.oxidizer && ordinary_or_fuel_equilibrium(job) &&
           job.components.empty() && job.composition_points.empty() &&
           (direct || (job.exclusions.empty() && job.fixed_species.empty())) &&
           !job.astra_overlay_database && !job.installed_astra_overlay &&
           ((!job.astra_user_database && !job.astra_user_species) ||
            (job.local_astra_catalog_source=="ASTRA.BAS" && direct));
}

static bool extended_fuel_grid(const DosJob& job) {
    if(job.axis!="ALPHA" || !extended_fuel_mode(job,!job.hp && !job.uv && !job.ps && !job.vs) || job.hp+job.uv+job.tv+job.ps+job.vs>1)return false;
    const auto& first=job.fuel_thermal_axis;
    const auto& values=job.fuel_thermal_values;
    if(job.energy_series_override) {
        // Either the replaced energy or the remaining P/V axis can be
        // the progression. Count the original grid in both orientations.
        const auto& replaced=*job.energy_series_override;
        if(!job.step || !job.axis2.empty() || !job.values2.empty() || !(job.hp || job.uv) ||
           replaced.axis!=(job.hp?"I":"U") || (!first.empty() && first!=(job.hp?"P":"V")) ||
           !job.fuel->energy_kJ_kg || !job.oxidizer->energy_kJ_kg)return false;
        if(job.step->axis==replaced.axis)
            return values.size()<=10 && matches_step(*job.step,replaced.requested_values_kJ_kg);
        return job.step->axis==first && replaced.requested_values_kJ_kg.size()<=10 &&
               matches_step(*job.step,values);
    }
    const bool single=job.axis2.empty();
    if(!valid_grid_axes(job,single) || (!single && values.size()>10))return false;
    if(!job.step)return !single && job.values2.size()<=10;
    return job.step->axis==(single?first:job.axis2) && matches_step(*job.step,single?values:job.values2);
}

static std::size_t input_point_limit(const DosJob& job) {
    if(extended_fuel_grid(job))return extended_point_limit;
    // Limit the full product, including all N compositions. Each point
    // echoes its formulas, so retain the same input bounds for both layouts.
    if(job.no_sol || !job.mixtures.empty() || job.components.size()>20)return 256;
    const bool grid=job.values.size()<=10 && job.values2.size()<=10 && supports_dos_composition_grid(job);
    if(!grid && !valid_step_series(job))return 256;
    std::size_t formula_bytes=0;
    for(const auto& part:job.components)formula_bytes+=part.formula.size();
    return formula_bytes<=12*76 ? extended_point_limit : 256;
}

std::size_t dos_composition_point_limit(const DosJob& job) {
    auto limit=input_point_limit(job);
    if(job.shock) {
        // Reserve both inner dimensions before expanding compositions,
        // primary axes and any replaced input energy. Divide to avoid overflow.
        limit=256;
        if(!job.shock_third_values.empty())limit/=job.shock_third_values.size();
        if(!job.shock_targets.empty())limit/=job.shock_targets.size();
    }
    if(!job.energy_series_override)return limit;
    const auto energies=job.energy_series_override->requested_values_kJ_kg.size();
    // Step counts the full input grid, even though the solver visits only
    // one energy per composition. An explicit energy list remains bounded.
    if((job.step || job.shock) && energies)return limit/energies;
    return energies<=256 ? limit : 0;
}

namespace {
// Bracketed quantities are relative moles. Apply the same one-kilogram
// normalization and representability checks to single jobs and N rows.
ElementVector normalized_elements(const ElementVector& raw) {
    double mass_g=0;
    for(size_t i=0;i<raw.size();++i) {
        if(raw[i]==0)continue;
        const auto mass=atomic_mass_g_mol(i);
        if(!mass)throw std::runtime_error("atomic mass unavailable for "+std::string(element_symbols[i]));
        const double contribution=raw[i]*(*mass);
        if(!(contribution>0) || !std::isfinite(contribution))throw std::runtime_error("elemental mass cannot be represented");
        const double sum=mass_g+contribution;
        if(sum==mass_g || (mass_g>0 && sum==contribution))throw std::runtime_error("elemental mass contribution cannot be represented");
        mass_g=sum;
    }
    if(!std::isfinite(mass_g)||mass_g<=0)throw std::runtime_error("invalid elemental composition");
    ElementVector normalized{};
    for(size_t i=0;i<raw.size();++i) {
        normalized[i]=raw[i]/mass_g*1000;
        if(raw[i]>0 && (normalized[i]==0 || !std::isfinite(normalized[i])))
            throw std::runtime_error("normalized element amount cannot be represented");
    }
    return normalized;
}

DosJob Parser::parse(const AstraHeader* catalog) {
    if(s.size()>dos_source_limit) fail("input exceeds 1 MiB");
    const bool table_header=catalog!=nullptr;
    DosJob j{};j.source=s;std::set<std::string> directives;
    bool& technical_units=j.input_technical_units;
    bool step=false, diagnostic_requested=false;size_t iteration_ranges=0;
    j.astra_user_database=table_header;
    while(peek()=='<') {
        expect('<');
        do {
            // The catalog selectors have already been validated. Keeping the
            // original header preserves physical lines and error columns.
            if(catalog && catalog->skip_selector(pos))continue;
            if(digit(peek())) {
                const auto integer=[&]() {
                    ws();
                    const size_t start=pos;
                    while(pos<s.size() && digit(s[pos]))++pos;
                    if(start==pos)fail("expected iteration number");
                    const auto value=s.substr(start,pos-start);
                    ws();
                    if(pos<s.size() && digit(s[pos]))
                        fail("Запишите каждый номер итерации без пробелов и переносов, например <010-015>.");
                    const auto first=value.find_first_not_of('0');
                    return first==std::string::npos?std::string("0"):value.substr(first);
                };
                const auto first=integer();expect('-');const auto last=integer();
                if(first.size()>last.size() || (first.size()==last.size() && first>last))fail("iteration range start exceeds end");
                if(++iteration_ranges>3)fail("at most three iteration ranges are supported");
                diagnostic_requested=true;
                continue;
            }
            std::string n=directive_token(s,pos,s.size());
            if(n.empty())fail("expected identifier");
            try { n=directive_name(n); } catch(const std::exception& e){fail(e.what());}
            const bool output_switch=n=="PRM"||n=="PRR"||n=="PRP"||n=="PRC"||n=="PRSI"||n=="PRTE"||n=="PRDOM"||n=="PRFULL"||n=="ION"||n=="NOION"||n=="STEP"||n=="LIST"||n=="INSI"||n=="INTE";
            const bool first_directive=directives.insert(n).second;
            if(!first_directive && !output_switch && n!="PR0" && n!="CONTR" && n!="LAST" && n!="DIF")fail("duplicate directive "+n);
            if(n=="CONTR" || n=="LAST")diagnostic_requested=true;
            if(n=="PR0" && first_directive)j.warnings.push_back("Pr0 распознана, в Ethermo не применяется; её полная семантика ASTRA не подтверждена. Используется обычный формат отчёта Ethermo; эквивалентность ASTRA не гарантирована.");
            if(n=="DIF" && first_directive)j.warnings.push_back("Директива Dif распознана, но коэффициенты диффузии в Ethermo не рассчитываются и недоступны.");
            if(n=="INTE")technical_units=true; else if(n=="INSI")technical_units=false;
            else if(n=="PRTE")j.print_technical_units=true; else if(n=="PRSI")j.print_technical_units=false;
            else if(n=="PRM")j.print_mode=DosPrintMode::molar;
            else if(n=="PRR")j.print_mode=DosPrintMode::volume_fraction;
            else if(n=="PRP")j.print_mode=DosPrintMode::partial_pressure;
            else if(n=="PRC")j.print_mode=DosPrintMode::number_density;
            else if(n=="PRFULL")j.print_full_composition=true;
            else if(n=="PRDOM")j.print_full_composition=false;
            else if(n=="ION")j.ionized=true;
            else if(n=="NOION")j.ionized=false;
            else if(n=="SHOCK")j.shock=true;
            else if(n=="NOSOL")j.no_sol=!table_header; // Validate private phases after END/ENDEND.
            else if(n=="FREX")j.frozen_nozzle=true;
            else if(n=="STEP")step=true;
            else if(n=="LIST")step=false;
        } while(take('<'));
        expect('>');
    }
    if(diagnostic_requested)j.warnings.push_back("Диагностические директивы ASTRA распознаны, но подробный вывод итераций и вспомогательных результатов ASTRA в Ethermo недоступен; основной отчёт сохранён.");
    std::set<std::string> keys; std::vector<std::pair<std::string,std::vector<double>>> state;
    std::array<std::string,3> step_literals;
    ElementVector raw{}; std::vector<ElementVector> formulas; std::vector<double> alphas;
    std::vector<std::optional<double>> nozzle_conditions;
    std::array<std::optional<std::vector<double>>,10> variables{};
    std::array<std::optional<size_t>,10> first_use{},first_assignment{};
    std::vector<std::pair<size_t,unsigned>> mole_variables;
    std::map<std::string,unsigned> mx_component_groups;
    bool elements_used=false, components_used=false, repeated_axis=false;
    bool repeated_component=false, zero_literal_portion=false;
    do {
        if(take('[')) {
            const size_t element_start=pos-1;
            elements_used=true;
            check_formula_letters(pos,s.find_first_of("]=,;",pos));
            std::string key=name(true); const auto k=insensitive_element(key);if(!k)fail("unsupported element "+key);expect(']');expect('=');
            if(!keys.insert("["+key+"]").second) {
                pos=element_start;
                const auto label="["+std::string(element_symbols[*k])+"]";
                fail("Элемент "+label+" задан повторно. Оставьте одну запись. Для серии составов задайте переменную, например "+label+"=N0 и N0=1,2.");
            }
            if(peek()=='N' || peek()=='n') {
                const auto start=pos++;
                if(!digit(peek()))fail("expected N0 through N9 for element amount");
                const auto column=static_cast<unsigned>(s[pos++]-'0');
                if(!first_use[column])first_use[column]=start;
                mole_variables.emplace_back(*k,column);
                continue;
            }
            // In ASTRA a numeric list here overwrites a single elemental
            // amount. It never adds an axis, even in Step mode.
            bool overwritten=false;
            for(;;) {
                const double amount=number();
                if(amount<0)fail("negative element amount");
                raw[*k]=amount;
                if(peek()!=',')break;
                const auto comma=pos++;
                const auto next=peek();
                if(!digit(next) && next!='+' && next!='-' && next!='.') {pos=comma;break;}
                overwritten=true;
            }
            if(overwritten) {
                if(raw[*k]==0)fail("the last amount in an element list must be positive");
                j.warnings.push_back("Для ["+std::string(element_symbols[*k])+"] взято последнее число списка. Этот список не задаёт серию составов.");
            }
        } else if(take('(')) {
            components_used=true;
            ws(); std::optional<unsigned> variable;
            if(pos<s.size() && (s[pos]=='N'||s[pos]=='n')) {
                const size_t saved=pos++;ws();
                if(pos<s.size() && digit(s[pos])) {
                    variable=static_cast<unsigned>(s[pos++]-'0');
                    if(!first_use[*variable])first_use[*variable]=saved;
                } else pos=saved;
            }
            double n=variable?0:number();
            if(n<0)fail("mass percentage cannot be negative");
            if(!variable && n==0)zero_literal_portion=true;
            expect('%');std::string f=formula();
            std::optional<double> enthalpy, density;
            if(take('[')) {
                enthalpy=number();
                if(technical_units) {
                    const double converted=*enthalpy*4.184;
                    if(!std::isfinite(converted) || (*enthalpy!=0 && converted==0))fail("component energy cannot be converted to SI");
                    enthalpy=converted;
                }
                if(take('$')) { density=number(); if(*density<0)fail("component density cannot be negative"); }
                expect(']');
            }
            expect(')');
            // A literal zero contributes no feed, including under DEL or FIX.
            if((variable || n>0 || syntax!=DosFormulaSyntax::astra) &&
               !keys.insert("("+f+")").second)repeated_component=true;
            // Check the formula even at zero mass. An N column may need a
            // molar mass in only some rows, so check it with each positive
            // contribution when normalizing those rows.
            try {
                const bool defer_mass=syntax==DosFormulaSyntax::astra && (variable || n==0);
                formulas.push_back(defer_mass ? parse_formula_composition(f,syntax) : parse_formula(f,syntax));
            } catch(const std::exception& e){fail(e.what());}
            j.components.push_back({f,n,0,enthalpy,density,variable});j.percentage_sum+=n;if(!std::isfinite(j.percentage_sum))fail("percentage sum overflow");
        } else {
            const auto key_start=pos;
            std::string key=name(true);
            if(key=="N" || key=="MX") {ws();if(pos<s.size() && digit(s[pos]))key+=s[pos++];}
            expect('=');
            if(key=="MX1" || key=="MX2") {
                // Repeated MX assignments continue the same list in input order.
                const auto id=static_cast<unsigned>(key[2]-'0');
                const auto group=std::find_if(j.mixtures.begin(),j.mixtures.end(),[&](const DosMixture& m){return m.id==id;});
                auto& mixture=group==j.mixtures.end() ? j.mixtures.emplace_back(DosMixture{id,technical_units,{}}) : *group;
                for(;;) {
                    ws();std::string name;
                    const auto component_start=pos;
                    while(pos<s.size() && s[pos]!=',' && s[pos]!=';' && s[pos]!='(')formula_character(name);
                    check_formula_letters(component_start,pos);
                    normalize_astra_product_prefix(name);
                    const auto prefix=astra_condensed_prefix(name);
                    if(!prefix || prefix==name.size()) {
                        pos=component_start;
                        // A bare star in a legacy list can make DOSBox
                        // silently ignore the group. Suggest a correction
                        // only when the rest is a valid condensed formula.
                        if(name.compare(0,astra_printed_star.size(),astra_printed_star)==0)
                            name.replace(0,astra_printed_star.size(),1,'*');
                        if(name.size()>1 && name.size()<=80 && name.front()=='*') {
                            bool valid=false;
                            try { (void)parse_formula(name.substr(1),DosFormulaSyntax::astra);valid=true; }
                            catch(const std::runtime_error&) {}
                            if(valid)fail("Для компонента "+key+" перед звёздочкой нужен префикс конденсата. Укажите K"+name+".");
                        }
                        fail("Для компонента "+key+" укажите K или целое число без знака перед звёздочкой и формулу, например K*Na или 1*Na.");
                    }
                    const auto formula=upper(name.substr(prefix));
                    ElementVector atoms{};
                    try {atoms=parse_formula(formula,DosFormulaSyntax::astra);}catch(const std::exception& e){fail(std::string("invalid solution component: ")+e.what());}
                    std::optional<std::array<double,4>> coefficients;
                    if(take('(')) {
                        // A separator advances one position even for a blank
                        // field. Only a, b, c and d belong to this component.
                        std::array<double,4> values{};
                        for(size_t i=0;i<values.size();++i) {
                            if(i && !take('$'))break;
                            const char first=peek();
                            if(first!='$' && first!=')')values[i]=number();
                        }
                        expect(')');
                        coefficients=values;
                    }
                    const auto [owner,inserted]=mx_component_groups.emplace(formula,id);
                    if(!inserted) {
                        if(owner->second==id)fail("duplicate solution component "+name);
                        fail("solution component belongs to both mixtures: "+name);
                    }
                    if(mixture.components.size()>=4096)fail("solution component limit exceeded");
                    mixture.components.push_back({name,atoms,coefficients});
                    if(peek()!=',')break;
                    // A digit cannot start another assignment. Validate the
                    // whole prefix with astra_condensed_prefix on the next pass.
                    const auto save=pos++;ws();
                    bool next=pos<s.size() && (digit(s[pos]) || s[pos]=='*' ||
                        s.compare(pos,astra_printed_star.size(),astra_printed_star)==0);
                    if(pos<s.size() && static_cast<unsigned char>(s[pos])>=128)check_formula_letters(pos,pos+2);
                    if(pos<s.size() && (s[pos]=='k'||s[pos]=='K')) {
                        ++pos;ws();
                        next=pos<s.size() && (s[pos]=='*' || s.compare(pos,astra_printed_star.size(),astra_printed_star)==0);
                    }
                    pos=save;
                    if(!next)break;
                    ++pos;
                }
                continue;
            }
            if(key.size()==2 && key[0]=='N' && digit(key[1])) {
                const auto index=static_cast<unsigned>(key[1]-'0');
                // Repeated assignments extend the same column, including
                // duplicate percentages. N columns are paired by row index.
                if(!variables[index]) {
                    first_assignment[index]=key_start;
                    variables[index].emplace();
                }
                auto& values=*variables[index];
                for(;;) {
                    if(values.size()>=20)fail("composition variable supports at most 20 values");
                    const double value=number();
                    if(value<0)fail("negative composition variable");
                    values.push_back(value);
                    if(peek()!=',')break;
                    const auto comma=pos++;
                    const char c=peek();
                    if(!digit(c) && c!='+' && c!='-' && c!='.') {pos=comma;break;}
                }
                continue;
            }
            if(key.compare(0,3,"VAR")==0 || key.compare(0,3,"DAT")==0) {
                const std::string label=key[0]=='V' ? "VARIANT" : "DATA";
                if(!abbreviation_of(key,label) && key!="DATE")
                    j.warnings.push_back("Нестандартное имя "+key+" прочитано как "+label+" по первым трём буквам.");
                metadata();
                continue;
            }
            // Canonicalize DOS abbreviations before duplicate detection.
            for(const std::string field:{"FUEL","OX","ALPHA"}) {
                if(key.compare(0,2,field,0,2)!=0)continue;
                if(field.compare(0,key.size(),key)!=0)
                    j.warnings.push_back("Нестандартное имя "+key+" прочитано как "+field+" по первым двум буквам.");
                key=field;
                break;
            }
            if(key=="FUEL" || key=="OX") {
                expect('('); const std::string f=formula(); std::optional<double> energy,density;
                if(take('[')) {
                    const double v=number(); const double converted=technical_units?v*4.184:v;
                    if(!std::isfinite(converted) || (v!=0 && converted==0))fail("fuel energy cannot be converted to SI");
                    energy=converted;
                    if(take('$')) {
                        density=number();
                        if(*density<0)fail("FUEL/OX density cannot be negative");
                    }
                    expect(']');
                }
                expect(')'); ElementVector atoms{};
                try {atoms=parse_formula(f,syntax);} catch(const std::exception& e){fail(e.what());}
                auto& component=key=="FUEL" ? j.fuel : j.oxidizer;
                if(!component) {
                    component=std::make_shared<DosFuelComponent>(DosFuelComponent{f,atoms,energy,density});
                } else {
                    // Equal atom totals alone do not identify the input.
                    // An omitted energy or density also differs from zero.
                    if(upper(component->formula)!=upper(f) || component->atoms!=atoms ||
                       component->energy_kJ_kg!=energy || component->density!=density) {
                        pos=key_start;
                        fail("Повтор "+key+" с другими данными. Оставьте одну запись для "+key+
                             ". Проверьте формулу, энергию и плотность.");
                    }
                    if(keys.insert(key).second)
                        j.warnings.push_back("Повтор "+key+". Одинаковые записи учтены один раз. Состав может отличаться от DOSBox.");
                }
                continue;
            }
            if(key=="ALPHA") {
                // ASTRA appends each assignment in input order. Count the
                // first value of every assignment towards the same limit.
                // A missing digit or point can also precede or follow a
                // visible ALPHA value. A comma before another key is safe.
                for(size_t start=pos;;) {
                    if(alphas.size()>=20)fail("ALPHA supports at most 20 values");
                    ws();
                    note_number_breaks(start,pos);
                    alphas.push_back(number());
                    const auto delimiter=peek();
                    if(number_breaks)note_number_breaks(s.find_last_not_of(" \t\r\n",pos-1)+1,pos);
                    if(delimiter!=',')break;
                    const auto comma=pos++;
                    const char c=peek();
                    if(!digit(c) && c!='+' && c!='-' && c!='.') {pos=comma;break;}
                    start=comma+1;
                }
                continue;
            }
            // Each assignment extends the same list. Mode restrictions and
            // species limits apply to all entries, regardless of grouping.
            if(key=="FIX") {
                for(;;) {
                    ws(); std::string species_name;
                    const auto species_start=pos;
                    while(pos<s.size()) {
                        const char c=s[pos];
                        if(c==',' || c==';')break;
                        if(c=='-') {
                            // Look past whitespace without moving the error
                            // position. The next minus separates e- and its amount.
                            const auto next=s.find_first_not_of(" \t\r\n",pos+1);
                            const bool negative_charge=species_name.empty() && next<s.size() && digit(s[next]);
                            const bool electron_minus=(species_name=="e" || species_name=="E") && next<s.size() && s[next]=='-';
                            if(!negative_charge && !electron_minus && !fix_exponent_minus())break;
                        }
                        formula_character(species_name);
                    }
                    if(species_name.empty())fail("expected FIX species");
                    normalize_astra_product_prefix(species_name);
                    const auto phase_prefix=astra_condensed_prefix(species_name);
                    const bool condensed=phase_prefix!=0;
                    const bool electron=electron_name(species_name);
                    if(!electron)check_formula_letters(species_start,pos);
                    int charge=electron?-1:0;size_t formula_start=phase_prefix;
                    if(!electron && (species_name[0]=='+'||species_name[0]=='-')) {
                        size_t end=1;while(end<species_name.size() && digit(species_name[end]))++end;
                        if(end==1 || end==species_name.size() || species_name[end]!='*')fail("invalid FIX ion charge");
                        int magnitude{};const auto parsed=std::from_chars(species_name.data()+1,species_name.data()+end,magnitude);
                        if(parsed.ec!=std::errc{} || parsed.ptr!=species_name.data()+end || magnitude<=0)fail("invalid FIX ion charge");
                        charge=species_name[0]=='-'?-magnitude:magnitude;formula_start=end+1;
                    }
                    ElementVector atoms{};
                    try {if(!electron)atoms=parse_formula(species_name.substr(formula_start),DosFormulaSyntax::astra);}
                    catch(const std::exception& e){fail(std::string("invalid FIX species: ")+e.what());}
                    expect('-'); const double amount=number();
                    if(!(amount>0))fail("FIX amount must be positive");
                    j.fixed_species.push_back({species_name,atoms,condensed,amount,charge,electron});
                    if(j.fixed_species.size()>20)fail("FIX supports at most 20 species");
                    if(peek()!=',')break;
                    const auto save=pos++; ws(); const auto start=pos;
                    while(pos<s.size() && s[pos]!=',' && s[pos]!=';') ++pos;
                    const auto next=s.substr(start,pos-start); pos=save;
                    if(next.empty() || next.find('=')!=std::string::npos || next[0]=='[' || next[0]=='(')break;
                    ++pos;
                }
                continue;
            }
            if(key=="DEL") {
                for(;;) {
                    ws(); std::string name;
                    const auto species_start=pos;
                    while(pos<s.size() && s[pos]!=',' && s[pos]!=';')formula_character(name);
                    if(name.empty())fail("empty DEL species");
                    normalize_astra_product_prefix(name);
                    const auto phase_prefix=astra_condensed_prefix(name);
                    const bool condensed=phase_prefix!=0;
                    const bool electron=electron_name(name);
                    if(!electron)check_formula_letters(species_start,pos);
                    int charge=electron?-1:0;size_t formula_start=phase_prefix;
                    if(!electron && !name.empty() && (name[0]=='+'||name[0]=='-')) {
                        size_t end=1;while(end<name.size() && digit(name[end]))++end;
                        if(end==1 || end==name.size() || name[end]!='*')fail("invalid DEL ion charge");
                        int magnitude{};const auto parsed=std::from_chars(name.data()+1,name.data()+end,magnitude);
                        if(parsed.ec!=std::errc{} || parsed.ptr!=name.data()+end || magnitude<=0)fail("invalid DEL ion charge");
                        charge=name[0]=='-'?-magnitude:magnitude;formula_start=end+1;
                    }
                    const auto formula=name.substr(formula_start);
                    ElementVector atoms{};
                    try { if(!electron)atoms=parse_formula_composition(formula,DosFormulaSyntax::astra); }
                    catch(const std::exception& e){fail(std::string("invalid DEL species: ")+e.what());}
                    j.exclusions.push_back({name,atoms,condensed,charge,electron,species_start});
                    if(j.exclusions.size()>20)fail("DEL supports at most 20 species");
                    if(peek()!=',')break;
                    const auto save=pos++; ws(); const auto start=pos;
                    while(pos<s.size() && s[pos]!=',' && s[pos]!=';') ++pos;
                    const auto next=s.substr(start,pos-start); pos=save;
                    if(next.empty() || next.find('=')!=std::string::npos || next[0]=='[' || next[0]=='(')break;
                    ++pos;
                }
                continue;
            }
            if(key=="TFR") {
                if(!keys.insert(key).second)j.warnings.push_back("Tfr задан повторно; используется последнее значение.");
                const double value=number();
                if(value<0)fail("Tfr must be nonnegative");
                j.freeze_temperature_K=value;
                continue;
            }
            if(key=="PA" || key=="FOTH" || key=="DOTH" || key=="PS" || key=="WS") {
                keys.insert(key);
                if(key=="PS" || key=="WS") {
                    if(keys.count("PS") && keys.count("WS"))fail("Shock requires exactly one of PS or WS");
                    for(;;) {
                        if(j.shock_targets.size()>=256)fail("too many shock targets");
                        j.shock_targets.push_back(number());
                        if(peek()!=',')break;
                        const auto comma=pos++;
                        const char c=peek();
                        if(!digit(c) && c!='+' && c!='-' && c!='.') {pos=comma;break;}
                    }
                } else {
                    if(keys.count("PA")+keys.count("FOTH")+keys.count("DOTH")>1)fail("PA, FOTH and DOTH are mutually exclusive");
                    if(key=="FOTH")j.nozzle_ratio_kind=DosNozzleRatioKind::area;
                    if(key=="DOTH")j.nozzle_ratio_kind=DosNozzleRatioKind::diameter;
                    const auto value=[&]() -> std::optional<double> {
                        const char c=peek();
                        check_nozzle_kp();
                        if((c>='A'&&c<='Z')||(c>='a'&&c<='z')) {
                            if(name(true)!="KP")fail("nozzle condition requires a number or KP");
                            return std::nullopt;
                        }
                        const double p=number();
                        if(key=="DOTH" && p>=1 && !std::isfinite(p*p))fail("DOTH area ratio is not representable");
                        return p;
                    };
                    const auto append=[&]() {
                        if(nozzle_conditions.size()>=6)fail("nozzle condition supports at most six values");
                        nozzle_conditions.push_back(value());
                    };
                    append();
                    while(true) {
                        ws();if(pos>=s.size()||s[pos]!=',')break;
                        const size_t save=pos++;ws();const char c=peek();
                        bool next=digit(c)||c=='+'||c=='-'||c=='.';
                        if(!next)check_nozzle_kp();
                        if(!next && (c=='K'||c=='k')) {
                            const size_t start=pos;const auto token=name(true);ws();
                            next=token=="KP" && (pos>=s.size() || s[pos]!='=');pos=start;
                        }
                        if(!next){pos=save;break;}
                        append();
                    }
                }
                continue;
            }
            if(key!="P"&&key!="T"&&key!="I"&&key!="V"&&key!="U"&&key!="S") {
                pos=key_start;
                fail("unknown assignment "+key);
            }
            // Repeated assignments extend the named list in its original
            // position. Step always belongs to the second distinct key.
            if(keys.insert(key).second) {
                state.emplace_back(key,std::vector<double>{});
            } else repeated_axis=true;
            const auto axis=std::find_if(state.begin(),state.end(),[&](const auto& a){return a.first==key;});
            if(axis==state.end())fail("duplicate state variable");
            auto& vals=axis->second;
            for(;;) {
                if(vals.size()>=256)fail("too many points");
                const bool capture=step && axis==state.begin()+1 && vals.size()<step_literals.size();
                vals.push_back(number(capture?&step_literals[vals.size()]:nullptr));
                if(peek()!=',')break;
                const auto comma=pos++;
                const char c=peek();
                if(!digit(c) && c!='+' && c!='-' && c!='.') {pos=comma;break;}
                if(temperature_breaks && key=="T" && (digit(c) || c=='.'))
                    for(auto i=comma+1;i<pos;++i)
                        if(s[i]=='\n')temperature_breaks->push_back(i);
            }
        }
    } while(next_assignment());
    const auto source_end = pos;
    const bool has_tail = !done();
    // The following table determines whether the job actually contains ions.
    if(table_header)j.ionized=false;
    const bool pt=keys.count("P")&&keys.count("T"), pi=keys.count("P")&&keys.count("I"), vt=keys.count("V")&&keys.count("T"), vu=keys.count("V")&&keys.count("U"), ps=keys.count("P")&&keys.count("S"), vs=keys.count("V")&&keys.count("S");
    const bool shock_pressure=keys.count("PS")!=0,shock_velocity=keys.count("WS")!=0;
    if(j.shock) {
        if(state.size()!=3 || !keys.count("P") || !keys.count("I") || !keys.count("V") || (bool(shock_pressure)==bool(shock_velocity)) || !nozzle_conditions.empty())
            fail("Shock requires P,I,V and exactly one of PS or WS");
    } else {
        if(shock_pressure || shock_velocity)fail("PS and WS require Shock");
        if(state.size()!=2||!(pt||pi||vt||vu||ps||vs))fail("expected exactly P,T, P,I, P,S, V,T, V,U or V,S");
    }
    const bool fuel_input=bool(j.fuel) || bool(j.oxidizer) || !alphas.empty();
    const bool plain_state=!shock_pressure && !shock_velocity && !fuel_input && nozzle_conditions.empty();
    // DEL can precede the fields that determine the mode. Look up absent
    // gases by their full formula, checking overflow on the known masses.
    const bool shock_gases=j.shock;
    const bool liquid_equilibrium=j.no_sol && !j.shock && nozzle_conditions.empty() && j.mixtures.empty();
    const bool nozzle_gases=!nozzle_conditions.empty() && !j.shock && j.mixtures.empty();
    // A private gas table can also omit a DEL formula with no known mass.
    const bool optional_gas=shock_gases || nozzle_gases || (nozzle_conditions.empty() &&
                            (ordinary_or_fuel_equilibrium(j) || liquid_equilibrium || !j.mixtures.empty()));
    for(const auto& entry:j.exclusions) {
        if(entry.electron)continue;
        auto checked=entry.atoms;
        if(optional_gas && !entry.condensed && (!entry.charge || (!table_header && !j.ionized) || shock_gases)) {
            bool any_known=false;
            for(size_t e=0;e<checked.size();++e)if(checked[e]>0) {
                if(atomic_mass_g_mol(e))any_known=true;
                else checked[e]=0;
            }
            if(!any_known)continue;
        }
        const auto start=entry.condensed || entry.charge ? entry.source_name.find('*')+1 : 0;
        try {molar_mass(checked,std::string_view(entry.source_name).substr(start));}
        catch(const std::exception& e) {
            pos=entry.source_offset;
            fail(std::string("invalid DEL species: ")+e.what());
        }
    }
    // Do this after validating every input field and its source position,
    // before catalog selection or filtering disabled ions. Preserve order,
    // phase, charge and the formula spelling that distinguishes isomers.
    const auto first_only=[&](auto& entries,bool fixed) {
        const auto label=[](const auto& entry) {
            if(entry.electron)return AstraFormulaIdentity{};
            const auto start=entry.condensed || entry.charge ? entry.source_name.find('*')+1 : 0;
            return astra_formula_identity(entry.source_name.substr(start));
        };
        for(auto it=entries.begin();it!=entries.end();) {
            const auto first=std::find_if(entries.begin(),it,[&](const auto& seen) {
                return seen.condensed==it->condensed && seen.charge==it->charge &&
                       seen.electron==it->electron && seen.atoms==it->atoms && label(seen)==label(*it);
            });
            if(first==it) {++it;continue;}
            j.warnings.push_back(std::string("Повтор ")+(fixed?"FIX=":"DEL=")+it->source_name+
                " пропущен. Для "+first->source_name+
                (fixed?" сохранено первое заданное количество.":" в списке DEL оставлена первая запись."));
            it=entries.erase(it);
        }
    };
    first_only(j.exclusions,false);
    first_only(j.fixed_species,true);
    // Exclusions of already disabled ions have no effect on a feed.
    const bool inactive_only=!table_header && !j.ionized && j.fixed_species.empty() &&
        ordinary_dos_mode(j) && !j.exclusions.empty() &&
        std::all_of(j.exclusions.begin(),j.exclusions.end(),[](const auto& e){return e.charge!=0;});
    const bool ordinary=plain_state && (ordinary_dos_state(j) || inactive_only);
    const bool allow_continuation=ordinary || (plain_state && supports_constrained_grid(j));
    // ASTRA combines the input portions before applying DEL or FIX to products.
    // Bracketed moles contribute to a single mixture, but only annotate an N series.
    const bool ordinary_portions=ordinary || (allow_continuation && (syntax==DosFormulaSyntax::astra ||
        (!zero_literal_portion &&
         std::any_of(j.components.begin(),j.components.end(),[](const auto& c){return c.variable.has_value();}) &&
         std::all_of(variables.begin(),variables.end(),[](const auto& column){
             return !column || std::find(column->begin(),column->end(),0.0)==column->end();
         }))));
    const bool fuel_grid=fuel_input && !j.shock && !has_nonideal_mx(j);
    const bool chamber_grid=!nozzle_conditions.empty() && !j.shock &&
                            (!fuel_input || fuel_grid);
    if(!mole_variables.empty()) {
        if(components_used)fail("Выберите один способ задания серии N. Переменные количества элементов в молях нельзя смешивать с массовыми порциями.");
        const bool phase_series=syntax==DosFormulaSyntax::astra && phase_grid_mode(j);
        // A nozzle consumes the same normalized chamber feed as an
        // ordinary state grid, independently of the outlet list.
        const bool nozzle_series=chamber_grid && !fuel_input;
        if(!j.shock && !nozzle_series && (!plain_state || (!ordinary_dos_mode(j) && !phase_series)))
            fail("N: мольная серия доступна в обычном расчёте, MX, NoSol, Shock и сопле.");
    }
    if(elements_used && components_used) {
        if(!ordinary_portions)fail("mixed element and mass inputs require an ordinary state");
        j.mixed_element_moles=raw;
    }
    // Repeated assignments extend one axis, also for FUEL/OX with MX.
    const bool list_axes=allow_continuation || j.shock || fuel_input || chamber_grid ||
        (plain_state && phase_grid_mode(j));
    if(repeated_axis && !list_axes)fail("duplicate state variable");
    // NoSol changes phase selection after the feed has been normalized.
    // Keep individual mass portions (and their energies) in the source.
    const bool nosol_portions=j.no_sol && syntax==DosFormulaSyntax::astra && !table_header &&
        !j.shock && !fuel_input && j.mixtures.empty() &&
        (liquid_equilibrium || (j.fixed_species.empty() && j.exclusions.empty()));
    // Shock and nozzle calculations use the same normalized feed. Keep
    // separate entries for portions with distinct energies or densities.
    const bool flow_portions=syntax==DosFormulaSyntax::astra && (j.shock || chamber_grid);
    // MX groups describe products. As in a variable N row, combine the
    // atoms of all positive feed portions independently of these groups.
    const bool mx_portions=syntax==DosFormulaSyntax::astra && plain_state && !j.mixtures.empty();
    const bool special_portions=nosol_portions || flow_portions || mx_portions;
    if(repeated_component && !ordinary_portions && !special_portions)fail("duplicate formula");
    if(zero_literal_portion && !(pt && ordinary && !j.ionized)) {
        if(syntax==DosFormulaSyntax::astra) {
            // Keep the original portions for the report and the completeness
            // checks on energies and densities. Only the feed skips zero mass.
            if(!special_portions && (!plain_state || !ordinary_dos_mode(j)))fail("mass percentage must be positive");
        } else {
            if(!ordinary)fail("mass percentage must be positive");
            std::set<std::string> positive;
            for(const auto& part:j.components)if(!part.variable && part.original_percent>0)positive.insert(part.formula);
            for(const auto& part:j.components)
                if(!part.variable && part.original_percent==0 && !positive.count(part.formula))
                    fail("each zero portion requires a positive fixed portion of the same formula");
        }
    }
    // A reference can precede its column. Point back to the earliest
    // unmatched name after checking both mass and mole series.
    size_t unmatched=std::string::npos;
    std::string missing,unused;
    for(size_t k=0;k<variables.size();++k) {
        if(first_use[k].has_value()==first_assignment[k].has_value())continue;
        const auto start=first_use[k] ? *first_use[k] : *first_assignment[k];
        unmatched=(std::min)(unmatched,start);
        auto& names=first_use[k] ? missing : unused;
        names+=(names.empty()?"N":", N")+std::to_string(k);
    }
    if(unmatched!=std::string::npos) {
        pos=unmatched;
        std::string issue;
        if(!missing.empty())issue="Задайте значения для "+missing+".";
        if(!unused.empty()) {
            if(!issue.empty())issue+=" ";
            issue+="Укажите в составе или уберите из задания "+unused+".";
        }
        fail(issue);
    }
    bool composition_series=false; size_t composition_count=0, longest_column=0;
    for(size_t k=0;k<variables.size();++k) {
        if(!variables[k])continue;
        const auto size=variables[k]->size();
        composition_count=composition_series ? (std::min)(composition_count,size) : size;
        longest_column=(std::max)(longest_column,size);
        composition_series=true;
    }
    if(composition_count<longest_column) {
        std::string lengths;
        for(size_t k=0;k<variables.size();++k)if(variables[k])
            lengths+=(lengths.empty()?"":", ")+std::string("N")+std::to_string(k)+" — "+std::to_string(variables[k]->size());
        j.warnings.push_back("Списки N разной длины ("+lengths+"). Учтены только полные составы ("+
                             std::to_string(composition_count)+"). Лишние значения пропущены.");
    }
    if(composition_series && fuel_input)fail("composition series cannot be combined with FUEL/OX or ALPHA");
    if(j.frozen_nozzle && (j.shock || nozzle_conditions.empty()))
        fail("Frex requires nozzle conditions and does not support Shock");
    if(j.freeze_temperature_K && !j.frozen_nozzle)
        j.warnings.push_back("Tfr без Frex игнорируется.");
    if(j.shock || !nozzle_conditions.empty()) {
        if(!j.mixtures.empty())fail("Shock and nozzle do not support MX");
        if(!neutral_gas_fixes(j))fail("В Shock и сопле через FIX можно задать только нейтральный газ.");
    }
    if(!table_header && !j.ionized && has_charged_fix(j))fail("charged FIX requires Ion model");
    if((vt||vu||vs) && !ordinary_or_fuel_equilibrium(j) && !liquid_equilibrium && j.mixtures.empty() &&
       std::any_of(j.fixed_species.begin(),j.fixed_species.end(),[](const DosFixed& f){return f.condensed;}))
        fail(vs?"FIX condensed phases require volume data unavailable for V,S":"FIX condensed phases require volume data unavailable for V,T or V,U");
    if(fuel_input && (!j.fuel || !j.oxidizer || alphas.empty()))fail("FUEL, OX and ALPHA are all required");
    if(fuel_input && (elements_used||components_used))fail("fuel input cannot be mixed with other composition inputs");
    if(fuel_input) {
        // The input limit counts every value. Only positive entries produce
        // compositions and count towards the combined grid limit.
        if(std::any_of(alphas.begin(),alphas.end(),[](double a){return a<0;}))
            fail("ALPHA cannot be negative");
        const auto active_end=std::remove(alphas.begin(),alphas.end(),0.);
        if(active_end==alphas.begin())fail("Для ALPHA требуется хотя бы одно положительное значение.");
        if(active_end!=alphas.end()) {
            j.warnings.push_back("Нулевые значения ALPHA пропущены ("+
                                 std::to_string(alphas.end()-active_end)+").");
            alphas.erase(active_end,alphas.end());
        }
        if(j.fuel->density || j.oxidizer->density) {
            j.warnings.push_back("Плотности FUEL и OX используются только для вывода плотности исходной смеси. "
                                 "Единицы не подтверждены.");
            if(vt || vu || vs)j.warnings.back()+=" Заданное V сохраняется.";
        }
    }
    if(!fuel_input&&!elements_used&&!components_used)fail("missing composition");
    if(ps && (std::any_of(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();}) ||
              (j.fuel && j.fuel->energy_kJ_kg) || (j.oxidizer && j.oxidizer->energy_kJ_kg)))
        j.warnings.push_back("Component and FUEL/OX energies are not used in P,S calculations; the specified mixture entropy is used instead.");
    if(vs && (std::any_of(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();}) ||
              (j.fuel && j.fuel->energy_kJ_kg) || (j.oxidizer && j.oxidizer->energy_kJ_kg)))
        j.warnings.push_back("Component and FUEL/OX energies are not used in V,S calculations; the specified mixture entropy is used instead.");
    const bool component_energy=(ordinary || nosol_portions || mx_portions || (j.shock && state[2].first!="I") || (chamber_grid && !fuel_input && !j.no_sol) ||
        (!table_header && plain_state && ordinary_dos_mode(j))) &&
        (pi||vu) && !j.components.empty() &&
        std::all_of(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();});
    const bool fuel_energy=(fuel_grid || (j.shock && fuel_input && state[2].first!="I")) &&
        (pi || vu) && j.fuel->energy_kJ_kg && j.oxidizer->energy_kJ_kg;
    // Step always describes the second parameter, regardless of the size of
    // the first list. Expand it before checking the total number of points.
    auto& second_values=state[1].second;
    if(step) {
        const bool extended_step=allow_continuation || (nozzle_conditions.empty() && extended_fuel_mode(j,pt || vt)) ||
                                 (component_energy && !j.shock && !chamber_grid && !j.no_sol && !mx_portions);
        if(second_values.size()!=3)fail("Step needs start, step, end");
        DosStep requested{state[1].first,second_values[0],second_values[1],second_values[2],technical_units};
        requested.exact_end=exact_step_end(requested,step_literals);
        try {
            second_values=expand_step(requested,extended_step?extended_point_limit:256);
        } catch(const std::invalid_argument& error) {fail(error.what());}
        if(extended_step && (second_values.size()>1 || ((component_energy || fuel_energy) && !table_header)))
            j.step=std::make_shared<const DosStep>(requested);
    }
    const auto to_si=[&](const std::string& key,double value) {
        const double factor=state_unit_factor(key,technical_units);
        const double converted=value*factor;
        if(!std::isfinite(converted)||(value!=0 && converted==0))fail("state value cannot be converted to SI");
        return converted;
    };
    // ASTRA derives one I or U per composition when the energy of every
    // component is known. Keep the requested list for the report. The other
    // axis is still independent, even when it follows the energy in the file.
    if(component_energy || fuel_energy) {
        const std::string energy_axis=pi?"I":"U";
        auto& requested=state[state[0].first==energy_axis?0:1].second;
        if(requested.size()>1) {
            if(table_header)j.step.reset();
            if(!j.step && requested.size()>256)fail("too many points");
            DosEnergySeriesOverride replaced{energy_axis,{},std::nullopt};
            for(double value:requested) {
                const double converted=to_si(energy_axis,value);
                if(!std::isfinite(converted*1000))fail("invalid series energy value");
                replaced.requested_values_kJ_kg.push_back(converted);
            }
            j.energy_series_override=std::move(replaced);
            requested.resize(1);
            j.warnings.push_back("Введённая серия "+energy_axis+" заменена энергией компонентов для каждого состава.");
        }
    }
    if(list_axes) {
        // ASTRA visits a run of equal coordinates once, including runs
        // within one assignment. Step still uses a list for its first
        // parameter. Composition rows and replaced energies keep their order.
        const auto collapse=[](std::vector<double>& values) {
            values.erase(std::unique(values.begin(),values.end()),values.end());
        };
        collapse(state[0].second);
        if(!step)collapse(second_values);
    }
    const bool first_series=state[0].second.size()>1;
    const bool two_axes=first_series && second_values.size()>1;
    if(two_axes && state[0].second.size()>(j.step?extended_point_limit:256)/second_values.size())fail("too many points");
    const size_t thermodynamic_count=state[0].second.size()*second_values.size();
    if(fuel_input && !fuel_grid && !j.shock && thermodynamic_count>1 && (two_axes || !(pt||pi)))
        fail("ALPHA thermodynamic grids require a regular FUEL/OX calculation");
    if(fuel_input && !j.shock && pi && j.fuel->energy_kJ_kg && j.oxidizer->energy_kJ_kg &&
       thermodynamic_count>1 && (two_axes || state[first_series?0:1].first!="P"))
        fail("FUEL/OX component enthalpies replace I for each ALPHA; specify one I");
    // DOS uses component energies only when I is one of the first two axes.
    j.shock_third_i=j.shock && state[2].first=="I";
    if(j.shock_third_i && ((fuel_input && (j.fuel->energy_kJ_kg || j.oxidizer->energy_kJ_kg)) ||
        std::any_of(j.components.begin(),j.components.end(),[](const auto& c){return c.enthalpy_kJ_kg.has_value();})))
        j.warnings.push_back("В режиме Shock заданное третьим параметром I определяет начальную энтальпию. Энтальпии компонентов не применялись.");
    // A one-point Step is a fixed state for N, ALPHA and Shock.
    const bool retain_thermodynamic_axis=!(thermodynamic_count==1 && (composition_series || fuel_input || component_energy || j.shock));
    if(two_axes) {
        j.axis=state[0].first;for(double v:state[0].second)j.values.push_back(to_si(j.axis,v));
        j.axis2=state[1].first;for(double v:second_values)j.values2.push_back(to_si(j.axis2,v));
    } else if(first_series) {
        j.axis=state[0].first;for(double v:state[0].second)j.values.push_back(to_si(j.axis,v));
    } else if(((step && !chamber_grid)||second_values.size()>1) && retain_thermodynamic_axis) {
        j.axis=state[1].first;for(double v:second_values)j.values.push_back(to_si(j.axis,v));
    }
    j.tv=vt; j.uv=vu; j.ps=ps; j.vs=vs;
    for(const auto& x:state){double v=to_si(x.first,x.second.front());if(x.first=="P")j.pressure_MPa=v;else if(x.first=="T")j.temperature_K=v;else if(x.first=="V")j.volume_m3_kg=v;else if(x.first=="I"){j.hp=true;j.enthalpy_kJ_kg=v;}else if(x.first=="U")j.internal_energy_kJ_kg=v;else if(x.first=="S")j.entropy_kJ_kg_K=v;}
    if(j.shock) {
        if(!(j.volume_m3_kg>0))fail("Shock requires V>0");
        if(state[2].second.size()>1) {
            j.shock_third_axis=state[2].first;
            for(double value:state[2].second)j.shock_third_values.push_back(to_si(j.shock_third_axis,value));
        }
        if(shock_pressure) {
            for(auto& value:j.shock_targets) {
                value=to_si("P",value);
                if(!std::isfinite(value*1e6))fail("PS cannot be converted to Pa");
            }
            j.shock_final_pressure_MPa=j.shock_targets.front();
        } else j.shock_velocity_m_s=j.shock_targets.front();
        if(j.shock_targets.size()==1)j.shock_targets.clear();
        if(!j.shock_targets.empty() || !j.shock_third_values.empty() || composition_count>1)
            j.warnings.push_back("Shock. Ethermo перебирает все сочетания значений и составы N. DOSBox может вывести только часть из них.");
    }
    for(const auto& value:nozzle_conditions) {
        if(j.nozzle_ratio_kind) {j.nozzle_ratio_conditions.push_back(value);continue;}
        if(!value) {j.nozzle_conditions_MPa.push_back(std::nullopt);continue;}
        const double converted=to_si("P",*value);
        if(!std::isfinite(converted*1e6))fail("PA cannot be converted to Pa");
        j.nozzle_exit_pressures_MPa.push_back(converted);j.nozzle_conditions_MPa.push_back(converted);
    }
    // Keep every condition in input order. The report checks each outlet
    // against its own chamber; reject only lists with no usable pair.
    if(!j.nozzle_conditions_MPa.empty() && std::none_of(j.nozzle_conditions_MPa.begin(),j.nozzle_conditions_MPa.end(),
       [upper=nozzle_pressure_bound_Pa(j)](const auto& p){return !p || valid_exit_pressure(*p,upper);}))
        fail("PA requires 0<PA<P");
    if(j.nozzle_ratio_kind && std::none_of(j.nozzle_ratio_conditions.begin(),j.nozzle_ratio_conditions.end(),
       [](const auto& ratio){return !ratio || *ratio>=1;}))
        fail("nozzle ratio must be at least one");
    if(technical_units)j.warnings.push_back("Input technical units converted to SI: P from ata to MPa, I, U and component energies from kcal/kg to kJ/kg.");
    if(technical_units && (j.ps||j.vs))j.warnings.push_back("Input entropy converted from kcal/(kg K) to kJ/(kg K).");
    if((!(j.tv||j.uv||j.vs)&&(j.pressure_MPa<=0||!std::isfinite(j.pressure_MPa*1e6)))||((j.tv||j.uv||j.vs)&&j.volume_m3_kg<=0)||(!(j.hp||j.uv||j.ps||j.vs)&&j.temperature_K<=0)||(j.hp&&!std::isfinite(j.enthalpy_kJ_kg*1000))||(j.uv&&!std::isfinite(j.internal_energy_kJ_kg*1000))||((j.ps||j.vs)&&!std::isfinite(j.entropy_kJ_kg_K*1000)))fail("invalid or unrepresentable state value");
    const auto validate_series=[&](const std::string& axis,const std::vector<double>& values) {
        if(axis=="P"||axis=="T"||axis=="V")for(double v:values)if(v<=0||(axis=="P"&&!std::isfinite(v*1e6)))fail("invalid series state value");
        if(axis=="I"||axis=="U")for(double v:values)if(!std::isfinite(v*1000))fail("invalid series energy value");
        if(axis=="S")for(double v:values)if(!std::isfinite(v*1000))fail("invalid series entropy value");
    };
    validate_series(j.axis,j.values);validate_series(j.axis2,j.values2);
    if(j.shock)validate_series(j.shock_third_axis,j.shock_third_values);
    if(!j.shock && composition_count>1 && two_axes && !supports_dos_composition_grid(j) && !supports_nozzle_grid(j))
        fail("two-axis composition grids require an ordinary state with independent axes");
    // Check exactly the same nested axes here and in execute_dos.
    if(fuel_input) {
        if(thermodynamic_count>1) {j.fuel_thermal_axis=j.axis;j.fuel_thermal_values=std::move(j.values);}
        j.axis="ALPHA";j.values=std::move(alphas);
    }
    const auto point_limit=dos_composition_point_limit(j);
    if(thermodynamic_count>point_limit)fail("too many points");
    if(fuel_input && j.values.size()>point_limit/thermodynamic_count)
        fail("too many ALPHA and thermodynamic points");
    if(composition_series && composition_count>point_limit/thermodynamic_count)
        fail("too many composition and thermodynamic points");
    if(fuel_input) {
        const auto& f=j.fuel->atoms;const auto& ox=j.oxidizer->atoms;
        for(size_t k=0;k<element_count;++k) {
            const auto symbol=element_symbols[k];
            if((f[k]>0 && symbol!="C" && symbol!="H" && symbol!="O") ||
               (ox[k]>0 && symbol!="O" && symbol!="N" && symbol!="Ar")) {
                j.warnings.push_back("Для ALPHA использованы валентности ASTRA.4/pc. Атомные массы Ethermo могут немного отличаться от исходных масс ASTRA.");
                break;
            }
        }
        for(double alpha:j.values) {
            try { j.fuel_points.push_back(calculate_dos_fuel_point(*j.fuel,*j.oxidizer,alpha)); }
            catch(const std::runtime_error& e) { fail(e.what()); }
        }
        j.elements=j.fuel_points.front().elements;
        if(j.hp && !j.shock_third_i) {
            if(j.fuel->energy_kJ_kg && j.oxidizer->energy_kJ_kg)
                j.warnings.push_back("FUEL/OX component enthalpies replace input I for each ALPHA; reference conditions and heat of mixing are unverified.");
            else if(j.fuel->energy_kJ_kg || j.oxidizer->energy_kJ_kg)
                j.warnings.push_back("Энтальпия указана только для одного из компонентов FUEL и OX. Использовано заданное I.");
        }
        if(j.uv) {
            if(j.fuel->energy_kJ_kg && j.oxidizer->energy_kJ_kg)
                j.warnings.push_back("Для каждого ALPHA заданное U заменено внутренней энергией смеси по массовым долям FUEL и OX. Условия отсчёта и энергия смешения не проверены.");
            else if(j.fuel->energy_kJ_kg || j.oxidizer->energy_kJ_kg)
                j.warnings.push_back("Внутренняя энергия указана только для одного из компонентов FUEL и OX. Использовано заданное U.");
            else
                j.warnings.push_back("The specified V and U coordinates apply to every FUEL/OX mixture; U is not derived from component energies.");
        }
    } else if(!mole_variables.empty()) {
        j.warnings.push_back("Переменные N в квадратных скобках задают количества элементов в молях. Это расширение Ethermo. Каждый состав приведён к 1 кг отдельно.");
        for(size_t point=0;point<composition_count;++point) {
            DosCompositionPoint entry;
            auto amounts=raw;
            for(const auto& [element,column]:mole_variables) {
                amounts[element]=(*variables[column])[point];
                entry.variables[column]=amounts[element];
            }
            try {entry.elements=normalized_elements(amounts);}
            catch(const std::runtime_error& e) {entry.error=e.what();}
            j.composition_points.push_back(std::move(entry));
        }
    } else if(components_used && composition_series) {
        const auto count_h=std::count_if(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();});
        const bool complete_h=static_cast<size_t>(count_h)==j.components.size();
        if(complete_h && ((j.hp && (j.axis=="I" || j.axis2=="I")) || (j.uv && (j.axis=="U" || j.axis2=="U"))))
            fail("component energies override I or U; the energy series is ambiguous");
        if(!j.shock_third_i && count_h && (j.hp||j.uv)) j.warnings.push_back(complete_h?"Component energies replace the input energy for each mixture; source and reference conditions are unverified.":"Component energies are incomplete; input energy is retained for every mixture.");
        if(std::any_of(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.density.has_value();}))j.warnings.push_back("Component densities are used only for the initial mixture density report, not for equilibrium or the input volume; input density units are unverified.");
        for(size_t point=0;point<composition_count;++point) {
            DosCompositionPoint entry; entry.components=j.components;
            for(size_t k=0;k<variables.size();++k)if(variables[k])entry.variables[k]=(*variables[k])[point];
            for(auto& c:entry.components)if(c.variable)c.original_percent=*entry.variables[*c.variable];
            try {
                // As in a single mixture, a trace can round out of the total
                // while still changing its own element inventory. Check the
                // normalized contributions below before accepting the row.
                bool lost_portion=false;
                for(const auto& c:entry.components) {
                    const double sum=entry.percentage_sum+c.original_percent;
                    if(!std::isfinite(sum))throw std::runtime_error("mass percentage sum cannot be represented");
                    if(c.original_percent>0 && entry.percentage_sum>0 &&
                       (sum==entry.percentage_sum || sum==c.original_percent))lost_portion=true;
                    entry.percentage_sum=sum;
                }
                entry.percentage_sum_available=!lost_portion;
                if(!(entry.percentage_sum>0))throw std::runtime_error("zero percentage sum");
                ElementVector mixture_elements{};
                for(size_t c=0;c<formulas.size();++c) {
                    auto& x=entry.components[c]; if(x.original_percent==0)continue;
                    const double fraction=x.original_percent/entry.percentage_sum;
                    x.normalized_percent=fraction*100;
                    const double mol=(fraction*1000)/molar_mass(formulas[c],x.formula);
                    if(fraction==0 || x.normalized_percent==0 || mol==0 || !std::isfinite(mol))throw std::runtime_error("component amount cannot be represented");
                    for(size_t i=0;i<element_count;++i)if(formulas[c][i]>0) {
                        const double contribution=mol*formulas[c][i],sum=mixture_elements[i]+contribution;
                        if(contribution==0 || !std::isfinite(sum) || sum==mixture_elements[i] || (mixture_elements[i]>0 && sum==contribution))throw std::runtime_error("component elemental contribution cannot be represented");
                        mixture_elements[i]=sum;
                    }
                }
                if(!j.shock_third_i && (j.hp||j.uv) && complete_h)
                    entry.energy_kJ_kg=dos_component_energy(entry.components,entry.percentage_sum);
                else if(j.hp)entry.energy_kJ_kg=j.enthalpy_kJ_kg;else if(j.uv)entry.energy_kJ_kg=j.internal_energy_kJ_kg;
                if(j.mixed_element_moles) {
                    for(size_t i=0;i<raw.size();++i) if(raw[i]>0 && mixture_elements[i]==0)
                        throw std::runtime_error("N: введённый элемент "+std::string(element_symbols[i])+
                            " отсутствует в ненулевых массовых порциях этой точки");
                    entry.mixed_input_mass_kg=1.0;
                }
                entry.elements=mixture_elements;
            } catch(const std::exception& e) {entry.error=e.what();}
            j.composition_points.push_back(std::move(entry));
        }
        if(j.mixed_element_moles)
            j.warnings.push_back("В серии N состав определяется массовыми порциями каждой точки. Отдельно заданные количества элементов сохранены во входных данных и не прибавляются.");
        if(std::any_of(j.composition_points.begin(),j.composition_points.end(),[](const DosCompositionPoint& point){return point.elements && std::abs(point.percentage_sum-100)>1e-10;}))
            j.warnings.push_back("Mass percentages normalized separately for each mixture when input does not total 100%.");
    } else     if(components_used) {
        if(j.percentage_sum<=0)fail("zero percentage sum");
        if(std::abs(j.percentage_sum-100)>1e-10)
            j.warnings.push_back(j.mixed_element_moles
                ? "Массовые порции приведены к 1 кг перед добавлением отдельно заданных молей элементов."
                : "Mass percentages normalized by their sum; input does not total 100%.");
        const auto count_h=std::count_if(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.enthalpy_kJ_kg.has_value();});
        const bool complete_h=static_cast<size_t>(count_h)==j.components.size();

        const bool collapse_energy_series=complete_h && ((j.hp && j.axis=="I") || (j.uv && j.axis=="U")) && j.axis2.empty() && !step && nozzle_conditions.empty() && !j.no_sol;
        if((j.hp && (j.axis=="I" || j.axis2=="I") || j.uv && (j.axis=="U" || j.axis2=="U")) && complete_h && !collapse_energy_series)fail("component energies override I or U; the energy series is ambiguous");
        for(size_t c=0;c<formulas.size();c++) {
            auto& x=j.components[c];
            if(x.original_percent==0)continue;
            const double fraction=x.original_percent/j.percentage_sum;
            if(fraction==0 || !std::isfinite(fraction))fail("mass fraction cannot be represented");
            x.normalized_percent=fraction*100; const double mol=(fraction*1000)/molar_mass(formulas[c]);
            if(x.normalized_percent==0 || mol==0 || !std::isfinite(mol))fail("component amount cannot be represented");
            for(size_t i=0;i<element_count;i++) if(formulas[c][i]>0) {
                double contribution=mol*formulas[c][i]; double sum=j.elements[i]+contribution;
                if(contribution==0 || !std::isfinite(contribution) || !std::isfinite(sum) || sum==j.elements[i] || (j.elements[i]>0 && sum==contribution))fail("component elemental contribution cannot be represented");
                j.elements[i]=sum;
            }
        }
        if(j.mixed_element_moles)
            j.mixed_input_mass_kg=add_mixed_elements(*j.mixed_element_moles,j.elements,j.components);
        if(count_h && !j.shock_third_i) {
            if((j.hp||j.uv) && complete_h) {
                double mixture_h=0;
                try {mixture_h=dos_component_energy(j.components,j.percentage_sum);}
                catch(const std::runtime_error& e) {fail(e.what());}
                if(j.energy_series_override)j.energy_series_override->effective_value_kJ_kg=mixture_h;
                if(j.uv) {
                    j.internal_energy_kJ_kg=mixture_h;
                    if(collapse_energy_series) {
                        j.energy_series_override=DosEnergySeriesOverride{"U",j.values,mixture_h};
                        j.axis.clear();j.values.clear();
                        j.warnings.push_back("Введённая серия U заменена одной энергией смеси по компонентам; остальные значения U не рассчитываются.");
                    }
                    j.warnings.push_back("Component internal energies replaced the input U using normalized mass fractions; source, phase, temperature, reference state and mixing energy are unverified.");
                } else {
                    j.enthalpy_kJ_kg=mixture_h;
                    if(collapse_energy_series) {
                        j.energy_series_override=DosEnergySeriesOverride{"I",j.values,mixture_h};
                        j.axis.clear();j.values.clear();
                        j.warnings.push_back("Введённая серия I заменена одной энтальпией смеси по компонентам; остальные значения I не рассчитываются.");
                    }
                    j.warnings.push_back("Component enthalpies replaced the input I using normalized mass fractions; source, phase, temperature, reference state and heat of mixing are unverified.");
                }
            } else if(j.uv) j.warnings.push_back("Component internal energies are incomplete and were not used; the input U is retained. Source, phase, temperature and reference state are unverified.");
            else if(j.hp) j.warnings.push_back("Component enthalpies are incomplete and were not used; the input I is retained. Source, phase, temperature and reference state are unverified.");
            else if(!j.ps && !j.vs) j.warnings.push_back("Component enthalpies are not used in a fixed-temperature calculation; source, phase, temperature and reference state are unverified.");
        }
        if(std::any_of(j.components.begin(),j.components.end(),[](const DosComponent& c){return c.density.has_value();}))
            j.warnings.push_back("Component densities are used only for the initial mixture density report, not for equilibrium or the input volume; input density units are unverified.");
    } else {
        try {j.elements=normalized_elements(raw);}
        catch(const std::runtime_error& e) {fail(e.what());}
    }
    for(double n:j.elements)if(!std::isfinite(n))fail("composition overflow");
    if(j.shock && !supports_shock_grid(j))
        fail("Shock: проверьте P, I, V. Требуется хотя бы одна пара с PS > P или одно положительное WS.");
    if (has_tail) {
        // A text note belongs to the first complete ASTRA job in any
        // mode. Inbibl/Incomp records are parsed separately by parse_dos.
        if (syntax != DosFormulaSyntax::astra || table_header) fail("trailing text after semicolon");
        const auto control = s.find_first_of(std::string_view("\0\x1a", 2), source_end);
        if (control != s.npos) fail("unexpected control byte after semicolon");
        j.source.resize(source_end);
        j.warnings.push_back("Задание заканчивается первой точкой с запятой. Следующий за ней текст пропущен.");
    }
    return j;
}
}
namespace {
AstraHeader read_astra_header(const std::string& text, std::size_t end) {
    AstraHeader header;
    // Only the leading directive groups describe a catalog. A VAR/DATA
    // value later in the input may contain literal angle brackets.
    bool in_group = false;
    for (std::size_t p=0; p<end; ++p) {
        const char mark = text[p];
        if (mark != '<') {
            if (in_group) {
                if (mark == '>') in_group = false;
            } else if (mark != ' ' && mark != '\t' && mark != '\r' && mark != '\n') break;
            continue;
        }
        in_group = true;
        const auto begin=++p;
        const auto token=directive_token(text,p,end);
        // Identify the table and switches requiring its contents.
        // Parser::parse checks the full syntax, including Pr0 and ranges
        // whose first character is a digit.
        if(abbreviation_of(token,"NOION"))header.noion=true;
        if(token=="ION")header.noion=false;
        if(abbreviation_of(token,"NOSOL"))header.nosol=true;
        const bool overlay = abbreviation_of(token, "INCOMP");
        if (overlay || abbreviation_of(token, "INBIBL")) {
            auto& selector=overlay?header.incomp:header.inbibl;
            if(selector)throw std::runtime_error(std::string("Inbibl/Incomp: Уберите повтор команды ")+
                                                 (overlay?"Incomp.":"Inbibl."));
            selector=AstraHeader::Selector{begin,p};
        }
        --p;
    }
    // Both endings terminate Inbibl. Only an explicit Incomp directive
    // allows END to turn the table into a supplement.
    if(header.incomp || header.inbibl)header.terminator=AstraRecordTerminator::end;
    return header;
}
}
std::optional<AstraRecordTerminator> dos_record_terminator(const std::string& header) {
    const auto semi = header.find(';');
    return read_astra_header(header, (std::min)(semi,header.size())).terminator;
}
bool valid_dos_report_conditions(std::string_view text) {
    if (text.empty() || text.size() > dos_source_limit || text.back() != ';') return false;
    const std::string source(text);
    try {
        const auto header = read_astra_header(source, source.size()-1);
        (void)Parser(source, DosFormulaSyntax::astra, nullptr).parse(header.terminator ? &header : nullptr);
        return true;
    } catch (const std::runtime_error&) {
        return false;
    }
}
// An ASTRA row such as CO means Co. Do not silently ignore that row
// when the feed can form only the identically spelled NASA molecule.
static void check_overlay_spelling(const DosJob& job,const std::vector<Species>& rows) {
    const auto compatible=[&](const ElementVector& atoms) {
        if(job.composition_points.empty())return dos_species_compatible(atoms,job.elements);
        return std::any_of(job.composition_points.begin(),job.composition_points.end(),[&](const auto& point){
            return point.elements && dos_species_compatible(atoms,*point.elements);
        });
    };
    for(const auto& row:rows) {
        if(row.condensed || compatible(row.atoms))continue;
        const auto label=formula_spelling(row.name);
        for(const auto& gas:nasa_species()) {
            if(gas.condensed || gas.synthetic || gas.charge!=row.charge ||
               gas.atoms==row.atoms || !compatible(gas.atoms) || formula_spelling(gas.name)!=label)continue;
            // Preserve atom order and put the charge back in ASTRA prefix syntax.
            const auto formula=gas.name.substr(0,gas.name.find_first_of("+-"));
            std::string hint;
            if(gas.charge)hint=(gas.charge>0?"+":"")+std::to_string(gas.charge)+"*";
            const auto capital=[](char c){return c>='A' && c<='Z';};
            for(size_t i=0;i<formula.size();++i) {
                if(i && capital(formula[i-1]) && capital(formula[i]))hint+='1';
                hint+=formula[i];
            }
            throw std::runtime_error("Incomp: ambiguous formula "+row.name+
                ". Для вещества "+gas.name+" укажите "+hint+".");
        }
    }
}

// NoSol cannot affect a gas-only table. Check every original feed before
// DEL, FIX and temperature filtering, including any base used by Incomp.
void verify_dos_nosol_table(const DosJob& job,const std::vector<Species>& data,const std::string& source) {
    const auto compatible=[&](const Species& row) {
        if(!row.condensed)return false;
        const auto matches=[&](const ElementVector& feed){return dos_species_compatible(row.atoms,feed);};
        if(!job.composition_points.empty())
            return std::any_of(job.composition_points.begin(),job.composition_points.end(),[&](const auto& p) {
                return p.elements && matches(*p.elements);
            });
        if(!job.fuel_points.empty())
            return std::any_of(job.fuel_points.begin(),job.fuel_points.end(),[&](const auto& p){return matches(p.elements);});
        return matches(job.elements);
    };
    const auto phase=std::find_if(data.begin(),data.end(),compatible);
    if(phase!=data.end())throw std::runtime_error("NoSol: "+source+" не подтверждена жидкая фаза для "+phase->name+".");
}

DosJob parse_dos(const std::string& text,DosFormulaSyntax syntax,std::vector<size_t>* number_breaks) {
    return parse_dos(text,syntax,number_breaks,nullptr);
}
DosJob parse_dos(const std::string& text,DosFormulaSyntax syntax,std::vector<size_t>* number_breaks,
                 std::vector<size_t>* temperature_breaks) {
    if(number_breaks)number_breaks->clear();
    if(temperature_breaks)temperature_breaks->clear();
    if(text.size()>dos_source_limit)throw std::runtime_error("input exceeds 1 MiB");
    const auto semi=text.find(';');
    const auto header = read_astra_header(text, (std::min)(semi,text.size()));
    if(!header.terminator)return Parser(text,syntax,number_breaks,temperature_breaks).parse();
    if(semi==std::string::npos||syntax!=DosFormulaSyntax::astra)throw std::runtime_error("Inbibl/Incomp: invalid document or formula syntax");
    const auto head=text.substr(0,semi+1);
    auto job=Parser(head,syntax,number_breaks,temperature_breaks).parse(&header);
    if(!supports_astra_thermo_state(job))
        throw std::runtime_error("Inbibl/Incomp: expected an ordinary state");
    auto records = std::string_view(text).substr(semi+1);
    const auto line_end = records.find_first_of("\r\n");
    if (line_end != records.npos && is_astra_catalog_header_comment(records.substr(0,line_end))) {
        records.remove_prefix(line_end);
        job.warnings.push_back("Комментарий после строки условий пропущен.");
    }
    const auto extent = astra_job_catalog_extent(records,*header.terminator);
    auto block = parse_astra_thermo_block(std::string(records.substr(0,extent)),*header.terminator,&job.warnings,!header.incomp);
    const bool overlay = header.incomp && block.terminator == AstraRecordTerminator::end;
    if(!job.mixtures.empty() && !overlay)throw std::runtime_error("MX: для определения фаз нужна основная база. Используйте Incomp с END.");
    auto& data = block.species;
    if(header.nosol) {
        if(!job.mixtures.empty())throw std::runtime_error("NoSol: режим несовместим с MX.");
        verify_dos_nosol_table(job,data,overlay ? "в дополнении Incomp" : "в частной таблице");
        job.nosol_gas_overlay=overlay;
        if(!overlay)job.warnings.push_back("NoSol: в частной таблице нет подходящих конденсатов. Использованы исходные газовые данные.");
    }
    const auto charged=[](const Species& row){return row.charge!=0;};
    if(header.noion) {
        // Match DEL before removing disabled rows. Multiple temperature
        // intervals of one ion describe one product. Never infer a name
        // from the atom counts alone or restore an ion to the calculation.
        std::set<std::string> excluded;
        for(const auto& item:job.exclusions) {
            if(!item.charge)continue;
            const auto formula=item.electron ? std::string{} : item.source_name.substr(item.source_name.find('*')+1);
            const Species* match=nullptr;
            for(const auto& row:data) {
                if(row.charge!=item.charge || row.atoms!=item.atoms || row.condensed)continue;
                if(item.electron ? row.name!="e-" : !dos_product_name_matches(row,formula))continue;
                if(match && !same_astra_table_gas(*match,row))
                    throw std::runtime_error("DEL species is ambiguous in the available catalog: "+item.source_name);
                if(!match)match=&row;
            }
            if(!match)continue;
            if(!excluded.insert(match->name).second)
                throw std::runtime_error("Duplicate resolved DEL species: "+item.source_name);
            job.supplement_exclusions.emplace_back(item,match->name);
        }
        job.exclusions.erase(std::remove_if(job.exclusions.begin(),job.exclusions.end(),
            [](const DosExclusion& item){return item.charge!=0;}),job.exclusions.end());
        const auto first=std::remove_if(data.begin(),data.end(),charged);
        if(first!=data.end()) {
            data.erase(first,data.end());
            if(data.empty() && !overlay)throw std::runtime_error("Noion: в таблице нет нейтральных веществ.");
            // The input table has already passed the 1–128 record and
            // coefficient checks. END still selects its underlying catalog.
            job.astra_overlay_filtered_out=data.empty();
            job.warnings.push_back("По директиве Noion строки ионов и электрона исключены из расчёта.");
        }
    } else if(overlay) {
        job.ionized=true;
    } else if(std::any_of(data.begin(),data.end(),charged)) {
        if(std::none_of(data.begin(),data.end(),[](const Species& row){return row.charge>0;}))
            throw std::runtime_error("Inbibl: для ионизации нужен положительный ион.");
        job.ionized=true;
    } else {
        job.warnings.push_back(std::string("В частной базе ")+(block.terminator==AstraRecordTerminator::end?"END":"ENDEND")+
            " есть только нейтральные вещества. Ion не добавляет ионы и электроны из других баз.");
    }
    if(!job.ionized && has_charged_fix(job))
        throw std::runtime_error("Inbibl/Incomp: charged FIX requires Ion model and charge carriers");
    if(overlay)check_overlay_spelling(job,data);
    // Resolve DEL and FIX before checking intervals. Only the execution
    // catalog knows the fixed identities and the remaining atom inventory.
    if (!data.empty()) {
        if (job.exclusions.empty() && job.fixed_species.empty() && ordinary_dos_temperature_state(job) &&
            job.values.empty() && job.composition_points.empty())
            (void)select_astra_records(data, job.temperature_K, overlay, {}, &job.elements);
        else if (overlay) validate_astra_overlay(data);
    }
    job.source=text.substr(0,text.size()-records.size()+extent);
    job.astra_user_species=std::make_shared<const std::vector<Species>>(std::move(data));job.astra_user_database=!overlay;job.astra_overlay_database=overlay;
    if(extent < records.size()) job.warnings.push_back("Строки после конца каталога пропущены.");
    if(!overlay)job.warnings.push_back("Inbibl: пользовательские термоданные не проверены. Эквивалентность ASTRA не гарантирована.");
    else if(!job.astra_overlay_filtered_out)job.warnings.push_back("Incomp: пользовательские термоданные не проверены; замена ограничена указанным интервалом; эквивалентность ASTRA не гарантирована.");
    return job;
}

ParsedCommand fuel_request(const std::string& fuel,double fm,double fh,const std::string& oxidizer,double om,double oh,double p,double tmin,double tmax,const std::vector<std::string>& candidates) {
    if(!std::isfinite(fm)||fm<=0||!std::isfinite(om)||om<=0||!std::isfinite(fh)||!std::isfinite(oh)||!std::isfinite(p)||p<=0||!std::isfinite(tmin)||!std::isfinite(tmax)||tmin<=0||tmin>=tmax||candidates.empty())throw std::runtime_error("Invalid fuel pair, pressure, bracket or candidates");
    auto a=formula_atoms(fuel),b=formula_atoms(oxidizer);double ma=molar_mass(a),mb=molar_mass(b);ElementVector atoms{};
    auto fail=[](){throw std::runtime_error("Fuel composition or enthalpy contribution cannot be represented");};
    double fuel_moles=(fm/ma)*1000, oxidizer_moles=(om/mb)*1000;
    if(!std::isfinite(fuel_moles)||!std::isfinite(oxidizer_moles)||fuel_moles<=0||oxidizer_moles<=0)fail();
    for(size_t i=0;i<element_count;i++) {
        double x=fuel_moles*a[i], y=oxidizer_moles*b[i];
        if((a[i]>0&&(x==0||!std::isfinite(x)))||(b[i]>0&&(y==0||!std::isfinite(y))))fail();
        atoms[i]=x+y;
        if(!std::isfinite(atoms[i])||(x>0&&y>0&&(atoms[i]==x||atoms[i]==y)))fail();
    }
    double hf=fm*fh, ho=om*oh;
    if((fh!=0&&(hf==0||!std::isfinite(hf)))||(oh!=0&&(ho==0||!std::isfinite(ho))))fail();
    double hs=hf+ho;
    if(!std::isfinite(hs)||(hf!=0&&ho!=0&&(hs==hf||hs==ho)))fail();
    double h=hs*1000, pressure=p*1e6;
    if(!std::isfinite(h)||(hs!=0&&h==0)||!std::isfinite(pressure)||pressure<=0)fail();
    ParsedCommand q{};q.hp=true;q.tp.pressure_Pa=pressure;q.tp.element_moles=atoms;q.tp.candidates=candidates;
    q.hp_request={pressure,h,tmin,tmax,atoms,candidates,"user_direct",{"User-supplied enthalpies: source, temperature, phase and reference state are unverified."}};return q;
}
}
