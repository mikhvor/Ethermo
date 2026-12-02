#include "dos_parser.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cctype>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace ethermo {
namespace {
constexpr std::array<double,4> weights{12.0107,1.00794,15.9994,14.0067};
int element_index(char c) {
    switch(c) { case 'C': return 0; case 'H': return 1; case 'O': return 2; case 'N': return 3; default: return -1; }
}
double molar_mass(const std::array<double,4>& a) {
    double m=0; for(size_t i=0;i<4;i++) m+=a[i]*weights[i];
    if(!std::isfinite(m)||m<=0) throw std::runtime_error("Invalid or unrepresentable molar mass");
    return m;
}
std::string upper(std::string s) {
    for(char& c:s) if(c>='a'&&c<='z') c=static_cast<char>(c-'a'+'A');
    return s;
}
bool digit(char c) { return c>='0'&&c<='9'; }
class Parser {
    const std::string& s; size_t pos{};
public:
    explicit Parser(const std::string& input):s(input) {}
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
    void ws() { while(pos<s.size()&&(s[pos]==' '||s[pos]=='\t'||s[pos]=='\r'||s[pos]=='\n')) ++pos; }
    bool take(char c) { ws(); if(pos<s.size()&&s[pos]==c){++pos;return true;} return false; }
    void expect(char c) { if(!take(c)) fail(std::string("expected '")+c+"'"); }
    std::string name() {
        ws(); size_t a=pos; while(pos<s.size()&&((s[pos]>='A'&&s[pos]<='Z')||(s[pos]>='a'&&s[pos]<='z'))) ++pos;
        if(a==pos) fail("expected identifier"); return upper(s.substr(a,pos-a));
    }
    double number() {
        ws(); size_t a=pos;
        if(pos<s.size()&&(s[pos]=='+'||s[pos]=='-')) ++pos;
        bool have=false; while(pos<s.size()&&digit(s[pos])) {++pos;have=true;}
        if(pos<s.size()&&s[pos]=='.') { ++pos; while(pos<s.size()&&digit(s[pos])) {++pos;have=true;} }
        if(!have) fail("expected decimal number");
        if(pos<s.size()&&(s[pos]=='e'||s[pos]=='E')) {++pos;if(pos<s.size()&&(s[pos]=='+'||s[pos]=='-'))++pos;size_t e=pos;while(pos<s.size()&&digit(s[pos]))++pos;if(e==pos)fail("invalid exponent");}
        double v{}; const char* b=s.data()+a; const char* e=s.data()+pos;
        if(*b=='+') ++b;
        auto result=std::from_chars(b,e,v,std::chars_format::general);
        if(result.ec!=std::errc{}||result.ptr!=e||!std::isfinite(v)) fail("number out of range");
        if(v==0) { bool nonzero=false; for(size_t i=a;i<pos&&s[i]!='e'&&s[i]!='E';i++) if(s[i]>='1'&&s[i]<='9') nonzero=true; if(nonzero)fail("number underflow"); }
        return v;
    }
    std::string formula() {
        ws(); size_t a=pos;
        while(pos<s.size()&&s[pos]!=')') { if(s[pos]==' '||s[pos]=='\t'||s[pos]=='\r'||s[pos]=='\n') break; ++pos; }
        if(a==pos) fail("expected formula"); return s.substr(a,pos-a);
    }
    bool done() { ws(); return pos==s.size(); }
    char peek() {ws();return pos<s.size()?s[pos]:'\0';}
    void metadata() {
        ws(); size_t a=pos;
        while(pos<s.size()&&s[pos]!=',') { unsigned char c=static_cast<unsigned char>(s[pos]); if(c<' '||c=='<'||c=='>'||c==';')fail("invalid metadata"); ++pos; }
        if(pos==a||s.substr(a,pos-a).find_first_not_of(" \t")==std::string::npos)fail("empty metadata");
        expect(',');
    }
    DosJob parse();
};
}

std::array<double,4> formula_atoms(const std::string& f) {
    if(f.empty()) throw std::runtime_error("Empty formula");
    std::array<double,4> a{}; size_t p=0;
    while(p<f.size()) {
        int k=element_index(f[p++]); if(k<0) throw std::runtime_error("Formula supports only C,H,O,N in standard case");
        size_t start=p; while(p<f.size()&&digit(f[p])) ++p;
        if(p<f.size()&&f[p]=='.') { ++p; while(p<f.size()&&digit(f[p])) ++p; }
        if(p>start&&p<f.size()&&(f[p]=='e'||f[p]=='E')) {++p;if(p<f.size()&&(f[p]=='+'||f[p]=='-'))++p;size_t e=p;while(p<f.size()&&digit(f[p]))++p;if(e==p)throw std::runtime_error("Invalid formula exponent");}
        double n=1;
        if(start<p) { const char* b=f.data()+start; const char* e=f.data()+p; auto r=std::from_chars(b,e,n,std::chars_format::general); if(r.ec!=std::errc{}||r.ptr!=e||!std::isfinite(n)||n<=0)throw std::runtime_error("Invalid formula coefficient"); }
        const double previous=a[k], sum=previous+n;
        if(!std::isfinite(sum))throw std::runtime_error("Formula overflow");
        if(previous>0 && (sum==previous || sum==n))throw std::runtime_error("Formula elemental contribution cannot be represented");
        a[k]=sum;
    }
    molar_mass(a); return a;
}

std::vector<std::string> dos_default_candidates() {return {"O2","H2","H2O","H","O","OH","CO","CO2","CH4","N2","N","NO","NO2","NH3"};}

namespace {
DosJob Parser::parse() {
    if(s.size()>1024*1024) fail("input exceeds 1 MiB");
    DosJob j{};j.source=s;std::set<std::string> directives;
    while(peek()=='<') {
        expect('<');
        do { std::string n=name(); static const std::set<std::string> allowed={"NOION","INSI","PRSI","PRM","PRFULL","STEP","LIST"};
            if(!allowed.count(n))fail("unsupported directive "+n);
            if(!directives.insert(n).second)fail("duplicate directive "+n);
        } while(take('<'));
        expect('>');
    }
    if(!directives.count("NOION"))fail("explicit <Noion> required; ionized model unavailable");
    if(directives.count("STEP")&&directives.count("LIST"))fail("Step and List conflict");
    std::set<std::string> keys, metas; std::vector<std::pair<std::string,std::vector<double>>> state;
    std::array<double,4> raw{}; std::vector<std::array<double,4>> formulas;
    bool elements_used=false, components_used=false, assignments=false;
    while(true) {
        if(take('[')) {
            assignments=true; if(components_used)fail("element and mass inputs cannot be mixed");elements_used=true;
            ws(); if(pos>=s.size())fail("expected element");char c=s[pos++];if(c>='a'&&c<='z')c=static_cast<char>(c-'a'+'A');int k=element_index(c);if(k<0)fail("unsupported element");expect(']');expect('=');
            std::string key(1,c);if(!keys.insert("["+key+"]").second)fail("duplicate element");double n=number();if(n<0)fail("negative element amount");raw[k]=n;
        } else if(take('(')) {
            assignments=true;if(elements_used)fail("element and mass inputs cannot be mixed");components_used=true;
            double n=number();if(n<=0)fail("mass percentage must be positive");expect('%');std::string f=formula();expect(')');
            if(!keys.insert("("+f+")").second)fail("duplicate formula");
            try { formulas.push_back(formula_atoms(f)); } catch(const std::exception& e){fail(e.what());}
            j.components.push_back({f,n,0});j.percentage_sum+=n;if(!std::isfinite(j.percentage_sum))fail("percentage sum overflow");
        } else {
            std::string key=name();expect('=');
            if(key=="VAR"||key=="VARIANT"||key=="DAT"||key=="DATA") {
                if(assignments)fail("metadata must precede assignments");std::string canonical=(key=="VARIANT"?"VAR":key=="DATA"?"DAT":key);if(!metas.insert(canonical).second)fail("duplicate metadata");metadata();continue;
            }
            assignments=true;if(key!="P"&&key!="T"&&key!="I")fail("unknown assignment "+key);
            if(!keys.insert(key).second)fail("duplicate state variable");
            std::vector<double> vals{number()};
            // A comma followed by a number continues this variable's list.
            while(true) {ws();if(pos>=s.size()||s[pos]!=',')break;size_t save=pos++;ws();char c=peek();if(!(digit(c)||c=='+'||c=='-'||c=='.')){pos=save;break;}vals.push_back(number());if(vals.size()>256)fail("too many points");}
            state.push_back({key,std::move(vals)});
        }
        if(take(';'))break; expect(',');
    }
    if(!done())fail("trailing text after semicolon");
    if(state.size()!=2||!keys.count("P")||(keys.count("T")==keys.count("I")))fail("expected exactly P and T or P and I");
    if(!elements_used&&!components_used)fail("missing composition");
    if(state[0].second.size()!=1)fail("only the second state variable may vary");
    bool step=directives.count("STEP")!=0,list=directives.count("LIST")!=0;auto vals=state[1].second;
    if(!step&&!list&&vals.size()!=1)fail("multiple values require Step or List");
    if((step||list)&&state[1].first=="I")fail("enthalpy variation unsupported");
    if(step) {
        if(vals.size()!=3)fail("Step needs start, step, end");
        double a=vals[0],d=vals[1],b=vals[2];if(d==0||!std::isfinite((b-a)/d)||(b-a)/d<0)fail("invalid Step range");
        double count=(b-a)/d, rounded=std::round(count);if(std::abs(count-rounded)>1e-12*std::max(1.0,std::abs(count))||rounded>255)fail("Step endpoint unreachable or too many points");
        vals.clear();for(int i=0;i<=static_cast<int>(rounded);++i){double v=a+i*d;if(!std::isfinite(v))fail("Step overflow");vals.push_back(v);}
    } else if(list) {
        if(vals.size()<2)fail("List needs at least two values");double d=vals[1]-vals[0];if(!std::isfinite(d)||d==0)fail("invalid List step");
        for(size_t i=2;i<vals.size();i++)if(std::abs((vals[i]-vals[i-1])-d)>1e-12*std::max({1.0,std::abs(d),std::abs(vals[i])}))fail("nonuniform List unsupported");
    }
    if(step||list){j.axis=state[1].first;j.values=vals;}
    for(const auto& x:state){double v=x.second.front();if(x.first=="P")j.pressure_MPa=v;else if(x.first=="T")j.temperature_K=v;else {j.hp=true;j.enthalpy_kJ_kg=v;}}
    if(j.pressure_MPa<=0||!std::isfinite(j.pressure_MPa*1e6)||(!j.hp&&j.temperature_K<=0)||(j.hp&&!std::isfinite(j.enthalpy_kJ_kg*1000)))fail("invalid or unrepresentable state value");
    if(j.axis=="P"||j.axis=="T")for(double v:j.values)if(v<=0||(j.axis=="P"&&!std::isfinite(v*1e6)))fail("invalid series state value");
    if(components_used) {
        if(j.percentage_sum<=0)fail("zero percentage sum");
        if(std::abs(j.percentage_sum-100)>1e-10)j.warnings.push_back("Mass percentages normalized by their sum; input does not total 100%.");
        for(size_t c=0;c<formulas.size();c++) {
            auto& x=j.components[c]; const double fraction=x.original_percent/j.percentage_sum;
            if(fraction==0 || !std::isfinite(fraction))fail("mass fraction cannot be represented");
            x.normalized_percent=fraction*100; const double mol=(fraction*1000)/molar_mass(formulas[c]);
            if(x.normalized_percent==0 || mol==0 || !std::isfinite(mol))fail("component amount cannot be represented");
            for(size_t i=0;i<4;i++) if(formulas[c][i]>0) {
                double contribution=mol*formulas[c][i]; double sum=j.elements[i]+contribution;
                if(contribution==0 || !std::isfinite(contribution) || !std::isfinite(sum) || sum==j.elements[i] || (j.elements[i]>0 && sum==contribution))fail("component elemental contribution cannot be represented");
                j.elements[i]=sum;
            }
        }
    } else {
        double m=0; for(size_t i=0;i<4;i++) {
            double contribution=raw[i]*weights[i];
            if(raw[i]>0 && (contribution==0 || !std::isfinite(contribution)))fail("elemental mass cannot be represented");
            double sum=m+contribution; if(contribution>0 && (sum==m || (m>0 && sum==contribution)))fail("elemental mass contribution cannot be represented"); m=sum;
        }
        if(!std::isfinite(m)||m<=0)fail("invalid elemental composition");
        for(size_t i=0;i<4;i++) { double scaled=raw[i]/m; j.elements[i]=scaled*1000; if(raw[i]>0 && (scaled==0||j.elements[i]==0||!std::isfinite(j.elements[i])))fail("normalized element amount cannot be represented"); }
    }
    for(double n:j.elements)if(!std::isfinite(n))fail("composition overflow");
    return j;
}
}
DosJob parse_dos(const std::string& text) {return Parser(text).parse();}

ParsedCommand fuel_request(const std::string& fuel,double fm,double fh,const std::string& oxidizer,double om,double oh,double p,double tmin,double tmax,const std::vector<std::string>& candidates) {
    if(!std::isfinite(fm)||fm<=0||!std::isfinite(om)||om<=0||!std::isfinite(fh)||!std::isfinite(oh)||!std::isfinite(p)||p<=0||!std::isfinite(tmin)||!std::isfinite(tmax)||tmin<=0||tmin>=tmax||candidates.empty())throw std::runtime_error("Invalid fuel pair, pressure, bracket or candidates");
    auto a=formula_atoms(fuel),b=formula_atoms(oxidizer);double ma=molar_mass(a),mb=molar_mass(b);std::array<double,4> atoms{};
    auto fail=[](){throw std::runtime_error("Fuel composition or enthalpy contribution cannot be represented");};
    double fuel_moles=(fm/ma)*1000, oxidizer_moles=(om/mb)*1000;
    if(!std::isfinite(fuel_moles)||!std::isfinite(oxidizer_moles)||fuel_moles<=0||oxidizer_moles<=0)fail();
    for(size_t i=0;i<4;i++) {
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
