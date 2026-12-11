#include "species_catalog.hpp"
#include <algorithm>
#include <atomic>
#include <charconv>
#include <cmath>
#include <limits>
#include <regex>
#include <set>
#include <sstream>
#include <system_error>
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <bcrypt.h>
#endif

namespace ethermo {
CatalogError::CatalogError(std::string message, std::optional<std::size_t> n, std::string name)
    : std::runtime_error(std::move(message)), line(n), id(std::move(name)) {}
std::string catalog_sha256(const std::string& data) {
#ifdef _WIN32
    if (data.size() > (std::numeric_limits<ULONG>::max)()) throw CatalogError("Catalog exceeds SHA-256 input limit");
    BCRYPT_ALG_HANDLE alg = nullptr; BCRYPT_HASH_HANDLE hash = nullptr;
    auto fail = [&]() { if (hash) BCryptDestroyHash(hash); if (alg) BCryptCloseAlgorithmProvider(alg,0); throw CatalogError("SHA-256 CNG failure"); };
    if (BCryptOpenAlgorithmProvider(&alg,BCRYPT_SHA256_ALGORITHM,nullptr,0)<0) fail();
    if (BCryptCreateHash(alg,&hash,nullptr,0,nullptr,0,0)<0) fail();
    if (BCryptHashData(hash,reinterpret_cast<PUCHAR>(const_cast<char*>(data.data())),static_cast<ULONG>(data.size()),0)<0) fail();
    unsigned char out[32]{}; if (BCryptFinishHash(hash,out,32,0)<0) fail();
    BCryptDestroyHash(hash); BCryptCloseAlgorithmProvider(alg,0);
    static constexpr char hex[]="0123456789abcdef"; std::string result; result.reserve(64);
    for (auto b:out) { result+=hex[b>>4]; result+=hex[b&15]; } return result;
#else
    (void)data; throw CatalogError("Catalog import SHA-256 unsupported on this platform");
#endif
}
namespace {
constexpr std::size_t limit = 1024*1024;
#ifdef ETHERMO_CATALOG_TESTING
std::atomic<std::size_t> catalog_open_count{0};
std::atomic<bool> catalog_pre_open_guard{false};
#endif
std::string read_snapshot(const std::filesystem::path& input) {
#ifdef _WIN32
    const std::wstring raw=input.native();
    if (raw.empty() || (raw.size()>=2 && (raw[0]==L'\\' || raw[0]==L'/') && (raw[1]==L'\\' || raw[1]==L'/'))) throw CatalogError("UNC or device paths are unsupported");
    std::error_code ec; std::filesystem::path full;
    if(input.is_absolute()) full=input;
    else if(!input.has_root_name() && !input.has_root_directory()) { full=std::filesystem::current_path(ec)/input; }
    else throw CatalogError("Drive-relative or root-relative paths are unsupported");
    if(ec || !full.has_root_name()) throw CatalogError("Invalid local path");
    const auto root=full.root_path().native();
    const UINT type=GetDriveTypeW(root.c_str());
    if(type!=DRIVE_FIXED && type!=DRIVE_REMOVABLE) throw CatalogError("Only local fixed or removable disks are supported");
    auto part=full.root_path();
    for(const auto& item:full.relative_path()) {
        std::wstring name=item.native();
        if(name!=L"." && name!=L"..") {
            if(name.find(L':')!=std::wstring::npos) throw CatalogError("Alternate streams are unsupported");
            while(!name.empty() && (name.back()==L'.' || name.back()==L' ')) name.pop_back();
            auto dot=name.find(L'.'); auto stem=name.substr(0,dot);
            while(!stem.empty() && stem.back()==L' ') stem.pop_back();
            for(auto& c:stem) if(c>=L'a'&&c<=L'z') c=static_cast<wchar_t>(c-L'a'+L'A');
            if(stem==L"CON" || stem==L"PRN" || stem==L"AUX" || stem==L"NUL" ||
               (stem.size()==4 && (stem.substr(0,3)==L"COM" || stem.substr(0,3)==L"LPT") &&
                ((stem[3]>=L'1' && stem[3]<=L'9') || stem[3]==L'\u00b9' || stem[3]==L'\u00b2' || stem[3]==L'\u00b3')))
                throw CatalogError("Device names are unsupported");
        }
        part/=item; const DWORD attr=GetFileAttributesW(part.c_str());
        if(attr==INVALID_FILE_ATTRIBUTES) throw CatalogError("Cannot inspect or open catalog path");
        if(attr & FILE_ATTRIBUTE_REPARSE_POINT) throw CatalogError("Reparse point paths are unsupported");
    }
#ifdef ETHERMO_CATALOG_TESTING
    ++catalog_open_count;
    if(catalog_pre_open_guard.load()) throw CatalogError("Test pre-open guard");
#endif
    HANDLE h=CreateFileW(full.c_str(),GENERIC_READ,FILE_SHARE_READ|FILE_SHARE_WRITE|FILE_SHARE_DELETE,nullptr,OPEN_EXISTING,FILE_ATTRIBUTE_NORMAL|FILE_FLAG_OPEN_REPARSE_POINT,nullptr);
    if(h==INVALID_HANDLE_VALUE) throw CatalogError("Cannot open catalog file");
    struct Close { HANDLE h; ~Close(){CloseHandle(h);} } close{h};
    BY_HANDLE_FILE_INFORMATION info{};
    if(GetFileType(h)!=FILE_TYPE_DISK || !GetFileInformationByHandle(h,&info) || (info.dwFileAttributes & (FILE_ATTRIBUTE_DIRECTORY|FILE_ATTRIBUTE_REPARSE_POINT))) throw CatalogError("Catalog path is not a regular disk file");
    std::string bytes(limit+1,'\0'); std::size_t total=0;
    while(total<bytes.size()) { DWORD got=0; if(!ReadFile(h,bytes.data()+total,static_cast<DWORD>(bytes.size()-total),&got,nullptr)) throw CatalogError("Cannot read catalog file"); if(!got) break; total+=got; }
    bytes.resize(total); if(bytes.size()>limit) throw CatalogError("Catalog file exceeds 1 MiB"); return bytes;
#else
    (void)input; throw CatalogError("Catalog import unsupported on this platform");
#endif
}
bool utf8_text(const std::string& s) {
    for(std::size_t i=0;i<s.size();) {
        unsigned c=static_cast<unsigned char>(s[i]); if(c<0x20 || c==0x7f) return false;
        if(c<0x80) { ++i; continue; }
        unsigned len=0, value=0, minimum=0;
        if(c>=0xc2&&c<=0xdf){len=2;value=c&31;minimum=0x80;}
        else if(c>=0xe0&&c<=0xef){len=3;value=c&15;minimum=0x800;}
        else if(c>=0xf0&&c<=0xf4){len=4;value=c&7;minimum=0x10000;}
        else return false;
        if(i+len>s.size()) return false;
        for(unsigned j=1;j<len;++j){ unsigned q=static_cast<unsigned char>(s[i+j]); if((q&0xc0)!=0x80) return false; value=(value<<6)|(q&63); }
        if(value<minimum || value>0x10ffff || (value>=0xd800&&value<=0xdfff) || (value>=0x80&&value<=0x9f) || value==0xfeff) return false;
        i+=len;
    } return true;
}
std::vector<std::string> split(const std::string& s,char delimiter) {
    std::vector<std::string> v; std::size_t start=0;
    for(;;){auto end=s.find(delimiter,start);v.push_back(s.substr(start,end-start));if(end==std::string::npos)break;start=end+1;} return v;
}
double number(const std::string& s) {
    static const std::regex syntax(R"(-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?)");
    if(!std::regex_match(s,syntax)) throw std::runtime_error("Invalid decimal");
    double x{}; auto r=std::from_chars(s.data(),s.data()+s.size(),x,std::chars_format::general);
    if(r.ec!=std::errc{} || r.ptr!=s.data()+s.size() || !std::isfinite(x)) throw std::runtime_error("Decimal out of range");
    if(x==0 && s.find_first_of("123456789")!=std::string::npos) {
        auto e=s.find_first_of("eE"); const auto m=s.substr(0,e); if(m.find_first_of("123456789")!=std::string::npos) throw std::runtime_error("Decimal underflow");
    } return x;
}
std::string lower(std::string s) { for(char& c:s) if(c>='A'&&c<='Z') c=static_cast<char>(c-'A'+'a'); return s; }
}
CatalogSnapshot catalog_parse_snapshot(const std::string& raw) {
    if(raw.size()>limit) throw CatalogError("Catalog file exceeds 1 MiB");
    CatalogSnapshot result; result.sha256_=catalog_sha256(raw);
    std::string data=raw; if(data.compare(0,3,"\xef\xbb\xbf")==0) data.erase(0,3);
    std::vector<std::string> lines; std::size_t start=0;
    while(start<data.size()) { auto e=data.find('\n',start); auto line=data.substr(start,e==std::string::npos?std::string::npos:e-start);
        if(e!=std::string::npos && !line.empty()&&line.back()=='\r')line.pop_back();
        lines.push_back(std::move(line)); if(e==std::string::npos)break; start=e+1;
    }
    if(lines.empty()) throw CatalogError("Invalid header",1);
    if(lines[0].size()>4096 || !utf8_text(lines[0]) || lines[0].empty())
        throw CatalogError("Invalid UTF-8, control character, empty or oversized line",1);
    if(lines[0]!="ETHERMO_NASA9 1") throw CatalogError("Invalid header",1);
    std::set<std::string> ids; result.species_=nasa_species(); for(const auto& s:result.species_) ids.insert(lower(s.name));
    std::size_t i=1; std::string id;
    auto fail=[&](const std::string& reason,std::size_t line)->void {throw CatalogError(reason,line,id);};
    auto check_line=[&]() {
        if(i<lines.size() && (lines[i].size()>4096 || !utf8_text(lines[i]) || lines[i].empty()))
            fail("Invalid UTF-8, control character, empty or oversized line",i+1);
    };
    auto field=[&](const char* key)->std::string {
        if(i>=lines.size()) fail(std::string("Missing field ")+key,i+1);
        check_line();
        const std::string prefix=std::string(key)+"="; if(lines[i].compare(0,prefix.size(),prefix)!=0) fail(std::string("Expected ")+key,i+1);
        return lines[i++].substr(prefix.size());
    };
    while(i<lines.size()) {
        id.clear();
        if(result.imports_.size()>=64) fail("Too many species",i+1);
        id=field("species");
        static const std::regex idre(R"([A-Za-z][A-Za-z0-9_]{0,31})");
        if(!std::regex_match(id,idre)) fail("Invalid species ID",i);
        if(!ids.insert(lower(id)).second) fail("Species ID collision",i);
        if(field("phase")!="gas") fail("Only gas phase supported",i);
        if(field("neutral")!="true") fail("Neutral assertion required",i);
        if(field("charge")!="0") fail("Zero charge assertion required",i);
        auto atoms=split(field("atoms"),','); if(atoms.size()!=4) fail("Invalid CHON atoms",i);
        ElementVector composition{}; const char* names[]={"C:","H:","O:","N:"}; bool any=false;
        for(int j=0;j<4;++j) { if(atoms[j].compare(0,2,names[j])!=0) fail("Invalid CHON order",i);
            auto v=atoms[j].substr(2); static const std::regex integer(R"(0|[1-9][0-9]*)"); if(!std::regex_match(v,integer)||v.size()>4) fail("Invalid atom count",i);
            unsigned n=0; auto r=std::from_chars(v.data(),v.data()+v.size(),n); if(r.ec!=std::errc{}||n>1000) fail("Atom count out of range",i); composition[j]=n; any|=n>0;
        } if(!any) fail("Empty atomic composition",i);
        try { if(number(field("p0_pa"))!=100000) fail("p0 must equal 100000 Pa",i); } catch(const CatalogError&){throw;} catch(const std::exception& e){fail(e.what(),i);}
        auto metadata=[&](const char* key){ auto v=field(key); if(v.empty()||v.size()>1024) fail("Invalid metadata length",i); return v; };
        ImportedProvenance provenance; provenance.id=id; provenance.atoms=composition; provenance.source=metadata("source"); provenance.license=metadata("license"); provenance.reference_state=metadata("reference_state");
        Species species{id,composition,false,{},false,0,provenance.source};
        while(i<lines.size()) {
            check_line();
            if(lines[i].compare(0,9,"interval=")!=0) break;
            if(species.intervals.size()>=16) fail("Too many intervals",i+1);
            auto fields=split(field("interval"),','); if(fields.size()!=11) fail("Interval requires 11 numbers",i);
            Interval interval{}; try { interval.minimum_K=number(fields[0]); interval.maximum_K=number(fields[1]); for(int j=0;j<9;++j) interval.coefficients[j]=number(fields[j+2]); }
            catch(const std::exception& e){fail(e.what(),i);}
            if(interval.minimum_K<=0 || interval.maximum_K<=interval.minimum_K) fail("Invalid interval bounds",i);
            if(!species.intervals.empty() && interval.minimum_K<species.intervals.back().maximum_K) fail("Overlapping or unordered intervals",i);
            try {
                Species one=species; one.intervals={interval}; auto lo=nasa_properties(one,interval.minimum_K); (void)nasa_properties(one,interval.maximum_K);
                if(!species.intervals.empty()&&interval.minimum_K==species.intervals.back().maximum_K) {
                    one.intervals={species.intervals.back()}; auto left=nasa_properties(one,interval.minimum_K); const double t=interval.minimum_K, tol=1e-8+64*std::numeric_limits<double>::epsilon();
                    if(std::abs(left.h_J_mol-lo.h_J_mol)>tol*std::max({gas_constant*t,std::abs(left.h_J_mol),std::abs(lo.h_J_mol)}) || std::abs(left.s_J_mol_K-lo.s_J_mol_K)>tol*std::max({gas_constant,std::abs(left.s_J_mol_K),std::abs(lo.s_J_mol_K)})) fail("Discontinuous H/S at shared boundary",i);
                }
            } catch(const CatalogError&){throw;} catch(const std::exception& e){fail(e.what(),i);}
            provenance.intervals_K.push_back({interval.minimum_K,interval.maximum_K}); species.intervals.push_back(interval);
        }
        if(species.intervals.empty()) fail("At least one interval required",i+1);
        check_line();
        if(i>=lines.size()||lines[i]!="end") fail("Expected end",i+1); ++i;
        result.imports_.push_back(std::move(provenance)); result.species_.push_back(std::move(species));
    }
    if(result.imports_.empty()) throw CatalogError("At least one species required",2);
    return result;
}
CatalogSnapshot import_catalog(const std::filesystem::path& path) { return catalog_parse_snapshot(read_snapshot(path)); }
#ifdef ETHERMO_CATALOG_TESTING
namespace catalog_test { std::string sha256(const std::string& b){return catalog_sha256(b);} CatalogSnapshot parse_snapshot(const std::string& b){return catalog_parse_snapshot(b);} std::string capture(const std::filesystem::path& p){return read_snapshot(p);} void set_pre_open_guard(bool enabled){catalog_pre_open_guard=enabled;} void reset_open_count(){catalog_open_count=0;} std::size_t open_count(){return catalog_open_count.load();} }
#endif
}
