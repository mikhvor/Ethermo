#include "species_catalog.hpp"
#include "test_sandbox.hpp"
#include <cmath>
#include <clocale>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <filesystem>
#ifdef _WIN32
#include <windows.h>
#endif
using namespace ethermo;
void check(bool v,const char* m){if(!v)throw std::runtime_error(m);}
template<class F> void reject(F f,const char* m){try{f();}catch(const CatalogError&){return;}throw std::runtime_error(m);}
std::string block(std::string id="TEST_H2",std::string interval="interval=200,1000,0,0,3.5,0,0,0,0,0,0\n") {return "species="+id+"\nphase=gas\nneutral=true\ncharge=0\natoms=C:0,H:2,O:0,N:0\np0_pa=100000\nsource=example for tests only\nlicense=unknown\nreference_state=unknown\n"+interval+"end\n";}
std::string file(std::string b=block()){return "ETHERMO_NASA9 1\n"+b;}
std::string replace_once(std::string s,const std::string& a,const std::string& b){auto p=s.find(a);check(p!=std::string::npos,"fixture replace");s.replace(p,a.size(),b);return s;}
std::string o2_block(){const auto& o=find_species(nasa_species(),"O2"); std::ostringstream s;s<<std::setprecision(17)<<"species=TEST_O2\nphase=gas\nneutral=true\ncharge=0\natoms=C:0,H:0,O:2,N:0\np0_pa=100000\nsource=NASA\nlicense=unknown\nreference_state=unknown\n"; for(auto& q:o.intervals){s<<"interval="<<q.minimum_K<<','<<q.maximum_K;for(double a:q.coefficients)s<<','<<a;s<<'\n';}s<<"end\n";return s.str();}
int main(){try{
#ifdef _WIN32
 check(catalog_test::sha256("")=="e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855","sha empty");
 check(catalog_test::sha256("abc")=="ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad","sha abc");
 check(catalog_test::sha256(std::string("\xef\xbb\xbf")+"abc\r\n")=="c3199f17595cd7b59cea561d9cb96f204ef903c38b1b9cb4a50b7e68d286f675","sha BOM CRLF");
 TestSandbox sandbox;
 auto bytes=file();auto x=catalog_test::parse_snapshot(bytes);check(x.imports().size()==1&&x.imports()[0].license=="unknown","valid snapshot");check(x.sha256()==catalog_test::sha256(bytes),"snapshot hash");check(!find_species(x.species(),"TEST_H2").synthetic,"not synthetic");
 auto bom=std::string("\xef\xbb\xbf")+bytes; auto crlf=bytes;for(size_t i=0;(i=crlf.find('\n',i))!=std::string::npos;i+=2)crlf.insert(i,"\r");check(catalog_test::parse_snapshot(bom).sha256()==catalog_test::sha256(bom),"bom hash");check(catalog_test::parse_snapshot(crlf).sha256()==catalog_test::sha256(crlf),"crlf hash");check(catalog_test::parse_snapshot(bytes.substr(0,bytes.size()-1)).imports().size()==1,"no terminal newline");
 auto b2=file(block()+block("TEST_H3"));check(catalog_test::parse_snapshot(b2).imports().size()==2,"two records");
 std::vector<std::pair<std::string,std::string>> bad={{"phase=gas","phase=liquid"},{"neutral=true","neutral=false"},{"charge=0","charge=1"},{"atoms=C:0,H:2,O:0,N:0","atoms=C:0,H:-0,O:0,N:0"},{"atoms=C:0,H:2,O:0,N:0","atoms=C:0,H:2e0,O:0,N:0"},{"atoms=C:0,H:2,O:0,N:0","atoms=C:0,H:1001,O:0,N:0"},{"p0_pa=100000","p0_pa=99999"},{"p0_pa=100000","p0_pa=+100000"},{"p0_pa=100000","p0_pa=1e-9999"},{"source=example for tests only","source="},{"license=unknown","license="},{"reference_state=unknown","reference_state="},{"species=TEST_H2","species=o2"},{"interval=200,1000","interval=.5,1000"},{"interval=200,1000","interval=0200,1000"},{"interval=200,1000","interval=200,1."},{"end\n","unknown=x\nend\n"}};
 for(auto& [a,b]:bad)reject([&]{(void)catalog_test::parse_snapshot(replace_once(bytes,a,b));},"invalid input accepted");
 reject([&]{(void)catalog_test::parse_snapshot(bytes+block("test_h2"));},"case collision");
 auto idcase=replace_once(bytes,"source=example for tests only",std::string("source=")+char(0));try{(void)catalog_test::parse_snapshot(idcase);throw std::runtime_error("bad control accepted");}catch(const CatalogError& e){check(e.line&&*e.line==8&&e.id=="TEST_H2","line and id");}
 reject([&]{(void)catalog_test::parse_snapshot(bytes+"\n");},"blank line"); reject([&]{(void)catalog_test::parse_snapshot(bytes+"\r");},"bare CR");
 auto met=replace_once(bytes,"example for tests only",std::string(1024,'x'));check(catalog_test::parse_snapshot(met).imports().size()==1,"metadata 1024");reject([&]{(void)catalog_test::parse_snapshot(replace_once(bytes,"example for tests only",std::string(1025,'x')));},"metadata 1025");
 std::string sixtyfour;for(int i=0;i<64;i++)sixtyfour+=block("TEST_"+std::to_string(i));check(catalog_test::parse_snapshot(file(sixtyfour)).imports().size()==64,"64 records");reject([&]{(void)catalog_test::parse_snapshot(file(sixtyfour+block("EXTRA")));},"65 records");
 std::string intervals;for(int i=0;i<16;i++)intervals+="interval="+std::to_string(200+100*i)+","+std::to_string(300+100*i)+",0,0,3.5,0,0,0,0,0,0\n";check(catalog_test::parse_snapshot(file(block("TEST_H2",intervals))).imports()[0].intervals_K.size()==16,"16 intervals");reject([&]{(void)catalog_test::parse_snapshot(file(block("TEST_H2",intervals+"interval=1800,1900,0,0,3.5,0,0,0,0,0,0\n")));},"17 intervals");
 auto gap=file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=500,600,0,0,3.5,0,0,0,0,0,0\n"));auto g=catalog_test::parse_snapshot(gap);auto& sp=find_species(g.species(),"TEST_H2");(void)nasa_properties(sp,400);(void)nasa_properties(sp,500);try{(void)nasa_properties(sp,std::nextafter(400.,500.));throw std::runtime_error("gap accepted");}catch(const std::runtime_error& e){check(std::string(e.what())!="gap accepted","gap interior");}
 auto original=find_species(nasa_species(),"O2");auto copy=catalog_test::parse_snapshot(file(o2_block()));auto& imported=find_species(copy.species(),"TEST_O2");for(double t:{200.,1000.,3000.,6000.,9000.}){auto a=nasa_properties(original,t), b=nasa_properties(imported,t);check(std::abs(a.cp_J_mol_K-b.cp_J_mol_K)<1e-10&&std::abs(a.h_J_mol-b.h_J_mol)<1e-7&&std::abs(a.s_J_mol_K-b.s_J_mol_K)<1e-9&&std::abs(a.g_rt-b.g_rt)<1e-12,"O2 properties");}
 Request tp{1000.,100000.,{0.,0.,2.,0.},{"TEST_O2"}}; auto tr=solve(tp,copy.species()); Request builtin=tp; builtin.candidates={"O2"}; auto br=solve(builtin,nasa_species()); check(std::abs(tr.properties.enthalpy_J-br.properties.enthalpy_J)<1e-7,"O2 TP enthalpy"); HPRequest hr{100000.,br.properties.enthalpy_J,950.,1050.,{0.,0.,2.,0.},{"TEST_O2"}}; auto hp=solve_hp(hr,copy.species()); check(std::abs(hp.tp_result.temperature_K-1000.)<1e-3,"O2 HP"); HPRequest orig_hp=hr; orig_hp.candidates={"O2"}; auto original_hp=solve_hp(orig_hp,nasa_species()); check(std::abs(original_hp.tp_result.temperature_K-hp.tp_result.temperature_K)<1e-7,"independent O2 HP"); hr.minimum_K=350;hr.maximum_K=550;hr.candidates={"TEST_H2"};hr.element_moles={0,2,0,0};try{(void)solve_hp(hr,g.species());throw std::runtime_error("HP gap accepted");}catch(const std::runtime_error& e){check(std::string(e.what())!="HP gap accepted","HP gap");}
 auto adjacent=file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=400,600,0,0,4.5,0,0,0,0,-400,-5.991464547107982\n"));auto adj=catalog_test::parse_snapshot(adjacent);check(std::abs(nasa_properties(find_species(adj.species(),"TEST_H2"),400).cp_J_mol_K-4.5*gas_constant)<1e-9,"upper interval at boundary");
 auto nonmono=catalog_test::parse_snapshot(file(block("TEST_H2","interval=200,800,0,0,1,-0.002,0,0,0,0,0\n"))); HPRequest nr{100000.,240*gas_constant,350.,650.,{0.,2.,0.,0.},{"TEST_H2"}};try{(void)solve_hp(nr,nonmono.species());throw std::runtime_error("nonmonotone unbracketed accepted");}catch(const std::runtime_error& e){check(std::string(e.what())!="nonmonotone unbracketed accepted","HP signs");}nr.minimum_K=300;nr.maximum_K=550;auto local=solve_hp(nr,nonmono.species());check(std::abs(local.tp_result.temperature_K-400)<0.01,"HP local root");
 std::string huge;for(int i=0;i<64;i++){std::string q;for(int j=0;j<16;j++)q+="interval="+std::to_string(200+100*j)+","+std::to_string(250+100*j)+",@,0,3.5,0,0,0,0,0,0\n";huge+=block("BIG_"+std::to_string(i),q);}huge=file(huge);size_t pad=1024*1024-huge.size();size_t cursor=0;for(int i=0;i<1024;i++){auto at=huge.find('@',cursor);check(at!=std::string::npos,"padding marker");size_t slots=1024-i;size_t extra=pad/slots;check(extra<3900,"padding line length");std::string number="0";if(extra>0){check(extra>1,"padding decimal");number+="."+std::string(extra-1,'0');}huge.replace(at,1,number);pad-=extra;cursor=at+number.size();}check(pad==0&&huge.size()==1024*1024,"exact 1MiB fixture");check(catalog_test::parse_snapshot(huge).imports().size()==64,"exact 1MiB accepted");reject([&]{(void)catalog_test::parse_snapshot(huge+"x");},"over 1MiB rejected");
 reject([&]{(void)catalog_test::parse_snapshot(file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=400,600,0,0,3.5,0,0,0,0,1,0\n")));},"discontinuous H rejected");
 reject([&]{(void)catalog_test::parse_snapshot(file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=399,600,0,0,3.5,0,0,0,0,0,0\n")));},"overlap rejected");
 auto escaped=replace_once(bytes,"example for tests only", "a=b\\c\"d");check(catalog_test::parse_snapshot(escaped).imports()[0].source=="a=b\\c\"d","first equals metadata");
 auto raw4096=replace_once(bytes,"source=example for tests only", "source="+std::string(4089,'a')); try{(void)catalog_test::parse_snapshot(raw4096);throw std::runtime_error("4096 metadata accepted");}catch(const CatalogError& e){check(std::string(e.what()).find("metadata length")!=std::string::npos,"4096 line passed size filter");} auto raw4097=replace_once(bytes,"source=example for tests only", "source="+std::string(4090,'a')); try{(void)catalog_test::parse_snapshot(raw4097);throw std::runtime_error("4097 line accepted");}catch(const CatalogError& e){check(std::string(e.what()).find("oversized line")!=std::string::npos,"4097 line rejected");}
 const char* oldloc=std::setlocale(LC_NUMERIC,nullptr);std::string previous=oldloc?oldloc:"C";if(std::setlocale(LC_NUMERIC,"Russian_Russia.1251")){check(catalog_test::parse_snapshot(bytes).imports().size()==1,"locale independent");reject([&]{(void)catalog_test::parse_snapshot(replace_once(bytes,"3.5","3,5"));},"locale comma");}else std::cout<<"NOT VERIFIED: changed numeric locale unavailable\n";std::setlocale(LC_NUMERIC,previous.c_str());
 auto later_invalid=file(block("FIRST")+replace_once(block("SECOND"),"charge=0","charge=1"));try{(void)catalog_test::parse_snapshot(later_invalid);throw std::runtime_error("late block accepted");}catch(const CatalogError& e){check(e.id=="SECOND"&&e.line.has_value(),"late invalid block id");}auto recovered=catalog_test::parse_snapshot(file(block("THIRD")));check(recovered.imports().size()==1&&recovered.imports()[0].id=="THIRD","no stale partial record");
 auto junction_root=sandbox.path()/L"junction";auto target=junction_root/L"target";auto link=junction_root/L"link";sandbox.create_directory(junction_root);sandbox.create_directory(target);if(junction_root.wstring().find(L'%')!=std::wstring::npos) throw std::runtime_error("sandbox path contains percent, refusing cmd.exe expansion");std::wstring mk=L"cmd.exe /v:off /c mklink /J \""+link.wstring()+L"\" \""+target.wstring()+L"\" >nul";int junction_result=_wsystem(mk.c_str());if(junction_result==0){sandbox.track_created(link);catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(link/L".."/L"file.txt");},"junction parent rejected");check(catalog_test::open_count()==0,"junction opened");check(RemoveDirectoryW(link.c_str())!=0,"remove junction");}else std::cout<<"NOT VERIFIED: parent junction creation unavailable\n";std::filesystem::remove(target);std::filesystem::remove(junction_root);
 auto path=sandbox.path()/std::filesystem::path(L"ethermo_catalog_\x0422\x0435\x0441\x0442_\U0001f9ea.txt");sandbox.reserve_file(path);{std::ofstream out(path,std::ios::binary);out<<bytes;}auto captured=catalog_test::capture(path);{std::ofstream out(path,std::ios::binary|std::ios::trunc);out<<b2;}check(catalog_test::parse_snapshot(captured).imports().size()==1&&import_catalog(path).imports().size()==2,"snapshot mutation");std::filesystem::remove(path);
 // Test-only guard prevents CreateFileW even if reserved-name rejection regresses.
 const auto control_path=sandbox.path()/(L"COM¹_like_Тест_\U0001f9ea_"+std::to_wstring(GetCurrentProcessId())+L".txt");
 sandbox.reserve_file(control_path);
 {std::ofstream out(control_path,std::ios::binary);out<<bytes;check(bool(out),"guard control fixture");}
 catalog_test::set_pre_open_guard(true);catalog_test::reset_open_count();bool guard_rejected=false;
 try{(void)catalog_test::capture(control_path);}catch(const CatalogError& e){guard_rejected=true;check(!e.line&&std::string(e.what())=="Test pre-open guard","positive guard diagnostic");}
 check(guard_rejected&&catalog_test::open_count()==1,"guard did not intercept valid file");
 const std::vector<std::wstring> prefixes={L"COM",L"cOm",L"LPT",L"lPt"};
 const std::vector<wchar_t> superscripts={L'\u00b9',L'\u00b2',L'\u00b3'};
 const std::vector<std::wstring> tails={L"",L".txt",L".",L" ",L"  .txt",L"..."};
 for(const auto& prefix:prefixes)for(wchar_t number:superscripts)for(const auto& tail:tails)for(bool parent:{false,true}){
     const auto reserved=sandbox.path()/(prefix+number+tail);
     const auto candidate=parent?reserved/L"child.txt":reserved;catalog_test::reset_open_count();bool device_rejected=false;
     try{(void)catalog_test::capture(candidate);}catch(const CatalogError& e){device_rejected=true;check(!e.line&&std::string(e.what())=="Device names are unsupported","reserved name wrong error or reached guard");}
     check(device_rejected&&catalog_test::open_count()==0,"reserved device attempted open or was accepted");
 }
 catalog_test::set_pre_open_guard(false);catalog_test::reset_open_count();const auto guarded_snapshot=import_catalog(control_path);
 check(catalog_test::open_count()==1&&guarded_snapshot.imports().size()==1&&guarded_snapshot.imports()[0].id=="TEST_H2","ordinary similar Unicode filename did not import");std::filesystem::remove(control_path);
 catalog_test::reset_open_count();try{(void)catalog_test::capture(sandbox.path());throw std::runtime_error("directory accepted");}catch(const CatalogError& e){check(!e.line,"directory diagnostic line null");}check(catalog_test::open_count()<=1,"directory opens at most once");
 catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(std::filesystem::current_path()/L"NUL");},"reserved device");check(catalog_test::open_count()==0,"reserved device opened");
 wchar_t drives[512]{}; DWORD drive_chars=GetLogicalDriveStringsW(512,drives);bool remote=false; if(drive_chars>0&&drive_chars<512){for(const wchar_t* d=drives;*d;d+=wcslen(d)+1){if(GetDriveTypeW(d)==DRIVE_REMOTE){remote=true;catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(std::filesystem::path(d)/L"catalog.inp");},"remote volume");check(catalog_test::open_count()==0,"remote volume opened");}}}if(!remote)std::cout<<"NOT VERIFIED: mapped network volume unavailable\n";
 catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(std::filesystem::path(L"\\\\server\\share\\a"));},"UNC");check(catalog_test::open_count()==0,"UNC opened");catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(std::filesystem::path(L"\\\\.\\pipe\\x"));},"pipe");check(catalog_test::open_count()==0,"pipe opened");
#endif
 std::cout<<"catalog parser and snapshot checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
