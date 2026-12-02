#include "species_catalog.hpp"
#include <cmath>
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
 Request tp{1000.,100000.,{0.,0.,2.,0.},{"TEST_O2"}}; auto tr=solve(tp,copy.species()); Request builtin=tp; builtin.candidates={"O2"}; auto br=solve(builtin,nasa_species()); check(std::abs(tr.properties.enthalpy_J-br.properties.enthalpy_J)<1e-7,"O2 TP enthalpy"); HPRequest hr{100000.,br.properties.enthalpy_J,950.,1050.,{0.,0.,2.,0.},{"TEST_O2"}}; auto hp=solve_hp(hr,copy.species()); check(std::abs(hp.tp_result.temperature_K-1000.)<1e-3,"O2 HP"); hr.minimum_K=350;hr.maximum_K=550;hr.candidates={"TEST_H2"};hr.element_moles={0,2,0,0};try{(void)solve_hp(hr,g.species());throw std::runtime_error("HP gap accepted");}catch(const std::runtime_error& e){check(std::string(e.what())!="HP gap accepted","HP gap");}
 auto adjacent=file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=400,600,0,0,3.5,0,0,0,0,0,0\n"));auto adj=catalog_test::parse_snapshot(adjacent);check(std::abs(nasa_properties(find_species(adj.species(),"TEST_H2"),400).cp_J_mol_K-3.5*gas_constant)<1e-9,"upper interval at boundary");
 auto nonmono=catalog_test::parse_snapshot(file(block("TEST_H2","interval=200,800,0,0,1,-0.002,0,0,0,0,0\n"))); HPRequest nr{100000.,240*gas_constant,350.,650.,{0.,2.,0.,0.},{"TEST_H2"}};try{(void)solve_hp(nr,nonmono.species());throw std::runtime_error("nonmonotone unbracketed accepted");}catch(const std::runtime_error& e){check(std::string(e.what())!="nonmonotone unbracketed accepted","HP signs");}nr.minimum_K=300;nr.maximum_K=550;auto local=solve_hp(nr,nonmono.species());check(std::abs(local.tp_result.temperature_K-400)<0.01,"HP local root");
 std::string huge;for(int i=0;i<64;i++){std::string q;for(int j=0;j<16;j++)q+="interval="+std::to_string(200+100*j)+","+std::to_string(250+100*j)+",@,0,3.5,0,0,0,0,0,0\n";huge+=block("BIG_"+std::to_string(i),q);}huge=file(huge);size_t pad=1024*1024-huge.size();size_t cursor=0;for(int i=0;i<1024;i++){auto at=huge.find('@',cursor);check(at!=std::string::npos,"padding marker");size_t slots=1024-i;size_t extra=pad/slots;check(extra<3900,"padding line length");std::string number="0";if(extra>0){check(extra>1,"padding decimal");number+="."+std::string(extra-1,'0');}huge.replace(at,1,number);pad-=extra;cursor=at+number.size();}check(pad==0&&huge.size()==1024*1024,"exact 1MiB fixture");check(catalog_test::parse_snapshot(huge).imports().size()==64,"exact 1MiB accepted");reject([&]{(void)catalog_test::parse_snapshot(huge+"x");},"over 1MiB rejected");
 reject([&]{(void)catalog_test::parse_snapshot(file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=400,600,0,0,3.5,0,0,0,0,1,0\n")));},"discontinuous H rejected");
 reject([&]{(void)catalog_test::parse_snapshot(file(block("TEST_H2","interval=300,400,0,0,3.5,0,0,0,0,0,0\ninterval=399,600,0,0,3.5,0,0,0,0,0,0\n")));},"overlap rejected");
 auto escaped=replace_once(bytes,"example for tests only", "a=b\\c\"d");check(catalog_test::parse_snapshot(escaped).imports()[0].source=="a=b\\c\"d","first equals metadata");
 auto path=std::filesystem::temp_directory_path()/std::filesystem::path(L"ethermo_catalog_\x0422\x0435\x0441\x0442_\U0001f9ea.txt");{std::ofstream out(path,std::ios::binary);out<<bytes;}auto captured=catalog_test::capture(path);{std::ofstream out(path,std::ios::binary|std::ios::trunc);out<<b2;}check(catalog_test::parse_snapshot(captured).imports().size()==1&&import_catalog(path).imports().size()==2,"snapshot mutation");std::filesystem::remove(path);
 catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(std::filesystem::path(L"\\\\server\\share\\a"));},"UNC");check(catalog_test::open_count()==0,"UNC opened");catalog_test::reset_open_count();reject([&]{(void)catalog_test::capture(std::filesystem::path(L"\\\\.\\pipe\\x"));},"pipe");check(catalog_test::open_count()==0,"pipe opened");
#endif
 std::cout<<"catalog parser and snapshot checks passed\n";return 0;
 }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
