#define NOMINMAX
#include <windows.h>
#include <cstdio>
#include <iostream>
#include <stdexcept>
#include <string>
#include <map>
#include <vector>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <algorithm>
struct Json { char type{}; double number{}; std::string text; std::vector<Json> array; std::map<std::string,Json> object; };
struct Reader {
 const std::string& s; size_t p{};
 void space(){while(p<s.size() && std::isspace(static_cast<unsigned char>(s[p]))) ++p;}
 char take(){if(p>=s.size())throw std::runtime_error("incomplete JSON");return s[p++];}
 std::string string(){if(take()!='\"')throw std::runtime_error("JSON string expected");std::string r;while(true){char c=take();if(c=='\"')return r;if(c=='\\'){char e=take();if(e=='\"'||e=='\\'||e=='/')r+=e;else if(e=='n')r+='\n';else if(e=='r')r+='\r';else if(e=='t')r+='\t';else throw std::runtime_error("unsupported JSON escape");}else r+=c;}}
 Json value(){space();Json v;char c=s.at(p);if(c=='{'){v.type='o';take();space();if(s.at(p)=='}'){take();return v;}do{space();auto k=string();space();if(take()!=':')throw std::runtime_error("JSON colon expected");if(!v.object.emplace(k,value()).second)throw std::runtime_error("duplicate JSON key");space();c=take();}while(c==',');if(c!='}')throw std::runtime_error("JSON object end expected");return v;}
 if(c=='['){v.type='a';take();space();if(s.at(p)==']'){take();return v;}do{v.array.push_back(value());space();c=take();}while(c==',');if(c!=']')throw std::runtime_error("JSON array end expected");return v;}
 if(c=='\"'){v.type='s';v.text=string();return v;}if(c=='n' && s.compare(p,4,"null")==0){p+=4;v.type='n';return v;}if(c=='t' && s.compare(p,4,"true")==0){p+=4;v.type='t';return v;}if(c=='f' && s.compare(p,5,"false")==0){p+=5;v.type='f';return v;}
 char* end=nullptr;v.number=std::strtod(s.c_str()+p,&end);if(end==s.c_str()+p || !std::isfinite(v.number))throw std::runtime_error("JSON number expected");p=static_cast<size_t>(end-s.c_str());v.type='d';return v;}
};
Json parse(const std::string& s){Reader r{s};auto v=r.value();r.space();if(r.p!=s.size())throw std::runtime_error("trailing JSON");return v;}
bool comparable(const Json& a,const Json& b,const std::string& key=""){
 if(a.type!=b.type)return false;if(a.type=='d'){if(key=="iterations")return a.number>=1 && a.number<=1000 && std::floor(a.number)==a.number;return std::abs(a.number-b.number)<=1e-10+1e-8*std::max(std::abs(a.number),std::abs(b.number));}
 if(a.type=='s')return a.text==b.text;if(a.type=='a'){if(a.array.size()!=b.array.size())return false;for(size_t i=0;i<a.array.size();++i)if(!comparable(a.array[i],b.array[i]))return false;}
 if(a.type=='o'){if(a.object.size()!=b.object.size())return false;for(const auto& item:a.object){auto it=b.object.find(item.first);if(it==b.object.end()||!comparable(item.second,it->second,item.first))return false;}}return true;
}
struct WindowSearch { DWORD pid; HWND window; };
BOOL CALLBACK enumerate(HWND w,LPARAM p) { auto& s=*reinterpret_cast<WindowSearch*>(p); DWORD pid=0; GetWindowThreadProcessId(w,&pid); wchar_t cls[64]{}; GetClassNameW(w,cls,64); if(pid==s.pid && std::wstring(cls)==L"EthermoWindow") { s.window=w; return FALSE; } return TRUE; }
BOOL CALLBACK collect_labels(HWND w,LPARAM p) { wchar_t cls[32]{}; GetClassNameW(w,cls,32); if(std::wstring(cls)==L"Static") { LRESULT n=SendMessageW(w,WM_GETTEXTLENGTH,0,0); std::wstring text(static_cast<size_t>(n)+1,L'\0'); SendMessageW(w,WM_GETTEXT,n+1,reinterpret_cast<LPARAM>(text.data())); text.resize(static_cast<size_t>(n)); *reinterpret_cast<std::wstring*>(p)+=text+L"\n"; } return TRUE; }
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
std::wstring read_control(HWND w,int id) { HWND c=GetDlgItem(w,id); require(c!=nullptr,"control missing"); LRESULT n=SendMessageW(c,WM_GETTEXTLENGTH,0,0); std::wstring s(static_cast<size_t>(n)+1,L'\0'); SendMessageW(c,WM_GETTEXT,n+1,reinterpret_cast<LPARAM>(s.data())); s.resize(static_cast<size_t>(n)); return s; }
void set_control(HWND w,int id,const wchar_t* text){HWND c=GetDlgItem(w,id); require(c!=nullptr,"control missing"); require(SendMessageW(c,WM_SETTEXT,0,reinterpret_cast<LPARAM>(text))!=0,"set text failed");}
int wmain(int argc,wchar_t** argv) {
 if(argc!=3) return 1;
 PROCESS_INFORMATION pi{}; STARTUPINFOW si{}; si.cb=sizeof(si); std::wstring cmd=L"\""+std::wstring(argv[1])+L"\"";
 if(!CreateProcessW(nullptr,cmd.data(),nullptr,nullptr,FALSE,0,nullptr,nullptr,&si,&pi)) return 1;
 HWND win=nullptr; int result=1;
 try {
  require(WaitForInputIdle(pi.hProcess,10000)==0,"GUI did not initialize");
  WindowSearch s{pi.dwProcessId,nullptr}; EnumWindows(enumerate,reinterpret_cast<LPARAM>(&s)); win=s.window; require(win!=nullptr,"GUI window not found");
  std::wstring labels; EnumChildWindows(win,collect_labels,reinterpret_cast<LPARAM>(&labels));
  require(labels.find(L"NASA CEA NASA9")!=std::wstring::npos,"GUI lacks NASA source"); require(labels.find(L"1 bar")!=std::wstring::npos,"GUI lacks standard pressure"); require(labels.find(L"J/K")!=std::wstring::npos,"GUI lacks result units");
  auto helpcmd=L"\""+std::wstring(argv[2])+L"\" --help"; FILE* hf=_wpopen(helpcmd.c_str(),L"r"); require(hf!=nullptr,"help launch failed"); std::string help; char helpbuf[512]; while(fgets(helpbuf,sizeof helpbuf,hf)) help+=helpbuf; require(_pclose(hf)==0,"help failed");
  require(help.find("NASA")!=std::string::npos && help.find("1 bar")!=std::string::npos && help.find("no extrapolation")!=std::string::npos && help.find("J/K")!=std::string::npos,"CLI help missing sources, units or limitations");
  set_control(win,1001,L"2500"); set_control(win,1002,L"100000"); set_control(win,1003,L"species:H2=2\r\nspecies:O2=1"); set_control(win,1006,L"H2,O2,H,O,OH,H2O");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0); auto gui=read_control(win,1005); require(gui.find(L"\"species\"")!=std::wstring::npos,"GUI missing JSON");
  std::wstring cli=L"\""+std::wstring(argv[2])+L"\" --temperature 2500 --pressure-pa 100000 --species H2=2 --species O2=1 --candidates H2,O2,H,O,OH,H2O";
  FILE* f=_wpopen(cli.c_str(),L"r"); require(f!=nullptr,"CLI launch failed"); std::string out; char buf[1024]; while(fgets(buf,sizeof buf,f)) out+=buf; int rc=_pclose(f); require(rc==0,"CLI failed"); while(!out.empty()&&(out.back()=='\n'||out.back()=='\r'))out.pop_back();
  // Golden output from pre-HP master 7734e2a91404, built independently with MSVC Release.
  const std::string tp_golden=R"json({"temperature_K":2500,"pressure_Pa":100000,"amount_unit":"mol","species":[{"name":"H2","phase":"gas","amount_mol":0.089154494855466448},{"name":"O2","phase":"gas","amount_mol":0.032401130563649204},{"name":"H","phase":"gas","amount_mol":0.010812907539968521},{"name":"O","phase":"gas","amount_mol":0.0037482774021731016},{"name":"OH","phase":"gas","amount_mol":0.05202082019195832},{"name":"H2O","phase":"gas","amount_mol":1.8794286412785699}],"element_residuals_mol":{"C":0,"H":-4.4408920985006262e-16,"O":-2.2204460492503131e-16,"N":0},"properties":{"enthalpy_J":-248622.79785244277,"entropy_J_per_K":569.44155749435026,"gibbs_energy_J":-1672226.6915883184,"frozen_heat_capacity_J_per_K":109.58343580579364,"ideal_gas_volume_m3":0.42976756194249593},"max_kkt_residual":1.6792123247455493e-15,"phase_activity_threshold_mol":0,"model":"ideal-gas-pure-condensed","iterations":7})json";
  auto tp_current=parse(out), tp_reference=parse(tp_golden);
  require(comparable(tp_current,tp_reference),"TP JSON structure or numeric values differ from pre-HP master");
  const auto& residual=tp_current.object.at("element_residuals_mol").object;
  require(std::abs(residual.at("C").number)<=1e-15 && std::abs(residual.at("N").number)<=1e-15 && std::abs(residual.at("H").number)<=4e-9 && std::abs(residual.at("O").number)<=2e-9,"TP elemental balance invalid");
  require(tp_current.object.at("max_kkt_residual").number<=1e-8,"TP KKT invalid");
  std::wstring from_cli(out.begin(),out.end()); require(gui==from_cli,"GUI and CLI differ");
  // Exercise scroll ranges at small client size, including bottom-right controls.
  require(SetWindowPos(win,nullptr,0,0,350,250,SWP_NOMOVE|SWP_NOZORDER)!=0,"resize failed");
  SendMessageW(win,WM_VSCROLL,SB_BOTTOM,0);SendMessageW(win,WM_HSCROLL,SB_BOTTOM,0);
  RECT client{}, control{};GetClientRect(win,&client);GetWindowRect(GetDlgItem(win,1019),&control);MapWindowPoints(nullptr,win,reinterpret_cast<POINT*>(&control),2);
  require(control.right>0 && control.left<client.right && control.bottom>0 && control.top<client.bottom,"map control unreachable after scrolling");
  SendMessageW(win,WM_VSCROLL,SB_TOP,0);SendMessageW(win,WM_HSCROLL,SB_TOP,0);
  require(SetWindowPos(win,nullptr,0,0,775,720,SWP_NOMOVE|SWP_NOZORDER)!=0,"restore size failed");
  // TP-temperature series with one bad point remains visible and agrees with CLI.
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,1,0);SendMessageW(GetDlgItem(win,1014),CB_SETCURSEL,0,0);
  set_control(win,1003,L"species:H2=1");set_control(win,1006,L"H2");set_control(win,1015,L"199");set_control(win,1016,L"201");set_control(win,1017,L"3");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto partial=read_control(win,1005);require(partial.find(L"\"status\":\"partial\"")!=std::wstring::npos,"partial series not shown");
  auto scmd=L"\""+std::wstring(argv[2])+L"\" --pressure-pa 100000 --species H2=1 --candidates H2 --series-axis tp-temperature --series-start 199 --series-end 201 --series-count 3";
  FILE* sf=_wpopen(scmd.c_str(),L"r");require(sf!=nullptr,"series CLI launch failed");std::string sout;while(fgets(buf,sizeof buf,sf))sout+=buf;require(_pclose(sf)==3,"partial series exit code");while(!sout.empty()&&(sout.back()=='\n'||sout.back()=='\r'))sout.pop_back();require(partial==std::wstring(sout.begin(),sout.end()),"series GUI/CLI differ");
  set_control(win,1017,L"0");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto analysis_error=read_control(win,1005);require(analysis_error.find(L"Error:")==0 && analysis_error.find(L"\"points\"")==std::wstring::npos,"global series error retained result");
  // Discrete map with both endpoints and a user-defined threshold.
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,2,0);set_control(win,1001,L"1800");set_control(win,1006,L"CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)");
  set_control(win,1015,L"0");set_control(win,1016,L"1");set_control(win,1017,L"3");set_control(win,1018,L"0,0,2,0");set_control(win,1019,L"1,4,0,0");set_control(win,1020,L"0.1");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto map=read_control(win,1005);require(map.find(L"\"kind\":\"binary_phase_map\"")!=std::wstring::npos,"map missing");
  auto mapcmd=L"\""+std::wstring(argv[2])+L"\" --binary-map --map-a 0,0,2,0 --map-b 1,4,0,0 --map-x-start 0 --map-x-end 1 --map-count 3 --phase-threshold-mol 0.1 --temperature 1800 --pressure-pa 100000 --candidates CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)";
  FILE* mf=_wpopen(mapcmd.c_str(),L"r");require(mf!=nullptr,"map CLI launch failed");std::string mout;while(fgets(buf,sizeof buf,mf))mout+=buf;require(_pclose(mf)==0,"map CLI failed");while(!mout.empty()&&(mout.back()=='\n'||mout.back()=='\r'))mout.pop_back();require(map==std::wstring(mout.begin(),mout.end()),"map GUI/CLI differ");
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,0,0);
  // Filled inactive controls must not leak between TP and HP modes.
  set_control(win,1001,L"-1"); set_control(win,1002,L"101325");
  set_control(win,1003,L"species:H2=2\r\nspecies:O2=1"); set_control(win,1006,L"H2,O2,H,O,OH,H2O");
  set_control(win,1008,L"-1.824075255979369e-5"); set_control(win,1009,L"2500"); set_control(win,1010,L"3500");
  SendMessageW(GetDlgItem(win,1007),BM_CLICK,0,0); SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto hp=read_control(win,1005); require(hp.find(L"\"tp_result\"")!=std::wstring::npos,"GUI HP failed");
  std::wstring hpcmd=L"\""+std::wstring(argv[2])+L"\" --pressure-pa 101325 --enthalpy-j -1.824075255979369e-5 --t-min 2500 --t-max 3500 --species H2=2 --species O2=1 --candidates H2,O2,H,O,OH,H2O";
  FILE* hpf=_wpopen(hpcmd.c_str(),L"r");require(hpf!=nullptr,"HP CLI launch failed");std::string hpout;while(fgets(buf,sizeof buf,hpf))hpout+=buf;require(_pclose(hpf)==0,"HP CLI failed");while(!hpout.empty()&&(hpout.back()=='\n'||hpout.back()=='\r'))hpout.pop_back();
  require(hp==std::wstring(hpout.begin(),hpout.end()),"HP GUI and CLI differ"); require(hp.find(L"unverified")!=std::wstring::npos,"HP warning missing");
  set_control(win,1003,L"mass:H2=0.00403176\r\nspecies:O2=1\r\nelement:H=0.1");set_control(win,1008,L"0");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto direct_mass=read_control(win,1005);auto dcmd=L"\""+std::wstring(argv[2])+L"\" --pressure-pa 101325 --enthalpy-j 0 --t-min 2500 --t-max 3500 --mass H2=0.00403176 --species O2=1 --element H=0.1 --candidates H2,O2,H,O,OH,H2O";
  FILE* df=_wpopen(dcmd.c_str(),L"r");require(df!=nullptr,"direct mass CLI launch failed");std::string dout;while(fgets(buf,sizeof buf,df))dout+=buf;require(_pclose(df)==0,"direct mass CLI failed");while(!dout.empty()&&(dout.back()=='\n'||dout.back()=='\r'))dout.pop_back();require(direct_mass==std::wstring(dout.begin(),dout.end()),"direct mass GUI and CLI differ");require(direct_mass.find(L"\"user_enthalpy_phase\":null")!=std::wstring::npos,"direct mass phase metadata missing");
  set_control(win,1002,L"1000000");set_control(win,1003,L"mass:RG-1=1\r\nmass:HNO3_70_N2O4_30=2.5");
  set_control(win,1006,L"H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4");set_control(win,1009,L"1000");
  SendMessageW(GetDlgItem(win,1011),BM_CLICK,0,0);SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto acid_error=read_control(win,1005);require(acid_error.find(L"Error:")==0,"acid assumption not enforced");require(acid_error.find(L"\"tp_result\"")==std::wstring::npos,"stale result after acid error");
  SendMessageW(GetDlgItem(win,1012),BM_CLICK,0,0);SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto acid_hp=read_control(win,1005);
  require(acid_hp.find(L"\"tp_result\"")!=std::wstring::npos,"GUI acid HP failed");require(acid_hp.find(L"mixing")!=std::wstring::npos,"acid mixture warning missing");
  require(acid_hp.find(L"\"mass_input\"")!=std::wstring::npos && acid_hp.find(L"\"mass_kg\":2.5")!=std::wstring::npos,"GUI acid mass metadata missing");
  auto acidcmd=L"\""+std::wstring(argv[2])+L"\" --pressure-pa 1000000 --use-user-enthalpies --assume-additive-acid --t-min 1000 --t-max 3500 --mass RG-1=1 --mass HNO3_70_N2O4_30=2.5 --candidates H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4";
  FILE* af=_wpopen(acidcmd.c_str(),L"r");require(af!=nullptr,"acid CLI launch failed");std::string acidout;while(fgets(buf,sizeof buf,af))acidout+=buf;require(_pclose(af)==0,"acid CLI failed");while(!acidout.empty()&&(acidout.back()=='\n'||acidout.back()=='\r'))acidout.pop_back();require(acid_hp==std::wstring(acidout.begin(),acidout.end()),"acid GUI and CLI differ");
  SendMessageW(GetDlgItem(win,1011),BM_CLICK,0,0);SendMessageW(GetDlgItem(win,1012),BM_CLICK,0,0);
  set_control(win,1002,L"101325");set_control(win,1003,L"species:H2=2\r\nspecies:O2=1");set_control(win,1006,L"H2,O2,H,O,OH,H2O");
  set_control(win,1009,L"-1"); SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0); auto hp_error=read_control(win,1005);require(hp_error.find(L"Error:")==0,"HP error missing");require(hp_error.find(L"\"tp_result\"")==std::wstring::npos,"stale HP result");
  SendMessageW(GetDlgItem(win,1007),BM_CLICK,0,0);set_control(win,1001,L"2500");set_control(win,1002,L"100000");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  require(read_control(win,1005)==from_cli,"TP after HP differs");
  set_control(win,1003,L"mass:H2=0.00403176\r\nspecies:O2=1\r\nelement:H=0.1");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto tp_mass=read_control(win,1005);
  auto tcmd=L"\""+std::wstring(argv[2])+L"\" --temperature 2500 --pressure-pa 100000 --mass H2=0.00403176 --species O2=1 --element H=0.1 --candidates H2,O2,H,O,OH,H2O";
  FILE* tf=_wpopen(tcmd.c_str(),L"r");require(tf!=nullptr,"TP mass CLI launch failed");std::string tout;while(fgets(buf,sizeof buf,tf))tout+=buf;require(_pclose(tf)==0,"TP mass CLI failed");while(!tout.empty()&&(tout.back()=='\n'||tout.back()=='\r'))tout.pop_back();require(tp_mass==std::wstring(tout.begin(),tout.end()),"TP mass GUI and CLI differ");
  set_control(win,1003,L"element:H=2\r\nelement:O=2"); set_control(win,1006,L"H2O");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0); auto failed=read_control(win,1005);
  require(failed.find(L"Element balance failed verification")!=std::wstring::npos,"GUI lacks incompatible-balance diagnostic");
  require(failed.find(L"\"species\"")==std::wstring::npos,"GUI retained successful result after incompatible balance");
  set_control(win,1002,L"-1"); SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0); auto error=read_control(win,1005); require(error.find(L"Error:")==0,"GUI did not report error"); require(error.find(L"\"species\"")==std::wstring::npos,"old result retained");
  const wchar_t* bad[]={L"--temperature 0 --pressure-pa 100000 --species H2=1 --candidates H2", L"--temperature 1000 --pressure-pa -1 --species H2=1 --candidates H2", L"--temperature 1000 --pressure-pa 100000 --species H2=1 --candidates unknown", L"--temperature 100 --pressure-pa 100000 --species H2=1 --candidates H2", L"--temperature 1000 --pressure-pa 100000 --species RP-1=1 --candidates H2"};
  for(const wchar_t* args:bad) { auto badcmd=L"\""+std::wstring(argv[2])+L"\" "+args+L" 2>&1"; FILE* bf=_wpopen(badcmd.c_str(),L"r"); require(bf!=nullptr,"invalid CLI launch failed"); std::string diagnostic; while(fgets(buf,sizeof buf,bf)) diagnostic+=buf; require(_pclose(bf)==2,"invalid CLI did not return 2"); require(!diagnostic.empty(),"invalid CLI lacks diagnostic"); require(diagnostic.find("\"species\"")==std::string::npos,"invalid CLI returned result"); }

  auto failcmd=L"\""+std::wstring(argv[2])+L"\" --temperature 2500 --pressure-pa 100000 --element H=2 --element O=2 --candidates H2O";
  FILE* stdout_only=_wpopen(failcmd.c_str(),L"r"); require(stdout_only!=nullptr,"incompatible balance launch failed"); std::string unexpected_stdout; while(fgets(buf,sizeof buf,stdout_only)) unexpected_stdout+=buf;
  require(_pclose(stdout_only)==2,"incompatible balance must return exit 2"); require(unexpected_stdout.empty(),"incompatible balance wrote numeric result to stdout");
  auto capture_diagnostic=failcmd+L" 2>&1"; FILE* nf=_wpopen(capture_diagnostic.c_str(),L"r"); require(nf!=nullptr,"incompatible balance diagnostic launch failed"); std::string diagnostic; while(fgets(buf,sizeof buf,nf)) diagnostic+=buf;
  require(_pclose(nf)==2,"incompatible balance diagnostic must return exit 2"); require(diagnostic.find("Element balance failed verification")!=std::string::npos,"missing incompatible-balance diagnostic");
  require(diagnostic.find("\"species\"")==std::string::npos,"incompatible balance returned numeric result");
  std::cout<<"GUI and CLI JSON match; stale result cleared: PASS\n"; result=0;
 } catch(const std::exception& e){std::cerr<<e.what()<<'\n';}
 if(win) PostMessageW(win,WM_CLOSE,0,0); if(WaitForSingleObject(pi.hProcess,5000)!=WAIT_OBJECT_0) TerminateProcess(pi.hProcess,1); CloseHandle(pi.hThread); CloseHandle(pi.hProcess); return result;
}
