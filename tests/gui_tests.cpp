#define NOMINMAX
#include <windows.h>
#include <commctrl.h>
#include <dlgs.h>
#include <cstdio>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
#include <map>
#include <vector>
#include <cmath>
#include <cctype>
#include <cstdlib>
#include <algorithm>
#include <sstream>
#include <iomanip>
#include <locale>
#include "json_test.hpp"
#include "test_sandbox.hpp"
TestSandbox* gui_sandbox=nullptr;
struct WindowSearch { DWORD pid; HWND window; };
BOOL CALLBACK enumerate(HWND w,LPARAM p) { auto& s=*reinterpret_cast<WindowSearch*>(p); DWORD pid=0; GetWindowThreadProcessId(w,&pid); wchar_t cls[64]{}; GetClassNameW(w,cls,64); if(pid==s.pid && std::wstring(cls)==L"EthermoWindow") { s.window=w; return FALSE; } return TRUE; }
BOOL CALLBACK collect_labels(HWND w,LPARAM p) { wchar_t cls[32]{}; GetClassNameW(w,cls,32); if(std::wstring(cls)==L"Static") { LRESULT n=SendMessageW(w,WM_GETTEXTLENGTH,0,0); std::wstring text(static_cast<size_t>(n)+1,L'\0'); SendMessageW(w,WM_GETTEXT,n+1,reinterpret_cast<LPARAM>(text.data())); text.resize(static_cast<size_t>(n)); *reinterpret_cast<std::wstring*>(p)+=text+L"\n"; } return TRUE; }
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
void require_absent(const std::filesystem::path& path) {
 std::error_code ec;
 const auto status=std::filesystem::symlink_status(path,ec);
 require((!ec || ec==std::errc::no_such_file_or_directory) && status.type()==std::filesystem::file_type::not_found,
         "new save target is not absent or cannot be inspected");
}
std::wstring read_control(HWND w,int id) { HWND c=GetDlgItem(w,id); require(c!=nullptr,"control missing"); LRESULT n=SendMessageW(c,WM_GETTEXTLENGTH,0,0); std::wstring s(static_cast<size_t>(n)+1,L'\0'); SendMessageW(c,WM_GETTEXT,n+1,reinterpret_cast<LPARAM>(s.data())); s.resize(static_cast<size_t>(n)); return s; }
void set_control(HWND w,int id,const wchar_t* text){HWND c=GetDlgItem(w,id); require(c!=nullptr,"control missing"); require(SendMessageW(c,WM_SETTEXT,0,reinterpret_cast<LPARAM>(text))!=0,"set text failed");}
void calculate_state_and_wait(HWND w) {
 SendMessageW(GetDlgItem(w,2213),BM_CLICK,0,0);
 for(int i=0;i<2400 && !IsWindowEnabled(GetDlgItem(w,2213));++i) Sleep(50);
 require(IsWindowEnabled(GetDlgItem(w,2213)),"state calculation timed out");
}
#include "tx_grid_capture.hpp"
int wmain(int argc,wchar_t** argv) {
 if(argc!=3) return 1;
 TestSandbox sandbox;
 gui_sandbox=&sandbox;
 if (std::getenv("ETHERMO_KEEP_TEST_EVIDENCE")) sandbox.keep_evidence();
 PROCESS_INFORMATION pi{}; STARTUPINFOW si{}; si.cb=sizeof(si); std::wstring cmd=L"\""+std::wstring(argv[1])+L"\"";
 if(!CreateProcessW(nullptr,cmd.data(),nullptr,nullptr,FALSE,0,nullptr,nullptr,&si,&pi)) return 1;
 HWND win=nullptr; int result=1;
 try {
  require(WaitForInputIdle(pi.hProcess,10000)==0,"GUI did not initialize");
  WindowSearch s{pi.dwProcessId,nullptr}; EnumWindows(enumerate,reinterpret_cast<LPARAM>(&s)); win=s.window; require(win!=nullptr,"GUI window not found");
  std::cerr << "GUI E2E: fuel input\n";
  HWND tabs=GetDlgItem(win,2000); require(tabs!=nullptr,"GUI tabs missing");
  require(TabCtrl_GetCurSel(tabs)==1 && IsWindowVisible(GetDlgItem(win,2203)) &&
          IsDlgButtonChecked(win,2201)==BST_CHECKED && read_control(win,2203)==L"H2O" &&
          read_control(win,2205)==L"0.1" && read_control(win,2206)==L"3000" &&
          read_control(win,2209).empty(),"startup must show the automatic water example");
  SendMessageW(tabs,WM_KEYDOWN,VK_LEFT,0);
  require(TabCtrl_GetCurSel(tabs)==0 && IsWindowVisible(GetDlgItem(win,2111)),"fuel page did not activate");
  require(!IsWindowEnabled(GetDlgItem(win,2112)),"empty fuel result can be saved");
  grid_screenshot(win,L"astra-fuel-empty.bmp");
  SendMessageW(GetDlgItem(win,2111),BM_CLICK,0,0);
  require(read_control(win,2114).find(L"\u041e\u0448\u0438\u0431\u043a\u0430:")==0,"blank fuel input accepted");
  set_control(win,2102,L"0.00201588");set_control(win,2103,L"0");
  set_control(win,2105,L"0.015999");set_control(win,2106,L"0");
  // 150 K is outside the NASA9 range; 300 K now converges and is valid.
  set_control(win,2108,L"150");set_control(win,2109,L"4000");
  set_control(win,2110,L"H2,O2,H,O,OH,H2O");
  SendMessageW(GetDlgItem(win,2111),BM_CLICK,0,0);
  const auto failed_fuel_report=read_control(win,2114);
  require(failed_fuel_report.find(L"\u041e\u0448\u0438\u0431\u043a\u0430:")!=std::wstring::npos &&
          failed_fuel_report.find(L"\u042d\u043d\u0442\u0430\u043b\u044c\u043f\u0438\u0438")!=std::wstring::npos &&
          !IsWindowEnabled(GetDlgItem(win,2112)), "failed fuel pair lost error or enthalpy provenance warning");
  set_control(win,2108,L"2500");set_control(win,2109,L"3500");
  SendMessageW(GetDlgItem(win,2111),BM_CLICK,0,0);
  const auto fuel_report=read_control(win,2114);
  if(fuel_report.find(L"\u041e\u0448\u0438\u0431\u043a\u0430:")==0) std::cerr<<"GUI E2E: fuel error: "<<diagnostic_utf8(fuel_report)<<'\n';
  require(fuel_report.find(L"\u0422\u041e\u041f\u041b\u0418\u0412\u041d\u0410\u042f \u041f\u0410\u0420\u0410")!=std::wstring::npos &&
          fuel_report.find(L"\u0421\u043e\u0441\u0442\u0430\u0432")!=std::wstring::npos && IsWindowEnabled(GetDlgItem(win,2112)),
          "fuel pair result or save availability missing");
  grid_screenshot(win,L"astra-fuel-success.bmp");
  SendMessageW(GetDlgItem(win,2113),BM_CLICK,0,0);
  const auto fuel_json_w=read_control(win,2114);
  const auto fuel_json=parse(diagnostic_utf8(fuel_json_w));
  const auto& fi=fuel_json.object.at("fuel_input").object;
  const auto& ff=fi.at("fuel").object; const auto& fo=fi.at("oxidizer").object;
  require(fi.size()==7 && ff.size()==3 && fo.size()==3,"fuel input schema mismatch");
  require(ff.at("formula").type=='s' && ff.at("formula").text=="H2" && ff.at("mass_kg").type=='d' && ff.at("mass_kg").number==0.00201588 && ff.at("enthalpy_kJ_kg").type=='d' && ff.at("enthalpy_kJ_kg").number==0,"fuel JSON inputs wrong");
  require(fo.at("formula").type=='s' && fo.at("formula").text=="O2" && fo.at("mass_kg").type=='d' && fo.at("mass_kg").number==0.015999 && fo.at("enthalpy_kJ_kg").type=='d' && fo.at("enthalpy_kJ_kg").number==0,"oxidizer JSON inputs wrong");
  require(fi.at("pressure_MPa").type=='d' && fi.at("pressure_MPa").number==.1 && fi.at("Tmin_K").type=='d' && fi.at("Tmin_K").number==2500 && fi.at("Tmax_K").type=='d' && fi.at("Tmax_K").number==3500,"fuel JSON conditions wrong");
  const auto& products=fi.at("candidates").array; const std::vector<std::string> expected_products={"H2","O2","H","O","OH","H2O"};
  require(fi.at("candidates").type=='a' && products.size()==expected_products.size(),"fuel JSON candidates wrong");
  for(size_t i=0;i<products.size();++i)require(products[i].type=='s' && products[i].text==expected_products[i],"fuel JSON candidate mismatch");
  const auto& fw=fi.at("warnings");require(fw.type=='a' && !fw.array.empty() && fw.array[0].text.find("reference")!=std::string::npos && fw.array[0].text.find("unverified")!=std::string::npos,"fuel JSON provenance warning missing");
  require(fuel_json.object.at("target_enthalpy_J").number==0 && fuel_json.object.at("tp_result").object.at("pressure_Pa").number==100000 && fuel_json.object.at("tp_result").object.at("temperature_K").number>2500,"fuel JSON HP result changed");
  // Compare computed results against the ordinary CLI solver for the same
  // elemental inventory; GUI-only user-input warnings are intentionally extra.
  std::wostringstream fuel_cli_args; fuel_cli_args.imbue(std::locale::classic());fuel_cli_args<<std::setprecision(17)
    <<L"\""<<argv[2]<<L"\" --pressure-pa 100000 --enthalpy-j 0 --t-min 2500 --t-max 3500 --element H="
    <<(0.00201588/2.01588*1000*2)<<L" --element O="<<(0.015999/31.9988*1000*2)
    <<L" --candidates H2,O2,H,O,OH,H2O";
  FILE* fuel_cli=_wpopen(fuel_cli_args.str().c_str(),L"r");require(fuel_cli!=nullptr,"fuel CLI launch failed");
  std::string fuel_cli_text;char fuel_buffer[1024];while(fgets(fuel_buffer,sizeof fuel_buffer,fuel_cli))fuel_cli_text+=fuel_buffer;
  require(_pclose(fuel_cli)==0,"fuel CLI failed");const auto fuel_reference=parse(fuel_cli_text);
  for(const char* key:{"tp_result","target_enthalpy_J","enthalpy_residual_J","energy_scale_J","temperature_bracket_K","hp_iterations","enthalpy_provenance"})
    require(comparable(fuel_json.object.at(key),fuel_reference.object.at(key)),"fuel GUI/CLI calculated result differs");
  auto altered=fuel_json.object.at("tp_result");altered.object.at("properties").object.at("entropy_J_per_K").number+=1;
  require(!comparable(altered,fuel_reference.object.at("tp_result")),"fuel JSON comparison negative control failed");
  const auto fuel_dir=gui_sandbox->path()/L"fuel-save";gui_sandbox->create_directory(fuel_dir);
  const auto fuel_path=fuel_dir/(L"ethermo-fuel-\u0442\u0435\u0441\u0442-"+std::to_wstring(GetCurrentProcessId())+L".json");
  require_absent(fuel_path);
  GUI_POST(GetDlgItem(win,2112),BM_CLICK,0,0);HWND fuel_dialog=await_dialog(pi.dwProcessId,"fuel save open");set_dialog_filename(fuel_dialog,fuel_path.wstring());
  GUI_POST(fuel_dialog,WM_COMMAND,IDOK,0);await_dialog_closed(fuel_dialog,"fuel result save dialog");
  await_control_text(win,2115,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
  gui_sandbox->track_created_file(fuel_path);
  std::ifstream saved_fuel(fuel_path,std::ios::binary); const std::string fuel_bytes((std::istreambuf_iterator<char>(saved_fuel)),{}); require(comparable(parse(fuel_bytes),fuel_json),"saved fuel JSON differs"); saved_fuel.close();std::filesystem::remove(fuel_path);
  SendMessageW(GetDlgItem(win,2113),BM_CLICK,0,0);require(read_control(win,2114)==fuel_report,"fuel text/JSON switching changed report");
  set_control(win,2110,L""); SendMessageW(GetDlgItem(win,2111),BM_CLICK,0,0);
  require(read_control(win,2114).find(L"Automatic HP selection excludes gas species")!=std::wstring::npos,"automatic fuel HP report warning missing");
  SendMessageW(GetDlgItem(win,2113),BM_CLICK,0,0);const auto auto_fuel=parse(diagnostic_utf8(read_control(win,2114)));
  bool automatic_warning=false;for(const auto& w:auto_fuel.object.at("warnings").array)automatic_warning|=w.text.find("Automatic HP selection excludes gas species")!=std::string::npos;
  require(automatic_warning,"automatic fuel HP JSON warning missing");
  set_control(win,2101,L"CH4");set_control(win,2102,L"0.01604246");set_control(win,2103,L"0");
  set_control(win,2104,L"O2");set_control(win,2105,L"0.0639976");set_control(win,2106,L"0");
  set_control(win,2108,L"1000");set_control(win,2109,L"4000");
  SendMessageW(GetDlgItem(win,2111),BM_CLICK,0,0);
  const auto methane_fuel=parse(diagnostic_utf8(read_control(win,2114)));
  require(IsWindowEnabled(GetDlgItem(win,2112)) && std::abs(methane_fuel.object.at("tp_result").object.at("temperature_K").number-3115.391755)<.01,"automatic methane fuel HP failed");
  bool methane_auto_warning=false;for(const auto& w:methane_fuel.object.at("warnings").array)methane_auto_warning|=w.text.find("Automatic HP selection excludes gas species")!=std::string::npos;
  require(methane_auto_warning,"automatic methane HP warning missing");
  // The full interval succeeds in this fixture, as in the HP command test.
  set_control(win,2105,L"0.0159994");SendMessageW(GetDlgItem(win,2111),BM_CLICK,0,0);
  const auto full_range_result=parse(diagnostic_utf8(read_control(win,2114)));
  require(IsWindowEnabled(GetDlgItem(win,2112)) && std::abs(full_range_result.object.at("tp_result").object.at("temperature_K").number-1496.15744)<.02,"automatic fuel-rich HP failed");
  require(!full_range_result.object.count("requested_temperature_bracket_K") && !full_range_result.object.count("searched_temperature_bracket_K"),"GUI reported an unused HP subinterval");
  for (const auto& warning : full_range_result.object.at("warnings").array)
   require(warning.text.find("HP used a verified subinterval") == std::string::npos,"GUI reported an unused HP subinterval warning");
  std::cerr << "GUI E2E: formula state\n";
  SendMessageW(tabs,WM_KEYDOWN,VK_RIGHT,0);
  require(TabCtrl_GetCurSel(tabs)==1 && IsWindowVisible(GetDlgItem(win,2203)),"state page did not activate");
  HWND ions=GetDlgItem(win,2219);
  HWND solutions=FindWindowExW(win,nullptr,L"Static",L"\u0420\u0430\u0441\u0442\u0432\u043e\u0440\u044b \u0432 DOS-\u0437\u0430\u0434\u0430\u043d\u0438\u0438 \u2014 MX1 \u0438 MX2");
  require(ions && solutions && IsWindowEnabled(ions) && IsWindowVisible(solutions),"state feature availability");
  set_control(win,2209,L"H2,O2,H,O,OH,H2O");
  calculate_state_and_wait(win);
  auto state_report=read_control(win,2216);
  require(state_report.find(L"\u0421\u041e\u0421\u0422\u0410\u0412")!=std::wstring::npos,"formula state report missing composition");
  require(IsWindowEnabled(GetDlgItem(win,2214)),"formula state result cannot be saved");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  auto state_json=read_control(win,2216);
  require(state_json.find(L"\"kind\":\"dos_job\"")!=std::wstring::npos && state_json.find(L"\"status\":\"complete\"")!=std::wstring::npos,"formula state JSON missing");
  set_control(win,2206,L"2800");
  require(!IsWindowEnabled(GetDlgItem(win,2214)) && read_control(win,2216).empty(),"changed input retains a saveable result");
  set_control(win,2206,L"3000");
  // Formula H2O with fixed P and specific enthalpy: the result is not a TP calculation.
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,1,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2206,L"-13400");set_control(win,2207,L"300");set_control(win,2208,L"1000");set_control(win,2209,L"H2O");
  calculate_state_and_wait(win);
  const auto hp_json=read_control(win,2216);
  require(hp_json.find(L"\"target_enthalpy_J\":-13400000")!=std::wstring::npos &&
          hp_json.find(L"310.6400")!=std::wstring::npos,"formula HP input or units wrong");
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,0,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2206,L"3000");set_control(win,2207,L"1000");set_control(win,2208,L"4000");
  set_control(win,2203,L"CO");set_control(win,2209,L"CO");
  calculate_state_and_wait(win);
  const auto ordinary_formula=parse(diagnostic_utf8(read_control(win,2216)));
  const auto& ordinary_elements=ordinary_formula.object.at("input").object.at("element_moles").object;
  require(ordinary_formula.object.at("status").text=="complete" && ordinary_elements.at("C").number>0 && ordinary_elements.at("O").number>0 && !ordinary_elements.count("Co"),"ordinary GUI CO formula did not preserve carbon monoxide");
  const auto& formula_source=ordinary_formula.object.at("input").object.at("source_text").text;
  require(read_control(win,2203)==L"CO" && formula_source.find("(100%C1O1)")!=std::string::npos,
          "formula source is ambiguous in DOS or the visible formula was replaced");
  const auto formula_file=gui_sandbox->path()/L"formula-co.inp";
  gui_sandbox->reserve_file(formula_file);
  {
    std::ofstream file(formula_file,std::ios::binary);
    file.write(formula_source.data(),static_cast<std::streamsize>(formula_source.size()));
    require(bool(file),"formula source fixture write failed");
  }
  std::wostringstream formula_cli_args;
  // _wpopen uses cmd.exe; protect the full command as well as both paths.
  formula_cli_args<<L"\"\""<<argv[2]<<L"\" --dos-file \""<<formula_file.wstring()<<L"\" --dos-encoding utf8 --candidates CO\"";
  FILE* formula_cli=_wpopen(formula_cli_args.str().c_str(),L"r");
  require(formula_cli!=nullptr,"formula source CLI launch failed");
  std::string formula_cli_text;
  char formula_buffer[1024];
  while(fgets(formula_buffer,sizeof formula_buffer,formula_cli))formula_cli_text+=formula_buffer;
  require(_pclose(formula_cli)==0,"formula source failed the DOS CLI");
  const auto formula_reopened=parse(formula_cli_text);
  const auto& reopened_input=formula_reopened.object.at("input").object;
  require(reopened_input.at("source_text").text==formula_source &&
          comparable(reopened_input.at("element_moles"),ordinary_formula.object.at("input").object.at("element_moles")),
          "formula source reopened with a different elemental inventory");
  set_control(win,2203,L"H2O");set_control(win,2209,L"H2O");
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,2,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2205,L"4.615239");set_control(win,2206,L"1000");
  calculate_state_and_wait(win);
  const auto gui_tv=parse(diagnostic_utf8(read_control(win,2216)));
  require(gui_tv.object.at("status").text=="complete" && gui_tv.object.at("input").object.at("volume_unit").text=="m3/kg","GUI VT request");
  require(std::abs(gui_tv.object.at("points").array[0].object.at("result").object.at("pressure_Pa").number-100000)<10,"GUI VT calculated pressure");
  const auto& gui_tv_result=gui_tv.object.at("points").array[0].object.at("result").object;
  const double gui_u=(gui_tv_result.at("properties").object.at("enthalpy_J").number-gui_tv_result.at("pressure_Pa").number*4.615239)/1000;
  std::wostringstream gui_u_text;gui_u_text.imbue(std::locale::classic());gui_u_text<<std::setprecision(17)<<gui_u;
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,3,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2206,gui_u_text.str().c_str());set_control(win,2207,L"900");set_control(win,2208,L"1100");
  calculate_state_and_wait(win);
  const auto gui_uv=parse(diagnostic_utf8(read_control(win,2216)));
  require(gui_uv.object.at("status").text=="complete" && std::abs(gui_uv.object.at("points").array[0].object.at("result").object.at("tv_result").object.at("temperature_K").number-1000)<0.01,"GUI UV request");
  const double gui_vs_entropy=gui_tv_result.at("properties").object.at("entropy_J_per_K").number/1000;
  std::wostringstream gui_vs_text;gui_vs_text.imbue(std::locale::classic());gui_vs_text<<std::setprecision(17)<<gui_vs_entropy;
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,5,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2206,gui_vs_text.str().c_str());
  calculate_state_and_wait(win);
  const auto gui_vs=parse(diagnostic_utf8(read_control(win,2216)));
  require(gui_vs.object.at("status").text=="complete" && std::abs(gui_vs.object.at("points").array[0].object.at("result").object.at("tv_result").object.at("temperature_K").number-1000)<0.01,"GUI VS request");
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,0,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2205,L"0.1");set_control(win,2206,L"800");
  calculate_state_and_wait(win);
  const auto ps_source=parse(diagnostic_utf8(read_control(win,2216)));
  const double entropy=ps_source.object.at("points").array[0].object.at("result").object.at("properties").object.at("entropy_J_per_K").number/1000;
  std::wostringstream entropy_text;entropy_text.imbue(std::locale::classic());entropy_text<<std::setprecision(17)<<entropy;
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,4,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  set_control(win,2206,entropy_text.str().c_str());set_control(win,2207,L"700");set_control(win,2208,L"900");
  calculate_state_and_wait(win);
  const auto gui_ps=parse(diagnostic_utf8(read_control(win,2216)));
  require(gui_ps.object.at("status").text=="complete" && std::abs(gui_ps.object.at("points").array[0].object.at("result").object.at("tp_result").object.at("temperature_K").number-800)<0.01,"GUI PS request");
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,0,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));set_control(win,2205,L"0.1");set_control(win,2206,L"3000");
  set_control(win,2203,L"H2O");
  set_control(win,2209,L"H2,O2,H,O,OH,H2O");
  set_control(win,2209,L""); set_control(win,2206,L"4000");
  SendMessageW(ions,BM_CLICK,0,0);calculate_state_and_wait(win);
  const auto ion_state=parse(diagnostic_utf8(read_control(win,2216)));
  require(ion_state.object.at("input").object.at("ionized").type=='t' && ion_state.object.at("status").text=="complete","GUI ionized TP failed");
  const double ion_h=ion_state.object.at("points").array[0].object.at("result").object.at("properties").object.at("enthalpy_J").number/1000;
  std::wostringstream ion_enthalpy;ion_enthalpy.imbue(std::locale::classic());ion_enthalpy<<std::setprecision(17)<<ion_h;
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,1,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  const auto ion_enthalpy_text=ion_enthalpy.str();set_control(win,2206,ion_enthalpy_text.c_str());set_control(win,2207,L"3500");set_control(win,2208,L"4500");
  calculate_state_and_wait(win);
  const auto ion_hp=parse(diagnostic_utf8(read_control(win,2216)));
  const auto& ion_hp_tp=ion_hp.object.at("points").array[0].object.at("result").object.at("tp_result").object;
  require(ion_hp.object.at("status").text=="complete" && ion_hp_tp.at("ionized").type=='t' && std::abs(ion_hp_tp.at("temperature_K").number-4000)<0.01,"GUI ionized HP failed");
  SendMessageW(GetDlgItem(win,2204),CB_SETCURSEL,0,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2204,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,2204)));
  SendMessageW(ions,BM_CLICK,0,0);set_control(win,2206,L"3000");set_control(win,2209,L"H2,O2,H,O,OH,H2O");
  std::cerr << "GUI E2E: DOS series\n";
  SendMessageW(GetDlgItem(win,2202),BM_CLICK,0,0);
  std::cerr << "GUI E2E: DOS radio selected\n";
  set_control(win,2209,L"");
  set_control(win,2210,L"<Noion>P=.1,T=1300,(100%K68.1Na31.9);");
  calculate_state_and_wait(win);
  const auto alkali_gui=parse(diagnostic_utf8(read_control(win,2216)));
  require(alkali_gui.object.at("status").text=="complete","GUI alkali TP failed");
  bool has_kna=false;for(const auto& item:alkali_gui.object.at("points").array[0].object.at("candidates").array)has_kna|=item.text=="KNa";
  require(has_kna,"GUI auto alkali candidate KNa missing");
  set_control(win,2209,L"H2,O2,H,O,OH,H2O");
  set_control(win,2210,L"<Noion><Step> P=0.1,T=4000,-500,3000,[H]=2,[O]=1;");
  std::cerr << "GUI E2E: DOS input set\n";
  calculate_state_and_wait(win);state_json=read_control(win,2216);
  std::cerr << "GUI E2E: DOS calculation returned\n";
  const auto p4000=state_json.find(L"\"temperature_K\":4000"), p3500=state_json.find(L"\"temperature_K\":3500"), p3000=state_json.find(L"\"temperature_K\":3000");
  require(p4000!=std::wstring::npos && p3500>p4000 && p3500!=std::wstring::npos && p3000>p3500 && p3000!=std::wstring::npos,"descending DOS series order missing");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  require(read_control(win,2216).find(L"\u0421\u041e\u0421\u0422\u0410\u0412")!=std::wstring::npos,"DOS readable report missing");
  grid_screenshot(win,L"astra-state-success.bmp");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  set_control(win,2209,L"");set_control(win,2207,L"2500");set_control(win,2208,L"4000");
  set_control(win,2210,L"<Noion>P=.1,I=3712.332296855015,[Zr]=.1,[O]=2;");
  calculate_state_and_wait(win);
  const auto segmented_gui=parse(diagnostic_utf8(read_control(win,2216)));
  require(segmented_gui.object.at("status").text=="partial" && segmented_gui.object.at("segment_analysis").object.at("roots").number>=1,"GUI segment analysis missing local result");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  require(read_control(win,2216).find(L"\u041b\u043e\u043a\u0430\u043b\u044c\u043d\u043e\u0435 \u0440\u0435\u0448\u0435\u043d\u0438\u0435")!=std::wstring::npos,"GUI segment readable result missing");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  set_control(win,2207,L"4000");set_control(win,2208,L"8000");
  set_control(win,2210,L"<Noion>P=.1,S=10.939052629320981,[Zr]=.1,[O]=2;");
  calculate_state_and_wait(win);
  const auto segmented_ps=parse(diagnostic_utf8(read_control(win,2216)));
  require(segmented_ps.object.at("status").text=="partial" && segmented_ps.object.at("segment_analysis").object.at("roots").number>=1 && segmented_ps.object.at("segment_analysis").object.at("points").array[0].object.at("mode").text=="ps","GUI PS segment missing");
  set_control(win,2210,L"<Noion>V=19.514290130576207,S=10.939052629320981,[Zr]=.1,[O]=2;");
  calculate_state_and_wait(win);
  const auto segmented_vs=parse(diagnostic_utf8(read_control(win,2216)));
  require(segmented_vs.object.at("status").text=="partial" && segmented_vs.object.at("segment_analysis").object.at("roots").number>=1 && segmented_vs.object.at("segment_analysis").object.at("points").array[0].object.at("mode").text=="vs","GUI VS segment missing");
  set_control(win,2207,L"2500");set_control(win,2208,L"6000");
  const auto check_recovered=[&](const wchar_t* input,const char* mode,bool fixed=false) {
    set_control(win,2210,input);calculate_state_and_wait(win);
    const auto doc=parse(diagnostic_utf8(read_control(win,2216)));
    const auto& analysis=doc.object.at("segment_analysis").object;
    require(doc.object.at("status").text=="partial" && analysis.at("unverified").type=='t',"GUI recovery did not retain partial status");
    bool found=false,skipped=false,condensed_probe=false;
    for(const auto& point:analysis.at("points").array) {
      require(point.object.at("mode").text==mode,"GUI recovery mode mismatch");
      for(const auto& segment:point.object.at("segments").array)if(segment.object.at("status").text=="root") {
        const auto& result=segment.object.at("result").object;
        if(std::abs(result.at("state").object.at("temperature_K").number-5000)<.05) {
          found=true;
          if(fixed) {
            int oxygen_rows=0;
            for(const auto& row:result.at("state").object.at("amounts").array) {
              if(row.object.at("name").text!="O2")continue;
              ++oxygen_rows;
              require(row.object.at("moles").number==0.82970002010865296,"GUI entropy root changed fixed O2 amount");
            }
            require(oxygen_rows==1,"GUI entropy root must contain fixed O2 exactly once");
          }
          for(const auto& w:result.at("warnings").array) {
            skipped|=w.text.find("Skipped")!=std::string::npos;
            condensed_probe|=w.text.find("pure condensed phases")!=std::string::npos;
          }
        }
      }
    }
    require(found && !skipped && condensed_probe,"GUI entropy root or phase probe diagnostics incorrect");
    SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
    const auto text=read_control(win,2216);
    require(text.find(L"pure condensed phases")!=std::wstring::npos && text.find(L"Skipped")==std::wstring::npos,"GUI text misreports condensed entropy probes");
    SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  };
  check_recovered(L"<Noion>P=.1,S=10.939052629320981,[Zr]=.1,[O]=2;","ps");
  check_recovered(L"<Noion>V=19.514290130576207,S=10.939052629320981,[Zr]=.1,[O]=2;","vs");
  // Hold oxygen at its 5000 K equilibrium amount while condensed phases equilibrate.
  check_recovered(L"<Noion>P=.1,S=10.939052629320981,[Zr]=.1,[O]=2,FIX=O2-0.82970002010865296;","ps",true);
  check_recovered(L"<Noion>V=19.514290130576207,S=10.939052629320981,[Zr]=.1,[O]=2,FIX=O2-0.82970002010865296;","vs",true);
  set_control(win,2207,L"1000");set_control(win,2208,L"4000");
  set_control(win,2209,L"H2O");
  set_control(win,2210,L"<Noion<List>P=.1,T=180,200,220,[H]=2,[O]=1;");
  calculate_state_and_wait(win);
  const auto dos_partial=read_control(win,2216);
  require(dos_partial.find(L"\"status\":\"partial\"")!=std::wstring::npos && dos_partial.find(L"\"status\":\"error\"")!=std::wstring::npos &&
          dos_partial.find(L"\"status\":\"ok\"")!=std::wstring::npos,"partial DOS nodes not shown");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  require(read_control(win,2216).find(L"\u041e\u0428\u0418\u0411\u041a\u0410")!=std::wstring::npos,"partial report hides failed node");
  grid_screenshot(win,L"astra-state-partial.bmp");
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  set_control(win,2209,L"He");
  // Open a new water job after a different job's manual product selection.
  const auto dir=gui_sandbox->path();
  const auto stem=L"ethermo-dos-\u0442\u0435\u0441\u0442-"+std::to_wstring(GetCurrentProcessId());
  const auto utf8_path=dir/(stem+L".INP"), cp866_path=dir/(stem+L"-EXAMPLE");
  const auto astra_report_path=dir/(stem+L".RES");
  const auto text_dir=dir/L"text-save",json_dir=dir/L"json-save";
  gui_sandbox->create_directory(text_dir);gui_sandbox->create_directory(json_dir);
  const auto text_path=text_dir/(stem+L"-report.txt"), json_path=json_dir/(stem+L"-report.json"), locked_path=dir/(stem+L"-locked.txt");
  for(const auto& path:{utf8_path,cp866_path,locked_path,astra_report_path}) gui_sandbox->reserve_file(path);
  auto write_file=[](const std::filesystem::path& path,const std::string& value){std::ofstream f(path,std::ios::binary);f.write(value.data(),static_cast<std::streamsize>(value.size()));require(bool(f),"fixture write failed");};
  auto read_file=[](const std::filesystem::path& path){std::ifstream f(path,std::ios::binary);return std::string(std::istreambuf_iterator<char>(f),{});};
  write_file(utf8_path,"<Noion> VAR=\xD0\xA2\xD0\xB5\xD1\x81\xD1\x82, P=.1,T=3000,[H]=2,[O]=1;");
  write_file(cp866_path,"<Noion> VAR=\x92\xA5\xE1\xE2, P=.1,T=3000,[H]=2,[O]=1;");
  write_file(astra_report_path,"---- \x88\xE1\xE5\xAE\xA4\xAD\xEB\xA5 \xA4\xA0\xAD\xAD\xEB\xA5 ----\r\n<Noion> VAR=\x92\xA5\xE1\xE2, P=.1,T=3000,[H]=2,[O]=1;\r\nOLD-RESULT\r\n");
  const wchar_t* auto_encoding=L"\u0410\u0432\u0442\u043e";
  require(read_control(win,2211)==auto_encoding,"automatic DOS encoding must be selected by default");
  auto load_fixture=[&](const std::filesystem::path& path,const wchar_t* mode=nullptr,bool valid=true,bool report=false,bool after_eof=false) {
    if(mode) {
      HWND combo=GetDlgItem(win,2211);
      const auto item=SendMessageW(combo,CB_FINDSTRINGEXACT,static_cast<WPARAM>(-1),reinterpret_cast<LPARAM>(mode));
      require(item!=CB_ERR && SendMessageW(combo,CB_SETCURSEL,item,0)==item,"requested DOS encoding missing");
    }
    set_control(win,2217,L"pending DOS load");
    GUI_POST(GetDlgItem(win,2212),BM_CLICK,0,0);HWND dlg=await_dialog(pi.dwProcessId,"DOS file open");
    HWND edit=nullptr;const auto open_until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
    while(!edit&&std::chrono::steady_clock::now()<open_until){EnumChildWindows(dlg,find_open_filename,reinterpret_cast<LPARAM>(&edit));SwitchToThread();}
    require(read_control(dlg,cmb1)==L"\u0412\u0441\u0435 \u0444\u0430\u0439\u043b\u044b (*.*)","DOS file dialog must initially show all files");
    require(edit && SendMessageW(edit,WM_SETTEXT,0,reinterpret_cast<LPARAM>(path.c_str())),"DOS open filename missing");
    GUI_POST(dlg,WM_COMMAND,IDOK,0);await_dialog_closed(dlg,"DOS input open dialog");
    if(valid) {
      if(after_eof) await_control_text(win,2217,L"\u0417\u0430\u0434\u0430\u043d\u0438\u0435 \u0437\u0430\u0433\u0440\u0443\u0436\u0435\u043d\u043e. \u0414\u0430\u043d\u043d\u044b\u0435 \u043f\u043e\u0441\u043b\u0435 Ctrl+Z \u043f\u0440\u043e\u043f\u0443\u0449\u0435\u043d\u044b.");
      else
      await_control_text(win,2217,report?L"\u0418\u0441\u0445\u043e\u0434\u043d\u044b\u0435 \u0434\u0430\u043d\u043d\u044b\u0435 \u0438\u0437\u0432\u043b\u0435\u0447\u0435\u043d\u044b \u0438\u0437 \u043e\u0442\u0447\u0451\u0442\u0430 ASTRA; \u043f\u0440\u043e\u0432\u0435\u0440\u044c\u0442\u0435 \u0434\u0438\u0440\u0435\u043a\u0442\u0438\u0432\u044b.":L"\u0417\u0430\u0434\u0430\u043d\u0438\u0435 \u0437\u0430\u0433\u0440\u0443\u0436\u0435\u043d\u043e");
      require(read_control(win,2210).find(L"\u0422\u0435\u0441\u0442")!=std::wstring::npos,"DOS input decoding failed");
      require(!IsWindowEnabled(GetDlgItem(win,2214)),"opening a new DOS file retained a savable result");
    } else {
      await_control_text(win,2217,L"\u041e\u0448\u0438\u0431\u043a\u0430: Invalid UTF-8 input");
    }
  };
  auto reported_encoding=[&]() {
    calculate_state_and_wait(win);
    return parse(diagnostic_utf8(read_control(win,2216))).object.at("input").object.at("encoding").text;
  };
  // Save an edited input before running it, then reopen the actual DOS bytes.
  const auto saved_job=dir/(stem+L"-EDITED.DAT");
  set_control(win,2210,L"<Noion>\r\nVAR=\u0422\u0435\u0441\u0442,P=.1,T=1250,[He]=1;");
  require(IsWindowEnabled(GetDlgItem(win,2224)),"DOS editor cannot save its input");
  require_absent(saved_job);
  GUI_POST(GetDlgItem(win,2224),BM_CLICK,0,0);
  HWND job_dialog=await_dialog(pi.dwProcessId,"DOS job save before calculation");
  set_dialog_filename(job_dialog,saved_job.wstring());
  GUI_POST(job_dialog,WM_COMMAND,IDOK,0);
  await_dialog_closed(job_dialog,"DOS job save dialog");
  await_control_text(win,2217,L"\u0417\u0430\u0434\u0430\u043d\u0438\u0435 \u0441\u043e\u0445\u0440\u0430\u043d\u0435\u043d\u043e (DOS CP866)");
  gui_sandbox->track_created_file(saved_job);
  const std::string saved_bytes="<Noion>\r\nVAR=\x92\xA5\xE1\xE2,P=.1,T=1250,[He]=1;";
  require(read_file(saved_job)==saved_bytes,"DOS job export changed its CP866 text or line endings");
  load_fixture(saved_job);
  require(reported_encoding()=="cp866","saved DOS job did not reopen as CP866");
  require(parse(diagnostic_utf8(read_control(win,2216))).object.at("points").array.at(0)
              .object.at("result").object.at("temperature_K").number==1250,"saved job lost its conditions");
  write_file(saved_job,"<Noion>\nVAR=\x92\xA5\xE1\xE2,P=.1,T=1250,[He]=1;");
  load_fixture(saved_job);
  calculate_state_and_wait(win);
  const auto lf_source=parse(diagnostic_utf8(read_control(win,2216))).object.at("input").object.at("source_text").text;
  require(lf_source==u8"<Noion>\nVAR=\u0422\u0435\u0441\u0442,P=.1,T=1250,[He]=1;","GUI calculated its CRLF display copy of an LF file");
  set_control(win,2210,L"<Noion>P=.1,T=1250,[He]=1; \u2603");
  SendMessageW(GetDlgItem(win,2224),BM_CLICK,0,0);
  require(read_control(win,2217).find(L"CP866")!=std::wstring::npos,"unrepresentable input was not reported");
  const auto multi_path=dir/(stem+L"-variants.RES");
  gui_sandbox->reserve_file(multi_path);
  const std::string source_title=u8"\u0418\u0441\u0445\u043e\u0434\u043d\u044b\u0435 \u0434\u0430\u043d\u043d\u044b\u0435\n";
  write_file(multi_path,source_title+"<Noion>P=.1,T=1000,[He]=1;\n"+
                        source_title+"<Noion>P=.1,T=1500,[He]=1;\n");
  GUI_POST(GetDlgItem(win,2212),BM_CLICK,0,0);
  HWND multi_dialog=await_dialog(pi.dwProcessId,"multiple DOS report inputs");
  HWND multi_filename=nullptr;
  const auto multi_until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
  while(!multi_filename && std::chrono::steady_clock::now()<multi_until) {
    EnumChildWindows(multi_dialog,find_open_filename,reinterpret_cast<LPARAM>(&multi_filename));
    if(!multi_filename) SwitchToThread();
  }
  require(multi_filename && SendMessageW(multi_filename,WM_SETTEXT,0,reinterpret_cast<LPARAM>(multi_path.c_str())),
          "multiple report filename control missing");
  GUI_POST(multi_dialog,WM_COMMAND,IDOK,0);
  await_dialog_closed(multi_dialog,"multiple DOS report inputs");
  await_control_text(win,2217,L"\u0417\u0430\u0434\u0430\u043d\u0438\u0435 1 \u0438\u0437 2. \u0412\u044b\u0431\u0435\u0440\u0438\u0442\u0435 \u0432\u0430\u0440\u0438\u0430\u043d\u0442 \u043e\u0442\u0447\u0451\u0442\u0430 \u0438 \u043f\u0440\u043e\u0432\u0435\u0440\u044c\u0442\u0435 \u0443\u0441\u043b\u043e\u0432\u0438\u044f.");
  HWND selector=GetDlgItem(win,2225);
  require(selector && IsWindowEnabled(selector) && SendMessageW(selector,CB_GETCOUNT,0,0)==2 &&
          SendMessageW(selector,CB_GETCURSEL,0,0)==0,"report input selector did not load");
  calculate_state_and_wait(win);
  const auto first_variant=parse(diagnostic_utf8(read_control(win,2216)));
  require(first_variant.object.at("input").object.at("report_input_index").number==1 &&
          first_variant.object.at("points").array.at(0).object.at("result").object.at("temperature_K").number==1000,
          "first report variant did not calculate its own input");
  set_control(win,2209,L"He");
  SendMessageW(selector,CB_SETCURSEL,1,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(2225,CBN_SELCHANGE),reinterpret_cast<LPARAM>(selector));
  require(read_control(win,2209).empty() && read_control(win,2216).empty() && !IsWindowEnabled(GetDlgItem(win,2214)),
          "report variant switch retained previous output or manual products");
  calculate_state_and_wait(win);
  const auto second_variant=parse(diagnostic_utf8(read_control(win,2216)));
  require(second_variant.object.at("input").object.at("report_input_index").number==2 &&
          second_variant.object.at("input").object.at("report_input_count").number==2 &&
          second_variant.object.at("points").array.at(0).object.at("result").object.at("temperature_K").number==1500,
          "second report variant or its provenance is incorrect");
  HWND variant_editor=GetDlgItem(win,2210);
  SendMessageW(variant_editor,EM_SETSEL,static_cast<WPARAM>(-1),static_cast<LPARAM>(-1));
  SendMessageW(variant_editor,EM_REPLACESEL,TRUE,reinterpret_cast<LPARAM>(L" "));
  calculate_state_and_wait(win);
  require(parse(diagnostic_utf8(read_control(win,2216))).object.at("input").object.count("report_input_index")==0 &&
          SendMessageW(selector,CB_GETCURSEL,0,0)==CB_ERR,"edited input retained report selection provenance");
  load_fixture(cp866_path);
  require(!IsWindowEnabled(selector),"single file retained the multiple report selector");
  require(reported_encoding()=="cp866","automatic DOS decoding lost CP866 provenance");
  const auto automatic_water=parse(diagnostic_utf8(read_control(win,2216)));
  const auto& water_point=automatic_water.object.at("points").array.at(0).object;
  require(read_control(win,2209).empty() && water_point.at("status").text=="ok" &&
          water_point.at("candidates").array.size()>1,"file dialog carried manual helium into the new water job");
  set_control(win,2209,L"H2O");
  calculate_state_and_wait(win);
  const auto retained_job=read_control(win,2210);
  const auto retained_report=read_control(win,2216);
  require(!retained_report.empty() && IsWindowEnabled(GetDlgItem(win,2214)),"manual water calculation unavailable before opening a file");
  auto require_retained_job=[&] {
    require(read_control(win,2210)==retained_job && read_control(win,2209)==L"H2O" &&
            read_control(win,2216)==retained_report && IsWindowEnabled(GetDlgItem(win,2214)),
            "unsuccessful file open changed the job, manual products or savable result");
  };
  GUI_POST(GetDlgItem(win,2212),BM_CLICK,0,0);
  HWND cancelled_open=await_dialog(pi.dwProcessId,"DOS file open before cancel");
  GUI_POST(cancelled_open,WM_COMMAND,IDCANCEL,0);await_dialog_closed(cancelled_open,"DOS input open cancelled");
  await_control_text(win,2217,L"\u041e\u0442\u043a\u0440\u044b\u0442\u0438\u0435 \u043e\u0442\u043c\u0435\u043d\u0435\u043d\u043e");
  require_retained_job();
  load_fixture(cp866_path,L"UTF-8",false);
  require_retained_job();
  require(reported_encoding()=="cp866","failed DOS load replaced the previous input encoding");
  const auto original_cp866=read_file(cp866_path);
  write_file(cp866_path,original_cp866+"\x1a" "<Noion>P=.2,T=1500,[He]=1;");
  load_fixture(cp866_path,auto_encoding,true,false,true);
  require(read_control(win,2210).find(L"[He]")==std::wstring::npos,"DOS EOF tail reached the job editor");
  set_control(win,2209,L"H2O");
  require(reported_encoding()=="cp866" && read_control(win,2216).find(L"Ctrl+Z")!=std::wstring::npos,
          "editing product selection lost file EOF provenance");
  HWND eof_edit=GetDlgItem(win,2210);
  SendMessageW(eof_edit,EM_SETSEL,static_cast<WPARAM>(-1),static_cast<LPARAM>(-1));
  SendMessageW(eof_edit,EM_REPLACESEL,TRUE,reinterpret_cast<LPARAM>(L" "));
  require(reported_encoding()=="utf8" && read_control(win,2216).find(L"Ctrl+Z")==std::wstring::npos,
          "manually edited DOS text retained the old file EOF warning");
  write_file(cp866_path,original_cp866);
  load_fixture(utf8_path,L"UTF-8");
  load_fixture(utf8_path,auto_encoding);
  require(reported_encoding()=="utf8","automatic DOS decoding lost UTF-8 provenance");
  SendMessageW(GetDlgItem(win,2218),BM_CLICK,0,0);
  load_fixture(astra_report_path,nullptr,true,true);
  require(read_control(win,2210).find(L"OLD-RESULT")==std::wstring::npos,"ASTRA report tail not excluded");
  calculate_state_and_wait(win);
  require(read_control(win,2216).find(L"previous calculated results were not imported")!=std::wstring::npos,"ASTRA import provenance missing");
  constexpr char thermo_report_bytes[] =
    "\xDA\xC4 \x88\xE1\xE5\xAE\xA4\xAD\xEB\xA5 \xA4\xA0\xAD\xAD\xEB\xA5 \xC4\xBF\r\n"
    "<Noion<Inbibl> VAR=\x92\xA5\xE1\xE2, P=.1,T=900,1050,[He]=1;\r\n"
    "\xC0\xC4\xC4\xC4\xD9\r\n"
    "    He,300,1000,40,5,0,0,0,0,0,0;\r\n"
    "    He,1000,2000,44,6,0,0,0,0,0,0;\r\n"
    "    ENDEND\r\nOLD-RESULT\r\n      P=\0.1          T=900          V=.188\r\n";
  write_file(astra_report_path, std::string(thermo_report_bytes, sizeof(thermo_report_bytes) - 1));
  set_control(win,2209,L"");
  load_fixture(astra_report_path,nullptr,true,true);
  const auto extracted_job=read_control(win,2210);
  require(extracted_job.find(L"ENDEND")!=std::wstring::npos && extracted_job.find(L"OLD-RESULT")==std::wstring::npos,
          "GUI did not isolate the complete ASTRA database");
  calculate_state_and_wait(win);
  const auto decoded_thermo_report=parse(diagnostic_utf8(read_control(win,2216)));
  const auto& imported_points=decoded_thermo_report.object.at("points").array;
  require(decoded_thermo_report.object.at("input").object.at("encoding").text=="cp866" && imported_points.size()==2 &&
          imported_points[0].object.at("astra_intervals").array.at(0).object.at("active").type=='t' &&
          imported_points[1].object.at("astra_intervals").array.at(1).object.at("active").type=='t',
          "GUI did not recalculate both temperatures from the imported records");
  std::cerr << "GUI E2E: ASTRA thermodata report reopened and recalculated\n";
  HWND imported_edit=GetDlgItem(win,2210);
  SendMessageW(imported_edit,EM_SETSEL,extracted_job.size(),static_cast<LPARAM>(extracted_job.size()));
  SendMessageW(imported_edit,EM_REPLACESEL,TRUE,reinterpret_cast<LPARAM>(L" "));
  require(reported_encoding()=="utf8" && read_control(win,2216).find(L"previous calculated results were not imported")==std::wstring::npos,
          "editing the decoded DOS job retained file import provenance");
  set_control(win,2207,L"1000");
  set_control(win,2208,L"4000");
  for (bool supplement : {false,true}) {
    // The same target distinguishes a private neutral table from a
    // replacement with a different helium heat capacity.
    set_control(win,2210,supplement ?
      L"<Noion<Incomp>P=.1,I=3000,(20%He),(80%Ar);\r\nHe,200,6000,45,7,0,0,0,0,0,0;\r\nAr,200,6000,50,5,0,0,0,0,0,0;\r\nEND" :
      L"<Inbibl>P=.1,I=3000,(20%He),(80%Ar);\r\nHe,200,6000,45,5,0,0,0,0,0,0;\r\nAr,200,6000,50,5,0,0,0,0,0,0;\r\nENDEND");
    calculate_state_and_wait(win);
    const auto doc=parse(diagnostic_utf8(read_control(win,2216)));
    const auto& pt=doc.object.at("points").array.at(0).object;
    const auto& rows=pt.at(supplement?"astra_overlays":"astra_intervals").array;
    require(doc.object.at("status").text=="partial" && pt.at("status").text=="ok" &&
            rows.size()==2 && rows[0].object.at("active").type=='t' && rows[1].object.at("active").type=='t' &&
            pt.at("candidates").array.size()==2,"GUI inverse table lost its automatic products or source rows");
    const auto& state=pt.at("result").object.at("tp_result").object;
    require(std::abs(state.at("temperature_K").number-(supplement ? 1593.71 : 2048.80))<.02,
            "GUI did not use the requested helium coefficient in P,I");
  }
  std::cerr << "GUI E2E: inverse Inbibl and Incomp temperatures verified\n";
  set_control(win,2209,L"H2,O2,H,O,OH,H2O");
  SendMessageW(GetDlgItem(win,2218),BM_CLICK,0,0);load_fixture(cp866_path,L"CP866");
  calculate_state_and_wait(win);
  const auto exact_json=read_control(win,2216);
  require(exact_json.find(L"\"encoding\":\"cp866\"")!=std::wstring::npos,"loaded CP866 provenance missing");
  auto save_fixture=[&](const std::filesystem::path& path,bool overwrite,const std::filesystem::path& dialog_path={}) {
    set_control(win,2217,L"pending report save");
    if(!overwrite) require_absent(path);
    GUI_POST(GetDlgItem(win,2214),BM_CLICK,0,0);HWND dlg=await_dialog(pi.dwProcessId,overwrite ? "DOS locked-target save open" : path.extension()==L".json" ? "DOS JSON save open" : "DOS text save open");
    set_dialog_filename(dlg,(dialog_path.empty()?path:dialog_path).wstring());GUI_POST(dlg,WM_COMMAND,IDOK,0);
    if(overwrite) {HWND confirm=await_dialog(pi.dwProcessId,"DOS locked-target confirmation open",dlg);DWORD thread=GetWindowThreadProcessId(confirm,nullptr);
      GUITHREADINFO gi{sizeof(GUITHREADINFO)};require(GetGUIThreadInfo(thread,&gi)&&gi.hwndFocus,"overwrite focus missing");
      GUI_POST(gi.hwndFocus,WM_KEYDOWN,VK_LEFT,0);GUI_POST(gi.hwndFocus,WM_KEYUP,VK_LEFT,0);
      GUI_POST(gi.hwndFocus,WM_KEYDOWN,VK_RETURN,0);GUI_POST(gi.hwndFocus,WM_KEYUP,VK_RETURN,0);await_dialog_closed(confirm,"DOS locked-target overwrite confirmation");}
    await_dialog_closed(dlg,overwrite ? "DOS locked-target save dialog" : path.extension()==L".json" ? "DOS JSON save dialog" : "DOS text save dialog");
  };
  save_fixture(json_path,false);await_control_text(win,2217,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
  gui_sandbox->track_created_file(json_path);
  require(read_file(json_path)==diagnostic_utf8(exact_json),"JSON saved bytes differ from displayed output");
  {
    // Let the dialog choose its normal spelling. Use extended paths separately
    // for the test's own setup, byte comparison and bounded sandbox cleanup.
    const auto parent=std::filesystem::absolute(dir).native();
    const std::wstring prefix=LR"(\\?\)";
    const auto extended=parent.rfind(prefix,0)==0 ? parent :
        parent.rfind(LR"(\\)",0)==0 ? prefix+L"UNC\\"+parent.substr(2) : prefix+parent;
    TestSandbox deep(extended);
    auto display_dir=dir/deep.path().filename();
    auto io_dir=deep.path();
    while(display_dir.native().size()<300) {
      const std::wstring component=L"\u041e\u0442\u0447\u0451\u0442-" + std::wstring(35,L'\u0410');
      display_dir/=component;
      io_dir/=component;
      deep.create_directory(io_dir);
    }
    const auto display_file=display_dir/L"report.json", io_file=io_dir/L"report.json";
    save_fixture(io_file,false,display_file);
    const wchar_t* saved=L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)";
    await_control_text(win,2217,saved);
    deep.track_created_file(io_file);
    require(read_file(io_file)==diagnostic_utf8(exact_json),"first long-path save returned different JSON");
    write_file(io_file,"old report");
    save_fixture(io_file,true,display_file);
    await_control_text(win,2217,saved);
    require(read_file(io_file)==diagnostic_utf8(exact_json),"overwrite lost the long report name or contents");
  }
  SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);const auto readable_report=read_control(win,2216);
  save_fixture(text_path,false);await_control_text(win,2217,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
  gui_sandbox->track_created_file(text_path);
  std::wstring report_lf;for(size_t i=0;i<readable_report.size();++i){if(readable_report[i]==L'\r' && i+1<readable_report.size() && readable_report[i+1]==L'\n')continue;report_lf+=readable_report[i];}
  require(read_file(text_path)==diagnostic_utf8(report_lf),"UTF-8 saved bytes differ from complete displayed report");
  write_file(locked_path,"original report");HANDLE lock=CreateFileW(locked_path.c_str(),GENERIC_READ,FILE_SHARE_READ,nullptr,OPEN_EXISTING,0,nullptr);
  require(lock!=INVALID_HANDLE_VALUE,"lock existing report failed");save_fixture(locked_path,true);
  const auto deadline=std::chrono::steady_clock::now()+std::chrono::seconds(10);
  while(std::chrono::steady_clock::now()<deadline && read_control(win,2217).find(L"\u041e\u0448\u0438\u0431\u043a\u0430 \u0437\u0430\u043f\u0438\u0441\u0438")==std::wstring::npos)SwitchToThread();
  require(read_control(win,2217).find(L"\u041e\u0448\u0438\u0431\u043a\u0430 \u0437\u0430\u043f\u0438\u0441\u0438")!=std::wstring::npos,"locked save did not report error");
  require(read_file(locked_path)=="original report" && read_control(win,2216)==readable_report && IsWindowEnabled(GetDlgItem(win,2214)),"failed save lost existing file or report");
  CloseHandle(lock);
  {
    // Two DOS List axes form a Cartesian product; a failed temperature must
    // not hide either coordinate or discard the other successful points.
    set_control(win,2209,L"N2");
    set_control(win,2210,L"<Noion<List>P=.1,.2,T=180,300,(100%N2);");
    calculate_state_and_wait(win);
    const auto text=read_control(win,2216);
    require(IsWindowEnabled(GetDlgItem(win,2214)),"partial 2D DOS result cannot be saved");
    require(read_control(win,2217).find(L"\u043d\u0435\u043f\u043e\u043b\u043d\u044b\u0439")!=std::wstring::npos,"partial 2D DOS status missing");
    const std::vector<std::wstring> headings={
      L"\u0422\u043e\u0447\u043a\u0430 1  P = 0.1 \u041c\u041f\u0430  T = 180 K",L"\u0422\u043e\u0447\u043a\u0430 2  P = 0.1 \u041c\u041f\u0430  T = 300 K",
      L"\u0422\u043e\u0447\u043a\u0430 3  P = 0.2 \u041c\u041f\u0430  T = 180 K",L"\u0422\u043e\u0447\u043a\u0430 4  P = 0.2 \u041c\u041f\u0430  T = 300 K"};
    std::vector<size_t> positions;
    for(const auto& heading:headings) {
      const auto pos=text.find(heading);require(pos!=std::wstring::npos,"2D DOS report lost coordinate");
      if(!positions.empty())require(pos>positions.back(),"2D DOS report point order changed");
      positions.push_back(pos);
    }
    const auto error=L"\u041e\u0428\u0418\u0411\u041a\u0410:";
    const auto first_error=text.find(error,positions[0]),second_error=text.find(error,positions[2]);
    require(first_error>positions[0] && first_error<positions[1] && second_error>positions[2] && second_error<positions[3],"2D DOS report hid failed points");
    const auto grid_text_path=text_dir/(stem+L"-grid.txt"),grid_json_path=json_dir/(stem+L"-grid.json");
    save_fixture(grid_text_path,false);await_control_text(win,2217,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
    gui_sandbox->track_created_file(grid_text_path);
    std::wstring text_lf;for(size_t i=0;i<text.size();++i){if(text[i]==L'\r' && i+1<text.size() && text[i+1]==L'\n')continue;text_lf+=text[i];}
    require(read_file(grid_text_path)==diagnostic_utf8(text_lf),"saved 2D DOS report differs from display");
    SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
    const auto raw=read_control(win,2216);const auto job=parse(diagnostic_utf8(raw));
    require(job.object.at("status").text=="partial","2D DOS JSON status wrong");
    const auto& points=job.object.at("points").array;
    require(points.size()==4,"2D DOS JSON lost points");
    for(size_t i=0;i<points.size();++i) {
      const auto& point=points[i].object;const auto& coords=point.at("parameters").object;
      require(point.at("index").number==static_cast<double>(i) && point.at("parameter").type=='n' && point.at("value").type=='n',"2D DOS JSON point metadata wrong");
      require(coords.size()==2 && coords.at("P").number==(i<2?.1:.2) && coords.at("T").number==(i%2?300:180),"2D DOS JSON coordinates wrong");
      if(i%2==0) require(point.at("status").text=="error" && !point.at("error").text.empty() && point.find("result")==point.end(),"2D DOS JSON failed point wrong");
      else {
        require(point.at("status").text=="ok" && point.find("error")==point.end(),"2D DOS JSON successful point wrong");
        const auto& result=point.at("result").object;
        require(result.at("temperature_K").number==300 && std::abs(result.at("pressure_Pa").number-(i<2?100000:200000))<1e-6,"2D DOS JSON result coordinates wrong");
      }
    }
    save_fixture(grid_json_path,false);await_control_text(win,2217,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
    gui_sandbox->track_created_file(grid_json_path);
    require(read_file(grid_json_path)==diagnostic_utf8(raw) && comparable(parse(read_file(grid_json_path)),job),"saved 2D DOS JSON differs from display");
    SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
  }
  {
    // A failed composition must remain visible and savable beside a valid one.
    set_control(win,2209,L"N2,O2");
    set_control(win,2210,L"<Noion>P=.1,T=2000,(N1%N2),(N2%O2),N1=0,50,N2=0,50;");
    calculate_state_and_wait(win);
    const auto text=read_control(win,2216);
    require(IsWindowEnabled(GetDlgItem(win,2214)),"partial N series cannot be saved");
    require(read_control(win,2217).find(L"\u043d\u0435\u043f\u043e\u043b\u043d\u044b\u0439")!=std::wstring::npos,"partial N series status missing");
    const auto p1=text.find(L"\u0422\u043e\u0447\u043a\u0430 1"),p2=text.find(L"\u0422\u043e\u0447\u043a\u0430 2");
    const auto nzero=text.find(L"N1 = 0 N2 = 0",p1),nhalf=text.find(L"N1 = 50 N2 = 50",p2);
    const auto err=text.find(L"\u041e\u0428\u0418\u0411\u041a\u0410:",p1);
    require(p1!=std::wstring::npos && p2!=std::wstring::npos && p1<p2 && nzero>p1 && nzero<p2 && nhalf>p2 && nhalf!=std::wstring::npos && err>p1 && err<p2,"partial N report coordinates or error missing");
    const auto n_text_path=text_dir/(stem+L"-composition.txt"),n_json_path=json_dir/(stem+L"-composition.json");
    save_fixture(n_text_path,false);await_control_text(win,2217,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
    gui_sandbox->track_created_file(n_text_path);
    std::wstring text_lf;for(size_t i=0;i<text.size();++i){if(text[i]==L'\r' && i+1<text.size() && text[i+1]==L'\n')continue;text_lf+=text[i];}
    require(read_file(n_text_path)==diagnostic_utf8(text_lf),"saved N report differs from display");
    SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
    const auto raw=read_control(win,2216);const auto job=parse(diagnostic_utf8(raw));
    require(job.object.at("status").text=="partial","N JSON partial status");
    const auto& points=job.object.at("points").array;require(points.size()==2,"N JSON point count");
    for(size_t i=0;i<points.size();++i) {
      const auto& point=points[i].object;const auto& composition=point.at("composition").object;const auto& vars=composition.at("variables").object;
      require(point.at("index").number==static_cast<double>(i) && vars.at("N1").number==(i?50:0) && vars.at("N2").number==(i?50:0),"N JSON variable coordinates");
      require(point.at("status").text==(i?"ok":"error"),"N JSON point status");
      if(!i)require(point.at("error").text.size()>0 && point.find("result")==point.end() && composition.at("element_moles").type=='n',"N JSON failed point");
      else {
        require(point.find("error")==point.end() && composition.at("percentage_sum").number==100 && composition.at("element_moles").type=='o',"N JSON valid mixture");
        const auto& components=composition.at("components").array;
        require(components.size()==2 && components[0].object.at("normalized_percent").number==50 && components[1].object.at("normalized_percent").number==50,"N JSON normalized composition");
        const auto& result=point.at("result").object;
        require(result.at("temperature_K").number==2000 && result.at("pressure_Pa").number==100000,"N JSON calculated state");
      }
    }
    save_fixture(n_json_path,false);await_control_text(win,2217,L"\u0420\u0435\u0437\u0443\u043b\u044c\u0442\u0430\u0442 \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d (UTF-8)");
    gui_sandbox->track_created_file(n_json_path);
    require(read_file(n_json_path)==diagnostic_utf8(raw) && comparable(parse(read_file(n_json_path)),job),"saved N JSON differs from display");
    SendMessageW(GetDlgItem(win,2215),BM_CLICK,0,0);
    require(read_control(win,2216)==text,"switching views changed partial N report");
    set_control(win,2210,L"<Noion>P=.1,T=2000,(N1%N2),N1=bad;");
    calculate_state_and_wait(win);
    require(!IsWindowEnabled(GetDlgItem(win,2214)) && read_control(win,2216).find(L"\u041e\u0448\u0438\u0431\u043a\u0430:")==0,"invalid N input retained prior result");
    set_control(win,2209,L"N2");set_control(win,2210,L"<Noion<List>P=.1,.2,T=180,300,(100%N2);");
    calculate_state_and_wait(win);
    require(IsWindowEnabled(GetDlgItem(win,2214)) && read_control(win,2216).find(L"\u0422\u043e\u0447\u043a\u0430 4")!=std::wstring::npos,"GUI state not restored after N series");
  }
  // Four CP866 Cyrillic code points precede the invalid decimal value. The
  // opening 'b' in "bad" is column 20 after decoding, not UTF-8 byte column 24.
  write_file(cp866_path,"<Noion> VAR=\x92\xA5\xE1\xE2,P=bad,T=300,[H]=2;");
  load_fixture(cp866_path,L"CP866");
  calculate_state_and_wait(win);
  const auto decoded_error=read_control(win,2216);
  require(decoded_error.find(L"line 1, column 20: expected decimal number")!=std::wstring::npos &&
          !IsWindowEnabled(GetDlgItem(win,2214)),"CP866 Unicode diagnostic location incorrect");
  for(const auto& path:{utf8_path,cp866_path,text_path,json_path,locked_path})std::filesystem::remove(path);
  set_control(win,2210,L"<Noion> P=0.1,T=3000,[H]=2,[O]=1;");
  calculate_state_and_wait(win);
  require(IsWindowEnabled(GetDlgItem(win,2214)),"valid DOS did not produce a savable result");
  set_control(win,2210,L"<Noion> P=bad,T=3000,[H]=2,[O]=1;");
  calculate_state_and_wait(win);
  require(read_control(win,2216).find(L"\u041e\u0448\u0438\u0431\u043a\u0430:")==0 && !IsWindowEnabled(GetDlgItem(win,2214)),"invalid DOS did not clear previous result");
  grid_screenshot(win,L"astra-state-error.bmp");
  SetWindowPos(win,nullptr,0,0,760,600,SWP_NOMOVE|SWP_NOZORDER);
  grid_screenshot(win,L"astra-state-minimum.bmp");
  SetWindowPos(win,nullptr,0,0,1280,900,SWP_NOMOVE|SWP_NOZORDER);
  grid_screenshot(win,L"astra-state-wide.bmp");
  std::cerr << "GUI E2E: advanced modes\n";
  // Keep the existing JSON regression suite on its dedicated advanced page.
  SendMessageW(tabs,WM_KEYDOWN,VK_RIGHT,0);
  require(TabCtrl_GetCurSel(tabs)==2 && IsWindowVisible(GetDlgItem(win,1001)),"advanced page did not activate");
  SendMessageW(GetDlgItem(win,2001),BM_CLICK,0,0);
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
  require(tp_current.object.count("transport")==0,"off transport changed old JSON");
  set_control(win,1006,L"");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  const auto automatic_gui=read_control(win,1005);
  auto automatic_cli=L"\""+std::wstring(argv[2])+L"\" --temperature 2500 --pressure-pa 100000 --species H2=2 --species O2=1";
  FILE* automatic_process=_wpopen(automatic_cli.c_str(),L"r"); require(automatic_process!=nullptr,"automatic CLI launch failed");
  std::string automatic_output; while(fgets(buf,sizeof buf,automatic_process)) automatic_output+=buf;
  require(_pclose(automatic_process)==0,"automatic CLI calculation failed");
  while(!automatic_output.empty()&&(automatic_output.back()=='\n'||automatic_output.back()=='\r')) automatic_output.pop_back();
  require(automatic_gui==std::wstring(automatic_output.begin(),automatic_output.end()),"automatic GUI/CLI differ");
  auto compare_transport=[&](const std::wstring& args) {
    SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
    auto shown=read_control(win,1005);
    auto command=L"\""+std::wstring(argv[2])+L"\" "+args;
    FILE* process=_wpopen(command.c_str(),L"r"); require(process!=nullptr,"transport CLI launch failed");
    std::string raw; while(fgets(buf,sizeof buf,process))raw+=buf; require(_pclose(process)==0,"transport CLI failed");
    while(!raw.empty()&&(raw.back()=='\n'||raw.back()=='\r'))raw.pop_back();
    require(shown==std::wstring(raw.begin(),raw.end()),"transport GUI/CLI differ");
    return parse(raw);
  };
  require(GetDlgItem(win,1021)!=nullptr,"transport selector missing");
  set_control(win,1001,L"300");set_control(win,1003,L"species:O2=1");set_control(win,1006,L"O2");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,1,0);
  auto oxygen=compare_transport(L"--temperature 300 --pressure-pa 100000 --species O2=1 --candidates O2 --transport strict");
  const auto& t=oxygen.object.at("transport").object;
  require(t.at("model").text=="NASA-RP-1311-dilute-gas" && t.at("pair_policy").text=="strict", "transport model/policy");
  require(t.at("temperature_K").type=='d' && t.at("gas_total_mol").type=='d',"transport numeric fields");
  require(t.at("viscosity").object.at("status").text=="ok" && t.at("viscosity").object.at("value_Pa_s").type=='d' && t.at("viscosity").object.at("reason").type=='n',"transport viscosity JSON");
  require(t.at("frozen_thermal_conductivity").object.at("value_W_m_K").type=='d' && t.at("sources").type=='a' && t.at("sources").array.size()==2 && t.at("estimated_pairs").type=='a' && t.at("warnings").type=='a',"transport sources/properties JSON");
  for(const auto& src:t.at("sources").array) { const auto& s=src.object; require(s.at("species").type=='a' && s.at("property").type=='s' && s.at("reference").type=='s' && s.at("source_url").type=='s' && s.at("license").type=='s' && s.at("revision").type=='s' && s.at("sha256").type=='s' && s.at("temperature_range_K").array.size()==2 && s.at("input_unit").type=='s',"transport source schema"); }
  set_control(win,1003,L"species:H2=1\r\nspecies:O2=1");set_control(win,1006,L"H2,O2");
  auto pair=compare_transport(L"--temperature 300 --pressure-pa 100000 --species H2=1 --species O2=1 --candidates H2,O2 --transport strict");
  const auto& sources=pair.object.at("transport").object.at("sources").array;
  require(sources.size()==5,"binary JSON source count");
  auto source_expected=[&](const std::vector<std::string>& names,const char* prop,const char* reference,const char* unit,double lo,double hi) {
    int matches=0;
    for(const auto& src:sources) {
      const auto& entry=src.object; std::vector<std::string> actual;
      for(const auto& n:entry.at("species").array) actual.push_back(n.text);
      if(actual!=names || entry.at("property").text!=prop) continue;
      ++matches;
      require(entry.size()==9 && entry.at("reference").text==reference && entry.at("input_unit").text==unit,"JSON NASA reference or units");
      require(entry.at("source_url").text=="https://raw.githubusercontent.com/nasa/cea/2f79a647e85737742fb08a127da00d1ea1d069da/data/trans.inp" && entry.at("revision").text=="2f79a647e85737742fb08a127da00d1ea1d069da" && entry.at("sha256").text=="379c514a7f7638371d8d9254a1d653cd078084a9371061aa0b45c5a5c3334d41","JSON NASA source identity");
      require(entry.at("license").text=="NASA CEA Apache-2.0; see data/LICENSE-NASA.txt and data/NOTICE-NASA.txt","JSON NASA license");
      const auto& interval=entry.at("temperature_range_K").array; require(interval.size()==2 && interval[0].number==lo && interval[1].number==hi,"JSON NASA source interval");
    }
    require(matches==1,"JSON NASA source missing or duplicate");
  };
  source_expected({"H2"},"V","ASSAEL ET AL (1986)  SVEHLA (1994)","microP",200,1000);
  source_expected({"H2"},"C","ASSAEL ET AL (1986)  SVEHLA (1994)","microW/(cm K)",200,1000);
  source_expected({"O2"},"V","BOUSHEHRI ET AL (1987)  SVEHLA (1994)","microP",200,1000);
  source_expected({"O2"},"C","BOUSHEHRI ET AL (1987)  SVEHLA (1994)","microW/(cm K)",200,1000);
  source_expected({"H2","O2"},"V_pair","SVEHLA (1994)","microP",300,1000);
  set_control(win,1001,L"250");
  for(int mode=1;mode<=2;++mode) {
    SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,mode,0);
    const wchar_t* args=mode==1?L"--temperature 250 --pressure-pa 100000 --species H2=1 --species O2=1 --candidates H2,O2 --transport strict":L"--temperature 250 --pressure-pa 100000 --species H2=1 --species O2=1 --candidates H2,O2 --transport estimate";
    auto cold=compare_transport(args); const auto& result=cold.object.at("transport").object;
    require(result.at("viscosity").object.at("status").text=="unavailable" && result.at("viscosity").object.at("reason").text.find("out_of_range")!=std::string::npos && result.at("frozen_thermal_conductivity").object.at("status").text=="unavailable" && result.at("estimated_pairs").array.empty(),"250 K out-of-range pair silently estimated");
  }
  set_control(win,1001,L"300");
  set_control(win,1003,L"species:H2O=1");set_control(win,1006,L"H2O");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,2,0);
  auto water=compare_transport(L"--temperature 300 --pressure-pa 100000 --species H2O=1 --candidates H2O --transport estimate");
  const auto& wt=water.object.at("transport").object;
  require(wt.at("pair_policy").text=="estimate" && wt.at("viscosity").object.at("status").text=="unavailable" && wt.at("viscosity").object.at("value_Pa_s").type=='n' && wt.at("viscosity").object.at("reason").type=='s',"transport unavailable JSON");
  set_control(win,1001,L"1000");set_control(win,1003,L"species:HNO3=1");set_control(win,1006,L"HNO3,H2O,N2,O2,NO,NO2");
  auto trace=compare_transport(L"--temperature 1000 --pressure-pa 100000 --species HNO3=1 --candidates HNO3,H2O,N2,O2,NO,NO2 --transport estimate");
  require(trace.object.at("transport").object.at("viscosity").object.at("reason").text.find("HNO3")!=std::string::npos,"HNO3 trace not reported");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
  set_control(win,1001,L"2500");set_control(win,1003,L"species:H2=2\r\nspecies:O2=1");set_control(win,1006,L"H2,O2,H,O,OH,H2O");
  // Exercise scroll ranges at small client size, including bottom-right controls.
  require(SetWindowPos(win,nullptr,0,0,350,250,SWP_NOMOVE|SWP_NOZORDER)!=0,"resize failed");
  SendMessageW(win,WM_VSCROLL,SB_BOTTOM,0);SendMessageW(win,WM_HSCROLL,SB_BOTTOM,0);
  RECT client{}, control{};GetClientRect(win,&client);GetWindowRect(GetDlgItem(win,1019),&control);MapWindowPoints(nullptr,win,reinterpret_cast<POINT*>(&control),2);
  if(!(control.right>0 && control.left<client.right && control.bottom>0 && control.top<client.bottom))
    std::cerr<<"GUI E2E: map rect="<<control.left<<','<<control.top<<','<<control.right<<','<<control.bottom<<" client="<<client.right<<','<<client.bottom<<" scroll="<<GetScrollPos(win,SB_HORZ)<<','<<GetScrollPos(win,SB_VERT)<<'\n';
  require(control.right>0 && control.left<client.right && control.bottom>0 && control.top<client.bottom,"map control unreachable after scrolling");
  SendMessageW(win,WM_HSCROLL,SB_TOP,0);SendMessageW(win,WM_VSCROLL,SB_TOP,0);
  bool selector_visible=false;
  for(int x=0;x<40&&!selector_visible;++x) {
    SendMessageW(win,WM_VSCROLL,SB_TOP,0);
    for(int y=0;y<40&&!selector_visible;++y) {
      GetWindowRect(GetDlgItem(win,1021),&control);MapWindowPoints(nullptr,win,reinterpret_cast<POINT*>(&control),2);
      selector_visible=control.left>=0 && control.right<=client.right && control.top>=0 && control.bottom<=client.bottom;
      SendMessageW(win,WM_VSCROLL,SB_LINEDOWN,0);
    }
    SendMessageW(win,WM_HSCROLL,SB_LINEDOWN,0);
  }
  require(selector_visible,"transport selector unreachable after scrolling");
  SendMessageW(win,WM_VSCROLL,SB_TOP,0);SendMessageW(win,WM_HSCROLL,SB_TOP,0);
  require(SetWindowPos(win,nullptr,0,0,775,720,SWP_NOMOVE|SWP_NOZORDER)!=0,"restore size failed");
  // TP-temperature series with one bad point remains visible and agrees with CLI.
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,1,0);SendMessageW(GetDlgItem(win,1014),CB_SETCURSEL,0,0);
  set_control(win,1003,L"species:H2=1");set_control(win,1006,L"H2");set_control(win,1015,L"199");set_control(win,1016,L"201");set_control(win,1017,L"3");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto partial=read_control(win,1005);require(partial.find(L"\"status\":\"partial\"")!=std::wstring::npos,"partial series not shown");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,1,0);SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  require(read_control(win,1005).find(L"Transport is not supported for series or maps")!=std::wstring::npos,"GUI series transport not rejected");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
  auto scmd=L"\""+std::wstring(argv[2])+L"\" --pressure-pa 100000 --species H2=1 --candidates H2 --series-axis tp-temperature --series-start 199 --series-end 201 --series-count 3";
  FILE* sf=_wpopen(scmd.c_str(),L"r");require(sf!=nullptr,"series CLI launch failed");std::string sout;while(fgets(buf,sizeof buf,sf))sout+=buf;require(_pclose(sf)==3,"partial series exit code");while(!sout.empty()&&(sout.back()=='\n'||sout.back()=='\r'))sout.pop_back();require(partial==std::wstring(sout.begin(),sout.end()),"series GUI/CLI differ");
  SendMessageW(GetDlgItem(win,1014),CB_SETCURSEL,1,0);set_control(win,1001,L"2500");set_control(win,1015,L"10000");set_control(win,1016,L"100000");set_control(win,1017,L"2");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto tpp=read_control(win,1005);
  auto tppcmd=L"\""+std::wstring(argv[2])+L"\" --temperature 2500 --species H2=1 --candidates H2 --series-axis tp-pressure --series-start 10000 --series-end 100000 --series-count 2";FILE* tpf=_wpopen(tppcmd.c_str(),L"r");require(tpf!=nullptr,"TP-p CLI launch");std::string tppout;while(fgets(buf,sizeof buf,tpf))tppout+=buf;require(_pclose(tpf)==0,"TP-p CLI failed");while(!tppout.empty()&&(tppout.back()=='\n'||tppout.back()=='\r'))tppout.pop_back();require(tpp==std::wstring(tppout.begin(),tppout.end()),"TP-p GUI/CLI differ");
  SendMessageW(GetDlgItem(win,1014),CB_SETCURSEL,2,0);set_control(win,1003,L"species:H2=2\r\nspecies:O2=1");set_control(win,1006,L"H2,O2,H,O,OH,H2O");set_control(win,1008,L"-1.824075255979369e-5");set_control(win,1009,L"2500");set_control(win,1010,L"3500");set_control(win,1015,L"101325");set_control(win,1016,L"110000");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto hpp=read_control(win,1005);
  auto hppcmd=L"\""+std::wstring(argv[2])+L"\" --enthalpy-j -1.824075255979369e-5 --t-min 2500 --t-max 3500 --species H2=2 --species O2=1 --candidates H2,O2,H,O,OH,H2O --series-axis hp-pressure --series-start 101325 --series-end 110000 --series-count 2";FILE* hsf=_wpopen(hppcmd.c_str(),L"r");require(hsf!=nullptr,"HP-p CLI launch");std::string hppout;while(fgets(buf,sizeof buf,hsf))hppout+=buf;require(_pclose(hsf)==0,"HP-p CLI failed");while(!hppout.empty()&&(hppout.back()=='\n'||hppout.back()=='\r'))hppout.pop_back();require(hpp==std::wstring(hppout.begin(),hppout.end()),"HP-p GUI/CLI differ");
  SendMessageW(GetDlgItem(win,1014),CB_SETCURSEL,0,0);set_control(win,1003,L"species:H2=1");set_control(win,1006,L"H2");set_control(win,1015,L"199");set_control(win,1016,L"201");
  set_control(win,1017,L"0");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto analysis_error=read_control(win,1005);require(analysis_error.find(L"Error:")==0 && analysis_error.find(L"\"points\"")==std::wstring::npos,"global series error retained result");
  // Discrete map with both endpoints and a user-defined threshold.
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,2,0);set_control(win,1001,L"1800");set_control(win,1006,L"CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)");
  set_control(win,1015,L"0");set_control(win,1016,L"1");set_control(win,1017,L"3");set_control(win,1018,L"0,0,2,0");set_control(win,1019,L"1,4,0,0");set_control(win,1020,L"0.1");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto map=read_control(win,1005);require(map.find(L"\"kind\":\"binary_phase_map\"")!=std::wstring::npos,"map missing");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,2,0);SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  require(read_control(win,1005).find(L"Transport is not supported for series or maps")!=std::wstring::npos,"GUI map transport not rejected");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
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
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,1,0);
  auto hp_transport=compare_transport(L"--pressure-pa 101325 --enthalpy-j -1.824075255979369e-5 --t-min 2500 --t-max 3500 --species H2=2 --species O2=1 --candidates H2,O2,H,O,OH,H2O --transport strict");
  require(hp_transport.object.count("tp_result") && hp_transport.object.count("transport") && hp_transport.object.at("warnings").type=='a',"HP transport or warning missing");
  hp_transport.object.erase("transport"); require(comparable(hp_transport,parse(hpout)),"transport changed HP result or warnings");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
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
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,1,0);
  auto acid_transport=compare_transport(L"--pressure-pa 1000000 --use-user-enthalpies --assume-additive-acid --t-min 1000 --t-max 3500 --mass RG-1=1 --mass HNO3_70_N2O4_30=2.5 --candidates H2,O2,H,O,OH,H2O,CO,CO2,CH4,N2,N,NO,NO2,NH3,N2O,HNO3,N2O4 --transport strict");
  require(acid_transport.object.count("mass_input") && acid_transport.object.count("transport") && acid_transport.object.at("warnings").type=='a',"transport lost mass metadata/warnings");
  acid_transport.object.erase("transport"); require(comparable(acid_transport,parse(acidout)),"transport changed acid HP metadata or warnings");
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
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
  const wchar_t* transport_bad[]={L"--pressure-pa 100000 --species H2=1 --candidates H2 --series-axis tp-temperature --series-start 300 --series-end 400 --series-count 2 --transport strict",L"--binary-map --map-a 0,0,2,0 --map-b 1,4,0,0 --map-x-start 0 --map-x-end 1 --map-count 2 --temperature 1800 --pressure-pa 100000 --candidates CH4,O2,H2 --transport estimate",L"--temperature 300 --pressure-pa 100000 --species O2=1 --candidates O2 --transport invalid"};
  for(const wchar_t* args:transport_bad) { auto cmd=L"\""+std::wstring(argv[2])+L"\" "+args+L" 2>&1"; FILE* process=_wpopen(cmd.c_str(),L"r");require(process!=nullptr,"transport negative CLI launch");std::string text;while(fgets(buf,sizeof buf,process))text+=buf;require(_pclose(process)==2 && !text.empty() && text.find("\"transport\"")==std::string::npos,"transport negative CLI accepted"); }

  auto unknowncmd=L"\""+std::wstring(argv[2])+L"\" --series-axis tp-temperature --series-start 199 --series-end 201 --series-count 3 --pressure-pa 100000 --species H2=1 --candidates unknown";
  FILE* unknownout=_wpopen(unknowncmd.c_str(),L"r");require(unknownout!=nullptr,"unknown candidate CLI launch failed");std::string unknown_stdout;while(fgets(buf,sizeof buf,unknownout))unknown_stdout+=buf;
  require(_pclose(unknownout)==2,"unknown candidate CLI must return exit 2");require(unknown_stdout.empty(),"unknown candidate wrote to stdout");
  auto unknown_diagnostic=unknowncmd+L" 2>&1";FILE* unknowndiag=_wpopen(unknown_diagnostic.c_str(),L"r");require(unknowndiag!=nullptr,"unknown diagnostic launch failed");std::string unknown_stderr;while(fgets(buf,sizeof buf,unknowndiag))unknown_stderr+=buf;
  require(_pclose(unknowndiag)==2,"unknown diagnostic exit");require(unknown_stderr.find("Unknown or unavailable species: unknown")!=std::string::npos,"unknown candidate stderr missing");
  auto failcmd=L"\""+std::wstring(argv[2])+L"\" --temperature 2500 --pressure-pa 100000 --element H=2 --element O=2 --candidates H2O";
  FILE* stdout_only=_wpopen(failcmd.c_str(),L"r"); require(stdout_only!=nullptr,"incompatible balance launch failed"); std::string unexpected_stdout; while(fgets(buf,sizeof buf,stdout_only)) unexpected_stdout+=buf;
  require(_pclose(stdout_only)==2,"incompatible balance must return exit 2"); require(unexpected_stdout.empty(),"incompatible balance wrote numeric result to stdout");
  auto capture_diagnostic=failcmd+L" 2>&1"; FILE* nf=_wpopen(capture_diagnostic.c_str(),L"r"); require(nf!=nullptr,"incompatible balance diagnostic launch failed"); std::string diagnostic; while(fgets(buf,sizeof buf,nf)) diagnostic+=buf;
  require(_pclose(nf)==2,"incompatible balance diagnostic must return exit 2"); require(diagnostic.find("Element balance failed verification")!=std::string::npos,"missing incompatible-balance diagnostic");
  require(diagnostic.find("\"species\"")==std::string::npos,"incompatible balance returned numeric result");

  // Conditional coordinate: exact GUI/CLI agreement, diagnostic schema and >64 KiB.
  auto relax_cli=[&](const std::wstring& args,int expected){
    const auto command=L"\""+std::wstring(argv[2])+L"\" "+args;
    FILE* proc=_wpopen(command.c_str(),L"r");require(proc!=nullptr,"relax CLI launch");
    std::string raw;while(fgets(buf,sizeof buf,proc))raw+=buf;require(_pclose(proc)==expected,"relax CLI exit");
    while(!raw.empty()&&(raw.back()=='\n'||raw.back()=='\r'))raw.pop_back();return raw;
  };
  SendMessageW(GetDlgItem(win,1022),CB_SETCURSEL,1,0);
  set_control(win,1001,L"2500");set_control(win,1002,L"100000");set_control(win,1023,L"0.1");
  set_control(win,1024,L"H2=0.9\r\nH=0.2");set_control(win,1025,L"H2=1\r\nH=1");set_control(win,1026,L"2");set_control(win,1027,L"1e-8");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto rraw=relax_cli(L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau 0.1 --relax-species H2=0.9 --relax-species H=0.2 --mobility H2=1 --mobility H=1 --relax-points 2 --relax-rtol 1e-8",0);
  require(read_control(win,1005)==std::wstring(rraw.begin(),rraw.end()),"relax GUI/CLI differ");
  auto robj=parse(rraw).object;require(robj.at("kind").text=="conditional_relaxation"&&robj.at("status").text=="complete"&&robj.at("warnings").array.size()>0,"relax root schema");
  auto check_chon=[&](const Json& value){require(value.type=='o'&&value.object.size()==4,"CHON object schema");for(const char* key:{"C","H","O","N"})require(value.object.at(key).type=='d',"CHON numeric type");};
  auto check_species=[&](const Json& value,bool mobility){require(value.type=='a'&&value.array.size()==2,"species array schema");for(size_t i=0;i<2;++i){const auto& species=value.array[i];require(species.type=='o'&&species.object.size()==(mobility?3:2),"species object keys");const auto& sp=species.object;require(sp.at("name").type=='s'&&sp.at("name").text==(i==0?"H2":"H")&&sp.at("amount_mol").type=='d',"species fields/types/order");if(mobility)require(sp.at("mobility").type=='d',"mobility type");}};
  check_species(robj.at("species"),true);check_chon(robj.at("element_residuals_mol"));
  require(std::abs(robj.at("species").array[0].object.at("amount_mol").number-.917188222922610)<2e-6,"NASA SciPy reference");
  auto& rd=robj.at("diagnostics").object;require(rd.at("accepted_steps").type=='d'&&rd.at("rejected_steps").type=='d'&&rd.at("reason").type=='n'&&rd.at("linear_residual").type=='d',"relax diagnostics schema");
  const auto& points=robj.at("trajectory").array;require(points.size()==2,"relax points size");
  for(size_t j=0;j<points.size();++j){const auto& pt=points[j].object;require(pt.size()==6&&pt.at("index").number==j&&pt.at("tau").type=='d'&&pt.at("status").text=="ok"&&pt.at("G_J").type=='d'&&pt.at("species").array.size()==2&&pt.at("element_residuals_mol").object.size()==4,"reached point schema");check_species(pt.at("species"),false);check_chon(pt.at("element_residuals_mol"));}
  set_control(win,1025,L"H2=0\r\nH=0");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto iraw=relax_cli(L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau 0.1 --relax-species H2=0.9 --relax-species H=0.2 --mobility H2=0 --mobility H=0 --relax-points 2 --relax-rtol 1e-8",3);
  require(read_control(win,1005)==std::wstring(iraw.begin(),iraw.end()),"incomplete GUI/CLI differ");auto incomplete=parse(iraw).object;
  require(incomplete.at("status").text=="incomplete"&&incomplete.at("diagnostics").object.at("reason").type=='s'&&incomplete.at("diagnostics").object.at("linear_residual").type=='n',"incomplete diagnostics");
  require(incomplete.at("trajectory").array[0].object.at("status").text=="ok"&&incomplete.at("trajectory").array[1].object.size()==3&&incomplete.at("trajectory").array[1].object.at("status").text=="unreached","unreached schema");
  // Zero conditional coordinate succeeds without solving singular D.
  set_control(win,1023,L"0");set_control(win,1026,L"3");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto zero_raw=relax_cli(L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau 0 --relax-species H2=0.9 --relax-species H=0.2 --mobility H2=0 --mobility H=0 --relax-points 3 --relax-rtol 1e-8",0);
  require(read_control(win,1005)==std::wstring(zero_raw.begin(),zero_raw.end()),"zero tau GUI/CLI differ");auto zero_json=parse(zero_raw).object;
  require(zero_json.at("status").text=="complete"&&zero_json.at("tau").number==0&&zero_json.at("diagnostics").object.at("reason").type=='n'&&zero_json.at("diagnostics").object.at("linear_residual").type=='n',"zero tau singular diagnostics");
  check_species(zero_json.at("species"),true);check_chon(zero_json.at("element_residuals_mol"));const auto& zero_points=zero_json.at("trajectory").array;require(zero_points.size()==3,"zero tau point count");
  for(size_t j=0;j<zero_points.size();++j){auto pt=zero_points[j].object;require(pt.size()==6&&pt.at("index").type=='d'&&pt.at("index").number==j&&pt.at("tau").type=='d'&&pt.at("tau").number==0&&pt.at("status").text=="ok"&&pt.at("G_J").type=='d',"zero tau point schema");check_species(pt.at("species"),false);check_chon(pt.at("element_residuals_mol"));auto first=zero_points[0].object;first.erase("index");pt.erase("index");Json a,b;a.type='o';a.object=std::move(pt);b.type='o';b.object=std::move(first);require(comparable(a,b),"zero tau points differ");}
  // Long stiff run reaches checkpoints then exhausts the iteration budget; JSON preserves last internal state.
  auto longraw=relax_cli(L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau 1000000 --relax-species H2=0.9 --relax-species H=0.2 --mobility H2=1 --mobility H=1 --relax-points 101 --relax-rtol 1e-8",3);auto longobj=parse(longraw).object;
  require(longobj.at("status").text=="incomplete"&&longobj.at("diagnostics").object.at("reason").type=='s',"long incomplete diagnostics");check_species(longobj.at("species"),true);check_chon(longobj.at("element_residuals_mol"));
  bool unreached=false;double last_reached=-1;unsigned ok_count=0;const auto& longpoints=longobj.at("trajectory").array;require(longpoints.size()==101,"long trajectory count");
  for(size_t j=0;j<longpoints.size();++j){const auto& pt=longpoints[j].object;require(pt.at("index").type=='d'&&pt.at("index").number==j&&pt.at("tau").type=='d'&&pt.at("status").type=='s',"long point keys");if(pt.at("status").text=="ok"){require(!unreached&&pt.size()==6&&pt.at("G_J").type=='d',"long reached schema");check_species(pt.at("species"),false);check_chon(pt.at("element_residuals_mol"));last_reached=pt.at("tau").number;++ok_count;}else{unreached=true;require(pt.at("status").text=="unreached"&&pt.size()==3,"long unreached schema");}}
  require(ok_count>1&&unreached&&longobj.at("tau").type=='d'&&longobj.at("tau").number>last_reached,"last internal state after checkpoint");
  const std::vector<std::string> big_names={"H2","O2","H2O","H","O","OH","CO","CO2","CH4","N2","N","NO","NO2","NH3","N2O","HNO3","N2O4","C2H5OH"};
  std::wstring list,large_args=L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau 0.1 --relax-points 101";
  for(const auto& n:big_names){std::wstring w(n.begin(),n.end());if(!list.empty())list+=L"\r\n";list+=w+L"=1";large_args+=L" --relax-species "+w+L"=1 --mobility "+w+L"=1e-12";}
  std::wstring mobility_list;for(const auto& n:big_names){std::wstring w(n.begin(),n.end());if(!mobility_list.empty())mobility_list+=L"\r\n";mobility_list+=w+L"=1e-12";}
  set_control(win,1023,L"0.1");set_control(win,1024,list.c_str());set_control(win,1025,mobility_list.c_str());set_control(win,1026,L"101");set_control(win,1027,L"");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto large=relax_cli(large_args,0);auto shown=read_control(win,1005);
  require(large.size()>65536&&shown==std::wstring(large.begin(),large.end()),"large GUI result truncated");auto large_json=parse(large);require(large_json.object.at("trajectory").array.size()==101&&large_json.object.at("diagnostics").object.at("linear_residual").type=='d',"large trajectory diagnostics");
  for(size_t j=0;j<101;++j){const auto& pt=large_json.object.at("trajectory").array[j].object;double expected=j==100?.1:.1*(double(j)/100);require(pt.at("status").text=="ok"&&pt.at("index").number==j&&pt.at("tau").number==expected,"large exact checkpoints");}
  set_control(win,1023,L"-1");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"Error:")==0,"relax bad input retains result");
  SendMessageW(GetDlgItem(win,1022),CB_SETCURSEL,0,0);
  set_control(win,1001,L"2500");set_control(win,1002,L"100000");set_control(win,1003,L"species:H2=2\r\nspecies:O2=1");set_control(win,1006,L"H2,O2,H,O,OH,H2O");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005)==from_cli,"TP after relaxation differs");
  const wchar_t* relax_bad[]={L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --species H2=1",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --transport strict",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --mass H2=1",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --element H=1",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --enthalpy-j 1",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --series-axis tp-temperature",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1 --binary-map",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species C(gr)=1 --mobility C(gr)=1",L"--relax --temperature 2500 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=-1",L"--relax --temperature 100 --pressure-pa 100000 --relax-tau .1 --relax-points 2 --relax-species H2=1 --mobility H2=1"};
  for(auto a:relax_bad)require(relax_cli(a,2).empty(),"invalid relax emitted JSON");

#include "tx_grid_gui.inc"
#include "catalog_gui.inc"
  std::cout<<"GUI and CLI JSON match; stale result cleared: PASS\n"; result=0;
 } catch(const std::exception& e){std::cerr<<e.what()<<'\n';}
 try { if(win) GUI_POST(win,WM_CLOSE,0,0); } catch(const std::exception& e) { std::cerr<<"GUI cleanup: "<<e.what()<<"\n"; result=1; } if(WaitForSingleObject(pi.hProcess,5000)!=WAIT_OBJECT_0) TerminateProcess(pi.hProcess,1); CloseHandle(pi.hThread); CloseHandle(pi.hProcess); return result;
}
