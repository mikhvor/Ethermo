  // Binary T–x grid: one payload drives both GUI plot and JSON.
  auto grid_cli=[&](const std::wstring& args,int expected) {
    auto command=L"\""+std::wstring(argv[2])+L"\" "+args;
    FILE* process=_wpopen(command.c_str(),L"r");require(process!=nullptr,"grid CLI launch");
    std::string raw; while(fgets(buf,sizeof buf,process))raw+=buf;
    require(_pclose(process)==expected,"grid CLI exit code");
    while(!raw.empty()&&(raw.back()=='\r'||raw.back()=='\n'))raw.pop_back();return raw;
  };
  HDC dpi_dc=GetDC(win);const int logical_dpi=GetDeviceCaps(dpi_dc,LOGPIXELSX);ReleaseDC(win,dpi_dc);
  std::cout<<"GUI test logical DPI="<<logical_dpi<<" desktop="<<GetSystemMetrics(SM_CXSCREEN)<<"x"<<GetSystemMetrics(SM_CYSCREEN)<<"; other DPI not verified\n";
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,3,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(1013,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,1013)));
  require(!IsWindowEnabled(GetDlgItem(win,1007))&&!IsWindowEnabled(GetDlgItem(win,1021))&&!IsWindowEnabled(GetDlgItem(win,1022)),"grid did not disable incompatible controls");
  require(IsWindowEnabled(GetDlgItem(win,1033)),"grid save disabled");
  SetWindowPos(win,nullptr,0,0,775,720,SWP_NOMOVE|SWP_NOZORDER);
  SendMessageW(win,WM_HSCROLL,SB_TOP,0); SendMessageW(win,WM_VSCROLL,SB_BOTTOM,0);
  for(int i=0;i<20;++i) SendMessageW(win,WM_VSCROLL,SB_LINEUP,0);
  grid_screenshot(win,L"empty.bmp");
  set_control(win,1002,L"100000");set_control(win,1006,L"CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)");
  set_control(win,1015,L"0");set_control(win,1016,L"1");set_control(win,1017,L"3");
  set_control(win,1018,L"0,0,2,0");set_control(win,1019,L"1,4,0,0");set_control(win,1020,L"0");
  set_control(win,1028,L"250");set_control(win,1029,L"350");set_control(win,1030,L"3");set_control(win,1031,L"C(gr)");
  const std::wstring grid_base=L"--binary-grid --map-a 0,0,2,0 --map-b 1,4,0,0 --map-x-start 0 --map-x-end 1 --map-count 3 --pressure-pa 100000 --phase-threshold-mol 0 --candidates CH4,O2,H2,H,O,OH,H2O,CO,CO2,C(gr)";
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  const auto partial_grid=grid_cli(grid_base+L" --grid-t-start 250 --grid-t-end 350 --grid-t-count 3",3);
  require(read_control(win,1005)==std::wstring(partial_grid.begin(),partial_grid.end()),"partial grid GUI/CLI mismatch");
  auto grid_json=parse(partial_grid);const auto& g=grid_json.object;
  require(grid_json.type=='o'&&g.size()==14,"grid root object or key count");
  require(g.at("kind").type=='s'&&g.at("kind").text=="binary_phase_grid"&&g.at("status").type=='s'&&g.at("status").text=="partial"&&g.at("basis_mol").type=='d'&&g.at("basis_mol").number==1,"grid root kind/status/basis");
  require(g.at("pressure_Pa").type=='d'&&g.at("pressure_Pa").number==100000&&g.at("phase_threshold_mol").type=='d'&&g.at("phase_threshold_mol").number==0,"grid pressure/threshold");
  auto numeric_array=[&](const char* key,const std::vector<double>& expected){const auto& a=g.at(key);require(a.type=='a'&&a.array.size()==expected.size(),"grid numeric array type/length");for(size_t n=0;n<expected.size();++n)require(a.array[n].type=='d'&&a.array[n].number==expected[n],"grid numeric array element type/value");};
  numeric_array("component_a_atom_mol",{0,0,2,0});numeric_array("component_b_atom_mol",{1,4,0,0});numeric_array("temperature_axis_K",{250,300,350});numeric_array("x_axis",{0,.5,1});
  for(const auto& item:std::vector<std::pair<std::string,std::array<double,4>>>{{"component_a_elements",{0,0,2,0}},{"component_b_elements",{1,4,0,0}}}) {
    const auto& named=g.at(item.first); require(named.type=='o' && named.object.size()==4,"grid named component schema");
    const char* names[]={"C","H","O","N"};for(size_t n=0;n<4;++n) require(named.object.at(names[n]).type=='d' && named.object.at(names[n]).number==item.second[n],"grid named component values");
  }
  const auto& candidates=g.at("candidates");const std::vector<std::string> expected_candidates={"CH4","O2","H2","H","O","OH","H2O","CO","CO2","C(gr)"};
  require(candidates.type=='a'&&candidates.array.size()==expected_candidates.size(),"grid candidates type/length");for(size_t n=0;n<expected_candidates.size();++n)require(candidates.array[n].type=='s'&&candidates.array[n].text==expected_candidates[n],"grid candidate type/value/order");
  require(g.at("thermodynamic_data").type=='o',"grid provenance object type");const auto& prov=g.at("thermodynamic_data").object;
  require(prov.size()==4&&prov.at("kind").type=='s'&&prov.at("kind").text=="NASA9_pinned"&&prov.at("revision").type=='s'&&prov.at("revision").text=="2f79a647e85737742fb08a127da00d1ea1d069da"&&prov.at("upstream_sha256").type=='s'&&prov.at("upstream_sha256").text=="fa7746572952d74e249e818a82a35c113829742fb421a308e167185528884363"&&prov.at("standard_pressure_Pa").type=='d'&&prov.at("standard_pressure_Pa").number==100000,"grid provenance");
  require(g.at("points").type=='a'&&g.at("points").array.size()==9,"grid points type/length");
  for(size_t i=0;i<9;++i) {
    const auto& node=g.at("points").array[i];require(node.type=='o',"point object type");const auto& p=node.object;bool ok=(i==0||i>=3);
    for(auto key:{"index","t_index","x_index","temperature_K","x"})require(p.at(key).type=='d',"point coordinate numeric type");
    require(p.at("index").number==i&&p.at("t_index").number==i/3&&p.at("x_index").number==i%3&&p.at("temperature_K").number==250+50*(i/3)&&p.at("x").number==0.5*(i%3),"grid index or coordinates");
    require(p.at("status").type=='s'&&p.at("status").text==(ok?"ok":"error"),"grid point status");
    require(p.at("element_moles").type=='o',"grid CHON object");const auto& atoms=p.at("element_moles").object;require(atoms.size()==4,"grid CHON key count");
    const double x=0.5*(i%3);for(const auto& expected:std::vector<std::pair<std::string,double>>{{"C",x},{"H",4*x},{"O",2*(1-x)},{"N",0}}){require(atoms.at(expected.first).type=='d'&&atoms.at(expected.first).number==expected.second,"grid CHON named numeric value");}
    if(ok) {
      require(p.size()==12&&p.at("candidates").type=='a'&&p.at("result").type=='o'&&p.at("gas_total_mol").type=='d'&&p.at("gas_total_mol").number>=0&&p.at("gas_species").type=='a'&&p.at("phases").type=='a',"ok node schema");
      require(p.at("result").object.size()==tp_current.object.size(),"TP result exact key count");for(const auto& entry:tp_current.object){require(p.at("result").object.count(entry.first)==1&&p.at("result").object.at(entry.first).type==entry.second.type,"TP result key/type");}
      require(!p.at("gas_species").array.empty()&&p.at("phases").array.size()==1,"gas and phase entries missing");
      for(const auto& gas:p.at("gas_species").array){require(gas.type=='o'&&gas.object.size()==3&&gas.object.at("name").type=='s'&&!gas.object.at("name").text.empty()&&gas.object.at("phase").type=='s'&&gas.object.at("phase").text=="gas"&&gas.object.at("amount_mol").type=='d'&&gas.object.at("amount_mol").number>=0,"gas species schema/value");}
      for(const auto& phase:p.at("phases").array){require(phase.type=='o'&&phase.object.size()==4&&phase.object.at("name").type=='s'&&phase.object.at("name").text=="C(gr)"&&phase.object.at("phase").type=='s'&&phase.object.at("phase").text=="condensed"&&phase.object.at("amount_mol").type=='d'&&phase.object.at("amount_mol").number>=0&&phase.object.at("presence").type=='s',"condensed phase schema/value");const auto& status=phase.object.at("presence").text;require(status=="present"||status=="below_threshold"||status=="excluded_zero_balance","phase presence value");}
    } else require(p.size()==9&&p.at("candidates").type=='a'&&p.at("error").type=='s'&&!p.at("error").text.empty()&&p.count("result")==0&&p.count("phases")==0&&p.count("gas_total_mol")==0,"error node schema");
  }
  grid_screenshot(win,L"partial.bmp");
  // Use queued keyboard messages through IsDialogMessage: Tab, type phase, Tab,
  // activate Save with Space, cancel by Escape, then Tab to the plot.
  HWND start_key=GetDlgItem(win,1030),phase_key=GetDlgItem(win,1031),save_key=GetDlgItem(win,1033),plot_key=GetDlgItem(win,1032);
  activate_for_keyboard(win);GUI_POST(start_key,WM_LBUTTONDOWN,MK_LBUTTON,MAKELPARAM(5,5));GUI_POST(start_key,WM_LBUTTONUP,0,MAKELPARAM(5,5));await_focus(start_key);
  std::cout<<"GUI keyboard activation verified; foreground="<<GetForegroundWindow()<<" focused_control="<<GetDlgCtrlID(start_key)<<"\n";
  queue_key(start_key,VK_TAB);await_focus(phase_key);queue_key(phase_key,VK_END);
  for(int n=0;n<5;++n)GUI_POST(phase_key,WM_CHAR,VK_BACK,0);GUI_POST(phase_key,WM_CHAR,L'H',0);GUI_POST(phase_key,WM_CHAR,L'2',0);
  await_control_text(win,1031,L"H2");await_detail_contains(win,L"not a condensed phase");
  for(int n=0;n<2;++n)GUI_POST(phase_key,WM_CHAR,VK_BACK,0);for(wchar_t c:std::wstring(L"C(gr)"))GUI_POST(phase_key,WM_CHAR,c,0);
  await_control_text(win,1031,L"C(gr)");await_detail_contains(win,L"index=0");grid_screenshot(win,L"keyboard-phase.bmp");
  queue_key(phase_key,VK_TAB);await_focus(save_key);grid_screenshot(win,L"keyboard-save.bmp");queue_key(save_key,VK_SPACE);HWND keyboard_dialog=await_dialog(pi.dwProcessId,"grid keyboard save open");
  DWORD dialog_thread=GetWindowThreadProcessId(keyboard_dialog,nullptr);GUITHREADINFO key_focus{sizeof(GUITHREADINFO)};require(GetGUIThreadInfo(dialog_thread,&key_focus)&&key_focus.hwndFocus,"Save dialog focus missing");
  queue_key(key_focus.hwndFocus,VK_ESCAPE);await_dialog_closed(keyboard_dialog,"grid keyboard save cancel");await_detail_contains(win,L"\u0421\u043e\u0445\u0440\u0430\u043d\u0435\u043d\u0438\u0435 \u043e\u0442\u043c\u0435\u043d\u0435\u043d\u043e","keyboard cancel");
  await_focus(save_key);queue_key(save_key,VK_TAB);await_focus(plot_key);queue_key(plot_key,VK_RIGHT);await_detail_contains(win,L"index=1");grid_screenshot(win,L"keyboard-plot.bmp");
  HWND plot=GetDlgItem(win,1032);require(plot!=nullptr,"grid plot missing"); RECT plotrect{};GetClientRect(plot,&plotrect);
  const int mx=85+(plotrect.right-25-85)/2,my=plotrect.bottom-50;
  SendMessageW(plot,WM_LBUTTONDOWN,MK_LBUTTON,MAKELPARAM(mx,my));
  GUITHREADINFO plot_focus{sizeof(GUITHREADINFO)};require(GetGUIThreadInfo(GetWindowThreadProcessId(plot,nullptr),&plot_focus)!=0 && plot_focus.hwndFocus==plot,"grid plot did not receive keyboard focus");
  require(read_control(win,1034).find(L"index=1")!=std::wstring::npos&&read_control(win,1034).find(L"error")!=std::wstring::npos,"mouse did not select error node");
  SendMessageW(plot,WM_KEYDOWN,VK_UP,0);require(read_control(win,1034).find(L"index=4")!=std::wstring::npos,"up arrow did not select next T");
  SendMessageW(plot,WM_KEYDOWN,VK_RIGHT,0);require(read_control(win,1034).find(L"index=5")!=std::wstring::npos,"right arrow did not select next x");
  set_control(win,1028,L"300");set_control(win,1029,L"350");set_control(win,1030,L"2");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  auto success_grid=grid_cli(grid_base+L" --grid-t-start 300 --grid-t-end 350 --grid-t-count 2",0);
  require(read_control(win,1005)==std::wstring(success_grid.begin(),success_grid.end()),"success grid GUI/CLI mismatch");grid_screenshot(win,L"success.bmp");
  set_control(win,1015,L"0.5");set_control(win,1016,L"0.5");set_control(win,1017,L"1");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  require(read_control(win,1005).find(L"\"status\":\"complete\"")!=std::wstring::npos,"single x grid failed");grid_screenshot(win,L"single-x.bmp");
  set_control(win,1017,L"3");
  set_control(win,1015,L"0.5");set_control(win,1016,L"1");set_control(win,1028,L"250");set_control(win,1029,L"250");set_control(win,1030,L"1");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"\"status\":\"failed\"")!=std::wstring::npos,"all failed grid missing");
  SendMessageW(plot,WM_KEYDOWN,VK_RIGHT,0);require(read_control(win,1034).find(L"error")!=std::wstring::npos,"all failed grid error node not selectable");grid_screenshot(win,L"failed.bmp");
  set_control(win,1031,L"H2");require(read_control(win,1034).find(L"not a condensed phase")!=std::wstring::npos,"gas phase should not draw map");
  set_control(win,1031,L"C(gr)");
  SetWindowPos(win,nullptr,0,0,420,500,SWP_NOMOVE|SWP_NOZORDER);SendMessageW(win,WM_HSCROLL,SB_BOTTOM,0);SendMessageW(win,WM_VSCROLL,SB_BOTTOM,0);
  SCROLLINFO oldscroll{sizeof(SCROLLINFO),SIF_POS};GetScrollInfo(win,SB_VERT,&oldscroll);require(oldscroll.nPos>0,"vertical offset not set");
  SetWindowPos(win,nullptr,0,0,460,500,SWP_NOMOVE|SWP_NOZORDER);SCROLLINFO resized{sizeof(SCROLLINFO),SIF_POS};GetScrollInfo(win,SB_VERT,&resized);require(resized.nPos>0,"resize lost nonzero scroll offset");
  RECT plot_in_parent{};GetWindowRect(plot,&plot_in_parent);MapWindowPoints(nullptr,win,reinterpret_cast<POINT*>(&plot_in_parent),2);
  int desired=GetScrollPos(win,SB_VERT)+plot_in_parent.top-55;
  SendMessageW(win,WM_VSCROLL,MAKEWPARAM(SB_THUMBPOSITION,desired),0);
  SendMessageW(win,WM_HSCROLL,SB_TOP,0);grid_screenshot(win,L"narrow-left.bmp");
  SendMessageW(win,WM_HSCROLL,SB_BOTTOM,0);require(GetScrollPos(win,SB_HORZ)>0,"narrow horizontal offset not set");grid_screenshot(win,L"narrow-right.bmp");
  SetWindowPos(win,nullptr,0,0,1100,900,SWP_NOMOVE|SWP_NOZORDER);SendMessageW(win,WM_HSCROLL,SB_TOP,0);SendMessageW(win,WM_VSCROLL,SB_BOTTOM,0);for(int i=0;i<15;++i)SendMessageW(win,WM_VSCROLL,SB_LINEUP,0);grid_screenshot(win,L"wide.bmp");
  // Maximal grid uses simple H2 so wall time is measured, not a worst-case bound.
  set_control(win,1006,L"H2");set_control(win,1018,L"0,2,0,0");set_control(win,1019,L"0,2,0,0");
  set_control(win,1015,L"0");set_control(win,1016,L"1");set_control(win,1017,L"16");set_control(win,1028,L"300");set_control(win,1029,L"363");set_control(win,1030,L"64");
  auto before=std::chrono::steady_clock::now();SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto after=std::chrono::steady_clock::now();
  auto max_gui=read_control(win,1005);require(max_gui.size()>65536,"max grid text unexpectedly short or truncated");
  auto max_cli=grid_cli(L"--binary-grid --map-a 0,2,0,0 --map-b 0,2,0,0 --map-x-start 0 --map-x-end 1 --map-count 16 --grid-t-start 300 --grid-t-end 363 --grid-t-count 64 --pressure-pa 100000 --phase-threshold-mol 0 --candidates H2",0);
  require(max_gui==std::wstring(max_cli.begin(),max_cli.end()),"1024-node grid GUI/CLI mismatch or truncation");require(parse(max_cli).object.at("points").array.size()==1024,"max grid count");
  std::cout<<"1024-node GUI wall ms="<<std::chrono::duration_cast<std::chrono::milliseconds>(after-before).count()<<" bytes="<<max_cli.size()<<"\n";
  // Drive the real Unicode Windows Save dialog; verify full bytes and overwrite confirmation.
  const auto grid_save_dir=gui_sandbox->path()/L"grid-save";gui_sandbox->create_directory(grid_save_dir);
  const auto native_path=grid_save_dir/(L"ethermo-grid-\u0442\u0435\u0441\u0442-"+std::to_wstring(GetCurrentProcessId())+L".json");
  auto read_saved=[&]{std::ifstream in(native_path,std::ios::binary);return std::string(std::istreambuf_iterator<char>(in),{});};
  require_absent(native_path);
  GUI_POST(GetDlgItem(win,1033),BM_CLICK,0,0);HWND dlg=await_dialog(pi.dwProcessId,"grid initial save open");set_dialog_filename(dlg,native_path.wstring());
  GUI_POST(dlg,WM_COMMAND,IDOK,0);await_dialog_closed(dlg,"grid initial save dialog");await_detail_contains(win,L"JSON \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d","initial save");
  gui_sandbox->track_created_file(native_path);
  require(read_saved()==max_cli,"native UTF8 save differs from command payload");
  {std::ofstream stale(native_path,std::ios::binary|std::ios::trunc);stale<<"stale";}
  set_control(win,1034,L"pending overwrite");
  GUI_POST(GetDlgItem(win,1033),BM_CLICK,0,0);dlg=await_dialog(pi.dwProcessId,"grid overwrite save open");set_dialog_filename(dlg,native_path.wstring());
  GUI_POST(dlg,WM_COMMAND,IDOK,0);HWND confirm=await_dialog(pi.dwProcessId,"grid overwrite confirmation open",dlg);
  grid_screenshot(confirm,L"overwrite-confirm.bmp");DWORD thread=GetWindowThreadProcessId(confirm,nullptr);GUITHREADINFO gi{sizeof(GUITHREADINFO)};require(GetGUIThreadInfo(thread,&gi)!=0 && gi.hwndFocus,"overwrite focus missing");GUI_POST(gi.hwndFocus,WM_KEYDOWN,VK_LEFT,0);GUI_POST(gi.hwndFocus,WM_KEYUP,VK_LEFT,0);GUI_POST(gi.hwndFocus,WM_KEYDOWN,VK_RETURN,0);GUI_POST(gi.hwndFocus,WM_KEYUP,VK_RETURN,0);await_dialog_closed(confirm,"grid overwrite confirmation");await_dialog_closed(dlg,"grid overwrite save dialog");await_detail_contains(win,L"JSON \u0441\u043e\u0445\u0440\u0430\u043d\u0451\u043d","overwrite");
  require(read_saved()==max_cli,"native overwrite did not preserve payload bytes");
  HANDLE locked=CreateFileW(native_path.c_str(),GENERIC_READ,0,nullptr,OPEN_EXISTING,FILE_ATTRIBUTE_NORMAL,nullptr);require(locked!=INVALID_HANDLE_VALUE,"lock export target");
  set_control(win,1034,L"pending locked target");GUI_POST(GetDlgItem(win,1033),BM_CLICK,0,0);dlg=await_dialog(pi.dwProcessId,"grid locked-target save open");set_dialog_filename(dlg,native_path.wstring());
  GUI_POST(dlg,WM_COMMAND,IDOK,0);confirm=await_dialog(pi.dwProcessId,"grid locked-target confirmation open",dlg);
  thread=GetWindowThreadProcessId(confirm,nullptr);gi={sizeof(GUITHREADINFO)};require(GetGUIThreadInfo(thread,&gi)!=0 && gi.hwndFocus,"overwrite focus missing");
  GUI_POST(gi.hwndFocus,WM_KEYDOWN,VK_LEFT,0);GUI_POST(gi.hwndFocus,WM_KEYUP,VK_LEFT,0);GUI_POST(gi.hwndFocus,WM_KEYDOWN,VK_RETURN,0);GUI_POST(gi.hwndFocus,WM_KEYUP,VK_RETURN,0);
  await_dialog_closed(confirm,"grid locked-target confirmation");await_dialog_closed(dlg,"grid locked-target save dialog");await_detail_contains(win,L"\u041e\u0448\u0438\u0431\u043a\u0430 \u0437\u0430\u043f\u0438\u0441\u0438 JSON","locked target");
  require(read_control(win,1005)==max_gui,"export failure destroyed result");CloseHandle(locked);grid_screenshot(win,L"save-error.bmp");
  GUI_POST(GetDlgItem(win,1033),BM_CLICK,0,0);dlg=await_dialog(pi.dwProcessId,"grid native cancel save open");GUI_POST(dlg,WM_CLOSE,0,0);await_dialog_closed(dlg,"grid native cancel dialog");await_detail_contains(win,L"\u0421\u043e\u0445\u0440\u0430\u043d\u0435\u043d\u0438\u0435 \u043e\u0442\u043c\u0435\u043d\u0435\u043d\u043e","native cancel");
  require(read_saved()==max_cli,"cancel changed exported JSON");grid_screenshot(win,L"save-cancel.bmp");std::filesystem::remove(native_path);
  // Dense map still exposes individual overlapping nodes via keyboard and an on-plot warning.
  set_control(win,1006,L"H2,C(gr)");set_control(win,1031,L"C(gr)");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);
  require(read_control(win,1005).find(L"\"status\":\"complete\"")!=std::wstring::npos,"dense grid failed");
  SendMessageW(plot,WM_KEYDOWN,VK_UP,0);require(read_control(win,1034).find(L"index=16")!=std::wstring::npos,"dense overlapping node keyboard selection");
  SendMessageW(plot,WM_KEYDOWN,VK_RIGHT,0);require(read_control(win,1034).find(L"index=17")!=std::wstring::npos,"dense overlapping node x selection");grid_screenshot(win,L"dense.bmp");
  set_control(win,1030,L"65");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"Error:")==0&&read_control(win,1034).empty(),"global grid failure retained stale map");
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,0,0);SendMessageW(win,WM_COMMAND,MAKEWPARAM(1013,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,1013)));
  require(IsWindowEnabled(GetDlgItem(win,1007))&&IsWindowEnabled(GetDlgItem(win,1021))&&IsWindowEnabled(GetDlgItem(win,1022)),"grid mode did not restore incompatible controls");
  // Previously selected HP/transport/relax values are isolated in grid mode and restored afterwards.
  set_control(win,1001,L"300");set_control(win,1003,L"species:O2=1");set_control(win,1006,L"O2");SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,1,0);
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"\"transport\"")!=std::wstring::npos,"transport not restored after grid");
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,3,0);SendMessageW(win,WM_COMMAND,MAKEWPARAM(1013,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,1013)));
  set_control(win,1006,L"H2");set_control(win,1018,L"0,2,0,0");set_control(win,1019,L"0,2,0,0");set_control(win,1015,L"0");set_control(win,1016,L"0");set_control(win,1017,L"1");set_control(win,1028,L"300");set_control(win,1029,L"300");set_control(win,1030,L"1");
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"\"kind\":\"binary_phase_grid\"")!=std::wstring::npos,"grid passed selected transport flag");
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,0,0);SendMessageW(win,WM_COMMAND,MAKEWPARAM(1013,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,1013)));SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
  set_control(win,1002,L"101325");set_control(win,1003,L"species:H2=2\r\nspecies:O2=1");set_control(win,1006,L"H2,O2,H,O,OH,H2O");set_control(win,1008,L"-1.824075255979369e-5");set_control(win,1009,L"2500");set_control(win,1010,L"3500");SendMessageW(GetDlgItem(win,1007),BM_SETCHECK,BST_CHECKED,0);
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"\"tp_result\"")!=std::wstring::npos,"HP not restored after grid");
  SendMessageW(GetDlgItem(win,1007),BM_SETCHECK,BST_UNCHECKED,0);set_control(win,1001,L"2500");set_control(win,1002,L"100000");set_control(win,1023,L"0.1");set_control(win,1024,L"H2=0.9\r\nH=0.2");set_control(win,1025,L"H2=1\r\nH=1");set_control(win,1026,L"2");set_control(win,1027,L"");SendMessageW(GetDlgItem(win,1022),CB_SETCURSEL,1,0);
  SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);require(read_control(win,1005).find(L"\"trajectory\"")!=std::wstring::npos,"relaxation not restored after grid");SendMessageW(GetDlgItem(win,1022),CB_SETCURSEL,0,0);
  const auto error_path=gui_sandbox->path()/(L"ethermo-grid-stderr-"+std::to_wstring(GetCurrentProcessId())+L".txt");
  gui_sandbox->reserve_file(error_path);
  for(const wchar_t* overflowing:{L"--map-count 18446744073709551616",L"--grid-t-count 18446744073709551616"}) {
    std::wstring args=L"--binary-grid --map-a 0,2,0,0 --map-b 0,2,0,0 --map-x-start 0 --map-x-end 1 --grid-t-start 300 --grid-t-end 350 --pressure-pa 100000 --phase-threshold-mol 0 --candidates H2 ";
    args+=std::wstring(overflowing).find(L"--map-count")==0?L"--grid-t-count 2 ":L"--map-count 2 ";args+=overflowing;
    SECURITY_ATTRIBUTES security{sizeof(SECURITY_ATTRIBUTES),nullptr,TRUE};
    HANDLE read_pipe=nullptr,write_pipe=nullptr;
    require(CreatePipe(&read_pipe,&write_pipe,&security,0)!=0,"overflow stdout pipe");
    require(SetHandleInformation(read_pipe,HANDLE_FLAG_INHERIT,0)!=0,"overflow stdout inherit");
    HANDLE error_file=CreateFileW(error_path.c_str(),GENERIC_WRITE,FILE_SHARE_READ,&security,TRUNCATE_EXISTING,FILE_ATTRIBUTE_NORMAL,nullptr);
    require(error_file!=INVALID_HANDLE_VALUE,"overflow stderr file");
    STARTUPINFOW cli_si{};cli_si.cb=sizeof(cli_si);cli_si.dwFlags=STARTF_USESTDHANDLES;cli_si.hStdOutput=write_pipe;cli_si.hStdError=error_file;cli_si.hStdInput=GetStdHandle(STD_INPUT_HANDLE);
    PROCESS_INFORMATION cli_pi{};std::wstring command=L"\""+std::wstring(argv[2])+L"\" "+args;
    const BOOL started=CreateProcessW(nullptr,command.data(),nullptr,nullptr,TRUE,CREATE_NO_WINDOW,nullptr,nullptr,&cli_si,&cli_pi);
    CloseHandle(write_pipe);CloseHandle(error_file);require(started!=0,"overflow CLI launch");
    std::string stdout_text;DWORD received=0;char read_buffer[1024];
    while(ReadFile(read_pipe,read_buffer,sizeof(read_buffer),&received,nullptr)&&received) stdout_text.append(read_buffer,received);
    CloseHandle(read_pipe);require(WaitForSingleObject(cli_pi.hProcess,10000)==WAIT_OBJECT_0,"overflow CLI timeout");
    DWORD code=99;GetExitCodeProcess(cli_pi.hProcess,&code);CloseHandle(cli_pi.hThread);CloseHandle(cli_pi.hProcess);
    std::ifstream err(error_path,std::ios::binary);const std::string stderr_text(std::istreambuf_iterator<char>(err),{});
    require(code==2&&stdout_text.empty()&&stderr_text.find("Error: Invalid grid count")!=std::string::npos,"overflow CLI must fail with specific stderr and no JSON");err.close();
  }
  const wchar_t* bad_grid[]={L" --temperature 300",L" --binary-map",L" --transport strict",L" --relax",L" --species H2=1",L" --element H=1",L" --mass H2=1",L" --enthalpy-j 0",L" --series-axis tp-temperature",L" --grid-t-count 3"};
  for(auto extra:bad_grid)require(grid_cli(grid_base+L" --grid-t-start 300 --grid-t-end 350 --grid-t-count 2"+extra,2).empty(),"invalid grid produced JSON");
