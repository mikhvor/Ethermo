  // Catalog and imported data: real Unicode path, CLI CreateProcessW and native GUI open.
  for(int id=1035;id<=1039;++id) require(GetDlgItem(win,id)!=nullptr,"catalog GUI control missing");
  auto cap_catalog=[&](const wchar_t* name, HWND target=nullptr) {
    grid_screenshot(target?target:win,name);
    const auto evidence=gui_sandbox->path()/L"visual-evidence";
    const auto catalog_dir=evidence/L"species-catalog";
    static bool catalog_dir_created=false;
    if(!catalog_dir_created) { gui_sandbox->create_directory(catalog_dir); catalog_dir_created=true; }
    const auto image_path=catalog_dir/name;
    static std::set<std::filesystem::path> owned_catalog_images;
    if(owned_catalog_images.insert(image_path).second) gui_sandbox->reserve_file(image_path);
    std::filesystem::copy_file(evidence/L"tx-grid"/name,image_path,std::filesystem::copy_options::overwrite_existing);
  };
  SendMessageW(GetDlgItem(win,1013),CB_SETCURSEL,0,0);
  SendMessageW(win,WM_COMMAND,MAKEWPARAM(1013,CBN_SELCHANGE),reinterpret_cast<LPARAM>(GetDlgItem(win,1013)));
  SendMessageW(GetDlgItem(win,1022),CB_SETCURSEL,0,0);
  SendMessageW(GetDlgItem(win,1021),CB_SETCURSEL,0,0);
  SendMessageW(GetDlgItem(win,1039),BM_SETCHECK,BST_UNCHECKED,0);
  SendMessageW(GetDlgItem(win,1035),BM_CLICK,0,0);
  auto builtin=read_control(win,1005);require(builtin.find(L"\"species_catalog\"")!=std::wstring::npos&&builtin.find(L"NASA9_pinned")!=std::wstring::npos,"built-in catalog missing");cap_catalog(L"builtin.bmp");
  const auto builtin_tree=parse(diagnostic_utf8(builtin)); bool electron_seen=false, positive_ion_seen=false;
  for(const auto& entry:builtin_tree.object.at("species").array) {
    const auto& e=entry.object;
    if(e.at("id").text=="e-") electron_seen=e.at("charge").type=='d' && e.at("charge").number==-1;
    if(e.at("id").text=="H+") positive_ion_seen=e.at("charge").type=='d' && e.at("charge").number==1;
  }
  require(electron_seen && positive_ion_seen,"catalog ion charge labels missing");
  SendMessageW(GetDlgItem(win,1036),BM_CLICK,0,0);auto materials=read_control(win,1005);require(materials.find(L"materials_catalog")!=std::wstring::npos,"materials view missing");for(int i=0;i<6;++i)SendMessageW(win,WM_VSCROLL,SB_LINEUP,0);cap_catalog(L"materials.bmp");for(int i=0;i<6;++i)SendMessageW(win,WM_VSCROLL,SB_LINEDOWN,0);
  auto materials_obj=parse(std::string(materials.begin(),materials.end()));require(materials_obj.object.at("kind").text=="materials_catalog","materials kind");
  struct ExpectedMaterial {const char* id; double c,h,o,n,enthalpy; bool has_h; const char* enthalpy_phase;};
  const std::vector<ExpectedMaterial> expected_materials={
    {"RG-1",12.3,23.9,0,0,-1810,true,"unknown"},{"T-1",7.21,13.29,0,0,-1958.1,true,"unknown"},
    {"RP-1",11.7,22.8,0,0,-1750,true,"unknown"},{"SINTIN",10,16,0,0,980,true,"unknown"},
    {"O2",0,0,2,0,-398.3,true,"liquid"},{"HNO3",0,1,3,1,-2756,true,"unknown"},
    {"N2O4",0,0,4,2,-212.5,true,"unknown"},{"ETHANOL",2,6,1,0,-6496,true,"unknown"},
    {"UDMH",2,8,0,2,842,true,"unknown"},{"H2",0,2,0,0,-4353.9,true,"liquid"},
    {"CH4",1,4,0,0,-5439,true,"liquid"},{"NH3",0,3,0,1,-4185,true,"unknown"},
    {"N2O",0,0,1,2,0,false,nullptr}};
  require(materials_obj.type=='o'&&materials_obj.object.size()==2&&materials_obj.object.at("kind").type=='s'&&materials_obj.object.at("materials").type=='a',"materials root schema");
  const auto& all_materials=materials_obj.object.at("materials").array;require(all_materials.size()==expected_materials.size()+1,"materials count");
  std::vector<std::string> seen_material_ids;
  for(const auto& item:all_materials){require(item.type=='o'&&item.object.size()==7,"material exact keys");const auto& m=item.object;
    for(auto key:{"id","atoms_or_mixture","enthalpy_kJ_kg","phase","enthalpy_phase","source","license"})require(m.count(key)==1,"material key missing");
    require(m.at("id").type=='s'&&std::find(seen_material_ids.begin(),seen_material_ids.end(),m.at("id").text)==seen_material_ids.end(),"duplicate material ID");seen_material_ids.push_back(m.at("id").text);
    require(m.at("id").type=='s'&&m.at("phase").type=='s'&&m.at("phase").text=="unknown"&&m.at("license").type=='s'&&m.at("license").text=="unknown"&&m.at("source").type=='s',"material strings");
    const auto& composition=m.at("atoms_or_mixture");require(composition.type=='o'&&composition.object.size()==2&&composition.object.at("kind").type=='s',"material composition schema");
    if(m.at("id").text=="HNO3_70_N2O4_30"){
      require(m.at("source").text=="User-supplied mass mixture; unverified"&&m.at("enthalpy_kJ_kg").type=='n'&&m.at("enthalpy_phase").type=='n'&&composition.object.at("kind").text=="mass_mixture","mixture provenance");
      const auto& cs=composition.object.at("components");require(cs.type=='a'&&cs.array.size()==2,"mixture components");
      for(size_t j=0;j<2;++j){const auto& c=cs.array[j];require(c.type=='o'&&c.object.size()==2&&c.object.at("id").type=='s'&&c.object.at("id").text==(j==0?"HNO3":"N2O4")&&c.object.at("mass_fraction").type=='d'&&c.object.at("mass_fraction").number==(j==0?.7:.3),"mixture component value");}continue;}
    auto found=std::find_if(expected_materials.begin(),expected_materials.end(),[&](const ExpectedMaterial& x){return m.at("id").text==x.id;});require(found!=expected_materials.end(),"unexpected material ID");
    require(m.at("source").text=="User-supplied or stoichiometric composition; user-supplied enthalpy where present; unverified"&&composition.object.at("kind").text=="formula","formula provenance");
    const auto& atoms=composition.object.at("atoms");require(atoms.type=='o'&&atoms.object.size()==4,"material atoms schema");
    for(const auto& a:std::vector<std::pair<std::string,double>>{{"C",found->c},{"H",found->h},{"O",found->o},{"N",found->n}})require(atoms.object.at(a.first).type=='d'&&std::abs(atoms.object.at(a.first).number-a.second)<1e-12,"material atom value");
    if(found->has_h)require(m.at("enthalpy_kJ_kg").type=='d'&&std::abs(m.at("enthalpy_kJ_kg").number-found->enthalpy)<1e-9&&m.at("enthalpy_phase").type=='s'&&m.at("enthalpy_phase").text==found->enthalpy_phase,"material enthalpy value");
    else require(m.at("enthalpy_kJ_kg").type=='n'&&m.at("enthalpy_phase").type=='n',"missing enthalpy fabricated");
  }

  for(const auto& expected:expected_materials)require(std::find(seen_material_ids.begin(),seen_material_ids.end(),expected.id)!=seen_material_ids.end(),"missing material ID");
  require(std::find(seen_material_ids.begin(),seen_material_ids.end(),"HNO3_70_N2O4_30")!=seen_material_ids.end(),"missing mixture ID");
  const auto catpath=gui_sandbox->path()/(L"ethermo-\u0442\u0435\u0441\u0442-\U0001F9EA-"+std::to_wstring(GetCurrentProcessId())+L".nasa");
  gui_sandbox->reserve_file(catpath);
  const std::string fixture="ETHERMO_NASA9 1\nspecies=TEST_H2\nphase=gas\nneutral=true\ncharge=0\natoms=C:0,H:2,O:0,N:0\np0_pa=100000\nsource=\xD0\x9F\xD1\x80\xD0\xB8\xD0\xBC\xD0\xB5\xD1\x80 \"\xD1\x81\xD0\xBB\xD0\xBE\xD0\xB2\xD0\xBE\" \\ \xD0\xBA\xD0\xB0\xD1\x82\xD0\xB0\xD0\xBB\xD0\xBE\xD0\xB3\nlicense=unknown\nreference_state=unknown\ninterval=200,6000,0,0,3.5,0,0,0,0,0,0\nend\n";
  {std::ofstream file(catpath,std::ios::binary);file<<fixture;require(bool(file),"write Unicode fixture");}
  // Navigate the catalog controls via the real dialog keyboard route.
  HWND key_catalog=GetDlgItem(win,1035),key_materials=GetDlgItem(win,1036),key_opt=GetDlgItem(win,1039),key_path=GetDlgItem(win,1037),key_browse=GetDlgItem(win,1038);
  SetForegroundWindow(win);GUI_POST(key_catalog,WM_LBUTTONDOWN,MK_LBUTTON,MAKELPARAM(4,4));GUI_POST(key_catalog,WM_LBUTTONUP,0,MAKELPARAM(4,4));await_focus(key_catalog);
  queue_key(key_catalog,VK_TAB);await_focus(key_materials);queue_key(key_materials,VK_SPACE);const auto materials_until=std::chrono::steady_clock::now()+std::chrono::seconds(10);while(read_control(win,1005).find(L"materials_catalog")==std::wstring::npos&&std::chrono::steady_clock::now()<materials_until)SwitchToThread();require(read_control(win,1005).find(L"materials_catalog")!=std::wstring::npos,"keyboard materials");
  queue_key(key_materials,VK_TAB);await_focus(key_opt);queue_key(key_opt,VK_SPACE);const auto opt_until=std::chrono::steady_clock::now()+std::chrono::seconds(10);while(SendMessageW(key_opt,BM_GETCHECK,0,0)!=BST_CHECKED&&std::chrono::steady_clock::now()<opt_until)SwitchToThread();require(SendMessageW(key_opt,BM_GETCHECK,0,0)==BST_CHECKED,"keyboard import opt-in");
  queue_key(key_opt,VK_TAB);await_focus(key_path);queue_key(key_path,VK_TAB);await_focus(key_browse);cap_catalog(L"keyboard-browse.bmp");
  // File dialog path uses UTF-16 end-to-end.
  queue_key(key_browse,VK_SPACE);HWND open_dialog=await_dialog(pi.dwProcessId,"catalog input open");HWND cat_edit=nullptr;const auto open_until=std::chrono::steady_clock::now()+std::chrono::seconds(10);while(!cat_edit&&std::chrono::steady_clock::now()<open_until){EnumChildWindows(open_dialog,find_open_filename,reinterpret_cast<LPARAM>(&cat_edit));SwitchToThread();}require(cat_edit!=nullptr,"native open filename edit missing");cap_catalog(L"open-dialog.bmp",open_dialog);require(SendMessageW(cat_edit,WM_SETTEXT,0,reinterpret_cast<LPARAM>(catpath.c_str()))!=0,"native Unicode open filename");GUI_POST(open_dialog,WM_COMMAND,IDOK,0);await_dialog_closed(open_dialog,"catalog input open dialog");
  await_control_text(win,1037,catpath.c_str());
  SendMessageW(GetDlgItem(win,1039),BM_SETCHECK,BST_CHECKED,0);SendMessageW(GetDlgItem(win,1035),BM_CLICK,0,0);
  auto preview=read_control(win,1005);require(preview.find(L"TEST_H2")!=std::wstring::npos&&preview.find(L"user_supplied_unverified")!=std::wstring::npos&&preview.find(L"unknown")!=std::wstring::npos,"Unicode preview missing provenance");cap_catalog(L"unicode-preview.bmp");
  // Actual CreateProcessW with redirected UTF-8 output, not ACP conversion.
  const auto outputpath=gui_sandbox->path()/(L"ethermo-cat-out-"+std::to_wstring(GetCurrentProcessId())+L".json");
  gui_sandbox->reserve_file(outputpath);
  SECURITY_ATTRIBUTES inherit{sizeof(SECURITY_ATTRIBUTES),nullptr,TRUE};HANDLE output=CreateFileW(outputpath.c_str(),GENERIC_WRITE,FILE_SHARE_READ,&inherit,TRUNCATE_EXISTING,FILE_ATTRIBUTE_NORMAL,nullptr);require(output!=INVALID_HANDLE_VALUE,"create CLI capture");
  STARTUPINFOW cli_si{};cli_si.cb=sizeof(cli_si);cli_si.dwFlags=STARTF_USESTDHANDLES;cli_si.hStdOutput=output;cli_si.hStdError=output;cli_si.hStdInput=GetStdHandle(STD_INPUT_HANDLE);PROCESS_INFORMATION cli_pi{};
  std::wstring widecmd=L"\""+std::wstring(argv[2])+L"\" --catalog --thermo-file \""+catpath.wstring()+L"\"";
  BOOL started=CreateProcessW(nullptr,widecmd.data(),nullptr,nullptr,TRUE,CREATE_NO_WINDOW,nullptr,nullptr,&cli_si,&cli_pi);CloseHandle(output);require(started!=0,"Unicode CreateProcessW failed");require(WaitForSingleObject(cli_pi.hProcess,10000)==WAIT_OBJECT_0,"Unicode CLI timeout");DWORD cli_code=99;GetExitCodeProcess(cli_pi.hProcess,&cli_code);CloseHandle(cli_pi.hThread);CloseHandle(cli_pi.hProcess);require(cli_code==0,"Unicode CLI preview failed");
  std::ifstream captured(outputpath,std::ios::binary);std::string catalog_raw((std::istreambuf_iterator<char>(captured)),{});captured.close();auto imported=parse(catalog_raw);require(imported.object.at("kind").text=="species_catalog"&&imported.object.at("thermo_import").object.at("records").array.size()==1&&imported.object.at("thermo_import").object.at("sha256").text=="d1897970d1c86122e043ca2778b9c1d0affd7d5af5ca10a05e2b2f6925ea8ea6","CLI preview schema or raw SHA");
  auto expect_keys=[&](const Json& value,const std::vector<std::string>& keys){require(value.type=='o'&&value.object.size()==keys.size(),"catalog JSON object/key count");for(const auto& key:keys)require(value.object.count(key)==1,"catalog JSON missing key");};
  const auto& root=imported.object;expect_keys(imported,{"kind","species","thermo_import","warnings"});require(root.at("species").type=='a'&&root.at("warnings").type=='a'&&!root.at("warnings").array.empty(),"catalog arrays");
  auto units_check=[&](const Json& u){expect_keys(u,{"temperature","pressure","heat_capacity","enthalpy","entropy","gibbs_energy","nasa9_basis"});for(const auto& kv:std::vector<std::pair<std::string,std::string>>{{"temperature","K"},{"pressure","Pa"},{"heat_capacity","J/(mol K)"},{"enthalpy","J/mol"},{"entropy","J/(mol K)"},{"gibbs_energy","J/mol"},{"nasa9_basis","Cp/R,H/(RT),S/R"}})require(u.object.at(kv.first).type=='s'&&u.object.at(kv.first).text==kv.second,"catalog units");};
  auto atoms_check=[&](const Json& a,double h,double o){expect_keys(a,{"C","H","O","N"});for(const auto& kv:std::vector<std::pair<std::string,double>>{{"C",0},{"H",h},{"O",o},{"N",0}})require(a.object.at(kv.first).type=='d'&&a.object.at(kv.first).number==kv.second,"catalog atoms");};
  const std::string expected_source="\xD0\x9F\xD1\x80\xD0\xB8\xD0\xBC\xD0\xB5\xD1\x80 \"\xD1\x81\xD0\xBB\xD0\xBE\xD0\xB2\xD0\xBE\" \\ \xD0\xBA\xD0\xB0\xD1\x82\xD0\xB0\xD0\xBB\xD0\xBE\xD0\xB3";
  const auto& imp=root.at("thermo_import");expect_keys(imp,{"kind","sha256","format","p0_Pa","units","records"});require(imp.object.at("kind").text=="user_supplied_unverified"&&imp.object.at("format").text=="ETHERMO_NASA9 1"&&imp.object.at("p0_Pa").type=='d'&&imp.object.at("p0_Pa").number==100000,"import identity");units_check(imp.object.at("units"));
  const auto& rec=imp.object.at("records").array.at(0);expect_keys(rec,{"id","phase","neutral_assertion","charge_assertion","atoms","source","license","reference_state","intervals_K"});require(rec.object.at("id").text=="TEST_H2"&&rec.object.at("phase").text=="gas"&&rec.object.at("neutral_assertion").type=='t'&&rec.object.at("charge_assertion").type=='d'&&rec.object.at("charge_assertion").number==0&&rec.object.at("source").text==expected_source&&rec.object.at("license").text=="unknown"&&rec.object.at("reference_state").text=="unknown","import record provenance/escaping");atoms_check(rec.object.at("atoms"),2,0);
  auto ranges_check=[&](const Json& ranges,const std::vector<std::pair<double,double>>& want){require(ranges.type=='a'&&ranges.array.size()==want.size(),"interval count");for(size_t i=0;i<want.size();++i){const auto& pair=ranges.array[i];require(pair.type=='a'&&pair.array.size()==2&&pair.array[0].type=='d'&&pair.array[1].type=='d'&&pair.array[0].number==want[i].first&&pair.array[1].number==want[i].second,"interval values");}};ranges_check(rec.object.at("intervals_K"),{{200,6000}});
  bool found_builtin=false,found_user=false;for(const auto& entry:root.at("species").array){expect_keys(entry,{"id","phase","charge","atoms","intervals_K","source","source_url","revision","p0_Pa","units","license","reference_state","origin"});const auto& e=entry.object;require(e.at("id").type=='s'&&e.at("phase").type=='s'&&e.at("charge").type=='d'&&e.at("source").type=='s'&&e.at("license").type=='s'&&e.at("reference_state").type=='s'&&e.at("p0_Pa").type=='d'&&e.at("p0_Pa").number==100000,"catalog record types");units_check(e.at("units"));if(e.at("id").text=="O2"){found_builtin=true;require(e.at("charge").number==0,"neutral charge");atoms_check(e.at("atoms"),0,2);ranges_check(e.at("intervals_K"),{{200,1000},{1000,6000},{6000,20000}});require(e.at("origin").text=="NASA9_pinned"&&e.at("source_url").type=='s'&&e.at("revision").text=="2f79a647e85737742fb08a127da00d1ea1d069da","NASA source");}if(e.at("id").text=="TEST_H2"){found_user=true;require(e.at("charge").number==0,"import charge");atoms_check(e.at("atoms"),2,0);ranges_check(e.at("intervals_K"),{{200,6000}});require(e.at("origin").text=="user_supplied_unverified"&&e.at("source").text==expected_source&&e.at("source_url").type=='n'&&e.at("revision").type=='n'&&e.at("license").text=="unknown","user source");}}require(found_builtin&&found_user,"catalog expected records missing");
  set_control(win,1001,L"300");set_control(win,1002,L"100000");set_control(win,1003,L"species:TEST_H2=1");set_control(win,1006,L"TEST_H2");SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto user_tp=read_control(win,1005);require(user_tp.find(L"thermo_import")!=std::wstring::npos&&user_tp.find(L"TEST_H2")!=std::wstring::npos,"GUI imported TP missing");for(int i=0;i<6;++i)SendMessageW(win,WM_VSCROLL,SB_LINEUP,0);cap_catalog(L"import-tp.bmp");for(int i=0;i<6;++i)SendMessageW(win,WM_VSCROLL,SB_LINEDOWN,0);
  set_control(win,1008,L"8730");set_control(win,1009,L"200");set_control(win,1010,L"400");SendMessageW(GetDlgItem(win,1007),BM_SETCHECK,BST_CHECKED,0);SendMessageW(GetDlgItem(win,1004),BM_CLICK,0,0);auto user_hp=read_control(win,1005);require(user_hp.find(L"thermo_import")!=std::wstring::npos&&user_hp.find(L"global uniqueness")!=std::wstring::npos,"GUI imported HP warning missing");SendMessageW(GetDlgItem(win,1007),BM_SETCHECK,BST_UNCHECKED,0);
  {std::ofstream file(catpath,std::ios::binary|std::ios::trunc);file<<"invalid\n";}SendMessageW(GetDlgItem(win,1035),BM_CLICK,0,0);auto cat_bad=read_control(win,1005);require(cat_bad.find(L"Error:")==0&&cat_bad.find(L"TEST_H2")==std::wstring::npos,"invalid import retained old data");for(int i=0;i<6;++i)SendMessageW(win,WM_VSCROLL,SB_LINEUP,0);cap_catalog(L"error.bmp");
  SetWindowPos(win,nullptr,0,0,450,500,SWP_NOMOVE|SWP_NOZORDER);SendMessageW(win,WM_VSCROLL,SB_TOP,0);cap_catalog(L"narrow.bmp");
  SendMessageW(GetDlgItem(win,1039),BM_SETCHECK,BST_UNCHECKED,0);SendMessageW(GetDlgItem(win,1035),BM_CLICK,0,0);require(read_control(win,1005)==builtin,"opt-out catalog retained import");
  // Maximum 64-record preview carries complete data even beyond EDIT legacy limits.
  {std::ofstream file(catpath,std::ios::binary|std::ios::trunc);file<<"ETHERMO_NASA9 1\n";for(int i=0;i<64;++i)file<<"species=TEST_"<<i<<"\nphase=gas\nneutral=true\ncharge=0\natoms=C:0,H:2,O:0,N:0\np0_pa=100000\nsource="<<std::string(1024,'x')<<"\nlicense=unknown\nreference_state=unknown\ninterval=200,6000,0,0,3.5,0,0,0,0,0,0\nend\n";require(bool(file),"large fixture write");}
  SendMessageW(GetDlgItem(win,1039),BM_SETCHECK,BST_CHECKED,0);SendMessageW(GetDlgItem(win,1035),BM_CLICK,0,0);auto large_catalog=read_control(win,1005);require(large_catalog.size()>65536&&large_catalog.find(L"TEST_63")!=std::wstring::npos,"large catalog preview truncated");auto big_catalog_json=parse(std::string(large_catalog.begin(),large_catalog.end()));require(big_catalog_json.object.at("thermo_import").object.at("records").array.size()==64,"large catalog record count");cap_catalog(L"large-preview.bmp");
  const std::vector<std::wstring> incompatible={L"--transport strict",L"--relax",L"--series-axis tp-temperature",L"--binary-map",L"--binary-grid"};
  for(const auto& mode:incompatible){auto line=L"\""+std::wstring(argv[2])+L"\" --thermo-file \"C:\\path-does-not-exist\\never.txt\" "+mode+L" 2>&1";line=L"\""+line+L"\"";FILE* proc=_wpopen(line.c_str(),L"r");require(proc!=nullptr,"incompatible CLI launch");std::string message;char tmp[512];while(fgets(tmp,sizeof tmp,proc))message+=tmp;int mode_code=_pclose(proc);if(mode_code!=2||message.find("supported only")==std::string::npos||message.find("line=")!=std::string::npos)std::cerr<<"incompatible diagnostic code="<<mode_code<<" "<<message<<"\n";require(mode_code==2&&message.find("supported only")!=std::string::npos&&message.find("line=")==std::string::npos,"unsupported mode opened file or not rejected");}
  const std::vector<std::wstring> early_conflicts={L"--catalog --materials",L"--catalog --temperature 300",L"--materials --temperature 300",L"--materials --thermo-file C:\\path-does-not-exist\\never.txt",L"--thermo-file C:\\path-does-not-exist\\never.txt --thermo-file C:\\path-does-not-exist\\never.txt"};
  for(const auto& flags:early_conflicts){auto line=L"\"\""+std::wstring(argv[2])+L"\" "+flags+L" 2>&1\"";FILE* proc=_wpopen(line.c_str(),L"r");require(proc!=nullptr,"catalog conflict CLI launch");std::string message;char tmp[512];while(fgets(tmp,sizeof tmp,proc))message+=tmp;require(_pclose(proc)==2&&message.find("Error:")!=std::string::npos&&message.find("line=")==std::string::npos&&message.find('{')==std::string::npos,"catalog conflict read file or emitted JSON");}
  std::filesystem::remove(catpath);std::filesystem::remove(outputpath);
