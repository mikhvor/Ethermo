#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#include <commctrl.h>
#include <shlobj.h>
#include "json_test.hpp"
#include "test_sandbox.hpp"
#include <algorithm>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {
void require(bool ok, const char* message) { if (!ok) throw std::runtime_error(message); }
struct Search { DWORD pid; HWND window{}; };
BOOL CALLBACK find_window(HWND window, LPARAM parameter) {
    auto& search = *reinterpret_cast<Search*>(parameter);
    DWORD pid = 0; GetWindowThreadProcessId(window, &pid);
    wchar_t name[64]{}; GetClassNameW(window, name, 64);
    if (pid == search.pid && std::wstring(name) == L"EthermoWindow") { search.window = window; return FALSE; }
    return TRUE;
}
DWORD_PTR send(HWND window, UINT message, WPARAM wparam, LPARAM lparam, UINT timeout = 10000) {
    DWORD_PTR result{};
    require(SendMessageTimeoutW(window, message, wparam, lparam, SMTO_ABORTIFHUNG | SMTO_BLOCK,
                                timeout, &result) != 0, "message timed out or failed");
    return result;
}
HWND control(HWND window, int id) { HWND c = GetDlgItem(window, id); require(c != nullptr, "control missing"); return c; }
void click(HWND window, int id) {
    send(window, WM_COMMAND, MAKEWPARAM(id, BN_CLICKED), reinterpret_cast<LPARAM>(control(window, id)), 65000);
}
void wait_calculation(HWND window) {
    for (int i=0;i<2400 && !IsWindowEnabled(control(window,2213));++i) {
        send(window,WM_NULL,0,0,1000); Sleep(50);
    }
    require(IsWindowEnabled(control(window,2213)),"calculation did not finish");
}
void calculate(HWND window) { click(window,2213); wait_calculation(window); }
std::wstring read_text(HWND window, int id);
void require_running(HWND window) {
    // Let the GUI process its timer: a completed worker must have been joined
    // before this assertion, so merely queued completion cannot pass the test.
    Sleep(200);
    send(window,WM_NULL,0,0,1000);
    if(IsWindowEnabled(control(window,2213))) {
        auto status=read_text(window,2217), report=read_text(window,2216);
        std::cerr << "completed early; status codepoints:";
        for (auto c:status) std::cerr << " " << std::hex << static_cast<unsigned>(c);
        std::cerr << std::dec << "\nreport ASCII: ";
        for (auto c:report.substr(0,1000)) std::cerr << (c<128 ? static_cast<char>(c) : '?');
        std::cerr << "\n";
        throw std::runtime_error("long calculation already finished");
    }
    require(IsWindowEnabled(control(window,2223)),"cancel unavailable during calculation");
    const auto running_status=read_text(window,2217);
    if(running_status.find(L"\u0412\u044b\u043f\u043e\u043b\u043d\u044f\u0435\u0442\u0441\u044f")==std::wstring::npos) {
        std::cerr << "running status codepoints:";
        for (auto c:running_status) std::cerr << " " << std::hex << static_cast<unsigned>(c);
        std::cerr << std::dec << "\n";
        throw std::runtime_error("running status missing");
    }
}
void check(HWND window, int id, bool checked) {
    send(control(window, id), BM_SETCHECK, checked ? BST_CHECKED : BST_UNCHECKED, 0);
    click(window, id);
}
void set_text(HWND window, int id, const wchar_t* text) {
    require(send(control(window, id), WM_SETTEXT, 0, reinterpret_cast<LPARAM>(text)) != 0, "text setting failed");
}
std::wstring read_text(HWND window, int id) {
    const HWND c = control(window, id);
    const auto length = send(c, WM_GETTEXTLENGTH, 0, 0);
    require(length < 4 * 1024 * 1024, "report too large");
    std::wstring result(static_cast<std::size_t>(length) + 1, L'\0');
    const auto count = send(c, WM_GETTEXT, result.size(), reinterpret_cast<LPARAM>(result.data()));
    result.resize(static_cast<std::size_t>(count)); return result;
}
// Parse the report structurally so fields from different overlay records can
// never satisfy the same assertion, and object member order is irrelevant.
Json read_report_json(const std::wstring& report) {
    const int size=WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,report.data(),
                                       static_cast<int>(report.size()),nullptr,0,nullptr,nullptr);
    require(size>0,"GUI report UTF-8 conversion failed");
    std::string bytes(static_cast<size_t>(size),'\0');
    require(WideCharToMultiByte(CP_UTF8,WC_ERR_INVALID_CHARS,report.data(),
                               static_cast<int>(report.size()),bytes.data(),size,nullptr,nullptr)==size,
            "GUI report UTF-8 conversion failed");
    return parse(bytes);
}
// An unavailable phase can stop one expansion without invalidating the
// warmer sections. Check the original request order in both output formats.
void check_condensed_outlets(HWND window) {
    set_text(window,2207,L"300");
    set_text(window,2208,L"3500");
    set_text(window,2209,L"");
    const auto run=[&](const wchar_t* input) {
        set_text(window,2210,input);
        calculate(window);
        const auto report=read_report_json(read_text(window,2216));
        const auto& points=report.object.at("points").array;
        require(points.size()==1 && points[0].object.at("status").text=="partial" &&
                IsWindowEnabled(control(window,2214)), "GUI lost a partial nozzle report");
        return points[0];
    };
    const auto mg=run(L"<Noion>P=.2,T=1000,PA=.02,.15,KP,.19,(90%Ar),(10%Mg);");
    const auto& requests=mg.object.at("nozzle_condition_results").array;
    const auto& sections=mg.object.at("nozzle").object.at("sections").array;
    require(requests.size()==4 && sections.size()==2, "wrong PA section count at Mg boundary");
    for(unsigned i=0;i<2;++i) {
        const auto& error=requests[2*i].object.at("error").text;
        const auto& exit=sections[i].object.at("exit_state").object;
        require(error.find("923")!=std::string::npos && error.find("Mg(L)")!=std::string::npos &&
                requests[2*i+1].object.at("section_index").number==i &&
                std::abs(exit.at("pressure_Pa").number-(i?190000.:150000.))<1.e-6,
                "GUI reassigned a section across the Mg phase boundary");
    }
    check(window,2215,false);
    const auto text=read_text(window,2216);
    require(text.find(L"PA=0.02")!=std::wstring::npos && text.find(L"Mg(cr)")!=std::wstring::npos &&
            text.find(L"923 \u041a")!=std::wstring::npos && IsWindowEnabled(control(window,2214)),
            "Mg boundary missing in the text report");
    check(window,2215,true);
    const auto restored=read_report_json(read_text(window,2216));
    require(restored.object.at("points").array.at(0).object.at("nozzle").object.at("sections").array.size()==2,
            "changing formats discarded the warmer PA sections");
    const auto oxide=run(L"<Noion>P=.2,T=3000,FOTH=1.5,1.05,2,(70%Ar),(30%Al2O3);");
    const auto& ratios=oxide.object.at("nozzle_condition_results").array;
    require(ratios.size()==3 && ratios[0].object.at("error").text.find("2327")!=std::string::npos &&
            ratios[1].object.at("section_index").number==0 &&
            ratios[2].object.at("error").text.find("Al2O3(L)")!=std::string::npos,
            "GUI lost the middle FOTH section or an oxide diagnostic");
    const auto sodium=run(L"<Noion>P=.2,T=1000,DOTH=KP,1.05,1.5,2,(90%Ar),(10%Na);");
    const auto& exits=sodium.object.at("nozzle").object.at("sections").array;
    require(exits.size()==4 &&
            std::abs(exits.back().object.at("exit_state").object.at("temperature_K").number-548.114)<.01,
            "GUI lost the verified DOTH outlet");
    const auto& warnings=exits.back().object.at("warnings").array;
    require(std::any_of(warnings.begin(),warnings.end(),[](const auto& w) {
        return w.text.find("Na2")!=std::string::npos && w.text.find("1000")!=std::string::npos;
    }), "GUI omitted the verified Na2 join");
    const auto onset=run(L"<Noion>P=.2,T=1220,FOTH=KP,1,1.05,(90%Ar),(10%Na);");
    const auto& path=onset.object.at("nozzle").object.at("sections").array;
    require(path.size()==3,"GUI lost a section when a gas inlet reached saturation");
    for(unsigned i=0;i<2;++i) {
        const auto& throat=path[i].object;
        const double velocity=throat.at("velocity_m_s").number;
        require(!throat.count("sound_speed_m_s") &&
                throat.at("sound_speed_lower_pressure_m_s").number<velocity &&
                throat.at("sound_speed_higher_pressure_m_s").number>velocity,
                "GUI lost the one-sided sound speeds at saturation");
    }
    const auto& wet=path.back().object.at("exit_state").object;
    require(wet.at("volume_model").text=="gas_only_condensed_volume_ignored" &&
            std::abs(wet.at("temperature_K").number-962.429)<.01,
            "GUI failed to retain the outlet after condensation");
    const auto hot=run(L"<Noion>P=.2,T=2301,DOTH=KP,2,(90%Ar),(10%Na);");
    const auto& hot_sections=hot.object.at("nozzle").object.at("sections").array;
    require(hot_sections.size()==2 &&
            std::abs(hot_sections[1].object.at("exit_state").object.at("temperature_K").number-782.547)<.01,
            "GUI lost the cold solution after the inactive liquid table edge");
    const auto dense=run(L"<Noion>P=146,T=2301,PA=145.9,140,145.95,(90%Ar),(10%Na);");
    const auto& high_p=dense.object.at("nozzle_condition_results").array;
    require(high_p.size()==3 && high_p[0].object.at("section_index").number==0 &&
            high_p[1].object.at("error").text.find("2300")!=std::string::npos &&
            high_p[2].object.at("section_index").number==1,
            "GUI lost the warm sections at a finite phase jump");
    const auto both=run(L"<Noion>P=210,T=2301,PA=147,(90%Ar),(5%K),(5%Na);");
    const auto& outlet=both.object.at("nozzle").object.at("sections").array.at(0).object.at("exit_state");
    require(std::abs(outlet.object.at("temperature_K").number-2036.066)<.01,
            "GUI rejected an existing liquid at the upper edge of another table");
    const auto mixed=run(L"<Noion>P=.2,T=2301,DOTH=2,(90%Ar),(5%K),(5%Na);");
    const auto& mixed_exit=mixed.object.at("nozzle").object.at("sections").array.at(0);
    require(std::abs(mixed_exit.object.at("exit_state").object.at("temperature_K").number-732.047)<.01,
            "GUI rejected the checked alkali dimer join");
    const auto hp=run(L"<Noion>P=.2,I=961.55,PA=KP,.15,.02,(90%Ar),(10%Na);");
    const auto& chamber=hp.object.at("result").object.at("tp_result");
    const auto& hp_exits=hp.object.at("nozzle").object.at("sections").array;
    require(std::abs(chamber.object.at("temperature_K").number-1200)<.01 && hp_exits.size()==3 &&
            std::abs(hp_exits.back().object.at("exit_state").object.at("temperature_K").number-821.289)<.01,
            "GUI lost a P,I chamber or its cooler exits across a phase table boundary");
    const auto graphite=run(L"<Noion>P=.2,T=2000,PA=.15,.02,KP,(80%Ar),(20%C);");
    const auto& with_throat=graphite.object.at("nozzle").object.at("sections").array;
    require(with_throat.size()==3 &&
            std::abs(with_throat.back().object.at("exit_state").object.at("temperature_K").number-1776.868)<.01,
            "GUI lost PA outlets when the graphite throat was requested last");
}

void write_fixture(TestSandbox& sandbox, const std::filesystem::path& path, const std::string& bytes) {
    sandbox.reserve_file(path);
    std::ofstream out(path, std::ios::binary);
    out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    out.close();
    require(bool(out), "could not write DOS file fixture");
}
void drop_files(HDESK desktop, HWND window, const std::vector<std::filesystem::path>& paths) {
    std::wstring names;
    for (const auto& path : paths) {
        names += path.native();
        names.push_back(L'\0');
    }
    const auto byte_count = (names.size() + 1) * sizeof(wchar_t);
    HGLOBAL data = GlobalAlloc(GHND, sizeof(DROPFILES) + byte_count);
    require(data != nullptr, "could not allocate file drop");
    auto* drop = static_cast<DROPFILES*>(GlobalLock(data));
    if (!drop) { GlobalFree(data); throw std::runtime_error("could not write file drop"); }
    drop->pFiles = sizeof(DROPFILES);
    drop->fWide = TRUE;
    std::memcpy(drop + 1, names.c_str(), byte_count);
    GlobalUnlock(data);
    // Post on the target's private desktop. Windows transfers the block to
    // the receiving process on success. No physical input or focus is needed.
    bool posted = false;
    std::thread([&] {
        posted = SetThreadDesktop(desktop) && PostMessageW(window, WM_DROPFILES, reinterpret_cast<WPARAM>(data), 0);
    }).join();
    if (!posted) {
        GlobalFree(data);
        throw std::runtime_error("could not post file drop");
    }
}
void await_control_contains(HWND window, int id, const std::wstring& expected) {
    for (int i = 0; i < 200; ++i) {
        if (read_text(window, id).find(expected) != std::wstring::npos) return;
        Sleep(25);
    }
    throw std::runtime_error("GUI did not process file open or drop");
}
void check_file_imports(HDESK desktop, HWND window, const std::filesystem::path& report_path) {
    await_control_contains(window, 2210, L"VAR=\u0422\u0435\u0441\u0442");
    require(send(control(window, 2000), TCM_GETCURSEL, 0, 0) == 1 &&
            IsWindowVisible(control(window, 2210)) && IsWindowEnabled(control(window, 2210)) &&
            send(control(window, 2202), BM_GETCHECK, 0, 0) == BST_CHECKED, "file argument did not open the DOS editor");
    require(read_text(window, 2216).empty() && read_text(window, 2209).empty(), "opening a file ran a calculation or set candidates");
    require((GetWindowLongPtrW(window, GWL_EXSTYLE) & WS_EX_ACCEPTFILES) != 0, "window does not accept Explorer drops");
    check(window, 2215, true);
    calculate(window);
    const auto helium = read_report_json(read_text(window, 2216));
    const auto& he_point = helium.object.at("points").array.at(0).object;
    require(helium.object.at("input").object.at("encoding").text == "cp866" && he_point.at("status").text == "ok" &&
            he_point.at("candidates").array.size() == 1 && he_point.at("candidates").array.at(0).text == "He",
            "file argument lost the CP866 text or automatic helium result");

    // Unedited fields still bound WS when the automatic range is off.
    // The Incomp condensate requires the same segmented search as the CLI.
    set_text(window,2210,L"<Noion<Shock<Incomp>P=.1,I=600,V=2.5,WS=500,[Ar]=1;\r\n"
                          L"K*Ar,200,6000,-90,5,0,0,0,0,0,0;\r\nEND");
    require(send(control(window,2222),BM_GETCHECK,0,0)==BST_UNCHECKED,"unexpected automatic WS range");
    calculate(window);
    const auto bounded=read_report_json(read_text(window,2216));
    const auto& wave=bounded.object.at("points").array.at(0).object;
    require(wave.count("shock_segment_search") && wave.count("result"),"GUI skipped bounded WS search");
    const auto& range=wave.at("shock_segment_search").object.at("range_K").array;
    require(range.size()==2 && range[0].number==1000 && range[1].number==4000 &&
            std::abs(wave.at("result").object.at("tp_result").object.at("temperature_K").number-2354.775)<.01,
            "GUI did not use unedited WS search bounds");

    // The following file has a specified temperature. Settings left in the
    // search controls from a previous job must not prevent that file opening
    // and calculating normally.
    set_text(window, 2207, L"");
    set_text(window, 2208, L"bad");
    check(window, 2222, true);
    set_text(window, 2209, L"He");
    drop_files(desktop, window, {report_path});
    await_control_contains(window, 2210, L"[O]=1");
    const auto water_input = read_text(window, 2210);
    require(water_input.find(L"OLD-RESULT") == std::wstring::npos && read_text(window, 2216).empty() &&
            read_text(window, 2209).empty(), "drop retained results or manual candidates from another job");
    calculate(window);
    const auto water_report = read_text(window, 2216);
    const auto water = read_report_json(water_report);
    const auto& water_point = water.object.at("points").array.at(0).object;
    bool water_found = false;
    for (const auto& sp : water_point.at("result").object.at("species").array)
        if (sp.object.at("name").text == "H2O" && sp.object.at("amount_mol").number > 0) water_found = true;
    bool extracted = false;
    for (const auto& warning : water.object.at("warnings").array)
        if (warning.text.find("extracted from ASTRA report") != std::string::npos) extracted = true;
    require(water.object.at("input").object.at("encoding").text == "utf8" && water_point.at("status").text == "ok" &&
            water_found && extracted, "BOM report drop failed to extract and recalculate the water job");
    const auto selector = control(window, 2225);
    require(send(selector, CB_GETCOUNT, 0, 0) == 3, "incomplete table hid the next report entry");
    const auto select_entry = [&](WPARAM index) {
        send(selector, CB_SETCURSEL, index, 0);
        send(window, WM_COMMAND, MAKEWPARAM(2225, CBN_SELCHANGE), reinterpret_cast<LPARAM>(selector));
    };
    select_entry(1);
    require(send(selector, CB_GETCURSEL, 0, 0) == 0 && read_text(window, 2210) == water_input,
            "selecting a malformed table lost the previous report entry");
    select_entry(2);
    require(read_text(window, 2216).empty(), "switching report entries retained stale results");
    calculate(window);
    const auto argon = read_report_json(read_text(window, 2216));
    const auto& input = argon.object.at("input").object;
    const auto& ar_point = argon.object.at("points").array.at(0).object;
    require(input.at("report_input_index").number == 3 && input.at("report_input_count").number == 3 &&
            ar_point.at("status").text == "ok" && ar_point.at("candidates").array.size() == 1 &&
            ar_point.at("candidates").array.at(0).text == "Ar", "third report entry lost its number or automatic products");
    select_entry(0);
    check(window, 2222, false);
    set_text(window, 2209, L"H2O");
    calculate(window);
    const auto prior_report = read_text(window, 2216);
    const auto manual_water = read_report_json(prior_report);
    require(manual_water.object.at("points").array.at(0).object.at("status").text == "ok",
            "ordinary DOS P,T with manual products consulted the search bounds");
    for (const std::vector<std::filesystem::path>& paths : {
             std::vector<std::filesystem::path>{report_path.parent_path() / L"missing-file"},
             std::vector<std::filesystem::path>{report_path, report_path}}) {
        set_text(window, 2217, L"pending");
        drop_files(desktop, window, paths);
        for (int i = 0; i < 200 && read_text(window, 2217) == L"pending"; ++i) Sleep(25);
        require(read_text(window, 2217) != L"pending" && read_text(window, 2210) == water_input &&
                read_text(window, 2209) == L"H2O" && read_text(window, 2216) == prior_report,
                "rejected shell drop lost the input, manual candidates or last calculation");
    }
    check(window, 2202, false);
    check(window, 2201, true);
    require(!IsWindowEnabled(control(window, 2207)) && !IsWindowEnabled(control(window, 2208)),
            "formula P,T should not ask for search bounds");
    set_text(window, 2209, L"");
    calculate(window);
    const auto formula_water = read_report_json(read_text(window, 2216));
    const auto& formula_point = formula_water.object.at("points").array.at(0).object;
    require(formula_point.at("status").text == "ok" && formula_point.at("candidates").array.size() > 1 &&
            formula_point.at("result").object.at("temperature_K").number == 3000,
            "formula P,T failed when the unused search bounds were invalid");
    const HWND pair = control(window, 2204);
    send(pair, CB_SETCURSEL, 1, 0); // P,I still needs a search interval.
    send(window, WM_COMMAND, MAKEWPARAM(2204, CBN_SELCHANGE), reinterpret_cast<LPARAM>(pair));
    require(IsWindowEnabled(control(window, 2207)) && IsWindowEnabled(control(window, 2208)),
            "changing from formula P,T to P,I did not restore the search controls");
    calculate(window);
    require(!IsWindowEnabled(control(window, 2214)) && read_text(window, 2216).find(L"\u0412\u0432\u0435\u0434\u0438\u0442\u0435 \u043a\u043e\u043d\u0435\u0447\u043d\u043e\u0435 \u0447\u0438\u0441\u043b\u043e") != std::wstring::npos,
            "formula P,I should reject the invalid temperature search interval");
    set_text(window, 2207, L"1000");
    set_text(window, 2208, L"4000");
}
// Entry errors must replace any prior result and leave the input editable.
void check_input_corrections(HWND window) {
    auto reject = [&](const std::wstring& line, const wchar_t* token, const wchar_t* advice) {
        const auto job = L"<Noion>P=.2,\r\n" + line;
        set_text(window,2210,job.c_str());
        calculate(window);
        const auto position = L"line 2, column " + std::to_wstring(line.find(token)+1) + L":";
        for (const bool json : {false,true}) {
            check(window,2215,json);
            const auto report = read_text(window,2216);
            require(report.find(position)!=std::wstring::npos && report.find(advice)!=std::wstring::npos,
                    "GUI lost the diagnostic or its source column");
            require(!IsWindowEnabled(control(window,2214)) && read_text(window,2210)==job &&
                    IsWindowEnabled(control(window,2210)), "GUI allowed saving an old result or lost the input");
        }
    };
    reject(L"VAR=\u0410\u0440,T=2000,PA=K\u0420,[Ar]=1;", L"\u0420", L"KP");
    reject(L"VAR=\u0410\u0440,T=2000,[He]=N0,[Ar]=N1;", L"N0", L"N0, N1");
    set_text(window,2210,L"<Noion>P=.2,\r\nVAR=\u0410\u0440,T=2000,[He]=N0,[Ar]=N1,N0=1,0,N1=0,1;");
    calculate(window);
    const auto doc = read_report_json(read_text(window,2216));
    const auto& points = doc.object.at("points").array;
    require(IsWindowEnabled(control(window,2214)) && points.size()==2, "GUI did not accept the corrected series");
    for (size_t i=0;i<points.size();++i) {
        const auto& fields = points[i].object;
        const auto& products = fields.at("candidates").array;
        require(fields.at("status").text=="ok" && products.size()==1 &&
                products.front().text==(i==0 ? "He" : "Ar"), "GUI reused products after a composition change");
    }
}
void check_added_h3(const std::wstring& report, const std::string& kind, unsigned expected_rows) {
    const bool active = kind != "omitted";
    const auto doc=read_report_json(report);
    require(doc.object.at("status").text=="partial","Incomp GUI status missing");
    const auto& data=doc.object.at("thermodynamic_data");
    require(data.object.at("kind").text=="mixed_pinned_nasa_astra_unverified",
            "Incomp GUI provenance missing");
    const auto& entries=data.object.at("astra_overlays");
    require(entries.type=='a',"Incomp GUI overlays missing");
    unsigned matches=0;
    for(const auto& item:entries.array) {
        if(item.object.at("species").text!="H3")continue;
        ++matches;
        require(item.object.at("canonical_species").text=="H3" &&
                item.object.at("kind").text==kind &&
                item.object.at("active").type==(active?'t':'f'),
                "Incomp GUI H3 overlay metadata mismatch");
    }
    require(matches==expected_rows,"wrong number of Incomp GUI H3 records");
    const auto& points=doc.object.at("points");
    require(points.type=='a' && points.array.size()==1 &&
            points.array[0].object.at("status").text=="ok","Incomp GUI point not successful");
    const auto& candidates=points.array[0].object.at("candidates");
    require(candidates.type=='a',"Incomp GUI candidates missing");
    bool h=false,h2=false,h3=false;
    for(const auto& item:candidates.array) {
        h|=item.text=="H";h2|=item.text=="H2";h3|=item.text=="H3";
    }
    require(h && h2 && h3==active,"Incomp GUI H3 candidates incorrect");
}
struct Cleanup {
    HDESK desktop{}; PROCESS_INFORMATION process{}; HWND window{};
    ~Cleanup() {
        if (process.hProcess) {
            // The process handle identifies only the child created by this
            // test; an HWND could have been reused after the child exited.
            if (WaitForSingleObject(process.hProcess, 0) == WAIT_TIMEOUT) {
                TerminateProcess(process.hProcess, 1);
                WaitForSingleObject(process.hProcess, 5000);
            }
            CloseHandle(process.hProcess);
        }
        if (process.hThread) CloseHandle(process.hThread);
        if (desktop) CloseDesktop(desktop);
    }
};
}
int wmain(int argc, wchar_t** argv) {
    const bool local_xenon = argc == 3 && std::wstring(argv[2]) == L"--local-xenon";
    if (argc != 2 && !local_xenon) { std::cerr << "expected path to GUI executable [--local-xenon]\n"; return 2; }
    const HWND foreground = GetForegroundWindow(); DWORD foreground_pid = 0;
    if (foreground) GetWindowThreadProcessId(foreground, &foreground_pid);
    Cleanup cleanup;
    try {
        std::wstring name = L"EthermoSmoke-" + std::to_wstring(GetCurrentProcessId()) + L"-" + std::to_wstring(GetTickCount64());
        cleanup.desktop = CreateDesktopW(name.c_str(), nullptr, nullptr, 0, GENERIC_ALL, nullptr);
        require(cleanup.desktop != nullptr, "CreateDesktop failed");
        STARTUPINFOW startup{}; startup.cb = sizeof(startup); startup.lpDesktop = name.data();
        TestSandbox sandbox;
        const auto input_path = sandbox.path() / L"\u0413\u0435\u043b\u0438\u0439 01.RES";
        const auto report_path = sandbox.path() / L"\u0412\u043e\u0434\u0430 02.txt";
        write_fixture(sandbox, input_path, "<Noion>VAR=\x92\xA5\xE1\xE2,P=.1,T=300,[He]=1;\x1a");
        const std::string heading = u8"\u0418\u0441\u0445\u043e\u0434\u043d\u044b\u0435 "
                                    u8"\u0434\u0430\u043d\u043d\u044b\u0435\r\n";
        write_fixture(sandbox, report_path, u8"\uFEFF" + heading + "<Noion>P=.1,T=3000,[H]=2,[O]=1;\r\nOLD-RESULT\r\n"
                      + heading + "<Noion<Incomp>P=.1,T=500,[He]=1\r\n"
                      + heading + "<Noion>P=.1,T=1000,[Ar]=1;\r\n");
        std::wstring command = L"\"" + std::wstring(argv[1]) + L"\" \"" + input_path.wstring() + L"\"";
        require(CreateProcessW(nullptr, command.data(), nullptr, nullptr, FALSE, 0, nullptr, nullptr,
                               &startup, &cleanup.process) != FALSE, "CreateProcess failed");
        require(WaitForInputIdle(cleanup.process.hProcess, 15000) == 0, "GUI initialization failed");
        Search search{cleanup.process.dwProcessId};
        for (int i = 0; i < 100 && !search.window; ++i) {
            EnumDesktopWindows(cleanup.desktop, find_window, reinterpret_cast<LPARAM>(&search));
            if (!search.window) Sleep(50);
        }
        require(search.window != nullptr, "GUI window missing on isolated desktop"); cleanup.window = search.window;
        check_file_imports(cleanup.desktop, search.window, report_path);
        check(search.window, 2201, false); check(search.window, 2202, true);
        set_text(search.window, 2209, L"");
        // CRLF expansion must not produce an INP that Ethermo itself
        // rejects. Check the decoded UTF-8 size too, before a save dialog.
        for(const bool cyrillic:{false,true}) {
            std::wstring input=cyrillic ? L"<Noion>VAR=\u0422,P=.1,T=1250,[He]=1;\r\n" :
                                          L"<Noion>P=.1,T=1250,[He]=1;\r\n";
            const std::size_t target=1024*1024+(cyrillic?0:1);
            const auto row=std::wstring(74,L' ')+L"\r\n";
            input.reserve(target);
            while(input.size()+row.size()<=target)input+=row;
            input.resize(target,L' ');
            set_text(search.window,2210,input.c_str());
            send(search.window,WM_COMMAND,MAKEWPARAM(2224,BN_CLICKED),
                 reinterpret_cast<LPARAM>(control(search.window,2224)),5000);
            require(read_text(search.window,2217).find(L"1 \u041c\u0438\u0411")!=std::wstring::npos &&
                    read_text(search.window,2210)==input,"DOS export failed to protect an oversized job");
        }
        check(search.window, 2222, true);
        require(!IsWindowEnabled(control(search.window, 2207)) && !IsWindowEnabled(control(search.window, 2208)), "automatic range did not disable fields");
        set_text(search.window, 2210, L"<Noion<Shock>P=.1,I=537.0950172214237,V=2.374424416358811,WS=507.264420738562,(100%N2);");
        calculate(search.window);
        check(search.window, 2215, true);
        auto report = read_text(search.window, 2216);
        require(report.find(L"\"status\":\"complete\"") != std::wstring::npos, "ordinary WS not complete");
        set_text(search.window, 2210, L"<Noion<Shock>P=.1,.15,I=600,700,V=2.5,WS=500,(100%Ar);");
        calculate(search.window);
        const auto shock_grid=read_report_json(read_text(search.window,2216));
        const auto& shock_points=shock_grid.object.at("points").array;
        require(shock_grid.object.at("status").text=="complete" && shock_points.size()==4,
                "GUI did not calculate the four initial Shock states");
        const double temperatures[]={2354.8,2647.86,2200.99,2476.21};
        for(size_t i=0;i<shock_points.size();++i) {
            const auto& fields=shock_points[i].object;
            const auto& products=fields.at("candidates").array;
            const auto& tp=fields.at("result").object.at("tp_result").object;
            require(fields.at("initial_pressure_MPa").number==(i<2?.1:.15) &&
                    fields.at("initial_enthalpy_kJ_kg").number==(i%2==0?600:700) &&
                    products.size()==1 && products[0].text=="Ar" &&
                    std::abs(tp.at("temperature_K").number-temperatures[i])<.05,
                    "GUI mixed up Shock conditions or automatic products");
        }
        // A bad pressure pair must not hide another target, another
        // initial volume, or the next composition in the GUI report.
        {
            check(search.window,2222,false); // auto-range checkbox is for WS and V,U
            set_text(search.window,2207,L"500"); // the first He/Ar outlet is below 1000 K
            set_text(search.window,2208,L"4000");
            set_text(search.window,2210,L"<Noion<Shock>P=.1,.3,I=600,V=2.5,3,PS=.2,PS=.4,"
                                        L"(N0%He),(80%Ar),N0=20,0;");
            calculate(search.window);
            const auto series=read_report_json(read_text(search.window,2216));
            const auto& points=series.object.at("points").array;
            require(series.object.at("status").text=="partial" && points.size()==16,
                    "incomplete GUI Shock PS grid");
            for(size_t i=0;i<points.size();++i) {
                const auto& pt=points[i].object;
                const auto& axes=pt.at("parameters").object;
                const auto& vars=pt.at("composition").object.at("variables").object;
                const bool helium=i<8;
                const double upstream=i%8<4 ? .1 : .3,downstream=i%2==0 ? .2 : .4;
                require(axes.at("P").number==upstream && axes.at("PS").number==downstream &&
                        axes.at("V").number==(i%4<2 ? 2.5 : 3.) && vars.at("N0").number==(helium ? 20 : 0),
                        "GUI changed Shock PS grid coordinates");
                if(downstream<=upstream) {
                    require(pt.at("status").text=="error" && !pt.count("result") &&
                            pt.at("error").text.find("PS")!=std::string::npos,"bad PS pair accepted in GUI");
                    continue;
                }
                require(pt.count("result") && pt.at("status").text!="error","missing valid PS solution");
                const auto& products=pt.at("candidates").array;
                const auto& state=pt.at("result").object.at("tp_result").object;
                require(products.size()==(helium ? 2u : 1u) &&
                        std::any_of(products.begin(),products.end(),[](const auto& v){return v.text=="He";})==helium &&
                        std::abs(state.at("pressure_Pa").number-downstream*1e6)<1e-5,
                        "GUI reused another composition or target pressure");
            }
            set_text(search.window,2207,L"1000");
            check(search.window,2222,true);
        }
        set_text(search.window, 2210, L"<Shock>P=.01,I=.1,V=.085,WS=8000,(80%N2),(20%O2);");
        calculate(search.window);
        report = read_text(search.window, 2216);
        require(report.find(L"\"status\":\"partial\"") != std::wstring::npos &&
                report.find(L"\"shock_segment_search\"") != std::wstring::npos, "EXAMPLE8 diagnostics missing");
        require(read_text(search.window, 2217).find(L"\u043d\u0435\u043f\u043e\u043b\u043d\u044b\u0439") != std::wstring::npos, "partial status missing");
        const auto shock=read_report_json(report);
        const auto& local=shock.object.at("points").array.at(0).object;
        const auto& behind=local.at("result").object.at("tp_result").object;
        require(local.at("status").text=="partial" && !local.count("error") &&
                std::abs(behind.at("temperature_K").number-14020.44)<.02 &&
                std::abs(local.at("shock_velocity").object.at("velocity_residual_m_s").number)<.01 &&
                !local.at("shock_segment_search").object.at("segments").array.empty(),
                "GUI lost the verified WS state or the search diagnostics");
        set_text(search.window,2210,L"<Noion<Incomp<NoSol>P=.1,T=500,1000,2000,[He]=1,[Ar]=1;\r\n"
                                    L"He,200,6000,45,5,0,0,0,0,0,0;\r\nAr,200,6000,50,5,0,0,0,0,0,0;\r\nEND");
        calculate(search.window);
        const auto gases=read_report_json(read_text(search.window,2216));
        const auto& states=gases.object.at("points").array;
        require(states.size()==3 && states.at(1).object.at("status").text=="ok" &&
                states.at(1).object.at("candidates").array.size()==2 &&
                std::abs(states.at(1).object.at("result").object.at("properties").object.at("enthalpy_J").number-951977.86)<.1,
                "GUI lost the gas-only NoSol supplement or changed the selected products");
        set_text(search.window, 2210, L"<Ion>V=.0583,U=0,[Zr]=1,[O]=2;");
        calculate(search.window);
        report = read_text(search.window, 2216);
        require(report.find(L"\"status\":\"partial\"") != std::wstring::npos &&
                report.find(L"\"segment_analysis\"") != std::wstring::npos &&
                report.find(L"gas_only_condensed_volume_ignored") != std::wstring::npos,
                "EXAMPLE5 V,U diagnostics missing");
        // An unrepresentable PrC density must not destroy valid results in
        // JSON. Only the format that was generated can be saved.
        set_text(search.window, 2210, L"<Noion<PrC>V=1,1e-289,U=3000,[He]=1;");
        calculate(search.window);
        const auto density=read_report_json(read_text(search.window,2216));
        require(density.object.at("status").text=="complete" && density.object.at("points").array.size()==2 &&
                IsWindowEnabled(control(search.window,2214)), "PrC overflow destroyed the available JSON report");
        for(const auto& item:density.object.at("points").array)
            require(item.object.at("status").text=="ok" && item.object.at("candidates").array.at(0).text=="He",
                    "unexpected PrC state or product list");
        check(search.window,2215,false);
        require(!IsWindowEnabled(control(search.window,2214)) &&
                read_text(search.window,2216).find(L"PrC")!=std::wstring::npos &&
                read_text(search.window,2216).find(L"JSON")!=std::wstring::npos, "unavailable PrC report can be saved");
        check(search.window,2215,true);
        require(IsWindowEnabled(control(search.window,2214)) &&
                read_report_json(read_text(search.window,2216)).object.at("points").array.size()==2,
                "switching formats lost JSON");
        // Replace the selection as an edit. WM_SETTEXT alone does not send
        // EN_CHANGE for a multiline input.
        const auto editor=control(search.window,2210);
        send(editor,EM_SETSEL,0,-1);
        send(editor,EM_REPLACESEL,TRUE,reinterpret_cast<LPARAM>(L"<Noion>V=1,U=-9999,[Ar]=1;"));
        require(!IsWindowEnabled(control(search.window,2214)) && read_text(search.window,2216).empty(),
                "editing the input kept the previous JSON");
        calculate(search.window);
        require(read_report_json(read_text(search.window,2216)).object.at("status").text=="failed" &&
                read_text(search.window,2217).find(L"\u041d\u0435\u0442 \u0440\u0430\u0441\u0441\u0447\u0438\u0442\u0430\u043d\u043d\u044b\u0445 \u0442\u043e\u0447\u0435\u043a")!=std::wstring::npos,
                "failed calculation presented as partial");
        check(search.window,2215,false);
        require(IsWindowEnabled(control(search.window,2214)) && read_text(search.window,2216).find(L"PrC")==std::wstring::npos,
                "next job retained the previous format error");
        check(search.window,2215,true);
        set_text(search.window, 2209, L"Ar,He");
        set_text(search.window, 2210, L"<Noion<Inbibl>V=1,U=1719.82,(50%Ar),(50%He),FIX=Ar2-1;\r\n"
                                      L"Ar,300,6000,50,5,0,0,0,0,0,0;\r\nAr2,300,6000,100,5,0,0,0,0,0,0;\r\n"
                                      L"He,300,6000,45,5,0,0,0,0,0,0;\r\nENDEND");
        calculate(search.window);
        const auto private_uv = read_report_json(read_text(search.window, 2216));
        const auto& recovered = private_uv.object.at("points").array.at(0).object;
        require(recovered.at("status").text == "ok" && recovered.at("candidates").array.size() == 2 &&
                !recovered.at("warnings").array.empty() &&
                std::abs(recovered.at("result").object.at("tv_result").object.at("temperature_K").number -
                         999.99032) < .001, "GUI dropped a private V,U product on automatic range expansion");
        check(search.window, 2222, false);
        require(IsWindowEnabled(control(search.window, 2207)) && IsWindowEnabled(control(search.window, 2208)), "manual range fields not restored");
        set_text(search.window,2209,L"");
        set_text(search.window,2210,L"<Noion<Inbibl>P=.101325,T=1000,[H]=2;\r\nH,300,6000,40,5,0,0,0,0,0,0;\r\nH2,300,6000,60,7,0,0,0,0,0,0;\r\nENDEND");
        calculate(search.window);
        report=read_text(search.window,2216);
        require(report.find(L"\"status\":\"partial\"")!=std::wstring::npos &&
                report.find(L"user_supplied_astra_unverified")!=std::wstring::npos &&
                report.find(L"\"candidates\":[\"H\",\"H2\"]")!=std::wstring::npos,
                "Inbibl GUI snapshot or provenance missing");
        set_text(search.window, 2210, L"<Noion<Inbibl>P=.1,T=900,1050,[He]=1;\r\n"
                                      L"He,300,1000,40,5,0,0,0,0,0,0;\r\n"
                                      L"He,1000,2000,44,6,0,0,0,0,0,0;\r\nENDEND");
        calculate(search.window);
        const auto series_report = read_report_json(read_text(search.window, 2216));
        const auto& series_points = series_report.object.at("points").array;
        require(series_points.size() == 2, "GUI lost a requested temperature");
        for (size_t i = 0; i < series_points.size(); ++i) {
            const auto& fields = series_points[i].object;
            require(fields.at("status").text == "ok" && fields.at("value").number == (i == 0 ? 900 : 1050),
                    "GUI series point order or outcome incorrect");
            const auto& candidates = fields.at("candidates").array;
            require(candidates.size() == 1 && candidates.front().text == "He", "GUI automatic helium selection failed");
            const auto& rows = fields.at("astra_intervals").array;
            require(rows.size() == 2 && rows[i].object.at("active").type == 't' &&
                    rows[1-i].object.at("active").type == 'f', "GUI used the wrong temperature interval");
        }
        check_input_corrections(search.window);
        set_text(search.window, 2210, L"<Noion>P=.1,.2,T=1000,1500,(N0%He),(N1%Ar),N0=20,50,N1=80,50;");
        calculate(search.window);
        const auto mixture_grid = read_report_json(read_text(search.window, 2216));
        const auto& grid_points = mixture_grid.object.at("points").array;
        require(mixture_grid.object.at("status").text == "complete" && grid_points.size() == 8,
                "GUI did not calculate the full He/Ar grid");
        for (size_t i = 0; i < grid_points.size(); ++i) {
            const auto& point = grid_points[i].object;
            const auto& coordinates = point.at("parameters").object;
            const auto& fractions = point.at("composition").object.at("variables").object;
            require(coordinates.at("P").number == (i % 4 < 2 ? .1 : .2) &&
                    coordinates.at("T").number == (i % 2 == 0 ? 1000 : 1500) &&
                    fractions.at("N0").number == (i < 4 ? 20 : 50), "GUI mixed up grid coordinates or compositions");
        }
        set_text(search.window, 2210, L"<Noion<Inbibl>P=.1,T=300,(N0%He),(N1%Ar),N0=20,50,N1=80,50;\r\n"
                                      L"He,298,6000,40,5,0,0,0,0,0,0;\r\n"
                                      L"Ar,298,6000,42,6,0,0,0,0,0,0;\r\nENDEND");
        calculate(search.window);
        const auto private_mix = read_report_json(read_text(search.window, 2216));
        const auto& private_points = private_mix.object.at("points").array;
        require(private_mix.object.at("status").text == "partial" && private_points.size() == 2,
                "GUI lost a composition from the private catalog job");
        require(read_text(search.window, 2217).find(L"\u0412\u0441\u0435 \u0442\u043e\u0447\u043a\u0438 \u0440\u0430\u0441\u0441\u0447\u0438\u0442\u0430\u043d\u044b") != std::wstring::npos,
                "catalog warning was mistaken for a point error");
        for (size_t i = 0; i < private_points.size(); ++i) {
            const auto& point = private_points[i].object;
            require(point.at("status").text == "ok" && point.at("candidates").array.size() == 2,
                    "GUI failed to select the products from the private catalog");
            require(std::abs(point.at("element_moles").object.at("He").number - (i == 0 ? 49.9675 : 124.919)) < .001,
                    "GUI lost the helium inventory of the current mixture");
        }
        // Switching to an overlay can supply missing Ar. A closed table
        // must still report the missing amount for this N row only.
        for (bool supplement : {false, true}) {
            const std::wstring header = supplement ? L"<Noion<Incomp>" : L"<Noion<Inbibl>";
            const auto job = header + L"P=.1,T=1000,1500,(N0%Ar),(96.0052%He),N0=3.9948,0;\r\n"
                                      L"He,300,6000,40,5,0,0,0,0,0,0;\r\nEND";
            set_text(search.window, 2210, job.c_str());
            calculate(search.window);
            const auto doc = read_report_json(read_text(search.window, 2216));
            const auto& points = doc.object.at("points").array;
            require(points.size() == 4, "GUI lost a table composition after missing Ar");
            for (size_t i = 0; i < points.size(); ++i) {
                const auto& fields = points[i].object;
                const auto& products = fields.at("candidates").array;
                if (!supplement && i < 2) {
                    const auto& error = fields.at("error").text;
                    require(fields.at("status").text == "error" && !fields.count("result") &&
                            error.find(i ? "1500 " : "1000 ") != std::string::npos &&
                            error.find("Ar.") != std::string::npos && error.find(" 1 ") != std::string::npos &&
                            error.find("NASA") == std::string::npos, "GUI lost private table diagnostics");
                } else {
                    require(fields.at("status").text == "ok" && fields.count("result") &&
                            products.size() == (i < 2 ? 2 : 1), "GUI used the wrong table for an N row");
                    bool argon = false;
                    for (const auto& product : products) argon |= product.text == "Ar";
                    require(argon == (i < 2), "GUI selected Ar for the wrong mixture");
                }
            }
        }
        set_text(search.window, 2210, L"<Ion<\r\nIncomp<\r\nNoion>P=.1,T=5000,[He]=1,[Ar]=1;\r\n"
                                      L"He,200,6000,45,5,0,0,0,0,0,0;\r\n"
                                      L"Ar,200,6000,50,5,0,0,0,0,0,0;\r\nEND");
        calculate(search.window);
        const auto wrapped = read_report_json(read_text(search.window, 2216));
        const auto& neutral = wrapped.object.at("points").array.at(0).object;
        require(wrapped.object.at("input").object.at("ionized").type == 'f' &&
                neutral.at("status").text == "ok" && neutral.at("candidates").array.size() == 2,
                "GUI ignored Noion after a line break in the Incomp header");
        set_text(search.window, 2210, L"<Noion>P=.1,T=300,(50%He),(50%Kr);");
        calculate(search.window);
        const auto noble_mix = read_report_json(read_text(search.window, 2216));
        const auto& noble_products = noble_mix.object.at("points").array.at(0).object.at("result").object.at("species").array;
        require(noble_mix.object.at("status").text == "complete" && noble_products.size() == 2,
                "GUI did not select both noble gases");
        for (const auto& species : noble_products) {
            const auto& name = species.object.at("name").text;
            const double amount = species.object.at("amount_mol").number;
            require((name == "He" && std::abs(amount - 124.919) < .001) ||
                    (name == "Kr" && std::abs(amount - 5.96659) < .00001), "GUI He/Kr amount differs from DOS");
        }
        set_text(search.window, 2210, L"<Noion>P=.1,T=300,[Xe]=1;");
        calculate(search.window);
        const auto xenon = read_report_json(read_text(search.window, 2216));
        const auto& xenon_point = xenon.object.at("points").array.at(0).object;
        const auto& xenon_species = xenon_point.at("result").object.at("species").array;
        require(xenon.object.at("status").text == "partial", "GUI did not report the xenon catalog limitation");
        if (local_xenon) {
            require(xenon.object.at("thermodynamic_data").object.at("kind").text == "mixed_pinned_nasa_astra_unverified" &&
                    xenon_species.size() == 2, "GUI did not apply the installation's xenon data");
            bool dimer_found = false;
            for (const auto& species : xenon_species)
                if (species.object.at("name").text == "Xe2" && species.object.at("amount_mol").number > 0) dimer_found = true;
            require(dimer_found, "GUI did not automatically select Xe2");
            set_text(search.window, 2210, L"<Noion>P=.1,T=300,(N0%He),(N1%Xe),N0=20,50,N1=80,50;");
            calculate(search.window);
            const auto installed_mix = read_report_json(read_text(search.window, 2216));
            const auto& installed_points = installed_mix.object.at("points").array;
            require(installed_points.size() == 2, "GUI lost a composition with the installed xenon catalog");
            for (const auto& item : installed_points) {
                const auto& species = item.object.at("result").object.at("species").array;
                bool has_dimer = false;
                for (const auto& s : species)
                    if (s.object.at("name").text == "Xe2" && s.object.at("amount_mol").number > 0) has_dimer = true;
                require(species.size() == 3 && has_dimer, "GUI failed to use the installed Xe2 data for a mixture");
            }
        } else {
            require(xenon_species.size() == 1 && xenon_species[0].object.at("name").text == "Xe" &&
                    xenon_point.at("warnings").array.at(0).text.find("Xe2") != std::string::npos,
                    "GUI did not explain the missing Xe2 data");
        }
        // Verify a temporary Incomp replacement does not alter the NASA catalog
        // used by a later request in this same GUI process.
        set_text(search.window,2209,L"H2");
        const wchar_t* nasa_input=L"<Noion>P=.1,T=1500,[H]=2;";
        set_text(search.window,2210,nasa_input);
        calculate(search.window);
        const auto nasa_baseline=read_text(search.window,2216);
        require(nasa_baseline.find(L"\"status\":\"complete\"")!=std::wstring::npos &&
                nasa_baseline.find(L"NASA9_pinned")!=std::wstring::npos &&
                nasa_baseline.find(L"\"candidates\":[\"H2\"]")!=std::wstring::npos,
                "Incomp GUI NASA baseline missing");
        set_text(search.window,2210,L"<Noion<Incomp>P=.1,T=1500,[H]=2;\r\nH2,1000,2000,60,7,0,0,0,0,0,0;\r\nEND");
        calculate(search.window);
        report=read_text(search.window,2216);
        require(report.find(L"\"status\":\"partial\"")!=std::wstring::npos &&
                report.find(L"mixed_pinned_nasa_astra_unverified")!=std::wstring::npos &&
                report.find(L"\"species\":\"H2\",\"minimum_K\":1000,\"maximum_K\":2000,\"active\":true")!=std::wstring::npos,
                "Incomp GUI active replacement missing");
        set_text(search.window,2210,L"<Noion<Incomp>P=.1,T=999,[H]=2;\r\nH2,1000,2000,60,7,0,0,0,0,0,0;\r\nEND");
        calculate(search.window);
        report=read_text(search.window,2216);
        require(report.find(L"\"status\":\"partial\"")!=std::wstring::npos &&
                report.find(L"mixed_pinned_nasa_astra_unverified")!=std::wstring::npos &&
                report.find(L"\"species\":\"H2\",\"minimum_K\":1000,\"maximum_K\":2000,\"active\":false")!=std::wstring::npos,
                "Incomp GUI NASA fallback missing");
        // Check the source of a newly supplied gas in the automatic catalog.
        set_text(search.window,2209,L"");
        set_text(search.window,2210,L"<Noion<Incomp>P=.101325,T=1000,[H]=2;\r\nH,200,6000,40,5,0,0,0,0,0,0;\r\nH2,200,6000,60,7,0,0,0,0,0,2000;\r\nH3,800,1200,75,9,0,0,0,0,0,500;\r\nEND");
        calculate(search.window);
        report=read_text(search.window,2216);
        check_added_h3(report,"added",1);
        set_text(search.window,2210,L"<Noion<Incomp>P=.101325,T=1201,[H]=2;\r\nH,200,6000,40,5,0,0,0,0,0,0;\r\nH2,200,6000,60,7,0,0,0,0,0,2000;\r\nH3,800,1200,75,9,0,0,0,0,0,500;\r\nEND");
        calculate(search.window);
        report=read_text(search.window,2216);
        check_added_h3(report,"extrapolated",1);
        set_text(search.window,2210,L"<Noion<Incomp>P=.101325,T=1201,[H]=2;\r\n"
                                    L"H3,800,1200,75,9,0,0,0,0,0,500;\r\n"
                                    L"H3,1500,2000,75,9,0,0,0,0,0,500;\r\nEND");
        calculate(search.window);
        check_added_h3(read_text(search.window,2216),"omitted",2);
        set_text(search.window,2209,L"H2");
        set_text(search.window,2210,nasa_input);
        calculate(search.window);
        require(read_text(search.window,2216)==nasa_baseline,"Incomp changed later GUI NASA result");
        // A genuine failed second PA must preserve the first section and be
        // displayed as partial by the GUI, without changing the active desktop.
        set_text(search.window, 2207, L"1000");
        set_text(search.window, 2208, L"2200");
        set_text(search.window, 2209, L"N2");
        set_text(search.window, 2210, L"<Noion>P=.2,T=2000,PA=.1,.19999999998,.05,(100%N2);");
        calculate(search.window);
        report = read_text(search.window, 2216);
        require(report.find(L"\"status\":\"partial\"") != std::wstring::npos &&
                report.find(L"\"nozzle_condition_results\"") != std::wstring::npos &&
                report.find(L"\"status\":\"unattempted\"") != std::wstring::npos &&
                report.find(L"\"section_index\":0") != std::wstring::npos,
                "partial PA GUI JSON missing");
        require(read_text(search.window, 2217).find(L"\u043d\u0435\u043f\u043e\u043b\u043d\u044b\u0439") != std::wstring::npos,
                "partial PA GUI status missing");
        // A nonphysical pressure does not prevent later valid exits. The
        // skipped zero has its own status and consumes no section index.
        set_text(search.window,2209,L"");
        set_text(search.window,2210,L"<Noion>P=.2,T=2000,PA=.1,.2,0,.05,(100%N2);");
        calculate(search.window);
        report=read_text(search.window,2216);
        const auto outlets=report.find(L"\"nozzle_condition_results\":[");
        const auto first_exit=report.find(L"\"section_index\":0",outlets);
        const auto invalid_exit=report.find(L"\"status\":\"error\"",first_exit);
        const auto skipped_exit=report.find(L"\"status\":\"skipped\"",invalid_exit);
        const auto last_exit=report.find(L"\"section_index\":1",skipped_exit);
        require(last_exit!=std::wstring::npos && report.find(L"\"status\":\"unattempted\"",outlets)==std::wstring::npos &&
                read_text(search.window,2217).find(L"\u043d\u0435\u043f\u043e\u043b\u043d\u044b\u0439")!=std::wstring::npos,
                "GUI lost a valid exit after a rejected or skipped PA");
        // An Incomp discontinuity below two verified Frex exits must
        // affect only the cold middle request. Use extended job labels.
        {
            set_text(search.window,2207,L"300");
            set_text(search.window,2210,L"<Noion<Incomp<Frex>DATUM=X,VARX=1,P=.2,T=2000,"
                                        L"PA=.02,.009,.03,[He]=1,[Ar]=1;\r\n"
                                        L"He,600,2200,45,5,0,0,0,0,0,0;\r\nEND");
            calculate(search.window);
            report=read_text(search.window,2216);
            const auto requests=report.find(L"\"nozzle_condition_results\":[");
            const auto warm=report.find(L"\"section_index\":0",requests);
            const auto cold=report.find(L"\"status\":\"error\"",warm);
            const auto reason=report.find(L"600 \u041a \u0443 He",cold);
            const auto last=report.find(L"\"section_index\":1",reason);
            require(last!=std::wstring::npos && report.find(L"\"status\":\"partial\"")!=std::wstring::npos &&
                    report.find(L"DATUM \u043f\u0440\u043e\u0447\u0438\u0442\u0430\u043d\u043e \u043a\u0430\u043a DATA")!=std::wstring::npos &&
                    report.find(L"VARX \u043f\u0440\u043e\u0447\u0438\u0442\u0430\u043d\u043e \u043a\u0430\u043a VARIANT")!=std::wstring::npos,
                    "GUI lost a Frex exit or an Incomp diagnostic with extended job labels");
        }
        check_condensed_outlets(search.window);
        // Long request: verify the message loop stays responsive, cancellation,
        // repeated starts and edits do not publish stale output.
        set_text(search.window,2209,L"");
        set_text(search.window,2207,L"1000"); set_text(search.window,2208,L"4000");
        set_text(search.window,2210,L"<Ion><NoSol>P=4.5,I=-798.27,PA=.03,(100%H23.874N14.925O24.48Cl1.277Al7.412C10.821);");
        click(search.window,2213);
        require_running(search.window);
        click(search.window,2213); // ignored while worker is running
        require(!IsWindowEnabled(control(search.window,2213)),"repeat start changed running state");
        click(search.window,2223);
        wait_calculation(search.window);
        require(read_text(search.window,2217).find(L"\u0420\u0430\u0441\u0447\u0451\u0442 \u043e\u0442\u043c\u0435\u043d\u0451\u043d")!=std::wstring::npos,"cancellation status missing");
        report=read_text(search.window,2216);
        require(!report.empty(),"cancellation report missing");
        if(IsWindowEnabled(control(search.window,2214))) {
            require(report.find(L"\"status\":\"partial\"")!=std::wstring::npos ||
                    report.find(L"\"status\":\"failed\"")!=std::wstring::npos,
                    "saved cancellation result must be incomplete");
            require(report.find(L"cancel")!=std::wstring::npos,"saved cancellation reason missing");
        }
        click(search.window,2213);
        require_running(search.window);
        set_text(search.window,2210,L"<Noion>P=.1,T=3000,[H]=2,[O]=1;");
        // WM_SETTEXT on a multiline edit does not generate EN_CHANGE;
        // reproduce the notification generated by a user edit.
        send(search.window,WM_COMMAND,MAKEWPARAM(2210,EN_CHANGE),reinterpret_cast<LPARAM>(control(search.window,2210)));
        wait_calculation(search.window);
        require(read_text(search.window,2216).empty(),"edited input displayed stale result");
        calculate(search.window);
        require(read_text(search.window,2216).find(L"\"status\":\"complete\"")!=std::wstring::npos,"restart after edit failed");
        set_text(search.window,2210,L"<Ion><NoSol>P=4.5,I=-798.27,PA=.03,(100%H23.874N14.925O24.48Cl1.277Al7.412C10.821);");
        click(search.window,2213);
        require_running(search.window);
        send(search.window,WM_CLOSE,0,0,1000);
        require(WaitForSingleObject(cleanup.process.hProcess,15000)==WAIT_OBJECT_0,"close did not cancel and join worker");
        DWORD after_pid = 0; HWND after = GetForegroundWindow(); if (after) GetWindowThreadProcessId(after, &after_pid);
        std::cout << "isolated WS GUI passed; foreground before=" << foreground << " pid=" << foreground_pid
                  << ", after=" << after << " pid=" << after_pid << '\n';
        require(after == foreground && after_pid == foreground_pid, "foreground changed during test");
        return 0;
    } catch (const std::exception& e) { std::cerr << "isolated WS GUI failed: " << e.what() << '\n'; return 1; }
}
