#include "command.hpp"
#include "grid_view.hpp"
#include "dos_report.hpp"
#include "local_astra_catalog.hpp"
#include "calculation_budget.hpp"
#include <atomic>
#include <memory>
#include <thread>

#define NOMINMAX
#include <windows.h>
#include <commdlg.h>
#include <commctrl.h>
#include <shellapi.h>
#include <fstream>
#include <locale>
#include <cmath>
#include <optional>
#include <sstream>
#include <climits>
#include <iomanip>
#include <iterator>
#include <limits>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int temperature_id = 1001, pressure_id = 1002, composition_id = 1003;
constexpr int calculate_id = 1004, result_id = 1005, candidates_id = 1006;
constexpr int hp_id=1007, enthalpy_id=1008, min_id=1009, max_id=1010, table_id=1011, acid_id=1012;
constexpr int mode_id=1013, axis_id=1014, start_id=1015, end_id=1016, count_id=1017, map_a_id=1018, map_b_id=1019, threshold_id=1020, transport_id=1021;
constexpr int relax_id=1022, relax_tau_id=1023, relax_species_id=1024, relax_mobility_id=1025, relax_points_id=1026, relax_rtol_id=1027;
constexpr int grid_t_start_id=1028, grid_t_end_id=1029, grid_t_count_id=1030, grid_phase_id=1031, grid_plot_id=1032, grid_save_id=1033, grid_detail_id=1034;
constexpr int catalog_id=1035, materials_id=1036, thermo_path_id=1037, thermo_browse_id=1038, thermo_opt_in_id=1039;
constexpr int tabs_id=2000, advanced_json_id=2001;
constexpr int fuel_formula_id=2101, fuel_mass_id=2102, fuel_enthalpy_id=2103;
constexpr int oxidizer_formula_id=2104, oxidizer_mass_id=2105, oxidizer_enthalpy_id=2106;
constexpr int fuel_pressure_id=2107, fuel_min_id=2108, fuel_max_id=2109, fuel_candidates_id=2110;
constexpr int fuel_calculate_id=2111, fuel_save_id=2112, fuel_json_id=2113, fuel_report_id=2114, fuel_status_id=2115;
constexpr int state_formula_radio_id=2201, state_dos_radio_id=2202, state_formula_id=2203;
constexpr int state_pair_id=2204, state_pressure_id=2205, state_value_id=2206;
constexpr int state_min_id=2207, state_max_id=2208, state_candidates_id=2209, state_job_id=2210;
constexpr int state_encoding_id=2211, state_load_id=2212, state_calculate_id=2213;
constexpr struct { const wchar_t* label; const char* mode; } dos_file_encodings[] = {
    {L"Авто", "auto"}, {L"UTF-8", "utf8"}, {L"CP866", "cp866"}
};
constexpr int state_save_id=2214, state_json_id=2215, state_report_id=2216, state_status_id=2217;
constexpr int state_import_report_id=2218, state_ions_id=2219, state_pressure_label_id=2220, state_value_label_id=2221;
constexpr int state_shock_auto_id=2222, state_cancel_id=2223, state_save_job_id=2224;
constexpr int state_report_variant_id=2225;
constexpr UINT_PTR state_timer_id=31;
struct StateReports {
    std::string text, json, error;
    const std::string& content(bool as_json) const { return as_json ? json : text; }
};
StateReports state_reports;
struct StateWork {
    std::shared_ptr<ethermo::CancellationState> cancel=std::make_shared<ethermo::CancellationState>();
    std::atomic<bool> done{false};
    StateReports reports;
    bool complete=false, failed=false, all_points_ok=false, error=false;
    size_t generation=0;
};
std::shared_ptr<StateWork> state_work;
std::thread state_thread;
size_t state_generation=0, fuel_generation=0;
bool state_temperature_bounds_edited=false;
bool closing=false;
std::optional<ethermo::GridResult> current_grid;
std::string current_payload;
std::optional<ethermo::CommandOutput> advanced_output;
std::string fuel_text, fuel_json;
std::optional<ethermo::DosDecodedText> loaded_dos_document;
std::vector<ethermo::DosDecodedText> loaded_report_documents;
HFONT dos_font=nullptr;
std::vector<HWND> advanced_controls, fuel_controls, state_controls;
int active_page=0;
size_t selected_node=0;
void refresh_grid(HWND window);
void update_mode(HWND window);


std::wstring control_text(HWND parent, int id) {
    HWND control = GetDlgItem(parent, id);
    const int size = GetWindowTextLengthW(control);
    std::wstring text(static_cast<size_t>(size)+1, L'\0');
    GetWindowTextW(control, text.data(), size+1);
    text.resize(static_cast<size_t>(size));
    return text;
}

std::string utf8(const std::wstring& text) {
    if (text.empty()) return {};
    const int n = WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, text.data(),
                                      static_cast<int>(text.size()), nullptr, 0, nullptr, nullptr);
    if (!n) throw std::runtime_error("Invalid Unicode input");
    std::string result(static_cast<size_t>(n), '\0');
    WideCharToMultiByte(CP_UTF8, WC_ERR_INVALID_CHARS, text.data(), static_cast<int>(text.size()),
                        result.data(), n, nullptr, nullptr);
    return result;
}

std::wstring wide(const std::string& text) {
    if (text.empty()) return {};
    const int n = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, text.data(),
                                      static_cast<int>(text.size()), nullptr, 0);
    if (!n) return L"Error: invalid UTF-8 diagnostic";
    std::wstring result(static_cast<size_t>(n), L'\0');
    MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, text.data(),
                        static_cast<int>(text.size()), result.data(), n);
    return result;
}

std::string trim(std::string text) {
    const auto first = text.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) return {};
    return text.substr(first, text.find_last_not_of(" \t\r\n")-first+1);
}

void show_result(HWND window, const std::wstring& text) {
    HWND result=GetDlgItem(window,result_id);
    SendMessageW(result, EM_SETLIMITTEXT, static_cast<WPARAM>(0x7ffffffe), 0);
    if (!SetWindowTextW(result,text.c_str()) || GetWindowTextLengthW(result)!=static_cast<int>(text.size())) {
        SetWindowTextW(result,L"Error: result is too large to display completely");
    }
}
std::wstring display_lines(const std::string& text) {
    std::wstring result=wide(text), fixed; fixed.reserve(result.size()+64);
    for (size_t i=0;i<result.size();++i) {
        if (result[i]==L'\n' && (i==0 || result[i-1]!=L'\r')) fixed+=L'\r';
        fixed+=result[i];
    }
    return fixed;
}
ethermo::DosDecodedText current_dos_document(HWND window) {
    const auto editor = control_text(window,state_job_id);
    // A multiline Win32 edit can receive WM_SETTEXT without sending EN_CHANGE.
    if (loaded_dos_document && editor == display_lines(loaded_dos_document->text))
        return *loaded_dos_document;
    loaded_dos_document.reset();
    SendDlgItemMessageW(window,state_report_variant_id,CB_SETCURSEL,static_cast<WPARAM>(-1),0);
    std::wstring normalized;
    normalized.reserve(editor.size());
    for (size_t i = 0; i < editor.size(); ++i) {
        if (editor[i] == L'\r' && i+1 < editor.size() && editor[i+1] == L'\n') continue;
        normalized += editor[i];
    }
    return ethermo::decode_dos_document(utf8(normalized),"utf8");
}
void show_advanced_output(HWND window, ethermo::CommandOutput output) {
    advanced_output=std::move(output);
    const bool json=IsDlgButtonChecked(window,advanced_json_id)==BST_CHECKED;
    show_result(window,display_lines(json?advanced_output->text:ethermo::command_report(*advanced_output)));
}
void add_lines(std::vector<std::string>& args, const std::string& value, const char* key) {
    size_t start=0;
    while(start<=value.size()) {
        const auto end=value.find('\n',start);
        const auto line=trim(value.substr(start,end==std::string::npos?end:end-start));
        if(!line.empty()) { args.push_back(key); args.push_back(line); }
        if(end==std::string::npos) break;
        start=end+1;
    }
}
bool import_enabled(HWND window) { return IsDlgButtonChecked(window,thermo_opt_in_id)==BST_CHECKED; }
void append_import(HWND window, std::vector<std::string>& args) {
    if (import_enabled(window)) { args.push_back("--thermo-file"); args.push_back(utf8(control_text(window,thermo_path_id))); }
}
void catalog_action(HWND window, bool materials) {
    current_grid.reset(); current_payload.clear(); advanced_output.reset(); selected_node=0;
    SetDlgItemTextW(window,grid_detail_id,L""); InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE);
    SetDlgItemTextW(window,result_id,L"");
    try {
        std::vector<std::string> args{materials ? "--materials" : "--catalog"};
        if (!materials) append_import(window,args);
        show_advanced_output(window,ethermo::execute_command(args,ethermo::nasa_species()));
    } catch (const std::exception& e) { show_result(window,wide(std::string("Error: ")+e.what())); }
}
void browse_thermo(HWND window) {
    std::wstring path(32768,L'\0');
    OPENFILENAMEW dialog{}; dialog.lStructSize=sizeof(dialog); dialog.hwndOwner=window;
    dialog.lpstrFilter=L"NASA9 (*.txt)\0*.txt\0All files (*.*)\0*.*\0\0";
    dialog.lpstrFile=path.data(); dialog.nMaxFile=static_cast<DWORD>(path.size());
    dialog.Flags=OFN_FILEMUSTEXIST|OFN_PATHMUSTEXIST|OFN_NOCHANGEDIR;
    if (GetOpenFileNameW(&dialog)) SetDlgItemTextW(window,thermo_path_id,path.c_str());
    else if (CommDlgExtendedError()!=0) show_result(window,L"Error: file selection failed");
}
void calculate(HWND window) {
    current_grid.reset(); current_payload.clear(); advanced_output.reset(); selected_node=0;
    SetDlgItemTextW(window,grid_detail_id,L""); InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE);
    SetDlgItemTextW(window, result_id, L"");
    try {
        const auto selected_mode=SendDlgItemMessageW(window,mode_id,CB_GETCURSEL,0,0);
        const auto selected_relax=SendDlgItemMessageW(window,relax_id,CB_GETCURSEL,0,0);
        const auto selected_transport=SendDlgItemMessageW(window,transport_id,CB_GETCURSEL,0,0);
        if (import_enabled(window) && (selected_mode!=0 || selected_relax!=0 || selected_transport!=0))
            throw std::runtime_error("User NASA9 import is available only for single TP/HP without transport or relaxation");
        if(selected_mode==3) {
            update_mode(window);
            std::vector<std::string> args{"--binary-grid","--map-a",trim(utf8(control_text(window,map_a_id))),"--map-b",trim(utf8(control_text(window,map_b_id))),
                "--map-x-start",trim(utf8(control_text(window,start_id))),"--map-x-end",trim(utf8(control_text(window,end_id))),"--map-count",trim(utf8(control_text(window,count_id))),
                "--grid-t-start",trim(utf8(control_text(window,grid_t_start_id))),"--grid-t-end",trim(utf8(control_text(window,grid_t_end_id))),"--grid-t-count",trim(utf8(control_text(window,grid_t_count_id))),
                "--pressure-pa",trim(utf8(control_text(window,pressure_id))),"--phase-threshold-mol",trim(utf8(control_text(window,threshold_id)))};
            const auto candidate_text=trim(utf8(control_text(window,candidates_id)));
            if(!candidate_text.empty()) args.insert(args.end(),{"--candidates",candidate_text});
            const auto output=ethermo::execute_command(args,ethermo::nasa_species());
            current_payload=output.text; current_grid=output.grid;
            show_advanced_output(window,output); refresh_grid(window); return;
        }
        const auto relax=SendDlgItemMessageW(window,relax_id,CB_GETCURSEL,0,0);
        if(relax==1) {
            std::vector<std::string> args{"--relax","--temperature",trim(utf8(control_text(window,temperature_id))),
                "--pressure-pa",trim(utf8(control_text(window,pressure_id))),"--relax-tau",trim(utf8(control_text(window,relax_tau_id))),
                "--relax-points",trim(utf8(control_text(window,relax_points_id)))};
            const auto tolerance=trim(utf8(control_text(window,relax_rtol_id)));
            if(!tolerance.empty()) args.insert(args.end(),{"--relax-rtol",tolerance});
            add_lines(args,utf8(control_text(window,relax_species_id)),"--relax-species");
            add_lines(args,utf8(control_text(window,relax_mobility_id)),"--mobility");
            show_advanced_output(window,ethermo::execute_command(args,ethermo::nasa_species()));
            return;
        }
        if(relax!=0) throw std::runtime_error("Choose conditional relaxation mode");
        const auto mode=SendDlgItemMessageW(window,mode_id,CB_GETCURSEL,0,0);
        const auto axis=SendDlgItemMessageW(window,axis_id,CB_GETCURSEL,0,0);
        const bool hp=mode==1 ? axis==2 : mode==2 ? false : IsDlgButtonChecked(window,hp_id)==BST_CHECKED;
        std::vector<std::string> args;
        const auto candidate_text=trim(utf8(control_text(window, candidates_id)));
        if(!candidate_text.empty()) args.insert(args.end(),{"--candidates",candidate_text});
        if(mode!=1 || axis==0) { args.push_back("--pressure-pa"); args.push_back(trim(utf8(control_text(window, pressure_id)))); }
        if(hp) {
            args.insert(args.end(), {"--t-min",trim(utf8(control_text(window,min_id))),"--t-max",trim(utf8(control_text(window,max_id)))});
            if(IsDlgButtonChecked(window,table_id)==BST_CHECKED) args.push_back("--use-user-enthalpies");
            else { args.push_back("--enthalpy-j"); args.push_back(trim(utf8(control_text(window,enthalpy_id)))); }
            if(IsDlgButtonChecked(window,acid_id)==BST_CHECKED) args.push_back("--assume-additive-acid");
        } else if(mode!=1 || axis==1) { args.push_back("--temperature"); args.push_back(trim(utf8(control_text(window,temperature_id)))); }
        if(mode==1) {
            static const char* axes[]={"tp-temperature","tp-pressure","hp-pressure"};
            if(axis<0 || axis>2) throw std::runtime_error("Choose series axis");
            args.insert(args.end(),{"--series-axis",axes[axis],"--series-start",trim(utf8(control_text(window,start_id))),"--series-end",trim(utf8(control_text(window,end_id))),"--series-count",trim(utf8(control_text(window,count_id)))});
        } else if(mode==2) {
            args.insert(args.end(),{"--binary-map","--map-a",trim(utf8(control_text(window,map_a_id))),"--map-b",trim(utf8(control_text(window,map_b_id))),"--map-x-start",trim(utf8(control_text(window,start_id))),"--map-x-end",trim(utf8(control_text(window,end_id))),"--map-count",trim(utf8(control_text(window,count_id))),"--phase-threshold-mol",trim(utf8(control_text(window,threshold_id)))});
        }
        const auto text = utf8(control_text(window, composition_id));
        size_t start = 0;
        while (mode!=2 && start <= text.size()) {
            const auto end = text.find('\n', start);
            const auto line = trim(text.substr(start, end == std::string::npos ? end : end-start));
            if (!line.empty()) {
                if (line.rfind("species:", 0) == 0) {
                    args.push_back("--species"); args.push_back(trim(line.substr(8)));
                } else if (line.rfind("element:", 0) == 0) {
                    args.push_back("--element"); args.push_back(trim(line.substr(8)));
                } else if (line.rfind("mass:", 0) == 0) {
                    args.push_back("--mass"); args.push_back(trim(line.substr(5)));
                } else throw std::runtime_error("Input lines must begin with species:, element: or mass:");
            }
            if (end == std::string::npos) break;
            start = end+1;
        }
        const auto transport=SendDlgItemMessageW(window,transport_id,CB_GETCURSEL,0,0);
        if(transport==1 || transport==2) args.insert(args.end(),{"--transport",transport==1?"strict":"estimate"});
        else if(transport!=0) throw std::runtime_error("Choose transport policy");
        append_import(window,args);
        const auto& data = ethermo::nasa_species();
        show_advanced_output(window,ethermo::execute_command(args, data));
    } catch (const std::exception& e) {
        const auto message = wide(std::string("Error: ")+e.what());
        show_result(window, message);
    }
}

void label(HWND parent, const wchar_t* text, int x, int y, int width) {
    CreateWindowW(L"STATIC", text, WS_CHILD|WS_VISIBLE, x, y, width, 20, parent, nullptr, nullptr, nullptr);
}

void edit(HWND parent, int id, const wchar_t* value, int x, int y, int width, int height, DWORD flags) {
    HWND h = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", value,
        WS_CHILD|WS_VISIBLE|WS_TABSTOP|flags, x, y, width, height, parent,
        reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)), nullptr, nullptr);
    SendMessageW(h, WM_SETFONT, reinterpret_cast<WPARAM>(GetStockObject(DEFAULT_GUI_FONT)), TRUE);
}

// Dimensions are logical pixels: Windows scales the window on DPI-virtualized displays.
constexpr int content_width = 760, content_height = 1714;
int scroll_x = 0, scroll_y = 0;
void update_scrollbars(HWND window) {
    RECT client{}; GetClientRect(window, &client);
    const int width = std::max(0L, client.right-client.left);
    const int height = std::max(0L, client.bottom-client.top);
    const int next_x = std::min(scroll_x, std::max(0, content_width-width));
    const int next_y = std::min(scroll_y, std::max(0, content_height-height));
    SCROLLINFO horizontal{sizeof(SCROLLINFO), SIF_RANGE|SIF_PAGE|SIF_POS, 0, content_width-1, static_cast<UINT>(width), next_x, 0};
    SCROLLINFO vertical{sizeof(SCROLLINFO), SIF_RANGE|SIF_PAGE|SIF_POS, 0, content_height-1, static_cast<UINT>(height), next_y, 0};
    SetScrollInfo(window, SB_HORZ, &horizontal, TRUE);
    SetScrollInfo(window, SB_VERT, &vertical, TRUE);
    if (scroll_x != next_x || scroll_y != next_y)
        ScrollWindowEx(window, scroll_x-next_x, scroll_y-next_y, nullptr, nullptr, nullptr, nullptr, SW_SCROLLCHILDREN|SW_INVALIDATE);
    scroll_x=next_x; scroll_y=next_y;
    RedrawWindow(window,nullptr,nullptr,RDW_INVALIDATE|RDW_ERASE|RDW_ALLCHILDREN|RDW_UPDATENOW);
}
void scroll(HWND window, int bar, int action, int thumb) {
    SCROLLINFO info{sizeof(SCROLLINFO), SIF_ALL};
    if (!GetScrollInfo(window, bar, &info)) return;
    int& current = bar == SB_HORZ ? scroll_x : scroll_y;
    int next=current;
    switch(action) {
    case SB_LINEUP: next-=25; break; case SB_LINEDOWN: next+=25; break;
    case SB_PAGEUP: next-=static_cast<int>(info.nPage); break;
    case SB_PAGEDOWN: next+=static_cast<int>(info.nPage); break;
    case SB_THUMBTRACK: case SB_THUMBPOSITION: next=thumb; break;
    case SB_TOP: next=info.nMin; break; case SB_BOTTOM: next=info.nMax; break;
    default: return;
    }
    next=std::max(info.nMin,std::min(next,std::max(info.nMin,info.nMax-static_cast<int>(info.nPage)+1)));
    const int delta=current-next; current=next; SetScrollPos(window,bar,next,TRUE);
    ScrollWindowEx(window,bar==SB_HORZ?delta:0,bar==SB_VERT?delta:0,nullptr,nullptr,nullptr,nullptr,SW_SCROLLCHILDREN|SW_INVALIDATE);
    RedrawWindow(window,nullptr,nullptr,RDW_INVALIDATE|RDW_ERASE|RDW_ALLCHILDREN|RDW_UPDATENOW);
}


void update_mode(HWND window) {
    const bool grid=SendDlgItemMessageW(window,mode_id,CB_GETCURSEL,0,0)==3;
    for(int id : {hp_id,enthalpy_id,min_id,max_id,table_id,acid_id,relax_id,relax_tau_id,relax_species_id,relax_mobility_id,relax_points_id,relax_rtol_id,transport_id}) EnableWindow(GetDlgItem(window,id),!grid);
    for(int id : {grid_t_start_id,grid_t_end_id,grid_t_count_id,grid_phase_id,grid_save_id}) EnableWindow(GetDlgItem(window,id),grid);
}
void refresh_grid(HWND window) {
    if(!current_grid) { SetDlgItemTextW(window,grid_detail_id,L"Нет рассчитанной карты"); InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE); return; }
    auto view=ethermo::grid_view::make_view(*current_grid,trim(utf8(control_text(window,grid_phase_id))));
    if(!view.error.empty()) SetDlgItemTextW(window,grid_detail_id,wide(view.error).c_str());
    else if(!view.nodes.empty()) {selected_node=std::min(selected_node,view.nodes.size()-1);SetDlgItemTextW(window,grid_detail_id,wide(ethermo::grid_view::node_detail(view.nodes[selected_node])).c_str());}
    InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE);
}
void save_grid(HWND window) {
    if(current_payload.empty()) {SetDlgItemTextW(window,grid_detail_id,L"Нет результата для сохранения");return;}
    wchar_t path[32768]{}; OPENFILENAMEW dialog{};dialog.lStructSize=sizeof(dialog);dialog.hwndOwner=window;dialog.lpstrFilter=L"JSON (*.json)\0*.json\0Все файлы\0*.*\0\0";dialog.lpstrFile=path;dialog.nMaxFile=32768;dialog.lpstrDefExt=L"json";dialog.Flags=OFN_OVERWRITEPROMPT|OFN_PATHMUSTEXIST|OFN_NOCHANGEDIR;
    if(!GetSaveFileNameW(&dialog)) {SetDlgItemTextW(window,grid_detail_id,CommDlgExtendedError()?L"Ошибка диалога сохранения":L"Сохранение отменено");return;}
    const auto status=ethermo::grid_view::save_utf8(std::filesystem::path(path),current_payload);
    SetDlgItemTextW(window,grid_detail_id,status==ethermo::grid_view::SaveStatus::saved?L"JSON сохранён (UTF-8)":L"Ошибка записи JSON; результат сохранён в памяти");
}
void draw_grid_marker(HDC dc,int x,int y,const ethermo::grid_view::Style& style) {
    const COLORREF color=RGB(style.color.red,style.color.green,style.color.blue);
    HPEN pen=CreatePen(PS_SOLID,2,color); auto oldpen=SelectObject(dc,pen);
    HBRUSH fill=style.filled?CreateSolidBrush(color):nullptr;
    auto oldbrush=SelectObject(dc,fill?static_cast<HGDIOBJ>(fill):GetStockObject(HOLLOW_BRUSH));
    if(style.shape==ethermo::grid_view::Shape::cross){MoveToEx(dc,x-4,y-4,nullptr);LineTo(dc,x+5,y+5);MoveToEx(dc,x-4,y+4,nullptr);LineTo(dc,x+5,y-5);}
    else if(style.shape==ethermo::grid_view::Shape::diamond){POINT poly[]={{x,y-5},{x+5,y},{x,y+5},{x-5,y}};Polygon(dc,poly,4);}
    else Ellipse(dc,x-4,y-4,x+5,y+5);
    SelectObject(dc,oldbrush);SelectObject(dc,oldpen);if(fill)DeleteObject(fill);DeleteObject(pen);
}
LRESULT CALLBACK plot_procedure(HWND plot,UINT message,WPARAM wp,LPARAM lp) {
    HWND parent=GetParent(plot);
    if(message==WM_GETDLGCODE) return DLGC_WANTARROWS;
    if(message==WM_PAINT) {
        PAINTSTRUCT ps{};HDC dc=BeginPaint(plot,&ps);RECT r{};GetClientRect(plot,&r);FillRect(dc,&r,reinterpret_cast<HBRUSH>(COLOR_WINDOW+1));
        SetBkMode(dc,TRANSPARENT); SelectObject(dc,GetStockObject(DEFAULT_GUI_FONT));
        if(!current_grid) {TextOutW(dc,15,15,L"Нет рассчитанной карты",21);EndPaint(plot,&ps);return 0;}
        auto view=ethermo::grid_view::make_view(*current_grid,trim(utf8(control_text(parent,grid_phase_id))));
        if(!view.error.empty()) {auto text=wide(view.error);TextOutW(dc,15,15,text.c_str(),static_cast<int>(text.size()));EndPaint(plot,&ps);return 0;}
        std::wostringstream title;title<<L"Дискретные узлы: "<<control_text(parent,grid_phase_id)<<L"; p="<<current_grid->request.pressure_Pa<<L" Pa; порог="<<current_grid->request.phase_threshold_mol<<L" mol";auto text=title.str();TextOutW(dc,8,4,text.c_str(),static_cast<int>(text.size()));
        {int legend_x=13;for(const auto& entry:ethermo::grid_view::legend()) {draw_grid_marker(dc,legend_x,33,entry.marker_style);const int len=lstrlenW(entry.text);TextOutW(dc,legend_x+9,25,entry.text,len);SIZE size{};GetTextExtentPoint32W(dc,entry.text,len,&size);legend_x+=size.cx+27;}}
        TextOutW(dc,8,48,L"T, K ↑",6);auto w=r.right-r.left,h=r.bottom-r.top;
        const int axis_left=85, axis_top=80, axis_right=std::max(axis_left,static_cast<int>(w)-25), axis_bottom=std::max(axis_top,static_cast<int>(h)-50);
        MoveToEx(dc,axis_left,axis_bottom,nullptr);LineTo(dc,axis_right,axis_bottom);MoveToEx(dc,axis_left,axis_bottom,nullptr);LineTo(dc,axis_left,axis_top);
        {const wchar_t* label=L"x компонента B →";TextOutW(dc,std::max(80L,w/2-50),h-22,label,lstrlenW(label));}
        auto label_text=[](double value){std::wostringstream o;o<<std::setprecision(5)<<value;return o.str();};
        auto x_label=[&](double value,int x){auto label=label_text(value);SIZE size{};GetTextExtentPoint32W(dc,label.c_str(),static_cast<int>(label.size()),&size);TextOutW(dc,x-size.cx/2,axis_bottom+5,label.c_str(),static_cast<int>(label.size()));};
        auto t_label=[&](double value,int y){auto label=label_text(value);SIZE size{};GetTextExtentPoint32W(dc,label.c_str(),static_cast<int>(label.size()),&size);TextOutW(dc,std::max(0L,static_cast<LONG>(axis_left)-size.cx-8),y-size.cy/2,label.c_str(),static_cast<int>(label.size()));};
        if(!current_grid->x_axis.empty()) {auto first=ethermo::grid_view::position(0,0,view.t_count,view.x_count,w,h);x_label(current_grid->x_axis.front(),first.x);if(view.x_count>1){auto last=ethermo::grid_view::position(0,view.x_count-1,view.t_count,view.x_count,w,h);x_label(current_grid->x_axis.back(),last.x);}}
        if(!current_grid->temperature_axis_K.empty()) {auto first=ethermo::grid_view::position(0,0,view.t_count,view.x_count,w,h);t_label(current_grid->temperature_axis_K.front(),first.y);if(view.t_count>1){auto last=ethermo::grid_view::position(view.t_count-1,0,view.t_count,view.x_count,w,h);t_label(current_grid->temperature_axis_K.back(),last.y);}}
        if((view.x_count>1 && (axis_right-axis_left)/static_cast<int>(view.x_count-1)<10) || (view.t_count>1 && (axis_bottom-axis_top)/static_cast<int>(view.t_count-1)<10)) {const wchar_t* warning=L"Маркеры могут пересекаться: выбирайте стрелками, полный JSON доступен";TextOutW(dc,200,h-43,warning,lstrlenW(warning));}
        for(const auto& n:view.nodes) {
            auto pt=ethermo::grid_view::position(n.t_index,n.x_index,view.t_count,view.x_count,w,h);
            draw_grid_marker(dc,pt.x,pt.y,ethermo::grid_view::style(n.marker));
            if(n.index==selected_node) {auto oldbrush=SelectObject(dc,GetStockObject(HOLLOW_BRUSH));Rectangle(dc,pt.x-7,pt.y-7,pt.x+8,pt.y+8);SelectObject(dc,oldbrush);}
        } EndPaint(plot,&ps);return 0;
    }
    if((message==WM_LBUTTONDOWN || message==WM_KEYDOWN) && current_grid) {
        auto view=ethermo::grid_view::make_view(*current_grid,trim(utf8(control_text(parent,grid_phase_id)))); if(view.nodes.empty())return 0;
        if(message==WM_LBUTTONDOWN) {SetFocus(plot);RECT r{};GetClientRect(plot,&r);int x=static_cast<short>(LOWORD(lp)),y=static_cast<short>(HIWORD(lp));long long best=LLONG_MAX;for(const auto& n:view.nodes){auto pt=ethermo::grid_view::position(n.t_index,n.x_index,view.t_count,view.x_count,r.right,r.bottom);long long dx=x-pt.x,dy=y-pt.y,d=dx*dx+dy*dy;if(d<best){best=d;selected_node=n.index;}}}
        else {auto& n=view.nodes[std::min(selected_node,view.nodes.size()-1)];unsigned ti=n.t_index,xi=n.x_index;if(wp==VK_LEFT&&xi) --xi;else if(wp==VK_RIGHT&&xi+1<view.x_count) ++xi;else if(wp==VK_UP&&ti+1<view.t_count) ++ti;else if(wp==VK_DOWN&&ti) --ti;else return DefWindowProcW(plot,message,wp,lp);selected_node=ti*view.x_count+xi;}
        refresh_grid(parent);return 0;
    }
    return DefWindowProcW(plot,message,wp,lp);
}
BOOL CALLBACK shift_existing(HWND child,LPARAM param) { HWND parent=reinterpret_cast<HWND>(param);RECT r{};GetWindowRect(child,&r);MapWindowPoints(nullptr,parent,reinterpret_cast<POINT*>(&r),2);if(r.top>=565)SetWindowPos(child,nullptr,r.left,r.top+600,0,0,SWP_NOSIZE|SWP_NOZORDER|SWP_NOACTIVATE);return TRUE; }

struct PageControl { HWND handle; int x,y,width,height; bool report; };
std::vector<PageControl> fuel_layout, state_layout;
struct ChildCollection { HWND parent; std::vector<HWND>* children; };
BOOL CALLBACK collect_child(HWND child, LPARAM value) {
    auto& collection=*reinterpret_cast<ChildCollection*>(value);
    if(GetParent(child)==collection.parent) collection.children->push_back(child); return TRUE;
}
BOOL CALLBACK shift_for_tabs(HWND child, LPARAM value) {
    HWND parent=reinterpret_cast<HWND>(value); RECT r{}; GetWindowRect(child,&r);
    if(GetParent(child)!=parent) return TRUE;
    MapWindowPoints(nullptr,parent,reinterpret_cast<POINT*>(&r),2);
    SetWindowPos(child,nullptr,r.left,r.top+34,0,0,SWP_NOSIZE|SWP_NOZORDER|SWP_NOACTIVATE); return TRUE;
}
HWND page_control(HWND parent, std::vector<PageControl>& layout, std::vector<HWND>& group,
                  const wchar_t* type, const wchar_t* text, int id, DWORD style,
                  int x,int y,int width,int height,bool report=false) {
    const DWORD ex=wcscmp(type,L"EDIT")==0 ? WS_EX_CLIENTEDGE : 0;
    HWND h=CreateWindowExW(ex,type,text,WS_CHILD|WS_VISIBLE|style,x,y,width,height,parent,
                           reinterpret_cast<HMENU>(static_cast<INT_PTR>(id)),nullptr,nullptr);
    HGDIOBJ font=GetStockObject(DEFAULT_GUI_FONT);
    if(report || id==state_job_id) font=dos_font?reinterpret_cast<HGDIOBJ>(dos_font):GetStockObject(ANSI_FIXED_FONT);
    SendMessageW(h,WM_SETFONT,reinterpret_cast<WPARAM>(font),TRUE);
    if(wcscmp(type,L"EDIT")==0) SendMessageW(h,EM_SETLIMITTEXT,0x7ffffffe,0);
    group.push_back(h); layout.push_back({h,x,y,width,height,report}); return h;
}
void page_layout(HWND window, const std::vector<PageControl>& controls) {
    RECT r{}; GetClientRect(window,&r); const int width=std::max(720L,r.right);
    for (const auto& c:controls) {
        const int x=static_cast<int>(static_cast<long long>(c.x)*width/960);
        const int w=std::max(20,static_cast<int>(static_cast<long long>(c.width)*width/960));
        const int h=c.report?std::max(100,static_cast<int>(r.bottom)-c.y-12):c.height;
        MoveWindow(c.handle,x,c.y,w,h,TRUE);
    }
}
void render_simple(HWND window, bool fuel) {
    const int report=fuel?fuel_report_id:state_report_id, json=fuel?fuel_json_id:state_json_id;
    const bool as_json=IsDlgButtonChecked(window,json)==BST_CHECKED;
    const auto& content=fuel ? (as_json && !fuel_json.empty() ? fuel_json : fuel_text)
                             : state_reports.content(as_json);
    if(!fuel) EnableWindow(GetDlgItem(window,state_save_id),!content.empty());
    const auto value=display_lines(!fuel && content.empty() ? state_reports.error : content);
    HWND edit=GetDlgItem(window,report);
    if(!SetWindowTextW(edit,value.c_str()) || GetWindowTextLengthW(edit)!=static_cast<int>(value.size())) {
        SetWindowTextW(edit,L"Ошибка отображения полного отчёта; результат сохранён в памяти.");
    }
}
void invalidate_simple(HWND window, bool fuel) {
    const int report=fuel?fuel_report_id:state_report_id, save=fuel?fuel_save_id:state_save_id;
    if(!GetDlgItem(window,report)) return;
    if(fuel) {++fuel_generation; fuel_text.clear();fuel_json.clear();} else {++state_generation; if(state_work) state_work->cancel->cancel(); state_reports={};}
    render_simple(window,fuel);EnableWindow(GetDlgItem(window,save),FALSE);
    SetDlgItemTextW(window,fuel?fuel_status_id:state_status_id,L"Данные изменены — выполните расчёт заново.");
}
void update_state_mode(HWND window) {
    const bool dos=IsDlgButtonChecked(window,state_dos_radio_id)==BST_CHECKED;
    for(int id:{state_formula_id,state_pair_id,state_pressure_id,state_value_id,state_ions_id}) EnableWindow(GetDlgItem(window,id),!dos);
    for(int id:{state_job_id,state_encoding_id,state_load_id,state_import_report_id,state_shock_auto_id,state_save_job_id}) EnableWindow(GetDlgItem(window,id),dos);
    EnableWindow(GetDlgItem(window,state_report_variant_id),dos && loaded_report_documents.size()>1);
    const auto pair=SendDlgItemMessageW(window,state_pair_id,CB_GETCURSEL,0,0);
    const bool manual_range = dos ? IsDlgButtonChecked(window,state_shock_auto_id)!=BST_CHECKED
                                  : pair!=0 && pair!=2;
    for(int id:{state_min_id,state_max_id}) EnableWindow(GetDlgItem(window,id),manual_range);
}
std::vector<std::string> candidates(HWND window,int id) {
    const auto list=utf8(control_text(window,id)); std::vector<std::string> result;
    if(trim(list).empty()) return result;
    size_t start=0;
    do {const auto end=list.find(',',start); auto name=trim(list.substr(start,end==std::string::npos?end:end-start));
        if(name.empty()) throw std::runtime_error("Список возможных продуктов содержит пустое имя");
        result.push_back(name); if(end==std::string::npos) break; start=end+1;
    } while(start<=list.size());
    return result;
}
double field_number(HWND window,int id) {
    const auto s=trim(utf8(control_text(window,id))); std::istringstream input(s); input.imbue(std::locale::classic());
    double value{}; if(s.empty() || !(input>>value) || !(input>>std::ws).eof() || !std::isfinite(value))
        throw std::runtime_error("Введите конечное число с точкой в каждом числовом поле");
    return value;
}
std::string json_string(const std::string& value) {
    static constexpr char hex[]="0123456789abcdef";
    std::string out="\"";
    for (unsigned char c : value) {
        if (c=='"' || c=='\\') { out+='\\'; out+=static_cast<char>(c); }
        else if (c<0x20) { out+="\\u00"; out+=hex[c>>4]; out+=hex[c&15]; }
        else out+=static_cast<char>(c);
    }
    return out+'"';
}
std::string fuel_result_json(const std::string& result,const std::string& f,double fm,double fh,
                             const std::string& o,double om,double oh,double p,double lo,double hi,
                             const std::vector<std::string>& names) {
    for (double x : {fm,fh,om,oh,p,lo,hi}) if (!std::isfinite(x)) throw std::runtime_error("Non-finite fuel JSON input");
    const auto end=result.find_last_not_of(" \t\r\n");
    if (end==std::string::npos || result.front()!='{' || result[end]!='}') throw std::runtime_error("Invalid HP result for fuel JSON");
    std::ostringstream s; s.imbue(std::locale::classic()); s<<std::setprecision(std::numeric_limits<double>::max_digits10);
    s<<result.substr(0,end)<<",\"fuel_input\":{\"fuel\":{\"formula\":"<<json_string(f)<<",\"mass_kg\":"<<fm
     <<",\"enthalpy_kJ_kg\":"<<fh<<"},\"oxidizer\":{\"formula\":"<<json_string(o)<<",\"mass_kg\":"<<om
     <<",\"enthalpy_kJ_kg\":"<<oh<<"},\"pressure_MPa\":"<<p<<",\"Tmin_K\":"<<lo<<",\"Tmax_K\":"<<hi<<",\"candidates\":[";
    for (size_t i=0;i<names.size();++i) { if(i) s<<','; s<<json_string(names[i]); }
    s<<"],\"warnings\":[\"Source, phase, temperature and reference of the entered enthalpies are unknown and unverified.\"]}}";
    if(!s) throw std::runtime_error("Unable to serialize fuel JSON");
    return s.str();
}
void calculate_fuel(HWND window) {
    ++fuel_generation;
    fuel_text.clear(); fuel_json.clear(); render_simple(window,true);
    EnableWindow(GetDlgItem(window,fuel_save_id),FALSE); SetDlgItemTextW(window,fuel_status_id,L"Выполняется расчёт…"); UpdateWindow(window);
    try {
        const auto f=trim(utf8(control_text(window,fuel_formula_id))), o=trim(utf8(control_text(window,oxidizer_formula_id)));
        const double fm=field_number(window,fuel_mass_id), fh=field_number(window,fuel_enthalpy_id);
        const double om=field_number(window,oxidizer_mass_id), oh=field_number(window,oxidizer_enthalpy_id);
        const double p=field_number(window,fuel_pressure_id), lo=field_number(window,fuel_min_id), hi=field_number(window,fuel_max_id);
        auto names=candidates(window,fuel_candidates_id);
        const bool automatic=names.empty();
        if(names.empty()) {
            auto atoms=ethermo::formula_atoms(f), oxidizer_atoms=ethermo::formula_atoms(o);
            for(size_t i=0;i<atoms.size();++i) atoms[i]+=oxidizer_atoms[i];
            names=ethermo::automatic_candidates(atoms,lo,hi,false,ethermo::nasa_species());
        }
        auto request=ethermo::fuel_request(f,fm,fh,o,om,oh,p,lo,hi,names);
        request.hp_request.search_bracket=automatic;
        if(automatic) request.hp_request.warnings.push_back(ethermo::automatic_hp_warning);
        auto out=ethermo::execute_single(request,ethermo::nasa_species());
        std::ostringstream input; input.imbue(std::locale::classic()); input<<std::setprecision(17)
            <<"ТОПЛИВНАЯ ПАРА\nГорючее: "<<f<<", масса "<<fm<<" кг, h="<<fh<<" кДж/кг\n"
            <<"Окислитель: "<<o<<", масса "<<om<<" кг, h="<<oh<<" кДж/кг\n"
            <<"ПРЕДУПРЕЖДЕНИЕ: происхождение, состояние и уровень отсчёта введённых энтальпий не проверены.\n"
            <<"Равновесие ограничено выбранными веществами и фазами; отсутствие графита не доказывает отсутствия сажи.\n";
        fuel_text=input.str()+ethermo::command_report(out); fuel_json=fuel_result_json(out.text,f,fm,fh,o,om,oh,p,lo,hi,names); render_simple(window,true);
        EnableWindow(GetDlgItem(window,fuel_save_id),TRUE); SetDlgItemTextW(window,fuel_status_id,L"Расчёт завершён; ограничения приведены в отчёте.");
    } catch(const std::exception& e) {
        fuel_text=std::string("Ошибка: ")+e.what()+
            "\nПРЕДУПРЕЖДЕНИЕ: Энтальпии заданы пользователем; их происхождение, состояние и уровень отсчёта не проверены.";
        render_simple(window,true);SetDlgItemTextW(window,fuel_status_id,L"Ошибка расчёта");
    }
}
void calculate_state(HWND window) {
    if(state_work) return;
    ++state_generation;
    state_reports={}; render_simple(window,false);
    EnableWindow(GetDlgItem(window,state_save_id),FALSE); SetDlgItemTextW(window,state_status_id,L"Выполняется расчёт…"); UpdateWindow(window);
    try {
        const bool dos=IsDlgButtonChecked(window,state_dos_radio_id)==BST_CHECKED;
        ethermo::DosDecodedText document;
        if(dos) document=current_dos_document(window);
        else {
            const auto formula=ethermo::astra_formula_from_conventional(
                trim(utf8(control_text(window,state_formula_id))));
            const auto p=field_number(window,state_pressure_id), value=field_number(window,state_value_id);
            const auto pair=SendDlgItemMessageW(window,state_pair_id,CB_GETCURSEL,0,0);
            std::ostringstream s; s.imbue(std::locale::classic()); s<<std::setprecision(17)<<(IsDlgButtonChecked(window,state_ions_id)==BST_CHECKED?"<Ion> ":"<Noion> ")<<((pair==2||pair==3||pair==5)?"V=":"P=")<<p<<',';
            s<<(pair==1?"I=":pair==3?"U=":(pair==4||pair==5)?"S=":"T=")<<value<<",(100%"<<formula<<");";
            document.text=s.str();
        }
        auto job=ethermo::parse_dos(document.text);
        const bool direct_temperature = !job.hp && !job.uv && !job.ps && !job.vs &&
                               !job.shock && job.nozzle_conditions_MPa.empty() && !job.nozzle_ratio_kind;
        ethermo::DosOptions opts; opts.candidates=candidates(window,state_candidates_id);
        const bool auto_range=!direct_temperature && dos && IsDlgButtonChecked(window,state_shock_auto_id)==BST_CHECKED;
        if(!direct_temperature && !auto_range) {
            opts.t_min=field_number(window,state_min_id); opts.t_max=field_number(window,state_max_id);
            if(opts.t_min<=0 || opts.t_min>=opts.t_max) throw std::runtime_error("Неверные границы температуры");
            // An unchecked WS auto-range uses both visible limits, even
            // when the user kept 1000..4000 K. Otherwise an installed
            // catalog could be skipped until a limit was edited.
            opts.temperature_bounds_explicit=state_temperature_bounds_edited || (job.shock && job.shock_velocity_m_s);
        }
        opts.shock_temperature_auto=auto_range && job.shock && bool(job.shock_velocity_m_s);
        opts.uv_temperature_auto=auto_range && job.uv && !job.shock;
        const bool manual_table=opts.uv_temperature_auto && (job.astra_overlay_database || job.astra_user_database) && job.mixtures.empty();
        if(auto_range && ((!opts.shock_temperature_auto && !opts.uv_temperature_auto) ||
                          (!opts.candidates.empty() && !manual_table)))
            throw std::runtime_error("Автодиапазон доступен для Shock с WS либо V,U. Ручной список продуктов разрешён только для V,U с Inbibl или Incomp без MX.");
        if(document.from_report) job.warnings.push_back("Input extracted from ASTRA report; its previous calculated results were not imported.");
        if(document.ignored_after_eof) job.warnings.emplace_back(ethermo::dos_eof_tail_warning);
        const std::string encoding=document.encoding;
        auto work=std::make_shared<StateWork>(); work->generation=state_generation;
        if(!SetTimer(window,state_timer_id,50,nullptr)) throw std::runtime_error("Не удалось запустить таймер расчёта");
        try {
            state_thread=std::thread([work,job=std::move(job),opts=std::move(opts),dos,encoding,
                                     report_index=document.report_input_index,report_count=document.report_input_count]() mutable {
                try {
                    ethermo::prepare_dos_products(job,opts.candidates);
                    auto result=ethermo::execute_dos(job,opts,ethermo::nasa_species(),{ethermo::solve,ethermo::solve_hp},work->cancel);
                    if(dos) result.encoding=encoding;
                    result.report_input_index=report_index;
                    result.report_input_count=report_count;
                    // PrC and other display conversions can fail even though
                    // the underlying states are representable in JSON.
                    auto& reports=work->reports;
                    try { reports.text=ethermo::dos_report(result); }
                    catch(const std::exception& e) {
                        reports.error=std::string("Текстовый отчёт недоступен. ")+e.what();
                    }
                    try { reports.json=ethermo::dos_json(result); }
                    catch(const std::exception& e) {
                        if(!reports.error.empty())reports.error+="\n";
                        reports.error+=std::string("Отчёт JSON недоступен. ")+e.what();
                    }
                    if(reports.text.empty() && !reports.json.empty())reports.error+="\nВыберите JSON для просмотра и сохранения.";
                    if(reports.json.empty() && !reports.text.empty())reports.error+="\nСнимите флажок JSON для просмотра и сохранения.";
                    work->complete=result.status=="complete";
                    work->failed=result.status=="failed";
                    work->all_points_ok=!result.points.empty() &&
                        std::all_of(result.points.begin(),result.points.end(),
                                    [](const auto& p){return p.has_full_result();});
                } catch(const std::exception& e) {work->error=true;work->reports.error=std::string("Ошибка: ")+e.what();}
                  catch(...) {work->error=true;work->reports.error="Ошибка расчёта";}
                work->done.store(true,std::memory_order_release);
            });
        } catch(...) {KillTimer(window,state_timer_id);throw;}
        state_work=work;
        EnableWindow(GetDlgItem(window,state_calculate_id),FALSE);
        EnableWindow(GetDlgItem(window,fuel_calculate_id),FALSE);
        EnableWindow(GetDlgItem(window,calculate_id),FALSE);
        EnableWindow(GetDlgItem(window,state_cancel_id),TRUE);
    } catch(const std::exception& e) {state_reports.error=std::string("Ошибка: ")+e.what();render_simple(window,false);SetDlgItemTextW(window,state_status_id,L"Ошибка задания");}
}
DWORD save_file_safely(const std::filesystem::path& selected,const std::string& content) {
    auto directory=selected.parent_path(); if(directory.empty()) directory=L".";
    auto target=ethermo::dos_io_path(selected);
    const auto selected_name=selected.filename().native();
    if(selected_name.find_first_of(L"*?")!=std::wstring::npos) return ERROR_INVALID_NAME;
    // The Windows save dialog can return the 8.3 alias of an existing file.
    // Replacing that spelling literally can rename the user's report to the alias.
    WIN32_FIND_DATAW entry{};
    const HANDLE found=FindFirstFileW(target.c_str(),&entry);
    if(found!=INVALID_HANDLE_VALUE) {
        FindClose(found);
        if(entry.cAlternateFileName[0] &&
           CompareStringOrdinal(selected_name.c_str(),-1,entry.cAlternateFileName,-1,TRUE)==CSTR_EQUAL)
            target=ethermo::dos_io_path(directory/entry.cFileName);
    } else {
        const DWORD lookup_error=GetLastError();
        if(lookup_error!=ERROR_FILE_NOT_FOUND && selected_name.find(L'~')!=std::wstring::npos)
            return lookup_error;
    }
    std::filesystem::path temporary; HANDLE file=INVALID_HANDLE_VALUE; DWORD error=ERROR_FILE_EXISTS;
    for(unsigned attempt=0;attempt<128 && file==INVALID_HANDLE_VALUE;++attempt) {
        temporary=ethermo::dos_io_path(directory/(L".ethermo-"+std::to_wstring(GetCurrentProcessId())+L"-"+
                             std::to_wstring(GetTickCount64())+L"-"+std::to_wstring(attempt)+L".tmp"));
        file=CreateFileW(temporary.c_str(),GENERIC_WRITE,0,nullptr,CREATE_NEW,FILE_ATTRIBUTE_NORMAL,nullptr);
        if(file==INVALID_HANDLE_VALUE) {error=GetLastError();if(error!=ERROR_FILE_EXISTS && error!=ERROR_ALREADY_EXISTS)return error;}
    }
    if(file==INVALID_HANDLE_VALUE)return error;
    error=ERROR_SUCCESS; size_t offset=0;
    while(offset<content.size()) {
        const DWORD count=static_cast<DWORD>(std::min<size_t>(content.size()-offset,1024*1024));DWORD written=0;
        if(!WriteFile(file,content.data()+offset,count,&written,nullptr)) {error=GetLastError();break;}
        if(written!=count) {error=ERROR_WRITE_FAULT;break;} offset+=written;
    }
    if(error==ERROR_SUCCESS && !FlushFileBuffers(file))error=GetLastError();
    if(!CloseHandle(file) && error==ERROR_SUCCESS)error=GetLastError();
    if(error==ERROR_SUCCESS && !MoveFileExW(temporary.c_str(),target.c_str(),MOVEFILE_REPLACE_EXISTING|MOVEFILE_WRITE_THROUGH))error=GetLastError();
    if(error!=ERROR_SUCCESS)DeleteFileW(temporary.c_str());
    return error;
}
void save_simple(HWND window,bool fuel) {
    const bool as_json=IsDlgButtonChecked(window,fuel?fuel_json_id:state_json_id)==BST_CHECKED;
    const auto content=fuel?(as_json?fuel_json:fuel_text):state_reports.content(as_json);
    const auto generation=fuel?fuel_generation:state_generation;
    const int status=fuel?fuel_status_id:state_status_id;
    if(content.empty()) {SetDlgItemTextW(window,status,L"Нет результата для сохранения");return;}
    wchar_t path[32768]{}; OPENFILENAMEW dialog{};dialog.lStructSize=sizeof(dialog);dialog.hwndOwner=window;
    dialog.lpstrFilter=as_json?L"JSON (*.json)\0*.json\0Все файлы\0*.*\0\0":L"Текст UTF-8 (*.txt)\0*.txt\0Все файлы\0*.*\0\0";
    dialog.lpstrDefExt=as_json?L"json":L"txt";dialog.lpstrFile=path;dialog.nMaxFile=32768;
    dialog.Flags=OFN_OVERWRITEPROMPT|OFN_PATHMUSTEXIST|OFN_NOCHANGEDIR;
    if(!GetSaveFileNameW(&dialog)) {SetDlgItemTextW(window,status,CommDlgExtendedError()?L"Ошибка выбора файла":L"Сохранение отменено");return;}
    if(generation!=(fuel?fuel_generation:state_generation)) {SetDlgItemTextW(window,status,L"Данные изменились; сохранение отменено.");return;}
    const DWORD error=save_file_safely(std::filesystem::path(path),content);
    if(error==ERROR_SUCCESS) SetDlgItemTextW(window,status,L"Результат сохранён (UTF-8)");
    else {
        wchar_t* system_text=nullptr;
        const DWORD length=FormatMessageW(FORMAT_MESSAGE_ALLOCATE_BUFFER|FORMAT_MESSAGE_FROM_SYSTEM|FORMAT_MESSAGE_IGNORE_INSERTS,
            nullptr,error,0,reinterpret_cast<wchar_t*>(&system_text),0,nullptr);
        std::wstring message=L"Ошибка записи (код "+std::to_wstring(error)+L")";
        if(length && system_text){std::wstring reason(system_text,length);LocalFree(system_text);
            while(!reason.empty() && (reason.back()==L'\r' || reason.back()==L'\n' || reason.back()==L' '))reason.pop_back();
            message+=L": "+reason;}
        message+=L" Результат сохранён в памяти.";SetDlgItemTextW(window,status,message.c_str());
    }
}
std::string dos_editor_bytes(const std::wstring& text) {
    std::wstring lines;
    lines.reserve(text.size());
    for (size_t i=0; i<text.size(); ++i) {
        if (text[i]==L'\r' || text[i]==L'\n') {
            lines+=L"\r\n";
            if (text[i]==L'\r' && i+1<text.size() && text[i+1]==L'\n') ++i;
        } else {
            lines+=text[i];
        }
    }
    if (lines.empty()) return {};
    // The reader limits file bytes and the parser limits decoded UTF-8.
    // CRLF expansion can push a valid editor buffer past either limit.
    if (lines.size()>ethermo::dos_source_limit || utf8(lines).size()>ethermo::dos_source_limit)
        throw std::runtime_error("Задание с переносами строк DOS превышает 1 МиБ. Сократите текст перед сохранением.");
    const int length=static_cast<int>(lines.size());
    std::string encoded(lines.size(),'\0'); // CP866 is a single-byte code page.
    BOOL replaced=FALSE;
    const int written=WideCharToMultiByte(866,WC_NO_BEST_FIT_CHARS,lines.data(),length,
        encoded.data(),length,nullptr,&replaced);
    if (!written || replaced) throw std::runtime_error("В задании есть символ, которого нет в кодировке DOS CP866");
    encoded.resize(static_cast<size_t>(written));
    return encoded;
}

bool fits_dos_editor(const std::string& bytes) {
    size_t row=1, column=0;
    for (const char c : bytes) {
        if (c=='\n') { ++row; column=0; continue; }
        if (c=='\r') continue;
        ++column;
        if (c!=' ' && (row>12 || column>76)) return false;
    }
    return true;
}

void save_dos_job(HWND window) {
    if (IsDlgButtonChecked(window,state_dos_radio_id)!=BST_CHECKED) return;
    try {
        const auto generation=state_generation;
        const auto bytes=dos_editor_bytes(wide(current_dos_document(window).text));
        wchar_t path[32768]=L"TASK.INP";
        OPENFILENAMEW dialog{};
        dialog.lStructSize=sizeof(dialog);
        dialog.hwndOwner=window;
        dialog.lpstrTitle=L"Сохранить DOS-задание";
        dialog.lpstrFilter=L"Задания DOS (*.*)\0*.*\0\0";
        dialog.lpstrFile=path;
        dialog.nMaxFile=static_cast<DWORD>(std::size(path));
        dialog.Flags=OFN_OVERWRITEPROMPT|OFN_PATHMUSTEXIST|OFN_NOCHANGEDIR;
        if (!GetSaveFileNameW(&dialog)) {
            SetDlgItemTextW(window,state_status_id,CommDlgExtendedError()?L"Ошибка выбора файла":L"Сохранение отменено");
            return;
        }
        if (generation!=state_generation) throw std::runtime_error("Во время выбора файла задание изменилось. Повторите сохранение");
        const DWORD error=save_file_safely(std::filesystem::path(path),bytes);
        if (error!=ERROR_SUCCESS) throw std::runtime_error("Ошибка записи DOS-задания (код "+std::to_string(error)+")");
        SetDlgItemTextW(window,state_status_id,fits_dos_editor(bytes) ? L"Задание сохранено (DOS CP866)" :
            L"Задание сохранено. Редактор DOS ASTRA читает 12 строк по 76 байт. Проверьте переносы.");
    } catch (const std::exception& e) {
        SetDlgItemTextW(window,state_status_id,wide(e.what()).c_str());
    }
}

void switch_page(HWND window,int page);
void show_state_page(HWND window) {
    if (active_page != 1) {
        TabCtrl_SetCurSel(GetDlgItem(window,tabs_id),1);
        switch_page(window,1);
    }
}
void dos_open_status(HWND window, const wchar_t* message) {
    show_state_page(window);
    SetDlgItemTextW(window,state_status_id,message);
}
enum class DosOpenSource { file_dialog, explorer };
void display_dos_document(HWND window, const ethermo::DosDecodedText& decoded) {
    if (!decoded.error.empty()) throw std::runtime_error(decoded.error);
    const auto text=display_lines(decoded.text);
    const auto previous_text=control_text(window,state_job_id);
    if (!SetDlgItemTextW(window,state_job_id,text.c_str()) || control_text(window,state_job_id)!=text) {
        SetDlgItemTextW(window,state_job_id,previous_text.c_str());
        throw std::runtime_error("Не удалось полностью загрузить текст задания в редактор");
    }
    SetDlgItemTextW(window,state_candidates_id,L"");
    CheckRadioButton(window,state_formula_radio_id,state_dos_radio_id,state_dos_radio_id);
    show_state_page(window);
    update_state_mode(window);
    invalidate_simple(window,false);
    loaded_dos_document=decoded;
    std::wstring status=decoded.from_report ? L"Исходные данные извлечены из отчёта ASTRA; проверьте директивы." : L"Задание загружено";
    if (decoded.ignored_after_eof) status=L"Задание загружено. Данные после Ctrl+Z пропущены.";
    if (decoded.report_input_count>1)
        status=L"Задание "+std::to_wstring(decoded.report_input_index)+L" из "+
               std::to_wstring(decoded.report_input_count)+L". Выберите вариант отчёта и проверьте условия.";
    SetDlgItemTextW(window,state_status_id,status.c_str());
}

void select_dos_report_variant(HWND window) {
    const auto selected=SendDlgItemMessageW(window,state_report_variant_id,CB_GETCURSEL,0,0);
    if (selected<0 || static_cast<size_t>(selected)>=loaded_report_documents.size()) return;
    const auto previous=loaded_dos_document ? loaded_dos_document->report_input_index : 0;
    try {
        if (state_work) throw std::runtime_error("Дождитесь окончания расчёта или нажмите «Отмена»");
        display_dos_document(window,loaded_report_documents[static_cast<size_t>(selected)]);
        SendDlgItemMessageW(window,state_report_variant_id,CB_SETCURSEL,selected,0);
    } catch (const std::exception& e) {
        SendDlgItemMessageW(window,state_report_variant_id,CB_SETCURSEL,previous ? previous-1 : static_cast<WPARAM>(-1),0);
        dos_open_status(window,wide(std::string("Ошибка: ")+e.what()).c_str());
    }
}

void open_dos_file(HWND window, const wchar_t* path, DosOpenSource source) {
    if (state_work) {
        dos_open_status(window,L"Дождитесь окончания расчёта или нажмите «Отмена», затем откройте файл.");
        return;
    }
    try {std::ifstream input(ethermo::dos_io_path(path),std::ios::binary);if(!input)throw std::runtime_error("Не удалось открыть файл");
        const auto bytes=ethermo::read_dos_document_bytes(input);
        const auto selection = SendDlgItemMessageW(window, state_encoding_id, CB_GETCURSEL, 0, 0);
        if (selection < 0 || static_cast<size_t>(selection) >= std::size(dos_file_encodings))
            throw std::runtime_error("Выберите кодировку файла");
        const bool require_report = source == DosOpenSource::file_dialog &&
                                    IsDlgButtonChecked(window,state_import_report_id)==BST_CHECKED;
        const auto encoding = dos_file_encodings[selection].mode;
        auto documents=ethermo::decode_dos_documents(bytes,encoding,require_report);
        const auto valid=std::find_if(documents.begin(),documents.end(),[](const auto& entry){return entry.error.empty();});
        if (valid==documents.end()) throw std::runtime_error(documents.empty() ? "В отчёте нет заданий" : documents.front().error);
        const auto selected=static_cast<size_t>(valid-documents.begin());
        display_dos_document(window,*valid);
        loaded_report_documents=std::move(documents);
        SendDlgItemMessageW(window,state_report_variant_id,CB_RESETCONTENT,0,0);
        if (loaded_report_documents.size()>1) {
            for (const auto& entry:loaded_report_documents) {
                auto label=L"Задание "+std::to_wstring(entry.report_input_index)+L" из "+std::to_wstring(entry.report_input_count);
                if (!entry.error.empty()) label+=L" — ошибка";
                SendDlgItemMessageW(window,state_report_variant_id,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(label.c_str()));
            }
            SendDlgItemMessageW(window,state_report_variant_id,CB_SETCURSEL,selected,0);
        }
        update_state_mode(window);
    } catch (const std::exception& e) {
        dos_open_status(window,wide(std::string("Ошибка: ")+e.what()).c_str());
    }
}
void load_dos(HWND window) {
    wchar_t path[32768]{};OPENFILENAMEW dialog{};dialog.lStructSize=sizeof(dialog);dialog.hwndOwner=window;
    dialog.lpstrFilter=L"Все файлы (*.*)\0*.*\0Задания (*.inp;*.dat;*.txt)\0*.inp;*.dat;*.txt\0Отчёты ASTRA (*.res)\0*.res\0\0";
    dialog.nFilterIndex=1;
    dialog.lpstrFile=path;dialog.nMaxFile=32768;dialog.Flags=OFN_FILEMUSTEXIST|OFN_PATHMUSTEXIST|OFN_NOCHANGEDIR;
    if(!GetOpenFileNameW(&dialog)) {
        SetDlgItemTextW(window,state_status_id,CommDlgExtendedError()?L"Ошибка выбора файла":L"Открытие отменено");
        return;
    }
    open_dos_file(window,path,DosOpenSource::file_dialog);
}
void open_dropped_file(HWND window, HDROP drop) {
    wchar_t path[32768];
    const UINT count = DragQueryFileW(drop,0xffffffffu,nullptr,0);
    const UINT length = count == 1 ? DragQueryFileW(drop,0,nullptr,0) : 0;
    const bool read = length && length < std::size(path) && DragQueryFileW(drop,0,path,static_cast<UINT>(std::size(path))) == length;
    DragFinish(drop);
    if (count != 1) dos_open_status(window,L"Выберите один файл DOS-задания или отчёта ASTRA.");
    else if (!read) dos_open_status(window,L"Не удалось прочитать имя файла.");
    else open_dos_file(window,path,DosOpenSource::explorer);
}
void switch_page(HWND window,int page) {
    if(active_page==2 && (scroll_x || scroll_y)) {
        ScrollWindowEx(window,scroll_x,scroll_y,nullptr,nullptr,nullptr,nullptr,SW_SCROLLCHILDREN|SW_INVALIDATE);
        scroll_x=scroll_y=0;
    }
    active_page=page;
    for(HWND h:advanced_controls) ShowWindow(h,page==2?SW_SHOW:SW_HIDE);
    for(HWND h:fuel_controls) ShowWindow(h,page==0?SW_SHOW:SW_HIDE);
    for(HWND h:state_controls) ShowWindow(h,page==1?SW_SHOW:SW_HIDE);
    RECT r{};GetClientRect(window,&r);MoveWindow(GetDlgItem(window,tabs_id),0,0,r.right,30,TRUE);
    if(page==2) {ShowScrollBar(window,SB_BOTH,TRUE);update_scrollbars(window);}
    else {ShowScrollBar(window,SB_BOTH,FALSE);page_layout(window,page==0?fuel_layout:state_layout);}
    if(page==1) update_state_mode(window);
    RedrawWindow(window,nullptr,nullptr,RDW_INVALIDATE|RDW_ERASE|RDW_ALLCHILDREN);
}
void create_astra_pages(HWND window) {
    EnumChildWindows(window,shift_for_tabs,reinterpret_cast<LPARAM>(window));
    ChildCollection collection{window,&advanced_controls};
    EnumChildWindows(window,collect_child,reinterpret_cast<LPARAM>(&collection));
    dos_font=CreateFontW(-15,0,0,0,FW_NORMAL,FALSE,FALSE,FALSE,DEFAULT_CHARSET,OUT_DEFAULT_PRECIS,
                         CLIP_DEFAULT_PRECIS,DEFAULT_QUALITY,FIXED_PITCH|FF_MODERN,L"Consolas");
    HWND tabs=CreateWindowExW(0,WC_TABCONTROLW,L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP|TCS_TABS,
                              0,0,960,30,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(tabs_id)),nullptr,nullptr);
    SendMessageW(tabs,WM_SETFONT,reinterpret_cast<WPARAM>(GetStockObject(DEFAULT_GUI_FONT)),TRUE);
    for(const wchar_t* name:{L"Топливная пара и сопло",L"Равновесное состояние",L"Дополнительно"}) {
        TCITEMW item{};item.mask=TCIF_TEXT;item.pszText=const_cast<wchar_t*>(name);TabCtrl_InsertItem(tabs,TabCtrl_GetItemCount(tabs),&item);
    }
    auto add=[&](bool fuel,const wchar_t* type,const wchar_t* text,int id,DWORD style,int x,int y,int w,int h,bool report=false) {
        return page_control(window,fuel?fuel_layout:state_layout,fuel?fuel_controls:state_controls,type,text,id,style,x,y,w,h,report);
    };
    auto txt=[&](bool fuel,const wchar_t* text,int x,int y,int w){return add(fuel,L"STATIC",text,0,0,x,y,w,21);};
    auto box=[&](bool fuel,int id,const wchar_t* text,int x,int y,int w){return add(fuel,L"EDIT",text,id,WS_TABSTOP|ES_AUTOHSCROLL,x,y,w,24);};
    auto btn=[&](bool fuel,int id,const wchar_t* text,DWORD style,int x,int y,int w){return add(fuel,L"BUTTON",text,id,WS_TABSTOP|style,x,y,w,26);};
    txt(true,L"Топливная пара и адиабатическое равновесие",15,46,850);
    txt(true,L"Горючее: формула",15,80,150); box(true,fuel_formula_id,L"H2",165,76,145);
    txt(true,L"Масса, кг",325,80,95);box(true,fuel_mass_id,L"",420,76,95);
    txt(true,L"Энтальпия, кДж/кг",530,80,170);box(true,fuel_enthalpy_id,L"",705,76,235);
    txt(true,L"Окислитель: формула",15,110,150);box(true,oxidizer_formula_id,L"O2",165,106,145);
    txt(true,L"Масса, кг",325,110,95);box(true,oxidizer_mass_id,L"",420,106,95);
    txt(true,L"Энтальпия, кДж/кг",530,110,170);box(true,oxidizer_enthalpy_id,L"",705,106,235);
    txt(true,L"Давление камеры, МПа",15,140,175);box(true,fuel_pressure_id,L"0.1",190,136,120);
    txt(true,L"Tmin / Tmax, K",325,140,130);box(true,fuel_min_id,L"1000",460,136,105);box(true,fuel_max_id,L"4000",575,136,105);
    txt(true,L"Коэффициент α",15,172,130);
    EnableWindow(box(true,0,L"Недоступно",150,166,115),FALSE);
    txt(true,L"P выхода, МПа",285,172,130);
    EnableWindow(box(true,0,L"Недоступно",420,166,115),FALSE);
    txt(true,L"Идеальный MX с Ion и Noion (P,T/I/S и V,T/U/S)",555,172,385);
    txt(true,L"Продукты (пусто: авто)",15,207,150);
    box(true,fuel_candidates_id,L"",165,203,775);
    txt(true,L"Энтальпии вводятся пользователем; их источник и условия не проверены.",15,237,900);
    btn(true,fuel_calculate_id,L"Рассчитать",BS_PUSHBUTTON,15,265,125);
    btn(true,fuel_save_id,L"Сохранить…",BS_PUSHBUTTON,150,265,125);EnableWindow(GetDlgItem(window,fuel_save_id),FALSE);
    btn(true,fuel_json_id,L"JSON",BS_AUTOCHECKBOX,285,265,75);
    add(true,L"STATIC",L"Введите формулы, массы и энтальпии.",fuel_status_id,0,365,269,575,22);
    add(true,L"EDIT",L"",fuel_report_id,WS_TABSTOP|ES_MULTILINE|ES_READONLY|ES_AUTOVSCROLL|ES_AUTOHSCROLL|WS_VSCROLL|WS_HSCROLL,15,300,925,350,true);
    txt(false,L"Равновесное состояние",15,45,400);
    txt(false,L"Вариант отчёта",465,45,170);
    add(false,L"COMBOBOX",L"",state_report_variant_id,WS_TABSTOP|CBS_DROPDOWNLIST,650,42,290,200);
    auto radio=btn(false,state_formula_radio_id,L"Формула и два условия",BS_AUTORADIOBUTTON|WS_GROUP,15,72,200);
    btn(false,state_dos_radio_id,L"DOS-задание",BS_AUTORADIOBUTTON,220,72,150);SendMessageW(radio,BM_SETCHECK,BST_CHECKED,0);
    btn(false,state_save_job_id,L"Сохранить задание…",BS_PUSHBUTTON,390,72,190);
    btn(false,state_shock_auto_id,L"Автодиапазон WS / V,U",BS_AUTOCHECKBOX,600,72,260);
    add(false,L"STATIC",L"Формула вещества",0,WS_GROUP,15,110,150,21);box(false,state_formula_id,L"H2O",165,106,220);
    txt(false,L"Пара условий",405,110,120);auto pair=add(false,L"COMBOBOX",L"",state_pair_id,WS_TABSTOP|CBS_DROPDOWNLIST,525,106,120,160);
    SendMessageW(pair,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"P, T"));SendMessageW(pair,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"P, I"));SendMessageW(pair,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"V, T"));SendMessageW(pair,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"V, U"));SendMessageW(pair,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"P, S"));SendMessageW(pair,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"V, S"));SendMessageW(pair,CB_SETCURSEL,0,0);
    add(false,L"STATIC",L"P, МПа",state_pressure_label_id,0,15,140,140,21);box(false,state_pressure_id,L"0.1",165,136,220);
    add(false,L"STATIC",L"T, K",state_value_label_id,0,405,140,160,21);box(false,state_value_id,L"3000",570,136,160);
    txt(false,L"Tmin / Tmax поиска, K",15,170,150);box(false,state_min_id,L"1000",165,166,100);box(false,state_max_id,L"4000",275,166,110);
    // Initial edit control notifications do not represent a user's choice.
    state_temperature_bounds_edited=false;
    btn(false,state_ions_id,L"Учитывать ионы",BS_AUTOCHECKBOX,405,165,180);
    txt(false,L"Растворы в DOS-задании — MX1 и MX2",600,170,340);
    txt(false,L"Продукты (пусто: авто)",15,200,150);box(false,state_candidates_id,L"",165,196,775);
    add(false,L"EDIT",L"<Noion>\r\nP=0.1,T=3000,[H]=2,[O]=1;",state_job_id,WS_TABSTOP|ES_MULTILINE|ES_AUTOVSCROLL|ES_AUTOHSCROLL|WS_VSCROLL|WS_HSCROLL,15,230,925,75);
    auto encoding=add(false,L"COMBOBOX",L"",state_encoding_id,WS_TABSTOP|CBS_DROPDOWNLIST,15,315,110,100);
    for (const auto& choice : dos_file_encodings)
        SendMessageW(encoding, CB_ADDSTRING, 0, reinterpret_cast<LPARAM>(choice.label));
    SendMessageW(encoding, CB_SETCURSEL, 0, 0);
    btn(false,state_load_id,L"Загрузить…",BS_PUSHBUTTON,135,315,120);btn(false,state_calculate_id,L"Рассчитать",BS_PUSHBUTTON,265,315,120);
    btn(false,state_save_id,L"Сохранить…",BS_PUSHBUTTON,395,315,120);EnableWindow(GetDlgItem(window,state_save_id),FALSE);
    btn(false,state_json_id,L"JSON",BS_AUTOCHECKBOX,525,315,75);
    btn(false,state_import_report_id,L"Только отчёт ASTRA",BS_AUTOCHECKBOX,610,315,240);
    btn(false,state_cancel_id,L"Отмена",BS_PUSHBUTTON,850,315,90);EnableWindow(GetDlgItem(window,state_cancel_id),FALSE);
    add(false,L"STATIC",L"Введите формулу или DOS-задание.",state_status_id,0,15,348,925,21);
    add(false,L"EDIT",L"",state_report_id,WS_TABSTOP|ES_MULTILINE|ES_READONLY|ES_AUTOVSCROLL|ES_AUTOHSCROLL|WS_VSCROLL|WS_HSCROLL,15,375,925,280,true);
    show_state_page(window);
}

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_CREATE: {
        label(window, L"Температура, K", 15, 15, 150);
        edit(window, temperature_id, L"2500", 170, 12, 150, 25, ES_AUTOHSCROLL);
        label(window, L"Давление, Pa", 350, 15, 125);
        edit(window, pressure_id, L"100000", 490, 12, 160, 25, ES_AUTOHSCROLL);
        label(window, L"Исходный состав, моль (species:H2=2 или element:H=4)", 15, 55, 650);
        edit(window, composition_id, L"species:H2=2\r\nspecies:O2=1", 15, 78, 650, 100,
             ES_MULTILINE|ES_AUTOVSCROLL|WS_VSCROLL);
        label(window, L"Продукты через запятую (пусто: авто для TP/HP)", 15, 190, 500);
        edit(window, candidates_id, L"", 15, 213, 650, 25, ES_AUTOHSCROLL);
        CreateWindowW(L"BUTTON", L"Рассчитать", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_PUSHBUTTON,
                      15, 253, 140, 32, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(calculate_id)), nullptr, nullptr);
        CreateWindowW(L"BUTTON", L"JSON", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX,
                      520, 253, 90, 28, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(advanced_json_id)), nullptr, nullptr);
        label(window,L"Транспорт газа",180,260,125);
        HWND trans=CreateWindowW(L"COMBOBOX",L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP|CBS_DROPDOWNLIST,310,253,180,120,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(transport_id)),nullptr,nullptr);
        SendMessageW(trans,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Выключен")); SendMessageW(trans,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Строгий")); SendMessageW(trans,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Оценка Wilke")); SendMessageW(trans,CB_SETCURSEL,0,0);
        label(window, L"NASA CEA NASA9, TP-2002-211556; p° = 1 bar. Идеальный газ, чистые фазы без объёма.", 15, 294, 735);
        label(window, L"Результат зависит от набора продуктов; диапазоны данных ограничены.", 15, 314, 735);
        label(window, L"H и G: J; S и замороженная Cp: J/K; объём газа: m³. Без экстраполяции.", 15, 334, 735);
        edit(window, result_id, L"", 15, 357, 720, 195,
             ES_MULTILINE|ES_AUTOVSCROLL|ES_AUTOHSCROLL|ES_READONLY|WS_VSCROLL|WS_HSCROLL);
        label(window,L"Исследовательская условная релаксация (не физическое время)",15,565,650);
        HWND relax=CreateWindowW(L"COMBOBOX",L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP|CBS_DROPDOWNLIST,15,590,145,100,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(relax_id)),nullptr,nullptr);
        SendMessageW(relax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Выключена"));
        SendMessageW(relax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Включена"));
        SendMessageW(relax,CB_SETCURSEL,0,0);
        label(window,L"Условная tau",175,595,110);edit(window,relax_tau_id,L"0.1",285,590,90,25,ES_AUTOHSCROLL);
        label(window,L"Точек 2–101",390,595,115);edit(window,relax_points_id,L"3",505,590,55,25,ES_AUTOHSCROLL);
        label(window,L"rtol",575,595,40);edit(window,relax_rtol_id,L"1e-6",615,590,100,25,ES_AUTOHSCROLL);
        label(window,L"Виды, моль: NAME=значение",15,625,300);
        label(window,L"Подвижности: NAME=значение",365,625,300);
        edit(window,relax_species_id,L"H2=0.9\r\nH=0.2",15,648,320,100,ES_MULTILINE|ES_AUTOVSCROLL|WS_VSCROLL);
        edit(window,relax_mobility_id,L"H2=1\r\nH=1",365,648,320,100,ES_MULTILINE|ES_AUTOVSCROLL|WS_VSCROLL);
        label(window,L"Локальная численная точность не гарантирует глобальную или физическую точность.",15,755,730);
        CreateWindowW(L"BUTTON", L"HP (энтальпия, газ)", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX, 15, 805, 190, 25, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(hp_id)), nullptr, nullptr);
        label(window, L"H, J", 220, 810, 45); edit(window, enthalpy_id, L"0", 265, 805, 130, 25, ES_AUTOHSCROLL);
        label(window, L"Tmin / Tmax, K", 410, 810, 120); edit(window, min_id, L"1000", 530, 805, 75, 25, ES_AUTOHSCROLL); edit(window, max_id, L"4000", 615, 805, 75, 25, ES_AUTOHSCROLL);
        CreateWindowW(L"BUTTON", L"Пользовательские энтальпии (не проверены)", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX, 15, 840, 330, 25, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(table_id)), nullptr, nullptr);
        CreateWindowW(L"BUTTON", L"Предположить аддитивность кислоты", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX, 355, 840, 350, 25, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(acid_id)), nullptr, nullptr);
        label(window, L"Масса: mass:RG-1=1 (кг). Табличные H и их отсчёт относительно NASA не проверены.", 15, 875, 735);
        label(window,L"Анализ / ось",15,915,120);
        HWND mode=CreateWindowW(L"COMBOBOX",L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP|CBS_DROPDOWNLIST,140,910,160,120,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(mode_id)),nullptr,nullptr);
        SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Одиночный"));SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Серия"));SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Карта фаз"));SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"T–x сетка"));SendMessageW(mode,CB_SETCURSEL,0,0);
        HWND ax=CreateWindowW(L"COMBOBOX",L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP|CBS_DROPDOWNLIST,310,910,165,120,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(axis_id)),nullptr,nullptr);
        SendMessageW(ax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"TP температура"));SendMessageW(ax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"TP давление"));SendMessageW(ax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"HP давление"));SendMessageW(ax,CB_SETCURSEL,0,0);
        label(window,L"Начало / конец / N",15,950,150);edit(window,start_id,L"200",170,945,120,25,ES_AUTOHSCROLL);edit(window,end_id,L"400",300,945,120,25,ES_AUTOHSCROLL);edit(window,count_id,L"3",430,945,55,25,ES_AUTOHSCROLL);
        label(window,L"Карта A и B: C,H,O,N",15,985,190);edit(window,map_a_id,L"0,0,2,0",210,980,200,25,ES_AUTOHSCROLL);edit(window,map_b_id,L"1,4,0,0",420,980,200,25,ES_AUTOHSCROLL);
        label(window,L"Порог фаз, mol",15,1020,150);edit(window,threshold_id,L"0",170,1015,120,25,ES_AUTOHSCROLL);
        label(window,L"Карта — дискретный срез при фиксированных T и p, не полная диаграмма.",15,1050,700);
        EnumChildWindows(window,shift_existing,reinterpret_cast<LPARAM>(window));
        label(window,L"Каталог и пользовательские данные NASA9 (не проверены)",15,565,720);
        CreateWindowW(L"BUTTON",L"Каталог веществ",WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_PUSHBUTTON,15,590,150,28,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(catalog_id)),nullptr,nullptr);
        CreateWindowW(L"BUTTON",L"Материалы",WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_PUSHBUTTON,175,590,130,28,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(materials_id)),nullptr,nullptr);
        CreateWindowW(L"BUTTON",L"Использовать файл NASA9 (явный выбор)",WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX,320,590,360,28,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(thermo_opt_in_id)),nullptr,nullptr);
        label(window,L"Файл NASA9",15,630,120); edit(window,thermo_path_id,L"",135,625,450,27,ES_AUTOHSCROLL);
        CreateWindowW(L"BUTTON",L"Выбрать файл…",WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_PUSHBUTTON,595,625,140,28,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(thermo_browse_id)),nullptr,nullptr);
        label(window,L"Выбор пути не включает импорт; данные и права не проверены.",15,660,720);
        label(window,L"T–x сетка: синхронный расчёт может временно заблокировать окно; отмена недоступна.",15,685,735);
        label(window,L"HP, релаксация и транспорт в сетке недоступны. Растворы и границы не моделируются.",15,705,735);
        label(window,L"T start / end / N",15,730,140);edit(window,grid_t_start_id,L"1700",160,725,90,25,ES_AUTOHSCROLL);edit(window,grid_t_end_id,L"1900",260,725,90,25,ES_AUTOHSCROLL);edit(window,grid_t_count_id,L"3",360,725,50,25,ES_AUTOHSCROLL);
        label(window,L"Фаза",425,730,55);edit(window,grid_phase_id,L"C(gr)",480,725,90,25,ES_AUTOHSCROLL);
        CreateWindowW(L"BUTTON",L"Сохранить JSON",WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_PUSHBUTTON,580,725,145,27,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(grid_save_id)),nullptr,nullptr);
        CreateWindowExW(WS_EX_CLIENTEDGE,L"EthermoGridPlot",L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP,15,760,710,310,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(grid_plot_id)),nullptr,nullptr);
        edit(window,grid_detail_id,L"Нет рассчитанной карты",15,1075,710,55,ES_MULTILINE|ES_READONLY|ES_AUTOVSCROLL|WS_VSCROLL);
        update_mode(window);create_astra_pages(window);
        return 0; }
    case WM_DROPFILES:
        open_dropped_file(window,reinterpret_cast<HDROP>(wparam));
        return 0;
    case WM_SIZE:
    case WM_DPICHANGED: {
        if(!GetDlgItem(window,tabs_id)) return 0;
        RECT r{};GetClientRect(window,&r);MoveWindow(GetDlgItem(window,tabs_id),0,0,r.right,30,TRUE);
        if(active_page==2) {update_scrollbars(window);MoveWindow(GetDlgItem(window,tabs_id),0,0,r.right,30,TRUE);}
        else page_layout(window,active_page==0?fuel_layout:state_layout);
        InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE); return 0; }
    case WM_GETMINMAXINFO: {
        auto* info=reinterpret_cast<MINMAXINFO*>(lparam); info->ptMinTrackSize.x=760; info->ptMinTrackSize.y=600; return 0; }
    case WM_VSCROLL:
    case WM_HSCROLL: {
        if(active_page==2){scroll(window,message==WM_VSCROLL?SB_VERT:SB_HORZ,LOWORD(wparam),HIWORD(wparam));
            RECT r{};GetClientRect(window,&r);MoveWindow(GetDlgItem(window,tabs_id),0,0,r.right,30,TRUE);}return 0; }
    case WM_MOUSEWHEEL:
        if(active_page==2){scroll(window,SB_VERT,GET_WHEEL_DELTA_WPARAM(wparam)>0 ? SB_LINEUP : SB_LINEDOWN,0);
            RECT r{};GetClientRect(window,&r);MoveWindow(GetDlgItem(window,tabs_id),0,0,r.right,30,TRUE);}return 0;
    case WM_NOTIFY:
        if(reinterpret_cast<NMHDR*>(lparam)->idFrom==tabs_id && reinterpret_cast<NMHDR*>(lparam)->code==TCN_SELCHANGE) {
            switch_page(window,TabCtrl_GetCurSel(GetDlgItem(window,tabs_id)));return 0;
        }
        break;
    case WM_TIMER:
        if(wparam==state_timer_id && state_work && state_work->done.load(std::memory_order_acquire)) {
            KillTimer(window,state_timer_id);
            if(state_thread.joinable()) state_thread.join();
            auto work=std::move(state_work);
            EnableWindow(GetDlgItem(window,state_cancel_id),FALSE);
            if(closing) {DestroyWindow(window);return 0;}
            if(work->generation==state_generation) {
                state_reports=std::move(work->reports);
                render_simple(window,false);
                SetDlgItemTextW(window,state_status_id,work->cancel->cancelled() && !work->complete?
                    (work->error?L"Расчёт отменён":L"Расчёт отменён; частичные результаты доступны в отчёте."):
                    work->error?L"Ошибка задания":
                    state_reports.text.empty() && state_reports.json.empty()?L"Не удалось сформировать отчёты.":
                    state_reports.text.empty()?L"Результаты доступны только в JSON.":
                    state_reports.json.empty()?L"Результаты доступны только в текстовом отчёте.":
                    work->failed?L"Нет рассчитанных точек. Причины указаны в отчёте.":
                    work->complete?L"Расчёт завершён. Ограничения указаны в отчёте.":
                    work->all_points_ok?L"Все точки рассчитаны. Проверьте ограничения и предупреждения в отчёте.":
                    L"Расчёт неполный. Проверьте результаты отдельных точек в отчёте.");
            }
            // Publish readiness only after the report, Save button and status agree.
            EnableWindow(GetDlgItem(window,fuel_calculate_id),TRUE);
            EnableWindow(GetDlgItem(window,calculate_id),TRUE);
            EnableWindow(GetDlgItem(window,state_calculate_id),TRUE);
            return 0;
        }
        break;
    case WM_CLOSE:
        if(state_work) {closing=true;state_work->cancel->cancel();SetDlgItemTextW(window,state_status_id,L"Отмена расчёта…");return 0;}
        DestroyWindow(window);return 0;
    case WM_COMMAND:
        if(LOWORD(wparam)==state_cancel_id && HIWORD(wparam)==BN_CLICKED) {if(state_work) {state_work->cancel->cancel();SetDlgItemTextW(window,state_status_id,L"Отмена расчёта…");}return 0;}
        if(state_work && HIWORD(wparam)==BN_CLICKED && (LOWORD(wparam)==state_calculate_id || LOWORD(wparam)==fuel_calculate_id || LOWORD(wparam)==calculate_id || LOWORD(wparam)==catalog_id || LOWORD(wparam)==materials_id)) return 0;
        if(HIWORD(wparam)==EN_CHANGE && LOWORD(wparam)>=fuel_formula_id && LOWORD(wparam)<=fuel_candidates_id) {invalidate_simple(window,true);return 0;}
        if(HIWORD(wparam)==EN_CHANGE && LOWORD(wparam)>=state_formula_id && LOWORD(wparam)<=state_job_id) {
            if(LOWORD(wparam)==state_min_id || LOWORD(wparam)==state_max_id)
                state_temperature_bounds_edited=true;
            if(LOWORD(wparam)==state_job_id) {
                loaded_dos_document.reset();
                SendDlgItemMessageW(window,state_report_variant_id,CB_SETCURSEL,static_cast<WPARAM>(-1),0);
            }
            invalidate_simple(window,false);return 0;
        }
        if(LOWORD(wparam)==state_pair_id && HIWORD(wparam)==CBN_SELCHANGE) {const auto pair=SendDlgItemMessageW(window,state_pair_id,CB_GETCURSEL,0,0);SetDlgItemTextW(window,state_pressure_label_id,(pair==2||pair==3||pair==5)?L"V, м³/кг":L"P, МПа");SetDlgItemTextW(window,state_value_label_id,pair==1?L"I, кДж/кг":pair==3?L"U, кДж/кг":(pair==4||pair==5)?L"S, кДж/(кг K)":L"T, K");update_state_mode(window);invalidate_simple(window,false);return 0;}
        if(LOWORD(wparam)==state_ions_id && HIWORD(wparam)==BN_CLICKED) {invalidate_simple(window,false);return 0;}
        if(LOWORD(wparam)==state_shock_auto_id && HIWORD(wparam)==BN_CLICKED) {update_state_mode(window);invalidate_simple(window,false);return 0;}
        if((LOWORD(wparam)==state_formula_radio_id || LOWORD(wparam)==state_dos_radio_id) && HIWORD(wparam)==BN_CLICKED) {update_state_mode(window);invalidate_simple(window,false);return 0;}
        if(LOWORD(wparam)==fuel_calculate_id && HIWORD(wparam)==BN_CLICKED) {calculate_fuel(window);return 0;}
        if(LOWORD(wparam)==state_calculate_id && HIWORD(wparam)==BN_CLICKED) {calculate_state(window);return 0;}
        if(LOWORD(wparam)==fuel_save_id && HIWORD(wparam)==BN_CLICKED) {save_simple(window,true);return 0;}
        if(LOWORD(wparam)==state_save_id && HIWORD(wparam)==BN_CLICKED) {save_simple(window,false);return 0;}
        if(LOWORD(wparam)==state_save_job_id && HIWORD(wparam)==BN_CLICKED) {save_dos_job(window);return 0;}
        if(LOWORD(wparam)==state_load_id && HIWORD(wparam)==BN_CLICKED) {load_dos(window);return 0;}
        if(LOWORD(wparam)==state_report_variant_id && HIWORD(wparam)==CBN_SELCHANGE) {select_dos_report_variant(window);return 0;}
        if(LOWORD(wparam)==fuel_json_id && HIWORD(wparam)==BN_CLICKED) {render_simple(window,true);return 0;}
        if(LOWORD(wparam)==state_json_id && HIWORD(wparam)==BN_CLICKED) {render_simple(window,false);return 0;}
        if(LOWORD(wparam)==advanced_json_id && HIWORD(wparam)==BN_CLICKED && advanced_output) {show_advanced_output(window,*advanced_output);return 0;}
        if(LOWORD(wparam)==catalog_id && HIWORD(wparam)==BN_CLICKED) {catalog_action(window,false);return 0;}
        if(LOWORD(wparam)==materials_id && HIWORD(wparam)==BN_CLICKED) {catalog_action(window,true);return 0;}
        if(LOWORD(wparam)==thermo_browse_id && HIWORD(wparam)==BN_CLICKED) {browse_thermo(window);return 0;}
        if(LOWORD(wparam)==mode_id && HIWORD(wparam)==CBN_SELCHANGE) {update_mode(window);return 0;}
        if(LOWORD(wparam)==grid_phase_id && HIWORD(wparam)==EN_CHANGE) {refresh_grid(window);return 0;}
        if(LOWORD(wparam)==grid_save_id && HIWORD(wparam)==BN_CLICKED) {save_grid(window);return 0;}
        if (LOWORD(wparam) == calculate_id && HIWORD(wparam) == BN_CLICKED) { calculate(window); return 0; }
        break;
    case WM_DESTROY: if(state_work) state_work->cancel->cancel(); if(state_thread.joinable()) state_thread.join(); state_work.reset(); if(dos_font){DeleteObject(dos_font);dos_font=nullptr;} PostQuitMessage(0); return 0;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}
}

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE, PWSTR, int show) {
    INITCOMMONCONTROLSEX common{sizeof(common),ICC_TAB_CLASSES}; if(!InitCommonControlsEx(&common))return 1;
    WNDCLASSW plot{};plot.lpfnWndProc=plot_procedure;plot.hInstance=instance;plot.lpszClassName=L"EthermoGridPlot";plot.hCursor=LoadCursorW(nullptr,IDC_CROSS);plot.hbrBackground=reinterpret_cast<HBRUSH>(COLOR_WINDOW+1);if(!RegisterClassW(&plot))return 1;
    WNDCLASSW cls{};
    cls.lpfnWndProc = procedure;
    cls.hInstance = instance;
    cls.lpszClassName = L"EthermoWindow";
    cls.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    cls.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_WINDOW+1);
    if (!RegisterClassW(&cls)) return 1;
    HWND window = CreateWindowW(cls.lpszClassName, L"Ethermo — топливная пара и равновесное состояние",
                                WS_OVERLAPPEDWINDOW|WS_VSCROLL|WS_HSCROLL, CW_USEDEFAULT, CW_USEDEFAULT, 990, 790,
                                nullptr, nullptr, instance, nullptr);
    if (!window) return 1;
    DragAcceptFiles(window,TRUE);
    int argc = 0;
    wchar_t** argv = CommandLineToArgvW(GetCommandLineW(),&argc);
    if (!argv) {
        dos_open_status(window,L"Не удалось прочитать аргументы запуска.");
    } else {
        if (argc == 2) open_dos_file(window,argv[1],DosOpenSource::explorer);
        else if (argc > 2) dos_open_status(window,L"Выберите один файл DOS-задания или отчёта ASTRA.");
        LocalFree(argv);
    }
    ShowWindow(window, show);
    MSG message{};
    while (GetMessageW(&message, nullptr, 0, 0) > 0) {
        if (!IsDialogMessageW(window, &message)) {
            TranslateMessage(&message);
            DispatchMessageW(&message);
        }
    }
    if(state_work) state_work->cancel->cancel();
    if(state_thread.joinable()) state_thread.join();
    return static_cast<int>(message.wParam);
}
