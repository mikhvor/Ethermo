#include "command.hpp"
#include "grid_view.hpp"

#define NOMINMAX
#include <windows.h>
#include <commdlg.h>
#include <optional>
#include <sstream>
#include <climits>
#include <iomanip>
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
std::optional<ethermo::GridResult> current_grid;
std::string current_payload;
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
    current_grid.reset(); current_payload.clear(); selected_node=0;
    SetDlgItemTextW(window,grid_detail_id,L""); InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE);
    SetDlgItemTextW(window,result_id,L"");
    try {
        std::vector<std::string> args{materials ? "--materials" : "--catalog"};
        if (!materials) append_import(window,args);
        show_result(window,wide(ethermo::execute_command(args,ethermo::nasa_species()).text));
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
    current_grid.reset(); current_payload.clear(); selected_node=0;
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
                "--pressure-pa",trim(utf8(control_text(window,pressure_id))),"--candidates",trim(utf8(control_text(window,candidates_id))),"--phase-threshold-mol",trim(utf8(control_text(window,threshold_id)))};
            const auto output=ethermo::execute_command(args,ethermo::nasa_species());
            current_payload=output.text; current_grid=output.grid;
            show_result(window,wide(current_payload)); refresh_grid(window); return;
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
            show_result(window,wide(ethermo::execute_command(args,ethermo::nasa_species()).text));
            return;
        }
        if(relax!=0) throw std::runtime_error("Choose conditional relaxation mode");
        const auto mode=SendDlgItemMessageW(window,mode_id,CB_GETCURSEL,0,0);
        const auto axis=SendDlgItemMessageW(window,axis_id,CB_GETCURSEL,0,0);
        const bool hp=mode==1 ? axis==2 : mode==2 ? false : IsDlgButtonChecked(window,hp_id)==BST_CHECKED;
        std::vector<std::string> args{"--candidates", trim(utf8(control_text(window, candidates_id)))};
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
        const auto output = wide(ethermo::execute_command(args, data).text);
        show_result(window, output);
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
constexpr int content_width = 760, content_height = 1680;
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
        label(window, L"Возможные продукты и фазы, через запятую", 15, 190, 450);
        edit(window, candidates_id, L"H2,O2,H2O", 15, 213, 650, 25, ES_AUTOHSCROLL);
        CreateWindowW(L"BUTTON", L"Рассчитать", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_PUSHBUTTON,
                      15, 253, 140, 32, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(calculate_id)), nullptr, nullptr);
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
        update_mode(window);update_scrollbars(window);
        return 0; }
    case WM_SIZE: update_scrollbars(window); InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE); return 0;
    case WM_DPICHANGED: update_scrollbars(window); InvalidateRect(GetDlgItem(window,grid_plot_id),nullptr,TRUE); return 0;
    case WM_VSCROLL: scroll(window,SB_VERT,LOWORD(wparam),HIWORD(wparam)); return 0;
    case WM_HSCROLL: scroll(window,SB_HORZ,LOWORD(wparam),HIWORD(wparam)); return 0;
    case WM_MOUSEWHEEL:
        scroll(window,SB_VERT,GET_WHEEL_DELTA_WPARAM(wparam)>0 ? SB_LINEUP : SB_LINEDOWN,0); return 0;
    case WM_COMMAND:
        if(LOWORD(wparam)==catalog_id && HIWORD(wparam)==BN_CLICKED) {catalog_action(window,false);return 0;}
        if(LOWORD(wparam)==materials_id && HIWORD(wparam)==BN_CLICKED) {catalog_action(window,true);return 0;}
        if(LOWORD(wparam)==thermo_browse_id && HIWORD(wparam)==BN_CLICKED) {browse_thermo(window);return 0;}
        if(LOWORD(wparam)==mode_id && HIWORD(wparam)==CBN_SELCHANGE) {update_mode(window);return 0;}
        if(LOWORD(wparam)==grid_phase_id && HIWORD(wparam)==EN_CHANGE) {refresh_grid(window);return 0;}
        if(LOWORD(wparam)==grid_save_id && HIWORD(wparam)==BN_CLICKED) {save_grid(window);return 0;}
        if (LOWORD(wparam) == calculate_id && HIWORD(wparam) == BN_CLICKED) { calculate(window); return 0; }
        break;
    case WM_DESTROY: PostQuitMessage(0); return 0;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}
}

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE, PWSTR, int show) {
    WNDCLASSW plot{};plot.lpfnWndProc=plot_procedure;plot.hInstance=instance;plot.lpszClassName=L"EthermoGridPlot";plot.hCursor=LoadCursorW(nullptr,IDC_CROSS);plot.hbrBackground=reinterpret_cast<HBRUSH>(COLOR_WINDOW+1);if(!RegisterClassW(&plot))return 1;
    WNDCLASSW cls{};
    cls.lpfnWndProc = procedure;
    cls.hInstance = instance;
    cls.lpszClassName = L"EthermoWindow";
    cls.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    cls.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_WINDOW+1);
    if (!RegisterClassW(&cls)) return 1;
    HWND window = CreateWindowW(cls.lpszClassName, L"Ethermo — равновесие при T,p",
                                WS_OVERLAPPEDWINDOW|WS_VSCROLL|WS_HSCROLL, CW_USEDEFAULT, CW_USEDEFAULT, 775, 720,
                                nullptr, nullptr, instance, nullptr);
    if (!window) return 1;
    ShowWindow(window, show);
    MSG message{};
    while (GetMessageW(&message, nullptr, 0, 0) > 0) {
        if (!IsDialogMessageW(window, &message)) {
            TranslateMessage(&message);
            DispatchMessageW(&message);
        }
    }
    return static_cast<int>(message.wParam);
}
