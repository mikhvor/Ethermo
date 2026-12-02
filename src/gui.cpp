#include "command.hpp"

#define NOMINMAX
#include <windows.h>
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
void calculate(HWND window) {
    SetDlgItemTextW(window, result_id, L"");
    try {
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
constexpr int content_width = 760, content_height = 1080;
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
        SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Одиночный"));SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Серия"));SendMessageW(mode,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"Карта фаз"));SendMessageW(mode,CB_SETCURSEL,0,0);
        HWND ax=CreateWindowW(L"COMBOBOX",L"",WS_CHILD|WS_VISIBLE|WS_TABSTOP|CBS_DROPDOWNLIST,310,910,165,120,window,reinterpret_cast<HMENU>(static_cast<INT_PTR>(axis_id)),nullptr,nullptr);
        SendMessageW(ax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"TP температура"));SendMessageW(ax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"TP давление"));SendMessageW(ax,CB_ADDSTRING,0,reinterpret_cast<LPARAM>(L"HP давление"));SendMessageW(ax,CB_SETCURSEL,0,0);
        label(window,L"Начало / конец / N",15,950,150);edit(window,start_id,L"200",170,945,120,25,ES_AUTOHSCROLL);edit(window,end_id,L"400",300,945,120,25,ES_AUTOHSCROLL);edit(window,count_id,L"3",430,945,55,25,ES_AUTOHSCROLL);
        label(window,L"Карта A и B: C,H,O,N",15,985,190);edit(window,map_a_id,L"0,0,2,0",210,980,200,25,ES_AUTOHSCROLL);edit(window,map_b_id,L"1,4,0,0",420,980,200,25,ES_AUTOHSCROLL);
        label(window,L"Порог фаз, mol",15,1020,150);edit(window,threshold_id,L"0",170,1015,120,25,ES_AUTOHSCROLL);
        label(window,L"Карта — дискретный срез при фиксированных T и p, не полная диаграмма.",15,1050,700);
        update_scrollbars(window);
        return 0; }
    case WM_SIZE: update_scrollbars(window); return 0;
    case WM_VSCROLL: scroll(window,SB_VERT,LOWORD(wparam),HIWORD(wparam)); return 0;
    case WM_HSCROLL: scroll(window,SB_HORZ,LOWORD(wparam),HIWORD(wparam)); return 0;
    case WM_MOUSEWHEEL:
        scroll(window,SB_VERT,GET_WHEEL_DELTA_WPARAM(wparam)>0 ? SB_LINEUP : SB_LINEDOWN,0); return 0;
    case WM_COMMAND:
        if (LOWORD(wparam) == calculate_id && HIWORD(wparam) == BN_CLICKED) { calculate(window); return 0; }
        break;
    case WM_DESTROY: PostQuitMessage(0); return 0;
    }
    return DefWindowProcW(window, message, wparam, lparam);
}
}

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE, PWSTR, int show) {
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
        TranslateMessage(&message);
        DispatchMessageW(&message);
    }
    return static_cast<int>(message.wParam);
}
