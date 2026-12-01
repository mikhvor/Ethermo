#include "command.hpp"

#include <windows.h>
#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int temperature_id = 1001, pressure_id = 1002, composition_id = 1003;
constexpr int calculate_id = 1004, result_id = 1005, candidates_id = 1006;
constexpr int hp_id=1007, enthalpy_id=1008, min_id=1009, max_id=1010, table_id=1011, acid_id=1012;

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

void calculate(HWND window) {
    SetDlgItemTextW(window, result_id, L"");
    try {
        const bool hp=IsDlgButtonChecked(window,hp_id)==BST_CHECKED;
        std::vector<std::string> args{
            "--pressure-pa", trim(utf8(control_text(window, pressure_id))),
            "--candidates", trim(utf8(control_text(window, candidates_id)))};
        if(hp) {
            args.insert(args.end(), {"--t-min",trim(utf8(control_text(window,min_id))),"--t-max",trim(utf8(control_text(window,max_id)))});
            if(IsDlgButtonChecked(window,table_id)==BST_CHECKED) args.push_back("--use-user-enthalpies");
            else { args.push_back("--enthalpy-j"); args.push_back(trim(utf8(control_text(window,enthalpy_id)))); }
            if(IsDlgButtonChecked(window,acid_id)==BST_CHECKED) args.push_back("--assume-additive-acid");
        } else { args.push_back("--temperature"); args.push_back(trim(utf8(control_text(window,temperature_id)))); }
        const auto text = utf8(control_text(window, composition_id));
        size_t start = 0;
        while (start <= text.size()) {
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
        const auto& data = ethermo::nasa_species();
        const auto request = ethermo::parse_command(args, data);
        const auto output = wide(request.hp ? ethermo::json(ethermo::solve_hp(request.hp_request, data)) : ethermo::json(ethermo::solve(request.tp, data)));
        SetDlgItemTextW(window, result_id, output.c_str());
    } catch (const std::exception& e) {
        const auto message = wide(std::string("Error: ")+e.what());
        SetDlgItemTextW(window, result_id, message.c_str());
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

LRESULT CALLBACK procedure(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_CREATE:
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
        label(window, L"NASA CEA NASA9, TP-2002-211556; p° = 1 bar. Идеальный газ, чистые фазы без объёма.", 15, 294, 735);
        label(window, L"Результат зависит от набора продуктов; диапазоны данных ограничены.", 15, 314, 735);
        label(window, L"H и G: J; S и замороженная Cp: J/K; объём газа: m³. Без экстраполяции.", 15, 334, 735);
        edit(window, result_id, L"", 15, 357, 720, 195,
             ES_MULTILINE|ES_AUTOVSCROLL|ES_AUTOHSCROLL|ES_READONLY|WS_VSCROLL|WS_HSCROLL);
        CreateWindowW(L"BUTTON", L"HP (энтальпия, газ)", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX, 15, 565, 190, 25, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(hp_id)), nullptr, nullptr);
        label(window, L"H, J", 220, 570, 45); edit(window, enthalpy_id, L"0", 265, 565, 130, 25, ES_AUTOHSCROLL);
        label(window, L"Tmin / Tmax, K", 410, 570, 120); edit(window, min_id, L"1000", 530, 565, 75, 25, ES_AUTOHSCROLL); edit(window, max_id, L"4000", 615, 565, 75, 25, ES_AUTOHSCROLL);
        CreateWindowW(L"BUTTON", L"Пользовательские энтальпии (не проверены)", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX, 15, 600, 330, 25, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(table_id)), nullptr, nullptr);
        CreateWindowW(L"BUTTON", L"Предположить аддитивность кислоты", WS_CHILD|WS_VISIBLE|WS_TABSTOP|BS_AUTOCHECKBOX, 355, 600, 350, 25, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(acid_id)), nullptr, nullptr);
        label(window, L"Масса: mass:RG-1=1 (кг). Табличные H и их отсчёт относительно NASA не проверены.", 15, 635, 735);
        return 0;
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
                                WS_OVERLAPPEDWINDOW, CW_USEDEFAULT, CW_USEDEFAULT, 775, 720,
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
