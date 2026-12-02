#pragma once
#include <windows.h>
#include <chrono>
#include <sstream>
#include <stdexcept>
#include <string>

inline std::string diagnostic_utf8(const std::wstring& text);

// Diagnostic data describes the target test window only; querying it does not
// change focus, pump messages, or infer why a dialog stayed open.
inline std::string diagnostic_window_state(HWND window) {
 std::ostringstream out;
 const BOOL exists=IsWindow(window), visible=exists ? IsWindowVisible(window) : FALSE;
 DWORD pid=0; const DWORD thread=exists ? GetWindowThreadProcessId(window,&pid) : 0;
 wchar_t window_class[128]{}, title[256]{};
 if(exists){GetClassNameW(window,window_class,128);GetWindowTextW(window,title,256);}
 GUITHREADINFO info{sizeof(info)}; const BOOL has_thread_info=thread && GetGUIThreadInfo(thread,&info);
 out<<"hwnd="<<window<<", exists="<<exists<<", visible="<<visible
    <<", class=["<<diagnostic_utf8(window_class)<<"], title=["<<diagnostic_utf8(title)
    <<"], pid="<<pid<<", thread="<<thread<<", owner="<<(exists?GetWindow(window,GW_OWNER):nullptr)
    <<", foreground="<<GetForegroundWindow()<<", focus="<<(has_thread_info?info.hwndFocus:nullptr)
    <<", thread_info="<<has_thread_info;
 return out.str();
}

// Success means the message was queued, not that a target processed it.
inline void checked_gui_post(HWND target,UINT message,WPARAM wparam,LPARAM lparam,const char* file,int line) {
 if(!target){std::ostringstream out;out<<"PostMessageW not attempted, stage="<<file<<":"<<line
    <<", expected=non-null window target, actual=nullptr, message="<<message
    <<", wparam="<<wparam<<", lparam="<<lparam;throw std::runtime_error(out.str());}
 SetLastError(ERROR_SUCCESS);
 const BOOL queued=PostMessageW(target,message,wparam,lparam);
 const DWORD error=GetLastError();
 if(!queued){std::ostringstream out;out<<"PostMessageW failed, stage="<<file<<":"<<line
    <<", expected=message queued, actual=FALSE, win32_error="<<error
    <<", message="<<message<<", wparam="<<wparam<<", lparam="<<lparam
    <<", "<<diagnostic_window_state(target);throw std::runtime_error(out.str());}
}
#define GUI_POST(target,message,wparam,lparam) checked_gui_post((target),(message),(wparam),(lparam),__FILE__,__LINE__)

inline void await_dialog_closed_until(HWND dialog,const char* stage,std::chrono::steady_clock::time_point until) {
 while(std::chrono::steady_clock::now()<until){if(!IsWindow(dialog)||!IsWindowVisible(dialog))return;SwitchToThread();}
 if(!IsWindow(dialog)||!IsWindowVisible(dialog))return;
 throw std::runtime_error(std::string("native dialog did not close, stage=")+stage+
   ", expected=hidden or destroyed, actual={"+diagnostic_window_state(dialog)+"}");
}
inline void await_dialog_closed(HWND dialog,const char* stage) {
 await_dialog_closed_until(dialog,stage,std::chrono::steady_clock::now()+std::chrono::seconds(10));
}
inline std::string diagnostic_utf8(const std::wstring& text) {
 if(text.empty()) return {};
 const int size=WideCharToMultiByte(CP_UTF8,0,text.data(),static_cast<int>(text.size()),nullptr,0,nullptr,nullptr);
 if(size<=0) return "<UTF-8 conversion failed>";
 std::string result(static_cast<size_t>(size),'\0');
 if(!WideCharToMultiByte(CP_UTF8,0,text.data(),static_cast<int>(text.size()),result.data(),size,nullptr,nullptr)) return "<UTF-8 conversion failed>";
 return result;
}
