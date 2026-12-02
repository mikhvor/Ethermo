#pragma once
#include <filesystem>
#include <fstream>
#include <chrono>

// Capture the actual application window, including its child plot and controls.
void grid_screenshot(HWND window,const wchar_t* name) {
  std::filesystem::create_directories(L"../visual-evidence/tx-grid");
  RECT r{}; require(GetWindowRect(window,&r)!=0,"screenshot window rectangle");
  const int width=r.right-r.left,height=r.bottom-r.top;
  require(width>0&&height>0,"screenshot dimensions");
  HDC desktop=GetDC(nullptr), mem=CreateCompatibleDC(desktop);
  HBITMAP bitmap=CreateCompatibleBitmap(desktop,width,height);
  require(desktop&&mem&&bitmap,"screenshot DC");
  auto old=SelectObject(mem,bitmap);
  RedrawWindow(window,nullptr,nullptr,RDW_INVALIDATE|RDW_ERASE|RDW_ALLCHILDREN|RDW_UPDATENOW);
  require(PrintWindow(window,mem,0)!=0,"PrintWindow failed");
  SelectObject(mem,old);
  BITMAPINFO info{}; info.bmiHeader.biSize=sizeof(BITMAPINFOHEADER); info.bmiHeader.biWidth=width; info.bmiHeader.biHeight=-height;
  info.bmiHeader.biPlanes=1; info.bmiHeader.biBitCount=32; info.bmiHeader.biCompression=BI_RGB;
  std::vector<unsigned char> bits(static_cast<size_t>(width)*height*4);
  require(GetDIBits(mem,bitmap,0,height,bits.data(),&info,DIB_RGB_COLORS)==height,"GetDIBits failed");
  BITMAPFILEHEADER head{}; head.bfType=0x4d42;head.bfOffBits=sizeof(head)+sizeof(info.bmiHeader);head.bfSize=head.bfOffBits+static_cast<DWORD>(bits.size());
  std::ofstream out(std::filesystem::path(L"../visual-evidence/tx-grid")/name,std::ios::binary);
  out.write(reinterpret_cast<const char*>(&head),sizeof(head));out.write(reinterpret_cast<const char*>(&info.bmiHeader),sizeof(info.bmiHeader));out.write(reinterpret_cast<const char*>(bits.data()),static_cast<std::streamsize>(bits.size()));
  require(bool(out),"screenshot write failed");
  DeleteObject(bitmap);DeleteDC(mem);ReleaseDC(nullptr,desktop);
}
// Native common-dialog automation, scoped to the launched GUI process.
struct DialogSearch { DWORD pid; HWND exclude; HWND found; };
BOOL CALLBACK find_dialog(HWND w,LPARAM p) {
 auto& s=*reinterpret_cast<DialogSearch*>(p);DWORD pid=0;GetWindowThreadProcessId(w,&pid);wchar_t cls[64]{};GetClassNameW(w,cls,64);
 if(pid==s.pid&&w!=s.exclude&&IsWindowVisible(w)&&std::wstring(cls)==L"#32770"){s.found=w;return FALSE;}return TRUE;
}
HWND await_dialog(DWORD pid,HWND exclude=nullptr) {
 const auto until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
 while(std::chrono::steady_clock::now()<until){DialogSearch s{pid,exclude,nullptr};EnumWindows(find_dialog,reinterpret_cast<LPARAM>(&s));if(s.found)return s.found;SwitchToThread();}
 throw std::runtime_error("native dialog not opened");
}
BOOL CALLBACK find_name_edit(HWND w,LPARAM p) {
 wchar_t cls[32]{};GetClassNameW(w,cls,32);if(std::wstring(cls)==L"Edit"&&GetDlgCtrlID(w)==1001){*reinterpret_cast<HWND*>(p)=w;return FALSE;}return TRUE;
}
void set_dialog_filename(HWND dialog,const std::wstring& path) {
 HWND edit=nullptr;EnumChildWindows(dialog,find_name_edit,reinterpret_cast<LPARAM>(&edit));require(edit!=nullptr,"native save filename edit missing");
 require(SendMessageW(edit,WM_SETTEXT,0,reinterpret_cast<LPARAM>(path.c_str()))!=0,"native save filename");
}
void await_dialog_closed(HWND dialog) {
 const auto until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
 while(std::chrono::steady_clock::now()<until){if(!IsWindow(dialog)||!IsWindowVisible(dialog))return;SwitchToThread();}
 throw std::runtime_error("native dialog did not close");
}
void await_detail_contains(HWND win,const wchar_t* expected) {
 const auto until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
 while(std::chrono::steady_clock::now()<until){if(read_control(win,1034).find(expected)!=std::wstring::npos)return;SwitchToThread();}
 throw std::runtime_error("native save status missing");
}
void await_focus(HWND target) {
 const DWORD thread=GetWindowThreadProcessId(target,nullptr);const auto until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
 while(std::chrono::steady_clock::now()<until){GUITHREADINFO info{sizeof(info)};if(GetGUIThreadInfo(thread,&info)&&info.hwndFocus==target)return;SwitchToThread();}
 throw std::runtime_error("keyboard focus did not reach expected control");
}
void queue_key(HWND target,WPARAM key) {PostMessageW(target,WM_KEYDOWN,key,0);PostMessageW(target,WM_KEYUP,key,0);}
void await_control_text(HWND win,int id,const wchar_t* expected) {
 const auto until=std::chrono::steady_clock::now()+std::chrono::seconds(10);
 while(std::chrono::steady_clock::now()<until){if(read_control(win,id)==expected)return;SwitchToThread();}
 throw std::runtime_error("keyboard input did not reach expected text");
}

BOOL CALLBACK find_open_filename(HWND w,LPARAM p) { wchar_t cls[32]{}; GetClassNameW(w,cls,32); if(std::wstring(cls)==L"Edit"&&GetDlgCtrlID(w)==1148){*reinterpret_cast<HWND*>(p)=w;return FALSE;}return TRUE; }
