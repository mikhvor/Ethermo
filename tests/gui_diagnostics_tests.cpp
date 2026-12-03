#include "gui_diagnostics.hpp"
#include <iostream>

int main() {
 try {
  checked_gui_post(nullptr,WM_KEYDOWN,VK_RETURN,0,"null target self-test",41);
  std::cerr<<"null window target was not rejected\n";return 5;
 } catch(const std::runtime_error& error) {
  const std::string message=error.what();
  for(const char* item:{"null target self-test:41","expected=non-null window target","actual=nullptr","not attempted"})
   if(message.find(item)==std::string::npos){std::cerr<<"missing null diagnostic: "<<item<<"\n";return 6;}
 }
 HWND invalid=reinterpret_cast<HWND>(static_cast<UINT_PTR>(0x12345678));
 if(IsWindow(invalid)) return 2;
 try {
  checked_gui_post(invalid,WM_KEYDOWN,VK_RETURN,0,"self-test stage",42);
  std::cerr<<"PostMessageW failure was not detected\n";return 3;
 } catch(const std::runtime_error& error) {
  const std::string message=error.what();
  for(const char* item:{"self-test stage:42","expected=message queued","actual=FALSE",
                        "win32_error=","message=256","exists=0","visible=0"})
   if(message.find(item)==std::string::npos){std::cerr<<"missing diagnostic field: "<<item<<"\n";return 4;}
  std::cout<<message<<"\n";
 }
 await_dialog_closed(nullptr,"already closed self-test");
 HWND visible=CreateWindowExW(WS_EX_NOACTIVATE|WS_EX_TOOLWINDOW,L"STATIC",L"isolated timeout fixture",
                              WS_POPUP|WS_VISIBLE,-32000,-32000,20,20,nullptr,nullptr,GetModuleHandleW(nullptr),nullptr);
 if(!visible || !IsWindowVisible(visible)) {if(visible)DestroyWindow(visible);return 7;}
 try {
  await_dialog_closed_until(visible,"timeout self-test",std::chrono::steady_clock::now());
  DestroyWindow(visible);std::cerr<<"visible dialog timeout was not detected\n";return 8;
 } catch(const std::runtime_error& error) {
  const std::string message=error.what();
  for(const char* item:{"stage=timeout self-test","expected=hidden or destroyed", "actual={", "exists=1", "visible=1", "class=[Static]"})
   if(message.find(item)==std::string::npos){DestroyWindow(visible);std::cerr<<"missing timeout diagnostic: "<<item<<"\n";return 9;}
  std::cout<<message<<"\n";
 }
 DestroyWindow(visible);
 std::cout<<"diagnostic self-test passed\n";
 return 0;
}
