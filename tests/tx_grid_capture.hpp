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
