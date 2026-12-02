@echo off
setlocal EnableExtensions EnableDelayedExpansion
cd /d "%~dp0.."
set "BUILD_DIR=%~1"
if not defined BUILD_DIR set "BUILD_DIR=build"
set "CONFIG=%~2"
if not defined CONFIG set "CONFIG=Release"
set "GENERATOR=%~3"
set "CMAKE_EXE=%~4"
if not defined CMAKE_EXE for /f "delims=" %%I in ('where cmake.exe 2^>nul') do if not defined CMAKE_EXE set "CMAKE_EXE=%%I"
if not defined CMAKE_EXE (
  set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
  if not exist "!VSWHERE!" (echo CMake not found and Visual Studio Installer unavailable. 1>&2 & exit /b 1)
  for /f "delims=" %%I in ('"!VSWHERE!" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath') do set "VSROOT=%%I"
  if not defined VSROOT (echo Visual Studio C++ Build Tools not found. 1>&2 & exit /b 1)
  set "CMAKE_EXE=!VSROOT!\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\cmake.exe"
)
if not exist "!CMAKE_EXE!" (echo CMake not found: !CMAKE_EXE! 1>&2 & exit /b 1)
echo CMake: !CMAKE_EXE!
if defined GENERATOR (
  "!CMAKE_EXE!" -S . -B "!BUILD_DIR!" -G "!GENERATOR!" -A x64
) else (
  "!CMAKE_EXE!" -S . -B "!BUILD_DIR!" -A x64
)
if errorlevel 1 exit /b !errorlevel!
"!CMAKE_EXE!" --build "!BUILD_DIR!" --config "!CONFIG!"
exit /b !errorlevel!
