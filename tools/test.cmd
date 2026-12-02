@echo off
setlocal EnableExtensions EnableDelayedExpansion
cd /d "%~dp0.."
set "BUILD_DIR=%~1"
if not defined BUILD_DIR set "BUILD_DIR=build"
set "CONFIG=%~2"
if not defined CONFIG set "CONFIG=Release"
call "%~dp0build.cmd" "!BUILD_DIR!" "!CONFIG!" "%~3" "%~4"
if errorlevel 1 exit /b !errorlevel!
set "CTEST_EXE=%~5"
if not defined CTEST_EXE if not "%~4"=="" set "CTEST_EXE=%~dp4ctest.exe"
if not defined CTEST_EXE for /f "delims=" %%I in ('where ctest.exe 2^>nul') do if not defined CTEST_EXE set "CTEST_EXE=%%I"
if not defined CTEST_EXE (
  set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
  if not exist "!VSWHERE!" (echo CTest not found and Visual Studio Installer unavailable. 1>&2 & exit /b 1)
  for /f "delims=" %%I in ('"!VSWHERE!" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath') do set "VSROOT=%%I"
  if not defined VSROOT (echo Visual Studio C++ Build Tools not found. 1>&2 & exit /b 1)
  set "CTEST_EXE=!VSROOT!\Common7\IDE\CommonExtensions\Microsoft\CMake\CMake\bin\ctest.exe"
)
if not exist "!CTEST_EXE!" (echo CTest not found: !CTEST_EXE! 1>&2 & exit /b 1)
echo CTest: !CTEST_EXE!
"!CTEST_EXE!" --test-dir "!BUILD_DIR!" -C "!CONFIG!" --output-on-failure --no-tests=error
exit /b !errorlevel!
