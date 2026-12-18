@echo off
setlocal
rem Build gpt_ad.exe against a licensed GPT installation copied into this
rem private build tree by gpt-ad/bootstrap_build.py.  Override GPT_AD_VC or
rem GPT_AD_SDK if Visual Studio/Windows SDK are installed elsewhere.
if not defined GPT_AD_VC set "GPT_AD_VC=C:\Program Files\Microsoft Visual Studio\18\Community\VC\Tools\MSVC\14.44.35207"
if not defined GPT_AD_SDK set "GPT_AD_SDK=C:\Program Files (x86)\Windows Kits\10"
set "VC=%GPT_AD_VC%"
set "SDK=%GPT_AD_SDK%"
set "INCLUDE=%VC%\include;%SDK%\Include\10.0.26100.0\ucrt;%SDK%\Include\10.0.26100.0\um;%SDK%\Include\10.0.26100.0\shared"
set "LIB=%VC%\lib\x64;%SDK%\Lib\10.0.26100.0\ucrt\x64;%SDK%\Lib\10.0.26100.0\um\x64"
set "PATH=%VC%\bin\HostX64\x64;%PATH%"
set "B=%~dp0"
for %%I in ("%~dp0..") do set "ROOT=%%~fI"
set "S=%ROOT%\src"
cd /d C:\Windows\Temp
cl /nologo /c /TP /MD /O2 /DNDEBUG /D_CONSOLE /D_CRT_SECURE_NO_WARNINGS /I"%B%kernel" /Fo"%B%kernel\gps.obj" "%B%kernel\gps.c"
if errorlevel 1 exit /b 11
cl /nologo /c /TP /MD /O2 /DNDEBUG /D_CONSOLE /D_CRT_SECURE_NO_WARNINGS /I"%B%kernel" /Fo"%B%ad_elements.obj" "%S%\ad_elements.cpp"
if errorlevel 1 exit /b 12
rem OpenMP is used only by the N-body tangent/costate controller and the
rem parallel pairwise space-charge element.  The Intel OpenMP library provides
rem the vcomp compatibility symbols expected by MSVC /openmp.
cl /nologo /c /TP /MD /O2 /openmp /DNDEBUG /D_CONSOLE /D_CRT_SECURE_NO_WARNINGS /I"%B%kernel" /Fo"%B%ad_controller.obj" "%S%\ad_controller.cpp"
if errorlevel 1 exit /b 13
cl /nologo /c /TP /MD /O2 /openmp /DNDEBUG /D_CONSOLE /D_CRT_SECURE_NO_WARNINGS /I"%B%kernel" /Fo"%B%ad_spacecharge.obj" "%S%\ad_spacecharge.cpp"
if errorlevel 1 exit /b 15
cl /nologo /c /TP /MD /O2 /DNDEBUG /D_CONSOLE /D_CRT_SECURE_NO_WARNINGS /I"%B%kernel" /Fo"%B%ad_maps.obj" "%S%\ad_maps.cpp"
if errorlevel 1 exit /b 16
cl /nologo /c /TP /MD /O2 /DNDEBUG /D_CONSOLE /D_CRT_SECURE_NO_WARNINGS /I"%B%kernel" /Fo"%B%ad_rf.obj" "%S%\ad_rf.cpp"
if errorlevel 1 exit /b 17
link /nologo /largeaddressaware /DELAYLOAD:OpenCL.dll /nodefaultlib:vcomp libiomp5md.lib /libpath:"%B%intel" /ignore:4099 /OUT:"%B%bin\gpt_ad.exe" "%B%kernel\gps.obj" "%B%ad_elements.obj" "%B%ad_controller.obj" "%B%ad_spacecharge.obj" "%B%ad_maps.obj" "%B%ad_rf.obj" "%B%kernel\gptelems.lib" "%B%kernel\kernel.lib" "%B%kernel\gdf.lib" "%B%kernel\Utils.lib"
if errorlevel 1 exit /b 14
echo BUILD_OK
