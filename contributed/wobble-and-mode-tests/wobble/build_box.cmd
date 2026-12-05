@echo off
call "C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 exit /b 1
cl /nologo /O2 /arch:AVX2 /fp:precise /std:c11 /D_USE_MATH_DEFINES /D_CRT_SECURE_NO_WARNINGS square_box.c /Fe:square_box.exe
