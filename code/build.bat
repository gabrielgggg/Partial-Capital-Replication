@echo off
rem Build the solver on Windows with Intel oneAPI (ifx, OpenMP, MKL): code\bin\partial_capital.exe
rem Needs the Intel oneAPI HPC Toolkit (Fortran compiler and MKL) and the Visual Studio Build Tools (C++ workload).
setlocal
set "NoDefaultCurrentDirectoryInExePath="
call "%~dp0oneapi_env.bat"
if errorlevel 1 exit /b 1

if not exist "%~dp0build" mkdir "%~dp0build"
if not exist "%~dp0bin" mkdir "%~dp0bin"
if exist "%~dp0bin\partial_capital.exe" del "%~dp0bin\partial_capital.exe"
pushd "%~dp0build"

if not exist "mkl_vsl.obj" (
    echo Compiling the MKL VSL Fortran interface...
    ifx /nologo /c /O3 "%MKLROOT%\include\mkl_vsl.f90" /Fo:mkl_vsl.obj
)
if not exist "mkl_vsl.obj" (
    echo [ERROR] Failed to compile mkl_vsl.f90.
    popd
    exit /b 1
)

echo Compiling partial_capital.f90 with ifx, OpenMP, and MKL...
ifx /nologo /O3 /QxHost /Qopenmp /Qmkl:sequential /fp:precise /heap-arrays0 /I:"%~dp0build" /I:"%MKLROOT%\include" "%~dp0partial_capital.f90" mkl_vsl.obj /Fe:"%~dp0bin\partial_capital.exe"
popd
if not exist "%~dp0bin\partial_capital.exe" (
    echo [ERROR] Compilation failed.
    exit /b 1
)
echo [OK] Built "%~dp0bin\partial_capital.exe"
exit /b 0
