@echo off
rem Put the Intel oneAPI compiler and runtime on the PATH, unless that was already done in this shell.
rem Looks for setvars.bat in %ONEAPI_ROOT%, else in the default install folder.
if defined SETVARS_COMPLETED exit /b 0
set "SETVARS=C:\Program Files (x86)\Intel\oneAPI\setvars.bat"
if defined ONEAPI_ROOT set "SETVARS=%ONEAPI_ROOT%\setvars.bat"
if not exist "%SETVARS%" (
    echo [ERROR] Intel oneAPI not found: "%SETVARS%". Install the oneAPI HPC Toolkit or set ONEAPI_ROOT.
    exit /b 1
)
rem setvars.bat of oneAPI 2026.1 may not find Visual Studio 2026 (version 18) on its own
set "VS18=C:\Program Files (x86)\Microsoft Visual Studio\18\BuildTools"
if not defined VS2026INSTALLDIR if exist "%VS18%" set "VS2026INSTALLDIR=%VS18%"
call "%SETVARS%" intel64 >nul
if errorlevel 1 (
    echo [ERROR] "%SETVARS%" failed.
    exit /b 1
)
exit /b 0
