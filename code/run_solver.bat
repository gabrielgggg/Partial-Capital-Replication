@echo off
rem Run code\bin\partial_capital.exe with the oneAPI runtime on the PATH; all arguments pass through.
setlocal
set "NoDefaultCurrentDirectoryInExePath="
call "%~dp0oneapi_env.bat"
if errorlevel 1 exit /b 1
"%~dp0bin\partial_capital.exe" %*
