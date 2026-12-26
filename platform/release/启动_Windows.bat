@echo off
rem Start MxScope (Windows). ASCII only for cmd code-page safety.
setlocal
cd /d "%~dp0"

set "PYEXE="
where py >nul 2>nul && set "PYEXE=py -3"
if not defined PYEXE (
  where python >nul 2>nul && set "PYEXE=python"
)
if not defined PYEXE (
  echo [ERROR] Python 3.11+ not found.
  pause
  exit /b 1
)

%PYEXE% "platform\win\launcher.py" start %*
if errorlevel 1 (
  echo.
  echo Startup failed. Run 安装_Windows.bat first, or read messages above.
  pause
)
endlocal
