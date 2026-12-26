@echo off
setlocal
cd /d "%~dp0"
set "PYEXE="
where py >nul 2>nul && set "PYEXE=py -3"
if not defined PYEXE (
  where python >nul 2>nul && set "PYEXE=python"
)
if not defined PYEXE (
  echo [ERROR] Python not found.
  pause
  exit /b 1
)
%PYEXE% "win\launcher.py" stop
timeout /t 2 >nul
endlocal
