@echo off
rem Read-only environment check: python version, venv, deps, config, data dir, port.
setlocal
cd /d "%~dp0"
set "PYEXE="
where py >nul 2>nul && set "PYEXE=py -3"
if not defined PYEXE (
  where python >nul 2>nul && set "PYEXE=python"
)
if not defined PYEXE (
  echo [ERROR] Python not found. Install Python 3.12 and tick "Add to PATH".
  pause
  exit /b 1
)
%PYEXE% "win\launcher.py" check
echo.
pause
endlocal
