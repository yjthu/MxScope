@echo off
rem MxScope launcher (Windows). ASCII only on purpose: cmd decodes this
rem file with the active code page, so non-ASCII bytes would break parsing.
setlocal
cd /d "%~dp0"
title MxScope

set "PYEXE="
where py >nul 2>nul && set "PYEXE=py -3"
if not defined PYEXE (
  where python >nul 2>nul && set "PYEXE=python"
)
if not defined PYEXE (
  echo.
  echo [ERROR] Python 3.10+ not found.
  echo Install Python 3.12 from https://www.python.org/downloads/windows/
  echo and tick "Add python.exe to PATH", then run this file again.
  echo.
  pause
  exit /b 1
)

%PYEXE% "win\launcher.py" start %*
if errorlevel 1 (
  echo.
  echo Startup failed. See the messages above.
  pause
)
endlocal
