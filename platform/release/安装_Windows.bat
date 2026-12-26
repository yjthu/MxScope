@echo off
rem MxScope installer (Windows). ASCII only: cmd decodes this file with the
rem active code page, so non-ASCII bytes would break parsing.
setlocal
cd /d "%~dp0"

set "PYEXE="
where py >nul 2>nul && set "PYEXE=py -3"
if not defined PYEXE (
  where python >nul 2>nul && set "PYEXE=python"
)
if not defined PYEXE (
  echo [ERROR] Python 3.11+ not found. Install Python 3.12 from python.org
  echo         and tick "Add python.exe to PATH", then run this again.
  pause
  exit /b 1
)

echo == MxScope install ==
echo.
echo License: MxScope is free software under GPL-3.0-or-later.
echo Anyone, including companies, may use, modify and redistribute it free of charge;
echo redistribution must comply with the GPL (share source, keep notices, no extra terms).
echo   LICENSE                    full GPL-3.0-or-later text
echo   NOTICE.md / LICENSE.en     licensing statement (incl. optional commercial licence/services)
echo   LICENSE-COMMERCIAL.md      commercial licence and services (paid, optional)
echo   THIRD-PARTY.md / DATA-SOURCES.md   third-party licences and demo data attribution
echo Continuing means you agree to comply with the GPL.
echo To skip this notice in automation: install-windows.bat --accept-license
echo.
if /I "%~1"=="--accept-license" goto license_ok
set /p ACCEPT=Type yes to accept the license terms:
if /I not "%ACCEPT%"=="yes" (
  echo License not accepted. Installation cancelled.
  pause
  exit /b 2
)
:license_ok

%PYEXE% "platform\win\launcher.py" install
if errorlevel 1 goto fail
%PYEXE% "platform\win\launcher.py" install-analysis
if errorlevel 1 goto fail

echo.
echo Done. Start with: platform\启动_Windows.bat
echo Then in the browser: http://127.0.0.1:8765/
pause
exit /b 0

:fail
echo.
echo Install failed, see messages above.
pause
exit /b 1
