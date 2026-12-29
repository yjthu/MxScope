@echo off
rem Stop MxScope (Windows). ASCII only.
setlocal
cd /d "%~dp0"
set "PYEXE="
where py >nul 2>nul && set "PYEXE=py -3"
if not defined PYEXE (
  where python >nul 2>nul && set "PYEXE=python"
)
%PYEXE% "platform\win\launcher.py" stop
pause
endlocal
