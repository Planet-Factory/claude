@echo off
rem Start CLAuDE: double-click this file (Windows).
rem It checks that Python 3.11+ and the packages CLAuDE needs are installed,
rem offers to install anything missing, offers to remove older copies of
rem CLAuDE from the folder this one is in (asking about each), then opens CLAuDE (see model\start_claude.py).
cd /d "%~dp0model"
if exist "%~dp0.venv\Scripts\python.exe" (
    "%~dp0.venv\Scripts\python.exe" start_claude.py %*
    goto :end
)
where py >nul 2>nul
if %errorlevel%==0 (
    py -3 start_claude.py %*
    goto :end
)
where python >nul 2>nul
if %errorlevel%==0 (
    python start_claude.py %*
    goto :end
)
echo CLAuDE needs Python 3.11 or later, which was not found on this computer.
echo Download it from https://www.python.org/downloads/ (tick "Add python.exe to PATH"),
echo then double-click this file again.
pause
:end
