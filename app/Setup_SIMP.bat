@echo off
setlocal
cd /d "%~dp0.." || goto fail
set "PY=.venv\Scripts\python.exe"
if exist "%PY%" goto install
py -3.13 -m venv .venv
if errorlevel 1 python -m venv .venv
if not exist "%PY%" goto fail
:install
"%PY%" -c "import sys, tkinter; assert sys.version_info >= (3, 12), 'Install 64-bit Python 3.13 with Tcl/Tk'" || goto fail
"%PY%" -m pip install -r requirements.txt || goto fail
"%PY%" -m pip check || goto fail
"%PY%" -m tests.check_installation || goto fail
copy /y requirements.txt .venv\simp-requirements.txt >nul || goto fail
echo Setup complete.
exit /b 0
:fail
echo Setup failed. Check the error above. Use 64-bit Python 3.13 with Tcl/Tk and internet access.
exit /b 1
