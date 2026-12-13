@echo off
setlocal
cd /d "%~dp0" || goto fail
if not exist ".venv\Scripts\pythonw.exe" goto setup
fc /b requirements.txt .venv\simp-requirements.txt >nul 2>&1 && goto launch
:setup
call "app\Setup_SIMP.bat" || goto fail
:launch
start "SIMP Control Center" ".venv\Scripts\pythonw.exe" -m app.start_app || goto fail
exit /b 0
:fail
echo SIMP could not start. Check the message above.
pause
exit /b 1
