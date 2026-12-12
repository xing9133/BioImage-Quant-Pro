@echo off
setlocal
cd /d "%~dp0"
if exist ".venv-build\Scripts\python.exe" goto install
python -m venv .venv-build
if errorlevel 1 goto failed
:install
echo Installing build dependencies...
".venv-build\Scripts\python.exe" -m pip install . pyinstaller
if errorlevel 1 goto failed
echo Building and testing. This can take several minutes.
echo See build-windows.log for progress.
".venv-build\Scripts\python.exe" scripts\build_windows.py > build-windows.log 2>&1
if errorlevel 1 goto failed
type build-windows.log
echo Build succeeded. Double-click start.bat to launch.
pause
exit /b 0
:failed
if exist build-windows.log type build-windows.log
echo Build failed. Check the error above and build-windows.log.
pause
exit /b 1
