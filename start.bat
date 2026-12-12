@echo off
setlocal
cd /d "%~dp0"
if exist "BioImageQuantPro.exe" goto local
if not exist "dist\latest.txt" goto missing
set /p PACKAGE=<"dist\latest.txt"
if not exist "%PACKAGE%\BioImageQuantPro.exe" goto missing
start "" "%PACKAGE%\BioImageQuantPro.exe"
exit /b 0
:local
start "" "%~dp0BioImageQuantPro.exe"
exit /b 0
:missing
echo No verified package found. Run build_windows.bat first.
pause
exit /b 1