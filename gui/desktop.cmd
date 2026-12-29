@echo off
setlocal DisableDelayedExpansion
if not defined PFF_HOME set "PFF_HOME=%LOCALAPPDATA%\PhaseFieldFracture"
for %%I in ("%PFF_HOME%") do set "PFF_HOME=%%~fI"
set "ENV_DIR=%PFF_HOME%\gui-312"
set "PYTHON_EXE=%ENV_DIR%\Scripts\python.exe"
if /i "%~1"=="start" goto launch
echo [1/3] Checking Python 3.12...
if /i not "%PROCESSOR_ARCHITECTURE%"=="AMD64" if /i not "%PROCESSOR_ARCHITEW6432%"=="AMD64" (
    echo The Windows installer requires x64. See the manual setup in README.md.
    goto failed
)
if not exist "%PYTHON_EXE%" goto system
"%PYTHON_EXE%" -I -c "import sys, pip; sys.exit(sys.version_info[:2] != (3,12))" 2>nul
if not errorlevel 1 goto launch

:system
set "CHECK=import sys, venv, ensurepip; sys.exit(sys.version_info[:2] != (3,12) or sys.maxsize <= 2**32)"
py -0p 2>nul | findstr.exe /L "3.12" >nul
if errorlevel 1 goto python
py -3.12 -I -c "%CHECK%" 2>nul
if errorlevel 1 goto python
py -3.12 -I -m venv "%ENV_DIR%"
if errorlevel 1 goto failed
goto launch

:python
where.exe python.exe 2>nul | findstr.exe /V /I /L "WindowsApps" >nul
if errorlevel 1 goto managed
python -I -c "%CHECK%" 2>nul
if errorlevel 1 goto managed
python -I -m venv "%ENV_DIR%"
if errorlevel 1 goto failed
goto launch

:managed
set "UV_PYTHON_INSTALL_DIR=%PFF_HOME%\python"
set "UV_CACHE_DIR=%PFF_HOME%\uv-cache"
set "UV_PYTHON_INSTALL_REGISTRY=0"
set "UV_PYTHON_INSTALL_BIN=0"
where.exe uv.exe >nul 2>nul
if errorlevel 1 goto download
uv.exe --no-config venv --no-project --managed-python --python 3.12 --seed --allow-existing "%ENV_DIR%"
if errorlevel 1 goto failed
goto launch

:download
echo Downloading uv 0.14.0 for Windows x64...
powershell.exe -NoProfile -NonInteractive -Command ^
  "$ErrorActionPreference='Stop'; $dir=Join-Path $env:TEMP ([guid]::NewGuid().ToString());" ^
  "New-Item -ItemType Directory -Path $dir | Out-Null; try {" ^
  "$zip=Join-Path $dir 'uv.zip'; $url='https://github.com/astral-sh/uv/releases/download/0.14.0/uv-x86_64-pc-windows-msvc.zip';" ^
  "$ProgressPreference='SilentlyContinue'; Invoke-WebRequest -UseBasicParsing -Uri $url -OutFile $zip;" ^
  "if ((Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash -ne '4599e5fcab7f4eb1c1524c2ead0a95f825971b5d32015cdc22477193b4b7e27f') {throw 'uv checksum mismatch'};" ^
  "Expand-Archive -LiteralPath $zip -DestinationPath $dir; $uv=Get-ChildItem -LiteralPath $dir -Filter uv.exe -Recurse | Select-Object -First 1;" ^
  "& $uv.FullName --no-config venv --no-project --managed-python --python 3.12 --seed --allow-existing $env:ENV_DIR; if ($LASTEXITCODE) {throw 'Python setup failed'}" ^
  "} finally {Remove-Item -LiteralPath $dir -Recurse -Force}"
if errorlevel 1 goto failed

:launch
if not exist "%PYTHON_EXE%" (
    echo Run Install-Windows.bat first.
    goto failed
)
"%PYTHON_EXE%" -I -X utf8 "%~dp0desktop.py" "%~1"
if errorlevel 1 goto failed
exit /b 0

:failed
echo Review the error above and retry Install-Windows.bat. Manual setup is in README.md.
pause
exit /b 1
