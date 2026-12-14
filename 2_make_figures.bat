@echo off
rem ===================================================================
rem  2_make_figures.bat  -  make the figures
rem
rem  Keep this next to lcms_fig.py, e.g.  ...\Lab_Toolkit\Code\
rem
rem  Drag a data folder onto this file, or double-click and pick one.
rem  Writes a "figures" subfolder inside it: one PDF and PNG per
rem  sample, the panel CSVs, and summary.csv.
rem
rem  Raw .lcd and .wiff + .wiff.scan files are read directly; .mzML works too.
rem
rem  For calculated masses, impurity naming and journal styling, make a
rem  config.toml (see config_example.toml) and run instead:
rem     python lcms_fig.py config.toml
rem ===================================================================
setlocal enabledelayedexpansion

echo.
echo   ====  Lab Toolkit - make figures  ====
echo.

set "HERE=%~dp0"
set "TARGET=%~1"
if not "%TARGET%"=="" goto :have_target

set "PICK=%TEMP%\mstool_pick2.txt"
powershell -NoProfile -Command "Add-Type -AssemblyName System.Windows.Forms; $f = New-Object System.Windows.Forms.FolderBrowserDialog; $f.Description = 'Pick the folder with your .lcd / .wiff files'; $f.SelectedPath = '%HERE%..'; $null = $f.ShowDialog(); $f.SelectedPath" > "%PICK%" 2>nul
if exist "%PICK%" set /p TARGET=<"%PICK%"
if exist "%PICK%" del "%PICK%"
if "%TARGET%"=="" (
  echo   No folder chosen. Drag a data folder onto this file, or run it again.
  echo.
  pause
  exit /b 1
)

:have_target
if "%TARGET:~-1%"=="\" set "TARGET=%TARGET:~0,-1%"
echo   Folder: %TARGET%

if not exist "%HERE%lcms_fig.py" (
  echo.
  echo   [X] lcms_fig.py is not next to this .bat file.
  echo       Both must sit in the same folder, e.g. Lab_Toolkit\Code\
  echo.
  pause
  exit /b 1
)

rem ---------- how many data files are there? ----------
set /a NM=0
for %%F in ("%TARGET%\*.lcd" "%TARGET%\*.wiff" "%TARGET%\*.mzML") do set /a NM+=1
if %NM%==0 (
  echo.
  echo   [X] No .lcd, .wiff or .mzML files in that folder.
  echo.
  pause
  exit /b 1
)
echo   Found : %NM% data file^(s^)

rem ---------- find a REAL python ----------
rem  The Microsoft Store stub in WindowsApps answers to "where python"
rem  but does nothing, so it is skipped deliberately.
set "PY="
set "PYA="
for /f "delims=" %%P in ('where py.exe 2^>nul') do (
  if not defined PY (
    set "PY=%%P"
    set "PYA=-3"
  )
)
if not defined PY (
  for /f "delims=" %%P in ('where python.exe 2^>nul') do (
    if not defined PY (
      echo %%P | find /i "WindowsApps" >nul
      if errorlevel 1 set "PY=%%P"
    )
  )
)
if not defined PY (
  for %%D in ("%LOCALAPPDATA%\Programs\Python" "%ProgramFiles%\Python311" "%ProgramFiles%\Python312" "%ProgramFiles%\Python313") do (
    for /f "delims=" %%E in ('dir /b /s "%%~D\python.exe" 2^>nul') do if not defined PY set "PY=%%E"
  )
)

if not defined PY (
  echo.
  echo   [X] Python is not installed on this pc.
  echo.
  echo       Get it from  https://www.python.org/downloads/windows/
  echo       IMPORTANT: tick "Add python.exe to PATH" in the installer.
  echo.
  echo       Then run this file again - it will install what it needs.
  echo.
  pause
  exit /b 1
)
echo   Python: %PY% %PYA%

rem ---------- check the libraries ----------
"%PY%" %PYA% -c "import numpy, scipy, matplotlib, lxml" >nul 2>&1
if errorlevel 1 (
  echo.
  echo   Installing the libraries it needs ^(one time, ~1 min^)...
  echo.
  "%PY%" %PYA% -m pip install numpy scipy matplotlib lxml
  "%PY%" %PYA% -c "import numpy, scipy, matplotlib, lxml" >nul 2>&1
  if errorlevel 1 (
    echo.
    echo   Retrying into your user folder...
    "%PY%" %PYA% -m pip install --user numpy scipy matplotlib lxml
    "%PY%" %PYA% -c "import numpy, scipy, matplotlib, lxml" >nul 2>&1
  )
  if errorlevel 1 (
    echo.
    echo   [X] Could not install them. Run this in Command Prompt and send me what it says:
    echo       "%PY%" %PYA% -m pip install numpy scipy matplotlib lxml
    echo.
    pause
    exit /b 1
  )
  echo.
  echo   Libraries installed.
)

echo.
echo   ----------------------------------------------------------
"%PY%" %PYA% "%HERE%lcms_fig.py" "%TARGET%"
echo   ----------------------------------------------------------
echo.

if exist "%TARGET%\figures" (
  echo   Done. Figures are in:
  echo      %TARGET%\figures
  echo.
  choice /c yn /n /m "   Open that folder now? [y/n] "
  if not errorlevel 2 start "" "%TARGET%\figures"
) else (
  echo   [X] No figures folder was made - see the messages above.
)

echo.
pause
