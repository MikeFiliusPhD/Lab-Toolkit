@echo off
rem ===================================================================
rem  3_start_tool.bat  -  run Lab Toolkit as a web page
rem
rem  Start this on any Windows pc with Python - your own, or one shared
rem  pc that others open in a browser via the address it prints.
rem  Raw .lcd and .wiff files are read directly: no ProteoWizard, no R.
rem
rem  To require a password, edit the line below:
rem      set "TOKEN=lcms2026"
rem  Everyone then opens  http://<pc>:8800/?token=lcms2026
rem ===================================================================
setlocal enabledelayedexpansion

set "PORT=8800"
set "TOKEN="

set "HERE=%~dp0"

set "PY="
set "PYA="
for /f "delims=" %%P in ('where py.exe 2^>nul') do (
  if not defined PY ( set "PY=%%P" & set "PYA=-3" )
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
  echo.
  echo   [X] Python not found. Install it from
  echo       https://www.python.org/downloads/windows/
  echo       and tick "Add python.exe to PATH".
  echo.
  pause
  exit /b 1
)

if not exist "%HERE%mstool_server.py" (
  echo   [X] mstool_server.py is not next to this .bat file.
  pause & exit /b 1
)
if not exist "%HERE%ui.html" (
  echo   [X] ui.html is not next to this .bat file.
  pause & exit /b 1
)

"%PY%" %PYA% -c "import numpy, scipy, matplotlib, lxml" >nul 2>&1
if errorlevel 1 (
  echo   Installing the libraries it needs ^(one time^)...
  "%PY%" %PYA% -m pip install numpy scipy matplotlib lxml
)

rem Check the tool can actually be imported BEFORE opening a browser at it. A browser
rem pointed at a server that died on startup just shows "can't reach this page", and
rem the real error scrolls past in this window where nobody looks.
rem The folder is passed in the environment, never pasted into the Python source:
rem %HERE% always ends in a backslash, and a raw string cannot end in one, so
rem -c "... r'%HERE%' ..." is a syntax error before Python even looks at the tool.
rem It also sidesteps spaces and quotes in the path, of which Leiden OneDrive has both.
echo   Checking the tool can start...
set "LCMS_HOME=%HERE%"
"%PY%" %PYA% -c "import os, sys; sys.path.insert(0, os.environ['LCMS_HOME']); import mstool_server" 2>"%TEMP%\lcms_import_check.txt"
if errorlevel 1 (
  echo.
  echo   [X] The tool could not start. The reason is below:
  echo.
  type "%TEMP%\lcms_import_check.txt"
  echo.
  echo   Python being used: "%PY%"
  "%PY%" %PYA% -c "import sys; print('   Version:', sys.version)"
  echo.
  echo   Send this window to Mike. Nothing has been changed on this pc.
  echo.
  pause
  exit /b 1
)
del "%TEMP%\lcms_import_check.txt" >nul 2>&1

set "URL=http://localhost:%PORT%/"
if not "%TOKEN%"=="" set "URL=http://localhost:%PORT%/?token=%TOKEN%"

echo.
echo   Starting... your browser will open in a moment.
echo   Windows may ask to allow network access - say YES for
echo   "Private networks" so laptops can reach this pc.
echo.
rem The server opens the browser itself once it is listening (one window, not two).

if "%TOKEN%"=="" (
  "%PY%" %PYA% "%HERE%mstool_server.py" --port %PORT%
) else (
  "%PY%" %PYA% "%HERE%mstool_server.py" --port %PORT% --token "%TOKEN%"
)

echo.
pause
