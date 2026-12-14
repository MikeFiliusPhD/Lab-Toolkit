@echo off
rem ===================================================================
rem  1_convert_folder.bat  -  LC-MS conversion station
rem
rem  Keep this next to convert_uv.R and lcms_fig.py, e.g.
rem      ...\Lab_Toolkit\Code\
rem
rem  Drag a data folder onto this file, or double-click and pick one.
rem  It writes, next to every raw file:
rem     <name>.mzML      the MS data      (ProteoWizard msconvert)
rem     <name>_UV.csv    the UV traces    (R + chromConverter, .lcd only)
rem     <name>_meta.txt  run metadata     (.lcd only)
rem
rem  If msconvert cannot be found automatically, put its full path in a
rem  file called  msconvert_path.txt  next to this .bat, e.g.
rem     C:\Program Files\ProteoWizard\ProteoWizard 3.0.25000\msconvert.exe
rem ===================================================================
setlocal enabledelayedexpansion

echo.
echo   ====  Convert LC-MS raw data  ====
echo.

set "HERE=%~dp0"
set "TARGET=%~1"
if not "%TARGET%"=="" goto :have_target

set "PICK=%TEMP%\mstool_pick.txt"
powershell -NoProfile -Command "Add-Type -AssemblyName System.Windows.Forms; $f = New-Object System.Windows.Forms.FolderBrowserDialog; $f.Description = 'Pick the folder with your raw LC-MS data'; $f.SelectedPath = '%HERE%..'; $null = $f.ShowDialog(); $f.SelectedPath" > "%PICK%" 2>nul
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
echo.

rem =============== find msconvert ===============
set "MSC="

rem (1) a path you wrote down yourself
if exist "%HERE%msconvert_path.txt" (
  set /p MSC=<"%HERE%msconvert_path.txt"
  if not exist "!MSC!" (
    echo   [!] msconvert_path.txt points at something that is not there:
    echo       !MSC!
    set "MSC="
  )
)

rem (2) on PATH
if not defined MSC (
  for /f "delims=" %%P in ('where msconvert.exe 2^>nul') do if not defined MSC set "MSC=%%P"
)

rem (3) the usual install roots, searched recursively
if not defined MSC (
  echo   Looking for msconvert...
  for %%R in (
    "%ProgramFiles%\ProteoWizard"
    "%ProgramFiles(x86)%\ProteoWizard"
    "%LOCALAPPDATA%\Apps"
    "%ProgramFiles%\Skyline"
    "%LOCALAPPDATA%\Programs"
    "C:\ProteoWizard"
  ) do (
    if not defined MSC if exist "%%~R" (
      for /f "delims=" %%E in ('dir /b /s "%%~R\msconvert.exe" 2^>nul') do if not defined MSC set "MSC=%%E"
    )
  )
)

rem =============== find Rscript ===============
set "RS="
for /f "delims=" %%P in ('where Rscript.exe 2^>nul') do if not defined RS set "RS=%%P"
if not defined RS (
  for /f "delims=" %%D in ('dir /b /ad /o-n "%ProgramFiles%\R\R-*" 2^>nul') do (
    if not defined RS if exist "%ProgramFiles%\R\%%D\bin\Rscript.exe" set "RS=%ProgramFiles%\R\%%D\bin\Rscript.exe"
  )
)

rem =============== MS ===============
if not defined MSC (
  echo.
  echo   ==================================================================
  echo    [X]  msconvert.exe NOT FOUND - no .mzML files will be made.
  echo.
  echo    Find it by running this in Command Prompt:
  echo        where /r "%%ProgramFiles%%" msconvert.exe
  echo        where /r "%%LOCALAPPDATA%%" msconvert.exe
  echo.
  echo    Then paste the full path into a new text file called
  echo        msconvert_path.txt
  echo    saved next to this .bat, and run this again.
  echo   ==================================================================
  echo.
) else (
  echo   MS  : %MSC%
  rem msconvert does not expand wildcards itself, so call it once per file.
  for %%E in (lcd wiff wiff2 raw) do (
    for %%F in ("%TARGET%\*.%%E") do (
      if exist "%TARGET%\%%~nF.mzML" (
        echo         skip  %%~nxF  ^(mzML already there^)
      ) else (
        echo         convert  %%~nxF
        "%MSC%" "%%~fF" --mzML --64 --zlib -o "%TARGET%"
      )
    )
  )
  rem some vendors store a run as a FOLDER (Agilent .d, Waters .raw)
  for %%E in (d raw) do (
    for /d %%F in ("%TARGET%\*.%%E") do (
      if exist "%TARGET%\%%~nF.mzML" (
        echo         skip  %%~nxF  ^(mzML already there^)
      ) else (
        echo         convert  %%~nxF
        "%MSC%" "%%~fF" --mzML --64 --zlib -o "%TARGET%"
      )
    )
  )
)

echo.

rem =============== UV ===============
if not defined RS (
  echo   [X] Rscript not found - no UV will be read from .lcd files.
  echo       Install R, then in R: install.packages^("chromConverter"^)
) else (
  if exist "%TARGET%\*.lcd" (
    echo   UV  : %RS%
    "%RS%" "%HERE%convert_uv.R" "%TARGET%"
  ) else (
    echo   UV  : no .lcd files here, nothing to read.
  )
)

rem =============== what came out ===============
set /a NMZ=0
set /a NUV=0
for %%F in ("%TARGET%\*.mzML") do set /a NMZ+=1
for %%F in ("%TARGET%\*_UV.csv") do set /a NUV+=1

echo.
echo   ------------------------------------------------------------
echo    In %TARGET%:
echo       %NMZ%  .mzML file^(s^)      ^(the MS data^)
echo       %NUV%  _UV.csv file^(s^)    ^(the UV traces^)
echo   ------------------------------------------------------------
if %NMZ%==0 (
  echo    No mzML means no figures - fix msconvert above before step 2.
) else (
  echo    Now drag the same folder onto 2_make_figures.bat.
)
echo.
pause
