@echo off
rem Keep this file ASCII-only: cmd mis-parses UTF-8 text in .bat files.
setlocal EnableExtensions EnableDelayedExpansion
set "PYTHONUTF8=1"
cd /d "%~dp0"

rem ---- find Python ----
set "PY="
where python >nul 2>nul && set "PY=python"
if not defined PY where py >nul 2>nul && set "PY=py"
if not defined PY (
    echo Python 3 was not found. Please install it first.
    pause
    exit /b 1
)
if not exist "primer_calc.py" (
    echo primer_calc.py not found. Keep it in the same folder as this bat.
    pause
    exit /b 1
)

rem ---- command-line mode: primer_calc.bat SENSE ANTISENSE [-t template ...] ----
if not "%~2"=="" if not exist "%~1" (
    %PY% primer_calc.py %*
    echo.
    pause
    exit /b
)

rem ---- drop a template file onto this bat to preload it ----
set "TPL="
if not "%~1"=="" if exist "%~1" set "TPL=%~1"

echo ============================================
echo   Primer calculator
echo ============================================

:again
echo.
set "S="
set "A="
set /p "S=Sense primer 5'-3' (Enter to quit): "
if not defined S goto :end
set /p "A=AntiSense primer 5'-3': "
if not defined A goto :end
set "S=%S: =%"
set "A=%A: =%"

if defined TPL (
    echo Template: !TPL!
    set "T2="
    set /p "T2=Enter = keep this template, type a new path to change it, N = no template: "
) else (
    set "T2="
    set /p "T2=Template file GenBank/FASTA (drag the file here; Enter = no template): "
)
if defined T2 (
    if /i "!T2!"=="N" (
        set "TPL="
    ) else (
        set "TPL=!T2:"=!"
    )
)

set "SHAPE="
if defined TPL (
    if not exist "!TPL!" (
        echo Template not found: !TPL!
        set "TPL="
        goto :again
    )
    set "M="
    set /p "M=Template shape: Enter = auto from file, C = circular, L = linear: "
    if /i "!M!"=="C" set "SHAPE=--circular"
    if /i "!M!"=="L" set "SHAPE=--linear"
)

echo.
echo --------------------------------------------
if defined TPL (
    %PY% primer_calc.py %S% %A% -t "!TPL!" !SHAPE!
) else (
    %PY% primer_calc.py %S% %A%
)
echo --------------------------------------------

echo.
set "R="
set /p "R=Another pair? (Y/N, default N): "
if /i "!R!"=="Y" goto :again

:end
echo.
pause
endlocal
