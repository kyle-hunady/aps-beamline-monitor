@echo off
REM ===================================================================
REM  APS 3-ID beamtime data: pull + view. Safe to double-click.
REM
REM  Every 5 minutes (until you close this window):
REM    1. aps_dm.py sync  - READ-ONLY Globus pull of /2026-3/Fultz-202612
REM       into results_archive\aps\3id\... (only new/changed files move;
REM       refuses > 2 GB; never writes to or deletes anything at APS)
REM    2. aps_viewer.py   - rebuilds results_archive\aps\3id\viewer.html
REM  The viewer opens in your browser on the first pass and reloads itself
REM  every 60 s, so it shows new scans as they land.
REM
REM  Also starts (minimised) the local viewer server on 127.0.0.1:8820, which runs the phonon-DOS
REM  inversion for the viewer's "Analyze selected scans" panel; the browser opens the served copy.
REM
REM  Pass  once  to do a single pull + rebuild and exit:  "APS 3-ID Pull.bat" once
REM  Another experiment:  set APS_EXP=/2026-3/Other-YYYYMM  before running.
REM  Auth problem (exit 3): run   globus login   (see knowledge\machines\aps\README.md).
REM  Tracked copy: launchers\aps_3id_pull.bat in the HEA\vasp repo.
REM ===================================================================

setlocal
title APS 3-ID pull + viewer
REM Personal settings (APS_EXP, APS_GCP_ENDPOINT, APS_PY, APS_GLOBUS_PY, APS_REPO) go in an UNTRACKED
REM launchers\local_settings.bat next to this file. Never edit the defaults below for one person's machine.
if exist "%~dp0local_settings.bat" call "%~dp0local_settings.bat"
REM Repo root: APS_REPO, else the folder above this .bat (tracked copy), else the maintainer's checkout (Desktop copy).
set "REPO=%APS_REPO%"
if "%REPO%"=="" if exist "%~dp0..\hpc_monitor\aps\aps_dm.py" set "REPO=%~dp0.."
if "%REPO%"=="" set "REPO=C:\Users\kyleh\Documents\1Research\HEA\vasp"
set "GPY=%APS_GLOBUS_PY%"
if "%GPY%"=="" set "GPY=%USERPROFILE%\envs\globus-env\Scripts\python.exe"
REM viewer needs numpy (nrs_io): APS_PY, else the maintainer's system python, else python on PATH
set "PY=%APS_PY%"
if "%PY%"=="" if exist "C:\Users\kyleh\AppData\Local\Python\pythoncore-3.14-64\python.exe" set "PY=C:\Users\kyleh\AppData\Local\Python\pythoncore-3.14-64\python.exe"
if "%PY%"=="" set "PY=python"
set "VIEW=%REPO%\results_archive\aps\3id\viewer.html"
REM served copy: the phonon-DOS button needs Python behind the page (aps_viewer_server.py, 127.0.0.1 only)
set "URL=http://127.0.0.1:8820/viewer.html"
if "%APS_EXP%"=="" set "APS_EXP=/2026-3/Fultz-202612"
set "MSYS_NO_PATHCONV=1"
set "FIRST=1"

if not exist "%GPY%" (
    echo [note] no globus-env venv at "%GPY%": using "%PY%", which then needs  pip install globus-cli
    set "GPY=%PY%"
)

REM viewer server (a second copy fails on the busy port and exits: harmless)
start "APS viewer server" /min "%PY%" -u "%REPO%\hpc_monitor\aps\aps_viewer_server.py"

:loop
echo.
echo ==== %date% %time%  pulling %APS_EXP% ====
"%GPY%" "%REPO%\hpc_monitor\aps\aps_dm.py" sync "%APS_EXP%"
set "RC=%ERRORLEVEL%"
if "%RC%"=="3" echo [AUTH] Globus login/consent or Globus Connect Personal not ready - see message above.
if "%RC%"=="5" echo [SIZE] More than 2 GB to pull - run aps_dm.py pull ... --yes by hand once you are sure.
if not "%RC%"=="0" if not "%RC%"=="3" if not "%RC%"=="5" echo [WARN] pull exit code %RC% (log: results_archive\aps\transfer_log.jsonl)

"%PY%" "%REPO%\hpc_monitor\aps\aps_viewer.py"
if "%FIRST%"=="1" (
    start "" "%URL%"
    set "FIRST=0"
)
if /i "%~1"=="once" goto :end

echo Next pull in 5 min. Close this window to stop.
timeout /t 300 /nobreak >nul
goto :loop

:end
endlocal
