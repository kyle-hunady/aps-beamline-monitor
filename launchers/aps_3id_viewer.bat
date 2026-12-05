@echo off
REM ===================================================================
REM  APS 3-ID Viewer: double-click to open the live beamtime viewer.
REM
REM  Starts the viewer server in the BACKGROUND (no console window) and
REM  opens http://127.0.0.1:8820/viewer.html. The server:
REM    - pulls new files from APS over Globus every 5 min (read-only at APS);
REM      turn it off / change the interval with the checkbox in the page;
REM    - has a "Pull now" button for an immediate pull;
REM    - runs the phonon-DOS panel.
REM  Already running? It just opens the page again. To stop it: "stop server"
REM  link in the page header. Log: results_archive\aps\viewer_server.log
REM
REM  Personal settings (APS_EXP, APS_GCP_ENDPOINT, APS_PY, APS_GLOBUS_PY, APS_REPO) go in an UNTRACKED
REM  launchers\local_settings.bat next to this file. Never edit the defaults below for one person's machine.
REM  Tracked copy: launchers\aps_3id_viewer.bat.
REM ===================================================================
setlocal
if exist "%~dp0local_settings.bat" call "%~dp0local_settings.bat"
set "REPO=%APS_REPO%"
if "%REPO%"=="" if exist "%~dp0..\hpc_monitor\aps\aps_viewer_server.py" set "REPO=%~dp0.."
if "%REPO%"=="" set "REPO=C:\Users\kyleh\Documents\1Research\HEA\vasp"
set "PY=%APS_PY%"
if "%PY%"=="" if exist "C:\Users\kyleh\AppData\Local\Python\pythoncore-3.14-64\python.exe" set "PY=C:\Users\kyleh\AppData\Local\Python\pythoncore-3.14-64\python.exe"
if "%PY%"=="" set "PY=python"
REM pythonw = the same python without a console window
set "PYW=%PY:python.exe=pythonw.exe%"
if not exist "%PYW%" set "PYW=pythonw"
if "%APS_EXP%"=="" set "APS_EXP=/2026-3/Fultz-202612"
set "MSYS_NO_PATHCONV=1"
start "" "%PYW%" "%REPO%\hpc_monitor\aps\aps_viewer_server.py" --open
endlocal
