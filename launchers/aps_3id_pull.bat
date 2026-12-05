@echo off
REM RETIRED 2026-12-05: the console pull loop is replaced by the background viewer server, which auto-pulls
REM every 5 min (checkbox + interval in the page) and has a Pull now button. This file now just starts that.
REM Use launchers\aps_3id_viewer.bat (Desktop: "APS 3-ID Viewer").
call "%~dp0aps_3id_viewer.bat"
