# Onboarding: run the APS monitor on your own laptop (Windows)

About 20 minutes, done once per laptop. Each step names what success looks like.

## 1. Python

- **Viewer python:** any Python ≥ 3.10 with numpy (`python -m pip install numpy`).
- **Globus CLI:** `python -m pip install globus-cli`, either into that same python or into a separate venv. If
  Windows blocks `globus.exe` ("An Application Control policy has blocked this file" = Smart App Control),
  always call it as `python -m globus_cli ...`. That is what the scripts do.

Success: `python -m globus_cli version` prints a version.

## 2. Globus login and APS consent

1. Run `python -m globus_cli login`. A browser opens. Log in with your **own** institutional identity.
2. List the 3-ID collection once:
   `python -m globus_cli ls 70ecfd49-9d75-40a2-a598-11454cf6e0af:/`
   The first time, it stops with `ConsentRequired` and prints a `globus session consent '...data_access]'`
   command. Run that exact command and click Allow in the browser.
3. You can read an experiment folder only if **your badge** is on that experiment's APS DM user list. Seeing a
   folder's name does not mean you can open it. If you get `PERMISSION_DENIED`, the PI or the beamline contact
   asks APS DM to add your badge. There is nothing to change on the Globus side.

Success: `python -m globus_cli ls 70ecfd49-9d75-40a2-a598-11454cf6e0af:/2026-3/` lists run folders.
Other beamlines: `python -m globus_cli endpoint search "APS DM"` (collections are named `APS:DM:<BL>`).

## 3. Globus Connect Personal (your laptop as a Globus endpoint)

1. Install Globus Connect Personal and log in with the same identity.
2. In its Options → Access, add this repo's `results_archive` folder (create it first) as an allowed path,
   **writable**. Other folders fail with `Path not allowed`.
3. Find your endpoint ID: `python -m globus_cli endpoint local-id`.

Success: GCP's tray icon shows connected, and you have an endpoint UUID.

## 4. Your local settings (untracked)

Create `launchers/local_settings.bat` (gitignored, never committed) with your own values:

```bat
set "APS_GCP_ENDPOINT=<your endpoint UUID from step 3>"
set "APS_EXP=/2026-3/<PI>-<YYYYMM>"
set "APS_PY=C:\path\to\python.exe"
REM optional, if globus-cli is in a separate venv:
set "APS_GLOBUS_PY=C:\path\to\venv\Scripts\python.exe"
```

These override the defaults in the code. **Do not edit the defaults in the tracked files** for your machine.
They are the maintainer's, and changing them breaks the maintainer's setup the next time they pull.

## 5. Run it

1. Check auth: `python hpc_monitor\aps\aps_dm.py status` (exit 0 = ready; exit 3 = login, consent or GCP not
   ready, and it prints what to run).
2. Double-click `launchers\aps_3id_viewer.bat`. No console window appears: a background server starts and the
   browser opens `http://127.0.0.1:8820/viewer.html`.
3. The header shows what is happening: **Pull now** (immediate pull), **auto-pull every N min** (on by default,
   remembered), and a status line (`Live: last pull 16:09: nothing new · next in 4:12`, `Pulling from APS...`, or a
   red message saying what to fix). Double-clicking again while it runs just reopens the page. "stop server" in the
   header stops it.
   **Only one server per laptop**: a second launch detects the first and only opens the page.

Data lands in `results_archive/aps/3id/<run>/<experiment>/`. The transfer log is
`results_archive/aps/transfer_log.jsonl`.

## Reading an .mda file

An MDA file is raw scan data: EPICS synApps `sscan`/`saveData` format (big-endian XDR). It holds positioner
arrays, detector arrays and extra PVs. `python hpc_monitor\aps\nrs_io.py scan_0001.mda` lists the channels,
and `--csv out.csv` exports the columns. APS's own viewer is `mdaviz` (`pip install mdaviz`).

## 3-ID-B channel map (Dec 2026)

`3idb:HR2_EAO.VAL` = HR energy (keV; 21.541 keV is the ¹⁵¹Eu resonance), `3idb:m10.VAL` = HRM crystal angle
(µrad), `3idb:m37`/`m38` = sample stage (mm). Detectors: `3ida:scaler1.S2–S5`, `3idb:scaler1.S5–S8` (S8 = side
APDs, the NRIXS signal; S6 = forward APD). There is no pressure PV in the MDA files, so record pressure in
`records/scan_notes.csv`. Full map: `records/channel_names.csv`.
