# APS beamline monitor

Live view of an APS beamtime's data on your own laptop. **Double-click `launchers/aps_3id_viewer.bat`**: a
background server (no console window) opens the viewer, copies new files from APS Data Management over Globus
every 5 minutes (read-only at APS; checkbox and interval in the page header) and rebuilds the page. The viewer plots MDA
scans (pick any X/Y, log-y, divide by a monitor), shows images and text files, and has a **Pull now** button
for an immediate pull.

Built for 3-ID (¹⁵¹Eu NRIXS/NFS, Fultz group, Dec 2026), but the pull works for any APS DM collection.

**First time on a new machine: read [docs/ONBOARDING.md](docs/ONBOARDING.md).** It covers the Globus login,
the per-collection consent, Globus Connect Personal, and your local settings file.

## Files

| File | What it does |
|---|---|
| `hpc_monitor/aps/aps_dm.py` | Globus CLI wrapper: `status`, `runs`, `find`, `tree`, `new`, `pull`, `sync`, `selftest`. **Read-only at APS by construction**: `selftest` fails if a write verb (mkdir, rename, delete) appears in the file. |
| `hpc_monitor/aps/aps_viewer.py` | Builds `results_archive/aps/3id/viewer.html` from everything pulled. Needs numpy. |
| `hpc_monitor/aps/aps_viewer_server.py` | The background server: serves `http://127.0.0.1:8820/viewer.html` (localhost only), auto-pulls every N min, runs **Pull now**. API: `GET /api/state`, `POST /api/pull`, `POST /api/auto?on=&every=`, `POST /api/stop`. Log: `results_archive/aps/viewer_server.log`. |
| `hpc_monitor/aps/nrs_io.py` | Pure-Python MDA (EPICS sscan, XDR) reader. `python nrs_io.py file.mda` lists the channels. |
| `launchers/aps_3id_viewer.bat` | **The one launcher.** Starts the server hidden (pythonw) and opens the page; if it is already running it just opens the page. Stop it with "stop server" in the page header. |
| `launchers/aps_3id_pull.bat` | Retired console loop; now just calls `aps_3id_viewer.bat`. |
| `records/channel_names.csv` | PV → readable name and role for the 3-ID-B channels. Edit freely. |
| `records/scan_notes.csv` | Your per-scan notes (sample, pressure, T). Header only here; fill it during your beamtime. |

## What is not here, on purpose

- **No data.** Beamtime data is unpublished and lands in `results_archive/`, which is gitignored. Never commit it.
- **No credentials.** Globus tokens live in your own `%LOCALAPPDATA%\globus\`. Keep them out of the repo.
- **Phonon DOS button.** The viewer's "Phonon DOS" panel calls an NRIXS inversion (`nrs_live`) and DFT/MLIP
  predictions that live in the maintainer's research repo. They are unpublished, so they are not included. In
  this checkout that button reports `No module named nrs_live`, and everything else works.

## Contributing

Push to a branch and open a pull request, or push small fixes straight to `main`. Before you push:

1. `python hpc_monitor/aps/aps_dm.py selftest` passes.
2. `git diff --staged` has no personal paths, endpoint IDs, e-mail addresses, tokens, passwords or data files.
   Personal settings belong in `launchers/local_settings.bat` (gitignored). See [CLAUDE.md](CLAUDE.md) for the
   rules an AI assistant working in this repo must follow.

Maintainer: Kyle Hunady. Contributors: Ihab Elmasri.
