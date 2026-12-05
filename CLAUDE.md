# CLAUDE.md: rules for an AI assistant working in this repo

This repo is shared by more than one person (Kyle Hunady, maintainer; Ihab Elmasri, contributor), and each
runs it on their own laptop with their **own** Globus identity, endpoint, paths and Python. Code that works
for one person must keep working for the other after every push.

## Hard rules

1. **Never hard-code anything personal into tracked files.** That covers usernames, home paths
   (`C:\Users\<name>\...`), e-mail addresses, Globus endpoint or collection UUIDs that belong to one laptop,
   experiment paths, and Python install paths. Personal values go in environment variables or the untracked
   `launchers/local_settings.bat`, which the launcher reads first. Supported variables: `APS_GCP_ENDPOINT`,
   `APS_EXP`, `APS_PY`, `APS_GLOBUS_PY`, `APS_REPO`, `APS_RECORDS`.
2. **Do not change existing defaults to suit the current machine.** A default such as the maintainer's endpoint
   ID or Python path is what the maintainer's own setup relies on. Replacing it with yours breaks theirs on
   their next pull. Add an override (env var, or a new optional setting) instead.
3. **Never commit credentials or anything credential-shaped:** Globus tokens (`%LOCALAPPDATA%\globus\`,
   `storage.db`), `.env` files, passwords, password files, API keys, SSH keys. Do not read, print or copy them
   either. If a task seems to need one, stop and ask the human.
4. **Never commit data.** `results_archive/`, `*.mda`, images and logs from a beamtime are unpublished. They are
   gitignored; never force-add them (`git add -f`).
5. **APS stays read-only.** `aps_dm.py` must only list, stat and transfer FROM the APS collection. Never add a
   Globus mkdir / rename / delete / `--delete-destination-extra`. `python hpc_monitor/aps/aps_dm.py selftest`
   enforces this. Run it before every commit.
6. **Do not touch Globus or GitHub auth state** (`globus logout`, `globus session` changes, `gh auth switch`,
   credential helpers, repo settings, collaborator lists). Those belong to the human at the keyboard.
7. **Do not rewrite shared history:** no force-push and no rebase of `main`. Use a branch and a PR for anything
   larger than a small fix.

## Before every commit

- `python hpc_monitor/aps/aps_dm.py selftest` passes.
- `git diff --staged` contains no personal path, ID, address, token or data file.
- If you added a setting, document it in `docs/ONBOARDING.md` §4 and give it a default that changes nothing for
  existing users.

## Layout note

The code keeps the maintainer's research-repo layout (`hpc_monitor/aps/`, `launchers/`, `results_archive/`) so
the same files can be copied between the two repos unchanged. Keep that layout and the relative paths
(`REPO = Path(__file__).parents[2]`).
