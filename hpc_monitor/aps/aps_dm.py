#!/usr/bin/env python3
"""aps_dm.py -- READ-ONLY command-line access to APS Data Management (DM) collections over Globus.

  python hpc_monitor/aps/aps_dm.py status
  python hpc_monitor/aps/aps_dm.py find  [/2026-3/Fultz-202612] [-k nrixs,nfs,euptp] [--depth 4] [--since 2026-12-01] [--ext .mda]
  python hpc_monitor/aps/aps_dm.py tree  [/2026-3/Fultz-202612] [--depth 4]
  python hpc_monitor/aps/aps_dm.py new   [/2026-3/Fultz-202612] [--pull]          # files new/changed since the last snapshot
  python hpc_monitor/aps/aps_dm.py pull  /2026-3/Fultz-202612/data/scans [--dry-run] [--max-gb 2] [--yes]
  python hpc_monitor/aps/aps_dm.py sync  [/2026-3/Fultz-202612]                    # = pull of the whole experiment, incremental
  python hpc_monitor/aps/aps_dm.py runs  [-k fultz]                                # one listing per run dir, names only
  python hpc_monitor/aps/aps_dm.py selftest

READ-ONLY BY CONSTRUCTION: the only Globus verbs this file ever issues are `ls`, `stat`, `endpoint show`,
`whoami`, `task show/event-list/cancel` and `transfer` with the APS collection as the SOURCE. No mkdir / rename /
delete / --delete-destination-extra anywhere (selftest greps this file to keep it that way).

Incremental: transfers use `--sync-level checksum` (Globus skips files already identical on the laptop; the docs
say a failed transfer must be restarted at CHECKSUM level). `new` diffs a JSON snapshot of the listing.
Size guard: `pull` refuses more than --max-gb (default 2 GB) without --yes.
Log: every transfer appends one JSON line to results_archive/aps/transfer_log.jsonl (task id, status, files,
bytes, faults, first error). Payload lands in results_archive/aps/<beamline>/<path> (gitignored: unpublished).

Auth (Kyle's browser steps, once): `globus login`, then per collection the data_access consent printed by the
CLI on first `ls` (exit 4). APS experiment dirs are mode 0750/0550 owned by a PER-EXPERIMENT group: you can read
only experiments whose DM user list includes you. Detail: knowledge/machines/aps/README.md.
Exit codes: 0 ok, 2 transfer fault, 3 auth/consent/GCP not ready, 4 timeout, 5 size guard refused.
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import subprocess
import sys
import time
from pathlib import Path

# python -m globus_cli through the PSF-signed venv python; Scripts\globus.exe is blocked by Smart App Control.
# Override with APS_GLOBUS_PY; if that venv is absent, the current python must have globus-cli installed.
GLOBUS_PY = Path(os.environ.get("APS_GLOBUS_PY") or Path.home() / "envs" / "globus-env" / "Scripts" / "python.exe")
if not GLOBUS_PY.exists():
    GLOBUS_PY = Path(sys.executable)
GLOBUS = [str(GLOBUS_PY), "-m", "globus_cli"]
KYLE_GLOBUS = f'& "{GLOBUS_PY}" -m globus_cli'
COLLECTIONS = {"3id": "70ecfd49-9d75-40a2-a598-11454cf6e0af"}   # APS:DM:3ID (GCSv5 mapped, owner dmadmin)
# Globus Connect Personal endpoint of THIS machine: each user sets APS_GCP_ENDPOINT to their own (`globus endpoint local-id`).
LAPTOP = os.environ.get("APS_GCP_ENDPOINT", "a8d76b28-7b3e-11f1-a3e4-02f0d340f1a1")
REPO = Path(__file__).resolve().parents[2]
ARCHIVE = REPO / "results_archive" / "aps"                        # on GCP's Access list; payload gitignored
LOG = ARCHIVE / "transfer_log.jsonl"
DEFAULT_EXP = os.environ.get("APS_EXP", "/2026-3/Fultz-202612")
ENV = dict(os.environ, MSYS_NO_PATHCONV="1")                      # Git Bash would mangle /2026-3/... silently


def remote_path(p: str) -> str:
    for pre in ("C:/Program Files/Git/", "C:\\Program Files\\Git\\"):
        if p.startswith(pre):
            p = "/" + p[len(pre):].replace("\\", "/")
    if not p.startswith("/"):
        raise SystemExit(f"remote path must be absolute, got {p!r}")
    return p.rstrip("/") or "/"


def laptop_path(local: Path) -> str:
    """GCP on Windows wants /C/a/b (absolute; /~/ is refused against the Access list)."""
    p = local.resolve()
    return "/" + p.drive.rstrip(":") + p.as_posix()[len(p.drive):]


def run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([*GLOBUS, *args], capture_output=True, text=True, env=ENV)


def gj(*args: str) -> dict:
    r = run(*args, "-F", "json")
    if r.returncode == 4:
        sys.stderr.write((r.stderr or r.stdout).strip() + "\n")
        sys.exit(3)
    if r.returncode:
        raise RuntimeError(f"globus {' '.join(args[:2])}: {(r.stderr or r.stdout).strip()[-600:]}")
    return json.loads(r.stdout)


class Remote:
    def __init__(self, beamline: str = "3id"):
        self.bl, self.ep = beamline, COLLECTIONS[beamline]
        self.denied: list[str] = []

    def ls(self, path: str) -> list[dict] | None:
        r = run("ls", f"{self.ep}:{path}/", "-F", "json")
        if r.returncode == 4:
            sys.stderr.write((r.stderr or r.stdout).strip() + "\n")
            sys.exit(3)
        if r.returncode:
            if "PERMISSION_DENIED" in r.stderr or "PermissionDenied" in r.stderr:
                self.denied.append(path)
                return None
            raise RuntimeError(f"ls {path}: {r.stderr.strip()[-400:]}")
        return json.loads(r.stdout)["DATA"]

    def walk(self, top: str, depth: int, max_listings: int = 500):
        """BFS; yields (relpath, entry). Depth 0 = only `top`'s own entries. Never descends past `depth`."""
        top = remote_path(top)
        q, n = [(top, 0)], 0
        while q:
            p, d = q.pop(0)
            if n >= max_listings:
                print(f"[walk] stopped at {max_listings} listings; {len(q) + 1} dirs unvisited (raise --max-listings)")
                return
            ents = self.ls(p)
            n += 1
            for e in ents or []:
                full = f"{p.rstrip('/')}/{e['name']}"
                yield full[len(top):].lstrip("/"), e
                if e["type"] == "dir" and d < depth:
                    q.append((full, d + 1))


def snapshot(remote: Remote, top: str, depth: int) -> dict:
    return {rel: {"size": e["size"], "mtime": e["last_modified"]}
            for rel, e in remote.walk(top, depth) if e["type"] == "file"}


def match(rel: str, e: dict, kw: list[str], since: str | None, ext: list[str]) -> bool:
    if kw and not any(k in rel.lower() for k in kw):
        return False
    if since and e["last_modified"][:10] < since:
        return False
    if ext and e["type"] == "file" and not any(rel.lower().endswith(x) for x in ext):
        return False
    return True


def human(n: float) -> str:
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024 or u == "TB":
            return f"{n:.0f} {u}" if u == "B" else f"{n:.1f} {u}"
        n /= 1024


def tree_lines(entries: list[tuple[str, dict]]) -> list[str]:
    """Directory tree with per-dir file count, total size (recursive) and newest mtime."""
    agg: dict[str, list] = {"": [0, 0, ""]}
    files_in: dict[str, list] = {}
    for rel, e in entries:
        parts = rel.split("/")
        if e["type"] == "dir":
            agg.setdefault(rel, [0, 0, ""])
            continue
        for i in range(len(parts)):
            a = agg.setdefault("/".join(parts[:i]), [0, 0, ""])
            a[0] += 1
            a[1] += e["size"]
            a[2] = max(a[2], e["last_modified"][:16])
        files_in.setdefault("/".join(parts[:-1]), []).append((parts[-1], e))
    out = [f"./  [{agg[''][0]} files, {human(agg[''][1])}, newest {agg[''][2]}]"]
    for d in sorted(k for k in agg if k):
        lvl = d.count("/") + 1
        n, s, m = agg[d]
        out.append(f"{'  ' * lvl}{d.rsplit('/', 1)[-1]}/  [{n} files, {human(s)}, newest {m or '-'}]")
    for d, fl in sorted(files_in.items()):
        if len(fl) <= 12:
            lvl = (d.count("/") + 1 if d else 0) + 1
            for name, e in sorted(fl):
                out.append(f"{'  ' * lvl}- {d + '/' if d else ''}{name}  {human(e['size'])}  {e['last_modified'][:16]}")
    return out


def log(rec: dict) -> None:
    LOG.parent.mkdir(parents=True, exist_ok=True)
    rec = {"utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"), **rec}
    with LOG.open("a", encoding="utf-8") as f:
        f.write(json.dumps(rec) + "\n")


def gcp_ready() -> bool:
    ep = gj("endpoint", "show", LAPTOP)
    if not ep.get("gcp_connected") or ep.get("gcp_paused"):
        print("[gcp] Globus Connect Personal is not connected (start it from the Start menu / tray)")
        return False
    return True


def transfer(remote: Remote, items: list[tuple[str, bool]], label: str, timeout: int, dry: bool) -> int:
    """items: (remote abs path, is_dir). Source is ALWAYS the APS collection, destination ALWAYS the laptop."""
    lines = []
    for p, is_dir in items:
        dest = ARCHIVE / remote.bl / p.lstrip("/")
        lines.append(f'{"--recursive " if is_dir else ""}"{p}" "{laptop_path(dest)}"')
    batch = ARCHIVE / ".globus_batch.txt"
    ARCHIVE.mkdir(parents=True, exist_ok=True)
    batch.write_text("\n".join(lines) + "\n", encoding="utf-8")
    args = ["transfer", remote.ep, LAPTOP, "--batch", str(batch), "--label", label[:128], "--sync-level", "checksum",
            "--verify-checksum", "--preserve-timestamp", "--notify", "off"]
    if dry:
        args.append("--dry-run")
    r = run(*args, "-F", "json")
    batch.unlink(missing_ok=True)
    if r.returncode:
        print(f"[pull] submit failed: {(r.stderr or r.stdout).strip()[-600:]}")
        log({"label": label, "status": "SUBMIT_FAILED", "error": (r.stderr or r.stdout).strip()[-300:]})
        return 3 if r.returncode == 4 else 2
    if dry:
        print(f"[pull] dry run OK ({len(lines)} item(s)); nothing submitted")
        return 0
    task = json.loads(r.stdout)["task_id"]
    print(f"[pull] task {task}: {len(lines)} item(s) -> {(ARCHIVE / remote.bl).relative_to(REPO)}")
    t0 = time.time()
    while True:
        s = gj("task", "show", task)
        st = s.get("status")
        if st in ("SUCCEEDED", "FAILED") or time.time() - t0 > timeout:
            break
        time.sleep(5)
    err = ""
    if s.get("faults") or st == "FAILED":
        ev = gj("task", "event-list", task, "--filter-errors", "--limit", "5").get("DATA", [])
        err = "; ".join(f"{e.get('code')}: {(e.get('details') or e.get('description') or '')[:200]}" for e in ev)
    rec = {"label": label, "task": task, "status": st, "files": s.get("files_transferred"),
           "skipped_identical": s.get("files_skipped"), "bytes": s.get("bytes_transferred"),
           "faults": s.get("faults"), "error": err, "items": [p for p, _ in items]}
    log(rec)
    print(f"[pull] {st}: {rec['files']} files, {human(rec['bytes'] or 0)}, {rec['skipped_identical']} already "
          f"identical, {rec['faults']} fault(s){' -- ' + err if err else ''}")
    if st == "SUCCEEDED":
        return 0
    if st != "FAILED":
        print(f"[pull] still {st} after {timeout} s; task left running (globus task show {task})")
        return 4
    return 2


# ------------------------------------------------------------------ commands
def cmd_status(a) -> int:
    who = run("whoami")
    print(f"[auth] {who.stdout.strip() or who.stderr.strip()}")
    if who.returncode:
        print(f"[auth] Kyle runs (PowerShell): {KYLE_GLOBUS} login")
        return 3
    r = Remote(a.beamline)
    root = r.ls("/")
    print(f"[aps] {a.beamline} collection {r.ep}: root readable, {len(root)} entries")
    return 0 if gcp_ready() else 3


def cmd_runs(a) -> int:
    r = Remote(a.beamline)
    kw = [k.lower() for k in a.keywords.split(",")] if a.keywords else []
    for run_dir in sorted(e["name"] for e in r.ls("/") if e["type"] == "dir" and e["name"][:2] == "20"):
        for e in r.ls(f"/{run_dir}") or []:
            if not kw or any(k in e["name"].lower() for k in kw):
                print(f"/{run_dir}/{e['name']}  {e['permissions']}  group={e.get('group')}  {e['last_modified'][:16]}")
    return 0


def cmd_find(a) -> int:
    r = Remote(a.beamline)
    kw = [k.lower() for k in a.keywords.split(",")] if a.keywords else []
    ext = [x.lower() for x in a.ext.split(",")] if a.ext else []
    hits = [(rel, e) for rel, e in r.walk(a.path, a.depth, a.max_listings) if match(rel, e, kw, a.since, ext)]
    for rel, e in hits:
        print(f"{e['type'][:4]:4s} {human(e['size']):>9s}  {e['last_modified'][:16]}  {remote_path(a.path)}/{rel}")
    print(f"[find] {len(hits)} match(es); permission denied: {r.denied or 'none'}")
    return 0


def cmd_tree(a) -> int:
    r = Remote(a.beamline)
    ents = list(r.walk(a.path, a.depth, a.max_listings))
    print(remote_path(a.path))
    print("\n".join(tree_lines(ents)))
    if r.denied:
        print(f"[tree] permission denied (not on that experiment's DM user list): {r.denied}")
    return 0


def snap_file(remote: Remote, top: str) -> Path:
    return ARCHIVE / remote.bl / ".snapshots" / (remote_path(top).strip("/").replace("/", "__") + ".json")


def cmd_new(a) -> int:
    r = Remote(a.beamline)
    sf = snap_file(r, a.path)
    old = json.loads(sf.read_text()) if sf.exists() else {}
    cur = snapshot(r, a.path, a.depth)
    added = sorted(k for k in cur if k not in old)
    changed = sorted(k for k in cur if k in old and cur[k] != old[k])
    for k in added:
        print(f"NEW      {human(cur[k]['size']):>9s}  {cur[k]['mtime'][:16]}  {k}")
    for k in changed:
        print(f"CHANGED  {human(cur[k]['size']):>9s}  {cur[k]['mtime'][:16]}  {k}  (was {human(old[k]['size'])})")
    print(f"[new] {len(added)} new, {len(changed)} changed, {len(cur)} files total"
          + ("" if old else "  (first snapshot: everything counts as new)"))
    rc = 0
    if a.pull and (added or changed):
        if not gcp_ready():
            return 3
        top = remote_path(a.path)
        rc = transfer(r, [(f"{top}/{k}", False) for k in added + changed], f"aps-dm new {top}", a.timeout, False)
    if rc == 0:
        sf.parent.mkdir(parents=True, exist_ok=True)
        sf.write_text(json.dumps(cur, indent=1))
    return rc


def stamp_local(remote: Remote, files: dict[str, dict]) -> int:
    """Set each local copy's mtime to the APS last_modified (LOCAL files only). --preserve-timestamp covers new
    transfers; this also fixes files pulled before it and files a checksum sync skipped. Only when sizes match."""
    n = 0
    for p, e in files.items():
        f = ARCHIVE / remote.bl / p.lstrip("/")
        if f.is_file() and f.stat().st_size == e["size"]:
            t = dt.datetime.fromisoformat(e["last_modified"]).timestamp()
            if abs(f.stat().st_mtime - t) > 1:
                os.utime(f, (t, t))
                n += 1
    return n


def cmd_pull(a) -> int:
    r = Remote(a.beamline)
    items, total, files = [], 0, {}
    for p in a.paths:
        p = remote_path(p)
        st = gj("stat", f"{r.ep}:{p}")
        if st.get("type") == "dir":
            for rel, e in r.walk(p, 50, a.max_listings):
                if e["type"] == "file":
                    files[f"{p}/{rel}"] = e
                    total += e["size"]
            items.append((p, True))
        else:
            total += st.get("size", 0)
            files[p] = st
            items.append((p, False))
    print(f"[pull] {len(items)} item(s), {human(total)} on APS (Globus skips what is already identical locally)")
    if total > a.max_gb * 1e9 and not a.yes:
        print(f"[pull] REFUSED: {human(total)} > --max-gb {a.max_gb}. Re-run with --yes once the path is confirmed.")
        return 5
    # Nothing new? Skip the Globus task entirely (a 5-min loop otherwise files ~12 no-op tasks/hour).
    def same(p, e):
        f = ARCHIVE / r.bl / p.lstrip("/")
        return (f.is_file() and f.stat().st_size == e["size"] and
                abs(f.stat().st_mtime - dt.datetime.fromisoformat(e["last_modified"]).timestamp()) <= 1)
    if files and not a.dry_run and all(same(p, e) for p, e in files.items()):
        print(f"[pull] nothing new: all {len(files)} file(s) already identical locally (size + APS time); no task submitted")
        # heartbeat (overwritten, not appended): the viewer's NOT POLLING banner counts a no-op check as a good pull
        (ARCHIVE / "last_check.json").write_text(json.dumps({"utc": dt.datetime.now(dt.timezone.utc).isoformat(
            timespec="seconds"), "status": "NOTHING_NEW", "files": len(files)}), encoding="utf-8")
        return 0
    if not a.dry_run and not gcp_ready():
        return 3
    rc = transfer(r, items, a.label or f"aps-dm pull {items[0][0]}", a.timeout, a.dry_run)
    if rc == 0 and not a.dry_run:
        n = stamp_local(r, files)
        if n:
            print(f"[pull] set {n} local file time(s) to the APS modification time")
    return rc


def selftest() -> int:
    src = Path(__file__).read_text(encoding="utf-8")
    src = src.split('"""', 2)[2].split("def selftest", 1)[0]       # code only: skip docstring + this test
    forbidden = ['"' + v + '"' for v in ("rm", "delete", "mkdir", "rename")] + ["--delete-destination" + "-extra"]
    bad = [f for f in forbidden if f in src]
    assert not bad, f"write verbs present: {bad}"
    assert remote_path("C:/Program Files/Git/2026-3/X/") == "/2026-3/X"
    assert laptop_path(Path("C:/Users/x/y")) == "/C/Users/x/y"
    e = lambda t, s, m: {"type": t, "size": s, "last_modified": m}
    ents = [("data", e("dir", 4096, "2026-12-05")), ("data/scans", e("dir", 4096, "2026-12-05")),
            ("data/scans/scan_0001.mda", e("file", 3404, "2026-12-05 00:03:17")),
            ("data/scans/scan_0002.mda", e("file", 5324, "2026-12-05 00:06:38")),
            ("system/meta.yaml", e("file", 90, "2026-12-04 23:13:06"))]
    t = "\n".join(tree_lines(ents))
    assert "./  [3 files" in t and "scans/  [2 files" in t, t
    assert match("data/scans/scan_0001.mda", ents[2][1], ["scan"], "2026-12-05", [".mda"])
    assert not match("system/meta.yaml", ents[4][1], [], "2026-12-05", [])
    print("selftest PASS")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--beamline", default="3id", choices=sorted(COLLECTIONS))
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    sp = sub.add_parser("runs"); sp.add_argument("-k", "--keywords", default="")
    for name in ("find", "tree", "new", "sync"):
        sp = sub.add_parser(name)
        sp.add_argument("path", nargs="?", default=DEFAULT_EXP)
        sp.add_argument("--depth", type=int, default=6)
        sp.add_argument("--max-listings", type=int, default=500)
        sp.add_argument("--timeout", type=int, default=3600)
        if name == "find":
            sp.add_argument("-k", "--keywords", default="", help="comma list, case-insensitive, matched on the path")
            sp.add_argument("--since", help="YYYY-MM-DD: only entries modified on/after")
            sp.add_argument("--ext", default="", help="comma list of file suffixes, e.g. .mda,.h5")
        if name == "new":
            sp.add_argument("--pull", action="store_true", help="download the new/changed files, then save the snapshot")
        if name == "sync":
            sp.add_argument("--max-gb", type=float, default=2.0)
            sp.add_argument("--yes", action="store_true")
            sp.add_argument("--dry-run", action="store_true")
    sp = sub.add_parser("pull")
    sp.add_argument("paths", nargs="+")
    sp.add_argument("--max-gb", type=float, default=2.0)
    sp.add_argument("--yes", action="store_true")
    sp.add_argument("--dry-run", action="store_true")
    sp.add_argument("--label")
    sp.add_argument("--timeout", type=int, default=3600)
    sp.add_argument("--max-listings", type=int, default=5000)
    sub.add_parser("selftest")
    a = ap.parse_args(argv)
    if a.cmd == "selftest":
        return selftest()
    if not GLOBUS_PY.exists():
        sys.exit(f"globus-env python missing at {GLOBUS_PY} (knowledge/ops/conda_environments.md)")
    if a.cmd == "sync":
        a.paths, a.label = [a.path], f"aps-dm sync {remote_path(a.path)}"
        return cmd_pull(a)
    return {"status": cmd_status, "runs": cmd_runs, "find": cmd_find, "tree": cmd_tree,
            "new": cmd_new, "pull": cmd_pull}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
