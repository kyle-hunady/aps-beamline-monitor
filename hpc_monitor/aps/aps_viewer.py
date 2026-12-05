#!/usr/bin/env python3
"""aps_viewer.py -- build a self-refreshing HTML browser for the APS data pulled by aps_dm.py.

  python hpc_monitor/aps/aps_viewer.py [--root results_archive/aps/3id] [--out <root>/viewer.html] [--refresh 60]

Left: every pulled file (newest scan first). Right: the selected file --
  .mda  -> interactive plot (choose X, one or more Y, log-y, divide by a monitor) + header + data table + CSV download
  image -> shown inline;  text (.yaml/.txt/.csv/.json/.log) -> shown as text;  anything else -> name, size, date.
The page reloads itself every --refresh s (keeps the selected file and plot choices), so leaving it open while the
Desktop "APS 3-ID Pull.bat" loop runs (pull -> rebuild every 5 min) shows new scans as they land.
A file:// page cannot list a folder, so everything (MDA columns, text) is embedded at build time; images are linked.
MDA parsing: euppt/workstreams/beamline/nrixs/nrs_io.py (pure-Python XDR reader).
"""
from __future__ import annotations

import argparse
import datetime as dt
import html
import importlib.util
import json
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "results_archive" / "aps" / "3id"
LOG = REPO / "results_archive" / "aps" / "transfer_log.jsonl"
# Hand-edited records live with the PROJECT (tracked in git), not with the gitignored payload.
# Override with APS_RECORDS; a standalone checkout (no euppt/) uses <repo>/records.
_REC_DEFAULT = REPO / "euppt" / "workstreams" / "beamline" / "beamtime_2026-12"
RECORDS = Path(os.environ.get("APS_RECORDS") or (_REC_DEFAULT if _REC_DEFAULT.is_dir() else REPO / "records"))
PLOTLY = "https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"   # same pin as nrs_live.py
# Offline first: copy a plotly.min.js already shipped inside a local plotly python package to <root>/.lib/, load
# that, and fall back to the CDN only if it is missing (the beamline / a sleeping laptop may be offline).
LOCAL_PLOTLY_SOURCES = [Path(sys.prefix) / "Lib" / "site-packages" / "plotly" / "package_data" / "plotly.min.js",
                        *sorted((Path.home() / "miniconda3" / "envs").glob("*/Lib/site-packages/plotly/package_data/plotly.min.js"))]


def local_plotly(out: Path) -> str | None:
    dest = out.parent / ".lib" / "plotly.min.js"
    if not dest.exists():
        src = next((p for p in LOCAL_PLOTLY_SOURCES if p.exists()), None)
        if src is None:
            return None
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(src.read_bytes())
    return dest.relative_to(out.parent).as_posix()
TEXT_EXT = {".yaml", ".yml", ".txt", ".csv", ".json", ".log", ".md", ".cfg", ".ini", ".dat"}
IMG_EXT = {".png", ".jpg", ".jpeg", ".gif", ".tif", ".tiff", ".bmp", ".webp"}
TEXT_CAP = 200_000


def _nrs_io():
    p = Path(__file__).with_name("nrs_io.py")                    # standalone checkout ships it beside this file
    if not p.exists():
        p = REPO / "euppt" / "workstreams" / "beamline" / "nrixs" / "nrs_io.py"
    spec = importlib.util.spec_from_file_location("nrs_io", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def mda_record(nrs_io, path: Path) -> dict:
    d = nrs_io.read_mda(path)
    s = d["scan"]
    n = int(s.get("curr_pt") or 0)
    cols = []
    for p in s["positioners"]:
        name = p["name"] or p.get("readback_name") or f"P{p['number']}"
        cols.append({"name": name, "desc": p.get("desc", ""), "unit": p.get("unit", ""), "kind": "positioner",
                     "data": [float(v) for v in list(p["data"])[:n]]})
    for q in s["detectors"]:
        cols.append({"name": q["name"], "desc": q.get("desc", ""), "unit": q.get("unit", ""), "kind": "detector",
                     "data": [float(v) for v in list(q["data"])[:n]]})
    # NRIXS energy axis: a keV positioner spanning < 1 eV gets a meV column relative to its midpoint
    if cols and cols[0]["unit"].strip().lower() == "kev" and len(cols[0]["data"]) > 1:
        e = cols[0]["data"]
        if max(e) - min(e) < 1e-3:
            mid = 0.5 * (max(e) + min(e))
            cols.insert(1, {"name": "dE_meV", "desc": f"HR energy - {mid:.6f} keV", "unit": "meV", "kind": "derived",
                            "data": [(v - mid) * 1e6 for v in e]})
    return {"type": "mda", "scan_name": s.get("name"), "time": s.get("time"), "npts": s.get("npts"), "acquired": n,
            "rank": d["rank"], "dims": d["dims"], "extra_pvs": d.get("extra_pvs", {}),
            "triggers": [t.get("name") for t in s.get("triggers", [])], "cols": cols}


def peak_score(y: list[float]) -> float:
    """(max - median)/sqrt(median+1): structure above counting noise. ~1 empty channel, >>10 a real peak."""
    v = sorted(x for x in y if x == x)
    if not v:
        return -1.0
    med = v[len(v) // 2]
    return -1.0 if med < 0 else (v[-1] - med) / (med + 1) ** 0.5


def despike(y: list[float], others: list[list[float]] = ()) -> tuple[list[float], list[int], list[int]]:
    """One-point peak test. A point > 5x(larger neighbour + 1) and >= 20 counts is a SPIKE (glitch, removed) unless
    another delayed channel also jumps at the same point (> 3x its median + 3) -- then it is a CONFIRMED one-point
    resonance and kept. At 0.83 meV steps with HR-energy quanta skipping points, a real resonance can be one point
    wide (scan 16: forward 502 + side 35 at the same point). Scan 11's 315 had no second channel live -> spike
    (Kyle 2026-12-04). Returns (cleaned y, spike indices, confirmed indices)."""
    out, sp, ok = list(y), [], []
    for i in range(len(y)):
        nb = [y[j] for j in (i - 1, i + 1) if 0 <= j < len(y)]
        if nb and y[i] > 5 * (max(nb) + 1) and y[i] >= 20:
            if any(len(o) > i and o[i] > 3 * sorted(o)[len(o) // 2] + 3 for o in others):
                ok.append(i)
            else:
                out[i] = sum(nb) / len(nb)
                sp.append(i)
    return out, sp, ok


def peak3(y: list[float]) -> int:
    """Index of the max 3-point running sum: a real peak spans neighbours at these step sizes."""
    s = [sum(y[max(0, i - 1):i + 2]) for i in range(len(y))]
    return s.index(max(s))


NICKS: dict = {}   # pv -> short nickname (channel_names.csv 'nick'), e.g. 3idb:scaler1.S8 -> 'NRIXS delayed'
ROLES: dict = {}   # pv -> role (nrixs | nfs | monitor | temp | energy | sample | timer | other)


def classify(rec: dict, labels: dict) -> None:
    """Add kind / x-axis / range / strongest channel to an MDA record (what the scan was FOR, guessed from X)."""
    cols = rec["cols"]
    if not cols:
        rec["kind"] = "empty"
        return
    x = cols[0]
    tag = f"{x['name']} {x['desc']}".lower()
    det = [c for c in cols if c["kind"] == "detector" and not c["name"].endswith(".T") and c["data"]]
    lab = lambda c: labels.get(c["name"]) or c["desc"] or c["name"]
    nk = lambda c: "dE" if c["name"] == "dE_meV" else (NICKS.get(c["name"]) or lab(c))
    best = max(det, key=lambda c: peak_score(c["data"]), default=None)
    s = peak_score(best["data"]) if best else -1
    xs = next((c for c in cols if c["name"] == "dE_meV"), x)
    y = best
    if "_eao" in tag or "energy" in tag:
        # an energy scan is FOR the nuclear signal: plot the gated (delayed) channel with the most structure
        delayed = [c for c in det if "delayed" in lab(c).lower()]
        oth = lambda c: [o["data"] for o in delayed if o is not c]
        # plot the SAMPLE's channel: skip one labelled 'NOT EuPtP' (D06 = forward + top APD behind a Eu2O3 film)
        pick = [c for c in delayed if "not euptp" not in lab(c).lower()] or delayed
        y = max(pick, key=lambda c: peak_score(despike(c["data"], oth(c))[0]), default=best)
        clean, spikes, confirmed = despike(y["data"], oth(y)) if y is not None else ([], [], [])
        sc = peak_score(clean) if y is not None else -1
        span = (max(xs["data"]) - min(xs["data"])) if xs["data"] else 0
        if sc > 5:
            i = max(confirmed, key=lambda j: clean[j]) if confirmed else peak3(clean)
            where = f"{x['data'][i]:.6f} keV" if x["data"] else f"{xs['data'][i]:+.1f} meV"
            purpose = (f"resonance at {where} ({clean[i]:.0f} counts)" if sc > 15
                       else f"weak peak at {where} ({clean[i]:.0f} counts)")
        else:
            purpose = "resonance search, no clear peak"
        if spikes and y is not None:
            purpose += "; one-point spike" + ("s" if len(spikes) > 1 else "") + " ignored at " + ", ".join(
                f"{x['data'][j]:.6f} keV ({y['data'][j]:.0f})" for j in spikes)
        if confirmed and y is not None:
            purpose += "; one-point peak confirmed by a second delayed channel at " + ", ".join(
                f"{x['data'][j]:.6f} keV" for j in confirmed)
        rec["spikes"] = spikes
        kind = ("energy scan" if span < 30 else "wide energy scan") + f": {purpose}"
    elif ("sam" in tag or "neat" in tag) and any(
            "delayed" in lab(c).lower() and sorted(c["data"])[len(c["data"]) // 2] >= 3 for c in det):
        # sitting ON resonance and moving the sample: the point is the delayed (nuclear) signal vs position
        delayed = [c for c in det if "delayed" in lab(c).lower()]
        side = [c for c in delayed if "side" in lab(c).lower()] or delayed
        y = max(side, key=lambda c: sum(c["data"]))
        i = peak3(y["data"])
        kind = (f"on-resonance {nk(x)} scan: best {nk(y)} at {x['data'][i]:.4g} {x['unit'].strip()}"
                f" ({y['data'][i]:.0f} counts)")
        rec.update(default_y_all=[cols.index(c) for c in delayed])
    elif "theta" in tag or "hrs" in tag or "hrm" in tag:
        kind = "HRM crystal rocking: monochromator alignment"
    elif "sam" in tag:
        kind = "sample centering in the beam"
    elif "neat" in tag:
        kind = "NEAT stage alignment"
    else:
        kind = f"motor scan of {x['desc'] or x['name']}"
    # count rates (Hz) of the delayed channels: peak point, and the inelastic mean (|dE| > 2.5 meV from the peak)
    tcol = next((c for c in cols if c["name"].endswith("scaler1.T") and c["name"].startswith("3idb")), None)
    rates = {}
    if tcol and tcol["data"]:
        for c in det:
            if "delayed" not in lab(c).lower():
                continue
            t = tcol["data"]
            i = c["data"].index(max(c["data"]))
            r = {"peak_Hz": round(c["data"][i] / t[i], 2) if t[i] else None}
            if xs is not x:   # energy scan: inelastic = away from the peak
                far = [j for j in range(len(t)) if abs(xs["data"][j] - xs["data"][i]) > 2.5]
                if far and sum(t[j] for j in far):
                    r["inel_Hz"] = round(sum(c["data"][j] for j in far) / sum(t[j] for j in far), 3)
                    r["inel_counts"] = int(sum(c["data"][j] for j in far))
            rates[nk(c)] = r
    rec["rates"] = rates
    rng = f"{min(xs['data']):.4g} .. {max(xs['data']):.4g} {xs['unit']}" if xs["data"] else "-"
    xl = "dE (meV)" if xs is not x else f"{nk(x)} ({x['unit'].strip()})" if x["unit"].strip() else nk(x)
    rec.update(kind=kind, xaxis=xl, xrange=rng, yaxis=(nk(y) if y else ""),
               title=f"{nk(y) if y else 'counts'} vs {xl}: {kind.split(': ', 1)[-1] if ': ' in kind else kind}",
               default_x=cols.index(xs), default_y=rec.pop("default_y_all", None) or ([cols.index(y)] if y else []),
               best=(lab(best) if best else ""), best_score=round(s, 1))


def read_csv_dicts(path: Path) -> list[dict]:
    import csv
    if not path.exists():
        return []
    with path.open(encoding="utf-8-sig", newline="") as f:
        return [{k.strip(): (v or "").strip() for k, v in r.items() if k} for r in csv.DictReader(f)]


def ensure_sidecars(root: Path, recs: list[dict]) -> tuple[dict, dict]:   # root = the records dir
    """channel_names.csv (pv,label,notes) + scan_notes.csv (file,kind_auto,sample,pressure_GPa,temperature_K,note),
    both in <root>, both meant to be EDITED BY HAND (Excel is fine). New channels/scans are APPENDED, never overwritten.
    Returns ({pv: label}, {file rel: notes row})."""
    import csv
    ch_path, sn_path = root / "channel_names.csv", root / "scan_notes.csv"
    ch = read_csv_dicts(ch_path)
    known = {r["pv"] for r in ch}
    new_ch = []
    for r in recs:
        for c in r.get("cols", []):
            if c["kind"] != "derived" and c["name"] and c["name"] not in known:
                known.add(c["name"])
                new_ch.append({"pv": c["name"], "label": c["desc"], "notes": ""})
    sn = read_csv_dicts(sn_path)
    have = {r["file"] for r in sn}
    # kind_auto is MACHINE-owned: refresh it when the classification changes (a scan first seen mid-acquisition
    # kept "no clear peak" forever - scans 19-21, 2026-12-04). Hand columns (sample, P, T, note) are never touched.
    kinds = {r["rel"]: r.get("kind", "") for r in recs if r["type"] == "mda"}
    stale = [r for r in sn if r["file"] in kinds and kinds[r["file"]] and r.get("kind_auto") != kinds[r["file"]]]
    if stale:
        for r in stale:
            r["kind_auto"] = kinds[r["file"]]
        try:
            tmp = sn_path.with_suffix(".tmp")
            with tmp.open("w", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(sn[0].keys()))
                w.writeheader()
                w.writerows(sn)
            tmp.replace(sn_path)
        except PermissionError:
            print(f"[viewer] {sn_path.name} is locked (open in Excel?) - kind_auto not refreshed this time")
    sn_fields = list(sn[0].keys()) if sn else ["file", "kind_auto", "sample", "pressure_GPa", "temperature_K", "note"]
    new_sn = [{**{k: "" for k in sn_fields}, "file": r["rel"], "kind_auto": r.get("kind", "")}
              for r in recs if r["type"] == "mda" and r["rel"] not in have]
    ch_fields = list(ch[0].keys()) if ch else ["pv", "nick", "role", "label", "notes"]
    for path, rows, fields in ((ch_path, [{k: r.get(k, "") for k in ch_fields} for r in new_ch], ch_fields),
                               (sn_path, new_sn, sn_fields)):
        if not rows:
            continue
        try:
            fresh = not path.exists()
            with path.open("a", encoding="utf-8", newline="") as f:
                w = csv.DictWriter(f, fieldnames=fields)
                if fresh:
                    w.writeheader()
                w.writerows(rows)
        except PermissionError:                     # open in Excel: skip this round, retry next rebuild
            print(f"[viewer] {path.name} is locked (open in Excel?) - new rows not added this time")
    rows_ch = read_csv_dicts(ch_path)
    labels = {r["pv"]: r["label"] for r in rows_ch if r.get("label")}
    NICKS.update({r["pv"]: r["nick"] for r in rows_ch if r.get("nick")})
    ROLES.update({r["pv"]: r["role"] for r in rows_ch if r.get("role")})
    notes = {r["file"]: r for r in read_csv_dicts(sn_path)}
    return labels, notes


def collect(root: Path, out: Path) -> list[dict]:
    nrs_io = _nrs_io()
    recs = []
    for f in sorted(root.rglob("*")):
        if not f.is_file() or f == out or f.name.endswith("_stamp.js") or any(part.startswith(".") for part in f.relative_to(root).parts):
            continue
        st = f.stat()
        r = {"rel": f.relative_to(root).as_posix(), "href": f.relative_to(out.parent).as_posix(), "size": st.st_size,
             "mtime": dt.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M:%S"), "type": "other"}
        ext = f.suffix.lower()
        try:
            if ext == ".mda":
                r.update(mda_record(nrs_io, f))
            elif ext in IMG_EXT:
                r["type"] = "image"
            elif ext in TEXT_EXT:
                r.update(type="text", text=f.read_text(encoding="utf-8", errors="replace")[:TEXT_CAP])
        except Exception as e:                       # a half-written live scan must not kill the page
            r.update(type="error", error=f"{type(e).__name__}: {e}")
        recs.append(r)
    return recs


# Beam / sample health channels, by PV (hutch D-numbers from Kyle's notes 2026-12-04; channel_names.csv)
MONITOR = {  # key: (counts PV, timer PV or None for an absolute reading, scale, label)
    "ic1": ("3ida:scaler1.S3", "3ida:scaler1.T", 1e-3, "IC1 (D04), kHz"),
    "d03": ("3ida:scaler1.S2", "3ida:scaler1.T", 1e-3, "D03 (PIN?), kHz"),
    "nfs_prompt": ("3idb:scaler1.S5", "3idb:scaler1.T", 1e-6, "NFS prompt (D05), MHz"),
    "nrixs_prompt": ("3idb:scaler1.S7", "3idb:scaler1.T", 1e-6, "NRIXS prompt (D07), MHz"),
    "nrixs_delayed": ("3idb:scaler1.S8", "3idb:scaler1.T", 1.0, "NRIXS delayed (D08), Hz"),
    "nfs_delayed": ("3idb:scaler1.S6", "3idb:scaler1.T", 1.0, "NFS delayed +Eu2O3 (D06), Hz"),
    "a_s4": ("3ida:scaler1.S4", "3ida:scaler1.T", 1e-3, "A-hutch S4 (D11), kHz"),
    "a_s5": ("3ida:scaler1.S5", "3ida:scaler1.T", 1e-3, "A-hutch S5 (D12), kHz"),
    "T1": ("3idb:D1Ch1_calc.VAL", None, 1.0, "Temperature: HRM crystal 1 (D09), K"),
    "T2": ("3idb:D1Ch2_calc.VAL", None, 1.0, "Temperature: HRM crystal 2 (D10), K"),
    "ls331a": ("3idb:LS331:TC2:SampleA", None, 1.0, "Temperature: LakeShore 331 A (sample), K"),
    "ls331b": ("3idb:LS331:TC2:SampleB", None, 1.0, "Temperature: LakeShore 331 B (sample), K"),
    "ls336": ("3idb:LS336:TC2:IN1", None, 1.0, "Temperature: LakeShore 336 IN1 (sample), K"),
}


def scan_start_utc(rec: dict) -> dt.datetime | None:
    """MDA header time ('DEC 05, 2026 06:21:54.339881') is UTC on 3-ID (scan 19 landed 22:25 PST with header 06:21)."""
    try:
        return dt.datetime.strptime((rec.get("time") or "").split(".")[0].title(), "%b %d, %Y %H:%M:%S").replace(
            tzinfo=dt.timezone.utc)
    except ValueError:
        return None


def monitor_series(recs: list[dict]) -> dict:
    """One time series per MONITOR channel across every scan, point by point. Point time = scan start +
    i * (dwell + overhead); overhead per scan from the gap to the next scan's start (default 2.5 s/pt).
    There is no logging BETWEEN scans: only what the scans recorded."""
    scans = sorted((r for r in recs if r["type"] == "mda" and r.get("acquired") and scan_start_utc(r)),
                   key=scan_start_utc)
    out = {"t": [], "scan": [], **{k: [] for k in MONITOR}}
    for n, r in enumerate(scans):
        cols = {c["name"]: c["data"] for c in r["cols"]}
        t0, m = scan_start_utc(r), r["acquired"]
        dwell = cols.get("3idb:scaler1.T") or cols.get("3ida:scaler1.T") or [1.0] * m
        oh = 2.5
        if n + 1 < len(scans) and r["acquired"] == r["npts"]:
            gap = (scan_start_utc(scans[n + 1]) - t0).total_seconds() / m - sorted(dwell)[len(dwell) // 2]
            oh = gap if 0 <= gap <= 20 else oh
        el = 0.0
        for i in range(m):
            out["t"].append(int((t0.timestamp() + el) * 1000))
            out["scan"].append(r["rel"].split("/")[-1].replace(".mda", ""))
            el += (dwell[i] if i < len(dwell) else 1.0) + oh
            for k, (pv, tpv, sc, _) in MONITOR.items():
                v, t = cols.get(pv), cols.get(tpv) if tpv else None
                if v is None or i >= len(v):
                    out[k].append(None)
                elif tpv is None:
                    out[k].append(round(v[i] * sc, 4))
                else:
                    out[k].append(round(v[i] / t[i] * sc, 5) if t and i < len(t) and t[i] else None)
    out["labels"] = {k: m[3] for k, m in MONITOR.items()}
    return out


def last_pull_ms() -> int:
    """UTC ms of the last good pull (0 if none): a SUCCEEDED transfer in the log, or the 'nothing new' heartbeat
    aps_dm.py overwrites in last_check.json (a no-op check submits no task, so it never reaches the log)."""
    beat = 0
    try:
        hb = json.loads((LOG.parent / "last_check.json").read_text(encoding="utf-8"))
        beat = int(dt.datetime.fromisoformat(hb["utc"]).timestamp() * 1000)
    except (OSError, ValueError, KeyError):
        pass
    if not LOG.exists():
        return beat
    for line in reversed(LOG.read_text(encoding="utf-8").strip().splitlines()):
        try:
            rec = json.loads(line)
            if rec.get("status") == "SUCCEEDED":
                return max(beat, int(dt.datetime.fromisoformat(rec["utc"]).timestamp() * 1000))
        except (ValueError, KeyError):
            continue
    return beat


def last_transfer() -> str:
    if not LOG.exists():
        return "no transfer logged yet"
    rec = json.loads(LOG.read_text(encoding="utf-8").strip().splitlines()[-1])
    try:
        when = dt.datetime.fromisoformat(rec["utc"]).astimezone().strftime("%Y-%m-%d %H:%M:%S")
    except (KeyError, ValueError):
        when = "?"
    return (f"last pull {when}: {rec.get('status')}, "
            f"{rec.get('files', 0)} new/changed file(s), {rec.get('skipped_identical', 0)} unchanged"
            + (f", {rec.get('faults')} fault(s)" if rec.get("faults") else ""))


PAGE = r"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>APS 3-ID data</title>
<script src="__LOCALPLOTLY__"></script><script>window.Plotly||document.write('<script src="__PLOTLY__"><\/script>')</script>
<style>
:root{--bg:#fff;--fg:#1d1d1f;--mut:#666;--line:#ddd;--hi:#e8f0fe;--acc:#1a5fb4}
@media (prefers-color-scheme:dark){:root{--bg:#16171a;--fg:#e6e6e6;--mut:#9a9a9a;--line:#333;--hi:#23324a;--acc:#7fb0ff}}
*{box-sizing:border-box}body{margin:0;font:14px/1.45 system-ui,Segoe UI,sans-serif;background:var(--bg);color:var(--fg)}
header{padding:10px 16px;border-bottom:1px solid var(--line);display:flex;gap:16px;flex-wrap:wrap;align-items:baseline}
header h1{font-size:17px;margin:0}.mut{color:var(--mut);font-size:12.5px}
main{display:grid;grid-template-columns:minmax(220px,300px) 1fr;height:calc(100vh - 52px)}
nav{border-right:1px solid var(--line);overflow:auto;padding:6px 0}
nav .dir{padding:6px 12px 2px;font-weight:600;color:var(--mut);font-size:12px}
nav a{display:block;padding:3px 12px 3px 20px;color:var(--fg);text-decoration:none;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
nav .row{display:flex;align-items:flex-start}nav .row input{margin:6px 0 0 8px;flex:none}nav .row a{flex:1;min-width:0;padding-left:6px}
#stale{color:#c01c28;font-weight:600}.num td{font-variant-numeric:tabular-nums}
nav a:hover{background:var(--hi)}nav a.sel{background:var(--hi);color:var(--acc);font-weight:600}
nav a .new{color:#c01c28;font-size:11px;margin-left:4px}nav a .kind{display:block;color:var(--mut);font-size:11.5px;font-weight:400;overflow:hidden;text-overflow:ellipsis}
#view{overflow:auto;padding:12px 18px}#view h2{font-size:16px;margin:0 0 4px}
.ctl{display:flex;flex-wrap:wrap;gap:12px;align-items:center;margin:8px 0}
select{max-width:340px;background:var(--bg);color:var(--fg);border:1px solid var(--line)}
table{border-collapse:collapse;font-size:12.5px}td,th{border:1px solid var(--line);padding:2px 6px;text-align:right}
th{position:sticky;top:0;background:var(--bg)}pre{white-space:pre-wrap;font-size:12.5px;border:1px solid var(--line);padding:8px}
img{max-width:100%;border:1px solid var(--line)}#plot{width:100%;height:440px}details{margin:8px 0}
#pullbar{display:inline-flex;align-items:center;gap:8px;flex-wrap:wrap}#pullnow{font-weight:600;padding:3px 12px}
.pst{padding:2px 9px;border-radius:10px;font-size:13px}.pst.ok{background:#e6f4ea;color:#1e6b34}.pst.busy{background:#e8f0fe;color:#1a4fa0}
.pst.bad{background:#fdecea;color:#a1261b}.pst.off{background:#eeeeee;color:#444}
@media (max-width:760px){main{grid-template-columns:1fr;height:auto}nav{max-height:35vh;border-right:0;border-bottom:1px solid var(--line)}}
</style></head><body>
<header><h1>APS 3-ID data: __TITLE__</h1><span class="mut" id="xfer">__TRANSFER__</span><span id="stale"></span>
<span id="pullbar"><button id="pullnow" title="Copy new files from APS now and rebuild this page">Pull now</button>
<label title="The viewer server pulls from APS on its own at this interval (no console window needed)"><input type="checkbox" id="autopull"> auto-pull every
<select id="every"><option value="120">2</option><option value="300">5</option><option value="600">10</option><option value="900">15</option></select> min</label>
<span id="pullstate"></span> <a href="#" id="stopsrv" class="mut" title="Stop the background viewer server (and auto-pull). Restart it from the Desktop: APS 3-ID Viewer">stop server</a></span>
<span class="mut">page built __BUILT__ · <span id="cd"></span> · <label><input type="checkbox" id="pause"> pause page reload</label></span></header>
<main><nav id="nav"></nav><section id="view"><p class="mut">Pick a file on the left.</p></section></main>
<script>
const FILES=__DATA__, MON=__MON__, REFRESH=__REFRESH__, LASTPULL=__LASTPULL__, BUILT=__BUILTMS__;
// polling health: the page reloads itself, but only the pull loop brings NEW scans. Say loudly when it has stopped.
function staleCheck(){if(location.protocol.startsWith('http'))return;   // served copy: the status line (pullstate) says it
  const now=Date.now(),pull=(now-LASTPULL)/6e4,built=(now-BUILT)/6e4,el=document.getElementById('stale');
  const why=built>12?`page not rebuilt for ${built.toFixed(0)} min: the viewer server is not running (Desktop: APS 3-ID Viewer)`:
    pull>12?`no successful pull for ${pull.toFixed(0)} min: Globus Connect Personal stopped or the pull is failing (see the pull window)`:'';
  el.textContent=why?'⚠ NOT POLLING: '+why:'';}
staleCheck();setInterval(staleCheck,30000);
const ROLECOL={nrixs:'#26a269',nfs:'#c64600',monitor:'#1a5fb4',temp:'#9141ac'};
const LS={get(k,d){try{return JSON.parse(localStorage.getItem('apsv_'+k))??d}catch(e){return d}},
          set(k,v){try{localStorage.setItem('apsv_'+k,JSON.stringify(v))}catch(e){}}};
const esc=s=>String(s).replace(/[&<>"]/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c]));
const MON3={JAN:0,FEB:1,MAR:2,APR:3,MAY:4,JUN:5,JUL:6,AUG:7,SEP:8,OCT:9,NOV:10,DEC:11};
const utcMs=s=>{const m=/^([A-Z]{3}) (\d+), (\d{4}) (\d+):(\d+):(\d+)/.exec(s||'');return m&&(m[1] in MON3)?Date.UTC(+m[3],MON3[m[1]],+m[2],+m[4],+m[5],+m[6]):null};
// APS saveData creates scan_NNNN.mda at scan START with 0 points and writes every point only when the scan ENDS.
// So a running scan shows nothing until it finishes. RUNNING says which scan that is and when its points should land
// (start + median start-to-start gap of the last finished scans with the same number of points).
const RUNNING=(()=>{const M=FILES.filter(f=>f.type==='mda'&&f.npts&&utcMs(f.time)).map(f=>({f,t:utcMs(f.time)})).sort((a,b)=>a.t-b.t);
  const last=M[M.length-1];if(!last||last.f.acquired>=last.f.npts)return null;
  const same=M.filter(x=>x.f.npts===last.f.npts),gaps=[];for(let i=1;i<same.length;i++)gaps.push(same[i].t-same[i-1].t);
  const g=gaps.slice(-6).filter(x=>x>60e3&&x<6*3600e3).sort((a,b)=>a-b),med=g.length?g[Math.floor(g.length/2)]:null;
  return {name:last.f.rel.split('/').pop().replace('.mda',''),start:last.t,npts:last.f.npts,acq:last.f.acquired,eta:med?last.t+med:null}})();
const hhmm=ms=>new Date(ms).toLocaleTimeString([],{hour:'2-digit',minute:'2-digit'});
const runningNote=()=>!RUNNING?'':`${RUNNING.name} is running (started ${hhmm(RUNNING.start)}; ${RUNNING.acq}/${RUNNING.npts} points in its file so far). APS writes a scan's points only when it ends`+(RUNNING.eta?`, expected ≈ ${hhmm(RUNNING.eta)}; the next pull after that brings them in.`:'.');
const locT=s=>{const m=/^([A-Z]{3}) (\d+), (\d{4}) (\d+):(\d+):(\d+)/.exec(s||'');if(!m||!(m[1] in MON3))return s||'';const d=new Date(Date.UTC(+m[3],MON3[m[1]],+m[2],+m[4],+m[5],+m[6]));return d.toLocaleString([],{month:'short',day:'2-digit',hour:'2-digit',minute:'2-digit',second:'2-digit',hour12:false,timeZoneName:'short'})};
const human=n=>n<1024?n+' B':n<1048576?(n/1024).toFixed(1)+' KB':(n/1048576).toFixed(1)+' MB';
const seen=new Set(LS.get('seen',[]));
// ---- file list: grouped by folder, newest first inside a folder
function buildNav(){
  const groups={};FILES.forEach((f,i)=>{const L=f.label||f.rel,d=L.includes('/')?L.slice(0,L.lastIndexOf('/')):'.';(groups[d]=groups[d]||[]).push(i)});
  let h='';Object.keys(groups).sort((a,b)=>(b.endsWith('scans')-a.endsWith('scans'))||a.localeCompare(b)).forEach(d=>{h+=`<div class="dir">${esc(d)}/ (${groups[d].length})</div>`;
    groups[d].sort((a,b)=>(FILES[a].mtime.localeCompare(FILES[b].mtime)||FILES[a].rel.localeCompare(FILES[b].rel))*(d.endsWith('scans')?-1:1)).forEach(i=>{const f=FILES[i],nm=f.rel.split('/').pop();
      const sub=f.type==='mda'?`<span class="kind">${esc(shortKind(f))}</span>`:'';
      const a=`<a href="#${encodeURIComponent(f.rel)}" data-i="${i}" title="${esc(f.title||f.rel)}  ${human(f.size)}  ${f.mtime}">${esc(nm.replace(/\.mda$/,''))}${seen.has(f.rel+f.mtime)?'':'<span class="new">new</span>'}${sub}</a>`;
      h+=f.type==='mda'?`<div class="row"><input type="checkbox" class="msel" data-rel="${esc(f.rel)}"${MSEL.has(f.rel)?' checked':''} title="select for multi-scan analysis">${a}</div>`:a})});
  document.getElementById('nav').innerHTML='<a href="#overview" data-i="-1"><b>Overview: all scans</b></a><a href="#trends" data-i="-3"><b>Trends vs time</b></a>'+
    '<a href="#multi" data-i="-2"><b>Analyze selected scans (<span id="mcount">'+MSEL.size+'</span>)</b><span class="kind">tick scans below, then overlay or sum them; zoom to fit a peak</span></a>'+
    '<div style="padding:0 12px 4px 20px"><a href="#" class="qm" data-m="overlay" style="display:inline;padding:0">overlay selected</a> · <a href="#" class="qm" data-m="sum" style="display:inline;padding:0"><b>Σ sum selected</b></a></div>'+
    '<div class="mut" style="padding:0 12px 6px 20px">select: <a href="#" class="qs" data-q="clear" style="display:inline;padding:0">none</a> · <a href="#" class="qs" data-q="3" style="display:inline;padding:0">last 3</a> · <a href="#" class="qs" data-q="like" style="display:inline;padding:0">recent scans like the newest</a></div>'+
    (h||'<p class="mut" style="padding:12px">No files pulled yet.</p>');
  document.querySelectorAll('.msel').forEach(c=>c.onchange=()=>{c.checked?MSEL.add(c.dataset.rel):MSEL.delete(c.dataset.rel);saveSel()});
  document.querySelectorAll('.qs').forEach(a=>a.onclick=e=>{e.preventDefault();quickSel(a.dataset.q)});
  document.querySelectorAll('.qm').forEach(a=>a.onclick=e=>{e.preventDefault();LS.set('multi_st',Object.assign(LS.get('multi_st',{}),{mode:a.dataset.m}));
    if(location.hash==='#multi')multi();else location.hash='multi'});
}
// ---- multi-scan selection (remembered in this browser)
const MSEL=new Set(LS.get('msel',[]));
const scanNm=f=>f.rel.split('/').pop().replace('.mda','');
function saveSel(){LS.set('msel',[...MSEL]);const c=document.getElementById('mcount');if(c)c.textContent=MSEL.size;
  document.querySelectorAll('.msel').forEach(c=>c.checked=MSEL.has(c.dataset.rel));if(location.hash==='#multi')multi()}
function quickSel(q){
  const mda=FILES.filter(f=>f.type==='mda'&&f.acquired>1).sort((a,b)=>a.rel.localeCompare(b.rel));MSEL.clear();
  if(q==='3')mda.slice(-3).forEach(f=>MSEL.add(f.rel));
  if(q==='like'&&mda.length){const last=mda[mda.length-1],x0=last.cols[0].name,run=[];
    for(let j=mda.length-1;j>=0&&mda[j].cols[0].name===x0;j--)run.push(mda[j].rel);run.forEach(r=>MSEL.add(r))}
  saveSel();if(location.hash!=='#multi')location.hash='multi'}
const shortKind=f=>(f.kind||'').replace('HRM crystal rocking: ','').replace('energy scan: ','energy: ').replace('wide energy scan: ','wide energy: ');
const P=f=>f.notes||{};
function overview(){
  document.querySelectorAll('nav a').forEach(a=>a.classList.toggle('sel',a.dataset.i==='-1'));
  const rows=FILES.map((f,i)=>[f,i]).filter(([f])=>f.type==='mda').sort((a,b)=>a[0].mtime.localeCompare(b[0].mtime)||a[0].rel.localeCompare(b[0].rel));
  const med=a=>{const v=a.filter(x=>x!=null).sort((p,q)=>p-q);return v.length?v[v.length>>1]:null};
  const byScan={};MON.t.forEach((t,i)=>{(byScan[MON.scan[i]]=byScan[MON.scan[i]]||[]).push(i)});
  const scanMed=(nm,k)=>{const m=med((byScan[nm]||[]).map(i=>MON[k][i]));return m==null?'':+m.toPrecision(4)};
  let h=keyHTML(rows)+monHTML()+`<h2>All scans (${rows.length})</h2><p class="mut">One row per scan: what was plotted against what, and what the scan was for (guessed from the scanned motor and the detector that responded).
  Channel names come from <code>channel_names.csv</code>; sample / pressure / notes from <code>scan_notes.csv</code>, both in <code>__RECORDS__</code> (euppt project, tracked in git) and yours to edit (Excel is fine); the next rebuild picks them up.</p>
  <div style="overflow:auto"><table><tr><th>scan</th><th>start (local time)</th><th style="text-align:left">Y vs X: purpose</th><th>points</th><th>X range</th><th title="delayed count rates: peak point / inelastic mean (|dE|&gt;2.5 meV)">delayed Hz (peak / inel.)</th><th title="median IC1 count rate during the scan">IC1 kHz</th><th title="median HRM crystal-1 temperature (D09) during the scan">HRM T1 (K)</th><th>sample</th><th>P (GPa)</th><th>T (K)</th><th style="text-align:left">note</th></tr>`;
  for(const [f] of rows)h+=`<tr><td><a href="#${encodeURIComponent(f.rel)}">${esc(f.rel.split('/').pop().replace('.mda',''))}</a></td><td>${esc(locT(f.time))}</td>
    <td style="text-align:left">${esc(f.title||f.kind||'')}</td><td>${f.acquired}/${f.npts}</td><td>${esc(f.xrange||'')}</td>
    <td style="text-align:left">${Object.entries(f.rates||{}).map(([k,r])=>esc(k.replace('APD','').replace('APDs','').trim())+': '+(r.peak_Hz??'-')+(r.inel_Hz!==undefined?' / '+r.inel_Hz:'')).join('<br>')}</td>
    <td>${scanMed(f.rel.split('/').pop().replace('.mda',''),'ic1')}</td><td>${scanMed(f.rel.split('/').pop().replace('.mda',''),'T1')}</td><td>${esc(P(f).sample||'')}</td><td>${esc(P(f).pressure_GPa||'')}</td><td>${esc(P(f).temperature_K||'')}</td><td style="text-align:left">${esc(P(f).note||'')}</td></tr>`;
  document.getElementById('view').innerHTML=h+'</table></div>';
  monPlot();
}
// ---- detector key: nickname, hutch D-number, PV, what it means (from channel_names.csv)
function keyHTML(rows){
  const f=rows.length?rows[rows.length-1][0]:null;if(!f)return '';
  const det=f.cols.filter(c=>c.kind==='detector');
  const order={nrixs:0,nfs:1,monitor:2,temp:3,timer:4,other:5,'':6};
  const tr=det.map((c,j)=>[c,'D'+String(f.cols.filter(x=>x.kind==='detector').indexOf(c)+1).padStart(2,'0')])
    .sort((a,b)=>(order[a[0].role]??6)-(order[b[0].role]??6));
  return `<h2>Detector key</h2><p class="mut">Nicknames used in every title, menu and legend. Edit them in <code>channel_names.csv</code> (columns nick, role).</p>
  <table style="margin-bottom:14px"><tr><th>nickname</th><th>hutch</th><th>PV</th><th style="text-align:left">what it is</th></tr>`+
  tr.map(([c,d])=>`<tr><td style="text-align:left;font-weight:600;color:${ROLECOL[c.role]||'inherit'}">${esc(c.nick||c.name)}</td><td>${d}</td><td style="text-align:left"><code>${esc(c.name)}</code></td><td style="text-align:left">${esc(c.desc||'')}</td></tr>`).join('')+'</table>';
}
// ---- trends vs time: pick any recorded variable; each gets its own panel on a shared time axis
const SAMPLE_T={};FILES.forEach(f=>{const v=parseFloat(P(f).temperature_K);if(f.type==='mda'&&isFinite(v))SAMPLE_T[f.rel.split('/').pop().replace('.mda','')]=v});
const DERIVED={sampleT:{label:'Temperature: sample, as logged in scan_notes.csv (temperature_K), K',f:i=>SAMPLE_T[MON.scan[i]]??null},
  dT:{label:'Temperature: HRM T1 − T2, mK',f:i=>MON.T1[i]!=null&&MON.T2[i]!=null?+(1000*(MON.T1[i]-MON.T2[i])).toFixed(1):null}};
const isTemp=k=>/^Temperature/.test(trendLabel(k));
const liveNote=k=>{const v=trendVals(k).filter(x=>x!=null);return !v.length?' (no data yet)':(v.every(x=>x===0)?' (reads 0: not connected)':'')};
const trendKeys=()=>[...Object.keys(MON.labels||{}),...Object.keys(DERIVED)];
const trendLabel=k=>DERIVED[k]?DERIVED[k].label:MON.labels[k];
const trendVals=k=>DERIVED[k]?MON.t.map((t,i)=>DERIVED[k].f(i)):MON[k];
function trends(){
  document.querySelectorAll('nav a').forEach(a=>a.classList.toggle('sel',a.dataset.i==='-3'));
  const sel=LS.get('trend_sel',['T1','T2','ic1']).filter(k=>trendKeys().includes(k)),win=LS.get('trend_win','all'),mode=LS.get('trend_mode','markers');
  const cb=k=>`<label style="margin-right:14px;white-space:nowrap"><input type="checkbox" class="tk" value="${k}"${sel.includes(k)?' checked':''}> ${esc(trendLabel(k).replace(/^Temperature: /,''))}<span class="mut">${liveNote(k)}</span></label>`;
  const box=`<b>Temperature</b><br>${trendKeys().filter(isTemp).map(cb).join('')}<br><b>Counts and monitors</b><br>${trendKeys().filter(k=>!isTemp(k)).map(cb).join('')}`;
  document.getElementById('view').innerHTML=`<h2>Trends vs time</h2>
  <p class="pst busy" style="display:${RUNNING?'block':'none'};margin:6px 0">${esc(runningNote())}</p>
  <p class="mut">New points appear once per FINISHED scan (APS fills each scan file only at the end of the scan), then within one pull interval.
  Tick any variable: each gets its own panel, all sharing one time axis (zoom one, all follow). Every point of every scan; gaps are between scans
  (nothing is logged there). Point time ≈ scan start + dwell + measured overhead. Your choices are remembered in this browser.</p>
  <div class="ctl" style="display:block;line-height:2">${box}</div>
  <div class="ctl"><label>show <select id="twin"><option value="all">whole run</option><option value="12">last 12 h</option><option value="3">last 3 h</option><option value="1">last 1 h</option></select></label>
  <label>style <select id="tmode"><option value="markers">points</option><option value="lines+markers">points + lines</option></select></label>
  <label title="Shade the time span of scans as transparent bands on every panel. Select scans with the checkboxes in the file list.">shade
  <select id="tshade"><option value="selected">selected scans (${MSEL.size})</option><option value="all">every scan (alternating)</option><option value="none">nothing</option></select></label>
  <a href="#" id="tcsv">download these as CSV</a></div>
  <div id="trend" style="width:100%"></div>`;
  const shade=LS.get('trend_shade','selected');
  document.getElementById('twin').value=win;document.getElementById('tmode').value=mode;document.getElementById('tshade').value=shade;
  document.getElementById('tshade').onchange=e=>{LS.set('trend_shade',e.target.value);trends()};
  document.querySelectorAll('.tk').forEach(c=>c.onchange=()=>{LS.set('trend_sel',[...document.querySelectorAll('.tk:checked')].map(x=>x.value));trends()});
  document.getElementById('twin').onchange=e=>{LS.set('trend_win',e.target.value);trends()};
  document.getElementById('tmode').onchange=e=>{LS.set('trend_mode',e.target.value);trends()};
  const now=MON.t.length?MON.t[MON.t.length-1]:0,ix=MON.t.map((t,i)=>i).filter(i=>win==='all'||MON.t[i]>=now-(+win)*3600e3);
  document.getElementById('tcsv').onclick=e=>{e.preventDefault();
    const V=sel.map(trendVals),csv=['time,scan,'+sel.map(k=>'"'+trendLabel(k)+'"').join(',')].concat(ix.map(i=>new Date(MON.t[i]).toISOString()+','+MON.scan[i]+','+V.map(v=>v[i]??'').join(','))).join('\n');
    const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));a.download='trends.csv';a.click();};
  if(!window.Plotly||!sel.length||!ix.length){document.getElementById('trend').innerHTML='<p class="mut">'+(sel.length?'No points in this window.':'Tick a variable above.')+'</p>';return}
  const dark=matchMedia('(prefers-color-scheme: dark)').matches,fg=dark?'#e6e6e6':'#1d1d1f',grid=dark?'#333':'#e5e5e5';
  const pal=['#26a269','#9141ac','#1a5fb4','#c64600','#e5a50a','#2ec27e','#813d9c','#3584e4','#a51d2d','#63452c'];
  const n=sel.length,gap=0.04,h=(1-gap*(n-1))/n,x=ix.map(i=>new Date(MON.t[i])),txt=ix.map(i=>MON.scan[i]);
  const tr=sel.map((k,j)=>{const v=trendVals(k);return{x,y:ix.map(i=>v[i]),text:txt,name:trendLabel(k),yaxis:j?'y'+(j+1):'y',mode,type:'scattergl',
    marker:{size:3,color:pal[j%pal.length]},line:{width:1,color:pal[j%pal.length]},hovertemplate:'%{text}<br>%{x}<br>%{y}<extra>'+esc(trendLabel(k))+'</extra>'}});
  const lay={margin:{l:80,r:10,t:10,b:40},paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',font:{color:fg},showlegend:false,
    xaxis:{gridcolor:grid,anchor:'y'+(n>1?n:'')},dragmode:'zoom',height:Math.max(260,170*n)};
  sel.forEach((k,j)=>{const top=1-j*(h+gap);lay[j?'yaxis'+(j+1):'yaxis']={domain:[Math.max(0,top-h),top],gridcolor:grid,
    title:{text:trendLabel(k).replace(/, /,'<br>'),font:{size:11,color:pal[j%pal.length]}}}});
  tr.forEach(t=>t.xaxis='x');
  // transparent bands = time span of each shaded scan (first to last logged point), on all panels (yref paper)
  const span={};ix.forEach(i=>{const k=MON.scan[i],t=MON.t[i];const r=span[k]=span[k]||[t,t];if(t<r[0])r[0]=t;if(t>r[1])r[1]=t});
  const selNm=new Set(FILES.filter(f=>MSEL.has(f.rel)).map(scanNm));
  const keys=Object.keys(span).sort((a,b)=>span[a][0]-span[b][0]).filter(k=>shade==='all'||(shade==='selected'&&selNm.has(k)));
  lay.shapes=keys.map((k,j)=>({type:'rect',xref:'x',yref:'paper',x0:new Date(span[k][0]),x1:new Date(span[k][1]),y0:0,y1:1,layer:'below',line:{width:shade==='all'?0:0.6,color:'rgba(229,165,10,0.6)'},
    fillcolor:shade==='all'?(j%2?'rgba(53,132,228,0.10)':'rgba(229,165,10,0.12)'):'rgba(229,165,10,0.15)'}));
  lay.annotations=keys.length<=40?keys.map(k=>({x:new Date((span[k][0]+span[k][1])/2),xref:'x',yref:'paper',y:1,yanchor:'bottom',showarrow:false,
    text:k.replace(/^scan_0*/,''),font:{size:10,color:fg}})):[];
  if(keys.length)lay.margin.t=22;
  document.getElementById('trend').style.height=lay.height+'px';
  Plotly.react('trend',tr,lay,{responsive:true,displaylogo:false,scrollZoom:true});
}
// ---- several scans at once: overlay or sum, plus on-the-fly tools on the VISIBLE x window
// Energy scans: x = HR energy - 21.541000 keV in meV, optionally shifted so each scan's elastic peak sits at 0
// (the HR energy drifts by a few 0.83 meV quanta between scans). Sum = counts and live time added per x bin, so
// rates stay honest. The window tools (Gaussian + flat background, centroid, half-max edges) act on whatever x
// range is on screen: zoom the plot onto a peak and the table updates. This is how to read a re-centring scan.
const E_REF=21.541;
function scanXY(f,pv,align){
  const col=n=>(f.cols.find(c=>c.name===n)||{}).data, isE=f.cols.some(c=>c.name==='dE_meV');
  const X0=f.cols[0].data, y=col(pv), t=col('3idb:scaler1.T')||col('3ida:scaler1.T'), ic=col('3ida:scaler1.S3');
  if(!y)return null;
  let x=isE?X0.map(v=>(v-E_REF)*1e6):X0.slice(), shift=0;
  if(isE){   // elastic = max 3-point sum of all delayed channels (forward NFS is strong and sharp)
    const del=f.cols.filter(c=>c.kind==='detector'&&/delayed/i.test((c.nick||'')+' '+(c.desc||'')));   // NOT the prompt channels (~1e7 counts)
    const s=x.map((_,i)=>del.reduce((a,c)=>a+[i-1,i,i+1].reduce((b,j)=>b+(c.data[j]||0),0),0));
    shift=x[s.indexOf(Math.max(...s))];if(align)x=x.map(v=>v-shift)}
  return {nm:scanNm(f),isE,x,c:y.slice(0,x.length),t:t?t.slice(0,x.length):x.map(()=>1),ic:ic?ic.slice(0,x.length):null,shift,aligned:isE&&align,
    xlab:isE?(align?'dE from each scan’s elastic peak (meV)':'HR energy − 21.541000 keV (meV)'):(f.cols[0].nick||f.cols[0].name)+(f.cols[0].unit?' ('+f.cols[0].unit.trim()+')':'')};
}
// counts -> plotted y and its Poisson error, for one point or one summed bin
const NORMS={counts:{lab:'counts',f:(c,t,ic)=>[c,Math.sqrt(Math.max(c,1))]},
  rate:{lab:'counts / s',f:(c,t,ic)=>t?[c/t,Math.sqrt(Math.max(c,1))/t]:[null,null]},
  ic1:{lab:'counts per 10⁶ IC1',f:(c,t,ic)=>ic?[1e6*c/ic,1e6*Math.sqrt(Math.max(c,1))/ic]:[null,null]}};
function curve(d,norm){const y=[],e=[];d.c.forEach((c,i)=>{const r=NORMS[norm].f(c,d.t[i],d.ic?d.ic[i]:0);y.push(r[0]);e.push(r[1])});return Object.assign({},d,{y,e})}
function sumCurves(ds,norm){
  // bin width = a low quantile of the spacing between distinct x values (energy: the 0.83 meV HR quantum)
  const gaps=ds.flatMap(d=>{const u=[...new Set(d.x.map(v=>+v.toFixed(4)))].sort((a,b)=>a-b);return u.slice(1).map((v,i)=>v-u[i]).filter(g=>g>1e-6)}).sort((a,b)=>a-b);
  const w=gaps.length?gaps[Math.floor(gaps.length*0.25)]:1,B={};
  ds.forEach(d=>d.x.forEach((x,i)=>{const k=Math.round(x/w),b=B[k]=B[k]||{c:0,t:0,ic:0,n:0};b.n++;b.c+=d.c[i];b.t+=d.t[i];b.ic+=d.ic?d.ic[i]:0}));
  const ks=Object.keys(B).map(Number).sort((a,b)=>a-b);
  const s={nm:'sum of '+ds.length+' scans',isE:ds[0].isE,aligned:ds[0].aligned,x:ks.map(k=>k*w),c:ks.map(k=>B[k].c),t:ks.map(k=>B[k].t),ic:ks.map(k=>B[k].ic),n:ks.map(k=>B[k].n),xlab:ds[0].xlab,bin:w};
  return curve(s,norm)}
// Gaussian + flat background, weighted least squares; grid search on (centre, sigma) with A, b solved exactly
function gfit(x,y,e){
  const n=x.length;if(n<5)return null;const w=e.map(v=>1/Math.max(v*v,1e-12));
  const lo=Math.min(...x),hi=Math.max(...x),span=hi-lo,dx=span/(n-1);if(!(span>0))return null;
  const solve=(c,s)=>{let S=0,G=0,GG=0,Y=0,GY=0;for(let i=0;i<n;i++){if(y[i]==null)continue;const g=Math.exp(-0.5*((x[i]-c)/s)**2),wi=w[i];S+=wi;G+=wi*g;GG+=wi*g*g;Y+=wi*y[i];GY+=wi*g*y[i]}
    const D=S*GG-G*G;if(Math.abs(D)<1e-30)return null;const A=(S*GY-G*Y)/D,b=(Y-A*G)/S;let chi=0;
    for(let i=0;i<n;i++){if(y[i]==null)continue;const r=y[i]-b-A*Math.exp(-0.5*((x[i]-c)/s)**2);chi+=w[i]*r*r}return{A,b,chi,c,s}};
  const grid=(c0,c1,nc,s0,s1,ns)=>{const out=[];for(let i=0;i<nc;i++){const c=c0+(c1-c0)*i/(nc-1),row=[];
    for(let j=0;j<ns;j++){const s=s0*Math.pow(s1/s0,j/(ns-1)),r=solve(c,s);row.push(r)}out.push(row)}return out};
  const best=g=>g.flat().filter(Boolean).reduce((a,b)=>b.chi<a.chi?b:a,{chi:Infinity});
  let g=grid(lo,hi,80,Math.max(dx/2,1e-9),span/2,30),B=best(g);if(!isFinite(B.chi))return null;
  const dc=span/79;g=grid(B.c-2*dc,B.c+2*dc,61,B.s/1.6,B.s*1.6,31);const B2=best(g);if(isFinite(B2.chi))B=B2;
  const dof=Math.max(1,n-4),red=B.chi/dof,lim=B.chi+Math.max(1,red);   // error from the chi2 profile (scaled if red>1)
  const prof=g.map(r=>r.filter(Boolean).reduce((a,b)=>Math.min(a,b.chi),Infinity));
  const cs=g.map((r,i)=>B.c-2*dc+4*dc*i/60).filter((c,i)=>prof[i]<=lim);
  return Object.assign({},B,{fwhm:2.3548*B.s,err:cs.length>1?(Math.max(...cs)-Math.min(...cs))/2:dc/2,red,edgeHit:B.c-lo<dx||hi-B.c<dx})}
function winStats(d,lo,hi){
  const ix=d.x.map((v,i)=>i).filter(i=>d.x[i]>=lo&&d.x[i]<=hi&&d.y[i]!=null);if(!ix.length)return null;
  const x=ix.map(i=>d.x[i]),y=ix.map(i=>d.y[i]),e=ix.map(i=>d.e[i]),c=ix.reduce((a,i)=>a+d.c[i],0),t=ix.reduce((a,i)=>a+d.t[i],0);
  const mn=Math.min(...y),wt=y.map(v=>v-mn),sw=wt.reduce((a,b)=>a+b,0),cen=sw?x.reduce((a,v,k)=>a+v*wt[k],0)/sw:null;
  const mx=Math.max(...y),fit=gfit(x,y,e),dip=fit?fit.A<0:false,half=mn+(mx-mn)/2;
  const above=x.filter((v,k)=>dip?y[k]<=half:y[k]>=half);
  const ww=dip?y.map(v=>mx-v):wt,sww=ww.reduce((a,b)=>a+b,0),cen2=sww?x.reduce((a,v,k)=>a+v*ww[k],0)/sww:null;
  return {n:ix.length,c,t,rate:t?c/t:null,cen:cen2,dip,edges:above.length?[Math.min(...above),Math.max(...above)]:null,fit}}
// ---- phonon DOS on the selected energy scans: runs the VALIDATED Python inversion through the local server
// (hpc_monitor/aps/aps_viewer_server.py, GET /api/dos). A file:// page cannot run Python, so opened that way it says
// how to open the served copy instead. The page only draws what the server returns; no physics lives here.
const DOS_LAB={f_LM:'Lamb–Mössbauer factor f_LM (probability of no phonon)',E_mean_meV:'mean phonon energy ⟨E⟩ (meV)',
  F_N_m:'mean force constant ⟨F⟩ (N/m)',S_vib_kB_per_atom:'vibrational entropy (k_B per Eu)',S_vib_kB_per_dof:'vibrational entropy (k_B per degree of freedom)',
  Cv_kB_per_atom:'heat capacity C_v (k_B per Eu)',T_LM_K:'Lamb–Mössbauer temperature (K)'};
function dosPanel(sel){
  const el=document.getElementById('mdos');if(!el)return;
  const nums=sel.map(f=>+scanNm(f).replace('scan_','')),key=nums.join(',');
  const Ps=[...new Set(sel.map(f=>parseFloat(P(f).pressure_GPa)).filter(Number.isFinite))],P0=Ps.length===1?Ps[0]:0;
  const served=location.protocol.startsWith('http');
  el.innerHTML=`<h2 style="margin-top:18px">Phonon DOS from these ${nums.length} scans</h2>
  <p class="mut">Turns the summed spectrum into the Eu partial phonon density of states g(E) and its numbers (f_LM, ⟨E⟩, ⟨F⟩, entropy). It runs the project's
  validated inversion (<code>nrs_live.analyse</code>, the same code as <code>/beam-check</code>) on exactly the scans ticked on the left, then explains every step below.
  Takes a few seconds. The result is a <b>quick look</b>: it says so when the counts are too few to mean anything.</p>
  ${served?`<div class="ctl"><label>pressure (GPa) <input id="dosP" type="number" step="0.1" value="${P0}" style="width:70px" title="only picks which frozen DFT prediction is overlaid and the upper energy limit of the moments"></label>
  <label>T (K) <input id="dosT" type="number" value="300" style="width:60px"></label>
  <label title="merge neighbouring HR steps into one point before the inversion: fewer, less noisy points, coarser energy resolution (the resolution used is broadened to match)">bin
  <select id="dosbin">${[[1,'none (0.83 meV steps)'],[2,'2 steps = 1.66 meV'],[3,'3 steps = 2.49 meV'],[5,'5 steps = 4.15 meV']].map(([n,l])=>`<option value="${n}"${n===LS.get('dos_bin',1)?' selected':''}>${l}</option>`).join('')}</select></label>
  <button id="dosgo" style="padding:4px 12px;font-weight:600">Run phonon DOS on scans ${esc(nums.join(', '))}</button> <span id="dosst" class="mut"></span></div>`
  :`<p style="border-left:3px solid #c01c28;padding-left:8px">This copy is opened as a file, which cannot run the Python inversion. Open the served copy:
  <a href="http://127.0.0.1:8820/viewer.html#multi">http://127.0.0.1:8820/viewer.html</a>. The "APS 3-ID Pull" window starts its server; if the link does not load,
  run <code>python hpc_monitor\\aps\\aps_viewer_server.py</code> in the repo.</p>`}
  <div id="dosout"></div>`;
  const bsel=document.getElementById('dosbin'),kb=()=>key+'|b'+(bsel?bsel.value:1);
  const last=LS.get('dos_last',null);if(last&&last.key===kb())dosDraw(last.d);
  if(!served)return;
  bsel.onchange=()=>{LS.set('dos_bin',+bsel.value);const l=LS.get('dos_last',null);document.getElementById('dosout').innerHTML='';if(l&&l.key===kb())dosDraw(l.d)};
  document.getElementById('dosgo').onclick=async()=>{const st=document.getElementById('dosst'),k=kb();st.textContent='running the inversion…';
    const tb=document.getElementById('mdostop');if(tb)tb.disabled=true;
    try{const r=await fetch(`/api/dos?scans=${key}&P=${+document.getElementById('dosP').value||0}&T=${+document.getElementById('dosT').value||300}&bin=${bsel.value}`);
      const d=await r.json();if(!d.ok)throw new Error(d.error||r.status);st.textContent=`done in ${d.seconds} s`;LS.set('dos_last',{key:k,d});dosDraw(d)}
    catch(e){st.textContent='failed: '+e.message}finally{if(tb)tb.disabled=false}};
}
function dosDraw(d){
  const out=document.getElementById('dosout');if(!out)return;
  const fmt=(v,p=3)=>v==null||!isFinite(v)?'–':(+v.toPrecision(p)).toString(),V=d.verdict||{};
  const rows=Object.entries(d.obs).filter(([k,o])=>o.v!=null).map(([k,o])=>{const c=(d.check_route||{})[k]||{};
    const pr=k==='f_LM'?d.pred.f_LM:k==='F_N_m'?d.pred.F_N_m:null;
    return `<tr><td style="text-align:left">${esc(DOS_LAB[k]||k)}</td><td><b>${fmt(o.v)}</b> ± ${fmt(o.e,2)}</td><td>${c.v!=null?fmt(c.v)+(c.e!=null?' ± '+fmt(c.e,2):''):'–'}</td><td>${pr!=null?fmt(pr):'–'}</td></tr>`}).join('');
  const st={OK:'#26a269',WARN:'#e5a50a',FLAG:'#c01c28'};
  out.innerHTML=`<p style="font-size:15px;border-left:4px solid ${V.ok?'#26a269':'#c01c28'};padding:4px 10px"><b>${esc(V.text||'')}</b></p>
  <table class="num"><tr><th style="text-align:left">quantity</th><th title="route phox: normalisation correction fixed at 0, Poisson-bootstrap errors">this run (main)</th>
  <th title="route phoenix: normalisation correction fitted; unstable at low counts">cross-check</th><th>DFT prediction (${esc(d.pred.label)}, ${d.pred.P} GPa)</th></tr>${rows}</table>
  <div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(340px,1fr));gap:10px;margin-top:8px">
   <div><div class="mut"><b>Summed spectrum S(E)</b>: the counts that went in. Grey dashed = background; orange = the DFT prediction drawn at the measured normalisation. <label><input type="checkbox" id="dlog"${LS.get('dos_logy',true)?' checked':''}> log y</label></div><div id="dosS" style="height:330px"></div></div>
   <div><div class="mut"><b>Phonon DOS g(E)</b> extracted (band = ±1σ) against the frozen DFT prediction (area-matched).</div><div id="dosG" style="height:330px"></div></div></div>
  <h3 style="margin:12px 0 4px">What the calculation did</h3><ol style="margin:0;padding-left:20px">${d.steps.map(s=>`<li style="margin:4px 0"><b>${esc(s.title.replace(/^\d+\.\s*/,''))}.</b> ${esc(s.text)}</li>`).join('')}</ol>
  <details style="margin-top:8px"><summary>Automatic checks (${d.checks.filter(c=>c.status!=='OK').length} not OK)</summary><table>${d.checks.map(c=>`<tr><td style="color:${st[c.status]||'inherit'};font-weight:600">${esc(c.status)}</td><td style="text-align:left">${esc(c.check)}</td><td style="text-align:left">${esc(c.detail)}</td></tr>`).join('')}</table></details>
  <p class="mut">Scans ${esc(d.scans.join(', '))} · ${fmt(d.counts.live_h,3)} h live · ${fmt(d.counts.total,4)} counts · pressure ${d.P} GPa · T ${d.T} K · bin ${fmt(d.bin_meV||0.831,3)} meV · server: <code>hpc_monitor/aps/aps_viewer_server.py</code></p>`;
  if(!window.Plotly)return;
  const dark=matchMedia('(prefers-color-scheme: dark)').matches,fg=dark?'#e6e6e6':'#1d1d1f',grid=dark?'#333':'#e5e5e5';
  const L=(xt,yt)=>({margin:{l:55,r:10,t:10,b:45},paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',font:{color:fg},xaxis:{title:xt,gridcolor:grid},yaxis:{title:yt,gridcolor:grid},legend:{orientation:'h',y:1.12},dragmode:'zoom'});
  const S=d.S,ex=S.E[0],ez=S.E[S.E.length-1];
  Plotly.react('dosS',[{x:S.E,y:S.C,error_y:{type:'data',array:S.C.map(c=>Math.sqrt(Math.max(c||0,1))),thickness:1,width:0},mode:'markers',marker:{size:4,color:'#5b21b6'},name:'data (S8)'},
    {x:S.E,y:S.fit,mode:'lines',line:{color:'#c64600',width:1.5},name:'prediction'},{x:[ex,ez],y:[S.bg,S.bg],mode:'lines',line:{color:'#888',dash:'dash',width:1},name:'background'}],
    Object.assign(L('energy transfer (meV)','counts per step'),{yaxis:{type:LS.get('dos_logy',true)?'log':'linear',gridcolor:grid,title:'counts per step'}}),{responsive:true,displaylogo:false});
  const dlg=document.getElementById('dlog');if(dlg)dlg.onchange=()=>{LS.set('dos_logy',dlg.checked);Plotly.relayout('dosS',{'yaxis.type':dlg.checked?'log':'linear'})};
  const G=d.dos,ok=G.E.map((e,i)=>G.g[i]!=null),gE=G.E.filter((e,i)=>ok[i]),gg=G.g.filter((e,i)=>ok[i]),ge=G.err?G.err.filter((e,i)=>ok[i]):null;
  const area=(x,y)=>{let a=0;for(let i=1;i<x.length;i++)a+=0.5*((y[i]||0)+(y[i-1]||0))*(x[i]-x[i-1]);return a};
  const pg=d.pred.g,sc=area(gE,gg.map(v=>Math.max(v,0)))/(area(d.pred.E,pg)||1);
  const tr=[];if(ge)tr.push({x:gE.concat(gE.slice().reverse()),y:gg.map((v,i)=>v+ge[i]).concat(gg.map((v,i)=>v-ge[i]).reverse()),fill:'toself',fillcolor:'rgba(91,33,182,0.15)',line:{width:0},hoverinfo:'skip',showlegend:false});
  tr.push({x:gE,y:gg,mode:'lines',line:{color:'#5b21b6',width:1.5},name:'g(E) from data'},{x:d.pred.E,y:pg.map(v=>v*sc),mode:'lines',line:{color:'#c64600',width:1.2,dash:'dot'},name:'DFT prediction'});
  Plotly.react('dosG',tr,Object.assign(L('phonon energy (meV)','g(E) (1/meV)'),{xaxis:{title:'phonon energy (meV)',gridcolor:grid,range:[0,Math.min(60,Math.max(...gE))]}}),{responsive:true,displaylogo:false});
}
function multi(){
  document.querySelectorAll('nav a').forEach(a=>a.classList.toggle('sel',a.dataset.i==='-2'));
  const sel=FILES.filter(f=>f.type==='mda'&&MSEL.has(f.rel)&&f.acquired>1).sort((a,b)=>a.rel.localeCompare(b.rel));
  const v=document.getElementById('view');
  if(!sel.length){v.innerHTML=`<h2>Analyze selected scans</h2><p>Tick two or more scans in the list on the left (or use <b>last 3</b> / <b>recent scans like the newest</b> above the list).
    Same-motor scans belong together: energy scans (overlay or sum, elastic peaks aligned) or repeated sample-position scans (overlay, find the centre).</p>`;return}
  const pvs=[...new Set(sel.flatMap(f=>f.cols.filter(c=>c.kind==='detector'&&!/\.T$/.test(c.name)).map(c=>c.name)))];
  const nickOf=pv=>{for(const f of sel){const c=f.cols.find(c=>c.name===pv);if(c)return c.nick||c.name}return pv};
  const st=Object.assign({pv:pvs.includes('3idb:scaler1.S8')?'3idb:scaler1.S8':pvs[0],norm:'rate',mode:'overlay',align:true},LS.get('multi_st',{}));
  if(!pvs.includes(st.pv))st.pv=pvs[0];
  const motors=[...new Set(sel.map(f=>f.cols[0].name))],allE=sel.every(f=>f.cols.some(c=>c.name==='dE_meV'));
  v.innerHTML=`<h2>${sel.length} scan${sel.length>1?'s':''}: ${sel.map(f=>scanNm(f).replace('scan_','')).join(', ')}</h2>
  <p class="mut">${motors.length>1?'<b style="color:#c01c28">These scans move different motors ('+motors.map(esc).join(', ')+'): overlay only, x axes are not comparable.</b> ':''}
  <b>Zoom the plot onto a peak</b> (drag a box; double-click resets): the table under the plot re-fits everything inside the visible x range. Error bars are √counts.</p>
  <div class="ctl"><label>channel <select id="mpv">${pvs.map(p=>`<option value="${esc(p)}"${p===st.pv?' selected':''}>${esc(nickOf(p))}</option>`).join('')}</select></label>
  <label>units <select id="mnorm">${Object.entries(NORMS).map(([k,o])=>`<option value="${k}"${k===st.norm?' selected':''}>${o.lab}</option>`).join('')}</select></label>
  <label>combine <select id="mmode"><option value="overlay">overlay (one curve per scan)</option><option value="sum"${st.mode==='sum'?' selected':''}>sum (add counts + time per bin)</option></select></label>
  ${allE?`<label><input type="checkbox" id="malign"${st.align?' checked':''}> align elastic peaks</label>`:''}
  <label><input type="checkbox" id="mlog"${st.logy?' checked':''}> log y</label>
  ${allE&&motors.length===1?`<button id="mdostop" style="padding:4px 12px;font-weight:600;margin-left:auto" title="runs the phonon-DOS inversion on exactly these scans; options (pressure, T, binning) and results are in the Phonon DOS section below the plot">▶ Phonon DOS of these ${sel.length} scans</button>`:''}</div>
  <div id="mplot" style="width:100%;height:440px"></div><div id="mwin"></div>${allE&&motors.length===1?'<div id="mdos"></div>':''}<div id="mscans"></div>`;
  const mpv=document.getElementById('mpv'),mnorm=document.getElementById('mnorm'),mmode=document.getElementById('mmode'),mal=document.getElementById('malign'),mlog=document.getElementById('mlog');
  const save=()=>{LS.set('multi_st',{pv:mpv.value,norm:mnorm.value,mode:mmode.value,align:mal?mal.checked:st.align,logy:mlog.checked});multi()};
  [mpv,mnorm,mmode,mal,mlog].forEach(e=>{if(e)e.onchange=save});
  const raw=sel.map(f=>scanXY(f,st.pv,allE&&st.align)).filter(Boolean);
  if(!raw.length){document.getElementById('mplot').innerHTML='<p class="mut">That channel is not in these scans.</p>';return}
  const curves=st.mode==='sum'&&motors.length===1?[sumCurves(raw,st.norm)]:raw.map(d=>curve(d,st.norm));
  // per-scan facts (always shown)
  document.getElementById('mscans').innerHTML=`<h2 style="margin-top:16px">Scans</h2><div style="overflow:auto"><table class="num"><tr><th>scan</th><th style="text-align:left">what</th><th>start (local time)</th><th>points</th><th>${esc(nickOf(st.pv))} counts</th><th>live time (s)</th><th>mean rate (Hz)</th>${allE?'<th title="elastic peak position, HR energy - 21.541000 keV">elastic at (meV)</th><th title="counts with |dE| &gt; 2.5 meV from the elastic peak">inelastic counts</th>':''}</tr>`+
    raw.map(d=>{const f=sel.find(g=>scanNm(g)===d.nm),C=d.c.reduce((a,b)=>a+b,0),T=d.t.reduce((a,b)=>a+b,0),x0=d.aligned?0:d.shift,inel=d.x.reduce((a,x,i)=>a+(Math.abs(x-x0)>2.5?d.c[i]:0),0);
      return `<tr><td><a href="#${encodeURIComponent(f.rel)}">${esc(d.nm)}</a></td><td style="text-align:left">${esc(f.title||'')}</td><td>${esc(locT(f.time))}</td><td>${f.acquired}/${f.npts}</td><td>${C.toFixed(0)}</td><td>${T.toFixed(0)}</td><td>${T?(C/T).toFixed(3):'-'}</td>${allE?`<td>${d.shift.toFixed(2)}</td><td>${inel.toFixed(0)}</td>`:''}</tr>`}).join('')+'</table></div>';
  dosPanel(sel);
  {const tb=document.getElementById('mdostop');if(tb)tb.onclick=()=>{const m=document.getElementById('mdos');m.scrollIntoView({behavior:'smooth'});
    const g=document.getElementById('dosgo');if(g)g.click()}}
  if(!window.Plotly){document.getElementById('mplot').innerHTML='<p class="mut">Plotly did not load (offline?).</p>';return}
  const dark=matchMedia('(prefers-color-scheme: dark)').matches,fg=dark?'#e6e6e6':'#1d1d1f',grid=dark?'#333':'#e5e5e5';
  const pal=['#1a5fb4','#c64600','#26a269','#9141ac','#e5a50a','#3584e4','#a51d2d','#2ec27e','#63452c','#813d9c'];
  const tr=curves.map((d,k)=>({x:d.x,y:d.y,error_y:{type:'data',array:d.e,visible:true,thickness:1,width:0,color:pal[k%pal.length]},name:d.nm+(d.bin?`: Σcounts / Σtime per ${d.bin.toPrecision(3)}${d.isE?' meV':''} bin`:''),customdata:d.c.map((c,i)=>[c,d.t[i],d.n?d.n[i]:1]),
    mode:'lines+markers',marker:{size:4,color:pal[k%pal.length]},line:{width:1,color:pal[k%pal.length]},hovertemplate:'%{x:.5g}<br>%{y:.4g}<br>%{customdata[0]:.0f} counts in %{customdata[1]:.0f} s'+(d.bin?' (%{customdata[2]} points)':'')+'<extra>'+esc(d.nm)+'</extra>'}));
  const lay={margin:{l:65,r:10,t:10,b:50},paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',font:{color:fg},dragmode:'zoom',
    xaxis:{title:curves[0].xlab,gridcolor:grid},yaxis:{type:st.logy?'log':'linear',title:esc(nickOf(st.pv))+', '+(curves[0].bin&&st.norm==='rate'?'Σcounts / Σtime (counts/s)':curves[0].bin&&st.norm==='counts'?'Σcounts':NORMS[st.norm].lab),gridcolor:grid},legend:{orientation:'h',y:1.08}};
  const xkey='multi_xr_'+motors.join('|')+(allE&&st.align?'|al':''),xr0=LS.get(xkey,null);if(xr0)lay.xaxis.range=xr0;
  Plotly.react('mplot',tr,lay,{responsive:true,displaylogo:false,scrollZoom:true});
  {const c0=curves[0],nt=document.getElementById('msumnote')||document.getElementById('mplot').insertAdjacentElement('afterend',Object.assign(document.createElement('p'),{id:'msumnote',className:'mut'}));
   if(c0.bin){const tt=c0.t.filter(v=>v>0),lo=Math.min(...tt),hi=Math.max(...tt);
     nt.innerHTML=`<b>How the sum is made:</b> every point of every scan that falls in a ${c0.bin.toPrecision(3)}${c0.isE?' meV':''} bin adds its counts and its live time to that bin; the plotted ${st.norm==='rate'?'rate is Σcounts ÷ Σtime':st.norm==='ic1'?'value is Σcounts ÷ ΣIC1 × 10⁶':'value is Σcounts'}. Live time per bin here ranges ${lo.toFixed(0)}–${hi.toFixed(0)} s (scans with a finer step put two points in some bins), which changes the error bar, not the rate. Hover a point for its counts and seconds.`}
   else nt.innerHTML=''}
  const fmt=(v,p=4)=>v==null||!isFinite(v)?'-':(+v.toPrecision(p)).toString();
  const table=(lo,hi)=>{const unit=curves[0].isE?'meV':'';
    const rows=curves.map(d=>[d,winStats(d,lo,hi)]).filter(r=>r[1]);
    let h=`<h2 style="margin-top:12px">Inside the visible window: ${fmt(lo,6)} … ${fmt(hi,6)} ${unit}</h2>
    <div style="overflow:auto"><table class="num"><tr><th>curve</th><th>points</th><th>counts</th><th>rate (Hz)</th><th title="Gaussian + flat background, weighted by √counts; ± from the χ² profile">fit centre ±</th><th>fit FWHM</th><th title="peak height above background, in plotted units">height / bkg</th><th title="reduced χ²; ≫1 = the shape is not one Gaussian">χ²/dof</th><th title="background-subtracted mean x: model-free">centroid</th><th title="first/last point above half maximum: model-free">half-max edges (mid)</th></tr>`+
    rows.map(([d,s])=>{const F=s.fit;return `<tr><td>${esc(d.nm)}</td><td>${s.n}</td><td>${s.c.toFixed(0)}</td><td>${fmt(s.rate,3)}</td>
      <td>${F?`<b>${fmt(F.c,6)}</b> ± ${fmt(F.err,2)}${s.dip?' (dip)':''}${F.edgeHit?' ⚠ at window edge':''}`:'-'}</td><td>${F?fmt(F.fwhm,3):'-'}</td><td>${F?fmt(F.A,3)+' / '+fmt(F.b,3):'-'}</td><td>${F?fmt(F.red,2):'-'}</td>
      <td>${fmt(s.cen,6)}</td><td>${s.edges?fmt(s.edges[0],6)+' … '+fmt(s.edges[1],6)+' ('+fmt((s.edges[0]+s.edges[1])/2,6)+')':'-'}</td></tr>`}).join('')+'</table></div>';
    if(curves[0].isE&&curves[0].aligned&&st.mode==='sum'){const d=curves[0],I=d.x.reduce((a,x,i)=>a+(Math.abs(x)>2.5?d.c[i]:0),0),T=d.t.reduce((a,b)=>a+b,0);
      if(T&&I)h+=`<p>Inelastic (|dE| &gt; 2.5 meV, whole summed scans): <b>${I.toFixed(0)} counts</b> in ${(T/3600).toFixed(2)} h live time = ${(I/T).toFixed(3)} Hz gross (background not removed).
      At this rate 1×10⁴ counts needs ${(1e4/(I/T)/3600).toFixed(1)} h and 2×10⁴ needs ${(2e4/(I/T)/3600).toFixed(1)} h of live time, plus scan overhead.</p>`}
    h+=`<p class="mut">For a sample-position scan the fit centre is where to put the motor. Trust it when χ²/dof ≈ 1, the ± is small next to the step, and there is no ⚠. The centroid and half-max midpoint need no model, so use them as a check. On a prompt or monitor channel (~10⁶ counts a point) χ²/dof is always ≫1, because beam drift outweighs √counts. That channel's centre still holds, but its ± is too small. A dip in the transmitted (prompt) beam marks where the sample absorbs.</p>`;
    document.getElementById('mwin').innerHTML=h};
  const go=()=>{const r=document.getElementById('mplot')._fullLayout.xaxis.range;table(Math.min(r[0],r[1]),Math.max(r[0],r[1]))};
  go();
  document.getElementById('mplot').on('plotly_relayout',ev=>{if(ev['xaxis.autorange'])LS.set(xkey,null);else if(ev['xaxis.range[0]']!==undefined)LS.set(xkey,[ev['xaxis.range[0]'],ev['xaxis.range[1]']]);go()});
}
// ---- beam / sample health across all scans
// (IC1, prompts, temperatures), point by point
function monHTML(){
  if(!MON.t.length)return '';
  const n=MON.t.length,last=k=>{for(let j=n-1;j>=0;j--)if(MON[k][j]!=null)return j;return -1};
  const j=last('ic1'),now=MON.t[n-1];
  const h3=MON.t.map((t,i)=>[t,i]).filter(([t])=>t>now-3*3600e3).map(([,i])=>MON.ic1[i]).filter(x=>x!=null);
  const mx=h3.length?Math.max(...h3):null,ic=j>=0?MON.ic1[j]:null,jt=last('T1'),T=jt>=0?MON.T1[jt]:null;
  const pct=ic!=null&&mx?Math.round(100*ic/mx):null,warn=pct!=null&&pct<85;
  return `<h2>Beam &amp; sample monitor</h2>
  <p style="font-size:15px;margin:4px 0">IC1 now <b style="color:${warn?'#c01c28':'inherit'}">${ic!=null?ic.toFixed(2):'-'} kHz</b>${pct!=null?` = <b>${pct} %</b> of its 3-h max (${mx.toFixed(2)} kHz)`:''}${warn?' ⚠ <b>IC1 has dropped: re-tune between scans (abort first)</b>':''}
  · HRM crystal 1 T <b>${T!=null?T.toFixed(1):'-'} K</b> · last point ${esc(new Date(MON.t[j]).toLocaleString())} (${esc(MON.scan[j]||'')})</p>
  <p class="mut">Every point of every scan on a time axis (point time ≈ scan start + dwell + measured per-point overhead). Only what the scans recorded: nothing is logged between scans, so gaps are scan boundaries.
  IC1 = <code>3ida:scaler1.S3</code> (D04; staff quote ~17 kHz at a good tune). Temperatures = HRM crystal 1/2 (D09/D10, <code>3idb:D1Ch1/2_calc</code>; padd uses them for the energy scale). The SAMPLE temperature is not recorded (LS331/LS336 slots read 0).</p>
  <div id="mon" style="width:100%;height:520px"></div>`;
}
function monPlot(){
  if(!MON.t.length||!window.Plotly||!document.getElementById('mon'))return;
  const x=MON.t.map(t=>new Date(t)),dark=matchMedia('(prefers-color-scheme: dark)').matches,fg=dark?'#e6e6e6':'#1d1d1f',grid=dark?'#333':'#e5e5e5';
  const tr=(k,ax,c)=>({x,y:MON[k],name:MON.labels[k],yaxis:ax,mode:'markers',marker:{size:3,color:c},text:MON.scan,
    hovertemplate:'%{text}<br>%{x}<br>%{y}<extra>'+MON.labels[k]+'</extra>'});
  Plotly.react('mon',[tr('ic1','y','#1a5fb4'),tr('d03','y','#8fb3e0'),tr('nfs_prompt','y2','#c64600'),tr('nrixs_prompt','y2','#e5a50a'),tr('T1','y3','#26a269'),tr('T2','y3','#8ff0a4')],
    {grid:{rows:3,columns:1,pattern:'coupled'},margin:{l:70,r:10,t:10,b:40},paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',font:{color:fg},
     xaxis:{gridcolor:grid},yaxis:{title:'monitors (kHz)',gridcolor:grid},yaxis2:{title:'APD prompt (MHz)',gridcolor:grid},yaxis3:{title:'T (K)',gridcolor:grid},
     legend:{orientation:'h',y:1.06},dragmode:'zoom'},{responsive:true,displaylogo:false,scrollZoom:true});
}

function show(rel){
  if(rel==='overview'||!rel)return overview();
  if(rel==='multi')return multi();
  if(rel==='trends')return trends();
  const i=FILES.findIndex(f=>f.rel===rel);if(i<0)return overview();const f=FILES[i];
  document.querySelectorAll('nav a').forEach(a=>a.classList.toggle('sel',+a.dataset.i===i));
  seen.add(f.rel+f.mtime);LS.set('seen',[...seen]);const a=document.querySelector(`nav a[data-i="${i}"] .new`);if(a)a.remove();
  const v=document.getElementById('view');
  let h=`<h2>${esc(f.rel)}</h2><div class="mut">${human(f.size)} · written at APS ${f.mtime} (local time) ·<a href="${esc(f.href)}">open file</a></div>`;
  if(f.type==='image')h+=`<p><img src="${esc(f.href)}" alt="${esc(f.rel)}"></p>`;
  else if(f.type==='text')h+=`<pre>${esc(f.text)}</pre>`;
  else if(f.type==='error')h+=`<p>Could not read this file (a scan still being written?): <code>${esc(f.error)}</code></p>`;
  else if(f.type==='mda')h+=mdaHTML(f);
  else h+='<p class="mut">No preview for this file type.</p>';
  v.innerHTML=h;if(f.type==='mda')mdaWire(f);
}
// ---- MDA scans
function mdaHTML(f){
  const opt=sel=>f.cols.map((c,j)=>`<option value="${j}"${sel(j)?' selected':''}>${esc(c.nick||c.name)}  ·  ${esc(c.name)}${c.unit?' ['+esc(c.unit)+']':''}</option>`).join('');
  const ex=Object.entries(f.extra_pvs||{}).map(([k,o])=>`<tr><td style="text-align:left">${esc(k)}</td><td style="text-align:left">${esc(o.value)} ${esc(o.unit||'')}</td></tr>`).join('');
  const nt=Object.entries(P(f)).map(([k,v])=>`${esc(k.replace('_GPa',' (GPa)').replace('_K',' (K)'))}: <b>${esc(v)}</b>`).join(' · ');
  return `<p style="font-size:15px;margin:6px 0"><b>${esc(f.title||'')}</b></p>${nt?`<p>${nt}</p>`:''}
  <div class="mut">${esc(f.scan_name)} · started ${esc(locT(f.time))} · ${f.acquired}/${f.npts} points${f.acquired<f.npts?' (still acquiring?)':''}</div>
  <div class="ctl"><label>X <select id="sx">${opt(()=>false)}</select></label>
  <label>Y (ctrl-click for several) <select id="sy" multiple size="4">${opt(()=>false)}</select></label>
  <label>÷ monitor <select id="sm"><option value="">none</option>${opt(()=>false)}</select></label>
  <label><input type="checkbox" id="slog"> log y</label></div>
  <div id="plot"></div>
  <details><summary>Scan header: triggers and extra PVs</summary><p class="mut">triggers: ${esc((f.triggers||[]).join(', '))}</p><table>${ex||'<tr><td>none</td></tr>'}</table></details>
  <details><summary>Data table (${f.acquired} rows × ${f.cols.length} columns)</summary><p><a href="#" id="csv">download CSV</a></p><div style="max-height:420px;overflow:auto"><table id="tab"></table></div></details>`;
}
function defaults(f){
  if(f.default_y&&f.default_y.length)return{x:f.default_x||0,y:f.default_y,m:'',log:false};
  const det=f.cols.map((c,j)=>[c,j]).filter(([c])=>c.kind==='detector'&&!/\.T$/.test(c.name));
  // the channel with the most structure above counting noise: (max - median) / sqrt(median + 1)
  // (a near-empty channel scores ~1, a flat flux monitor ~10, an NRIXS elastic peak or an alignment peak >> 10)
  const score=([c])=>{const d=c.data.filter(Number.isFinite);if(!d.length)return-1;const s=d.slice().sort((a,b)=>a-b),
    med=s[s.length>>1];return med<0?-1:(s[s.length-1]-med)/Math.sqrt(med+1)};
  const best=det.slice().sort((a,b)=>score(b)-score(a))[0];
  return {x:f.cols.findIndex(c=>c.kind==='derived')>=0?f.cols.findIndex(c=>c.kind==='derived'):0,y:best?[best[1]]:[1],m:'',log:false};
}
function mdaWire(f){
  const key='mda_'+f.rel+'|'+(f.default_y||[]).join(','), st=Object.assign(defaults(f),LS.get(key,{}));
  const sx=document.getElementById('sx'),sy=document.getElementById('sy'),sm=document.getElementById('sm'),sl=document.getElementById('slog');
  sx.value=st.x;[...sy.options].forEach(o=>o.selected=st.y.includes(+o.value));sm.value=st.m;sl.checked=st.log;
  const draw=()=>{const s={x:+sx.value,y:[...sy.selectedOptions].map(o=>+o.value),m:sm.value,log:sl.checked};LS.set(key,s);
    const X=f.cols[s.x],M=s.m===''?null:f.cols[+s.m];
    const tr=s.y.map(j=>{const c=f.cols[j];return{x:X.data,y:c.data.map((v,i)=>M?(M.data[i]?v/M.data[i]:null):v),
      name:(c.nick||c.name)+(M?' / '+(M.nick||M.name):''),mode:'lines+markers',marker:{size:4},line:ROLECOL[c.role]?{color:ROLECOL[c.role]}:{}}});
    const dark=matchMedia('(prefers-color-scheme: dark)').matches,fg=dark?'#e6e6e6':'#1d1d1f',grid=dark?'#333':'#e5e5e5';
    Plotly.react('plot',tr,{margin:{l:60,r:10,t:10,b:50},paper_bgcolor:'rgba(0,0,0,0)',plot_bgcolor:'rgba(0,0,0,0)',font:{color:fg},
      xaxis:{title:(X.nick||X.name)+(X.unit?' ['+X.unit+']':''),gridcolor:grid},yaxis:{type:s.log?'log':'linear',gridcolor:grid,
      title:s.y.length===1?(f.cols[s.y[0]].nick||f.cols[s.y[0]].name)+(M?' / '+(M.nick||M.name):''):'counts'},legend:{orientation:'h',y:1.08},dragmode:'zoom'},
      {responsive:true,displaylogo:false,scrollZoom:true});};
  [sx,sy,sm,sl].forEach(e=>e.addEventListener('change',draw));
  if(window.Plotly)draw();else document.getElementById('plot').innerHTML='<p class="mut">Plotly did not load (offline?). The data table below still works.</p>';
  const rows=Math.max(...f.cols.map(c=>c.data.length));
  let t='<tr>'+f.cols.map(c=>`<th title="${esc(c.desc)}">${esc(c.name)}</th>`).join('')+'</tr>';
  for(let i=0;i<rows;i++)t+='<tr>'+f.cols.map(c=>`<td>${c.data[i]===undefined?'':+c.data[i].toPrecision(10)}</td>`).join('')+'</tr>';
  document.getElementById('tab').innerHTML=t;
  document.getElementById('csv').onclick=e=>{e.preventDefault();
    const csv=[f.cols.map(c=>'"'+c.name+'"').join(',')].concat([...Array(rows).keys()].map(i=>f.cols.map(c=>c.data[i]??'').join(','))).join('\n');
    const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([csv],{type:'text/csv'}));a.download=f.rel.split('/').pop().replace(/\.mda$/,'.csv');a.click();};
}
// ---- auto refresh (keeps the selection via the URL hash; choices via localStorage)
buildNav();
const pick=()=>show(decodeURIComponent(location.hash.slice(1))||'');
window.addEventListener('hashchange',pick);
pick();
document.body.setAttribute('data-'+'rendered',String(document.querySelectorAll('nav a').length));   // render_guard looks for this
const pz=document.getElementById('pause');pz.checked=LS.get('pause',false);pz.onchange=()=>LS.set('pause',pz.checked);
// Pull bar: Pull now + auto-pull, both run by the background viewer server (aps_viewer_server.py): POST /api/pull,
// POST /api/auto?on=&every=, GET /api/state every 3 s for the status line. One status line says what is happening.
(function(){const $=id=>document.getElementById(id),b=$('pullnow'),ap=$('autopull'),ev=$('every'),st=$('pullstate');
  const hm=t=>new Date(t*1000).toLocaleTimeString([],{hour:'2-digit',minute:'2-digit'});
  const mmss=s=>{s=Math.max(0,Math.round(s));return Math.floor(s/60)+':'+String(s%60).padStart(2,'0')};
  const show=(txt,cls)=>{st.textContent=txt;st.className='pst '+(cls||'')};
  if(!location.protocol.startsWith('http')){b.disabled=ap.disabled=ev.disabled=true;$('stopsrv').style.display='none';
    show('Opened as a file: pulling needs the served copy. Double-click APS 3-ID Viewer on the Desktop.','bad');return}
  let S=null,lastWhen=null;
  async function poll(){try{const r=await fetch('/api/state',{cache:'no-store'});S=await r.json();render()}
    catch(ex){S=null;b.disabled=ap.disabled=ev.disabled=true;show('Viewer server not running: nothing is pulling. Double-click APS 3-ID Viewer on the Desktop.','bad')}}
  function render(){if(!S)return;$('xfer').style.display='none';b.disabled=!!S.busy;ap.disabled=ev.disabled=false;ap.checked=!!S.auto;
    if(document.activeElement!==ev)ev.value=String(S.every_s);
    const L=S.last,lt=L?`last pull ${hm(L.when)}: `+(L.ok?(L.new_files===0?'nothing new':L.new_files==null?'done':`${L.new_files} new file${L.new_files==1?'':'s'}`):'FAILED ('+(L.message||L.error||'?')+')'):'no pull yet';
    if(L)st.title=[L.message].concat(L.lines||[],L.build_tail||[]).join('\n');
    if(S.busy)show(`Pulling from APS... ${mmss(S.now-S.busy_since)} (${S.busy==='auto'?'auto':'Pull now'})`,'busy');
    else if(S.auto)show(`Live: ${lt} · next in ${mmss((S.next_at||S.now)-S.now)}`+(RUNNING?` · ${RUNNING.name} running`+(RUNNING.eta?`, its data ≈ ${hhmm(RUNNING.eta)}`:''):''),L&&!L.ok?'bad':'ok');
    else show(`Auto-pull off: ${lt} · click Pull now for new data`,L&&!L.ok?'bad':'off');
    if(L&&lastWhen!==null&&L.when!==lastWhen&&L.build_rc===0&&!pz.checked){show(st.textContent+' · reloading','ok');setTimeout(()=>location.reload(),1500)}
    lastWhen=L?L.when:lastWhen===null?0:lastWhen}
  b.onclick=async()=>{b.disabled=true;show('Pulling from APS... 0:00 (Pull now)','busy');
    try{const r=await fetch('/api/pull',{method:'POST'});const d=await r.json();if(!d.ok&&d.error)show(d.error,'bad');poll()}
    catch(ex){show('Pull failed: '+ex,'bad');b.disabled=false}};
  const setAuto=()=>fetch(`/api/auto?on=${ap.checked?1:0}&every=${ev.value}`,{method:'POST'}).then(poll);
  ap.onchange=setAuto;ev.onchange=setAuto;
  $('stopsrv').onclick=e=>{e.preventDefault();if(confirm('Stop the viewer server? Auto-pull and Pull now stop until you double-click APS 3-ID Viewer again.'))fetch('/api/stop',{method:'POST'}).then(()=>setTimeout(poll,1500))};
  poll();setInterval(poll,3000);})();
// Refresh WITHOUT going blank: every REFRESH s load the tiny stamp file the build writes LAST. Reload only when it
// names a newer build; if the stamp cannot be read (file busy), keep this page and try again next time. A blind
// location.reload() that hits a busy file shows the browser's error page, which has no script to recover from.
let left=REFRESH;setInterval(()=>{const cd=document.getElementById('cd');if(pz.checked){cd.textContent='refresh paused';return}
  left--;cd.textContent=`checks for new data in ${left} s`;if(left>0)return;left=REFRESH;
  const s=document.createElement('script');s.src='__STAMPJS__?t='+Date.now();
  s.onload=()=>{s.remove();if((window.APS_STAMP||0)>BUILT){cd.textContent='new data: reloading';setTimeout(()=>location.reload(),1500)}};
  s.onerror=()=>{s.remove();cd.textContent='data file busy, retrying';left=10};document.head.appendChild(s)},1000);
</script></body></html>"""


def js_syntax_guard(page: str, out: Path) -> None:
    """`node --check` the page's main script (data stubbed out). 2026-12-05: an orphaned comment line blanked the
    live viewer for minutes. No node on PATH -> skip silently (the build still works, just unguarded)."""
    import shutil
    import subprocess
    node = shutil.which("node")
    if not node:
        return
    js = max(re.findall(r"<script>(.*?)</script>", page, re.S), key=len, default="")
    js = re.sub(r"const FILES=.*?, MON=\{.*?\}, REFRESH", "const FILES=[], MON={}, REFRESH", js, count=1, flags=re.S)
    chk = out.with_suffix(".check.js")
    chk.write_text(js, encoding="utf-8")
    try:
        r = subprocess.run([node, "--check", str(chk)], capture_output=True, text=True, timeout=30)
    finally:
        chk.unlink(missing_ok=True)
    if r.returncode:
        raise SystemExit("[viewer] refusing to write: page script has a syntax error\n" + (r.stderr or r.stdout)[:600])


# Chrome first: msedge.exe --dump-dom prints NOTHING on this laptop (tested 2026-12-05), Chrome prints the DOM
BROWSERS = [Path(r"C:/Program Files/Google/Chrome/Application/chrome.exe"),
            Path(r"C:/Program Files (x86)/Google/Chrome/Application/chrome.exe"),
            Path(r"C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")]


def render_guard(page_file: Path) -> None:
    """Render the candidate page in a headless browser and require the file list to be drawn. `node --check`
    only catches SYNTAX; on 2026-12-05 10:20 a comment pasted onto a code line swallowed `const f=FILES[i]`,
    buildNav threw at runtime and the live viewer went blank. No browser found -> skip (unguarded)."""
    import subprocess
    exe = next((b for b in BROWSERS if b.exists()), None)
    if exe is None:
        return
    import tempfile
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as prof:
        try:
            r = subprocess.run([str(exe), "--headless=new", "--disable-gpu", "--no-first-run", f"--user-data-dir={prof}",
                                "--virtual-time-budget=8000", "--dump-dom", page_file.resolve().as_uri()],
                               capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=90)
        except subprocess.TimeoutExpired:
            print("[viewer] render guard: browser timed out, skipping the check this time")
            return
    dom = r.stdout or ""
    if len(dom) < 200:                             # the browser produced no DOM at all: cannot judge, do not block
        print(f"[viewer] render guard: {exe.name} returned no DOM, page NOT runtime-checked this time")
        return
    has_scans = '"type":"mda"' in page_file.read_text(encoding="utf-8")
    import re as _re
    m = _re.search(r'<body[^>]*data-rendered="(\d+)"', dom)   # set by the page's LAST init line, so only a page that
    if not m or (has_scans and int(m.group(1)) < 3):            # ran its whole startup carries it (not its source text)
        raise SystemExit("[viewer] refusing to write: the page did not render its file list in a headless browser "
                         "(runtime JS error?). The old viewer stays in place.")


def build(root: Path, out: Path, refresh: int, records: Path = RECORDS) -> Path:
    records.mkdir(parents=True, exist_ok=True)
    recs = collect(root, out)
    labels, _ = ensure_sidecars(records, [])           # labels first (classification names channels by label)
    for r in recs:
        if r["type"] == "mda":
            classify(r, labels)
    labels, notes = ensure_sidecars(records, recs)
    for r in recs:
        if r["type"] == "mda":
            r["notes"] = {k: v for k, v in notes.get(r["rel"], {}).items() if k not in ("file", "kind_auto") and v}
            for c in r["cols"]:
                if labels.get(c["name"]):
                    c["desc"] = labels[c["name"]]
                c["nick"] = "dE" if c["name"] == "dE_meV" else (NICKS.get(c["name"]) or c["desc"] or c["name"])
                c["role"] = "energy" if c["name"] == "dE_meV" else ROLES.get(c["name"], "")
    title = ", ".join(sorted({"/".join(r["rel"].split("/")[:2]) for r in recs if r["rel"].count("/") >= 2})) or root.name
    prefix = title + "/" if "," not in title and title != root.name else ""
    for r in recs:                                   # nav shows paths below the experiment dir
        r["label"] = r["rel"][len(prefix):] if prefix and r["rel"].startswith(prefix) else r["rel"]
    built_ms = int(dt.datetime.now().timestamp() * 1000)
    page = (PAGE.replace("__LOCALPLOTLY__", local_plotly(out) or PLOTLY).replace("__PLOTLY__", PLOTLY)
            .replace("__TITLE__", html.escape(title))
            .replace("__TRANSFER__", html.escape(last_transfer()))
            .replace("__BUILT__", dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
            .replace("__LASTPULL__", str(last_pull_ms()))
            .replace("__BUILTMS__", str(built_ms)).replace("__STAMPJS__", out.stem + "_stamp.js")
            .replace("__REFRESH__", str(int(refresh))).replace("__RECORDS__", html.escape(records.relative_to(REPO).as_posix() if records.is_relative_to(REPO) else records.as_posix()))
            .replace("__MON__", json.dumps(monitor_series(recs), separators=(",", ":")))
            .replace("__DATA__", json.dumps(recs, separators=(",", ":")).replace("</", "<\\/")))
    script = page.split("const FILES=", 1)[1].split(", REFRESH=", 1)[1] if "const FILES=" in page else ""
    if re.search(r"\[0-9]", script):            # a Windows path in a JS string: '' kills the whole page
        raise SystemExit("[viewer] refusing to write: a backslash-digit escape reached the page script")
    js_syntax_guard(page, out)                     # a JS syntax error blanks the page: keep the old one instead
    import os
    tmp = out.with_name(f".{out.stem}.{os.getpid()}.html")   # per-process: a manual build and the loop never collide
    tmp.write_text(page, encoding="utf-8")
    try:
        render_guard(tmp)                          # a RUNTIME error blanks it too (2026-12-05 10:20): render first
        for attempt in range(5):                   # the open page / a virus scan can hold the file for a moment
            try:
                tmp.replace(out)                   # atomic: an open page never reloads into a half-written file
                break
            except PermissionError:
                if attempt == 4:
                    raise
                import time
                time.sleep(1)
    finally:
        tmp.unlink(missing_ok=True)
    # stamp LAST: the page reloads only when it sees a newer stamp, i.e. once the new page is fully in place
    stamp = out.with_name(out.stem + "_stamp.js")
    st_tmp = stamp.with_name(f".{stamp.name}.{os.getpid()}")
    st_tmp.write_text(f"window.APS_STAMP={built_ms};", encoding="utf-8")
    st_tmp.replace(stamp)
    n_mda = sum(r["type"] == "mda" for r in recs)
    print(f"[viewer] {out}  ({len(recs)} files, {n_mda} scans, {len(page) / 1024:.0f} KB)")
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--refresh", type=int, default=60, help="seconds between page reloads")
    ap.add_argument("--records", type=Path, default=RECORDS, help="dir holding channel_names.csv + scan_notes.csv")
    a = ap.parse_args(argv)
    a.root = a.root.resolve()
    if not a.root.is_dir():
        sys.exit(f"no pulled data at {a.root} (run aps_dm.py sync first)")
    build(a.root, (a.out or a.root / "viewer.html").resolve(), a.refresh, a.records.resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
