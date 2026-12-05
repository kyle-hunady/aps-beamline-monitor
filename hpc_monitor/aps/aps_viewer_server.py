#!/usr/bin/env python3
"""aps_viewer_server.py -- serve the APS 3-ID viewer over http://127.0.0.1 and run the phonon-DOS inversion on demand.

  python hpc_monitor/aps/aps_viewer_server.py [--port 8820]      -> open http://127.0.0.1:8820/viewer.html

Why a server: a file:// page cannot run Python, and the inversion must be the VALIDATED one, not a JavaScript copy
that drifts from it. The viewer's "Phonon DOS" button calls GET /api/dos?scans=33,34,35&P=0&T=300 and gets JSON back.

Pipeline (each step is reported back to the page with its numbers):
  1. sum      analysis/euptp_combine_scans.combine: the HR energy moves in ~0.831 meV quanta, so points are grouped by
              recorded quantum; each scan is shifted by whole quanta to put its elastic peak (S8) on 0; counts and time
              summed per quantum, flux-normalised to the mean IC1.
  2. invert   euppt/workstreams/beamline/live/nrs_live.analyse(route='phoenix', presummed=...): the same call nrs_live's
              ingest makes. Resolution from the forward (NFS) channel S6, flat background, elastic removal, Lipkin
              normalisation with a fitted norm_corr, Fourier-log multiphonon removal -> g(E); f_LM, <E>, <F>, S_vib, Cv;
              PHOENIX consistency tests; overlay on the FROZEN EuPtP DFT prediction nearest P.
"Pull now" button: POST /api/pull runs one pass of launchers/aps_3id_pull.bat (Globus sync of the experiment into
results_archive/aps/3id/, then the viewer rebuild) and returns its summary; the page then reloads.
Binds to 127.0.0.1 only (never reachable from the network). The DOS path writes nothing; the pull writes only what
aps_dm.py sync and aps_viewer.py write.
"""
from __future__ import annotations

import argparse
import http.server
import json
import math
import os
import sys
import threading
import time
import traceback
import urllib.parse
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO / "results_archive" / "aps" / "3id"
sys.path[:0] = [str(REPO / "analysis"), str(REPO / "euppt" / "workstreams" / "beamline" / "live"),
                str(REPO / "hpc_monitor" / "aps")]
LOCK = threading.Lock()          # one inversion at a time (numpy-heavy; a double click must not run two)


def _num(x):
    try:
        x = float(x)
        return x if math.isfinite(x) else None
    except (TypeError, ValueError):
        return None


def run_dos(nums: list[int], P: float = 0.0, T: float = 300.0, fwhm: float = 1.1, nbin: int = 1) -> dict:
    import numpy as np
    import euptp_combine_scans as CS
    import nrs_live as NL
    t0 = time.time()
    scans = CS.load(0, set(), set(nums))
    scans = [s for s in scans if s["acq"] >= 3]
    if not scans:
        raise ValueError("none of the selected scans is an energy scan with >= 3 points")
    q, rows, ic1_rate = CS.combine(scans)
    nbin = max(1, int(nbin))
    res_note = ""
    if nbin > 1:
        # Resolution must be measured BEFORE binning: on 1.66+ meV bins the forward-APD peak is one point wide and
        # its half-max width reads 0. Measure it on the native grid, then add the boxcar (FWHM w*2.355/sqrt(12)).
        E0 = np.array([r["E"] for r in rows]); n0 = np.array([r["s6"] * r["f"] for r in rows])
        res0, src0 = NL.resolution_from_nfs(E0, n0, fwhm)
        w = nbin * q; fw_box = w * 2.355 / math.sqrt(12)
        fwhm = float(math.sqrt(res0.fwhm ** 2 + fw_box ** 2))
        res_note = (f"Resolution: {res0.fwhm:.2f} meV FWHM {src0} on the native grid, broadened by the {w:.2f} meV bin "
                    f"(boxcar {fw_box:.2f} meV) to {fwhm:.2f} meV, used as a Gaussian. ")
        # Bin nearby points: merge nbin neighbouring HR quanta (odd nbin -> groups centred on the elastic quantum 0).
        # Raw counts, NFS counts and time add; the flux factor becomes the count-weighted one, so C = s8*f stays sum(s8_i*f_i).
        groups = {}
        for r in rows:
            n = int(round(r["E"] / q))
            groups.setdefault((n + nbin // 2) // nbin, []).append(r)
        merged = []
        for g in sorted(groups):
            rs = groups[g]
            s8 = sum(r["s8"] for r in rs)
            cf = sum(r["s8"] * r["f"] for r in rs)
            fw = (cf / s8) if s8 > 0 else sum(r["f"] for r in rs) / len(rs)
            merged.append({"E": g * nbin * q, "s8": s8, "s6": sum(r["s6"] for r in rs), "t": sum(r["t"] for r in rs),
                           "ic1": sum(r.get("ic1", 0) for r in rs), "f": fw})
        rows = merged
    E = np.array([r["E"] for r in rows])
    C = np.array([r["s8"] * r["f"] for r in rows])            # S8 counts, flux-normalised to the mean IC1
    sig = np.array([math.sqrt(max(r["s8"], 1.0)) * r["f"] for r in rows])
    nfs = np.array([r["s6"] * r["f"] for r in rows])
    tsum = float(sum(r["t"] for r in rows))
    align = {"elastic_shifts_meV": [round((s["used_shift"] or 0) * q, 3) for s in scans],
             "scan_totals": [float(sum(s["s8"])) for s in scans],
             "elastic_drift_meV": float(np.ptp([(s["used_shift"] or 0) * q for s in scans])) if len(scans) > 1 else 0.0,
             "method": f"whole-quantum alignment ({q:.4f} meV), IC1-normalised (analysis/euptp_combine_scans.combine)",
             "_sigma": sig}
    # MAIN = route 'phox' (normalisation correction FIXED at 0, Poisson-bootstrap errors). CHECK = route 'phoenix'
    # (nrs_live's default since 12-04, norm_corr FITTED). At live-beamtime counts the fitted correction runs away
    # (scans 33-38: +25 %/100 meV, f_LM -> 0, <E> < 0), so the fixed one is the honest quick look. Both are shown.
    r = NL.analyse(None, P, "powder", "EuPtP", T, fwhm, route="phox", presummed=(E, C, nfs if nbin == 1 else None, dict(align)), legacy=False)
    try:
        rp = NL.analyse(None, P, "powder", "EuPtP", T, fwhm, route="phoenix", presummed=(E, C, nfs if nbin == 1 else None, dict(align)), legacy=False)
        chk = {k: {"v": _num(rp["obs"].get(k)), "e": _num(rp["err"].get(k))} for k in ("f_LM", "E_mean_meV", "F_N_m")}
        chk["norm_corr_pct_per_100meV"] = {"v": _num(rp["obs"].get("norm_corr_pct_per_100meV")), "e": None}
    except Exception as ex:
        chk = {"error": str(ex)}
    o, e = r["obs"], r["err"]
    inel = float(sum(rw["s8"] for rw in rows if abs(rw["E"]) > 2.5))
    el = float(sum(rw["s8"] for rw in rows if abs(rw["E"]) <= 1.0))
    bg = float(r["bg_per_bin"])
    bg_bins_t = tsum / max(1, len(rows))
    phx = r.get("phoenix", {})
    near = r["near"]
    val = lambda k: (_num(o.get(k)), _num(e.get(k)))
    steps = [
        {"title": "1. Which counts", "text":
            f"{len(scans)} energy scan(s) ({', '.join(str(s['num']) for s in scans)}), {tsum / 3600:.2f} h of live time. "
            "Signal = S8, the side APDs: they see the delayed, incoherent re-emission of ¹⁵¹Eu nuclei after a phonon is created "
            "or absorbed, so S8 against energy is the phonon excitation probability S(E). S6, the forward APD, sees only the "
            "elastic (no-phonon) forward beam, so its peak is the instrument resolution. Caution: S6 includes the Eu₂O₃ film in the beam."},
        {"title": "2. Energy axis and alignment", "text":
            f"The HR monochromator energy moves in steps of {q:.3f} meV, so points are grouped by recorded step, not by set point. "
            + (f"Then every {nbin} neighbouring steps are merged into one {nbin * q:.2f} meV bin (counts and time added), as requested: "
               "fewer, less noisy points, at the cost of energy resolution. " + res_note if nbin > 1 else "") +
            f"Each scan is shifted by whole steps so its elastic peak sits at 0 (shifts: "
            + ", ".join(f"{s['num']}: {s['used_shift']:+d}" for s in scans) + " steps). "
            f"Counts and time are summed per step, and every bin is rescaled to the mean IC1 ({ic1_rate / 1e3:.1f} kHz) so flux drifts cancel."},
        {"title": "3. What was collected", "text":
            f"{C.sum():.0f} counts in total: {el:.0f} in the elastic line (|E| ≤ 1 meV) and {inel:.0f} inelastic (|E| > 2.5 meV). "
            f"About {bg * sum(1 for rw in rows if abs(rw['E']) > 2.5):.0f} of the inelastic counts are background (step 4), so the phonon signal is ≈ {inel - bg * sum(1 for rw in rows if abs(rw['E']) > 2.5):.0f} counts. "
            "The statistical error on the DOS scales as 1/√(net inelastic counts); the beamtime target is 1–2 × 10⁴."},
        {"title": "4. Background", "text":
            f"A flat background of {bg:.2f} counts per bin (≈ {bg / bg_bins_t:.3f} Hz) is subtracted, found by "
            f"{phx.get('bg_how', 'the PHOENIX route')}. It comes from noise counts that leak into the delay window; "
            "it carries no phonon information."},
        {"title": "5. Resolution", "text":
            f"Resolution: {r['res']} (source: {r['res_source']}). Every measured feature is this shape convolved with the true "
            "spectrum, so the deconvolution step divides it out."},
        {"title": "6. Elastic line and normalisation", "text":
            "The elastic (no-phonon) peak is fitted with the resolution shape and removed. The rest is normalised with Lipkin's sum rule: "
            "the first moment ∫E·S(E)dE must equal the free-nucleus recoil energy E_R. "
            f"That gives the Lamb–Mössbauer factor f_LM = {o['f_LM']:.3f} ± {e['f_LM']:.3f}, the probability of no phonon. "
            "The normalisation correction (a slow tilt of the data) is held at 0 here (route phox). The cross-check route (phoenix) fits it instead; "
            "at low counts that fit runs away, which is why it is only a check."},
        {"title": "7. From S(E) to the phonon DOS g(E)", "text":
            "S(E) contains one-phonon, two-phonon, … terms. The Fourier-log method removes the multiphonon part exactly. "
            "In time space S is exp(f(t)) with f the one-phonon term, so taking the log isolates it. Detailed balance converts "
            "the one-phonon term to the partial (Eu-projected) DOS g(E)."},
        {"title": "8. Numbers from g(E)", "text":
            f"Mean phonon energy ⟨E⟩ = {o['E_mean_meV']:.2f} ± {e['E_mean_meV']:.2f} meV; mean force constant ⟨F⟩ = {o['F_N_m']:.0f} ± {e['F_N_m']:.0f} N/m; "
            f"vibrational entropy S_vib = {o.get('S_vib_kB_per_atom', o.get('S_vib_kB_per_dof', float('nan'))):.3f} k_B per Eu{'' if 'S_vib_kB_per_atom' in o else ' degree of freedom'} at {T:.0f} K. "
            f"The DFT prediction nearest {P:g} GPa ({near['label']}, {near['P']} GPa) gives f_LM = {near['obs']['f_LM']:.3f} and ⟨F⟩ = {near['obs']['F_N_m']:.0f} N/m. "
            "Errors are from Monte-Carlo resampling of the counts."},
    ]
    checks = [{"check": c["check"], "status": c["status"], "detail": c["detail"]} for c in r["checks"]]
    n_far = sum(1 for rw in rows if abs(rw["E"]) > 2.5)
    net = inel - bg * n_far
    f, fe, F_, Fe = _num(o.get("f_LM")), _num(e.get("f_LM")), _num(o.get("F_N_m")), _num(e.get("F_N_m"))
    why = []
    if f is None or not (0 < f < 1):
        why.append("f_LM is outside 0–1")
    if F_ is None or F_ <= 0 or Fe is None or Fe > 0.3 * abs(F_):
        why.append(f"⟨F⟩ is not pinned (±{Fe:.0f} N/m on {F_:.0f})" if F_ is not None and Fe is not None else "⟨F⟩ failed")
    pf = chk.get("F_N_m", {}).get("v") if isinstance(chk, dict) else None
    if pf is not None and F_ is not None and Fe and abs(pf - F_) > 2 * Fe:
        why.append("the two routes disagree")
    verdict = ({"ok": True, "text": "The numbers are meaningful at this statistics level (errors < 30 %, both routes agree)."} if not why else
               {"ok": False, "text": "NOT YET MEANINGFUL: " + "; ".join(why) + f". Net inelastic counts ≈ {net:.0f} on a background of "
                f"{bg * n_far:.0f}. Keep counting; this is a statistics limit, not a fault of the sample or the code."})
    clean = lambda a: [None if (x is None or not math.isfinite(float(x))) else round(float(x), 6) for x in a]
    g_err = r.get("g_err")
    return {"ok": True, "verdict": verdict, "check_route": chk, "net_inelastic": net, "seconds": round(time.time() - t0, 1), "bin_meV": round(nbin * q, 4), "nbin": nbin, "scans": [s["num"] for s in scans], "P": P, "T": T,
            "steps": steps, "checks": checks,
            "obs": {k: {"v": val(k)[0], "e": val(k)[1]} for k in
                    ("f_LM", "E_mean_meV", "F_N_m", "S_vib_kB_per_atom", "S_vib_kB_per_dof", "Cv_kB_per_atom", "T_LM_K") if k in o},
            "pred": {"label": near["label"], "P": near["P"], "E": clean(near["E"]), "g": clean(near["g"]),
                     "f_LM": near["obs"]["f_LM"], "F_N_m": near["obs"]["F_N_m"]},
            "S": {"E": clean(r["Eg"]), "C": clean(r["C"]), "fit": clean(r["Sp_counts"]), "nfs": clean(r["nfs"]) if r.get("nfs") is not None else None,
                  "bg": bg},
            "dos": {"E": clean(r["Ep"]), "g": clean(r["g"]), "err": clean(g_err) if g_err is not None else None},
            "counts": {"total": float(C.sum()), "elastic": el, "inelastic": inel, "live_h": tsum / 3600}}


PULL_LOCK = threading.Lock()     # one manual pull at a time
GPY = Path(os.environ.get("APS_GLOBUS_PY") or Path.home() / "envs" / "globus-env" / "Scripts" / "python.exe")  # as in the launcher
if not GPY.exists():
    GPY = Path(sys.executable)                                    # then this python needs globus-cli


SETTINGS = REPO / "results_archive" / "aps" / "viewer_settings.json"   # remembers auto-pull on/off + interval
LOGFILE = REPO / "results_archive" / "aps" / "viewer_server.log"
STATE = {"auto": True, "every_s": 300, "busy": None, "busy_since": None, "last": None, "next_at": None,
         "started": time.time()}


def _log(msg: str):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    try:
        if sys.stderr and getattr(sys.stderr, "name", "") != str(LOGFILE):   # pythonw: stderr IS the log file
            sys.stderr.write(line + "\n")
    except Exception:
        pass
    try:
        with LOGFILE.open("a", encoding="utf-8") as f:
            f.write(line + "\n")
    except Exception:
        pass


def dt_utc(t: float) -> str:
    import datetime as _dt
    return _dt.datetime.fromtimestamp(t, _dt.timezone.utc).isoformat(timespec="seconds")


def _load_settings():
    try:
        d = json.loads(SETTINGS.read_text(encoding="utf-8"))
        STATE["auto"] = bool(d.get("auto", True))
        STATE["every_s"] = max(60, int(d.get("every_s", 300)))
    except Exception:
        pass


def _save_settings():
    try:
        SETTINGS.write_text(json.dumps({"auto": STATE["auto"], "every_s": STATE["every_s"]}), encoding="utf-8")
    except Exception:
        pass


def auto_loop():
    """Background auto-pull (replaces the old console loop window): one pull every STATE['every_s'] while auto is on.
    A manual 'Pull now' resets the timer; a pull already running is never doubled (PULL_LOCK)."""
    STATE["next_at"] = time.time() + 3                   # first pull right after start-up
    while True:
        time.sleep(2)
        if STATE["auto"] and STATE["next_at"] and time.time() >= STATE["next_at"] and not PULL_LOCK.locked():
            try:
                run_pull("auto")
            except Exception:
                traceback.print_exc()
            STATE["next_at"] = time.time() + STATE["every_s"]


def run_pull(source: str = "button") -> tuple[dict, int]:
    """The viewer's "Pull now" button: the same two steps as one pass of launchers/aps_3id_pull.bat
    (aps_dm.py sync, then aps_viewer.py rebuild). If the pull loop's own transfer is in flight, Globus answers
    "Conflict"; that is reported, and the rebuild still runs so the page shows whatever has landed."""
    import os
    import subprocess
    if not PULL_LOCK.acquire(timeout=1):
        return {"ok": False, "error": "a pull is already running (see the status line)"}, 409
    STATE["busy"], STATE["busy_since"] = source, time.time()
    try:
        t0 = time.time()
        exp = os.environ.get("APS_EXP", "/2026-3/Fultz-202612")
        env = dict(os.environ, MSYS_NO_PATHCONV="1", PYTHONIOENCODING="utf-8")
        flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        if not GPY.exists():
            return {"ok": False, "error": f"globus-env python not found at {GPY}"}, 500
        tlog = REPO / "results_archive" / "aps" / "transfer_log.jsonl"
        s = subprocess.run([str(GPY), str(REPO / "hpc_monitor" / "aps" / "aps_dm.py"), "sync", exp], capture_output=True,
                           text=True, encoding="utf-8", errors="replace", env=env, timeout=900, creationflags=flags)
        waited = None
        if s.returncode != 0 and "Conflict" in (s.stdout + s.stderr):
            # The pull loop's own transfer of the same paths is in flight: wait (<= 3 min) for it to log its result,
            # then rebuild, so the button still ends with the new files on the page.
            m0, w0 = tlog.stat().st_mtime, time.time()
            while time.time() - w0 < 180:
                time.sleep(3)
                last = tlog.read_text(encoding="utf-8").strip().splitlines()[-1]
                if tlog.stat().st_mtime > m0 and '"SUBMIT_FAILED"' not in last:
                    waited = json.loads(last)
                    break
        b = subprocess.run([sys.executable, str(REPO / "hpc_monitor" / "aps" / "aps_viewer.py")], capture_output=True,
                           text=True, encoding="utf-8", errors="replace", env=env, timeout=600, creationflags=flags)
        out = (s.stdout + s.stderr).strip().splitlines()
        lines = [ln for ln in out if any(k in ln for k in ("[pull]", "SUCCEEDED", "Conflict", "FAILED", "files", "[auth]", "ERROR", "error"))]
        msg = {0: "pull done", 3: "Globus login/consent or Globus Connect Personal not ready",
               5: "more than 2 GB to pull: run aps_dm.py pull ... --yes by hand"}.get(s.returncode, f"pull exit code {s.returncode}")
        ok_pull = s.returncode == 0
        if waited is not None:
            ok_pull = waited.get("status") == "SUCCEEDED"
            msg = (f"another copy of this pull was already transferring; it finished: {waited.get('status')}, "
                   f"{waited.get('files', '?')} new/changed file(s)")
            lines = []
        elif "Conflict" in (s.stdout + s.stderr):
            msg = "another transfer of the same files is still running after 3 min (an old pull window?); the page updates when it lands"
            lines = []
        nfiles = 0 if any("nothing new" in ln for ln in out) else None
        if waited is not None:
            nfiles = waited.get("files")
        elif s.returncode == 0 and nfiles is None:
            try:
                last = json.loads(tlog.read_text(encoding="utf-8").strip().splitlines()[-1])
                if last.get("utc", "") >= dt_utc(t0):
                    nfiles = last.get("files")
            except Exception:
                pass
        _log(f"{source} pull rc={s.returncode} rebuild rc={b.returncode} files={nfiles} {time.time() - t0:.0f} s")
        res = {"ok": ok_pull and b.returncode == 0, "pull_rc": s.returncode, "build_rc": b.returncode, "source": source,
               "message": msg, "new_files": nfiles, "lines": (lines or out)[-8:],
               "build_tail": (b.stdout + b.stderr).strip().splitlines()[-3:], "seconds": round(time.time() - t0, 1),
               "when": time.time()}
        STATE["last"] = res
        if source == "button":
            STATE["next_at"] = time.time() + STATE["every_s"]
        return res, 200
    finally:
        STATE["busy"], STATE["busy_since"] = None, None
        PULL_LOCK.release()


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, **kw):
        super().__init__(*a, directory=str(ROOT), **kw)

    def end_headers(self):
        self.send_header("Cache-Control", "no-store")        # always the newest viewer build and data
        super().end_headers()

    def log_message(self, fmt, *args):
        if "/api/" in (self.path or "") and not any(k in self.path for k in ("/api/state", "/api/ping")):
            sys.stderr.write("[server] " + fmt % args + "\n")

    def do_GET(self):
        u = urllib.parse.urlparse(self.path)
        if u.path == "/api/ping":
            return self._json({"ok": True})
        if u.path == "/api/state":
            st = dict(STATE)
            st["now"] = time.time()
            return self._json(st)
        if u.path != "/api/dos":
            return super().do_GET()
        qs = urllib.parse.parse_qs(u.query)
        try:
            nums = sorted({int(x) for x in qs.get("scans", [""])[0].split(",") if x.strip()})
            P = float(qs.get("P", ["0"])[0] or 0)
            T = float(qs.get("T", ["300"])[0] or 300)
            nbin = int(float(qs.get("bin", ["1"])[0] or 1))
            if not nums:
                raise ValueError("no scans given")
            if not LOCK.acquire(timeout=1):
                return self._json({"ok": False, "error": "another DOS calculation is still running; try again in a minute"}, 409)
            try:
                return self._json(run_dos(nums, P, T, nbin=nbin))
            finally:
                LOCK.release()
        except Exception as ex:   # report, never crash the server
            traceback.print_exc()
            return self._json({"ok": False, "error": f"{type(ex).__name__}: {ex}"}, 500)

    def do_POST(self):
        u = urllib.parse.urlparse(self.path)
        qs = urllib.parse.parse_qs(u.query)
        if u.path == "/api/auto":                      # ?on=0|1&every=<s>
            if "on" in qs:
                STATE["auto"] = qs["on"][0] in ("1", "true", "on")
            if "every" in qs:
                STATE["every_s"] = max(60, int(float(qs["every"][0])))
            STATE["next_at"] = time.time() + (3 if STATE["auto"] else STATE["every_s"])
            _save_settings()
            _log(f"auto-pull {'ON' if STATE['auto'] else 'OFF'} every {STATE['every_s']} s")
            return self._json({"ok": True, "auto": STATE["auto"], "every_s": STATE["every_s"]})
        if u.path == "/api/stop":
            _log("stop requested from the page")
            threading.Thread(target=lambda: (time.sleep(0.5), os._exit(0)), daemon=True).start()
            return self._json({"ok": True})
        if u.path != "/api/pull":
            return self._json({"ok": False, "error": "unknown endpoint"}, 404)
        try:
            return self._json(*run_pull("button"))
        except Exception as ex:   # report, never crash the server
            traceback.print_exc()
            return self._json({"ok": False, "error": f"{type(ex).__name__}: {ex}"}, 500)

    def _json(self, d, code=200):
        b = json.dumps(d, default=float).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(b)))
        self.end_headers()
        self.wfile.write(b)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--port", type=int, default=8820)
    ap.add_argument("--open", action="store_true", help="open the viewer in the browser (also when already running)")
    ap.add_argument("--no-auto", action="store_true", help="never auto-pull (Pull now only)")
    ap.add_argument("--test", default="", help="run the DOS on these scans and print a summary, e.g. 33,34,35")
    a = ap.parse_args(argv)
    if a.test:
        d = run_dos([int(x) for x in a.test.split(",")])
        print(json.dumps({k: d[k] for k in ("seconds", "scans", "obs", "counts", "checks")}, indent=1, default=float))
        return 0
    url = f"http://127.0.0.1:{a.port}/viewer.html"
    if sys.stdout is None or sys.stderr is None:          # pythonw (no console): log to a file instead
        f = open(LOGFILE, "a", encoding="utf-8", buffering=1)
        sys.stdout = sys.stdout or f
        sys.stderr = sys.stderr or f
    try:
        srv = http.server.ThreadingHTTPServer(("127.0.0.1", a.port), Handler)
    except OSError:                                      # already running: just show the page
        if a.open:
            import webbrowser
            webbrowser.open(url)
        print(f"[server] already running at {url}")
        return 0
    _load_settings()
    if not a.no_auto:
        threading.Thread(target=auto_loop, daemon=True).start()
    _log(f"server up at {url}; auto-pull {'ON' if STATE['auto'] and not a.no_auto else 'OFF'} every {STATE['every_s']} s")
    if a.open:
        import webbrowser
        threading.Timer(1.0, lambda: webbrowser.open(url)).start()
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
