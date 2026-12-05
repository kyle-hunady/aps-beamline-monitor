#!/usr/bin/env python
"""nrs_io.py -- read raw NRIXS scans (APS 3-ID and friends) into one dict, config-driven.

API (imported by ../live/; keep it stable):
    read_scan(path, cfg=None) -> dict(E_meV, counts, monitor, nfs_counts|None, meta)
        E_meV       float array, energy transfer in meV (after cfg energy scale/offset)
        counts      float array, inelastic (incoherent) APD counts
        monitor     float array or None (ionisation chamber I0, or ring current)
        nfs_counts  float array or None (forward APD = resolution function / energy-zero channel)
        meta        dict: format, path, sha256, channel names used, scan number, time, extra PVs ...
    list_channels(path, cfg=None) -> dict      every positioner/detector/column the file holds
    load_cfg(cfg) -> dict                     dict | path to .json | None (defaults)

Formats ("format" in cfg, or auto-detected):
    "mda"      EPICS synApps sscan files (XDR). Pure-Python reader below (no compiled deps), 1-D and nested
               N-D scans (an N-D scan returns the innermost 1-D scans concatenated only if cfg["mda_flatten"]
               is true; otherwise the outer scan). Extra PVs are returned in meta["extra_pvs"].
    "columns"  whitespace/comma ASCII, '#' comments -- covers PHOENIX-style data files (padd input) and
               beamline ASCII exports. Columns are 1-BASED (PHOENIX convention) ints, or header names.
    "hdf5"     needs h5py (optional); cfg gives dataset paths.

Channel mapping (cfg keys; every channel spec is either an int index or a name/regex string):
    {"format": "mda",
     "energy":  "positioner:1" | "HRM_E" | 1,      # MDA: positioner by 1-based index, PV name or description
     "counts":  "detector:D01" | "APD" | ...,     # MDA: detector by 'Dnn' number, PV name or description
     "monitor": "detector:D03" | null,
     "nfs":     "detector:D02" | null,
     "energy_unit": "meV" | "eV" | "keV" | "urad",  # 'urad' needs "urad_to_meV" (HRM angle scan)
     "energy_scale": 1.0, "energy_offset": 0.0,  # E_meV = (raw*unit_factor)*scale + offset
     "energy_from_peak": false,                  # true: shift E so the NFS (else counts) peak sits at 0
     "sort": true}
A name string matches (case-insensitive) the PV name, then the description, exactly first, then as a regex.
Default cfg (no mapping given) = PHOENIX-ish columns 1,2,3,4 = E, counts, monitor, nfs for ASCII, and
positioner 1 / detectors D01,D02,D03 = counts, nfs, monitor for MDA -- a GUESS: run `list_channels` on the
first real file and write the real mapping into a cfg json (see cfg_3id_template.json).

CLI
    python nrs_io.py FILE [--cfg cfg.json]       # list channels + a one-screen summary of the mapped scan
    python nrs_io.py --selftest                  # writes synthetic MDA/ASCII/HDF5 files, round-trips them
"""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import re
import struct
import sys
from pathlib import Path

import numpy as np

__all__ = ["read_scan", "list_channels", "load_cfg", "cfg_from_phoenix_spec", "read_mda", "write_mda", "DEFAULT_CFG"]

DEFAULT_CFG = {
    "format": None,                 # auto
    "energy": 1, "counts": 2, "monitor": 3, "nfs": 4,           # columns (1-based) for ASCII
    "mda_energy": "positioner:1", "mda_counts": "detector:D01", "mda_nfs": "detector:D02",
    "mda_monitor": "detector:D03",
    "energy_unit": "meV", "energy_scale": 1.0, "energy_offset": 0.0, "urad_to_meV": None,
    "energy_from_peak": False, "sort": True, "mda_flatten": False,
    "delimiter": None, "comment": "#",
    "hdf5": {"energy": None, "counts": None, "monitor": None, "nfs": None},
}
UNIT_TO_MEV = {"mev": 1.0, "ev": 1e3, "kev": 1e6}


# ----------------------------------------------------------------------------- config
def load_cfg(cfg=None) -> dict:
    out = json.loads(json.dumps(DEFAULT_CFG))
    if cfg is None:
        return out
    if isinstance(cfg, (str, Path)):
        cfg = json.loads(Path(cfg).read_text(encoding="utf-8"))
    for k, v in cfg.items():
        if k.startswith("_"):
            continue
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k].update(v)
        else:
            out[k] = v
    # one mapping for all formats: plain keys override the mda_* defaults when the file is MDA
    for ch in ("energy", "counts", "monitor", "nfs"):
        if ch in cfg and ("mda_" + ch) not in cfg:
            out["mda_" + ch] = cfg[ch]
    return out


def _open_bytes(path: Path) -> bytes:
    raw = path.read_bytes()
    return gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw


def detect_format(path: Path, raw: bytes | None = None) -> str:
    s = path.name.lower().removesuffix(".gz")
    if s.endswith(".mda"):
        return "mda"
    if s.endswith((".h5", ".hdf5", ".hdf", ".nxs")):
        return "hdf5"
    raw = raw if raw is not None else _open_bytes(path)
    if raw[:8] == b"\x89HDF\r\n\x1a\n":
        return "hdf5"
    try:
        v = struct.unpack(">f", raw[:4])[0]
        if 1.0 < v < 2.0 and b"\x00" in raw[:64]:           # MDA version 1.3 / 1.4 float header
            return "mda"
    except struct.error:
        pass
    return "columns"


# ----------------------------------------------------------------------------- MDA (XDR) reader
class _XDR:
    def __init__(self, b: bytes, pos: int = 0):
        self.b, self.p = b, pos

    def i(self) -> int:
        v = struct.unpack_from(">i", self.b, self.p)[0]; self.p += 4; return v

    def f(self) -> float:
        v = struct.unpack_from(">f", self.b, self.p)[0]; self.p += 4; return v

    def d(self) -> float:
        v = struct.unpack_from(">d", self.b, self.p)[0]; self.p += 8; return v

    def arr(self, fmt: str, n: int) -> np.ndarray:
        dt = {"f": ">f4", "d": ">f8", "i": ">i4"}[fmt]
        sz = np.dtype(dt).itemsize * n
        a = np.frombuffer(self.b, dtype=dt, count=n, offset=self.p).astype(float); self.p += sz
        return a

    def raw_string(self) -> str:                               # XDR string: len + bytes padded to 4
        n = self.i()
        s = self.b[self.p:self.p + n].decode("latin-1"); self.p += (n + 3) // 4 * 4
        return s

    def s(self) -> str:                                        # MDA counted string: len, then XDR string
        n = self.i()
        return self.raw_string() if n else ""


def _mda_scan(x: _XDR, flatten_cb=None) -> dict:
    rank = x.i(); npts = x.i(); cpt = x.i()
    sub = [x.i() for _ in range(npts)] if rank > 1 else []
    name = x.s(); time = x.s()
    n_pos, n_det, n_trg = x.i(), x.i(), x.i()
    pos = []
    for _ in range(n_pos):
        pos.append(dict(number=x.i(), name=x.s(), desc=x.s(), step_mode=x.s(), unit=x.s(),
                        readback_name=x.s(), readback_desc=x.s(), readback_unit=x.s()))
    det = []
    for _ in range(n_det):
        det.append(dict(number=x.i(), name=x.s(), desc=x.s(), unit=x.s()))
    trg = []
    for _ in range(n_trg):
        trg.append(dict(number=x.i(), name=x.s(), command=x.f()))
    for p in pos:
        p["data"] = x.arr("d", npts)[:cpt]
    for d in det:
        d["data"] = x.arr("f", npts)[:cpt]
    sc = dict(rank=rank, npts=npts, curr_pt=cpt, name=name, time=time,
              positioners=pos, detectors=det, triggers=trg, sub=[])
    for off in sub[:cpt]:
        if off > 0:
            sc["sub"].append(_mda_scan(_XDR(x.b, off)))
    return sc


def _mda_extra(x: _XDR) -> dict:
    out = {}
    n = x.i()
    for _ in range(n):
        name = x.s(); desc = x.s(); typ = x.i()
        if typ == 0:                                           # DBR_STRING
            val, unit = x.s(), ""
        else:
            cnt = x.i(); unit = x.s()
            if typ in (32, 1, 29):                             # CTRL_CHAR / SHORT
                if typ == 32:
                    val = x.raw_string()
                else:
                    val = [x.i() for _ in range(cnt)]
            elif typ in (5, 33):                               # LONG
                val = [x.i() for _ in range(cnt)]
            elif typ in (2, 30):                               # FLOAT
                val = [x.f() for _ in range(cnt)]
            elif typ in (6, 34):                               # DOUBLE
                val = [x.d() for _ in range(cnt)]
            else:                                              # unknown type: stop, keep what we have
                out["_unparsed_from"] = name
                break
            if isinstance(val, list) and len(val) == 1:
                val = val[0]
        out[name] = {"desc": desc, "value": val, "unit": unit}
    return out


def read_mda(path) -> dict:
    """Full MDA file -> dict(version, scan_number, rank, dims, scan (nested), extra_pvs)."""
    b = _open_bytes(Path(path))
    x = _XDR(b)
    ver = x.f(); num = x.i(); rank = x.i(); dims = [x.i() for _ in range(rank)]
    regular = x.i(); p_extra = x.i()
    scan = _mda_scan(x)
    extra = {}
    if p_extra > 0:
        try:
            extra = _mda_extra(_XDR(b, p_extra))
        except (struct.error, ValueError) as e:            # extra PVs are optional; never kill the scan
            extra = {"_error": repr(e)}
    return dict(version=round(ver, 3), scan_number=num, rank=rank, dims=dims, regular=regular,
                scan=scan, extra_pvs=extra)


# ----------------------------------------------------------------------------- MDA writer (selftest + synthetic data)
class _W:
    def __init__(self):
        self.b = io.BytesIO()

    def i(self, v): self.b.write(struct.pack(">i", int(v)))
    def f(self, v): self.b.write(struct.pack(">f", float(v)))

    def s(self, v: str):
        v = v or ""
        e = v.encode("latin-1")
        self.i(len(e))
        if e:
            self.i(len(e)); self.b.write(e + b"\x00" * ((4 - len(e) % 4) % 4))


def write_mda(path, positioners, detectors, scan_number=1, name="3idb:scan1", time="DEC 03, 2026 12:00:00",
              extra=None):
    """1-D MDA writer. positioners/detectors = list of dict(name, desc, unit, data[, number])."""
    npts = len(positioners[0]["data"])
    w = _W()
    w.f(1.4); w.i(scan_number); w.i(1); w.i(npts); w.i(1)
    p_extra_at = w.b.tell(); w.i(0)
    w.i(1); w.i(npts); w.i(npts); w.s(name); w.s(time)
    w.i(len(positioners)); w.i(len(detectors)); w.i(0)
    for k, p in enumerate(positioners):
        w.i(p.get("number", k)); w.s(p["name"]); w.s(p.get("desc", "")); w.s("TABLE"); w.s(p.get("unit", ""))
        w.s(p.get("readback_name", "")); w.s(""); w.s(p.get("unit", ""))
    for k, d in enumerate(detectors):
        w.i(d.get("number", k)); w.s(d["name"]); w.s(d.get("desc", "")); w.s(d.get("unit", ""))
    for p in positioners:
        w.b.write(np.asarray(p["data"], ">f8").tobytes())
    for d in detectors:
        w.b.write(np.asarray(d["data"], ">f4").tobytes())
    if extra:
        off = w.b.tell(); w.i(len(extra))
        for k, (val, desc, unit) in extra.items():
            w.s(k); w.s(desc)
            if isinstance(val, str):
                w.i(0); w.s(val)
            else:
                w.i(34); w.i(1); w.s(unit); w.b.write(struct.pack(">d", float(val)))
        buf = bytearray(w.b.getvalue()); struct.pack_into(">i", buf, p_extra_at, off)
        data = bytes(buf)
    else:
        data = w.b.getvalue()
    Path(path).write_bytes(data)


def _mda_pick(items: list, spec, kind: str):
    """Resolve a channel spec against MDA positioners or detectors. Returns (item, label) or (None, None)."""
    if spec is None:
        return None, None
    if isinstance(spec, str) and spec.startswith("phx:"):     # resolved by the caller (needs both lists)
        return None, None
    if isinstance(spec, int):
        k = spec - 1
        return (items[k], f"{kind}[{spec}]") if 0 <= k < len(items) else (None, None)
    s = str(spec)
    m = re.fullmatch(r"(positioner|detector):(.+)", s)
    if m:
        if m.group(1)[0] != kind[0]:
            return None, None
        s = m.group(2)
        m2 = re.fullmatch(r"[Dd](\d+)", s)
        if m2 and kind == "detector":                       # synApps D01..D70 -> detector number
            num = int(m2.group(1))
            for it in items:
                if it["number"] + 1 == num or it["number"] == num and num == 0:
                    return it, f"D{num:02d} {it['name']}"
            return None, None
        if s.isdigit():
            return _mda_pick(items, int(s), kind)
    for key in ("name", "desc", "readback_name"):          # exact first
        for it in items:
            if it.get(key) and it[key].lower() == s.lower():
                return it, it["name"]
    rx = re.compile(s, re.I)
    for key in ("name", "desc", "readback_name"):
        for it in items:
            if it.get(key) and rx.search(it[key]):
                return it, it["name"]
    return None, None


def _phx_col(sc: dict, spec):
    """PHOENIX 'APSmda' column number: 1..np = positioners, np+1.. = detectors (NO index column).
    NB the mda2ascii .hdr 'Column Descriptions' number is this +1 (it counts its Index column first)."""
    if not (isinstance(spec, str) and spec.startswith("phx:")):
        return None, None
    n = int(spec[4:]) - 1
    allc = sc["positioners"] + sc["detectors"]
    if not 0 <= n < len(allc):
        return None, None
    it = allc[n]
    return it, f"phx col {n + 1} = {it['name'] or it.get('readback_name')}"


def cfg_from_phoenix_spec(spec: str, base: dict | None = None) -> dict:
    """PHOENIX in_padd column string, e.g. 'a2 A3 D11 t14 T16 N7 X5' -> nrs_io cfg (APSmda numbering).
    Letters (padd 3.0.2 protocol): a/A = 1st/2nd HRM crystal angle, t/T = 1st/2nd crystal temperature,
    D = detector signal, N = normalisation (I0), X = timer. Energy here = the HR Energy positioner (keV setpoint);
    padd instead builds E from the two crystal angles + temperatures (see api-phoenix.md)."""
    c = dict(base or {})
    roles = {"D": "counts", "N": "monitor"}
    for tok in spec.split():
        m = re.fullmatch(r"([A-Za-z])(\d+)", tok)
        if m and m.group(1) in roles:
            c[roles[m.group(1)]] = f"phx:{m.group(2)}"
        elif m:
            c.setdefault("_phoenix_extra", {})[m.group(1)] = int(m.group(2))
    c.setdefault("energy", "positioner:1"); c.setdefault("energy_unit", "keV")
    return c


def _innermost(sc: dict) -> list:
    if not sc["sub"]:
        return [sc]
    out = []
    for s in sc["sub"]:
        out += _innermost(s)
    return out


def _read_mda_mapped(path: Path, c: dict):
    m = read_mda(path)
    scans = _innermost(m["scan"]) if c.get("mda_flatten") else [m["scan"]]
    cols = {"energy": [], "counts": [], "monitor": [], "nfs": []}
    used = {}
    for sc in scans:
        pe, le = _phx_col(sc, c["mda_energy"])
        if pe is None:
            pe, le = _mda_pick(sc["positioners"], c["mda_energy"], "positioner")
        if pe is None:                                      # energy may be recorded as a detector (readback)
            pe, le = _mda_pick(sc["detectors"], c["mda_energy"], "detector")
        if pe is None:
            raise KeyError(f"{path.name}: energy channel {c['mda_energy']!r} not found; "
                           f"run `python nrs_io.py {path}` to list channels")
        cols["energy"].append(pe["data"]); used["energy"] = le
        for ch in ("counts", "monitor", "nfs"):
            it, lab = _phx_col(sc, c["mda_" + ch])
            if it is None:
                it, lab = _mda_pick(sc["detectors"], c["mda_" + ch], "detector")
            if it is None and ch == "counts":
                raise KeyError(f"{path.name}: counts channel {c['mda_counts']!r} not found")
            cols[ch].append(None if it is None else it["data"]); used[ch] = lab
    cat = {k: (None if any(v is None for v in vs) else np.concatenate(vs)) for k, vs in cols.items()}
    meta = dict(scan_number=m["scan_number"], mda_version=m["version"], rank=m["rank"], dims=m["dims"],
                scan_name=m["scan"]["name"], time=m["scan"]["time"], channels=used,
                extra_pvs={k: v["value"] for k, v in m["extra_pvs"].items() if not k.startswith("_")},
                n_points_recorded=int(m["scan"]["curr_pt"]))
    return cat, meta


# ----------------------------------------------------------------------------- ASCII columns
def _read_columns(path: Path, c: dict):
    txt = _open_bytes(path).decode("latin-1")
    header, rows = [], []
    com = c.get("comment") or "#"
    for ln in txt.splitlines():
        t = ln.strip()
        if not t:
            continue
        if t.startswith(com) or t.startswith("!") or t.startswith("%"):
            header.append(t.lstrip(com + "!% ").strip()); continue
        parts = re.split(c["delimiter"], t) if c.get("delimiter") else re.split(r"[\s,;]+", t)
        try:
            rows.append([float(p) for p in parts if p != ""])
        except ValueError:
            if not rows:                                    # an uncommented header line
                header.append(t); continue
            raise
    if not rows:
        raise ValueError(f"{path.name}: no numeric rows")
    n = min(len(r) for r in rows)
    a = np.array([r[:n] for r in rows])
    names = []
    for h in reversed(header):                              # last header line with n tokens = column names
        toks = re.split(r"[\s,;]+", h.strip())
        if len(toks) == n:
            names = toks; break

    def col(spec):
        if spec is None:
            return None, None
        if isinstance(spec, int) or (isinstance(spec, str) and spec.isdigit()):
            k = int(spec) - 1
            return (a[:, k], f"col{k + 1}") if 0 <= k < n else (None, None)
        for k, nm in enumerate(names):
            if nm.lower() == str(spec).lower():
                return a[:, k], nm
        rx = re.compile(str(spec), re.I)
        for k, nm in enumerate(names):
            if rx.search(nm):
                return a[:, k], nm
        return None, None

    out, used = {}, {}
    for ch in ("energy", "counts", "monitor", "nfs"):
        out[ch], used[ch] = col(c.get(ch))
    if out["energy"] is None or out["counts"] is None:
        raise KeyError(f"{path.name}: energy/counts columns {c.get('energy')!r}/{c.get('counts')!r} not found "
                       f"(n_cols={n}, names={names})")
    return out, dict(channels=used, n_columns=n, column_names=names, header=header[:20])


# ----------------------------------------------------------------------------- HDF5 (optional)
def _read_hdf5(path: Path, c: dict):
    try:
        import h5py  # noqa: PLC0415
    except ImportError as e:
        raise ImportError("HDF5 scan needs h5py (conda install --override-channels -c defaults h5py)") from e
    h = c.get("hdf5") or {}
    out, used = {}, {}
    with h5py.File(path, "r") as f:
        for ch in ("energy", "counts", "monitor", "nfs"):
            p = h.get(ch)
            out[ch] = np.asarray(f[p][()], float).ravel() if p and p in f else None
            used[ch] = p if out[ch] is not None else None
    if out["energy"] is None or out["counts"] is None:
        raise KeyError(f"{path.name}: set cfg['hdf5']['energy'/'counts'] dataset paths (see list_channels)")
    return out, dict(channels=used)


# ----------------------------------------------------------------------------- public API
def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _peak_center(E, y, half_width=None):
    """centroid of the strongest peak (top 3 points' neighbourhood); robust to a flat background."""
    y = np.asarray(y, float); k = int(np.argmax(y))
    hw = half_width or max(3, int(0.02 * len(y)))
    s = slice(max(0, k - hw), min(len(y), k + hw + 1))
    w = np.clip(y[s] - np.median(y), 0, None)
    return float(np.sum(E[s] * w) / np.sum(w)) if w.sum() > 0 else float(E[k])


def read_scan(path, cfg=None) -> dict:
    """Read one raw NRIXS scan -> dict(E_meV, counts, monitor, nfs_counts|None, meta). See module doc."""
    path = Path(path)
    c = load_cfg(cfg)
    fmt = c.get("format") or detect_format(path)
    if fmt == "mda":
        d, meta = _read_mda_mapped(path, c)
    elif fmt == "hdf5":
        d, meta = _read_hdf5(path, c)
    elif fmt in ("columns", "ascii", "phoenix"):
        d, meta = _read_columns(path, c)
    else:
        raise ValueError(f"unknown format {fmt!r}")
    unit = str(c.get("energy_unit", "meV")).lower()
    if unit in ("urad", "µrad", "microrad"):
        if not c.get("urad_to_meV"):
            raise ValueError("energy_unit 'urad' needs cfg['urad_to_meV'] (HRM calibration, meV per µrad)")
        fac = float(c["urad_to_meV"])
    else:
        fac = UNIT_TO_MEV[unit]
    E = np.asarray(d["energy"], float) * fac * float(c.get("energy_scale", 1.0)) + float(c.get("energy_offset", 0.0))
    counts = np.asarray(d["counts"], float)
    mon = None if d.get("monitor") is None else np.asarray(d["monitor"], float)
    nfs = None if d.get("nfs") is None else np.asarray(d["nfs"], float)
    shift = 0.0
    if c.get("energy_from_peak"):
        ref = nfs if nfs is not None and nfs.sum() > 0 else counts
        shift = -_peak_center(E, ref); E = E + shift
    if c.get("sort", True):
        o = np.argsort(E, kind="stable")
        E, counts = E[o], counts[o]
        mon = None if mon is None else mon[o]
        nfs = None if nfs is None else nfs[o]
    meta.update(format=fmt, path=str(path), sha256=_sha256(path), n_points=int(E.size),
                energy_unit_in=c.get("energy_unit"), energy_scale=c.get("energy_scale"),
                energy_offset=c.get("energy_offset"), peak_shift_applied_meV=shift)
    return dict(E_meV=E, counts=counts, monitor=mon, nfs_counts=nfs, meta=meta)


def list_channels(path, cfg=None) -> dict:
    """Everything the file holds, so a channel mapping can be written for the first real 3-ID file."""
    path = Path(path)
    c = load_cfg(cfg)
    fmt = c.get("format") or detect_format(path)
    if fmt == "mda":
        m = read_mda(path)
        sc = m["scan"]

        def summ(a):
            return dict(n=len(a), min=float(np.min(a)) if len(a) else None, max=float(np.max(a)) if len(a) else None,
                        sum=float(np.sum(a)))
        return dict(format="mda", version=m["version"], scan_number=m["scan_number"], rank=m["rank"], dims=m["dims"],
                    time=sc["time"], scan_name=sc["name"],
                    positioners=[dict(index=k + 1, name=p["name"], desc=p["desc"], unit=p["unit"],
                                      readback=p["readback_name"], **summ(p["data"]))
                                 for k, p in enumerate(sc["positioners"])],
                    detectors=[dict(D=f"D{d['number'] + 1:02d}", name=d["name"], desc=d["desc"], unit=d["unit"],
                                    **summ(d["data"])) for d in sc["detectors"]],
                    extra_pvs={k: v for k, v in m["extra_pvs"].items()})
    if fmt == "hdf5":
        import h5py  # noqa: PLC0415
        out = []
        with h5py.File(path, "r") as f:
            f.visititems(lambda n, o: out.append(dict(path=n, shape=list(o.shape), dtype=str(o.dtype)))
                         if isinstance(o, h5py.Dataset) else None)
        return dict(format="hdf5", datasets=out)
    _, meta = _read_columns(path, {**c, "energy": 1, "counts": 1})
    return dict(format="columns", n_columns=meta["n_columns"], column_names=meta["column_names"],
                header=meta["header"])


# ----------------------------------------------------------------------------- selftest
def _synthetic(n=241, seed=0):
    rng = np.random.default_rng(seed)
    E = np.linspace(-30, 30, n)
    el = 5e4 * np.exp(-0.5 * (E / 0.47) ** 2)               # ~1.1 meV FWHM elastic line
    ph = 300 * np.exp(-0.5 * ((E - 8) / 3) ** 2) + 120 * np.exp(-0.5 * ((E + 8) / 3) ** 2)
    mon = 1e6 * (1 + 0.01 * rng.standard_normal(n))
    cnt = rng.poisson(el + ph + 2).astype(float)
    nfs = rng.poisson(2e4 * np.exp(-0.5 * ((E - 0.0) / 0.47) ** 2)).astype(float)
    return E, cnt, mon, nfs


def selftest() -> int:
    import tempfile
    fails = []
    E, cnt, mon, nfs = _synthetic()
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        # 1. MDA, energy in eV around 0 (relative), detectors in a scrambled order, matched by description
        p = td / "3idb_0001.mda"
        write_mda(p, [dict(name="3idb:HRM:E", desc="HRM energy", unit="eV", data=E / 1e3)],
                  [dict(name="3idb:scaler1.S2", desc="I0 ion chamber", data=mon, number=0),
                   dict(name="3idb:scaler1.S3", desc="APD inelastic", data=cnt, number=1),
                   dict(name="3idb:scaler1.S4", desc="NFS forward APD", data=nfs, number=2)],
                  extra={"3idb:T_sample": (296.0, "sample T", "K"), "3idb:note": ("EuCu2Ge2 DAC", "comment", "")})
        cfg = {"energy": "positioner:1", "energy_unit": "eV", "counts": "APD inelastic",
               "monitor": "detector:D01", "nfs": "NFS"}
        r = read_scan(p, cfg)
        if not np.allclose(r["E_meV"], E, atol=1e-6): fails.append("mda energy")
        if not np.array_equal(r["counts"], cnt.astype(np.float32).astype(float)): fails.append("mda counts")
        if not np.allclose(r["monitor"], mon, rtol=1e-6): fails.append("mda monitor")
        if not np.allclose(r["nfs_counts"], nfs): fails.append("mda nfs")
        if abs(r["meta"]["extra_pvs"].get("3idb:T_sample", 0) - 296) > 1e-9: fails.append("mda extra pv")
        lc = list_channels(p)
        if [d["D"] for d in lc["detectors"]] != ["D01", "D02", "D03"]: fails.append("list_channels D numbers")
        # gzip transparency
        pg = td / "3idb_0001.mda.gz"; pg.write_bytes(gzip.compress(p.read_bytes()))
        if not np.array_equal(read_scan(pg, cfg)["counts"], r["counts"]): fails.append("gzip")
        # energy_from_peak recentres on the NFS line
        E2 = E + 0.37
        write_mda(p, [dict(name="E", unit="meV", data=E2)],
                  [dict(name="APD", data=cnt), dict(name="NFS", data=nfs), dict(name="I0", data=mon)])
        r2 = read_scan(p, {"energy_from_peak": True})
        if abs(r2["meta"]["peak_shift_applied_meV"] + 0.37) > 0.05: fails.append(
            f"peak recentre {r2['meta']['peak_shift_applied_meV']:.3f}")
        # 2. PHOENIX-style ASCII, header names, reversed order (sort must fix it), 1-based columns
        pa = td / "eu_scan.dat"
        with pa.open("w") as fh:
            fh.write("# 151Eu NRIXS synthetic\n# E_meV APD NFS I0\n")
            for k in range(len(E) - 1, -1, -1):
                fh.write(f"{E[k]:.4f} {cnt[k]:.0f} {nfs[k]:.0f} {mon[k]:.3f}\n")
        ra = read_scan(pa, {"energy": 1, "counts": "APD", "nfs": 3, "monitor": "I0"})
        if not (np.allclose(ra["E_meV"], np.round(E, 4)) and np.array_equal(ra["counts"], cnt)): fails.append("ascii")
        if ra["meta"]["column_names"] != ["E_meV", "APD", "NFS", "I0"]: fails.append("ascii names")
        rb = read_scan(pa)                                   # defaults: 1,2,3,4 -> E, counts, monitor(=NFS here)
        if rb["monitor"] is None: fails.append("ascii default cfg")
        # 3. urad HRM angle scan
        pu = td / "ang.txt"; np.savetxt(pu, np.c_[E / 0.5, cnt])
        ru = read_scan(pu, {"energy_unit": "urad", "urad_to_meV": 0.5, "monitor": None, "nfs": None})
        if not np.allclose(ru["E_meV"], E, atol=1e-6) or ru["nfs_counts"] is not None: fails.append("urad")
        # 4. missing channel gives a helpful error
        try:
            read_scan(p, {"counts": "nonexistent_channel_xyz"}); fails.append("missing channel not raised")
        except KeyError:
            pass
        # 5. HDF5 if h5py is present
        try:
            import h5py  # noqa: PLC0415
            ph = td / "s.h5"
            with h5py.File(ph, "w") as f:
                f["entry/E"] = E; f["entry/apd"] = cnt; f["entry/nfs"] = nfs
            rh = read_scan(ph, {"hdf5": {"energy": "entry/E", "counts": "entry/apd", "nfs": "entry/nfs"}})
            if not np.array_equal(rh["counts"], cnt): fails.append("hdf5")
            h5 = "h5py OK"
        except ImportError:
            h5 = "h5py absent (HDF5 path untested)"
    print(f"nrs_io selftest: {'PASS' if not fails else 'FAIL ' + ', '.join(fails)}  ({h5})")
    return 1 if fails else 0


def main(argv=None) -> int:
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("file", nargs="?")
    ap.add_argument("--cfg")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--csv", help="write every positioner + detector column of a 1-D MDA scan to this CSV and exit")
    a = ap.parse_args(argv)
    if a.selftest:
        return selftest()
    if not a.file:
        ap.error("FILE or --selftest")
    if a.csv:
        d = read_mda(a.file)
        s = d["scan"]
        n = s["curr_pt"]                                   # points actually acquired (a live scan is partial)
        cols = [(p["name"] or p.get("readback_name") or f"P{p['number']}", p.get("desc", ""), p["data"])
                for p in s["positioners"]] + [(q["name"], q.get("desc", ""), q["data"]) for q in s["detectors"]]
        with open(a.csv, "w", encoding="utf-8", newline="") as f:
            f.write(f"# {Path(a.file).name}  {s['name']}  {s['time']}  {n}/{s['npts']} pts  rank {d['rank']}\n")
            f.write(",".join(f'"{(c[0] + " " + c[1]).strip()}"' for c in cols) + "\n")
            for i in range(n):
                f.write(",".join(repr(float(np.asarray(c[2])[i])) if len(c[2]) > i else "" for c in cols) + "\n")
        print(f"wrote {a.csv}: {n} rows x {len(cols)} columns")
        return 0
    print(json.dumps(list_channels(a.file, a.cfg), indent=1, default=str)[:6000])
    try:
        r = read_scan(a.file, a.cfg)
        E, cn = r["E_meV"], r["counts"]
        print(f"\nmapped: {r['meta']['channels']}\n n={E.size}  E {E.min():.2f}..{E.max():.2f} meV  "
              f"step {np.median(np.diff(E)):.3f}  counts sum {cn.sum():.0f} max {cn.max():.0f} at {E[cn.argmax()]:.2f} meV"
              + ("" if r["nfs_counts"] is None else f"  NFS peak at {_peak_center(E, r['nfs_counts']):.3f} meV"))
    except (KeyError, ValueError) as e:
        print(f"\n(no mapping yet: {e})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
