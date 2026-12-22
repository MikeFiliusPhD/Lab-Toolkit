#!/usr/bin/env python3
"""
mstool_server.py - run the Lab Toolkit from a browser.

Runs on any machine with Python - your own laptop, or one shared pc that the rest of the
lab opens in a browser. Raw .lcd and .wiff files are read directly; ProteoWizard and R
are not needed. msconvert, if it happens to be installed, is only used for a raw file the
built-in reader refuses.

    python mstool_server.py                  # http://0.0.0.0:8800
    python mstool_server.py --port 9000 --token lcms2026

Standard library only, so there is nothing to pip install beyond what lcms_fig.py
already needs (numpy, scipy, matplotlib; lxml only for mzML input).
"""

from __future__ import annotations   # keeps list[...] hints working on Python 3.8
import argparse
import io
import json
import os
import re
import shutil
import socket
import subprocess
import sys
import threading
import time
import traceback
import uuid
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import urlparse, parse_qs

# The version lives in the VERSION file, which is also what the updater compares with GitHub.
try:
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "VERSION"), encoding="utf-8") as _vf:
        VERSION = _vf.read().strip()
except OSError:
    VERSION = "unknown"
SERVER = None   # the running server, so the Quit button can stop it
RESTART = False # set by the updater: start again (new code) once the server has stopped
UPDATE_CACHE = {"t": 0, "result": None}
import updater as UPD

# Files of the Structure tab (Mol* viewer), served from ./structure/
STRUCTURE_FILES = {"lab-structure.js": "text/javascript; charset=utf-8",
                   "molstar.css": "text/css; charset=utf-8",
                   "LICENSE-molstar.txt": "text/plain; charset=utf-8"}


def fetch_structure(kind, ident):
    """Return (mmCIF text, display name) for a PDB ID ('pdb') or a UniProt accession ('af')."""
    import urllib.request
    import urllib.error

    def get(url, timeout=40):
        req = urllib.request.Request(url, headers={"User-Agent": "LabToolkit/" + VERSION})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except urllib.error.HTTPError as e:
            if e.code in (404, 410, 422):
                raise LookupError("not found (%s answered %d)" % (urlparse(url).netloc, e.code))
            raise
    if kind == "pdb":
        if not re.fullmatch(r"[0-9][A-Za-z0-9]{3}", ident):
            raise ValueError("A PDB ID has 4 characters, e.g. 3MZW")
        try:
            data = get("https://files.rcsb.org/download/%s.cif" % ident.upper())
        except LookupError:
            raise LookupError("RCSB PDB has no entry %s" % ident.upper())
        return data.decode("utf-8", "replace"), ident.upper()
    if kind == "af":
        acc = ident.upper()
        if not re.fullmatch(r"[A-Z0-9]{6,10}", acc):
            raise ValueError("Give a UniProt accession, e.g. P04626")
        try:
            meta = json.loads(get("https://alphafold.ebi.ac.uk/api/prediction/%s" % acc))
        except LookupError:
            raise LookupError("AlphaFold DB has no model for %s" % acc)
        url = (meta[0] if meta else {}).get("cifUrl", "")
        if not url.startswith("https://alphafold.ebi.ac.uk/"):
            raise LookupError("AlphaFold DB has no model for %s" % acc)
        return get(url).decode("utf-8", "replace"), "AF-" + acc
    raise ValueError("unknown source")


sys.dont_write_bytecode = True          # never run a stale .pyc of lcms_fig.py
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import lcms_fig as L  # noqa: E402
import raw_reader as RR  # noqa: E402
import pampa as PA  # noqa: E402
import kinetics as KIN
import xic as XIC
import formula as FORMULA
import resolution as RESOLUTION
import charge as CHARGE
import cdxml as CDXML  # noqa: E402
import bli as BLI  # noqa: E402
import gpc as GPC  # noqa: E402
import doseresp as DR  # noqa: E402

RAW_EXT = (".lcd", ".wiff", ".wiff2", ".raw", ".wiff.scan", ".timeseries.data")
UV_EXT = (".txt", ".csv")
SESSION_TTL = 12 * 3600
MAX_UPLOAD = 2 * 1024 ** 3


# ----------------------------------------------------------------------------- tools
def find_msconvert():
    for p in (os.environ.get("MSCONVERT"), shutil.which("msconvert")):
        if p and os.path.exists(p):
            return p
    roots = [os.path.expandvars(r) for r in (
        r"%LOCALAPPDATA%\Programs\ProteoWizard", r"%LOCALAPPDATA%\Apps",
        r"%ProgramFiles%\ProteoWizard", r"%ProgramFiles(x86)%\ProteoWizard",
        r"%LOCALAPPDATA%\Programs", r"C:\ProteoWizard")]
    for root in roots:
        if not root or "%" in root or not os.path.isdir(root):
            continue
        for dirpath, _dirs, files in os.walk(root):
            if "msconvert.exe" in files:
                return os.path.join(dirpath, "msconvert.exe")
    return None


def find_rscript():
    p = shutil.which("Rscript") or shutil.which("Rscript.exe")
    if p:
        return p
    root = os.path.expandvars(r"%ProgramFiles%\R")
    if os.path.isdir(root):
        for d in sorted(os.listdir(root), reverse=True):
            cand = os.path.join(root, d, "bin", "Rscript.exe")
            if os.path.exists(cand):
                return cand
    return None


MSCONVERT = find_msconvert()
RSCRIPT = find_rscript()


# ----------------------------------------------------------------------------- sessions
class Session:
    def __init__(self, root):
        self.id = uuid.uuid4().hex[:12]
        self.dir = os.path.join(root, self.id)
        os.makedirs(self.dir, exist_ok=True)
        self.out = os.path.join(self.dir, "figures")
        self.cres = {}                # Compound: file -> its latest results, so one sample can be
                                      # redone (or left locked) without wiping the others
        self.touched = time.time()
        self.scan_cache = {}          # name -> (mtime, size, entry); a scan re-reads only new files
        self.kin_cache = {}           # (kept for the remove endpoint; the Kinetics tab uses xic_cache)
        self.kin_out = os.path.join(self.dir, "kin_out")
        self.log = []
        self.lock = threading.Lock()
        # Read by /api/log while a render holds the lock, so the UI can show how far
        # along a batch is instead of a spinner that says nothing for two minutes.
        self.progress = None          # {"done": n, "total": N, "now": name} or None
        self.hidden = set()           # samples of a multi-sample .wiff the user removed
        self.xic_out = os.path.join(self.dir, "xic_out")
        self.xic_cache = {}           # extracted ion traces, keyed on file identity + ion windows
        self.noted = set()            # one-off notes already written to the log
        self.bli_in = os.path.join(self.dir, "bli_in")     # one subfolder per Octet experiment
        self.bli_out = os.path.join(self.dir, "bli_out")
        self.bli_exps = []            # last scan, with the server-side folder paths
        self.gpc_in = os.path.join(self.dir, "gpc_in")     # WinGPC exports and calibration files
        self.gpc_out = os.path.join(self.dir, "gpc_out")
        self.dr_out = os.path.join(self.dir, "dr_out")     # Dose-response figures (data is pasted, not uploaded)
        self.gpc_cache = {}           # file -> (mtime, size, ref, Run)

    def say(self, msg):
        self.log.append(msg)
        print(f"[{self.id}] {msg}", flush=True)


SESSIONS: dict[str, Session] = {}
SESSIONS_LOCK = threading.Lock()


def get_session(sid, root, create=False):
    with SESSIONS_LOCK:
        for k, s in list(SESSIONS.items()):
            if time.time() - s.touched > SESSION_TTL:
                shutil.rmtree(s.dir, ignore_errors=True)
                SESSIONS.pop(k, None)
        s = SESSIONS.get(sid)
        if s is None and create:
            s = Session(root)
            SESSIONS[s.id] = s
        if s:
            s.touched = time.time()
        return s


def sweep_old_sessions(root):
    """Delete session folders left behind by earlier runs of the server.

    get_session() expires sessions on a TTL, but only ones it still has in memory.
    A restart empties that dict and every folder already on disk becomes invisible
    to it - permanently. Testing this tool accumulated 17 GB that way, and a lab
    machine taking 350 MB QTOF runs would do the same within weeks, silently, until
    something else failed for want of space.

    Age is taken from the folder's own mtime, so a session the running server is
    still using is far too young to be touched.
    """
    freed = n = 0
    try:
        entries = os.listdir(root)
    except OSError:
        return
    for f in entries:
        d = os.path.join(root, f)
        if not os.path.isdir(d):
            continue
        try:
            if time.time() - os.stat(d).st_mtime <= SESSION_TTL:
                continue
            for dp, _, fs in os.walk(d):
                for x in fs:
                    try:
                        freed += os.path.getsize(os.path.join(dp, x))
                    except OSError:
                        pass
            shutil.rmtree(d, ignore_errors=True)
            n += 1
        except OSError:
            pass
    if n:
        print(f"  cleaned up {n} old upload folder(s), {freed / 1e9:.1f} GB")


# ----------------------------------------------------------------------------- work
def run(cmd, cwd=None, timeout=1800):
    p = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    return p.returncode, (p.stdout or "") + (p.stderr or "")


def convert_session(s: Session):
    """Raw files are read directly (raw_reader), so normally there is nothing to do here.

    Only a raw file the reader REFUSES - an acquisition mode it has not been verified on -
    is handed to msconvert, and only if msconvert happens to be installed on this machine.
    Its mzML then takes the raw file's place in the list automatically."""
    made = []
    for f in sorted(os.listdir(s.dir)):
        low = f.lower()
        if not low.endswith(RR.RAW_EXTENSIONS):
            continue
        path = os.path.join(s.dir, f)
        if low.endswith(".wiff") and not RR.scan_file_for(path):
            s.say(f"! {f} was uploaded without its .wiff.scan - the spectra live in that file. "
                  f"Upload both together.")
            continue
        try:
            names = RR.list_samples(path)
            if len(names) > 1:
                s.say(f"{f}: {len(names)} samples ({', '.join(names)})")
            continue
        except Exception as e:
            reason = str(e)
        if os.path.exists(os.path.join(s.dir, os.path.splitext(f)[0] + ".mzML")):
            continue
        if not MSCONVERT:
            s.say(f"! {f} cannot be read directly: {reason}. Convert it with msconvert on a "
                  f"pc that has ProteoWizard and drop the .mzML in instead.")
            continue
        s.say(f"{f} cannot be read directly ({reason}); converting it with msconvert ...")
        rc, out = run([MSCONVERT, path, "--mzML", "--64", "--zlib", "-o", s.dir])
        if rc != 0:
            s.say(f"! msconvert failed on {f}: {out.strip().splitlines()[-1] if out.strip() else rc}")
        else:
            made.append(f)
    return made


def _uv_signature(path):
    """Identity of whatever UV file currently pairs with this mzML, or None."""
    try:
        uv = L.find_uv_file({"file": path})
    except Exception:
        return None
    if not uv or not os.path.exists(uv):
        return None
    st_ = os.stat(uv)
    return (os.path.basename(uv), st_.st_mtime_ns, st_.st_size)


def _from_chemdraw(s: Session, mzml_name):
    """A .cdxml dropped in alongside fills the MW and formula by itself.

    Matched the way the UV file is: same stem, give or take the suffixes that creep
    into exported names. The structure is already drawn, so making someone retype
    its formula into a table cell is only an extra chance to mistype it.
    """
    stem = os.path.splitext(mzml_name)[0]
    cands = [stem + ".cdxml"]
    for suffix in ("_collected_product", "_collected", "_product", "_crude"):
        if stem.endswith(suffix):
            cands.append(stem[: -len(suffix)] + ".cdxml")
    norm = stem.replace("_", "").replace("-", "").lower()
    try:
        for f in os.listdir(s.dir):
            if f.lower().endswith(".cdxml") and \
                    os.path.splitext(f)[0].replace("_", "").replace("-", "").lower() in norm:
                cands.append(f)
    except OSError:
        pass
    for cand in cands:
        path = os.path.join(s.dir, cand)
        if not os.path.exists(path):
            continue
        try:
            fo = CDXML.formula(path)
            mono, avg = FORMULA.masses(fo)
        except Exception as e:
            s.say(f"! {cand}: {e}")
            continue
        s.say(f"   {cand}: {fo} — monoisotopic {mono:.4f}, average {avg:.2f}")
        return {"formula": fo, "mass": f"{avg:.2f}", "mass_mono": round(mono, 4),
                "mass_avg": round(avg, 2), "formula_from": cand, "formula_ok": True,
                "formula_note": f"{fo} from {cand}"}
    return {}


def scan_session(s: Session):
    """One entry per mzML: what the file says about itself, before any choices are made.

    Reading a file means parsing all of it, which for a 350 MB QTOF run is tens of
    seconds. Both tabs share one session folder, so without a cache every upload would
    re-read every file already there. Entries are keyed on name + mtime + size, so a
    replaced file is picked up and an unchanged one is free.
    """
    out = []
    t_start = time.time()
    fresh = 0
    notes = []
    for path in RR.list_inputs(s.dir, notes):
        f = os.path.basename(path)          # 'run.lcd', 'run.mzML' or 'Combined.wiff#2'
        if not belongs_to(s, f, "fig"):      # uploaded in another tool
            continue
        if f in s.hidden:                    # one sample of a multi-sample .wiff, removed
            continue
        # The key has to cover the companion UV file as well as the mzML. Dropping a
        # _UV.csv in later does not touch the mzML, so keying on the mzML alone would
        # serve the cached "no UV" answer forever and silently cost you the purity.
        try:
            st_ = os.stat(path.split("#")[0])
            key = (st_.st_mtime_ns, st_.st_size, _uv_signature(path))
            hit = s.scan_cache.get(f)
            if hit and hit[0] == key:
                out.append(dict(hit[1]))
                continue
            fresh += 1
        except OSError:
            key = None
        t_file = time.time()
        try:
            run_ = L.read_header(path)
            if len(run_.rt) == 0:
                raise ValueError("no MS1 spectra in this file")
            trace = run_.tic
            peaks = L.find_tic_peaks(run_.rt, trace, L.DEFAULTS["processing"])
        except Exception as e:
            out.append({"file": f, "name": os.path.splitext(f.split("#")[0])[0], "error": str(e),
                        "include": False, "uv_wavelengths": [], "mass": "", "mode": "auto",
                        "rt_window": "", "instrument": "", "vendor": "", "data": ""})
            s.say(f"! {f}: {e}")
            continue
        uvfile = L.find_uv_file({"file": path})
        wls = []
        if uvfile:
            try:
                wls = sorted(L.read_uv_any(uvfile)["uv"].keys(),
                             key=lambda w: (not w.isdigit(), w))
            except Exception:
                wls = []
        out.append({
            "file": f,
            "name": run_.run_id or os.path.splitext(f)[0],
            "source": "raw" if RR.is_raw(path) else "mzML",
            "vendor": run_.vendor,
            "instrument": run_.instrument,
            "data": "profile" if run_.profile else "centroid",
            "scans": len(run_.rt),
            "rt_range": [round(float(run_.rt.min()), 3), round(float(run_.rt.max()), 3)],
            "n_peaks": len(peaks),
            "rt_apex": round(float(run_.rt[peaks[0].apex]), 3) if peaks else None,
            "peaks": [{"rt": round(float(run_.rt[p.apex]), 3),
                       "lo": round(float(run_.rt[p.lo]), 3),
                       "hi": round(float(run_.rt[p.hi]), 3),
                       "area_pct": round(100 * p.rel_area, 1)} for p in peaks[:10]],
            "uv_file": os.path.basename(uvfile) if uvfile else None,
            "uv_wavelengths": wls,
            "mass": "", "mode": "auto", "rt_window": "", "include": True,
            **_from_chemdraw(s, run_.run_id if "#" in f else f),
        })
        dt = time.time() - t_file
        if dt > 1.0:
            s.say(f"   {f} took {dt:.1f} s to read ({out[-1].get('scans', '?')} scans)")
        if key is not None:
            s.scan_cache[f] = (key, dict(out[-1]))
    for n_ in notes:
        if n_ not in s.noted:
            s.noted.add(n_)
            s.say(n_)
    if fresh:
        s.say(f"read {fresh} new file(s) in {time.time() - t_start:.1f} s"
              + (f"; {len(out) - fresh} already known" if len(out) > fresh else ""))
    return out


def uv_files(s: Session):
    """Every UV trace in the session, including ones with no mzML beside them.

    A blank is a UV measurement. Requiring an mzML for it would mean exporting a
    chromatogram nobody will look at just to name the file in a dropdown, so loose
    _UV.csv and LabSolutions .txt exports are listed here too.
    """
    out = []
    for f in sorted(os.listdir(s.dir)):
        if f.lower().endswith(("_uv.csv", ".txt", ".lcd")) and belongs_to(s, f, "fig"):
            out.append(f)
    return out


def _num(v):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return None


def build_cfg(opts):
    cfg = L.deep_update(L.DEFAULTS, {})
    st, proc = cfg["style"], cfg["processing"]
    for k, default in L.DEFAULTS["style"].items():
        if isinstance(default, bool) and k in opts:
            st[k] = bool(opts[k])
    for k, default in L.DEFAULTS["processing"].items():
        if isinstance(default, bool) and k in opts:
            proc[k] = bool(opts[k])
    if opts.get("panel_labels") is False:
        st["panel_labels"] = []
    if opts.get("charge_label") in ("mz_ion", "paper", "z", "z_mz"):
        st["charge_label"] = opts["charge_label"]
    for k in ("method_text", "orientation"):
        if opts.get(k) not in (None, ""):
            st[k] = str(opts[k])
    page = str(opts.get("page", "") or "").lower()
    if page in ("a4", "letter", "none"):
        st["page"] = page
    for k in ("color", "accent", "window_color"):
        if opts.get(k) not in (None, ""):
            st[k] = str(opts[k])
    for k in ("margin_mm", "width_mm", "height_mm", "panel_mm", "font_size", "area_min_pct",
              "label_min_pct", "tic_smooth_s"):
        if opts.get(k) not in (None, ""):
            try:
                st[k] = float(opts[k])
            except ValueError:
                pass
    if opts.get("ms_range_start") not in (None, "") or opts.get("ms_range_end") not in (None, ""):
        a_ = _num(opts.get("ms_range_start"))
        b_ = _num(opts.get("ms_range_end"))
        if a_ is not None or b_ is not None:
            proc["ms_range"] = [a_ if a_ is not None else -1e9,
                                b_ if b_ is not None else 1e9]
    if str(opts.get("uv_threshold_on", "")).lower() in ("area", "height"):
        proc["uv_threshold_on"] = str(opts["uv_threshold_on"]).lower()
    if str(opts.get("peak_basis", "")).lower() in ("auto", "uv", "ms"):
        proc["peak_basis"] = str(opts["peak_basis"]).lower()
    if str(opts.get("uv_baseline", "")).lower() in ("als", "blank", "flat", "off"):
        proc["uv_baseline"] = str(opts["uv_baseline"]).lower()
    proc["uv_blank_then_als"] = bool(opts.get("uv_blank_then_als", False))
    if str(opts.get("mode", "")).lower() in ("auto", "peptide", "small"):
        proc["mode"] = str(opts["mode"]).lower()
    for k, cast in (("uv_channel", str), ("trace", str), ("peak_window", str)):
        if opts.get(k):
            proc[k] = cast(opts[k])
    for k in ("uv_min_area_pct", "uv_min_height_rel", "tic_min_prominence", "impurity_min_pct",
              "satellite_min_rel", "mass_window", "uv_void_min", "adduct_min_rel"):
        if opts.get(k) not in (None, ""):
            try:
                proc[k] = float(opts[k])
            except ValueError:
                pass
    if opts.get("uv_range_start") not in (None, "") or opts.get("uv_range_end") not in (None, ""):
        try:
            a = float(opts.get("uv_range_start") or L.DEFAULTS["processing"]["uv_void_min"])
            b = opts.get("uv_range_end")
            # A start typed without an end is still a start. This used to fall through
            # to "auto" and throw the typed value away, so "integrate 2.0 to end-1"
            # silently integrated from 0.30 and crowned the solvent front. "auto"
            # means [uv_void_min, end - 1], so setting the void IS the typed start.
            proc["uv_void_min"] = a
            proc["uv_range"] = [a, float(b)] if b not in (None, "") else "auto"
        except ValueError:
            pass
    cfg["output"]["formats"] = ["png", "pdf"]
    cfg["output"]["dpi"] = int(opts.get("dpi") or 200)
    cfg["output"]["export_data"] = bool(opts.get("export_data", True))
    return cfg


def pampa_scan(s: Session):
    """List the mzML files in the session and guess each one's role from its name."""
    out = []
    for f in sorted(os.listdir(s.dir)):
        if not f.lower().endswith(".mzml"):
            continue
        g = PA.parse_name(f)
        out.append({"file": f, "name": os.path.splitext(f)[0], "use": True, **g})
    s.say(f"{len(out)} mzML file(s); "
          f"{sum(1 for w in out if w['parsed'])} named in a way the role rule understands")
    return out


def _f(v, default=None):
    try:
        return float(str(v).strip())
    except (TypeError, ValueError):
        return default


def pampa_run(s: Session, payload):
    wells = payload.get("wells") or []
    targets = [(t.get("label", "?"), float(t["mz"])) for t in (payload.get("targets") or [])]
    if not wells:
        raise ValueError("no wells selected")
    if not targets:
        raise ValueError("no analyte mass given")
    tol = _f(payload.get("tol"), 0.02)
    hw = _f(payload.get("half_width"), 0.25)
    rr = payload.get("rt_range") or []
    rt_range = None
    if len(rr) == 2 and _f(rr[0]) is not None and _f(rr[1]) is not None:
        rt_range = [_f(rr[0]), _f(rr[1])]

    os.makedirs(s.out, exist_ok=True)
    cache = os.path.join(s.dir, ".xic_cache")
    s.say(f"extracting {len(targets)} m/z from {len(wells)} file(s) "
          f"(+/- {tol}): " + ", ".join(f"{m:.4f}" for _, m in targets))
    samples = []
    for i, w in enumerate(wells, 1):
        path = os.path.join(s.dir, w.get("file") or (w["name"] + ".mzML"))
        if not os.path.exists(path):
            s.say(f"   ! missing {os.path.basename(path)}")
            continue
        t0 = time.time()
        tr = PA.extract(path, targets, tol=tol, cache_dir=cache)
        s.say(f"   [{i}/{len(wells)}] {w['name']} ({time.time() - t0:.0f} s)")
        samples.append({"name": w["name"], "compound": w.get("compound") or "sample",
                        "role": w.get("role"), "replicate": w.get("replicate"), "trace": tr})
    if not samples:
        raise ValueError("none of the selected files could be read")

    win = PA.find_window([x["trace"] for x in samples if x["role"] == "control"]
                         or [x["trace"] for x in samples],
                         rt_range=rt_range, half_width=hw)
    if win:
        s.say(f"   analyte peak {win[0]:.3f}-{win[1]:.3f} min; "
              f"the same window is integrated in every well")
    res = PA.quantify(samples, window=win,
                      blank_subtract=bool(payload.get("blank_subtract", True)))

    pp = payload.get("papp") or {}
    vd, va = _f(pp.get("v_donor")), _f(pp.get("v_acceptor"))
    ar, hr = _f(pp.get("area")), _f(pp.get("hours"))
    for comp, g in res.items():
        g["papp"] = None
        if all(v for v in (vd, va, ar, hr)) and g.get("acceptor"):
            g["papp"] = PA.papp(g["acceptor"]["mean_xic"], vd, va, ar, hr)
            if g["papp"] is None:
                g["warnings"].append("Papp could not be calculated: the acceptor is at or "
                                     "past equilibrium for these volumes")

    csv_path = PA.to_csv(res, os.path.join(s.out, "pampa_results.csv"))
    chart = None
    try:
        chart = os.path.basename(PA.make_figure(
            res, samples, os.path.join(s.out, "pampa_figure.png"), targets=targets))
    except Exception as e:                       # a bad figure must not lose the numbers
        s.say(f"   ! figure failed: {e}")
        traceback.print_exc()

    for comp, g in res.items():
        a = g.get("acceptor")
        if a:
            s.say(f"   {comp}: acceptor {a['mean_xic']:.1f} +/- {a['sd_xic']:.1f} % of control "
                  f"(n={a['n']}); by TIC {a['mean_tic']:.1f} %")
        for w_ in g["warnings"]:
            s.say(f"   ! {w_}")

    groups = []
    for comp in sorted(res):
        g = dict(res[comp])
        for r in g["rows"]:
            r.pop("per_adduct", None)
        groups.append(g)
    return {"groups": groups, "chart": chart,
            "files": [os.path.basename(csv_path)] + ([chart] if chart else [])}



TAGS = ".tools.json"


def _tagpath(s):
    return os.path.join(s.dir, TAGS)


def read_tags(s):
    try:
        with open(_tagpath(s)) as f:
            return json.load(f)
    except Exception:
        return {}


def tag_file(s, name, tool):
    tags = read_tags(s)
    tags[name] = tool
    # companions arrive under their own names, so tag the whole family at once
    stem = os.path.splitext(name)[0]
    for extra in (stem + "_UV.csv", stem + "_meta.txt", stem + ".mzML", name + ".scan",
                  stem + ".wiff.scan", stem + ".wiff"):
        tags.setdefault(extra, tool)
    try:
        os.makedirs(s.dir, exist_ok=True)
        with open(_tagpath(s), "w") as f:
            json.dump(tags, f)
    except OSError:
        pass                                  # tagging is a convenience, never fatal


def belongs_to(s, name, tool):
    """Was this file uploaded in this tool? Untagged files belong to everyone."""
    t = read_tags(s).get(os.path.basename(name).split("#")[0])
    return t is None or t == tool


def kin_scan(s: Session):
    """The runs uploaded in the Kinetics tab, with the time and condition read from each name."""
    out, notes = [], []
    for path in RR.list_inputs(s.dir, notes):
        f = os.path.basename(path)
        if not belongs_to(s, f, "kin") or f in s.hidden:
            continue
        try:
            r = L.read_header(path)
            if not len(r.rt):
                raise ValueError("no MS1 scans in this file")
            out.append({"file": f, "name": r.run_id, "instrument": r.instrument,
                        "acquired": ((getattr(r.raw, "meta", None) or {}).get("run_datetime")
                                     if getattr(r, "raw", None) is not None else None),
                        "uv": bool(getattr(r, "raw", None) is not None and r.raw.uv()), "include": True})
        except Exception as e:
            out.append({"file": f, "name": f, "error": str(e), "include": False})
            s.say(f"! {f}: {e}")
    for n_ in notes:
        if n_ not in s.noted:
            s.noted.add(n_)
            s.say(n_)
    guesses = KIN.guess([o["name"] if not o.get("error") else o["file"] for o in out])
    for o, g in zip(out, guesses):
        o.update(g)
    named = sum(1 for o in out if o.get("minutes") is not None)
    s.say(f"{len(out)} run(s); {named} with a time point read from the name")
    return out


def kin_run(s: Session, payload):
    runs = []
    for r in payload.get("runs") or []:
        f = os.path.basename(str(r.get("file") or ""))
        if not f or not os.path.exists(os.path.join(s.dir, f.split("#")[0])):
            continue
        m = _num(r.get("minutes"))
        if m is None:
            raise ValueError(f"{f}: no time point")
        runs.append({"path": os.path.join(s.dir, f), "file": f, "minutes": m,
                     "condition": (str(r.get("condition") or "").strip() or "series"),
                     "cond_order": int(r.get("cond_order") or 0), "include": bool(r.get("include", True))})
    if not runs:
        raise ValueError("no runs selected")
    shutil.rmtree(s.kin_out, ignore_errors=True)
    scheme = payload.get("scheme") or {}
    s.say(f"Kinetics: {len(runs)} run(s), {len({r['condition'] for r in runs})} condition(s)")
    res = KIN.run(runs, scheme, s.kin_out, r_fixed=_num(payload.get("r")),
                  log_axis=bool(payload.get("log", True)),
                  adducts=[a for a in (payload.get("adducts") or []) if a in XIC.ADDUCTS],
                  tol=_num(payload.get("tol")), sn_min=_num(payload.get("sn_min")) or 10.0,
                  cache=s.xic_cache, say=s.say)
    for w_ in res["warnings"]:
        s.say(f"   ! {w_}")
    return res


def render_session(s: Session, payload):
    opts = payload.get("options", {})
    cfg = build_cfg(opts)
    cfg["output"]["dir"] = s.out
    os.makedirs(s.out, exist_ok=True)
    deltas = list(L.DEFAULT_DELTAS)
    for d in payload.get("deltas", []):
        try:
            deltas.append((str(d["name"]), float(d["delta"])))
        except (KeyError, ValueError, TypeError):
            pass
    known = []
    for k in payload.get("known", []):
        try:
            known.append((str(k["name"]), float(k["mono"])))
        except (KeyError, ValueError, TypeError):
            pass

    results, errors = [], []
    todo = [r for r in payload.get("samples", []) if r.get("include", True)]
    s.progress = {"done": 0, "total": len(todo), "now": ""}
    for row in todo:
        s.progress = {"done": len(results) + len(errors), "total": len(todo),
                      "now": row.get("name") or row.get("file", "")}
        sample = {"file": os.path.join(s.dir, row["file"]), "_known": known}
        if row.get("name"):
            sample["name"] = row["name"]
        # Two explicit numbers from ChemDraw: "Exact Mass" (monoisotopic) and "Molecular
        # Weight" (average). Which one a result is compared with depends on what the
        # instrument resolves - the engine decides and prints which. No more guessing which
        # one a single box held (it used to be read as exact below 2500 Da, MW above).
        for key, field in (("mass_mono", "mass_exact"), ("mass_avg", "mass")):
            v = _num(row.get(field))
            if v is None:
                v = _num(row.get(key))          # from the formula
            if v is not None and v > 0:
                sample[key] = v
        if row.get("mode") and row["mode"] != "auto":
            sample["processing"] = {"mode": row["mode"]}
        # Which blank to take the background from. One blank per sequence is the
        # normal case, so it is set once in Options; a sample that was run in a
        # different sequence can name its own. Either way it is just a file in
        # this session, and attach_uv falls back to the estimate if it is missing.
        bf = str(row.get("blank") or opts.get("blank_file") or "").strip()
        if bf:
            sample["blank_file"] = os.path.join(s.dir, bf)
        # Per-sample integration window. One window in Options cannot be right for a
        # whole plate: SMMcK-217 elutes at 0.97 min and needs 0-end, while everything
        # beside it needs the first 2 min left out. Setting it globally for one sample
        # silently changed every other sample in the same batch. Blank inherits.
        uw = str(row.get("uv_window", "")).strip()
        if uw:
            try:
                parts = [x for x in re.split(r"[^\d.]+", uw.replace("–", "-")) if x]
                if not parts:
                    raise ValueError("expected a number, or start-end")
                over = sample.setdefault("processing", {})
                if len(parts) == 1:                   # just a start
                    over["uv_void_min"] = float(parts[0])
                    over["uv_range"] = "auto"
                elif len(parts) >= 2:
                    a, b = float(parts[0]), float(parts[1])
                    if b <= a:
                        raise ValueError(f"{uw!r}: the window ends before it starts")
                    over["uv_void_min"] = a
                    over["uv_range"] = [a, b]
            except ValueError as e:
                errors.append({"file": row.get("file"), "error":
                               f"could not read the Integrate box ({uw!r}): {e}"})
                continue
        wins = []
        for w_ in row.get("rt_windows") or []:
            try:
                a_, b_ = float(w_[0]), float(w_[1])
                if b_ != a_:
                    wins.append([min(a_, b_), max(a_, b_)])
            except (TypeError, ValueError, IndexError):
                pass
        if wins:
            sample["rt_windows"] = wins
            # which panels each window's row shows (the ✕ / + on the preview); one per window
            wp = row.get("window_panels")
            if isinstance(wp, list) and len(wp) == len(wins):
                sample["window_panels"] = [{"spec": not (isinstance(p, dict) and p.get("spec") is False),
                                            "mass": not (isinstance(p, dict) and p.get("mass") is False)}
                                           for p in wp]
        w = str(row.get("rt_window", "")).strip()
        if w and not wins:
            try:
                a, b = (float(x) for x in re.split(r"[-,;: ]+", w) if x != "")
                sample["rt_window"] = [a, b]
            except ValueError:
                pass
        # v1.52: label thresholds dragged on the preview: one for the sample, or one per window
        v_ = _num(row.get("lblmin"))
        if v_ is not None and 0 < v_ <= 100:
            sample["label_min_pct"] = v_
        lm_ = row.get("lblmins")
        if wins and isinstance(lm_, list) and len(lm_) == len(wins):
            sample["label_min_pcts"] = [(_num(x) if (_num(x) is not None and 0 < _num(x) <= 100) else None)
                                        for x in lm_]
        xr = row.get("x_range")
        if isinstance(xr, (list, tuple)) and len(xr) == 2 and _num(xr[0]) is not None and _num(xr[1]) is not None:
            sample["x_range"] = sorted([_num(xr[0]), _num(xr[1])])
        if row.get("uv_channel"):
            sample.setdefault("processing", {})["uv_channel"] = str(row["uv_channel"])
        _drop_outputs(s, row["file"])
        try:
            got = L.process_sample(sample, cfg, deltas)
            for r_ in got:
                r_["session_file"] = row["file"]
                r_["manual_windows"] = wins or None
            results += got
            s.cres[row["file"]] = got
        except Exception as e:
            traceback.print_exc()
            errors.append({"file": row["file"], "error": str(e)})
            s.say(f"! {row['file']}: {e}")

    s.progress = {"done": len(todo), "total": len(todo), "now": "writing summary"}
    every = [r for rs in s.cres.values() for r in rs]
    if every:
        write_summary(every, cfg)          # every sample done so far, locked ones included
    s.progress = None
    return {"results": results, "errors": errors}


def _drop_outputs(s, file):
    """Remove one sample's previous figures and tables before it is redone."""
    old = s.cres.pop(file, [])
    if not old or not os.path.isdir(s.out):
        return
    tags = {str(r.get("name") or "") for r in old if r.get("name")}
    for f in os.listdir(s.out):
        if any(f.startswith(t + ".") or f.startswith(t + "_") for t in tags):
            try:
                os.remove(os.path.join(s.out, f))
            except OSError:
                pass


def _thin(t, y, n=1400):
    """At most n points, keeping each bin's maximum so no peak top is lost."""
    t = np.asarray(t, float)
    y = np.asarray(y, float)
    if len(t) <= n:
        return [round(float(v), 4) for v in t], [float(v) for v in y]
    k = int(np.ceil(len(t) / n))
    m = len(t) // k * k
    tt = t[:m].reshape(-1, k).mean(1)
    yy = y[:m].reshape(-1, k).max(1)
    return [round(float(v), 4) for v in tt], [float(v) for v in yy]


def compound_traces(s, payload):
    """TIC and UV of one sample, for selecting peaks by hand in the page."""
    f = os.path.basename(str(payload.get("file") or ""))
    path = os.path.join(s.dir, f)
    if not os.path.exists(path.split("#")[0]):
        raise ValueError(f"{f}: not in this session")
    run = L.read_header(path)
    out = {"file": f, "tic": _thin(run.rt, run.tic), "uv": {}}
    try:
        up = L.find_uv_file({"file": path})
        if up:
            for wl, (t, y) in L.read_uv_any(up)["uv"].items():
                out["uv"][str(wl)] = _thin(t, y)
    except Exception as e:
        s.say(f"   ! UV of {f}: {e}")
    return out


def write_summary(results, cfg):
    """Write summary.csv ourselves, so this server works with any lcms_fig.py version."""
    fn = getattr(L, "write_summary", None)
    if callable(fn):
        return fn(results, cfg)
    import csv as _csv
    os.makedirs(cfg["output"]["dir"], exist_ok=True)
    p = os.path.join(cfg["output"]["dir"], "summary.csv")
    keys = ["name", "file", "mode", "vendor", "instrument", "data", "rt_apex_min", "ms_area_pct",
            "uv_wavelength_nm", "uv_purity_pct", "labsolutions_purity_pct", "uv_ms_delay_s",
            "uv_baseline_mode", "uv_between_peaks_pct", "uv_snr",
            "charges", "mass_calc_avg", "mass_found_deconv", "mass_found_charge_mean",
            "mass_found_charge_sd", "mass_calc_mono", "mass_found_mono", "main_ion",
            "delta_da", "delta_ppm"]
    with open(p, "w", newline="") as f:
        w = _csv.writer(f)
        w.writerow(keys + ["satellites"])
        for r in results:
            w.writerow([r.get(k) for k in keys] +
                       ["; ".join(f"{x['mass']} ({x['delta']:+.1f}"
                                  f"{', ' + x['match'] if x.get('match') else ''})"
                                  for x in r.get("satellites", []))])
    return p


def xic_scan(s: Session, mode="single"):
    """The runs uploaded in one XIC mode, in natural order (F5 before F10, t2h before t24h).

    The two modes keep their own runs: a file dropped under "several runs" does not turn
    up under "one run" (and the other way round)."""
    out, notes = [], []
    tag = "xic-series" if mode == "series" else "xic-single"
    for path in RR.list_inputs(s.dir, notes):
        f = os.path.basename(path)
        if not (belongs_to(s, f, tag) or read_tags(s).get(f.split("#")[0]) == "xic") or f in s.hidden:
            continue
        try:
            r = L.read_header(path)
            if not len(r.rt):
                raise ValueError("no MS1 scans in this file")
            sw = r.scan_window
            out.append({"file": f, "name": r.run_id, "instrument": r.instrument, "vendor": r.vendor,
                        "data": "profile" if r.profile else "centroid", "scans": len(r.rt),
                        "rt_range": [round(float(r.rt[0]), 2), round(float(r.rt[-1]), 2)],
                        "scan_range": [sw[0], sw[1]], "include": True})
        except Exception as e:
            out.append({"file": f, "name": f, "error": str(e), "include": False})
            s.say(f"! {f}: {e}")
    for n_ in notes:
        if n_ not in s.noted:
            s.noted.add(n_)
            s.say(n_)
    key = lambda e: [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", e["name"])]
    return sorted(out, key=key)


def xic_run(s: Session, payload):
    mode = "series" if payload.get("mode") == "series" else "single"
    files = [os.path.join(s.dir, os.path.basename(f)) for f in (payload.get("files") or [])]
    if not files:
        raise ValueError("no runs selected")
    shutil.rmtree(s.xic_out, ignore_errors=True)
    rr = payload.get("rt_range") or []
    rt_range = None
    if len(rr) == 2 and _num(rr[0]) is not None and _num(rr[1]) is not None:
        rt_range = [_num(rr[0]), _num(rr[1])]
    polarity = "-" if payload.get("polarity") == "-" else "+"
    table = XIC.ADDUCTS_NEG if polarity == "-" else XIC.ADDUCTS
    adducts = [a for a in (payload.get("adducts") or []) if a in table]
    related = payload.get("related") or []
    # charge states to extract: the user's ticks; default [M+H]+ / [M-H]- only
    try:
        charges = sorted({int(z) for z in (payload.get("charges") or [1]) if 1 <= int(z) <= 40}) or [1]
    except (TypeError, ValueError):
        charges = [1]
    s.say(f"XIC ({'one run' if mode == 'single' else f'{len(files)} runs'}): "
          f"{len([c for c in payload.get('compounds') or [] if str(c.get('mass') or '').strip()])} compound(s)")
    res = XIC.run(files, payload.get("compounds") or [], mode, s.xic_out, adducts,
                  _num(payload.get("tol")), charges,
                  rt_range, _num(payload.get("sn_min")) or 10.0, s.xic_cache, s.say,
                  bars=bool(payload.get("bars", True)), polarity=polarity, related=related,
                  rt_tol=min(max(_num(payload.get("rt_tol")) or 0.3, 0.02), 5.0))
    for w_ in res["warnings"]:
        s.say(f"   ! {w_}")
    return res



# ----------------------------------------------------------------------------- BLI
BLI_KEEP = (".frd", ".fmf", ".fmx")


def _bli_folder_name(name):
    n = re.sub(r"[^A-Za-z0-9 _.()+-]+", "_", (name or "").strip()).strip(" .")
    return n[:80] or "experiment"


def bli_save(s: Session, folder, name, data_path):
    """Put an uploaded Octet file in its experiment folder; unpack a .zip of folder(s)."""
    os.makedirs(s.bli_in, exist_ok=True)
    if name.lower().endswith(".zip"):
        stem = _bli_folder_name(os.path.splitext(name)[0])
        n = 0
        with zipfile.ZipFile(data_path) as z:
            for info in z.infolist():
                parts = [p for p in info.filename.replace("\\", "/").split("/") if p and p not in (".", "..")]
                if not parts or not parts[-1].lower().endswith(BLI_KEEP) or parts[-1].startswith("._"):
                    continue
                sub = _bli_folder_name(parts[-2]) if len(parts) > 1 else stem
                dest_dir = os.path.join(s.bli_in, sub)
                os.makedirs(dest_dir, exist_ok=True)
                with z.open(info) as src, open(os.path.join(dest_dir, os.path.basename(parts[-1])), "wb") as dst:
                    shutil.copyfileobj(src, dst)
                n += 1
        os.remove(data_path)
        return n
    if not name.lower().endswith(BLI_KEEP):
        os.remove(data_path)
        return 0
    dest_dir = os.path.join(s.bli_in, _bli_folder_name(folder))
    os.makedirs(dest_dir, exist_ok=True)
    shutil.move(data_path, os.path.join(dest_dir, name))
    return 1


def bli_scan(s: Session):
    old = {e["name"]: e for e in s.bli_exps}
    exps = BLI.scan(s.bli_in, say=s.say) if os.path.isdir(s.bli_in) else []
    for e in exps:                                  # keep what the user already edited
        o = old.get(e["name"])
        if o and len(o["sensors"]) == len(e["sensors"]):
            e.update({k: o[k] for k in ("include", "analyte", "mode") if k in o})
            e["sensors"] = o["sensors"]
    s.bli_exps = exps
    return [{k: v for k, v in e.items() if k != "folder"} for e in exps]


def bli_run(s: Session, payload):
    edits = {e.get("name"): e for e in (payload.get("experiments") or [])}
    exps = []
    for e in s.bli_exps:
        u = edits.get(e["name"])
        if u is None:
            continue
        e = dict(e)
        e["include"] = bool(u.get("include", True))
        e["analyte"] = u.get("analyte", e.get("analyte"))
        by_id = {r.get("id"): r for r in (u.get("sensors") or [])}
        rows = []
        for r in e["sensors"]:
            r = dict(r)
            x = by_id.get(r["id"]) or {}
            if x.get("role") in BLI.ROLES_KIN + BLI.ROLES_COMP:
                r["role"] = x["role"]
            r["use"] = bool(x.get("use", r.get("use", True)))
            for k in ("conc_nM", "inh_nM"):
                if k in x:
                    r[k] = _num(x[k])
            if "inhibitor" in x:
                r["inhibitor"] = str(x["inhibitor"] or "").strip() or None
            rows.append(r)
        e["sensors"] = rows
        exps.append(e)
    # remember the edits for the next scan
    names = {e["name"] for e in exps}
    s.bli_exps = [next((x for x in exps if x["name"] == e["name"]), e) if e["name"] in names else e for e in s.bli_exps]
    opts = payload.get("options") or {}
    shutil.rmtree(s.bli_out, ignore_errors=True)
    s.say(f"BLI {opts.get('mode')} · {opts.get('stage')}: {', '.join(e['name'] for e in exps if e['include'])}")
    res = BLI.run(exps, opts, s.bli_out, say=s.say)
    for w_ in res.get("warnings", []):
        s.say(f"   ! {w_}")
    return res


def _jsonable(o):
    import numpy as _np
    if isinstance(o, dict):
        return {k: _jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_jsonable(v) for v in o]
    if isinstance(o, _np.generic):
        return o.item()
    if isinstance(o, _np.ndarray):
        return None
    if isinstance(o, float) and (o != o or o in (float("inf"), float("-inf"))):
        return None
    return o


# ----------------------------------------------------------------------------- GPC
def _gpc_files(s):
    try:
        names = sorted(os.listdir(s.gpc_in))
    except OSError:
        return [], []
    runs = [n for n in names if n.lower().endswith(".txt") and not n.startswith(".")]
    cals = [n for n in names if n.lower().endswith((".cal", ".csv")) and not n.startswith(".")]
    return runs, cals


def _gpc_cal(s, name):
    if not name:
        return None
    p = os.path.join(s.gpc_in, os.path.basename(name))
    if not os.path.exists(p):
        return None
    return GPC.Calibration(p)


def _gpc_runs(s, files, cal):
    """Read (cached) and IS-correct the runs; the IS reference comes from the calibration."""
    ref = cal.is_ref if cal is not None else None
    runs, errors = {}, {}
    for f in files:
        p = os.path.join(s.gpc_in, os.path.basename(f))
        try:
            st = os.stat(p)
            key = (st.st_mtime, st.st_size, ref)
            c = s.gpc_cache.get(f)
            if c and c[0] == key:
                runs[f] = c[1]
                continue
            r = GPC.load_run(p, ref)
            s.gpc_cache[f] = (key, r)
            runs[f] = r
        except Exception as e:
            errors[f] = f"{type(e).__name__}: {e}"
    return runs, errors


def gpc_scan(s, payload):
    """What has been uploaded: runs (sample, wavelength, kind) and calibration files."""
    rnames, cnames = _gpc_files(s)
    cals = []
    for c in cnames:
        try:
            cal = GPC.Calibration(os.path.join(s.gpc_in, c))
            r = cal.residuals_pct()
            cals.append({"name": c, "n": len(cal.V), "order": cal.order, "vmin": cal.vmin, "vmax": cal.vmax,
                         "is_ref": cal.is_ref, "rms": float(np.sqrt(np.mean(r ** 2))), "max": float(np.abs(r).max()),
                         "standards": [{"V": float(v), "Mp": float(m), "name": n, "res": float(d)}
                                       for v, m, n, d in zip(cal.V, cal.M, cal.names, r)]})
        except Exception as e:
            cals.append({"name": c, "error": f"{type(e).__name__}: {e}"})
    good = [c["name"] for c in cals if not c.get("error")]
    cal = _gpc_cal(s, payload.get("cal") or (good[0] if good else None))
    runs, errors = _gpc_runs(s, rnames, cal)
    out = []
    for f in rnames:
        if f in errors:
            out.append({"file": f, "error": errors[f]}); continue
        r = runs[f]
        out.append({"file": f, "sample": r.sample, "wl": r.wl, "kind": "analysis" if r.results else "raw",
                    "header_cal": os.path.basename(str(r.header.get("Calibration", "")).replace("\\", "/")) or None,
                    "is_found": r.is_raw["uv"], "is_ref": r.is_ref, "factor": r.k})
    win = GPC.suggest_window([runs[f] for f in runs if runs[f].wl != "280"] or list(runs.values())) if runs else None
    return {"runs": out, "cals": cals, "suggest_window": win, "how": GPC.HOW_TEXT}


def gpc_run(s, payload):
    """Traces for the viewer and every analysis value for the runs that are ticked."""
    cal = _gpc_cal(s, payload.get("cal"))
    files = [f for f in payload.get("files") or []]
    runs, errors = _gpc_runs(s, files, cal)
    if not runs:
        return {"traces": {}, "results": {}, "errors": errors}
    st = payload.get("settings") or {}
    if not st.get("window"):
        st["window"] = GPC.suggest_window(list(runs.values()))
    res = GPC.analyse(runs, st, cal)
    xl = st.get("view_x") or [min(GPC.TAB_DEFAULTS["region"][0], st["window"][0] - 1),
                              max(GPC.TAB_DEFAULTS["region"][1], st["window"][1] + 1)]
    tr = {}
    for f, r in runs.items():
        x, y = GPC.trace(r, st.get("norm", "is"), st["window"], xl, npts=1200)
        tr[f] = {"x": [round(float(a), 4) for a in x], "y": [float(f"{b:.5g}") for b in y]}
    return {"traces": tr, "results": res, "errors": errors, "window": st["window"],
            "cal": cal.name if cal else None}


def gpc_figure(s, payload):
    cal = _gpc_cal(s, payload.get("cal"))
    files = [f for f in payload.get("files") or []]
    runs, errors = _gpc_runs(s, files, cal)
    if not runs:
        return {"error": "no runs selected", "files": []}
    st = payload.get("settings") or {}
    res = GPC.analyse(runs, st, cal)
    shutil.rmtree(s.gpc_out, ignore_errors=True)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", st.get("name") or "gpc").strip("_") or "gpc"
    made = GPC.make_figure(runs, res, st, s.gpc_out, name)
    made += GPC.write_summary(runs, res, st, cal, s.gpc_out, name)
    s.say(f"GPC: figure {name} ({len(runs)} run(s), {st.get('size_mm')} mm)")
    return {"files": made}


def _dr_series(payload, idxs):
    """Parse the pasted text of the datasets asked for, and name the series.

    A series is named after its own column unless more than one dataset is in play, in which
    case the dataset's name leads - otherwise two columns both headed "TR FRET Ratio" would
    come out of different pastes under the same name.
    """
    ds = payload.get("datasets") or []
    many = len(idxs) > 1
    out = []
    for i in idxs:
        if i >= len(ds):
            continue
        d = ds[i]
        ser = DR.parse_table(d.get("text") or "", d.get("columns") or "auto")
        for sx in ser:
            sx["unit"] = d.get("unit") or "nM"
            if many and len(ser) > 1:
                sx["name"] = "%s \u2013 %s" % (d.get("name") or "Dataset %d" % (i + 1), sx["name"])
            elif many:
                sx["name"] = d.get("name") or "Dataset %d" % (i + 1)
            sx["dataset"] = i
            out.append(sx)
    return out


def _dr_settings(payload, idxs):
    ds = payload.get("datasets") or []
    lead = ds[idxs[0]] if idxs and idxs[0] < len(ds) else {}
    st = dict(payload.get("settings") or {})
    st.setdefault("unit", lead.get("unit") or "nM")
    st["ylab"] = (lead.get("ylab") or "").strip() or None
    st["title"] = (lead.get("title") or "").strip() if len(idxs) == 1 else \
        " vs ".join((ds[i].get("name") or "Dataset %d" % (i + 1)) for i in idxs)
    return st


def _dr_panels(payload, idxs, st):
    """One panel per dataset, each keeping its own unit and y label."""
    ds = payload.get("datasets") or []
    out = []
    for i in idxs:
        if i >= len(ds):
            continue
        d = ds[i]
        ser = DR.parse_table(d.get("text") or "", d.get("columns") or "auto")
        if not ser:
            continue
        for sx in ser:
            sx["unit"] = d.get("unit") or "nM"
        DR.analyse(ser, {**st, "unit": d.get("unit") or "nM"})
        out.append({"series": ser, "unit": d.get("unit") or "nM",
                    "title": (d.get("title") or d.get("name") or "").strip(),
                    "ylab": (d.get("ylab") or "").strip() or None})
    return out


def dr_run(s: Session, payload):
    """Fit one dataset, or several combined, and draw a PNG for the preview."""
    idxs = [int(i) for i in (payload.get("which") or [0])]
    st = _dr_settings(payload, idxs)
    name = "preview_%s%s" % ("_".join(str(i) for i in idxs),
                             "_grid" if payload.get("mode") == "grid" else "")
    if payload.get("mode") == "grid" and len(idxs) > 1:
        panels = _dr_panels(payload, idxs, st)
        if not panels:
            return {"series": [], "settings": st, "figure": None}
        files = DR.make_grid(panels, st, s.dr_out, name, exts=("png",),
                             ncols=int(payload.get("ncols") or 2))
        flat = [x for p in panels for x in p["series"]]
        return {"series": _dr_public(flat), "settings": st, "bar": False, "grid_view": True,
                "figure": files[0] if files else None, "units": [], "size_mm": st.get("_size_mm"),
                "stamp": time.time()}
    series = _dr_series(payload, idxs)
    if not series:
        return {"series": [], "settings": st, "figure": None}
    DR.analyse(series, st)
    files = DR.make_figure(series, st, s.dr_out, name, exts=("png",))
    units = sorted({(payload.get("datasets") or [{}])[i].get("unit") or "nM" for i in idxs})
    ds = payload.get("datasets") or []
    cur = ds[idxs[0]] if idxs and idxs[0] < len(ds) else {}
    return {"series": _dr_public(series), "settings": st, "bar": DR.is_bar(series, st),
            "figure": files[0] if files else None, "units": units,
            "grid": DR.describe_table(cur.get("text") or "", cur.get("columns") or "auto"),
            "size_mm": st.get("_size_mm"),
            "stamp": time.time()}


def _dr_public(series):
    """Only what the table needs; the raw replicate values are already in the browser."""
    return [{"name": x["name"], "dataset": x.get("dataset"), "fit": x.get("fit"),
             "reps": x.get("reps", []), "flags": x.get("flags", []),
             "control": x.get("control"), "control_from": x.get("control_from"),
             "n_conc": len(x["points"]), "n_control": len(x["zero"]),
             "points": [{"x": p["x"], "mean": p["mean"], "sd": p["sd"], "n": p["n"]}
                        for p in x["points"]]} for x in series]


def dr_figure(s: Session, payload):
    """The real thing: PDF, SVG, PNG and the CSV behind them."""
    idxs = [int(i) for i in (payload.get("which") or [0])]
    st = _dr_settings(payload, idxs)
    name = re.sub(r"[^A-Za-z0-9._-]+", "_", st.get("title") or "dose_response").strip("_") or "dose_response"
    if payload.get("mode") == "grid" and len(idxs) > 1:
        panels = _dr_panels(payload, idxs, st)
        if not panels:
            return {"error": "nothing to plot", "files": []}
        made = DR.make_grid(panels, st, s.dr_out, name, exts=("pdf", "svg", "png"),
                            ncols=int(payload.get("ncols") or 2))
        made += DR.write_summary([x for p in panels for x in p["series"]], st, s.dr_out, name)
        s.say("Dose-response: %s (grid of %d panels)" % (name, len(panels)))
        return {"files": made, "name": name}
    series = _dr_series(payload, idxs)
    if not series:
        return {"error": "nothing to plot", "files": []}
    DR.analyse(series, st)
    made = DR.make_figure(series, st, s.dr_out, name, exts=("pdf", "svg", "png"))
    made += DR.write_summary(series, st, s.dr_out, name)
    s.say("Dose-response: %s (%d series, %s)" % (name, len(series), "bars" if DR.is_bar(series, st) else "curve"))
    return {"files": made, "name": name}


def zip_session(s: Session, which="fig"):
    buf = io.BytesIO()
    root = {"xic": s.xic_out, "kin": s.kin_out, "bli": s.bli_out, "gpc": s.gpc_out,
            "dr": s.dr_out}.get(which, s.out)
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as z:
        for dirpath, _d, files in os.walk(root):
            _d[:] = [d for d in _d if d != L.PANEL_DIR]     # the main-figure panel's working data
            for f in files:
                p = os.path.join(dirpath, f)
                z.write(p, os.path.relpath(p, root))
    buf.seek(0)
    return buf.read()


# ----------------------------------------------------------------------------- http
class Handler(BaseHTTPRequestHandler):
    server_version = "lab_toolkit"
    protocol_version = "HTTP/1.1"
    work_root = ""
    token = ""

    def log_message(self, fmt, *a):
        pass

    # -- helpers
    def _send(self, code, body=b"", ctype="application/json", extra=None):
        if isinstance(body, str):
            body = body.encode("utf-8")
        self.send_response(code)
        if self.close_connection:
            self.send_header("Connection", "close")
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        for k, v in (extra or {}).items():
            self.send_header(k, v)
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, obj, code=200):
        self._send(code, json.dumps(obj, default=str), "application/json")

    def _is_local(self):
        """True when the browser runs on this same machine. Only such a browser may stop the
        tool: when it is shared on the network, a colleague's laptop must not be able to."""
        ip = (self.client_address or ("",))[0]
        return ip in ("127.0.0.1", "::1") or ip.startswith("::ffff:127.")

    def _authed(self, q):
        if not self.token:
            return True
        given = (q.get("token", [""])[0] or self.headers.get("X-Token", ""))
        return given == self.token

    def _session(self, q, create=False):
        return get_session(q.get("sid", [""])[0], self.work_root, create=create)

    # -- routes
    def do_GET(self):
        u = urlparse(self.path)
        q = parse_qs(u.query)
        if u.path in ("/", "/index.html"):
            p = os.path.join(HERE, "ui.html")
            if not os.path.exists(p):
                return self._send(500, "ui.html is missing next to mstool_server.py", "text/plain")
            with open(p, "rb") as f:
                return self._send(200, f.read(), "text/html; charset=utf-8")
        if u.path.startswith("/structure/"):
            # Structure tab: the Mol* viewer bundle and its stylesheet, static files only.
            # Served before the token check, like ui.html; they hold no user data.
            name = u.path[len("/structure/"):]
            if name not in STRUCTURE_FILES:
                return self._send(404, "not found", "text/plain")
            p = os.path.join(HERE, "structure", name)
            if not os.path.exists(p):
                return self._send(404, "structure/%s is missing next to mstool_server.py" % name, "text/plain")
            with open(p, "rb") as f:
                return self._send(200, f.read(), STRUCTURE_FILES[name])
        if not self._authed(q):
            return self._json({"error": "bad or missing token"}, 403)
        if u.path == "/api/hello":
            return self._json({"msconvert": MSCONVERT, "rscript": None, "reader": RR.VERSION,
                               "needs_token": bool(self.token), "version": VERSION,
                               "can_quit": self._is_local(),
                               "lcms_fig": getattr(L, "__file__", "?")})
        if u.path == "/api/update_check":
            # Is there a newer version on GitHub? Asked once per page load; cached 5 min.
            # 5 min: GitHub's own cache is 5 min too, so a release shows up within ~10 min of a reload
            if time.time() - UPDATE_CACHE["t"] > 300 or q.get("fresh"):
                UPDATE_CACHE.update(t=time.time(), result=UPD.check(VERSION))
            r = dict(UPDATE_CACHE["result"])
            r["checked_at"] = UPDATE_CACHE["t"]
            r["can_update"] = self._is_local()
            r["git_clone"] = os.path.isdir(os.path.join(HERE, ".git"))
            return self._json(r)
        if u.path == "/api/structure_fetch":
            # Structure tab: download a PDB entry or AlphaFold DB model on the server side, so the
            # browser never needs the remote site to allow cross-origin requests (CORS).
            kind = q.get("kind", [""])[0]
            ident = q.get("id", [""])[0].strip()
            try:
                text, name = fetch_structure(kind, ident)
            except ValueError as e:
                return self._json({"error": str(e)}, 400)
            except LookupError as e:
                return self._json({"error": str(e)}, 404)
            except Exception as e:  # network down, site unreachable
                return self._json({"error": "could not download: %s" % e}, 502)
            return self._send(200, text, "text/plain; charset=utf-8", {"X-Structure-Name": name})
        if u.path == "/api/new":
            s = get_session(None, self.work_root, create=True)
            return self._json({"sid": s.id})
        s = self._session(q)
        if s is None:
            return self._json({"error": "unknown session"}, 404)
        if u.path == "/api/log":
            return self._json({"log": s.log[-200:], "progress": s.progress})
        if u.path == "/api/file":
            name = os.path.basename(q.get("name", [""])[0])
            p = os.path.join(s.out, name)
            if not os.path.exists(p):
                p = os.path.join(s.xic_out, name)
            if not os.path.exists(p):
                p = os.path.join(s.kin_out, name)
            if not os.path.exists(p):
                p = os.path.join(s.bli_out, name)
            if not os.path.exists(p):
                p = os.path.join(s.gpc_out, name)
            if not os.path.exists(p):
                p = os.path.join(s.dr_out, name)
            if not os.path.exists(p):
                return self._json({"error": "no such file"}, 404)
            ctype = {"png": "image/png", "pdf": "application/pdf", "csv": "text/csv",
                     "json": "application/json", "svg": "image/svg+xml",
                     "txt": "text/plain; charset=utf-8"}.get(name.rsplit(".", 1)[-1].lower(),
                                                     "application/octet-stream")
            with open(p, "rb") as f:
                return self._send(200, f.read(), ctype)
        if u.path == "/api/zip":
            which = q.get("what", ["fig"])[0]
            data = zip_session(s, which)
            fn = {"xic": "lcms_xic.zip", "kin": "lcms_kinetics.zip", "bli": "bli_results.zip",
                  "gpc": "gpc_results.zip"}.get(which, "lcms_figures.zip")
            return self._send(200, data, "application/zip",
                              {"Content-Disposition": f'attachment; filename="{fn}"'})
        return self._send(404, "not found", "text/plain")

    DRAIN_LIMIT = 8 * 1024 ** 2

    def _drain(self, length):
        """Swallow an unread request body, within reason.

        Answering before the body has been read leaves the rest of it in the socket.
        The browser, still sending, then sees the connection break and reports a
        network error instead of the perfectly good HTTP status we just sent.

        A body too big to swallow cheaply is not read at all; the connection is marked
        for closing instead, so the client still gets a complete, well-framed response
        and then a clean shutdown rather than a reset mid-send.
        """
        if length > self.DRAIN_LIMIT:
            self.close_connection = True
            return
        remaining = length
        while remaining > 0:
            chunk = self.rfile.read(min(1 << 20, remaining))
            if not chunk:
                break
            remaining -= len(chunk)

    def do_POST(self):
        try:
            self._do_post()
        except Exception as e:                   # never die silently mid-request
            traceback.print_exc()
            try:
                self._json({"error": f"{type(e).__name__}: {e}",
                            "trace": traceback.format_exc()[-2000:]}, 500)
            except Exception:
                pass

    def _do_post(self):
        u = urlparse(self.path)
        q = parse_qs(u.query)
        length = int(self.headers.get("Content-Length") or 0)
        if self.headers.get("Transfer-Encoding", "").lower() == "chunked":
            return self._json({"error": "this browser sent the file without a length, "
                                        "which the tool cannot read. Try another browser."}, 411)
        if not self._authed(q):
            self._drain(length)
            return self._json({"error": "bad or missing token"}, 403)
        if length > MAX_UPLOAD:
            self._drain(length)
            return self._json({"error": f"file too large (limit "
                                        f"{MAX_UPLOAD / 1024 ** 3:.0f} GB)"}, 413)

        if u.path == "/api/quit":
            # The Quit button. Answer first, then stop the server a moment later, so the page
            # gets its reply; serve_forever() then returns and the start window says "stopped".
            self._drain(length)
            if not self._is_local():
                return self._json({"error": "only the computer running the tool can stop it"}, 403)
            self._json({"ok": True})
            print("\n  Quit pressed in the browser - stopping.", flush=True)
            threading.Thread(target=lambda: (time.sleep(0.4), SERVER and SERVER.shutdown()),
                             daemon=True).start()
            return

        if u.path == "/api/update":
            # The Update button: install the newest version, then restart on the new code.
            self._drain(length)
            if not self._is_local():
                return self._json({"error": "only the computer running the tool can update it"}, 403)
            if os.path.isdir(os.path.join(HERE, ".git")):
                return self._json({"error": "this copy is a git clone: update it with Pull in GitHub Desktop"}, 409)
            try:
                new = UPD.apply(HERE, VERSION)
            except Exception as e:
                traceback.print_exc()
                return self._json({"error": "update failed, nothing was changed: %s" % e}, 500)
            global RESTART
            RESTART = True
            self._json({"ok": True, "version": new})
            print("\n  Updated to %s - restarting." % new, flush=True)
            threading.Thread(target=lambda: (time.sleep(0.4), SERVER and SERVER.shutdown()),
                             daemon=True).start()
            return

        if u.path == "/api/upload":
            s = self._session(q, create=True)
            name = os.path.basename(q.get("name", ["upload.bin"])[0])
            if not name or name.startswith("."):
                self._drain(length)
                return self._json({"error": "bad name"}, 400)
            os.makedirs(s.dir, exist_ok=True)    # the folder may have been cleaned up
            dest = os.path.join(s.dir, name)
            # Remember which tool this arrived in. All three share one folder, so
            # without this a Compound upload turns up in the Kinetics run list and
            # vice versa - which it did, and which is baffling when it happens.
            tool = (q.get("tool", [""])[0] or "").strip()
            if tool == "bli":
                # Octet files: several experiments carry the same file names (250721_001.frd …),
                # so they go into their own folder per experiment, never into the shared one.
                os.makedirs(s.bli_in, exist_ok=True)
                dest = os.path.join(s.bli_in, "." + uuid.uuid4().hex + ".part")
            elif tool == "gpc":
                # GPC exports are .TXT like the Compound tab's UV files; keep them apart
                os.makedirs(s.gpc_in, exist_ok=True)
                dest = os.path.join(s.gpc_in, name)
            elif tool:
                tag_file(s, name, tool)
            t_up = time.time()
            remaining = length
            try:
                with open(dest, "wb") as f:
                    while remaining > 0:
                        chunk = self.rfile.read(min(1 << 20, remaining))
                        if not chunk:
                            break
                        f.write(chunk)
                        remaining -= len(chunk)
            except OSError as e:
                self._drain(remaining)
                s.say(f"! could not save {name}: {e}")
                return self._json({"error": f"could not save {name}: {e}"}, 500)
            mb = os.path.getsize(dest) / 1e6
            dt = time.time() - t_up
            if tool == "bli":
                try:
                    n = bli_save(s, q.get("folder", [""])[0], name, dest)
                except (zipfile.BadZipFile, OSError) as e:
                    return self._json({"error": f"{name}: {e}"}, 400)
                return self._json({"sid": s.id, "saved": name, "kept": n})
            if tool == "gpc" and name.lower().endswith(".zip"):
                try:
                    with zipfile.ZipFile(dest) as z:       # a .cal travels safest zipped
                        for zi in z.infolist():
                            b = os.path.basename(zi.filename)
                            if zi.is_dir() or not b or b.startswith(".") or "__MACOSX" in zi.filename:
                                continue
                            if b.lower().endswith((".cal", ".txt", ".csv")):
                                with z.open(zi) as src, open(os.path.join(s.gpc_in, b), "wb") as dst:
                                    shutil.copyfileobj(src, dst)
                    os.remove(dest)
                except zipfile.BadZipFile as e:
                    return self._json({"error": f"{name}: {e}"}, 400)
            if remaining:
                s.say(f"! {name} arrived short by {remaining} bytes")
            s.say(f"received {name} ({mb:.1f} MB in {dt:.1f} s"
                  + (f", {mb / dt:.0f} MB/s" if dt > 0.05 else "") + ")")
            return self._json({"sid": s.id, "saved": name})

        body = self.rfile.read(length) if length else b"{}"
        try:
            payload = json.loads(body.decode("utf-8") or "{}")
        except json.JSONDecodeError:
            return self._json({"error": "bad json"}, 400)
        s = self._session(q)
        if s is None:
            return self._json({"error": "unknown session"}, 404)

        try:
            if u.path == "/api/convert":
                with s.lock:
                    convert_session(s)
                    return self._json({"samples": scan_session(s), "uv_files": uv_files(s),
                                       "log": s.log[-80:]})
            if u.path == "/api/scan":
                return self._json({"samples": scan_session(s), "uv_files": uv_files(s),
                                   "log": s.log[-80:]})
            if u.path == "/api/formula":
                txt = (payload.get("formula") or "").strip()
                try:
                    mono, avg = FORMULA.masses(txt)
                    ok, note = FORMULA.check_against(txt, payload.get("mw") or None)
                    return self._json({"ok": ok, "note": note, "mono": round(mono, 4),
                                       "avg": round(avg, 2),
                                       "pretty": FORMULA.pretty(txt)})
                except ValueError as e:
                    return self._json({"ok": False, "note": str(e),
                                       "mono": None, "avg": None})
            if u.path == "/api/remove":
                removed = []
                for f in (payload.get("files") or []):
                    base = os.path.basename(str(f))
                    if not base or base.startswith("."):
                        continue
                    if "#" in base:
                        # one injection out of a multi-sample .wiff: hide it, keep the file,
                        # because the other injections live in the same file
                        s.hidden.add(base)
                        s.scan_cache.pop(base, None)
                        removed.append(base)
                        continue
                    for cand in (base, os.path.splitext(base)[0] + "_UV.csv",
                                 os.path.splitext(base)[0] + "_meta.txt", base + ".scan"):
                        p_ = os.path.join(s.dir, cand)
                        if os.path.exists(p_):
                            try:
                                os.remove(p_)
                                removed.append(cand)
                            except OSError as e:
                                s.say(f"! could not remove {cand}: {e}")
                    s.scan_cache.pop(base, None)
                    # the kinetics cache is keyed by full path, and a deleted file must
                    # not come back from it on the next run
                    dead = os.path.join(s.dir, base)
                    for k in [k for k in s.kin_cache if str(k).startswith(dead)]:
                        s.kin_cache.pop(k, None)
                    for k in [k for k in s.xic_cache if str(k[0]).startswith(dead)]:
                        s.xic_cache.pop(k, None)
                if removed:
                    s.say(f"removed {', '.join(removed)}")
                return self._json({"removed": removed})
            if u.path == "/api/pampa_scan":
                return self._json({"wells": pampa_scan(s), "log": s.log[-80:]})
            if u.path == "/api/pampa_run":
                with s.lock:
                    res = pampa_run(s, payload)
                    res["log"] = s.log[-80:]
                    return self._json(res)
            if u.path == "/api/xic_scan":
                with s.lock:
                    return self._json({"runs": xic_scan(s, payload.get("mode")), "log": s.log[-80:]})
            if u.path == "/api/xic_run":
                with s.lock:
                    res = xic_run(s, payload)
                    res["log"] = s.log[-80:]
                    return self._json(res)
            if u.path == "/api/kin_scan":
                with s.lock:
                    return self._json({"runs": kin_scan(s), "log": s.log[-80:]})
            if u.path == "/api/kin_run":
                with s.lock:
                    res = kin_run(s, payload)
                    res["log"] = s.log[-80:]
                    return self._json(res)
            if u.path == "/api/bli_scan":
                with s.lock:
                    return self._json({"experiments": _jsonable(bli_scan(s)), "log": s.log[-80:]})
            if u.path == "/api/bli_remove":
                with s.lock:
                    nm = _bli_folder_name(payload.get("name") or "")
                    shutil.rmtree(os.path.join(s.bli_in, nm), ignore_errors=True)
                    s.bli_exps = [e for e in s.bli_exps if e["name"] != nm]
                    return self._json({"removed": nm})
            if u.path == "/api/bli_run":
                with s.lock:
                    res = bli_run(s, payload)
                    res["log"] = s.log[-80:]
                    return self._json(_jsonable(res))
            if u.path == "/api/gpc_scan":
                with s.lock:
                    return self._json(_jsonable(gpc_scan(s, payload)))
            if u.path == "/api/gpc_remove":
                with s.lock:
                    for f in payload.get("files") or []:
                        b = os.path.basename(str(f))
                        if b and not b.startswith("."):
                            try:
                                os.remove(os.path.join(s.gpc_in, b))
                            except OSError:
                                pass
                            s.gpc_cache.pop(b, None)
                    return self._json({"ok": True})
            if u.path == "/api/gpc_run":
                with s.lock:
                    return self._json(_jsonable(gpc_run(s, payload)))
            if u.path == "/api/gpc_figure":
                with s.lock:
                    res = gpc_figure(s, payload)
                    res["log"] = s.log[-80:]
                    return self._json(_jsonable(res))
            if u.path == "/api/dr_run":
                with s.lock:
                    return self._json(_jsonable(dr_run(s, payload)))
            if u.path == "/api/dr_figure":
                with s.lock:
                    res = dr_figure(s, payload)
                    res["log"] = s.log[-80:]
                    return self._json(_jsonable(res))
            if u.path == "/api/compound_traces":
                with s.lock:
                    return self._json(compound_traces(s, payload))
            if u.path == "/api/panel":
                # Main-figure panel of one finished sample (TIC/UV with the mass as an inset)
                with s.lock:
                    name = os.path.basename(str(payload.get("name") or ""))
                    npz = L.panel_path(s.out, name)
                    if not name or not os.path.exists(npz):
                        return self._json({"error": "no panel data for this sample: make its figure again"}, 404)
                    opts = payload.get("opts") or {}
                    paths, info = L.make_panel(npz, opts, os.path.join(s.out, name + "_main_panel"))
                    return self._json(_jsonable({"files": [os.path.basename(p_) for p_ in paths], "info": info}))
            if u.path == "/api/render":
                with s.lock:
                    # No wipe of the whole figures folder any more: a render now covers
                    # only the samples sent (one sample redone by hand, or every sample
                    # that is not locked). Each sample's own old files are removed in
                    # render_session; locked samples keep theirs untouched.
                    try:
                        res = render_session(s, payload)
                    finally:
                        s.progress = None   # or a crash leaves the bar stuck at 60 %
                    res["log"] = s.log[-80:]
                    return self._json(res)
        except Exception as e:
            traceback.print_exc()
            return self._json({"error": str(e), "trace": traceback.format_exc()[-2000:]}, 500)
        return self._send(404, "not found", "text/plain")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--port", type=int, default=8800)
    ap.add_argument("--host", default="0.0.0.0")
    ap.add_argument("--work", default=os.path.join(HERE, "_sessions"))
    ap.add_argument("--token", default="", help="shared password; everyone must add ?token=... to the url")
    ap.add_argument("--no-browser", action="store_true", help="do not open a browser window")
    a = ap.parse_args()

    os.makedirs(a.work, exist_ok=True)
    Handler.work_root = a.work
    Handler.token = a.token
    sweep_old_sessions(a.work)

    ip = None
    try:
        ip = socket.gethostbyname(socket.gethostname())
    except OSError:
        pass
    if not ip or ip.startswith("127."):
        # gethostbyname often returns loopback on a Mac; ask the routing table instead
        try:
            sk = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
            sk.connect(("192.0.2.1", 1))          # TEST-NET-1, nothing is sent
            ip = sk.getsockname()[0]
            sk.close()
        except OSError:
            ip = None
    if ip and (ip.startswith("127.") or ip.startswith("192.0.2.")):
        ip = None                         # loopback, or the probe address came back at us
    suffix = f"/?token={a.token}" if a.token else "/"
    print("=" * 66)
    print(f"  Lab Toolkit   (server {VERSION})")
    print("=" * 66)
    old = [n for n in ("read_uv_csv", "find_uv_file", "process_small_peak", "analyse_impurities")
           if not hasattr(L, n)]
    if old:
        print("  !! lcms_fig.py next to this server is an OLD version - missing: "
              + ", ".join(old))
        print("     Replace it with the latest one or figures will fail.")
        print()
    print(f"  raw files : read directly (reader {RR.VERSION}) - .lcd, .wiff + .wiff.scan")
    print(f"  msconvert : {MSCONVERT or 'not installed (only needed for files the reader refuses)'}")
    print()
    url = "http://localhost:%d%s" % (a.port, suffix)
    print("  Open this in your browser:  %s" % url)
    if ip:
        print("  From another machine:       http://%s:%d%s" % (ip, a.port, suffix))
    print(f"  Working files:          {a.work}")
    print()
    print("  Leave this window open. Ctrl+C to stop.")
    print("=" * 66, flush=True)

    if not a.no_browser:
        def _open():
            time.sleep(1.5)
            try:
                import webbrowser
                webbrowser.open(url)
            except Exception:
                pass                      # headless or no browser: the URL is printed above
        threading.Thread(target=_open, daemon=True).start()

    global SERVER
    try:
        srv = SERVER = ThreadingHTTPServer((a.host, a.port), Handler)
    except OSError as e:
        print()
        print("  " + "!" * 62)
        print(f"  COULD NOT START: port {a.port} is already in use.")
        print()
        print("  An older copy of this tool is still running. Close every")
        print("  console window belonging to it (and end any stray python.exe")
        print("  in Task Manager), then start this again.")
        print("  Until you do, your browser keeps talking to the OLD version.")
        print()
        print(f"  ({e})")
        print("  " + "!" * 62)
        input("\n  Press Enter to close. ")
        return
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    srv.server_close()
    if RESTART:
        restart()
    print("\n  Lab Toolkit has stopped. You can close this window.", flush=True)


def restart():
    """Start the server again on the (updated) files, in the same window, without a new browser tab."""
    args = [a for a in sys.argv[1:] if a != "--no-browser"] + ["--no-browser"]
    cmd = [sys.executable, os.path.abspath(__file__)] + args
    print("  Starting the new version...\n", flush=True)
    if os.name == "nt":
        import subprocess
        sys.exit(subprocess.call(cmd))       # Windows: run it as a child in this console
    os.execv(sys.executable, cmd)            # Mac/Linux: replace this process


if __name__ == "__main__":
    main()
