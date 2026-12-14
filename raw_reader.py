#!/usr/bin/env python3
"""
raw_reader.py - read LC-MS vendor files directly. No ProteoWizard, no R, no vendor code.

Supported (and checked point-for-point against msconvert / chromConverter output):
  Shimadzu LCMS-2020   .lcd                 MS scans (centroid) + UV channels
  SCIEX X500R          .wiff + .wiff.scan   TOF-MS scans (profile), one or more samples

    run = open_raw("sampleS1_column2.lcd")
    run.rt, run.tic, run.bpc            # minutes, counts
    mz, inten = run.spectrum(1500)      # one scan
    run.uv()                            # {"214": (t_min, mAU), "254": (...)}  ({} for SCIEX)

    for s in list_samples("Combined.wiff"): ...          # a .wiff can hold several injections
    run = open_raw("Combined.wiff#2")                    # second sample (1-based)

Every file is self-checked on opening: the intensities decoded from each scan must add
up to the TIC the instrument stored for that scan. If a vendor software update changes
the layout, that check fails and the file is REFUSED (RawFormatError) rather than read
wrongly. Convert such a file with msconvert and use the mzML instead.

Not supported (raises RawFormatError): MS/MS, IDA or several experiments per cycle on
the QTOF; .wiff2-only acquisitions; Shimadzu profile-mode or PDA (3D) data. These have
not been seen yet, not ruled out for ever.

Needs only numpy.
"""
from __future__ import annotations

import os
import re
import struct
import sys
from dataclasses import dataclass, field

import numpy as np

VERSION = "2026-11-16.2"
RAW_EXTENSIONS = (".lcd", ".wiff")


class RawFormatError(ValueError):
    """The file is not in a layout this reader has been verified against."""


# --------------------------------------------------------------------------------------
# OLE2 / Compound File container (both vendors use it)
# --------------------------------------------------------------------------------------
class _CFB:
    def __init__(self, path):
        with open(path, "rb") as f:
            self.d = d = f.read()
        if d[:8] != b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1":
            raise RawFormatError(f"{os.path.basename(path)} is not an OLE2 container")
        self.ss = 1 << struct.unpack_from("<H", d, 30)[0]
        self.mss = 1 << struct.unpack_from("<H", d, 32)[0]
        _nfat, dir0, _, self.cutoff, mfat0, _nm, difat0, ndifat = struct.unpack_from("<IIIIIIII", d, 44)
        difat = list(struct.unpack_from("<109I", d, 76))
        per = self.ss // 4
        s = difat0
        while s < 0xFFFFFFFE and ndifat:
            e = struct.unpack_from("<%dI" % per, d, self._off(s))
            difat += e[:-1]
            s = e[-1]
        fat = []
        for s in difat:
            if s < 0xFFFFFFFE:
                fat += struct.unpack_from("<%dI" % per, d, self._off(s))
        self.fat = fat
        dirb = self._chain(dir0)
        self.ent = []
        for i in range(0, len(dirb), 128):
            e = dirb[i:i + 128]
            nl = struct.unpack_from("<H", e, 64)[0]
            size, = struct.unpack_from("<Q", e, 120)
            if self.ss == 512:
                size &= 0xFFFFFFFF
            left, right, child = struct.unpack_from("<III", e, 68)
            self.ent.append({"name": e[:max(nl - 2, 0)].decode("utf-16le", "replace"), "typ": e[66],
                             "l": left, "r": right, "c": child,
                             "start": struct.unpack_from("<I", e, 116)[0], "size": size})
        root = self.ent[0]
        self.mini = self._chain(root["start"])[:root["size"]] if root["start"] < 0xFFFFFFFE else b""
        self.minifat = ()
        if mfat0 < 0xFFFFFFFE:
            b = self._chain(mfat0)
            self.minifat = struct.unpack("<%dI" % (len(b) // 4), b)
        self.paths = {}
        self._walk(root["c"], "")

    def _off(self, s):
        return (s + 1) * self.ss

    def _chain(self, s):
        out, n = [], 0
        while s < 0xFFFFFFFE:
            out.append(self.d[self._off(s):self._off(s) + self.ss])
            s = self.fat[s]
            n += 1
            if n > len(self.fat):
                raise RawFormatError("corrupt container (allocation loop)")
        return b"".join(out)

    def _walk(self, i, prefix):
        stack = [(i, prefix)]
        while stack:
            i, prefix = stack.pop()
            if i == 0xFFFFFFFF or i >= len(self.ent):
                continue
            e = self.ent[i]
            p = prefix + e["name"]
            if e["typ"] == 2:
                self.paths[p] = i
            elif e["typ"] == 1:
                stack.append((e["c"], p + "/"))
            stack.append((e["l"], prefix))
            stack.append((e["r"], prefix))

    def has(self, path):
        return path in self.paths and self.ent[self.paths[path]]["size"] > 0

    def read(self, path):
        if path not in self.paths:
            raise RawFormatError(f"expected stream '{path}' is missing")
        e = self.ent[self.paths[path]]
        if e["size"] < self.cutoff:
            out, s = [], e["start"]
            while s < 0xFFFFFFFE:
                out.append(self.mini[s * self.mss:(s + 1) * self.mss])
                s = self.minifat[s]
            return b"".join(out)[:e["size"]]
        return self._chain(e["start"])[:e["size"]]


def _varint(b, p):
    v = s = 0
    while True:
        x = b[p]
        p += 1
        v |= (x & 0x7F) << s
        s += 7
        if not x & 0x80:
            return v, p


def _fields(b, p=0, end=None):
    """Protobuf wire format: yields (field number, wire type, value)."""
    end = len(b) if end is None else end
    while p < end:
        k, p = _varint(b, p)
        f, w = k >> 3, k & 7
        if w == 0:
            v, p = _varint(b, p)
        elif w == 1:
            v = b[p:p + 8]; p += 8
        elif w == 2:
            n, p = _varint(b, p)
            v = b[p:p + n]; p += n
        elif w == 5:
            v = b[p:p + 4]; p += 4
        else:
            raise ValueError("wire type %d" % w)
        yield f, w, v


# --------------------------------------------------------------------------------------
# The object every reader returns
# --------------------------------------------------------------------------------------
@dataclass
class RawRun:
    path: str
    run_id: str                 # sample name
    vendor: str
    instrument: str
    profile: bool
    rt: np.ndarray              # minutes
    tic: np.ndarray
    bpc: np.ndarray
    scan_window: tuple = (None, None)
    polarity: str = "+"
    _scans: list = field(default_factory=list, repr=False)
    _uv: dict = field(default_factory=dict, repr=False)
    _mz: object = field(default=None, repr=False)
    meta: dict = field(default_factory=dict)   # sample name, run date, method ... as far as the file says
    _dt: float = 0.0

    def spectrum(self, i):
        """(m/z, intensity) of scan i, in the same form msconvert writes."""
        return self._mz(self._scans[int(i)])

    def points(self, i):
        """(m/z, intensity) of scan i without the zero padding - the fast path for
        extracting ion chromatograms, where the zeros carry nothing."""
        sc = self._scans[int(i)]
        if self.vendor == "SCIEX":
            (a, t0), bins, inten = sc
            return (a * (bins * 4 * self._dt - t0)) ** 2, inten
        return sc

    def uv(self):
        """{wavelength: (t_min, absorbance_mAU)} - empty when the instrument has no UV."""
        return dict(self._uv)


# --------------------------------------------------------------------------------------
# Shimadzu .lcd
# --------------------------------------------------------------------------------------
_SZ_INT_BYTES = {1: 4, 2: 2, 3: 3, 4: 1}  # scan header type -> bytes per intensity (1 = 4-byte, very intense scans)


def _sz_chromatogram(b):
    """'LSS Raw Data/Chromatogram ChN': length-prefixed blocks of variable-width signed deltas."""
    if b[:2] != b"RC":
        raise RawFormatError("unexpected UV chromatogram header")
    interval_ms, npts, _size = struct.unpack_from("<III", b, 4)
    pos, vals = 24, []
    while pos < len(b) and len(vals) < npts:
        blen, = struct.unpack_from("<H", b, pos)
        pos += 2
        end = pos + blen
        acc = 0
        while pos < end:
            n = b[pos] >> 4
            nb = (n >> 1) + 1
            v = b[pos] & 0x0F
            for j in range(1, nb):
                v = (v << 8) | b[pos + j]
            if n & 1:
                v -= 1 << (8 * nb - 4)
            pos += nb
            acc += v
            vals.append(acc)
        pos = end + 2                      # trailing copy of the block length
    if len(vals) != npts:
        raise RawFormatError(f"UV trace decoded to {len(vals)} points, header says {npts}")
    # first point sits one interval after injection (same convention as chromConverter)
    return (np.arange(npts) + 1) * interval_ms / 60000.0, np.array(vals, float)


def _sz_uv(c):
    out = {}
    if not c.has("LSS Raw Data/2D Data Item"):
        return out
    xml = c.read("LSS Raw Data/2D Data Item").decode("latin1")
    for dii in re.findall(r"<DII .*?</DII>", xml, re.S):
        if "<DK>0</DK>" not in dii:        # DK 0 = detector channel; the rest are status traces
            continue
        cn = re.search(r"<CN>(\d+)</CN>", dii)
        wl = re.search(r"<ADN>(.*?)</ADN>", dii)
        cf = re.search(r"<CF>([0-9A-Fa-f]{16})</CF>", dii)
        stream = "LSS Raw Data/Chromatogram Ch%s" % (cn.group(1) if cn else "")
        if not (cn and cf and c.has(stream)):
            continue
        t, y = _sz_chromatogram(c.read(stream))
        scale = struct.unpack("<d", bytes.fromhex(cf.group(1)))[0]      # raw -> uAU
        name = (wl.group(1) if wl else "").lower().replace("nm", "").strip() or "Ch" + cn.group(1)
        out[name] = (t, y * scale / 1000.0)
    return out


def _sz_meta(c):
    """Run metadata from 'File Property' - the same keys convert_uv.R used to write to _meta.txt."""
    import datetime
    out = {}
    if not c.has("File Property"):
        return out
    x = c.read("File Property").decode("latin1")

    def raw(tag):
        m = re.search(r"<%s>(.*?)</%s>" % (tag, tag), x)
        return m.group(1) if m else None

    def text(tag):
        v = raw(tag)
        if not v or not v.startswith("@StoX@"):
            return None
        try:
            return bytes.fromhex(v[6:]).decode("cp1252").strip() or None
        except ValueError:
            return None

    for key, tag in (("sample_name", "smpl_name"), ("sample_id", "smpl_id"), ("operator", "operator_name")):
        if text(tag):
            out[key] = text(tag)
    v = raw("inj_vol")
    if v and v.startswith("@FtoX@"):
        try:
            out["sample_injection_volume"] = "%g" % struct.unpack(">f", bytes.fromhex(v[6:].zfill(8)))[0]
        except (ValueError, struct.error):
            pass
    for key, tag in (("method", "methodfile"), ("batch", "batchfile")):
        p = text(tag)
        if p:
            out[key] = os.path.splitext(re.split(r"[\\/]", p)[-1])[0]
    lo, hi = raw("dwLowDateTime"), raw("dwHighDateTime")
    if lo and hi:
        try:
            ft = (int(hi) << 32) | (int(lo) & 0xFFFFFFFF)          # FILETIME, UTC
            utc = datetime.datetime(1601, 1, 1) + datetime.timedelta(microseconds=ft // 10)
            off = text("szLocGMTDiffGenDateTime") or ""           # e.g. "+01'00'"
            m = re.match(r"([+-])(\d\d)'(\d\d)", off)
            if m:
                sign = 1 if m.group(1) == "+" else -1
                utc += sign * datetime.timedelta(hours=int(m.group(2)), minutes=int(m.group(3)))
            if 2000 < utc.year < 2100:
                out["run_datetime"] = utc.strftime("%Y-%m-%d %H:%M:%S")
        except (ValueError, OverflowError):
            pass
    return out


def _read_lcd(path):
    c = _CFB(path)
    for s in ("Mass Raw Data/Retention Time", "Mass Raw Data/TIC Data",
              "Mass Raw Data/Spectrum Index", "Mass Raw Data/MS Raw Data"):
        if not c.has(s):
            raise RawFormatError(f"{os.path.basename(path)}: no MS data ('{s}' is empty or missing)")
    if c.has("PDA 3D Raw Data/3D Raw Data"):
        pass                                # PDA cube present: 2D channels are still read below
    rt = np.frombuffer(c.read("Mass Raw Data/Retention Time"), "<i4") / 60000.0
    tic = np.frombuffer(c.read("Mass Raw Data/TIC Data"), "<i4").reshape(-1, 2)[:, 0].astype(float)
    si = np.frombuffer(c.read("Mass Raw Data/Spectrum Index"), "<i4")
    raw = c.read("Mass Raw Data/MS Raw Data")
    if not (len(rt) == len(tic) == len(si)):
        raise RawFormatError("retention-time, TIC and index tables disagree in length")
    scans, bpc = [], np.zeros(len(si))
    for k, o in enumerate(si):
        typ, n = struct.unpack_from("<HI", raw, o + 52)
        if n == 0:
            scans.append((np.empty(0), np.empty(0)))
            continue
        if typ not in _SZ_INT_BYTES:
            raise RawFormatError(f"scan {k}: record type {typ} is not one the reader knows - a damaged "
                                 f"file, or an acquisition mode it has not been checked on (profile, PDA ...)")
        w = _SZ_INT_BYTES[typ]
        a = np.frombuffer(raw, "u1", n * (2 + w), o + 64).reshape(n, 2 + w).astype(np.int64)
        code = a[:, 0] | (a[:, 1] << 8)
        inten = sum(a[:, 2 + j] << (8 * j) for j in range(w))
        if w == 4:                          # top bit = flag on the strongest point (detector saturation)
            inten = inten & 0x7FFFFFFF
        inten = inten.astype(float)
        scans.append((code / 20.0, inten))
        bpc[k] = inten.max()
    got = np.array([s[1].sum() for s in scans])
    if not np.array_equal(got, tic):
        bad = int((got != tic).sum())
        raise RawFormatError(f"{os.path.basename(path)}: {bad} of {len(tic)} scans do not reproduce the "
                             "stored TIC - this file's layout is not one the reader knows. "
                             "Convert it with msconvert and use the mzML.")
    allmz = np.concatenate([s[0] for s in scans if len(s[0])]) if any(len(s[0]) for s in scans) else np.array([0.0])
    inst = "LCMS-2020" if any("LCMS2020" in p for p in c.paths) else "Shimadzu LC-MS"
    return RawRun(path, os.path.splitext(os.path.basename(path))[0], "Shimadzu", inst, False,
                  rt, tic, bpc, (float(np.floor(allmz.min())), float(np.ceil(allmz.max()))), "+",
                  scans, _sz_uv(c), lambda s: s, dict(_sz_meta(c), instrument=inst))


# --------------------------------------------------------------------------------------
# SCIEX .wiff + .wiff.scan
# --------------------------------------------------------------------------------------
_SX_MSG = re.compile(rb"\x0a\x12\x09.{8}\x11.{8}", re.S)
_SX_ESC = np.zeros(256, bool)
_SX_ESC[[0x7C, 0x7D, 0x7E, 0xFC, 0xFD, 0xFE]] = True
_SX_W = {0x7C: 1, 0x7D: 2, 0x7E: 4, 0xFC: 1, 0xFD: 2, 0xFE: 4}


def scan_file_for(wiff_path):
    """The .wiff.scan that belongs to a .wiff, or None."""
    for cand in (wiff_path + ".scan", wiff_path + ".SCAN",
                 re.sub(r"\.wiff$", "_wiff.scan", wiff_path, flags=re.I)):
        if os.path.exists(cand):
            return cand
    return None


def _sx_index(path):
    c = _CFB(path)
    samples, n = [], 1
    while c.has("SampleSubtree/Sample%d/Idx" % n):
        root = "SampleSubtree/Sample%d/" % n
        b = c.read(root + "Idx")[32:]
        k = len(b) // 54
        rt = np.array([struct.unpack_from("<d", b, 54 * i + 8)[0] for i in range(k)]) / 60000.0
        tic = np.array([struct.unpack_from("<d", b, 54 * i + 18)[0] for i in range(k)])
        has = np.array([struct.unpack_from("<I", b, 54 * i)[0] for i in range(k)]) > 0
        dt = struct.unpack_from("<d", c.read(root + "TDCInfo"), 32)[0]
        name = "sample%d" % n
        if c.has(root + "SampleDABE/DATA"):
            d = c.read(root + "SampleDABE/DATA")
            nb, = struct.unpack_from("<H", d, 36)
            name = d[38:38 + nb].decode("utf-16le", "replace") or name
        samples.append({"name": name, "rt": rt, "tic": tic, "has": has, "dt": dt})
        n += 1
    if not samples:
        raise RawFormatError(f"{os.path.basename(path)}: no samples found in the .wiff")
    inst = "X500R QTOF" if b"X\x005\x000\x000" in c.d else "SCIEX TOF"
    return samples, inst


def _sx_scans(scanfile):
    """Every scan in the .wiff.scan, in file order: (calibration, bin positions, intensities)."""
    with open(scanfile, "rb") as f:
        buf = f.read()
    a8 = np.frombuffer(buf, "u1")
    starts = [m.start() for m in _SX_MSG.finditer(buf)] + [len(buf) + 2]
    scans = []
    for i, p in enumerate(starts[:-1]):
        hit = None
        for back in (3, 2, 1):
            try:
                n, q = _varint(buf, p - back)
                if q != p or buf[p + n:p + n + 4] != b"\xff\xff\xff\xff":
                    continue
                fl = list(_fields(buf, p, p + n))
                if all(f in (1, 2) and w == 2 for f, w, _ in fl):
                    hit = (n, fl)
                    break
            except Exception:
                pass
        if hit is None:
            continue                         # the byte pattern occurred inside scan data
        n, fl = hit
        cal, seek = None, []
        for f, _w, v in fl:
            if f == 1:
                cal = (struct.unpack("<d", v[1:9])[0], struct.unpack("<d", v[10:18])[0])
            else:
                seek.append([x[2] for x in _fields(v)])
        pay = p + n
        pos0, = struct.unpack_from("<I", buf, pay + 4)
        seg = a8[pay + 8:starts[i + 1] - 1]
        # run-length coded sparse histogram: bytes < 0x80 are intensities, >= 0x80 are runs of
        # empty bins; 7C/7D/7E and FC/FD/FE introduce a 1/2/4-byte value of either kind
        tok = np.ones(len(seg), bool)
        val = seg.astype(np.int64)
        skip = seg >= 0x80
        free = 0
        for j in np.nonzero(_SX_ESC[seg])[0]:
            if j < free:
                continue
            w = _SX_W[int(seg[j])]
            if j + w >= len(seg):
                break
            val[j] = int.from_bytes(seg[j + 1:j + 1 + w].tobytes(), "little")
            tok[j + 1:j + 1 + w] = False
            free = j + 1 + w
        ff = np.nonzero(tok & (seg == 0xFF))[0]
        end = ff[0] if len(ff) else len(seg)
        ts = tok[:end]
        v, sk = val[:end][ts], skip[:end][ts]
        v = np.where(sk & (seg[:end][ts] < 0xFC), v - 0x80, v)
        binpos = pos0 // 4 + np.concatenate(([0], np.cumsum(np.where(sk, v, 1))[:-1]))
        bytepos = np.nonzero(ts)[0] + 8
        for uoff, boff in seek:              # the file's own seek table must agree
            k = np.searchsorted(bytepos, boff)
            if k < len(bytepos) and bytepos[k] == boff and binpos[k] * 4 != uoff:
                raise RawFormatError("scan data does not line up with the file's own index")
        keep = ~sk & (v > 0)
        scans.append((cal, binpos[keep], v[keep].astype(float)))
    return scans


def _sx_spectrum(scan, dt):
    """Profile points with one zero either side of each run of occupied bins, placed where
    msconvert places them (bit for bit), so everything downstream of the reader sees the
    same arrays as it did from mzML. With d = a*4*dt, a step of one bin at m/z m is
    2*sqrt(m)*d + d*d; the zero after a run is its last point plus that step, the zero
    before a run its first point minus it. A single empty bin between two runs holds only
    the zero after the first run."""
    (a, t0), bins, inten = scan
    if not len(bins):
        return np.empty(0), np.empty(0)
    mz = (a * (bins * 4 * dt - t0)) ** 2
    d = a * 4 * dt
    step = 2 * np.sqrt(mz) * d + d * d
    brk = np.nonzero(np.diff(bins) > 1)[0] + 1
    starts, ends = np.r_[0, brk], np.r_[brk, len(bins)]
    out_m, out_i = [], []
    for s, e in zip(starts, ends):
        if s > 0 and bins[s] - bins[s - 1] > 2:          # room for a leading zero of its own
            out_m.append(np.array([mz[s] - step[s]])); out_i.append(np.zeros(1))
        out_m.append(mz[s:e]); out_i.append(inten[s:e])
        if e < len(bins):
            out_m.append(np.array([mz[e - 1] + step[e - 1]])); out_i.append(np.zeros(1))
    return np.concatenate(out_m), np.concatenate(out_i)


def _read_wiff(path):
    scanfile = scan_file_for(path)
    if not scanfile:
        raise RawFormatError(f"{os.path.basename(path)} needs its .wiff.scan file next to it - "
                             "the spectra live in that file")
    samples, inst = _sx_index(path)
    scans = _sx_scans(scanfile)
    runs, pos = [], 0
    for s in samples:
        m = int(s["has"].sum())
        part = scans[pos:pos + m]
        pos += m
        got = np.array([x[2].sum() for x in part])
        if len(part) != m or not np.array_equal(got, s["tic"][s["has"]]):
            raise RawFormatError(f"{s['name']}: decoded scans do not reproduce the stored TIC - "
                                 "MS/MS, IDA or a layout the reader does not know. "
                                 "Convert it with msconvert and use the mzML.")
        rt, tic, dt = s["rt"][s["has"]], s["tic"][s["has"]], s["dt"]
        bpc = np.array([x[2].max() if len(x[2]) else 0.0 for x in part])
        lo = min(((x[0][0] * (x[1][0] * 4 * dt - x[0][1])) ** 2 for x in part if len(x[1])), default=0.0)
        hi = max(((x[0][0] * (x[1][-1] * 4 * dt - x[0][1])) ** 2 for x in part if len(x[1])), default=0.0)
        runs.append(RawRun(path, s["name"], "SCIEX", inst, True, rt, tic, bpc,
                           (float(round(lo, -1)), float(round(hi, -1))), "+", part, {},
                           (lambda sc, dt=dt: _sx_spectrum(sc, dt)),
                           {"sample_name": s["name"], "instrument": inst}, dt))
    if pos != len(scans):
        raise RawFormatError(f"{os.path.basename(scanfile)} holds {len(scans) - pos} scans the "
                             ".wiff does not account for (MS/MS or several experiments?)")
    return runs


# --------------------------------------------------------------------------------------
# Public entry points
# --------------------------------------------------------------------------------------
_CACHE: dict = {}


def is_raw(path):
    return str(path).split("#")[0].lower().endswith(RAW_EXTENSIONS)


def _load(path):
    st = os.stat(path)
    key = [st.st_mtime_ns, st.st_size]
    if path.lower().endswith(".wiff"):
        sf = scan_file_for(path)
        if sf:
            s2 = os.stat(sf)
            key += [s2.st_mtime_ns, s2.st_size]
    hit = _CACHE.get(path)
    if hit and hit[0] == key:
        return hit[1]
    runs = [_read_lcd(path)] if path.lower().endswith(".lcd") else _read_wiff(path)
    if len(_CACHE) >= 4:                     # decoded QTOF files are large; keep only a few
        _CACHE.pop(next(iter(_CACHE)))
    _CACHE[path] = (key, runs)
    return runs


def list_samples(path):
    """Names of the samples (injections) in a raw file. One for .lcd, one or more for .wiff."""
    return [r.run_id for r in _load(str(path).split("#")[0])]


def open_raw(path):
    """Open 'file.lcd', 'file.wiff', or 'file.wiff#N' for the N-th sample (1-based)."""
    base, _, n = str(path).partition("#")
    runs = _load(base)
    if n:
        i = int(n) - 1
        if not 0 <= i < len(runs):
            raise RawFormatError(f"{os.path.basename(base)} has {len(runs)} sample(s), not {n}")
        return runs[i]
    return runs[0]


def expand(path):
    """'Combined.wiff' -> ['Combined.wiff#1', 'Combined.wiff#2', ...] when it holds several
    samples; anything else comes back as [path]. A refused file comes back as [path], so the
    caller's own open reports the reason."""
    path = str(path)
    if "#" in path or not path.lower().endswith(".wiff"):
        return [path]
    try:
        n = len(list_samples(path))
    except Exception:
        return [path]
    return [path] if n == 1 else [f"{path}#{k}" for k in range(1, n + 1)]


def list_inputs(folder, notes=None):
    """Every sample in a folder, raw files first.

    An mzML with the same name as a raw file that reads fine is the same run twice and is
    skipped; an mzML next to a raw file the reader REFUSES is used instead of it - that is
    the msconvert fallback working as intended."""
    names = sorted(os.listdir(folder))
    out, raw_ok = [], set()
    for f in names:
        p = os.path.join(folder, f)
        if not f.lower().endswith(RAW_EXTENSIONS) or not os.path.isfile(p):
            continue
        stem = os.path.splitext(f)[0].lower()
        mz = [g for g in names if g.lower() == stem + ".mzml"]
        try:
            list_samples(p)
            raw_ok.add(stem)
            out += expand(p)
        except Exception as e:
            if mz:
                if notes is not None:
                    notes.append(f"{f}: not readable directly ({e}); using {mz[0]} instead")
            else:
                out.append(p)                 # listed, so its refusal is reported
    for f in names:
        if f.lower().endswith(".mzml"):
            stem = os.path.splitext(f)[0].lower()
            if stem in raw_ok:
                if notes is not None:
                    notes.append(f"{f}: same run as the raw file next to it - using the raw file")
                continue
            out.append(os.path.join(folder, f))
    return out


if __name__ == "__main__":
    for p in sys.argv[1:]:
        try:
            for k, name in enumerate(list_samples(p), 1):
                r = open_raw(f"{p}#{k}")
                uv = ", ".join(f"{w} nm" for w in r.uv()) or "none"
                print(f"{os.path.basename(p)}#{k}  {name}: {r.vendor} {r.instrument}, "
                      f"{'profile' if r.profile else 'centroid'}, {len(r.rt)} scans, "
                      f"{r.rt[0]:.2f}-{r.rt[-1]:.2f} min, m/z {r.scan_window[0]:.0f}-{r.scan_window[1]:.0f}, "
                      f"UV: {uv}  [self-check passed]")
        except (RawFormatError, OSError) as e:
            print(f"{os.path.basename(p)}: REFUSED - {e}")
