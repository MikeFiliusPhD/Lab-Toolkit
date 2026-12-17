#!/usr/bin/env python3
"""
lcms_fig.py  -  publication figures from LC-MS raw data (mzML)

Pipeline per sample:
  mzML  ->  TIC  ->  auto-detected peak(s)  ->  summed m/z spectrum over the peak
        ->  charge-state assignment  ->  deconvoluted (zero-charge) mass spectrum
        ->  annotated 3-panel figure  +  summary table  +  CSV data for each panel

Reads the raw files directly: Shimadzu .lcd (MS + UV) and SCIEX .wiff + .wiff.scan, through
raw_reader.py, which was checked point for point against msconvert and chromConverter.
mzML from ProteoWizard msconvert still works, as the fallback for files the reader refuses.

UV comes straight out of the .lcd. For mzML input it comes from a LabSolutions ASCII export
(.txt) or a _UV.csv next to the mzML, as before.

UV (Shimadzu): a LabSolutions ASCII export (.txt) with the same name as the mzML is picked up
automatically and adds a UV panel with area-% purity (cross-checked against LabSolutions' own table).

Modes: "peptide" (charge ladder -> deconvolution) or "small" (m/z with [M+H]+, [M+Na]+ ... labels),
chosen automatically from the mass you give (> 2500 Da = peptide) or from the spectrum.

Usage
  python lcms_fig.py config.toml
  python lcms_fig.py run.lcd --mass 10751.40 --name S1               (quick mode)
  python lcms_fig.py Combined.wiff#2                                (2nd sample in a .wiff)
  python lcms_fig.py 8132.mzML --uv 8132.txt                        (small molecule + UV)

Requires Python >= 3.11 with numpy, scipy, matplotlib, lxml.
"""

from __future__ import annotations   # keeps list[...] hints working on Python 3.8
import argparse
import base64
import csv
import glob
import json
import math
import os
import re
import sys
import zlib

# tomllib is standard library only from Python 3.11. Plenty of lab machines run an
# older Anaconda, and a TOML config file is an optional convenience - it has no business
# stopping the whole tool from starting. So: use whichever parser is present, and if
# neither is, carry on and say so only if someone actually asks for a config file.
try:
    import tomllib                                   # Python 3.11+
except ModuleNotFoundError:                          # pragma: no cover
    try:
        import tomli as tomllib                      # pip install tomli
    except ModuleNotFoundError:
        tomllib = None
from dataclasses import dataclass, field

import numpy as np

# numpy renamed trapz to trapezoid in 2.0 and kept no alias going backwards, so a
# machine on numpy 1.x (any Anaconda from before 2024) has trapz and not trapezoid.
# Bind whichever exists once, here, rather than guessing the lab's numpy version.
_trapz = getattr(np, "trapezoid", None) or np.trapz

try:                                   # only needed for mzML input; raw files need no lxml
    from lxml import etree
except ImportError:
    etree = None
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_widths

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import raw_reader as RR  # noqa: E402

PROTON = 1.007276
NS = "{http://psi.hupo.org/ms/mzml}"

# --------------------------------------------------------------------------------------
# Defaults (everything here can be overridden in the TOML config)
# --------------------------------------------------------------------------------------
VERSION = "1.23 (2026-11-17)"

DEFAULTS = {
    "output": {
        "dir": "figures",
        "formats": ["pdf", "png"],
        "dpi": 600,
        "export_data": True,          # CSV of every panel (for GraphPad/Excel)
    },
    "style": {
        "page": "a4",                 # "a4", "letter" or "none" (then width_mm/height_mm are used)
        "orientation": "portrait",
        "margin_mm": 20,
        "width_mm": 85,               # only when page = "none". ACS single column ~ 85 mm
        "height_mm": 125,
        "show_method": True,          # method / instrument line above the panels
        "show_provenance": False,     # add the settings used, so the figure can be reproduced
        "method_text": "",            # anything extra for it (the gradient, usually)
        "show_area_table": True,      # MS area % of the deconvoluted species
        "show_uv_table": True,        # RT / area % / identification of the UV peaks
        "area_min_pct": 5.0,          # species below this MS area % are collapsed into one
                                      # "other" row instead of being listed separately
        "area_show_match": True,      # the "Likely" column in both tables
        "show_uv": True,              # draw the UV panel at all
        "show_tic": True,             # draw the chromatogram (TIC/BPC) panel
        "uv_overlay_others": False,   # draw the other UV channels behind the purity one.
                                      # Purity always comes from one channel: overlaying is
                                      # for context, not a second number.
        "show_deconv": True,          # the deconvoluted-mass panel (peptide mode)
        "panel_mm": 42,               # natural height of one panel on a page, mm
        "layout": "stacked",          # "stacked" (3 rows) or "grid" (TIC on top, spectra side by side)
        "font": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font_size": 7,
        "line_width": 0.6,
        "color": "#1a1a1a",
        # Blue marks what the figure is ABOUT - the main peak, its window, its
        # charge labels. Red is reserved for things that need looking at: a mass
        # that does not match, a peak that failed assignment. Red used to mark the
        # main peak, which both read as a warning and, when the wrong peak was
        # chosen, drew the eye to the error.
        "accent": "#1D6FD0",          # main peak, its charge labels, its mass
        "window_color": "#3b6ea8",    # shaded TIC window - same family
        "problem_color": "#c0392b",   # only for something that is wrong
        "satellite_color": "#5d6d7e",
        "normalize": True,            # y axes as relative intensity (%)
        "tic_smooth_s": 1.0,          # display-only smoothing of the TIC, in seconds (0 = raw).
                                      # Areas and windows always use the raw trace.
        "tic_bounds_smooth_s": 1.0,   # smoothing used to FIND peak edges, in seconds. Areas are
                                      # still integrated on the raw trace; this only stops the
                                      # edge walk from stopping at scan-to-scan noise.
        "peak_valley_rise": 0.03,     # the trace must climb this fraction of peak height above
                                      # its lowest point for the edge walk to call it a valley
        "panel_labels": ["A", "B", "C"],
        "titles": False,              # small titles above panels
        "label_charges": True,
        "charge_label": "paper",      # "paper" -> bold "717.7" with a bold "+15" in charge_color under it
                                      # (default); "mz_ion" -> "717.7\n[M+15H]15+" (lab journal);
                                      # "z" -> "15+";  "z_mz" -> "15+\n717.7"
        "charge_color": "#D62728",    # the "+15" of the "paper" ion labels
        "mass_decimals": 1,
        "show_result_box": True,      # calc / found / delta text in panel C
        "mark_other_tic_peaks": False,
        "uv_label_peaks": False,      # RT + area % on every integrated UV peak (off -> only the main peak)
        "uv_show_integration": True,  # shade integrated UV peaks, draw baseline
        "show_impurities": True,      # extra row: MS spectrum under each UV impurity + likely explanation
        "label_satellites": True,     # mass labels on satellite peaks in panel C
        "show_peak_extent": False,    # pale band on the TIC giving the peak foot to foot, behind
                                      # the solid FWHM band. Off by default: the foot is taken at
                                      # 1 % of peak height, so on a tailing peak the band runs far
                                      # past where the peak visibly ends and over-claims. The line
                                      # saying what the shading means does the same job honestly.
        "label_ms_window": True,      # the line on the TIC saying what the shading means
        "label_min_pct": 5.0,         # label every ion above this % of the base peak. On a pure
                                      # compound there is nothing real below 5 % and labelling it
                                      # only adds clutter; on a crude, lower it to see the junk.
        "label_assignments": True,
        "deconv_delta": False,        # lab journal: "Δ +17.0" under each side mass in the deconvoluted panel    # "(+Na)", "(−K/Q)" ... under those labels: on for lab journal, off for papers
    },
    "processing": {
        "mode": "auto",               # "auto", "peptide" (deconvolution) or "small" (m/z with adduct labels)
        "uv_channel": "auto",         # wavelength used for purity; "auto" = the channel whose background
                                      # comes off cleanest (on a tie 214 nm). 254 used to be the fixed default:
                                      # on peptide A the peptide barely absorbs there and the gradient became "peaks"
        "uv_range": "auto",           # [start, end] min to integrate; auto = after void (2 min) to 1 min before end
        "uv_void_min": 2.00,          # the first minutes are injection solvent unless the compound is
                                      # shown to be in them. Dropping this to 0.30 and making exclusion
                                      # conditional on finding the mass got it backwards: with no MW
                                      # typed, nothing was excluded and the DMF front was crowned as
                                      # the product at 71 %.
        "uv_solvent_front": "mass",   # "mass" = if none of the compound elutes in the first
                                      # uv_solvent_front_min, start integrating after it; if some
                                      # does, integrate the whole run. "off" = never move the start
        "uv_baseline": "als",         # "als" estimate it | "blank" measure it | "flat" | "off"
        "uv_blank_then_als": False,   # chasing a blank with ALS rang off the blank's own
                                      # injection step and made library L 254 nm far worse
        "uv_max_valley": 0.05,        # between peaks the trace must come back to within this
                                      # fraction of the tallest peak, or the background was not
                                      # really removed and the peaks are pedestal
        "uv_min_snr": 50.0,           # below this the baseline contributes more area than the
                                      # sample and the purity is reported as unreliable
        "uv_front_warn_pct": 10.0,    # warn when this much of the compound is before the window
                                      # starts. The window is never moved automatically - the box
                                      # on screen is always the range actually integrated.
        # NB the front length is uv_void_min above - the same number the Integrate box
        # edits. It was briefly a second setting, which is how two numbers that must
        # agree start disagreeing.
        "uv_saturation_ratio": 2.0,   # flag the main peak when its apex is this many times
                                      # blunter than its own FWHM implies (a clean peak is ~1)
        "uv_threshold_on": "height",  # "height" (what LabSolutions reports) or "area"
        "uv_min_area_pct": 0.5,       # ignore UV peaks below this share of the total peak area
        "uv_detect_floor": 0.001,     # a peak must rise this far above the noise to be a candidate
        "adduct_min_rel": 0.05,       # only label adducts at least this tall relative to the
                                      # base peak; small sodium peaks are rarely worth the ink
        "impurity_min_pct": 0.5,      # UV impurities >= this area % (never below uv_min_area_pct)
        "max_impurities": 3,
        "impurity_ion_min_rel": 0.02, # ions >= 2 % of the impurity's base peak (after background subtraction)
        "trace": "TIC",               # "TIC" or "BPC"
        "peak_basis": "auto",         # which trace locates the main peak:
                                      #   "auto" = the UV peak when the sample has UV, else the MS trace
                                      #   "uv"   = always the UV peak (the MS window follows it)
                                      #   "ms"   = always the MS trace, even when UV is present
        "valley_depth": 0.5,          # two maxima are one peak unless the valley between them
                                      # drops below this fraction of the smaller apex
        "ms_range": "auto",           # [start, end] min to look for MS peaks in; "auto" = whole run.
                                      # Use it to keep the column wash out of the peak list.
        "tic_min_prominence": 0.05,   # fraction of max TIC
        "peak_window": "fwhm",        # "fwhm" or a fraction of apex height, e.g. 0.3
        "process_peaks": "main",      # "main" or "all" (one figure per detected peak)
        "z_min": 3,
        "z_max": 50,
        "mass_search": [500, 60000],  # used when no calculated mass is given
        "search_window": 1500,        # +/- Da around calc. mass to look for the main species
        "mass_window": 1000,          # +/- Da shown in the deconvoluted panel
        "min_charge_rel": 0.03,       # charge state must reach this fraction of base peak
        "deconv_smoothing_da": "auto",
        "satellite_min_rel": 0.05,    # satellites labelled above this fraction of main peak
        "delta_tolerance_da": "auto", # matching satellites to the delta list
        "max_satellites": 6,
    },
}

# v1.30: no built-in list of names. Satellites and impurities are reported as a mass
# difference to the main compound; a name is only given from shifts the user typed
# (the "deltas" list in the config / the table on screen). The old list (+Na, +tBu,
# +Trt, amino-acid residues ...) named peaks by guess.
DEFAULT_DELTAS = []


def deep_update(base: dict, new: dict) -> dict:
    out = {k: (dict(v) if isinstance(v, dict) else v) for k, v in base.items()}
    for k, v in (new or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = deep_update(out[k], v)
        else:
            out[k] = v
    return out


# --------------------------------------------------------------------------------------
# mzML reader (no pyteomics needed; streams the file so large .wiff conversions are fine)
# --------------------------------------------------------------------------------------
@dataclass
class Run:
    path: str
    run_id: str
    instrument: str
    vendor: str
    profile: bool
    rt: np.ndarray            # minutes
    tic: np.ndarray
    bpc: np.ndarray
    keep: list = field(default_factory=list)   # spectrum indices in file order (MS1 only)
    scan_window: tuple = (None, None)
    polarity: str = "+"
    raw: object = None        # raw_reader.RawRun when the file was read directly, else None


def _decode(bda):
    names = {c.get("name") for c in bda.findall(NS + "cvParam")}
    raw = base64.b64decode(bda.find(NS + "binary").text or "")
    if "zlib compression" in names and raw:      # an empty scan is written as zero bytes,
        raw = zlib.decompress(raw)                # which zlib refuses to decompress
    dtype = np.float64 if "64-bit float" in names else np.float32
    kind = "mz" if "m/z array" in names else "int" if "intensity array" in names else "other"
    return kind, np.frombuffer(raw, dtype=dtype).astype(np.float64)


def _cv(el):
    return {c.get("name"): c for c in el.iter(NS + "cvParam")}


def read_header(path: str) -> Run:
    """Pass 1: metadata + chromatogram from spectrum headers (no binary decoding).

    Raw vendor files (.lcd, .wiff, 'file.wiff#2') are read directly by raw_reader and
    self-checked against the TIC the instrument stored; everything else is mzML."""
    if RR.is_raw(path):
        r = RR.open_raw(path)
        return Run(path, r.run_id, r.instrument, r.vendor, r.profile, r.rt, r.tic, r.bpc,
                   list(range(len(r.rt))), r.scan_window, r.polarity, raw=r)
    if etree is None:
        raise RuntimeError("reading mzML needs the lxml package (pip install lxml); "
                           "raw .lcd / .wiff files do not")
    run_id, instrument, vendor = os.path.basename(path), "unknown", "unknown"
    rts, tics, bpcs, keep, modes = [], [], [], [], []
    swin = [None, None]
    pol = "+"
    idx = -1
    for _, el in etree.iterparse(path, events=("end",), tag=(NS + "run", NS + "instrumentConfiguration",
                                                           NS + "sourceFile", NS + "spectrum")):
        tag = el.tag[len(NS):]
        if tag == "sourceFile":
            names = " ".join(_cv(el))
            vendor = "SCIEX" if ("WIFF" in names or "SCIEX" in names) else "Shimadzu" if "Shimadzu" in names else vendor
        elif tag == "instrumentConfiguration":
            for c in el.findall(NS + "cvParam"):
                if c.get("name") not in ("instrument serial number",):
                    instrument = c.get("name")
                    break
        elif tag == "run":
            # pwiz XML-escapes characters that can't start an XML id, e.g. a leading
            # digit becomes "_x0038_". Put them back.
            rid = el.get("id") or run_id
            run_id = re.sub(r"_x([0-9A-Fa-f]{4})_", lambda m: chr(int(m.group(1), 16)), rid)
        elif tag == "spectrum":
            idx += 1
            p = _cv(el)
            lvl = int(p["ms level"].get("value")) if "ms level" in p else 1
            # Shimadzu single-quad/LCMS files come through pwiz as "ms level 0": treat 0 and 1 as MS1
            if lvl <= 1:
                st = p["scan start time"]
                t = float(st.get("value"))
                if st.get("unitName") == "second":
                    t /= 60.0
                rts.append(t)
                tics.append(float(p["total ion current"].get("value")) if "total ion current" in p else np.nan)
                bpcs.append(float(p["base peak intensity"].get("value")) if "base peak intensity" in p else np.nan)
                modes.append("profile spectrum" in p)
                keep.append(idx)
                if "negative scan" in p:
                    pol = "-"
                if swin[0] is None and "scan window lower limit" in p:
                    swin = [float(p["scan window lower limit"].get("value")), float(p["scan window upper limit"].get("value"))]
            el.clear()
            continue
        # don't clear run (it contains the spectra) until the end
    rt, tic, bpc = np.array(rts), np.array(tics), np.array(bpcs)
    run = Run(path, run_id, instrument, vendor, bool(np.mean(modes) > 0.5) if modes else True, rt, tic, bpc, keep,
              tuple(swin), pol)
    if np.isnan(tic).any() or np.isnan(bpc).any():   # fall back to computing from the data
        tic2, bpc2 = [], []
        for _, mz, it in iter_spectra(run, range(len(keep))):
            tic2.append(it.sum()); bpc2.append(it.max() if len(it) else 0)
        run.tic, run.bpc = np.array(tic2), np.array(bpc2)
    return run


def iter_spectra(run: Run, wanted):
    """Pass 2: decode only the wanted MS1 spectra (indices into run.rt), in file order."""
    wanted = set(int(w) for w in wanted)
    if run.raw is not None:
        for w in sorted(wanted):
            mz, it = run.raw.spectrum(w)
            yield w, mz, it
        return
    file_idx = {run.keep[w]: w for w in wanted}
    idx = -1
    for _, el in etree.iterparse(run.path, events=("end",), tag=NS + "spectrum"):
        idx += 1
        if idx in file_idx:
            arr = dict(_decode(b) for b in el.iter(NS + "binaryDataArray"))
            yield file_idx[idx], arr.get("mz", np.array([])), arr.get("int", np.array([]))
            if len(file_idx) and idx >= max(file_idx):
                el.clear()
                break
        el.clear()


# --------------------------------------------------------------------------------------
# Processing
# --------------------------------------------------------------------------------------
@dataclass
class TicPeak:
    apex: int
    lo: int          # the FWHM span: the scans averaged to make the mass spectrum
    hi: int
    area: float      # integrated over the FULL peak (foot to foot), not over lo..hi
    rel_area: float
    # The full extent, foot to foot. Kept so the figure can show both: a chemist reads
    # a shaded band as "the peak", but lo..hi is deliberately only its FWHM, which is
    # why the band looked like it was cutting a tailing peak in half.
    foot_lo: int = -1
    foot_hi: int = -1


def _foot(pk):
    """The peak foot to foot, falling back to the FWHM span for the synthetic peaks
    built by the fallback paths, which never had a foot measured."""
    lo = pk.foot_lo if getattr(pk, "foot_lo", -1) >= 0 else pk.lo
    hi = pk.foot_hi if getattr(pk, "foot_hi", -1) >= 0 else pk.hi
    return (int(lo), int(hi))


def find_tic_peaks(rt, trace, proc) -> list[TicPeak]:
    """Find the chromatographic peaks in the TIC/BPC and rank them by area.

    The baseline is fitted (ALS), not guessed at with a percentile: on a gradient run
    the TIC can ramp to 30 % of full scale by the end, and a flat baseline makes every
    peak sitting on the ramp look far larger than it is. Peak edges are then walked out
    to the neighbouring valleys rather than taken at a fixed fraction of peak height,
    which stops one peak swallowing its neighbours on a crowded trace.

    proc["ms_range"] limits where peaks may be found, so the column wash at the end of
    a run can be excluded. Peaks truncated by that limit are dropped, not reported.
    """
    if len(trace) == 0:
        raise ValueError("this file contains no MS1 spectra")
    yc = np.asarray(trace, float) - als_baseline(np.asarray(trace, float))
    # Smooth by TIME, not by a fixed number of scans. 1.5 scans is 0.22 s on a 0.15 s
    # cycle, which is nothing next to the +-3 % the TIC swings scan to scan - the walk
    # below then stops at the first noise dip. On SMMcK-217 that shaded 0.9 s of a 27 s
    # peak: 7 % of its area, which looked like the tool cutting the peak in half.
    step = float(np.median(np.diff(rt))) * 60.0 if len(rt) > 2 else 0.15
    sec = float(proc.get("tic_bounds_smooth_s", 1.0) or 0.0)
    sig = max(1.0, (sec / step) / 2.3548) if step > 0 else 1.5
    ys = gaussian_filter1d(np.clip(yc, 0, None), sig)

    rng = proc.get("ms_range", "auto")
    if rng in (None, "auto", ""):
        inside = np.ones(len(rt), bool)
    else:
        inside = (rt >= float(rng[0])) & (rt <= float(rng[1]))
        if not inside.any():
            raise ValueError(f"no scans between {rng[0]} and {rng[1]} min "
                             f"(this run is {rt[0]:.2f}-{rt[-1]:.2f} min)")
    i_in = np.where(inside)[0]
    hmax = ys[inside].max()
    if hmax <= 0:
        return [TicPeak(int(i_in[len(i_in) // 2]), int(i_in[0]), int(i_in[-1]), 0.0, 1.0)]

    pk, _ = find_peaks(np.where(inside, ys, 0),
                       prominence=proc["tic_min_prominence"] * hmax, distance=3)
    win = proc["peak_window"]
    rel_h = 0.5 if win == "fwhm" else float(win)

    spans = []
    for p in pk:
        h = ys[p]
        # Walk out to the real valley, not to the first scan that happens to tick up.
        # "Strictly decreasing" ends a peak at any wobble; a tailing peak is full of
        # them. Instead track the lowest point reached and keep going until the trace
        # climbs back a real fraction of the peak height above it - that is a valley,
        # everything smaller is noise.
        rise = float(proc.get("peak_valley_rise", 0.03)) * h

        def walk(start, direction):
            i = int(start)
            floor_ = ys[i]
            while True:
                j = i + direction
                if j < 0 or j >= len(ys) or not inside[j]:
                    return i
                v = ys[j]
                if v < floor_:
                    floor_ = v
                elif v > floor_ + rise:
                    return i            # climbed out of a genuine valley
                if v <= 0.01 * h:
                    return j            # down in the baseline
                i = j

        lo, hi = walk(p, -1), walk(p, +1)
        if lo <= i_in[0] + 1 or hi >= i_in[-1] - 1 or p <= i_in[0] + 2 or p >= i_in[-1] - 2:
            continue                       # cut off by the range edge: a ramp, not a peak
        spans.append([int(p), lo, hi])

    # Merge shoulders. Two maxima are only two peaks if the valley between them actually
    # comes down: if it stays above half the smaller apex, this is one asymmetric peak
    # with a shoulder, and splitting it would halve the area of a real compound.
    spans.sort(key=lambda t: t[0])
    merged = []
    for cur in spans:
        if merged:
            prev = merged[-1]
            between = ys[prev[0]:cur[0] + 1]
            floor_ = between.min() if len(between) else 0.0
            if (cur[1] <= prev[2] + 1
                    and floor_ > proc.get("valley_depth", 0.5) * min(ys[prev[0]], ys[cur[0]])):
                prev[1] = min(prev[1], cur[1])
                prev[2] = max(prev[2], cur[2])
                if ys[cur[0]] > ys[prev[0]]:
                    prev[0] = cur[0]
                continue
        merged.append(list(cur))

    peaks = []
    for apex, lo, hi in merged:
        h = ys[apex]
        slo = shi = int(apex)
        while slo > lo and ys[slo - 1] >= rel_h * h:
            slo -= 1
        while shi < hi and ys[shi + 1] >= rel_h * h:
            shi += 1
        peaks.append(TicPeak(int(apex), slo, shi,
                             float(_trapz(yc[lo:hi + 1], rt[lo:hi + 1])), 0.0,
                             int(lo), int(hi)))

    if not peaks:                          # nothing cleared the bar: fall back to the tallest
        j = int(np.argmax(np.where(inside, ys, 0)))
        peaks = [TicPeak(j, max(j - 2, 0), min(j + 2, len(rt) - 1), 1.0, 0.0)]

    tot = sum(p.area for p in peaks) or 1
    for p in peaks:
        p.rel_area = p.area / tot
    return sorted(peaks, key=lambda p: -p.area)


def summed_spectrum(run: Run, lo: int, hi: int):
    """Sum spectra lo..hi. Profile -> common uniform m/z grid. Centroid -> merged sticks."""
    mzs, ints = [], []
    for _, mz, it in iter_spectra(run, range(lo, hi + 1)):
        mzs.append(mz); ints.append(it)
    m = np.concatenate(mzs); v = np.concatenate(ints)
    if run.profile:
        step = np.median(np.concatenate([np.diff(x) for x in mzs if len(x) > 1]))
        step = max(step, 1e-4)
        grid = np.arange(m.min(), m.max() + step, step)
        # each spectrum has its own sampling: interpolate each onto the grid, then sum
        s = np.zeros_like(grid)
        for x, y in zip(mzs, ints):
            if len(x) < 2:
                continue
            # zero-filled profile: insert zeros where gaps are large so interp doesn't bridge them
            s += np.interp(grid, x, y, left=0, right=0) * ((grid >= x[0]) & (grid <= x[-1]))
        return grid, s
    key = np.round(m, 2)
    u, inv = np.unique(key, return_inverse=True)
    s = np.zeros(len(u)); np.add.at(s, inv, v)
    return u, s


def to_dense(mz, inten, profile, sigma_mz=0.3, step=0.01):
    """Return a uniformly sampled m/z trace (centroid sticks get Gaussian-broadened)."""
    if profile:
        return mz, inten
    grid = np.arange(mz.min() - 2, mz.max() + 2, step)
    s = np.zeros_like(grid)
    np.add.at(s, np.clip(((mz - grid[0]) / step).round().astype(int), 0, len(grid) - 1), inten)
    return grid, gaussian_filter1d(s, sigma_mz / step)


def score_matrix(x, y, masses, zs):
    return np.array([np.interp((masses + z * PROTON) / z, x, y, left=0, right=0) for z in zs])


def find_main_mass(x, y, proc, calc_mass, coarse_step):
    """Locate the dominant species. Coverage-weighted charge sum suppresses 2M / M/2 artefacts."""
    if calc_mass:
        lo, hi = calc_mass - proc["search_window"], calc_mass + proc["search_window"]
    else:
        lo, hi = proc["mass_search"]
    masses = np.arange(lo, hi, coarse_step)
    zs = np.arange(proc["z_min"], proc["z_max"] + 1)
    best, best_score = None, -1
    thr = proc["min_charge_rel"] * y.max()
    chunk = 20000
    for c0 in range(0, len(masses), chunk):
        M = masses[c0:c0 + chunk]
        V = score_matrix(x, y, M, zs)
        sig = V > thr
        # coverage: fraction of charges between first and last hit that are hits
        any_hit = sig.any(0)
        first = np.where(any_hit, sig.argmax(0), 0)
        last = np.where(any_hit, len(zs) - 1 - sig[::-1].argmax(0), 0)
        span = (last - first + 1).clip(1)
        cov = sig.sum(0) / span
        score = V.sum(0) * cov ** 2 * (sig.sum(0) >= 2)
        i = int(np.argmax(score))
        if score[i] > best_score:
            best_score, best = score[i], M[i]
    return best


def charge_table(x, y, mass, proc, half_window_da=5.0):
    """Per-charge envelope centroid -> mass. Returns list of dicts for observed charges."""
    rows = []
    thr = proc["min_charge_rel"] * y.max()
    for z in range(proc["z_min"], proc["z_max"] + 1):
        c = (mass + z * PROTON) / z
        w = np.abs(x - c) < half_window_da / z
        if w.sum() < 1:
            continue
        yy, xx = y[w], x[w]
        if yy.max() < thr:
            continue
        t = yy > 0.2 * yy.max()
        mzc = float((xx[t] * yy[t]).sum() / yy[t].sum())
        rows.append({"z": z, "mz_apex": float(xx[np.argmax(yy)]), "mz_centroid": mzc,
                     "intensity": float(yy.max()), "mass": z * (mzc - PROTON)})
    # keep the contiguous run of charges around the most intense one (drops stray hits)
    if rows:
        zs = [r["z"] for r in rows]
        zmax = rows[int(np.argmax([r["intensity"] for r in rows]))]["z"]
        keep = {zmax}
        for direction in (-1, 1):
            z = zmax + direction
            while z in zs or (z + direction in zs):          # allow one missing charge
                if z in zs:
                    keep.add(z)
                z += direction
        rows = [r for r in rows if r["z"] in keep]
    return rows


def deconvolute(x, y, zs, center, window, step, smooth_da, cov_thr_rel=0.01, cov_full=0.5):
    """Charge-summed zero-charge spectrum, weighted by the fraction of charge states that carry
    signal. A real species shows up in most charges; artefacts from assigning a peak the
    neighbouring charge (M·(z±1)/z) appear in only one and are suppressed."""
    masses = np.arange(center - window - 50, center + window + 50, step)
    V = score_matrix(x, y, masses, zs)
    if smooth_da > 0:
        V = gaussian_filter1d(V, smooth_da / step, axis=1)
    cov = (V > cov_thr_rel * y.max()).mean(0)
    S = V.sum(0) * np.clip(cov / cov_full, 0, 1) ** 2   # full weight once enough charges carry signal
    return masses, S


def peak_centroid(m, s, around, half=5.0, frac=0.2):
    sel = np.abs(m - around) < half
    i = np.argmax(np.where(sel, s, -np.inf))
    sel &= s > frac * s[i]
    return float(m[i]), float((m[sel] * s[sel]).sum() / s[sel].sum())


def match_delta(delta, deltas, tol):
    """Delta(s) within tolerance, closest first. Two candidates -> 'A/B' (ambiguous at this resolution)."""
    hits = []
    for name, d in deltas:
        for sign in ((1, -1) if name.startswith("±") else (1,)):
            err = abs(delta - sign * d)
            if err <= tol:
                lab = (("+" if sign > 0 else "−") + name[1:]) if name.startswith("±") else name
                hits.append((err, lab, sign * d))
    if not hits:
        return None, None
    hits.sort()
    if len(hits) > 1 and hits[1][0] - hits[0][0] < 0.5 * tol:
        return f"{hits[0][1]}/{hits[1][1].lstrip('+−')}", hits[0][2]
    return hits[0][1], hits[0][2]


def explain_by_observed(sats, tol):
    """Label satellites that are the sum of two other observed, already-matched shifts
    (e.g. +183.8 = +Lys/Gln (+127.7) and +tBu (+55.8); −256 = 2 × −Lys/Gln)."""
    known = [(s_["match_val"], s_["match"]) for s_ in sats if s_["match"]]
    for s_ in sats:
        best = None
        for i, (d1, n1) in enumerate(known):
            for d2, n2 in known[i:]:
                if abs(d1) >= abs(s_["delta"]) - 1 or abs(d2) >= abs(s_["delta"]) - 1:
                    continue
                err = abs(s_["delta"] - (d1 + d2))
                if err <= tol and (best is None or err < best[0]):
                    best = (err, f"2×({n1})" if n1 == n2 else f"{n1}, {n2}")
        if best is None:
            continue
        if s_["match"] is None or best[0] + 0.3 < s_.get("match_err", np.inf):
            s_["match"] = best[1]
    return sats


def find_satellites(m, s, main_mass, proc, deltas, tol, window, zs=()):
    sel = np.abs(m - main_mass) <= window
    main_h = s[np.argmin(np.abs(m - main_mass))]
    step = m[1] - m[0]
    pk, _ = find_peaks(np.where(sel, s, 0), height=proc["satellite_min_rel"] * main_h,
                       distance=max(1, int(4.0 / step)), prominence=0.02 * main_h)
    out = []
    for p in pk:
        if abs(m[p] - main_mass) < 4.0:
            continue
        # charge-misassignment artefacts of the main species sit at M*(z±1)/z
        if any(abs(m[p] - main_mass * (z + k) / z) < 6.0 for z in zs for k in (-1, 1)):
            continue
        _, cen = peak_centroid(m, s, m[p], half=3.0)
        d = cen - main_mass
        mt, mval = match_delta(d, deltas, tol)
        err = min((abs(d - sg * dd) for n, dd in deltas for sg in ((1, -1) if n.startswith("±") else (1,))),
                  default=np.inf)
        out.append({"mass": cen, "delta": d, "rel": float(s[p] / main_h), "match": mt,
                    "match_err": err if mt else np.inf, "match_val": mval})
    # v1.30: no combinations of two shifts ("+Lys/Gln, +tBu"): a satellite is its delta,
    # named only when it matches a shift the user listed
    out.sort(key=lambda r: -r["rel"])
    # Returns (kept, n_dropped_by_cap). The count is returned rather than discarded so
    # the figure can say "+3 more" instead of implying the sample is cleaner than it is.
    kept = out[: proc["max_satellites"]]
    return kept, len(out) - len(kept)


# --------------------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------------------
PAGE_MM = {"a4": (210.0, 297.0), "letter": (215.9, 279.4)}


def read_meta_txt(path):
    """Run metadata. From the raw file itself when it is one; otherwise <stem>_meta.txt as
    written by the old convert_uv.R route: key<TAB>value per line."""
    import os
    if RR.is_raw(path):
        try:
            return dict(RR.open_raw(path).meta)
        except Exception:
            return {}
    cand = os.path.splitext(path)[0]
    for p in (cand + "_meta.txt", cand.rsplit("_UV", 1)[0] + "_meta.txt"):
        if os.path.exists(p):
            out = {}
            for line in open(p, encoding="utf-8", errors="replace"):
                if "\t" in line:
                    k, v = line.rstrip("\n").split("\t", 1)
                    out[k.strip()] = v.strip()
            return out
    return {}


def method_lines(res, st):
    """Two or three lines of run / method information for the top of the figure."""
    meta = res.get("meta") or {}
    head = [res.get("name", "")]
    if res.get("calc_mass"):
        head.append(f"{res['calc_mass']:.4f} Da (mono.)")
    if meta.get("sample_name") and meta["sample_name"] not in head[0]:
        head.append(meta["sample_name"])
    bits = []
    inst = meta.get("instrument") or res.get("instrument")
    if inst:
        bits.append(str(inst))
    bits.append("ESI" + ("-" if res.get("polarity") == "-" else "+"))
    lo, hi = res.get("scan_lo"), res.get("scan_hi")
    if lo and hi:
        bits.append(f"m/z {lo:.0f}\u2013{hi:.0f}")
    uv = res.get("uv")
    if uv:
        chans = list((uv.get("all") or {}).keys()) or [uv.get("wl")]
        chans = [str(c) for c in chans if c]
        num = sorted(c for c in chans if c.replace(".", "", 1).isdigit())
        if num or chans:
            bits.append("UV " + ", ".join(num or chans) + (" nm" if num else ""))
    third = []
    for k, lab in (("flow", "flow"), ("column_temp", "col."), ("injection_volume", "inj."),
                   ("column", None), ("method", None)):
        if meta.get(k):
            third.append(f"{lab} {meta[k]}" if lab else str(meta[k]))
    if res.get("rt") is not None and len(res["rt"]):
        third.append(f"run {res['rt'][-1]:.1f} min")
    if meta.get("date"):
        third.append(str(meta["date"]))
    if st.get("show_provenance"):
        pr = res.get("provenance") or {}
        bits2 = [f"lcms_fig {VERSION}"] if "VERSION" in globals() else []
        for k, lab in (("peak_basis", "peak from"), ("uv_threshold_on", "UV by"),
                       ("uv_min_area_pct", "UV cut %"), ("tic_min_prominence", "MS prom."),
                       ("uv_channel", "nm")):
            if pr.get(k) not in (None, ""):
                bits2.append(f"{lab} {pr[k]}")
        if pr.get("rt_window"):
            bits2.append(f"peak {pr['rt_window']}")
        extra_prov = " \u00b7 ".join(bits2)
    else:
        extra_prov = ""
    extra = str(st.get("method_text", "") or "").strip()
    lines = [" \u00b7 ".join(x for x in [" ".join(head)] if x),
             " \u00b7 ".join(bits), " \u00b7 ".join(third)]
    if extra:
        lines.append(extra)
    if extra_prov:
        lines.append(extra_prov)
    return [x for x in lines if x.strip()]


def new_figure(st, ratios, method=None, ncols=1):
    """A figure on a real page with margins, optionally with a method header at the top."""
    page = str(st.get("page", "none")).lower()
    margin = float(st.get("margin_mm", 20))
    if page in PAGE_MM:
        W_mm, H_mm = PAGE_MM[page]
        if str(st.get("orientation", "portrait")).lower().startswith("land"):
            W_mm, H_mm = H_mm, W_mm
        left, right = margin / W_mm, 1 - margin / W_mm
        bottom, top = margin / H_mm, 1 - margin / H_mm
    else:
        W_mm, H_mm = float(st["width_mm"]), float(st["height_mm"])
        left, right, bottom, top = 0.16, 0.97, 0.07, 0.97
    fig = plt.figure(figsize=(W_mm / 25.4, H_mm / 25.4))
    if method:
        head_mm = 4.0 + 3.6 * len(method)
        fig.text(left, top, "\n".join(method), ha="left", va="top",
                 fontsize=st["font_size"] - 0.5, linespacing=1.45, color="#2b3038")
        fig.add_artist(plt.Line2D([left, right], [top - head_mm / H_mm + 0.004] * 2,
                                  color="#d7dbe0", lw=0.6, transform=fig.transFigure))
        top -= head_mm / H_mm
    if page in PAGE_MM:
        # don't stretch a short figure over a whole page: keep the panels at their natural
        # height, anchored to the top, and leave the rest of the sheet blank.
        natural_mm = sum(ratios) * float(st.get("panel_mm", 42)) + 9.0 * len(ratios)
        if natural_mm < (top - bottom) * H_mm:
            bottom = top - natural_mm / H_mm
    gs = fig.add_gridspec(len(ratios), ncols, height_ratios=ratios,
                          left=left, right=right, bottom=bottom, top=top, hspace=0.48)
    return fig, gs


def place_panel_letters(fig, axes, st):
    """A, B, C ... in the page margin, level with the top of each panel."""
    labels = panel_letters(st, len(axes))
    fig.canvas.draw()
    for ax, lab in zip(axes, labels):
        if not lab or ax is None:
            continue
        pos = ax.get_position()
        fig.text(max(pos.x0 - 0.062, 0.006), min(pos.y1 + 0.006, 0.995), lab,
                 fontweight="bold", fontsize=st["font_size"] + 1, va="bottom", ha="left")


def deconv_areas(m, s, main_mass, sats, half=6.0):
    """Integrate the deconvoluted peaks. A relative MS response, not a purity."""
    rows = [{"mass": main_mass, "delta": None, "match": "product"}]
    rows += [{"mass": q["mass"], "delta": q["delta"], "match": q.get("match")} for q in sats]
    for r in rows:
        w = np.abs(m - r["mass"]) <= half
        r["area"] = float(_trapz(np.clip(s[w], 0, None), m[w])) if w.any() else 0.0
    tot = sum(r["area"] for r in rows) or 1.0
    for r in rows:
        r["area_pct"] = 100 * r["area"] / tot
    return rows


def uv_table_rows(uv, imps):
    """The integrated UV peaks, with an identification where we have one."""
    byrt = {}
    for imp in (imps or []):
        q = imp.get("uv_peak") or {}
        top = (imp.get("ions") or [None])[0]
        if q and top and top.get("explanation"):
            byrt[round(float(q["rt"]), 3)] = top["explanation"]
    rows = []
    for q in (uv.get("peaks") or []):
        rows.append({"rt": float(q["rt"]), "area_pct": float(q.get("area_pct", 0.0)),
                     "match": "main" if q is uv.get("main")
                              else byrt.get(round(float(q["rt"]), 3), "")})
    rows.sort(key=lambda r: -r["area_pct"])
    return rows


def draw_uv_table(ax, rows, st, wl=None):
    """The UV peaks and their share of the total peak area."""
    ax.axis("off")
    show_match = bool(st.get("area_show_match", True))
    cells = [[f"{r['rt']:.2f}"] + ([strip_tex(r["match"]) if r.get("match") else ""] if show_match else [])
             + [f"{r['area_pct']:.2f}"] for r in rows[:6]]
    head = ["RT (min)"] + (["MS"] if show_match else []) \
        + [f"Area % {('at ' + str(wl) + ' nm') if wl else ''}".strip()]
    t = ax.table(cellText=cells, colLabels=head,
                 colWidths=([0.22, 0.46, 0.24] if show_match else [0.28, 0.30]),
                 cellLoc="left", bbox=[0.0, 0.22, 0.60 if show_match else 0.40, 0.78])
    t.auto_set_font_size(False)
    t.set_fontsize(st["font_size"] - 1.5)
    last = len(head) - 1
    for (row, colmn), cell in t.get_celld().items():
        cell.set_linewidth(0)
        cell.PAD = 0.02
        if colmn == last:
            cell.get_text().set_ha("right")
        if row == 0:
            cell.get_text().set_ha("right" if colmn == last else "left")
            cell.get_text().set_color("#5E6675")
            cell.visible_edges = "B"
            cell.set_linewidth(0.6)
            cell.set_edgecolor("#d7dbe0")
        elif row == 1:
            cell.get_text().set_fontweight("bold")
    ax.text(0.0, 0.10, "UV area % of the integrated peaks \u2014 this is the purity number.",
            transform=ax.transAxes, ha="left", va="top",
            fontsize=st["font_size"] - 2.5, color="#5E6675")


def table_axes(fig, cell, n):
    """One or two tables side by side in a single gridspec cell."""
    if n <= 1:
        return [fig.add_subplot(cell)]
    sub = cell.subgridspec(1, n, wspace=0.12)
    return [fig.add_subplot(sub[0, i]) for i in range(n)]


def draw_area_table(ax, rows, st):
    """The deconvoluted species and their share of the MS response.

    Species below area_min_pct are collapsed into a single "other" row rather than
    dropped, so the column still adds up to the whole.
    """
    ax.axis("off")
    d = st["mass_decimals"]
    show_match = bool(st.get("area_show_match", True))
    thr = float(st.get("area_min_pct", 0) or 0)
    keep = [r for r in rows if r["area_pct"] >= thr or r.get("match") == "product"]
    hidden = [r for r in rows if r not in keep]
    keep = keep[:6]
    cells = [[f"{r['mass']:.{d}f}",
              "\u2014" if r["delta"] is None else f"{r['delta']:+.{d}f}".replace("-", "\u2212")]
             + ([strip_tex(r["match"]) if r.get("match") else ""] if show_match else [])
             + [f"{r['area_pct']:.0f}"] for r in keep]
    if hidden:
        cells.append(["other", f"{len(hidden)} species"] + ([""] if show_match else [])
                     + [f"{sum(r['area_pct'] for r in hidden):.0f}"])
    head = ["Mass (Da)", "\u0394"] + (["Name"] if show_match else []) + ["MS area %"]
    widths = ([0.21, 0.15, 0.40, 0.16] if show_match else [0.26, 0.22, 0.20])
    t = ax.table(cellText=cells, colLabels=head,
                 colWidths=widths, cellLoc="left",
                 bbox=[0.0, 0.22, 0.56 if show_match else 0.40, 0.78])
    t.auto_set_font_size(False)
    t.set_fontsize(st["font_size"] - 1.5)
    last = len(head) - 1
    for (row, colmn), cell in t.get_celld().items():
        cell.set_linewidth(0)
        cell.PAD = 0.02
        if colmn == last:
            cell.get_text().set_ha("right")
        if row == 0:
            cell.get_text().set_ha("right" if colmn == last else "left")
            cell.get_text().set_color("#5E6675")
            cell.visible_edges = "B"
            cell.set_linewidth(0.6)
            cell.set_edgecolor("#d7dbe0")
        elif row == 1:
            cell.get_text().set_fontweight("bold")
        elif hidden and row == len(cells):
            cell.get_text().set_color("#5E6675")
    ax.text(0.0, 0.10, "MS area % is the relative response of the species listed, not a purity."
            + (f" Species below {thr:g} % are grouped." if hidden else ""),
            transform=ax.transAxes, ha="left", va="top",
            fontsize=st["font_size"] - 2.5, color="#5E6675")


def setup_style(st):
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": st["font"],
        "font.size": st["font_size"],
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.direction": "out", "ytick.direction": "out",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",   # editable text
        "axes.labelpad": 2,
    })


def declutter(ax, texts, pad_px=1.5, fixed=0, obstacles=()):
    """Resolve overlapping labels. The first `fixed` labels stay put; the others are moved
    up (or sideways if they would leave the axes) until they no longer overlap."""
    from matplotlib.text import Text
    fig = ax.figure
    fig.canvas.draw()
    ext = lambda t: Text.get_window_extent(t, r)        # text only, without the leader line
    r = fig.canvas.get_renderer()
    ax_bb = ax.get_window_extent(r)
    pt = 72 / fig.dpi
    placed = [ext(t) for t in texts[:fixed]]
    from matplotlib.transforms import Bbox
    for (ox, oy) in obstacles:                      # labelled peaks: thin box from baseline to apex
        (x_, y_top), (_, y_bot) = ax.transData.transform([(ox, oy), (ox, 0)])
        placed.append(Bbox([[x_ - 2, y_bot], [x_ + 2, y_top - 4]]))

    def hits(bb):
        return any(bb.x0 < b.x1 + pad_px and bb.x1 > b.x0 - pad_px and
                   bb.y0 < b.y1 + pad_px and bb.y1 > b.y0 - pad_px for b in placed)

    rest = sorted(texts[fixed:], key=lambda t: -t.xy[1])
    hidden = []
    for t in rest:
        x0, y0 = t.xyann
        w = ext(t).width * pt
        done = False
        for dy in np.arange(0, 90, 1.0):                 # prefer going up before going sideways
            for dx in (0, 0.55 * w, -0.55 * w, 1.05 * w, -1.05 * w):
                t.xyann = (x0 + dx, y0 + dy)
                bb = ext(t)
                if bb.y1 > ax_bb.y1 + 2 or bb.x1 > ax_bb.x1 or bb.x0 < ax_bb.x0:
                    continue
                if not hits(bb):
                    done = True
                    break
            if done:
                break
        if not done:
            t.set_visible(False)
            hidden.append(t.get_text().replace("\n", " "))
            continue
        if t.arrow_patch is not None:
            t.arrow_patch.set_visible(abs(t.xyann[0]) > 1 or t.xyann[1] > 5)
        placed.append(ext(t))
    return hidden


def ion_label(ax, mz, z, h, st, col, fs, linespacing=1.1):
    """One ion label in the spectrum. Returns (label, companion).

    "paper": the m/z in bold, with the charge (+z) in bold charge_color on the line below it,
    right above the peak. Two colours need two texts; the first carries both lines (the second
    left blank) so the de-cluttering sizes and moves it as one label, and sync_ion_labels() then
    puts the coloured charge back underneath wherever the label ended up.
    Any other style: one text, as before."""
    kw = dict(xytext=(0, 1.5), textcoords="offset points", ha="center", va="bottom",
              fontsize=fs, linespacing=linespacing)
    if st.get("charge_label") == "paper":
        t = ax.annotate(f"{mz:.1f}\n\u2007", (mz, h), color=col, fontweight="bold", **kw)
        c = ax.annotate(f"+{z}", (mz, h), color=st.get("charge_color", "#D62728"), fontweight="bold", **kw)
        return t, c
    zz = "" if z == 1 else str(z)
    if st.get("charge_label", "mz_ion") == "mz_ion":
        return ax.annotate(f"{mz:.1f}\n[M+{zz}H]$^{{{zz}+}}$", (mz, h), color=col, **kw), None
    txt = f"{z}+" if st["charge_label"] == "z" else f"{z}+\n{mz:.1f}"
    return ax.annotate(txt, (mz, h), color=st.get("accent", col), **kw), None


def sync_ion_labels(pairs):
    """After declutter(): move each coloured charge to where its label went, hide it with it."""
    for t, c in pairs:
        if c is not None:
            c.xyann = t.xyann
            c.set_visible(t.get_visible())


def panel_letters(st, n):
    pl = st["panel_labels"]
    if not pl:
        return [None] * n
    pl = list(pl)
    while len(pl) < n:
        pl.append(chr(ord(pl[-1]) + 1))
    return pl[:n]


def norm(y, on):
    return (100 * y / y.max(), "Rel. intensity (%)") if on else (y, "Intensity (counts)")


def _apply_x_range(fig, xr):
    """The time range zoomed to by hand, on every retention-time axis (UV, TIC)."""
    if not xr:
        return
    for a in fig.axes:
        if a.get_xlabel().startswith("Retention time"):
            a.set_xlim(float(xr[0]), float(xr[1]))


def make_figure(res, cfg, out_base):
    st, proc = cfg["style"], cfg["processing"]
    setup_style(st)
    uv = res.get("uv") if st.get("show_uv", True) else None
    deconv = bool(st.get("show_deconv", True))
    tic = bool(st.get("show_tic", True))
    areas = res.get("areas") if st.get("show_area_table") else None
    uvrows = (uv_table_rows(uv, res.get("impurities")) if (uv and st.get("show_uv_table")) else None)
    ntab = (1 if areas else 0) + (1 if uvrows else 0)
    head = method_lines(res, st) if st.get("show_method") else None
    on_page = str(st.get("page", "none")).lower() in PAGE_MM
    axU = axT = None
    if st["layout"] == "grid":
        ratios = ([1, 1, 1.3] if uv else [1, 1.3])
        fig, gs = new_figure(st, ratios, head, ncols=2)
        r0 = 1 if uv else 0
        if uv:
            axU = fig.add_subplot(gs[0, :])
        axA, axB, axC = fig.add_subplot(gs[r0, :]), fig.add_subplot(gs[r0 + 1, 0]), fig.add_subplot(gs[r0 + 1, 1])
    else:
        ratios = (([1.0] if uv else []) + ([0.85] if tic else []) + [1.15]
                  + ([1.15] if deconv else []) + ([0.6] if ntab else []))
        if not on_page:
            st = dict(st, height_mm=st["height_mm"] * (1.3 if uv else 1.0) * (1.18 if areas else 1.0))
        fig, gs = new_figure(st, ratios, head)
        i = 0
        if uv:
            axU = fig.add_subplot(gs[0]); i = 1
        axA = None
        if tic:
            axA = fig.add_subplot(gs[i]); i += 1
        axB = fig.add_subplot(gs[i]); i += 1
        axC = None
        if deconv:
            axC = fig.add_subplot(gs[i]); i += 1
        if ntab:
            axT = table_axes(fig, gs[i], ntab)
    labels_uv = draw_uv_panel(axU, uv, st) if uv else []
    lw, col, acc = st["line_width"], st["color"], st["accent"]

    # ---- A: chromatogram
    rt = res["rt"]
    if axA is not None:
        draw_tic(axA, res, st)
        yA, _ = norm(res["trace"], st["normalize"])
        if axU is not None:
            axA.sharex(axU)
        if st["mark_other_tic_peaks"]:
            for p in res["other_peaks"]:
                axA.annotate(f"{rt[p.apex]:.2f}", (rt[p.apex], yA[p.apex]), xytext=(0, 2),
                             textcoords="offset points", fontsize=st["font_size"] - 1.5,
                             ha="center", va="bottom", color=st["satellite_color"])

    # ---- B: m/z spectrum
    x, y = res["mz"], res["int"]
    yB, labB = norm(y, st["normalize"])
    if res["profile"]:
        axB.plot(x, yB, lw=lw * 0.7, color=col)
    else:
        axB.vlines(x, 0, yB, lw=lw * 0.7, color=col)
    labelsB = []
    ionpairsB = []                                # (label, coloured charge) - see ion_label()
    if st["label_charges"]:
        for r in res["charges"]:
            w = np.abs(x - r["mz_apex"]) < 0.5
            h = yB[w].max() if w.any() else 0
            t, c = ion_label(axB, r["mz_apex"], r["z"], h, {**st, "accent": acc}, col, st["font_size"] - 1.5)
            labelsB.append(t)
            ionpairsB.append((t, c))
    mzr = res.get("mz_range") or [x.min(), x.max()]
    _p = 0.03 * (mzr[1] - mzr[0])                 # a peak at the scan edge stays visible
    axB.set_xlim(mzr[0] - _p, mzr[1] + _p); axB.set_ylim(0, (yB.max()) * 1.15)
    axB.set_xlabel("m/z", style="italic"); axB.set_ylabel(labB)

    # ---- C: deconvoluted
    labelsC = []
    if axC is None:
        axB.set_xlabel("m/z", style="italic")
    else:
        m, s_ = res["deconv_mass"], res["deconv_int"]
        c, wdw = res["center"], proc["mass_window"]
        sel = np.abs(m - c) <= wdw
        yC, labC = norm(np.where(sel, s_, 0), st["normalize"])
        axC.plot(m[sel], yC[sel], lw=lw, color=col)
        d = st["mass_decimals"]
        ia = np.argmin(np.abs(m - res["found_apex"]))
        labelsC.append(axC.annotate(f"{res['found_mass']:.{d}f}", (m[ia], yC[ia]), xytext=(0, 1.5),
                                    textcoords="offset points", ha="center", va="bottom",
                                    fontsize=st["font_size"] - 0.5, color=acc, fontweight="bold"))
        cut = float(st.get("label_min_pct", 5.0)) / 100.0
        sats = [s_ for s_ in res["satellites"] if s_.get("rel", 1.0) >= cut]
        # The cap is NOT announced on the figure. "+8 more above 5 %" meant nothing to
        # a reader - more what, where? - and a cryptic number on a panel is worse than
        # no number. It stays in the log, where it can be explained in full.
        if res.get("satellites_over_cap"):
            print(f"   {res['satellites_over_cap']} further ion(s) above "
                  f"{cut*100:.0f} % of the base peak were not labelled "
                  f"(max_satellites = {len(sats)}); raise it to see them all")
        for sat in (sats if st["label_satellites"] else []):
            i = np.argmin(np.abs(m - sat["mass"]))
            lab = f"{sat['mass']:.{d}f}"          # the mass only, never a guess of what it is
            if st.get("deconv_delta") and sat.get("delta") is not None:
                lab += f"\nΔ {sat['delta']:+.1f}".replace("-", "−")
            labelsC.append(axC.annotate(lab, (m[i], yC[i]), xytext=(0, 1.5), textcoords="offset points",
                                        ha="center", va="bottom", fontsize=st["font_size"] - 1.5,
                                        color=st["satellite_color"], linespacing=0.9,
                                        arrowprops=dict(arrowstyle="-", lw=0.3, color=st["satellite_color"],
                                                        shrinkA=0, shrinkB=1, relpos=(0.5, 0))))
        axC.set_xlim(c - wdw, c + wdw)
        axC.set_ylim(0, 135 if st["normalize"] else yC.max() * 1.28)
        axC.set_xlabel("Deconvoluted mass (Da)")
        axC.set_ylabel(labC)
        if st["show_result_box"]:
            lines = []
            if res.get("calc_avg"):
                dd = res["found_mass"] - res["calc_avg"]
                lines += [f"Calc. ({'MW' if not res.get('calc_avg_est') else 'MW, est.'}): {res['calc_avg']:.2f} Da",
                          f"Found: {res['found_mass']:.2f} Da"]
            else:
                lines += [f"Found: {res['found_mass']:.2f} Da"]
            axC.text(0.99, 0.98, "\n".join(lines), transform=axC.transAxes, ha="right", va="top",
                     fontsize=st["font_size"] - 1.5, linespacing=1.15)

    if axT:
        k = 0
        if uvrows:
            draw_uv_table(axT[k], uvrows, st, uv.get("wl")); k += 1
        if areas:
            draw_area_table(axT[k], areas, st)
    if st["titles"] and not head and axA is not None:
        axA.set_title(f"{res['name']} — {res['trace_name']}", fontsize=st["font_size"], loc="left")
    fig.align_ylabels()
    if not on_page:
        fig.tight_layout(pad=0.4, h_pad=0.8, w_pad=0.8)
    axes_all = ([axU] if axU is not None else []) + ([axA] if axA is not None else []) + [axB] + \
               ([axC] if axC is not None else []) + (axT[:1] if axT else [])
    place_panel_letters(fig, axes_all, st)
    hid = declutter(axU, labels_uv, obstacles=[t.xy for t in labels_uv]) if axU is not None else []
    hid += declutter(axB, labelsB, obstacles=[t.xy for t in labelsB])
    sync_ion_labels(ionpairsB)
    if axC is not None:
        hid += declutter(axC, labelsC, fixed=1, obstacles=[t.xy for t in labelsC])
        if deconv:     # v1.52: the threshold handle on the deconvoluted panel in the preview
            yl = axC.get_ylim()[1]
            res["label_handles"] = [{"page": 1, "row": 0, "box": _axbox(axC),
                                     "full": (100.0 / yl) if st["normalize"] else 1 / 1.28,
                                     "pct": float(st.get("label_min_pct", 5.0)),
                                     "on": bool(st["label_satellites"]), "own": bool(st.get("_label_own"))}]
    for h in hid:
        print(f"      (label not drawn, no free space: {h}; see summary table)")
    _apply_x_range(fig, res.get("x_range"))
    paths = []
    for fmt in cfg["output"]["formats"]:
        p = f"{out_base}.{fmt}"
        fig.savefig(p, dpi=cfg["output"]["dpi"])
        paths.append(p)
    plt.close(fig)
    return paths



# --------------------------------------------------------------------------------------
# UV: LabSolutions ASCII export (.txt) -> chromatograms + purity
# --------------------------------------------------------------------------------------
def _num(x):
    return float(x.replace(",", "."))


def read_labsolutions_txt(path):
    """Parse a LabSolutions 'ASCII output' file. Returns {'uv': {wavelength: (t, y_mV)},
    'tic': (t, y) or None, 'peak_tables': {channel_name: [rows]}}."""
    secs, cur = {}, None
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("[") and line.endswith("]"):
                cur = line[1:-1]; secs[cur] = []; continue
            if cur is not None and line.strip():
                secs[cur].append(line.split("\t"))
    out = {"uv": {}, "tic": None, "peak_tables": {}, "channel_wl": {}}
    for name, rows in secs.items():
        if "Chromatogram" in name:
            meta, data = {}, []
            for r in rows:
                try:
                    data.append([_num(r[0]), _num(r[1])])
                except (ValueError, IndexError):
                    meta[r[0]] = r[1:]
            if not data:
                continue
            a = np.array(data)
            mult = _num(meta.get("Intensity Multiplier", ["1"])[0])
            if name.startswith("LC Chromatogram"):
                wl = (meta.get("Wavelength(nm)", [name])[0]).replace("nm", "").strip()
                out["uv"][wl] = (a[:, 0], a[:, 1] * mult)
                ch = name[name.find("(") + 1:-1]
                out["channel_wl"][ch] = wl
            elif name.startswith("MS Chromatogram"):
                out["tic"] = (a[:, 0], a[:, 1])
        elif name.startswith("Peak Table"):
            hdr = next((r for r in rows if r[0] == "Peak#"), None)
            if hdr:
                out["peak_tables"][name[name.find("(") + 1:-1]] = [dict(zip(hdr, r)) for r in rows if r[0].isdigit()]
    return out


def baseline_residual(t, yc, peaks, rng):
    """How far above zero the trace sits BETWEEN the peaks, as a fraction of the
    tallest one. The single best test of whether the background was really removed.

    A baseline that worked brings the gaps between peaks back to zero. When it did
    not, everything sits on a pedestal and the pedestal gets carved into "peaks" -
    which is what happened on libL_sample: a gradient to high organic lifts the
    whole trace after 3 min, ALS has almost nothing left to anchor to, and the valleys
    end up 29 % of the way up the tallest peak. Five of the seven peaks it then found
    were pedestal, and the purity moved from 34 % to 24 % just by changing wavelength.

    Measured across the corpus: 0.3-0.5 % on traces where the baseline is doing its
    job, 18-29 % on this one. There is no ambiguity to tune around.
    """
    if not peaks:
        return None
    t = np.asarray(t, float)
    yc = np.asarray(yc, float)
    h = max(q["height"] for q in peaks)
    if h <= 0:
        return None
    inside = (t >= rng[0]) & (t <= rng[1])
    in_peak = np.zeros(len(t), bool)
    for q in peaks:
        in_peak[int(q["lo"]):int(q["hi"]) + 1] = True
    valleys = yc[inside & ~in_peak]
    if len(valleys) < 10:
        return None
    return float(np.median(valleys) / h)


def uv_signal_to_noise(y, baseline=None):
    """Peak height over baseline noise, and the noise itself.

    This decides whether a purity is worth reporting at all. The ALS baseline is
    pulled toward the LOWER envelope of the noise (p = 0.001 weights points above it
    at a thousandth), so subtracting it leaves a small positive pedestal everywhere -
    about 1.5 sigma on this data. On a strong peak that is 1 % of the area and
    harmless. On a weak one it is most of it: measured on a real trace with the peak
    scaled down against constant detector noise, the pedestal contributes 54 % of all
    positive area at S/N 50 and 94 % at S/N 5. The purity denominator then consists
    mostly of baseline, which is why weak-UV compounds came out with wild numbers.

    No baseline setting fixes this. A gentler one (p = 0.05) cuts the pedestal at
    S/N 50 but eats 29 % of a genuine strong peak, and below S/N ~15 every variant
    still leaves 40-90 % artefact. The honest move is to say the purity cannot be
    measured, not to print a prettier wrong number.
    """
    y = np.asarray(y, float)
    b = als_baseline(y) if baseline is None else np.asarray(baseline, float)
    yc = y - b
    # Robust noise: median absolute successive difference, which a peak barely moves.
    noise = float(np.median(np.abs(np.diff(yc))) * 1.4826) or 1e-12
    return float(yc.max()) / noise, noise


def als_baseline(y, lam=1e7, p=0.001, n_iter=10):
    """Asymmetric least squares baseline (Eilers & Boelens). Follows gradient drift, not peaks."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve
    n = len(y)
    D = sparse.diags([1.0, -2.0, 1.0], [0, -1, -2], shape=(n, n - 2))
    D = lam * D.dot(D.T)
    w = np.ones(n)
    z = y
    for _ in range(n_iter):
        W = sparse.spdiags(w, 0, n, n)
        z = spsolve(sparse.csc_matrix(W + D), w * y)
        w = p * (y > z) + (1 - p) * (y < z)
    return z


def apex_bluntness(t, y, i, frac=0.99):
    """How much blunter is this peak's apex than its own width says it should be?

    A chromatographic peak of a given FWHM can only be so wide near the top. When the
    detector runs out of linear range the top compresses - the values stop being
    clipped to one number long before they stop responding, so hard clipping is the
    wrong thing to look for. Comparing the measured width at 99 % of the apex against
    the width a Gaussian of the SAME FWHM would have there catches the compression
    while it is still subtle.

    SMMcK-4-27 measures 5.0 s at 99 % where a Gaussian would be 1.8 s: a ratio of 2.9.
    A clean peak sits near 1. Returns (ratio, measured_s, expected_s) or None.
    """
    y = np.asarray(y, float)
    n = len(y)
    if n < 5 or not (0 <= i < n) or y[i] <= 0:
        return None

    def width_at(f):
        lvl = y[i] * f
        l = i
        while l > 0 and y[l] > lvl:
            l -= 1
        r = i
        while r < n - 1 and y[r] > lvl:
            r += 1
        return (float(t[r]) - float(t[l])) * 60.0

    fwhm = width_at(0.5)
    got = width_at(frac)
    if fwhm <= 0 or got <= 0:
        return None
    sigma = fwhm / 2.3548
    want = 2 * sigma * math.sqrt(2 * math.log(1 / frac))
    if want <= 0:
        return None
    return got / want, got, want


def solvent_front_window(run, mass, front_min=2.0, scan_range=None, tol=0.35, carries=0.02):
    """Where should integration start: after the solvent front, or at the beginning?

    One check, one decision. Is any of the compound in the first `front_min` minutes?

      no   -> that region is injection solvent. Start integrating at front_min and the
              solvent peak falls outside the window, exactly as it did before any of
              this existed: drawn, clipped by the y-limits, not counted.
      yes  -> the compound is unretained (SMMcK-217 comes off at 0.97 min). Integrate
              the whole run, because cutting the front would cut the sample.

    Retention time alone cannot tell those apart - the DMF peak and an unretained
    compound sit at the same place. The compound's own mass is what separates them,
    so that is what gets measured. Returns (start_min, share_pct, note).
    """
    if not mass:
        return None, None, None
    rt = np.asarray(run.rt, float)
    lo, hi = scan_range or (0.0, 1e9)
    zs = [z for z in range(1, 6) if lo <= (mass + z * PROTON) / z <= hi] or [1]
    targets = [(mass + z * PROTON) / z for z in zs]
    sig = np.zeros(len(rt))
    for i, mz, inten in iter_spectra(run, list(range(len(rt)))):
        m = np.asarray(mz, float)
        v = np.asarray(inten, float)
        for tgt in targets:
            sel = (m >= tgt - tol) & (m <= tgt + tol)
            if sel.any():
                sig[i] += float(v[sel].sum())
    total = float(np.trapezoid(sig, rt)) or 1.0
    front = rt <= front_min
    share = (float(np.trapezoid(sig[front], rt[front])) / total) if front.sum() > 1 else 0.0
    pct = 100 * share
    if share < carries:
        return front_min, pct, None
    # The compound IS in the front, so integrate everything. Whether that deserves a
    # warning depends on how much: nearly all of it means the compound is simply polar
    # and unretained, which is a fact about the compound, not a problem (SMMcK-217 is
    # 85 % in the front and 92 % pure). A SPLIT - some in the front, some retained -
    # means part of it is being dragged along by the solvent, and that is worth saying
    # because the fix is at the injection, not in the arithmetic.
    if pct > 80:
        return 0.0, pct, None
    return 0.0, pct, (f"{pct:.0f} % of the compound elutes in the first {front_min:g} min and the "
                      f"rest later: part of it is riding in the solvent front. The whole run is "
                      f"integrated, but reinjecting in a weaker solvent would separate the two")


def compound_outside_window(run, mass, rng, scan_range=None, tol=0.35):
    """Is any of the target compound in the part of the run we are not integrating?

    Excluding the solvent front is usually right - on kinetics series K it removes 36 % of the
    UV area, all of it DMF. But a compound can be dragged into the front by its
    injection solvent, and then excluding it quietly removes real material from the
    purity. Retention time cannot tell the two apart: the DMF peak and a genuinely
    polar compound elute at the same place. The MASS can.

    This only reports. Subtracting the solvent's absorbance would need its response
    factor and its true shape under a distorted front, so any correction would be
    invented - and invented inside the number printed as purity. A sample with part
    of its compound in the void has no meaningful UV purity; saying so beats a
    confident figure.
    """
    if not mass:
        return None
    rt = np.asarray(run.rt, float)
    lo, hi = scan_range or (0.0, 1e9)
    zs = [z for z in range(1, 6) if lo <= (mass + z * PROTON) / z <= hi] or [1]
    targets = [(mass + z * PROTON) / z for z in zs]
    sig = np.zeros(len(rt))
    for i, mz, inten in iter_spectra(run, list(range(len(rt)))):
        m = np.asarray(mz, float)
        v = np.asarray(inten, float)
        s = 0.0
        for tgt in targets:
            sel = (m >= tgt - tol) & (m <= tgt + tol)
            if sel.any():
                s += float(v[sel].sum())
        sig[i] = s
    total = float(np.trapezoid(sig, rt))
    if total <= 0:
        return None
    inside = (rt >= rng[0]) & (rt <= rng[1])
    got = float(np.trapezoid(sig[inside], rt[inside])) if inside.sum() > 1 else 0.0
    frac = max(0.0, total - got) / total
    return {"pct": round(100 * frac, 1),
            "why": (f"{100 * frac:.0f} % of the compound's own ion signal elutes outside "
                    f"the integration window - the solvent front is carrying some of it, "
                    f"so this purity is a lower bound. Reinjecting in a weaker solvent, "
                    f"or injecting less, is the fix"
                    if frac >= 0.05 else
                    f"the excluded region contains {100 * frac:.1f} % of the compound's "
                    f"ion signal, so cutting it costs nothing")}


def blank_offset(t, y, base, proc=None):
    """How far to shift a blank before subtracting it from a sample.

    The detector autozeroes at each injection, so two runs sit at whatever the
    lamp happened to read at their own t=0 - and that is not the same number.
    On library L the blank sat 70 mV below the sample at 214 nm and 46 mV below at
    254 nm while tracing the *same* gradient background. Subtracted raw, it
    therefore ADDS 70 mV everywhere: the valley metric went from 8 % to 49 %.
    The shape is transferable between runs; the offset is not.

    Rather than assume where the quiet stretch is, put the quietest fifth of the
    already-subtracted trace at zero. Peaks sit above the baseline, so as long
    as peaks do not fill four fifths of the run this lands in background.

    The injection transient is skipped on both traces - the blank carries its
    own, and importing it into the sample leaves a step that a stiff ALS spline
    cannot follow. That step was the whole of the 254 nm blow-up (valley 113 %)
    that made blank-then-ALS look like it had destroyed the trace.

    Known limit: one very broad peak covering most of the run puts the 20th
    percentile INSIDE the peak, and the baseline is then pushed negative. Two
    cleverer rules were tried and both made the real data worse - taking the
    median of an ALS envelope of d (library L 254 nm: valley 2.6 % -> 72 %), and
    backing off to a lower percentile when the trace went negative (-> 47 %).
    Both fail for the same reason: when the blank does not match perfectly, d
    legitimately dips below its own 20th percentile, and any rule that reads
    those dips as over-subtraction retreats from the right answer. A smear that
    wide has no meaningful purity anyway, so the simple rule stays.
    """
    t = np.asarray(t, float)
    d = np.asarray(y, float) - np.asarray(base, float)
    void = float((proc or {}).get("uv_void_min", 2.0) or 0.0)
    skip = min(0.5, 0.3 * void) if void > 0 else 0.5
    m = t >= skip
    if m.sum() < 10:
        m = np.ones(len(t), bool)
    return float(np.percentile(d[m], 20))


def uv_integrate(t, y, proc):
    """Baseline-correct, integrate, then keep the peaks worth reporting.

    Peaks are *found* with a low floor and *kept* on area, so the number you set is the number
    you see: anything smaller than that share of the total peak area counts as baseline.
    Set uv_threshold_on = "height" to reproduce what LabSolutions reports instead.
    """
    # How the background is removed. "als" estimates it from this trace, which is
    # fine while the peak is well above the noise and badly wrong when it is not.
    # "blank" measures it instead, from a run of everything-but-the-compound, which
    # is the only one of these that actually removes the background rather than
    # guessing it. "flat" and "off" are there so you can see what the correction is
    # doing - an estimate you cannot switch off is hard to argue with.
    mode = str(proc.get("uv_baseline", "als")).lower()
    blank = proc.get("_blank")
    if mode == "blank" and blank is not None:
        bt, by = blank
        base = np.interp(np.asarray(t, float), np.asarray(bt, float), np.asarray(by, float))
        base = base + blank_offset(t, y, base, proc)
        # Any residual drift the blank does not account for - different day, lamp
        # warmed up differently - is still worth taking out, gently. Off by default:
        # see blank_offset for what this did to library L at 254 nm.
        if proc.get("uv_blank_then_als", False):
            base = base + als_baseline(np.asarray(y, float) - base)
    elif mode == "als":
        base = als_baseline(y)
    elif mode in ("off", "none", "raw"):
        base = np.zeros_like(np.asarray(y, float))
    else:
        base = np.full_like(y, np.median(y))
    yc = y - base
    rng = proc["uv_range"]
    if rng == "auto":
        rng = [proc["uv_void_min"], t[-1] - 1.0]
    # Never cut past the end of the run, and never cut away everything: a 2 min void on
    # a short method, or on a compound that genuinely elutes at 0.97 min, leaves the
    # integrator with nothing but baseline and it then reports percentages of noise.
    rng = [max(0.0, min(float(rng[0]), float(t[-1]) * 0.5)),
           min(float(rng[1]), float(t[-1]))]
    inside = (t >= rng[0]) & (t <= rng[1])
    if not inside.any():
        return base, [], rng
    ys = gaussian_filter1d(yc, 1.0)
    hmax = ys[inside].max()
    on_height = str(proc.get("uv_threshold_on", "area")).lower() == "height"
    floor = (float(proc.get("uv_min_area_pct", 0.5)) / 100 if on_height
             else max(float(proc.get("uv_detect_floor", 0.001)), 1e-6)) * hmax
    pk, _ = find_peaks(np.where(inside, ys, 0), height=floor, prominence=floor, width=2)
    i_in = np.where(inside)[0]
    cand = []
    for p in pk:
        h = ys[p]
        lo = p
        while lo > 0 and inside[lo - 1] and ys[lo - 1] < ys[lo] and ys[lo] > 0.005 * h:
            lo -= 1
        hi = p
        while hi < len(ys) - 1 and inside[hi + 1] and ys[hi + 1] < ys[hi] and ys[hi] > 0.005 * h:
            hi += 1
        if lo <= i_in[0] + 1 or hi >= i_in[-1] - 1 or p <= i_in[0] + 2 or p >= i_in[-1] - 2:
            continue                       # truncated by the integration range (void / wash)
        area = float(_trapz(yc[lo:hi + 1], t[lo:hi + 1]))
        cand.append({"rt": float(t[p]), "start": float(t[lo]), "end": float(t[hi]), "lo": lo, "hi": hi,
                     "idx": int(p), "area": area, "height": float(yc[p])})

    thr = 0.0 if on_height else float(proc.get("uv_min_area_pct", 0.5))
    peaks = cand
    for _ in range(4):                     # dropping small peaks raises the rest; let it settle
        tot = sum(max(q["area"], 0) for q in peaks) or 1
        keep = [q for q in peaks if 100 * q["area"] / tot >= thr]
        if len(keep) == len(peaks) or not keep:
            break
        peaks = keep
    tot = sum(max(q["area"], 0) for q in peaks) or 1
    for q in peaks:
        q["area_pct"] = 100 * q["area"] / tot
    peaks.sort(key=lambda q: q["rt"])
    return base, peaks, rng


def read_uv_csv(path):
    """UV from a CSV: first column retention time in minutes, one column per wavelength.
    This is what convert_uv.R writes from a .lcd, and the format to use for any other export."""
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    hdr = [h.strip().strip('"') for h in rows[0]]
    data = np.array([[float(v) for v in r] for r in rows[1:] if r and r[0].strip()], dtype=float)
    t = data[:, 0]
    if t.max() > 180:                       # seconds rather than minutes
        t = t / 60.0
    uv = {}
    for j, h in enumerate(hdr[1:], start=1):
        wl = h.lower().replace("nm", "").strip()
        wl = wl.split(".")[0] if wl.replace(".", "", 1).isdigit() else h
        uv[wl] = (t, data[:, j])
    return {"uv": uv, "tic": None, "peak_tables": {}, "channel_wl": {}}


def read_uv_any(path):
    if RR.is_raw(path):
        return {"uv": RR.open_raw(path).uv(), "tic": None, "peak_tables": {}, "channel_wl": {}}
    return read_uv_csv(path) if path.lower().endswith(".csv") else read_labsolutions_txt(path)


def find_uv_file(sample):
    """Where this sample's UV comes from: an explicit uv_file, else the raw file itself when
    it carries UV (a .lcd), else a _UV.csv / LabSolutions .txt with the same name."""
    if sample.get("uv_file"):
        return sample["uv_file"]
    f = sample["file"]
    if RR.is_raw(f):
        try:
            if RR.open_raw(f).uv():
                return f
        except Exception:
            pass
        f = f.split("#")[0]
    stem = os.path.splitext(f)[0]
    for ext in ("_UV.csv", "_uv.csv", ".csv", ".txt", ".TXT"):
        if os.path.exists(stem + ext):
            return stem + ext
    return None


def pick_uv_channel(channels, proc):
    """The channel whose background comes off cleanest (lowest between-peaks residual).

    On a tie (within 2 points) 214 nm wins: amide bonds absorb there, so every peptide
    shows up, while at 254 nm a peptide without aromatics is a few mAU on a gradient."""
    if len(channels) == 1:
        return next(iter(channels))
    scored = []
    for w, (t, y) in channels.items():
        try:
            base, peaks, rng = uv_integrate(t, y, dict(proc, uv_baseline="als", _blank=None))
            r = baseline_residual(t, np.asarray(y, float) - base, peaks, rng)
        except Exception:
            r = None
        scored.append((1.0 if r is None else r, 0 if str(w).startswith("214") else 1, w))
    scored.sort()
    best = scored[0]
    print(f"   UV channel auto: {best[2]} nm (background left between peaks: " +
          ", ".join(f"{w} nm {100 * r:.0f} %" for r, _, w in sorted(scored, key=lambda x: str(x[2]))) + ")")
    for r, pref, w in scored[1:]:
        if r - best[0] <= 0.02 and pref < best[1]:
            return w
    return best[2]


def attach_uv(sample, proc, ms_apex_rt, run=None, mass=None):
    """Load UV, integrate the purity channel, identify the peak belonging to the MS peak."""
    path = find_uv_file(sample)
    if not path:
        return None
    lab = read_uv_any(path)
    if not lab["uv"]:
        print(f"   ! {os.path.basename(path)} has no LC/UV chromatogram")
        return None
    proc = dict(proc)
    proc["_blank"] = None

    wl = str(proc["uv_channel"]).replace("nm", "").strip().lower()
    if wl in ("auto", "", "none"):
        wl = pick_uv_channel(lab["uv"], proc)
    if wl not in lab["uv"]:
        print(f"   ! {wl} nm not in UV export (have {', '.join(lab['uv'])} nm); using {next(iter(lab['uv']))} nm")
        wl = next(iter(lab["uv"]))

    # A blank run of everything but the compound. Loaded AFTER the sample's wavelength
    # is settled, so the same one is taken from both: uv_channel is often "auto", and
    # resolving the blank against that string picked whichever channel the blank
    # happened to list first. Subtracting 214 nm from 254 nm is worse than subtracting
    # nothing - the two channels do not even share a scale.
    bpath = sample.get("blank_file")
    if bpath and str(proc.get("uv_baseline", "")).lower() == "blank":
        if not os.path.exists(bpath):
            print(f"   ! blank {os.path.basename(bpath)} not found; using the estimated baseline")
            proc["uv_baseline"] = "als"
        else:
            blab = read_uv_any(bpath)
            if wl in blab["uv"]:
                proc["_blank"] = blab["uv"][wl]
                print(f"   blank: {os.path.basename(bpath)} ({wl} nm)")
            else:
                print(f"   ! blank {os.path.basename(bpath)} has no {wl} nm channel "
                      f"(it has {', '.join(blab['uv']) or 'no UV'}); using the estimated "
                      f"baseline rather than subtracting a different wavelength")
                proc["uv_baseline"] = "als"
    t, y = lab["uv"][wl]
    # The first uv_void_min minutes are left out by default, because on these methods
    # they are injection solvent. The mass check can only ever BRING THEM BACK - when
    # the compound turns out to elute in there, as SMMcK-217 does at 0.97 min.
    #
    # It used to work the other way round: integrate from 0.30 and let the mass check
    # push the start out to 2 min. That inverted Mike's rule, and it failed in the
    # most common case of all - no MW typed. With nothing to search for, the check
    # could not run, nothing was excluded, and kinetics series K's DMF front was crowned as the
    # product at 71 %. A check that cannot run must leave the safe default in place,
    # not disable it.
    solvent_note, front_pct = None, None
    if (run is not None and mass
            and str(proc.get("uv_solvent_front", "mass")).lower() != "off"):
        front_min = float(proc.get("uv_void_min", 2.0))
        _, front_pct, _ = solvent_front_window(
            run, mass, front_min=front_min,
            scan_range=run.scan_window if all(v is not None for v in run.scan_window) else None)
        # The window is NOT changed. Whatever the Integrate box says is what gets
        # integrated - a tool that silently integrates a different range than the one
        # on screen is worse than one that integrates the wrong range openly. When the
        # compound turns out to be in the front, say so and let the window be widened
        # by the person who knows whether that is their compound or their solvent.
        if front_pct is not None and front_pct >= float(proc.get("uv_front_warn_pct", 10.0)):
            solvent_note = (f"{front_pct:.0f} % of the compound's mass signal is before {front_min:g} min, "
                            f"outside the integration window")
            print(f"   ! {solvent_note}")
        elif front_pct is not None:
            print(f"   solvent-front check: {front_pct:.1f} % of the compound before "
                  f"{front_min:g} min - nothing of yours is in there")
    base, peaks, rng = uv_integrate(t, y, proc)
    # The product is the LARGEST UV peak, not whichever one happens to sit nearest the
    # TIC apex. Choosing by TIC proximity means a fragmented or solvent-dominated TIC
    # decides the answer: on 8132_007 that crowned an 8.5 % impurity as the product and
    # demoted the real 91.5 % peak to an unexplained mass difference. The UV trace is
    # what the purity number is computed from, so it should also choose what the
    # purity number is ABOUT.
    if str(proc.get("uv_pick", "area")).lower() == "nearest_ms" and peaks:
        main = min(peaks, key=lambda q: abs(q["rt"] - ms_apex_rt))
    else:
        main = max(peaks, key=lambda q: q["area_pct"]) if peaks else None
    delay = (ms_apex_rt - main["rt"]) if main else None
    # LabSolutions' own result for the same channel (cross-check)
    ls_pct = None
    for ch, rows in lab["peak_tables"].items():
        if lab["channel_wl"].get(ch) == wl and rows and main:
            near = min(rows, key=lambda r: abs(_num(r["R.Time"]) - main["rt"]))
            tot = sum(_num(r["Area"]) for r in rows)
            if abs(_num(near["R.Time"]) - main["rt"]) < 0.1 and tot > 0:
                ls_pct = 100 * _num(near["Area"]) / tot
    print(f"   UV {wl} nm from {os.path.basename(path)}: {len(peaks)} peaks in {rng[0]:.1f}-{rng[1]:.1f} min; "
          + (f"main {main['rt']:.3f} min = {main['area_pct']:.1f} % (UV→MS delay {60 * delay:.1f} s)" if main else "no peaks")
          + (f"; LabSolutions: {ls_pct:.2f} %" if ls_pct is not None else ""))
    if delay is not None and abs(delay) > 0.5:
        print(f"   ! UV main peak and MS peak are {60 * delay:.0f} s apart: check that {os.path.basename(path)} "
              f"belongs to this MS data")
    # Is the main peak's top compressed? If it is, its area is clipped while the
    # impurities' are not, so the purity below is a LOWER bound - the one direction
    # nobody expects a purity to be wrong in.
    # Is this purity measurable at all? Below roughly S/N 50 the baseline pedestal
    # is more than half of the integrated area, so the denominator is mostly
    # artefact and the percentage means very little. Reported, not silently fixed -
    # and with the number, so it can be judged rather than taken on trust.
    snr, uv_noise = uv_signal_to_noise(y, base)
    resid = baseline_residual(t, np.asarray(y, float) - base, peaks, rng)
    bad_base = resid is not None and resid > float(proc.get("uv_max_valley", 0.05))
    if bad_base:
        _mode = str(proc.get("uv_baseline", "als")).lower()
        msg = (f"   ! the background was not removed cleanly: between the peaks the trace "
               f"still sits {100 * resid:.0f} % of the way up the tallest one (normally under "
               f"1 %). Peaks found on that pedestal are not real, and the purity below is "
               f"not trustworthy.")
        if _mode == "blank" and proc.get("_blank") is not None:
            # Do not tell someone already using a blank to use a blank. A blank only
            # transfers if it ran the same method on the same column in the same state;
            # a next-day blank matched library L at 254 nm and not at 214 nm, same pair of
            # files. The honest advice is to compare the two modes on this sample.
            msg += (" The blank did not match this run — switch Background back to "
                    "'estimate it' and compare this number, then keep whichever is lower. "
                    "A blank run at the start of the same sequence is what removes the doubt")
        else:
            msg += (" A blank run may fix it — the gradient background cannot be guessed "
                    "from a trace that is raised almost everywhere. Check this number again "
                    "afterwards: a blank from another day does not always transfer")
        print(msg)
    weak = snr < float(proc.get("uv_min_snr", 50.0))
    if weak:
        print(f"   ! UV S/N is only {snr:.0f}:1 — at this level the estimated baseline "
              f"contributes more area than the sample does, so the purity below is not "
              f"reliable. Subtract a blank run, or report the purity from a wavelength "
              f"where the compound absorbs better")

    saturated = None
    if main is not None:
        yb = np.asarray(y, float) - base
        i = int(np.argmin(np.abs(np.asarray(t, float) - main["rt"])))
        b = apex_bluntness(t, yb, i)
        if b and b[0] >= float(proc.get("uv_saturation_ratio", 2.0)):
            saturated = {"ratio": round(b[0], 1), "measured_s": round(b[1], 1),
                         "expected_s": round(b[2], 1)}
            print(f"   ! main UV peak looks saturated: {b[1]:.1f} s wide at 99 % of its apex "
                  f"where its own width implies {b[2]:.1f} s ({b[0]:.1f}x). Its area is clipped, "
                  f"so the purity is a lower bound - inject less or dilute")

    # How much UV signal the integration window threw away. On kinetics series K that is 36 %,
    # all of it DMF; on a sample whose compound elutes at 0.97 min it would be 100 %,
    # and the purity printed next to it would be a number about baseline noise.
    yc = np.clip(y - base, 0, None)
    tot = float(np.trapezoid(yc, t)) or 1.0
    # Integrate the part INSIDE the window and subtract. Masking out the middle and
    # integrating what is left joins the two excluded ends into one trapezoid spanning
    # the whole run, which is how a fraction of a total came out at 133 %.
    inside = (t >= rng[0]) & (t <= rng[1])
    got = float(np.trapezoid(yc[inside], t[inside])) if inside.sum() > 1 else 0.0
    outside = 100.0 * max(0.0, tot - got) / tot
    # Only worth saying when it might be the compound. Every kinetics trace has a
    # large injection peak and no MW typed, so this fired on all of them - and a
    # warning that is always on is one nobody reads by the third file. Without a mass
    # the tool cannot tell whether that area matters, so it says nothing rather than
    # crying wolf. The two cases where it CAN tell still speak up: a mass that is in
    # the front (the "widen the window?" note) and a peak taller than everything in it.
    if outside >= 10.0 and mass:
        msg = (f"   ! {outside:.0f} % of the UV area is outside the {rng[0]:.2f}-{rng[1]:.2f} min "
               f"integration window")
        # Without a mass there is no way to tell an unretained compound from injection
        # solvent, so the front is excluded and a genuinely early-eluting compound is
        # thrown away silently. Say what would fix it rather than just that it happened.
        print(msg)

    return {"file": path, "wl": wl, "t": t, "y": y, "baseline": base, "peaks": peaks, "main": main,
            "range": rng, "delay_min": delay, "labsolutions_pct": ls_pct, "all": lab["uv"],
            "outside_pct": round(outside, 1), "solvent_note": solvent_note, "saturated": saturated,
            "snr": round(snr, 1), "noise": uv_noise, "weak": bool(weak),
            "valley_pct": None if resid is None else round(100 * resid, 1),
            "baseline_ok": not bad_base,
            "baseline_mode": str(proc.get("uv_baseline", "als")).lower(),
            "front_pct": None if front_pct is None else round(front_pct, 1)}


UV_OVERLAY_COLORS = ["#1D6FD0", "#2E9E6B", "#9A4A14", "#7A5AA8"]


def draw_uv_panel(ax, uv, st):
    t, y, b = uv["t"], uv["y"], uv["baseline"]
    lw, col = st["line_width"], st["color"]
    yc = y - b
    # Normalise to the tallest thing on the panel, not the tallest thing inside the
    # integration window. On SMMcK-217 the compound is outside the window, so dividing
    # by the in-window maximum put the axis at 12000 "%" - an axis labelled per cent
    # that reads twelve thousand is simply wrong, whatever the window is doing.
    _ref = max((q["height"] for q in uv["peaks"]), default=0.0)
    if st["normalize"]:
        _out = (t >= uv["range"][0]) & (t <= uv["range"][1])
        if (~_out).any():
            _ref = max(_ref, float(np.asarray(yc)[~_out].max()))
    scale = 100 / _ref if (st["normalize"] and _ref > 0) else 1
    labels = []
    overlaid = 0
    if st.get("uv_overlay_others"):
        # The other channels go behind, for context only: they are not integrated and carry
        # no purity, because one wavelength has to own that number or it means nothing.
        # Each is scaled to its own tallest peak, since absorptivity differs per wavelength
        # and comparing raw heights across channels would say nothing useful.
        for wl, (t2, y2) in (uv.get("all") or {}).items():
            if str(wl) == str(uv["wl"]):
                continue
            t2 = np.asarray(t2, float)
            y2c = np.asarray(y2, float) - als_baseline(np.asarray(y2, float))
            inside = (t2 >= uv["range"][0]) & (t2 <= uv["range"][1])
            peak = y2c[inside].max() if inside.any() else y2c.max()
            ax.plot(t2, y2c * (100 / peak if (st["normalize"] and peak > 0) else 1),
                    lw=lw * 0.8, color=UV_OVERLAY_COLORS[overlaid % len(UV_OVERLAY_COLORS)],
                    alpha=0.7, label=f"{wl} nm", zorder=1)
            overlaid += 1
    ax.plot(t, yc * scale, lw=lw, color=col, zorder=2,
            **({"label": f"{uv['wl']} nm"} if overlaid else {}))
    if overlaid:
        ax.legend(frameon=False, fontsize=st["font_size"] - 1.5, ncol=overlaid + 1,
                  loc="upper left", handlelength=1.2, columnspacing=1.0)
    # The integration window is stated in the caption above, not drawn on the trace:
    # shading the excluded minutes put a large grey block on a panel that is meant to
    # show a chromatogram. The number says the same thing and takes no space.
    for q in uv["peaks"]:
        is_main = q is uv["main"]
        if st["uv_show_integration"] and (is_main or st["uv_label_peaks"]):
            sl = slice(q["lo"], q["hi"] + 1)
            ax.fill_between(t[sl], 0, yc[sl] * scale, color=st["accent"] if is_main else st["window_color"],
                            alpha=0.25 if is_main else 0.18, lw=0)
        if is_main or st["uv_label_peaks"]:
            txt = f"{q['rt']:.2f}\n{q['area_pct']:.1f} %" if (is_main or q["area_pct"] >= 0.1) else f"{q['rt']:.2f}"
            if q.get("tag") and not is_main:
                txt += f"\n{q['tag']}"
            labels.append(ax.annotate(txt, (q["rt"], q["height"] * scale), xytext=(0, 1.5), textcoords="offset points",
                                      ha="center", va="bottom", linespacing=0.95,
                                      fontsize=st["font_size"] - (0.5 if is_main else 1.5),
                                      color=st["accent"] if is_main else st["satellite_color"],
                                      fontweight="bold" if is_main else "normal",
                                      arrowprops=dict(arrowstyle="-", lw=0.3, color=st["satellite_color"],
                                                      shrinkA=0, shrinkB=1, relpos=(0.5, 0))))
    ax.set_xlim(t.min(), t.max())
    ys_all = yc * scale
    inside = (t >= uv["range"][0]) & (t <= uv["range"][1])
    top = ys_all[inside].max()
    # Scale to what is INSIDE the window, so a huge DMF front cannot squash the
    # product to a flat line. But when something OUTSIDE the window is taller than
    # everything in it, that peak is the story - on SMMcK-217 the compound itself
    # elutes at 0.97 min and ran clean off the top of the panel, which just looks
    # broken. At that point the figure's job is to show the problem, not the purity.
    out_top = ys_all[~inside].max() if (~inside).any() else 0.0
    clipped = out_top > top
    if clipped:
        top = out_top
    ax.set_ylim(min(0, ys_all.min() * 1.05) if not st["normalize"] else -3, top * 1.3)
    ax.set_xlabel("Retention time (min)")
    if overlaid and st["normalize"]:
        ax.set_ylabel("Absorbance (% of each)")
    else:
        ax.set_ylabel(f"A$_{{{uv['wl']}}}$ ({'%' if st['normalize'] else 'mV'})")
    if uv["main"]:
        # "nm" only when the channel actually is a wavelength. This export labels its
        # single channel "intensity", which was coming out as "UV intensity nm".
        wl = str(uv["wl"]).strip()
        # One quiet line of context, and warnings only when there is one - in red,
        # below it. Four stacked grey lines in the corner read as a wall of text and
        # the one line that mattered got no more weight than the wavelength.
        unit = " nm" if re.fullmatch(r"\d+(\.\d+)?", wl) else ""
        cap = f"UV {wl}{unit} (area %)"
        if st["uv_show_integration"]:
            cap += f" · {uv['range'][0]:.2f}–{uv['range'][1]:.2f} min"
        ax.text(0.99, 0.97, cap, transform=ax.transAxes, ha="right", va="top",
                fontsize=st["font_size"] - 1)

        warns = []
        if uv.get("front_pct") is not None and uv.get("solvent_note"):
            warns.append(f"{uv['front_pct']:.0f} % of the compound is before "
                         f"{uv['range'][0]:.2g} min — widen the window?")
        elif clipped:
            # Nothing to say about the compound (no mass given), but the tallest peak
            # on the trace is still outside the window and that needs saying.
            warns.append(f"the tallest peak is outside the "
                         f"{uv['range'][0]:.2g}–{uv['range'][1]:.2g} min window and is not counted")
        if uv.get("saturated"):
            warns.append("peak saturated — purity is a lower bound")
        if warns:
            ax.text(0.99, 0.845, "\n".join(warns), transform=ax.transAxes, ha="right", va="top",
                    linespacing=1.2, fontsize=st["font_size"] - 1.5, color=st["problem_color"])
    return labels


# --------------------------------------------------------------------------------------
# Small molecules: adduct assignment on the m/z spectrum
# --------------------------------------------------------------------------------------
# v1.30: only the compound's own protonated charge states are labelled. Na/K/NH4 adducts,
# dimers and water loss were labelled by guess and can never cover every case.
ADDUCTS = [  # label, n·M, added mass, charge
    ("[M+H]$^+$", 1, PROTON, 1), ("[M+2H]$^{2+}$", 1, 2 * PROTON, 2), ("[M+3H]$^{3+}$", 1, 3 * PROTON, 3),
]
# With a mass typed in, the ions are MATCHED to it, not searched for: then Na+, K+, NH4+ and the
# dimers are safe to name (an ion at exactly M + 22.989 is [M+Na]+ of the compound you said it is).
# Without a mass they stay out of the search: [M+H]+ with [M+Na]+ reads the same as [2M+H]+ with
# [2M+Na]+ of half the mass, so naming them would be a guess (v1.30 rule).
ADDUCTS_TYPED = ADDUCTS + [
    # NH4+ is left out: +18.03 on a quad cannot be told from +H2O (+18.01), and the lab's formic
    # acid eluents carry no ammonium, so it would mostly name a water adduct or a second compound
    ("[M+Na]$^+$", 1, 22.98922, 1), ("[M+K]$^+$", 1, 38.96316, 1),
    ("[2M+H]$^+$", 2, PROTON, 1), ("[2M+Na]$^+$", 2, 22.98922, 1), ("[M+H+Na]$^{2+}$", 1, PROTON + 22.98922, 2),
]
ADDUCT_Z = {lab: z for lab, n, add, z in ADDUCTS_TYPED}


def cluster_sticks(mz, it, tol, max_width=0.8):
    """Merge centroid sticks closer than tol. A group is never wider than max_width m/z: on a
    long window of a quad the noise sticks fill the m/z axis every ~0.1, and plain chaining then
    joined tens of m/z into one "peak" (a 30 s window of a protein read 819.1 as its tallest ion,
    burying the real charge states). A wider chain is split around its tallest sticks instead:
    tallest first, each takes the sticks within 1.5 x tol of it."""
    mz = np.asarray(mz, float); it = np.asarray(it, float)
    o = np.argsort(mz); mz, it = mz[o], it[o]
    chains, cur = [], [0]
    for i in range(1, len(mz)):
        if mz[i] - mz[cur[-1]] <= tol:
            cur.append(i)
        else:
            chains.append(cur); cur = [i]
    chains.append(cur)
    groups = []
    for g in chains:
        if mz[g[-1]] - mz[g[0]] <= max_width:
            groups.append(g)
            continue
        g = np.array(g)
        free = np.ones(len(g), bool)
        for k in np.argsort(it[g])[::-1]:
            if not free[k]:
                continue
            take = free & (np.abs(mz[g] - mz[g[k]]) <= 1.5 * tol)
            free &= ~take
            groups.append(sorted(g[take].tolist()))
        groups.sort(key=lambda x: mz[x[0]])
    cm = np.array([(mz[g] * it[g]).sum() / max(it[g].sum(), 1e-12) for g in groups])
    ci = np.array([it[g].sum() for g in groups])
    return cm, ci


def sticks(mz, it, profile, centroid_tol=0.2):
    """Peaks of a summed spectrum as (m/z, intensity) sticks.

    Centroid data: merge sticks closer than centroid_tol. Profile data is a continuous
    trace on a ~0.003 m/z grid (QTOF), so merging points closer than some tolerance chains
    the whole spectrum into one group. Instead each local maximum is a peak: its m/z is the
    intensity-weighted centre of the points above half its height, its intensity the sum of
    those points (proportional to height for peaks of equal width)."""
    if not profile:
        return cluster_sticks(mz, it, centroid_tol)
    mz = np.asarray(mz, float); it = np.asarray(it, float)
    if len(mz) < 3 or it.max() <= 0:
        return np.array([]), np.array([])
    floor = 1e-4 * it.max()
    pk, _ = find_peaks(it, height=floor, prominence=floor)
    cm, ci = np.empty(len(pk)), np.empty(len(pk))
    for n, p in enumerate(pk):
        half = it[p] / 2
        lo = p
        while lo > 0 and it[lo - 1] >= half and it[lo - 1] <= it[lo] * 1.0001:
            lo -= 1
        hi = p
        while hi < len(it) - 1 and it[hi + 1] >= half and it[hi + 1] <= it[hi] * 1.0001:
            hi += 1
        w = it[lo:hi + 1]
        cm[n] = (mz[lo:hi + 1] * w).sum() / w.sum()
        ci[n] = w.sum()
    return cm, ci


def charge_from_iso(cm, ci, m, tol):
    """Charge of the ion at m, read off the spacing of its own isotope peaks.

    A singly charged envelope steps in whole daltons, a doubly charged one in
    halves. Returns 1, 2, or None when neither step is visible - a unit
    resolution quadrupole often merges the half-dalton steps of a 2+ envelope,
    and then the spectrum genuinely cannot say.
    """
    cm = np.asarray(cm, float); ci = np.asarray(ci, float)
    w = min(float(tol), 0.25)

    def near(d):
        k = np.where(np.abs(cm - m - d) <= w)[0]
        return float(ci[k].max()) if len(k) else 0.0

    base = near(0.0)
    if base <= 0:
        return None
    half, full = near(0.50168), near(1.00336)
    if half > 0.08 * base and half > 1.5 * full:
        return 2
    if full > 0.08 * base and full > 1.5 * half:
        return 1
    return None


def _charge_prior(M, hits, cm, ci, tol):
    """Weigh an interpretation by what the isotope spacing actually shows.

    A 1+/2+ pair at mass M is arithmetically identical to [M+H]+ and [2M+H]+
    of a species at M/2 - both readings put ions at exactly the same two m/z,
    so nothing in the peak positions can separate them. The search was taking
    the dimer reading whenever the 2+ was the taller of the two, which is how a
    compound of mass M came back as M/2 with its genuine [M+H]+ labelled as a
    dimer. That is the "the 1+ is not annotated" report.

    The isotope spacing does separate them, so use it where it is resolved.
    Where it is not, prefer the reading that does not need a dimer at all.
    This is Occam and not a guess about size: the dimer reading always invokes
    one more exotic species than its rival, whatever the mass.

    Do not try to be cleverer than that by weighing how readily a molecule of
    this size doubly charges. A size bonus for small-molecule dimers looks
    reasonable and is wrong, because the same degeneracy runs through the
    other adducts too: [M+H]+ with [M+Na]+ is indistinguishable from [2M+H]+
    with [2M+Na]+ of half the mass. Boosting dimers below 700 Da turned both
    SMMcK-4-27 (538 Da) and SMMcK-217 (496 Da) into dimers of half themselves.
    """
    f = 1.0
    for lab, m, c, tgt in hits:
        seen = charge_from_iso(cm, ci, m, tol)
        if seen is None:
            continue
        f *= 1.6 if seen == (2 if "2+" in lab else 1) else 0.35
    if any(h[0].startswith("[2M") for h in hits):
        f *= 0.7
    return f


def assign_small(mz, it, profile, mono=None, min_rel=0.005, avg=None):
    """Find M (or use calc. mono) and label adduct ions. Returns (M, assigned list, unassigned list).

    With a typed exact mass (mono) the ions are matched against the full adduct list (Na+, K+,
    NH4+, dimers too). With only a typed MW (avg; the average mass of a molecule with Br or Cl can
    sit 0.4 Da above its exact mass) they are matched with a wider window, and M is then taken
    from the matched ion itself."""
    tol = 0.02 if profile else 0.3
    table = ADDUCTS_TYPED if (mono or avg) else ADDUCTS
    cm, ci = sticks(mz, it, profile)
    # v1.52: the unassigned ions are kept down to 0.5 % (the lowest label threshold the preview
    # handle allows); the adducts are still matched only among ions above min_rel, so M and the
    # assignments do not change. Dropping a small ion never changes whether a bigger one is an
    # isotope (only a bigger ion can make one an isotope), so the two lists agree above min_rel.
    keep = ci >= min(min_rel, 0.005) * ci.max()
    cm, ci = cm[keep], ci[keep]
    # drop isotope peaks (+1.003/z, +2.007/z of a more intense ion)
    iso = np.zeros(len(cm), bool)
    for i in np.argsort(-ci):
        if iso[i]:
            continue
        for z in (1, 2):
            for k in (1, 2, 3):
                iso |= (np.abs(cm - cm[i] - k * 1.00336 / z) < tol + 0.05) & (ci < ci[i])
    ions_all = [(m, c) for m, c, s_ in zip(cm, ci, iso) if not s_]
    ions = [(m, c) for m, c in ions_all if c >= min_rel * ci.max()]
    big = ci >= min_rel * ci.max()                # the charge prior sees what it always saw
    cmp_, cip_ = cm[big], ci[big]

    def score(M, tol_=None):
        tl = tol if tol_ is None else tol_
        hits = []
        for lab, n, add, z in table:
            target = (n * M + add) / z
            j = [k for k, (m, c) in enumerate(ions) if abs(m - target) <= tl * (1 if z == 1 else 0.6)]
            if j:
                k = max(j, key=lambda k: ions[k][1])
                hits.append((lab, ions[k][0], ions[k][1], target))
        w = sum(h[2] for h in hits) * (1 + 0.5 * (len(hits) > 1))
        return w * _charge_prior(M, hits, cmp_, cip_, tol), hits

    if not mono and avg:
        # matched on the MW: wide window, then M from the strongest matched ion (an exact mass)
        _, hits0 = score(avg, max(tol, 0.6))
        if hits0:
            lab, mobs, c, _t = max(hits0, key=lambda h: h[2])
            n, add, z = next((n, add, z) for l_, n, add, z in table if l_ == lab)
            M = (mobs * z - add) / n
            _, hits = score(M)
            used = {round(h[1], 3) for h in hits}
            return M, hits, [(m, c) for m, c in ions_all if round(m, 3) not in used]
        print(f"   no ion of the entered MW ({avg:g}) in this spectrum (checked [M+H]+, [M+Na]+, [M+K]+, "
              f"[M+NH4]+, dimers, ± {max(tol, 0.6):g})")
        return avg, [], ions_all
    if mono:
        M = mono
        _, hits = score(M)
        # v1.30: the entered mass is used as it is. It used to be replaced by a nearby mass
        # from the spectrum when nothing matched ("a typed ChemDraw MW is the average mass"),
        # which was a guess; now nothing matching is reported as such.
        if not hits:
            print(f"   no ion of the entered mass ({mono:g}) in this spectrum "
                  f"([M+H]+ at {mono + PROTON:.3f} ± {tol:g})")
    else:
        best = (-1, None, [])
        for m, c in sorted(ions, key=lambda x: -x[1])[:5]:
            for lab, n, add, z in table:
                M = (m * z - add) / n
                sc, hits = score(M)
                bonus = 1.2 if lab.startswith("[M+H]") else 1.0      # prefer [M+H]+ as base ion
                if sc * bonus > best[0]:
                    best = (sc * bonus, M, hits)
        _, M, hits = best
        mh = next((h for h in hits if h[0].startswith("[M+H]")), None)
        if mh:                                                     # refine M from the observed [M+H]+
            M = mh[1] - PROTON
            _, hits = score(M)
    used = {round(h[1], 3) for h in hits}
    other = [(m, c) for m, c in ions_all if round(m, 3) not in used]
    return M, hits, other


def draw_ms_small(ax, res, st):
    x, y = res["mz"], res["int"]
    yB, lab = norm(y, st["normalize"])
    lw, col, acc = st["line_width"], st["color"], st["accent"]
    if res["profile"]:
        ax.plot(x, yB, lw=lw * 0.7, color=col)
    else:
        ax.vlines(x, 0, yB, lw=lw * 0.8, color=col)
    mx = y.max()

    # Anchor every label to the height of the stick it points at, as PLOTTED.
    #
    # The intensities that come back from assign_small are cluster sums - several
    # isotope peaks added together - while mx is the tallest single point. On
    # SMMcK-4-27 the two-chlorine envelope sums to 160 % of the tallest stick, so the
    # [M+H]+ label was anchored at y = 160 on an axis that stops at 150. It sat off
    # the top of the panel, declutter could never place it, and the one label that
    # mattered was silently dropped - which is why the mass only ever appeared in the
    # corner box and never beside its own peak.
    xa = np.asarray(x, float)

    def at(m):
        j = int(np.argmin(np.abs(xa - float(m))))
        return float(yB[j])

    labels = []
    d = 4 if res["profile"] else 1
    for name, m, c, target in sorted(res["ions"], key=lambda h: -h[2]):
        txt = f"{m:.{d}f}" + (f"\n{name}" if st["label_assignments"] else "")
        labels.append(ax.annotate(txt, (m, at(m)), xytext=(0, 1.5),
                                  textcoords="offset points", ha="center", va="bottom", linespacing=0.95,
                                  fontsize=st["font_size"] - 1, color=acc,
                                  arrowprops=dict(arrowstyle="-", lw=0.3, color=acc, shrinkA=0, shrinkB=1,
                                                  relpos=(0.5, 0))))
    if st["label_satellites"]:
        # Everything above the threshold, not "the top 4 above the threshold". The cap
        # was invisible: on a crude with six real impurity ions it silently dropped two,
        # and which two depended on the noise.
        # v1.52: compared with the stick as plotted (% of the tallest), so the line dragged on
        # the preview and the labels agree. Cluster sums could pass the cut while the stick
        # itself sat below the line.
        cut = float(st.get("label_min_pct", 5.0)) / 100.0
        for m, c in sorted(res["other_ions"], key=lambda h: -h[1]):
            if at(m) < cut * yB.max():
                continue
            labels.append(ax.annotate(f"{m:.{d}f}", (m, at(m)), xytext=(0, 1.5),
                                      textcoords="offset points", ha="center", va="bottom",
                                      fontsize=st["font_size"] - 1.5, color=st["satellite_color"]))
    mzr = res.get("mz_range") or [res["scan_lo"], res["scan_hi"]]
    # Headroom for the labels. At 1.3x the base peak there is not enough room above a
    # full-height stick for a two-line label, so declutter silently dropped it - and
    # the one it dropped was [M+H]+, the single most important label on the panel. The
    # identified mass ended up only in the corner box, which is not next to its peak.
    head = 1.3
    if res["ions"]:
        head = 1.5 if st["label_assignments"] else 1.38
    _p = 0.03 * (mzr[1] - mzr[0])                 # a peak at the scan edge stays visible
    ax.set_xlim(mzr[0] - _p, mzr[1] + _p); ax.set_ylim(0, (yB.max()) * head)
    res["_thr_full"] = 1.0 / head                  # where 100 % of the tallest peak sits, in axes height
    ax.set_xlabel("m/z", style="italic"); ax.set_ylabel(lab)
    if st["show_result_box"]:
        lines = []
        mh = next((h for h in res["ions"] if h[0].startswith("[M+H]")), None)
        typed_off = bool(res.get("calc_mono") and res.get("M")
                         and abs(res["M"] - res["calc_mono"]) > 0.05)
        if typed_off:
            dM = res["M"] - res["calc_mono"]
            lines = [f"M typed: {res['calc_mono']:.2f} Da",
                     f"M found: {res['M']:.{d}f} Da (from {'[M+H]$^+$' if mh else 'adducts'})",
                     f"Δ = {dM:+.2f} Da".replace("-", "−")]
        elif res.get("calc_mono") and mh:
            dd = mh[1] - mh[3]
            lines = [f"[M+H]$^+$ calc.: {mh[3]:.{d + (1 if not res['profile'] else 0)}f}",
                     f"found: {mh[1]:.{d + (1 if not res['profile'] else 0)}f}",
                     (f"Δ = {1e3 * dd:+.1f} mDa ({1e6 * dd / mh[3]:+.1f} ppm)" if res["profile"]
                      else f"Δ = {dd:+.2f}").replace("-", "−")]
        elif res.get("M"):
            lines = [f"M = {res['M']:.{d}f} Da (from {'[M+H]$^+$' if mh else 'adducts'})"]
        if lines:
            ax.text(0.99, 0.97, "\n".join(lines), transform=ax.transAxes, ha="right", va="top",
                    fontsize=st["font_size"] - 1.5, linespacing=1.15)
    return labels


def draw_deconv_small(ax, res, dec, st):
    m, v = dec["mass"], dec["int"]
    c, w = dec["M"], dec["window"]
    sel = np.abs(m - c) <= w
    yv, lab = norm(np.where(sel, v, 0), st["normalize"])
    ax.plot(m[sel], yv[sel], lw=st["line_width"], color=st["color"])
    ia = int(np.argmin(np.abs(m - dec["apex"])))
    d = 4 if res["profile"] else 2
    ax.annotate(f"{dec['found']:.{d}f}", (m[ia], yv[ia]), xytext=(4, -2), textcoords="offset points",
                ha="left", va="top", fontsize=st["font_size"] - 0.5, color=st["accent"], fontweight="bold")
    ax.set_xlim(c - w, c + w)
    ax.set_ylim(0, (yv.max() or 1) * 1.25)
    ax.set_xlabel("Deconvoluted mass (Da)")
    ax.set_ylabel(lab)
    zs = " + ".join(f"{z}+" for z in dec["zs"])
    ax.text(0.99, 0.97, f"from {zs}  (monoisotopic)", transform=ax.transAxes, ha="right", va="top",
            fontsize=st["font_size"] - 1.5, color=st["satellite_color"])


def draw_tic(ax, res, st, label_main=True):
    rt, tr = res["rt"], res["trace"]
    # Smoothed FOR DISPLAY ONLY. At a 0.15 s cycle the TIC swings ±3 % scan to scan,
    # which draws the apex as a jagged mesa and makes a clean peak look flat-topped;
    # the instrument's own software smooths it the same way. Nothing downstream sees
    # this - every area, window and spectrum is still computed on the raw trace.
    sec = float(st.get("tic_smooth_s", 1.0) or 0.0)
    if sec > 0 and len(rt) > 3:
        step = float(np.median(np.diff(rt))) * 60.0          # seconds between scans
        sig = sec / step / 2.3548 if step > 0 else 0.0       # FWHM of `sec` seconds
        if sig >= 0.3:
            tr = gaussian_filter1d(np.asarray(tr, float), sig)
    yA, labA = norm(tr, st["normalize"])
    ax.plot(rt, yA, lw=st["line_width"], color=st["color"])
    # Two bands, because they mean two different things and one band was being read as
    # both. The pale one is the peak, foot to foot - what a chemist means by "the peak".
    # The solid one inside it is the FWHM, which is the set of scans averaged to make
    # the mass spectrum in panel C; it is narrower on purpose, since averaging a long
    # tail into the spectrum just dilutes it with whatever else is eluting.
    lo, hi = res["window"]
    flo, fhi = res.get("foot", (lo, hi))
    # The pale band is the peak foot to foot. It answers "why is so little shaded",
    # but on a long-tailing peak it covers a lot of ground and can read as a claim
    # about what was measured, so it can be turned off and leave just the FWHM.
    extent = (st.get("show_peak_extent", True)
              and fhi > flo and (flo < lo or fhi > hi))
    if extent:
        ax.axvspan(rt[flo], rt[fhi], color=st["window_color"], alpha=0.09, lw=0)
    ax.axvspan(rt[lo], rt[hi], color=st["window_color"], alpha=0.18, lw=0)
    ap = res["apex"]
    if label_main:
        ax.annotate(f"{rt[ap]:.2f}", (rt[ap], yA[ap]), xytext=(3, 1), textcoords="offset points",
                    fontsize=st["font_size"] - 1, ha="left", va="bottom")
    ax.set_xlim(rt.min(), rt.max()); ax.set_ylim(0, yA.max() * 1.12)
    ax.set_xlabel("Retention time (min)"); ax.set_ylabel(f"{res['trace_name']} — {labA}" if False else labA)
    ax.text(0.01, 0.97, res["trace_name"], transform=ax.transAxes, ha="left", va="top", fontsize=st["font_size"] - 1)
    # Say what the shading means. A band covering a fraction of a visibly larger peak
    # looks like something is being hidden; it is the set of scans averaged into the
    # spectrum below, kept to the FWHM so a long tail does not dilute it with whatever
    # else is eluting. Stating that is cheaper than leaving the reader to wonder.
    if st.get("label_ms_window", True) and res.get("window"):
        a, b = res["window"]
        # With the extent band off this line is the only thing explaining why the
        # shading covers a fraction of a visibly larger peak, so it says why, not
        # just what: the scans are taken across the peak's half-height.
        note = (f"shaded: {60 * (rt[b] - rt[a]):.0f} s at half-height,\n"
                f"averaged for the spectrum")
        flo, fhi = res.get("foot", (a, b))
        if (st.get("show_peak_extent", True)
                and fhi > flo and (flo < a or fhi > b)):
            note += f"\npale: whole peak, {60 * (rt[fhi] - rt[flo]):.0f} s"
        ax.text(0.99, 0.97, note, transform=ax.transAxes, ha="right", va="top",
                linespacing=1.15, fontsize=st["font_size"] - 2, color=st["satellite_color"])


def thr_of(w, st):
    """Label threshold in % of the tallest peak: the one dragged on the preview, else Options."""
    v = w.get("label_min_pct")
    return float(v if v is not None else st.get("label_min_pct", 5.0))


def _axbox(ax):
    p_ = ax.get_position()
    return [round(v, 4) for v in (p_.x0, p_.y0, p_.x1, p_.y1)]


def make_figure_small(res, cfg, out_base):
    st = cfg["style"]
    setup_style(st)
    uv = res.get("uv") if st.get("show_uv", True) else None
    imps = res.get("impurities") or [] if st["show_impurities"] else []
    head = method_lines(res, st) if st.get("show_method") else None
    on_page = str(st.get("page", "none")).lower() in PAGE_MM
    uvrows = (uv_table_rows(uv, res.get("impurities")) if (uv and st.get("show_uv_table")) else None)
    ntab = 1 if uvrows else 0
    tic = bool(st.get("show_tic", True))
    if not uv and not tic:
        tic = True                      # something has to show the retention time
    dec = res.get("deconv") if st.get("show_deconv", True) else None
    n = (1 if uv else 0) + (1 if tic else 0) + 1 + (1 if dec else 0)
    ratios = (([1.0] if uv else []) + ([0.8] if tic else []) + [1.2] + ([0.9] if dec else [])
              + ([0.85] if imps else []) + ([0.6] if ntab else []))
    if not on_page:
        st = dict(st, height_mm=st["height_mm"] * (1 if uv else 0.72) * (1.3 if dec else 1.0)
                  * (1.3 if imps else 1.0) * (1.2 if ntab else 1.0))
    fig, gs = new_figure(st, ratios, head)
    axes = [fig.add_subplot(gs[i]) for i in range(n)]
    imp_axes = []
    if imps:
        sub = gs[n].subgridspec(1, len(imps), wspace=0.35)
        imp_axes = [fig.add_subplot(sub[0, i]) for i in range(len(imps))]
    axT = table_axes(fig, gs[n + (1 if imps else 0)], ntab) if ntab else None
    if uv and imps and st["label_assignments"]:
        for imp in imps:
            top = imp["ions"][0]
            imp["uv_peak"]["tag"] = top["explanation"] if top["explanation"] else None
    labels_uv = draw_uv_panel(axes[0], uv, st) if uv else []
    axTIC = None
    if tic:
        axTIC = axes[1] if uv else axes[0]
        draw_tic(axTIC, res, st)
        if uv:
            axTIC.sharex(axes[0])
    axM = axes[-2] if dec else axes[-1]
    labels_ms = draw_ms_small(axM, res, st)
    if dec:
        draw_deconv_small(axes[-1], res, dec, st)
    scan = (res["scan_lo"], res["scan_hi"])
    labels_imp = [draw_impurity(ax, imp, st, res["profile"], scan) for ax, imp in zip(imp_axes, imps)]
    if imp_axes:
        imp_axes[0].set_ylabel("Rel. int. (%)")
        pass
    if axT:
        draw_uv_table(axT[0], uvrows, st, uv.get("wl"))
    if st["titles"] and not head:
        (axTIC or axes[0]).set_title(res["name"], fontsize=st["font_size"], loc="left")
    fig.align_ylabels()
    if not on_page:
        fig.tight_layout(pad=0.4, h_pad=0.8)
    place_panel_letters(fig, axes + (imp_axes[:1] if imp_axes else [])
                        + (axT[:1] if axT else []), st)
    hid = []
    if uv:
        main_i = [i for i, q in enumerate([q for q in uv["peaks"] if q is uv["main"] or st["uv_label_peaks"]])
                  if q is uv["main"]]
        if main_i:   # main label first, fixed
            labels_uv.insert(0, labels_uv.pop(main_i[0]))
        hid += declutter(axes[0], labels_uv, fixed=1 if main_i else 0, obstacles=[t.xy for t in labels_uv])
    hid += declutter(axM, labels_ms, obstacles=[t.xy for t in labels_ms])
    res["label_handles"] = [{"page": 1, "row": 0, "box": _axbox(axM), "full": res.get("_thr_full", 1 / 1.5),
                             "pct": float(st.get("label_min_pct", 5.0)), "on": bool(st["label_satellites"]),
                             "own": bool(st.get("_label_own"))}]
    for ax, labs in zip(imp_axes, labels_imp):
        hid += declutter(ax, labs, fixed=1, obstacles=[t.xy for t in labs])
    for h in hid:
        print(f"      (label not drawn, no free space: {h})")
    _apply_x_range(fig, res.get("x_range"))
    paths = []
    for fmt in cfg["output"]["formats"]:
        p = f"{out_base}.{fmt}"
        fig.savefig(p, dpi=cfg["output"]["dpi"])
        paths.append(p)
    plt.close(fig)
    return paths


# --------------------------------------------------------------------------------------
# Impurities: MS under each UV impurity peak, with a likely explanation
# --------------------------------------------------------------------------------------
# Monoisotopic mass differences relative to the product (Da). Suggestions, not assignments.
SMALL_DELTAS = [
    ("isomer", 0.0), ("+O", 15.9949), ("−O", -15.9949), ("+2O", 31.9898),
    ("+H$_2$O", 18.0106), ("−H$_2$O", -18.0106), ("+CH$_2$", 14.0157), ("−CH$_2$", -14.0157),
    ("+2H", 2.0157), ("−2H", -2.0157), ("+C$_2$H$_4$", 28.0313), ("−C$_2$H$_4$", -28.0313),
    ("+Ac", 42.0106), ("−Ac", -42.0106), ("+CO$_2$", 43.9898), ("−CO$_2$", -43.9898),
    ("+CO", 27.9949), ("−CO", -27.9949), ("+NH$_3$", 17.0265), ("−NH$_3$", -17.0265),
    ("+tBu", 56.0626), ("−tBu", -56.0626), ("+Boc", 100.0524), ("−Boc", -100.0524),
    ("+Fmoc", 222.0681), ("−Fmoc", -222.0681), ("+Trt", 242.1096), ("−Trt", -242.1096),
    ("+Bn", 90.0470), ("−Bn", -90.0470), ("+TFA", 113.9929), ("+HCOOH", 46.0055),
    ("Cl→H", -33.9610), ("Br→H", -77.9105), ("I→H", -125.8966), ("F→H", -17.9906), ("Cl→OH", -17.9661),
    ("+MeOH", 32.0262), ("+MeCN", 41.0265),
]
ION_TYPES = [("[M+H]$^+$", PROTON, 1), ("[M+2H]$^{2+}$", 2 * PROTON, 2)]


def spectrum_bg_subtracted(run, lo, hi, profile):
    """Sum scans lo..hi and subtract the average of equal-width windows before and after."""
    n = hi - lo + 1
    gap = max(n, 3)
    mz, it = summed_spectrum(run, lo, hi)
    bgs = []
    for a in (lo - gap - n, hi + gap + 1):
        if a >= 0 and a + n - 1 < len(run.rt):
            bgs.append(summed_spectrum(run, a, a + n - 1))
    if not bgs:
        return mz, it
    if profile:
        bg = sum(np.interp(mz, bm, bi, left=0, right=0) for bm, bi in bgs) / len(bgs)
        return mz, np.clip(it - bg, 0, None)
    cm, ci = cluster_sticks(mz, it, 0.2)
    sub = np.zeros_like(ci)
    for bm, bi in bgs:
        bcm, bci = cluster_sticks(bm, bi, 0.2)
        j = np.clip(np.searchsorted(bcm, cm), 1, len(bcm) - 1)
        jj = np.where(np.abs(bcm[j - 1] - cm) < np.abs(bcm[j] - cm), j - 1, j)
        sub += np.where(np.abs(bcm[jj] - cm) < 0.25, bci[jj], 0)
    return cm, np.clip(ci - sub / len(bgs), 0, None)


def xic_apex(run, mzs, t_center, half_win, tol):
    """Retention time of the maximum of each extracted-ion chromatogram within t_center ± half_win."""
    idx = np.where(np.abs(run.rt - t_center) <= half_win)[0]
    rts, mat = [], []
    for i, mz, it in iter_spectra(run, idx):
        rts.append(run.rt[i])
        mat.append([it[np.abs(mz - m) <= tol].sum() for m in mzs])
    rts, mat = np.array(rts), np.array(mat)
    o = np.argsort(rts)
    rts, mat = rts[o], gaussian_filter1d(mat[o], 1.0, axis=0)
    return rts[np.argmax(mat, axis=0)], mat.max(0), np.percentile(mat, 10, axis=0)


def explain_mass(M_imp, M, known, tol):
    cands = []
    for name, mono in known:
        if abs(M_imp - mono) <= tol:
            cands.append((abs(M_imp - mono), name))
    cands.sort()
    return cands[0][1] if cands else None


def analyse_impurities(run, uv, res_main, proc, known, ms_peaks=None):
    """The side peaks worth a spectrum, taken from whichever trace is leading.

    This used to read uv["peaks"] whatever the basis was set to, so choosing TIC
    changed only which peak was called the main one: the impurity panels, and the
    percentages on them, stayed UV. That is backwards in the one case the setting
    exists for - a compound with no useful UV, where the UV "impurities" are noise.
    """
    basis = str(proc.get("peak_basis", "auto")).lower()
    tol = 0.02 if run.profile else 0.35
    M = res_main.get("M")
    out = []
    imp_thr = max(float(proc["impurity_min_pct"]), float(proc.get("uv_min_area_pct", 0.5)))

    if basis == "ms" or not uv or not uv.get("main"):
        # From the chromatogram. NB the percentages that come out are shares of ion
        # current, not of absorbance - see the note where they are labelled.
        if not ms_peaks:
            return []
        main_apex = res_main.get("found_apex", res_main.get("apex"))
        tot = sum(p.area for p in ms_peaks) or 1.0
        imps = []
        for p in ms_peaks:
            if p.apex == main_apex:
                continue
            pct = 100.0 * p.area / tot
            if pct < imp_thr:
                continue
            imps.append({"rt": float(run.rt[p.apex]), "area_pct": pct,
                         "start": float(run.rt[p.lo]), "end": float(run.rt[p.hi]),
                         "_ms": True})
        delay = 0.0
    else:
        if uv["delay_min"] is None:
            return []
        imps = [q for q in uv["peaks"] if q is not uv["main"] and q["area_pct"] >= imp_thr]
        delay = uv["delay_min"]
    for q in sorted(imps, key=lambda q: -q["area_pct"])[: proc["max_impurities"]]:
        t0 = q["rt"] + delay
        hw = max(0.5 * (q["end"] - q["start"]) * 0.6, 0.025)
        lo, hi = int(np.searchsorted(run.rt, t0 - hw)), int(np.searchsorted(run.rt, t0 + hw))
        mz, it = spectrum_bg_subtracted(run, lo, hi, run.profile)
        if not len(it) or it.max() <= 0:
            continue
        cm, ci = sticks(mz, it, run.profile)
        keep = ci >= proc["impurity_ion_min_rel"] * ci.max()
        cm, ci = cm[keep], ci[keep]
        iso = np.zeros(len(cm), bool)
        for i in np.argsort(-ci):
            if not iso[i]:
                for z in (1, 2):
                    for k in (1, 2, 3):
                        iso |= (np.abs(cm - cm[i] - k * 1.00336 / z) < tol + 0.05) & (ci < ci[i])
        cm, ci = cm[~iso], ci[~iso]
        order = np.argsort(-ci)[:8]
        cm, ci = cm[order], ci[order]
        if not len(cm):
            continue
        apex, height, base = xic_apex(run, cm, t0, 0.4, tol + 0.1)
        belongs = (np.abs(apex - t0) <= max(hw, 0.05)) & (height > 3 * np.maximum(base, 1))
        ions = []
        for m, c, b in zip(cm, ci, belongs):
            if not b:
                continue
            expl, mimp = None, None
            for lab, add, z in ION_TYPES:
                Mi = m * z - add
                e = explain_mass(Mi, M, known, tol * z)
                if e:
                    expl, mimp = (e if lab.startswith("[M+H]") else f"{e} {lab.replace('M', '', 1)}"), Mi
                    break
            if expl is None and M:
                # an adduct/in-source fragment of the impurity's own [M+H]+? leave unexplained but give Δ
                Mi = m - PROTON
                expl, mimp = f"Δ {Mi - M:+.{3 if run.profile else 1}f}".replace("-", "−"), Mi
            ions.append({"mz": float(m), "rel": float(c / ci.max()), "explanation": expl, "M_imp": mimp})
        if not ions:
            continue
        rel_max = max(i["rel"] for i in ions)
        for i in ions:
            i["rel"] /= rel_max
        # weak ions that nothing explains are more likely noise than information
        ions = [i for i in ions if not (i["explanation"] and i["explanation"].startswith("Δ") and i["rel"] < 0.10)]
        out.append({"uv_rt": q["rt"], "ms_rt": t0, "area_pct": q["area_pct"], "uv_peak": q,
                    "from_ms": bool(q.get("_ms")),
                    "mz": mz, "int": it / max(it.max(), 1e-12), "ions": sorted(ions, key=lambda i: -i["rel"])})
        print(f"   impurity {q['rt']:.2f} min ({q['area_pct']:.2f} %): " +
              "; ".join(f"{i['mz']:.2f} → {strip_tex(i['explanation']) if i['explanation'] else '?'}" for i in ions))
    return out


def strip_tex(t):
    return t.replace("$", "").replace("^", "").replace("_", "").replace("{", "").replace("}", "")


def draw_impurity(ax, imp, st, profile, scan):
    x, y = imp["mz"], 100 * imp["int"]
    if profile:
        ax.plot(x, y, lw=st["line_width"] * 0.7, color=st["color"])
    else:
        ax.vlines(x, 0, y, lw=st["line_width"] * 0.8, color=st["color"])
    labels = []
    d = 4 if profile else 1
    ions = imp["ions"][:3]
    for i in ions:
        j = np.argmin(np.abs(x - i["mz"]))
        txt = f"{i['mz']:.{d}f}"
        if st["label_assignments"] and i["explanation"]:
            txt += "\n" + i["explanation"]
        labels.append(ax.annotate(txt, (i["mz"], y[j]), xytext=(0, 1.5), textcoords="offset points",
                                  ha="center", va="bottom", fontsize=st["font_size"] - 1.5, linespacing=0.95,
                                  color=st["accent"] if i is ions[0] else st["satellite_color"],
                                  arrowprops=dict(arrowstyle="-", lw=0.3, color=st["satellite_color"],
                                                  shrinkA=0, shrinkB=1, relpos=(0.5, 0))))
    lo = min(i["mz"] for i in ions); hi = max(i["mz"] for i in ions)
    span = max(hi - lo, 40)
    ax.set_xlim(max(scan[0], lo - 0.35 * span), min(scan[1], hi + 0.35 * span))
    ax.set_ylim(0, 150)
    ax.set_yticks([0, 50, 100])
    ax.set_xlabel("m/z", style="italic")
    ax.set_title(f"{imp['uv_rt']:.2f} min ({imp['area_pct']:.1f} %)", fontsize=st["font_size"] - 1, pad=2)
    return labels


# --------------------------------------------------------------------------------------
# Driver
# --------------------------------------------------------------------------------------
def write_csv(path, header, cols):
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(header)
        for row in zip(*cols):
            w.writerow([f"{v:.6g}" if isinstance(v, (float, np.floating)) else v for v in row])


def uv_summary(uv):
    if not uv or not uv["main"]:
        return {}
    return {"uv_wavelength_nm": uv["wl"], "uv_rt_min": round(uv["main"]["rt"], 3),
            "uv_purity_pct": round(uv["main"]["area_pct"], 2),
            "labsolutions_purity_pct": round(uv["labsolutions_pct"], 2) if uv["labsolutions_pct"] is not None else None,
            "uv_ms_delay_s": round(60 * uv["delay_min"], 1),
            "uv_integration_range_min": [round(v, 2) for v in uv["range"]],
            "uv_saturated": bool(uv.get("saturated")),
            "uv_saturation_ratio": (uv.get("saturated") or {}).get("ratio"),
            "uv_purity_is_lower_bound": bool(uv.get("saturated")),
            # How far above zero the trace sits between the peaks, as a share of the
            # tallest. Reported so the two Background modes can be compared on the
            # sample in hand rather than argued about in the abstract: run both, keep
            # whichever gives the lower number. Under ~1 % on a clean trace.
            "uv_baseline_mode": uv.get("baseline_mode"),
            "uv_between_peaks_pct": uv.get("valley_pct"),
            "uv_baseline_ok": bool(uv.get("baseline_ok", True)),
            "uv_snr": uv.get("snr"),
            "uv_peaks": [{"rt": round(q["rt"], 3), "area_pct": round(q["area_pct"], 2)} for q in uv["peaks"]]}


_ZH = {"[M+H]$^+$": 1, "[M+2H]$^{2+}$": 2, "[M+3H]$^{3+}$": 3}


def small_deconv(mz, it, profile, M, ions, proc):
    """Zero-charge spectrum for a compound seen in two or more protonated charge states
    (typically [M+H]+ and [M+2H]2+ for a 1-2 kDa peptide). None with only one charge state:
    a deconvoluted panel would then just be the m/z panel shifted by one proton.

    A mass counts fully only when every charge state carries it, so the singly charged
    fragments and other ions in the m/z panel are pushed down rather than shown as masses."""
    zs = sorted({_ZH[h[0]] for h in ions if h[0] in _ZH})
    if len(zs) < 2 or not M:
        return None
    x, y = to_dense(mz, it, profile)
    wdw = float(min(proc.get("mass_window", 1000), max(25.0, 0.15 * M)))
    step = 0.005 if profile else 0.05
    m, v = deconvolute(x, y, zs, M, wdw, step, 0.0, cov_thr_rel=0.005, cov_full=1.0)
    near = np.abs(m - M) < (0.05 if profile else 0.5)
    ia = int(np.argmax(np.where(near, v, -np.inf)))
    _, found = peak_centroid(m, v, float(m[ia]), half=0.03 if profile else 0.4, frac=0.5)
    return {"mass": m, "int": v, "zs": zs, "window": wdw, "apex": float(m[ia]), "M": float(M),
            "found": found}


def process_small_peak(run, pk, k, mz, it, sample, cfg, trace, all_peaks, uv, tag, base):
    proc = cfg["processing"]
    mono = sample.get("mass_mono") if k == 0 else None
    M, ions, other = assign_small(mz, it, run.profile, mono,
                                  min_rel=float(proc.get("adduct_min_rel", 0.05)),
                                  avg=(sample.get("mass_avg") if (k == 0 and not mono) else None))
    lo_, hi_ = run.scan_window
    dec = small_deconv(mz, it, run.profile, M, ions, proc) if cfg["style"].get("show_deconv", True) else None
    res = {"name": tag, "profile": run.profile, "deconv": dec, "rt": run.rt, "trace": trace, "trace_name": proc["trace"],
           "apex": pk.apex, "window": (pk.lo, pk.hi), "foot": _foot(pk), "other_peaks": [p for p in all_peaks if p is not pk],
           "mz": mz, "int": it, "mz_range": sample.get("mz_range"), "ions": ions, "other_ions": other,
           "M": M, "calc_mono": mono, "uv": uv, "calc_mass": mono, "x_range": sample.get("x_range"),
           "meta": read_meta_txt(run.path), "polarity": run.polarity, "instrument": run.instrument,
           "provenance": {"peak_basis": proc.get("peak_basis"),
                          "uv_threshold_on": proc.get("uv_threshold_on"),
                          "uv_min_area_pct": proc.get("uv_min_area_pct"),
                          "tic_min_prominence": proc.get("tic_min_prominence"),
                          "uv_channel": (uv or {}).get("wl"),
                          "rt_window": f"{run.rt[pk.lo]:.2f}-{run.rt[pk.hi]:.2f} min"},
           "scan_lo": lo_ if lo_ is not None else mz.min(), "scan_hi": hi_ if hi_ is not None else mz.max()}
    # ms_peaks lets the impurity hunt follow the chromatogram when TIC is leading,
    # which is the whole point of the basis setting.
    res["impurities"] = analyse_impurities(run, uv, res, proc, sample.get("_known", []),
                                           ms_peaks=all_peaks)
    figs = make_figure_small(res, cfg, base)
    if cfg["style"].get("show_deconv", True) and not dec:
        print("   (no deconvoluted panel: only one charge state of M was found)")
    mh = next((h for h in ions if h[0].startswith("[M+H]$")), None) or (max(ions, key=lambda h: h[2]) if ions else None)
    strip = lambda t: t.replace("$", "").replace("^", "").replace("_", "").replace("{", "").replace("}", "")
    summary = {
        "name": tag, "file": os.path.basename(run.path), "vendor": run.vendor, "instrument": run.instrument,
        "data": "profile" if run.profile else "centroid", "mode": "small",
        "rt_apex_min": round(float(run.rt[pk.apex]), 3),
        "rt_window_min": [round(float(run.rt[pk.lo]), 3), round(float(run.rt[pk.hi]), 3)],
        "ms_area_pct": round(100 * pk.rel_area, 1),   # MS response, NOT a purity
        "mass_calc_mono": mono, "mass_found_mono": round(M, 4) if M else None,
        "main_ion": f"{strip(mh[0])} {mh[1]:.4f}" if mh else None,
        "delta_da": round(mh[1] - mh[3], 4) if (mh and mono and abs(M - mono) <= 0.05) else None,
        "delta_ppm": round(1e6 * (mh[1] - mh[3]) / mh[3], 1) if (mh and mono and abs(M - mono) <= 0.05) else None,
        "deconv_charges": "+".join(f"{z}+" for z in dec["zs"]) if dec else None,
        "ions": [{"ion": strip(h[0]), "mz": round(h[1], 4), "calc_mz": round(h[3], 4),
                  "rel_pct": round(100 * h[2] / it.max(), 1)} for h in ions],
        "figures": figs, "label_handles": res.get("label_handles"),
        "impurities": [{"uv_rt": round(i["uv_rt"], 3), "area_pct": round(i["area_pct"], 2),
                        "from_ms": bool(i.get("from_ms")),
                        "ions": [{"mz": round(j["mz"], 4), "rel_pct": round(100 * j["rel"], 1),
                                  "explanation": strip_tex(j["explanation"]) if j["explanation"] else None}
                                 for j in i["ions"]]} for i in res["impurities"]],
    }
    summary.update(uv_summary(uv))
    summary["panel"] = save_panel_data(
        cfg["output"]["dir"], tag, run, trace, proc["trace"], uv, pk, "mz", mz, it,
        found=M, calc=mono, calc_label="exact" if mono else None,
        ion_mz=mh[1] if mh else (M + PROTON if M else None),
        calc_ion_mz=mh[3] if (mh and mono) else None, ion_label=mh[0] if mh else None)
    print(f"   -> small molecule: M = {M:.3f} Da; ions: " +
          ", ".join(f"{strip(h[0])} {h[1]:.2f}" for h in ions) +
          (f"; UV purity {summary['uv_purity_pct']} %" if "uv_purity_pct" in summary else ""))
    if cfg["output"]["export_data"]:
        write_csv(base + "_TIC.csv", ["rt_min", proc["trace"]], [run.rt, trace])
        write_csv(base + "_MS_spectrum.csv", ["mz", "intensity"], [mz, it])
        if uv:
            write_csv(base + f"_UV{uv['wl']}.csv", ["rt_min", "mV", "baseline_mV"], [uv["t"], uv["y"], uv["baseline"]])
        with open(base + "_summary.json", "w") as f:
            json.dump(summary, f, indent=2)
    return summary


def process_sample(sample: dict, cfg: dict, deltas) -> list[dict]:
    proc = deep_update(cfg["processing"], sample.get("processing", {}))
    style = deep_update(cfg["style"], sample.get("style", {}))
    # v1.52: a threshold dragged on this sample's preview (whole sample), which also switches
    # the labels on for it; the Options value stays the default for every other sample
    if sample.get("label_min_pct") is not None:
        style = dict(style, label_min_pct=float(sample["label_min_pct"]), label_satellites=True, _label_own=True)
    # satellites are searched down to the label threshold, so lowering it can show more of them
    # (they were only searched down to 5 %, so a lower threshold showed nothing new)
    lm = float(style.get("label_min_pct", 5.0)) / 100.0
    if lm < float(proc.get("satellite_min_rel", 0.05)):
        proc = dict(proc, satellite_min_rel=lm, max_satellites=max(int(proc.get("max_satellites", 6)), 12))
    scfg = dict(cfg, processing=proc, style=style)
    path = sample["file"]
    print(f"\n== {path}")
    run = read_header(path)
    if len(run.rt) == 0:
        raise ValueError(
            "no MS1 spectra in this file. For SCIEX data the .wiff needs its .wiff.scan "
            "companion file - upload both together.")
    name = sample.get("name") or run.run_id
    print(f"   {run.vendor} / {run.instrument}, {'profile' if run.profile else 'centroid'}, "
          f"{len(run.rt)} MS1 scans, {run.rt.min():.2f}-{run.rt.max():.2f} min")
    trace = run.bpc if proc["trace"].upper() == "BPC" else run.tic

    manual = sample.get("rt_windows") or ([sample["rt_window"]] if "rt_window" in sample else None)
    if manual:                                                  # chosen by hand: the first is the main peak
        peaks = []
        for a, b in manual:
            a, b = min(a, b), max(a, b)
            lo, hi = int(np.searchsorted(run.rt, a)), int(np.searchsorted(run.rt, b))
            hi = min(max(hi, lo + 1), len(run.rt) - 1)
            peaks.append(TicPeak(lo + int(np.argmax(trace[lo:hi + 1])), lo, hi, 0, 1.0))
        all_peaks = peaks
        # the UV peak that belongs to the selection, not simply the largest UV peak
        proc = dict(proc, uv_pick="nearest_ms", process_peaks="all")
        sample = dict(sample, rt_window=manual[0])
    else:
        all_peaks = find_tic_peaks(run.rt, trace, proc)
        peaks = all_peaks if proc["process_peaks"] == "all" else all_peaks[:1]
    for p in all_peaks:
        print(f"   TIC peak {run.rt[p.apex]:.3f} min  window {run.rt[p.lo]:.3f}-{run.rt[p.hi]:.3f}  "
              f"area {100 * p.rel_area:.1f}%")

    calc_avg = sample.get("mass_avg")
    tol = proc["delta_tolerance_da"]
    if tol == "auto":
        tol = 1.0 if run.profile else 2.5
    smooth = proc["deconv_smoothing_da"]
    if smooth == "auto":
        smooth = 0.6 if run.profile else 0.0

    # Monoisotopic first: on a 2 kDa compound the average mass sits ~1.5 Da away, which
    # is outside the 0.35 Da search tolerance, so the solvent-front test would find none
    # of the compound anywhere and call the whole run solvent.
    uv_mass = sample.get("mass_mono") or sample.get("mass_avg")
    uv = attach_uv(sample, proc, float(run.rt[peaks[0].apex]), run=run, mass=uv_mass)

    # Let the UV peak choose the main peak, if that is what was asked for. UV is attached
    # above using the MS apex only as a hint for the delay; here the choice is reversed.
    basis = str(proc.get("peak_basis", "auto")).lower()
    if "rt_window" not in sample and uv and uv.get("main") and basis in ("auto", "uv"):
        # The UV peak's own retention time, NOT plus the delay. The delay is measured as
        # (MS apex - UV main), so adding it back collapses want to the MS apex and the
        # "UV decides" basis quietly became "TIC decides" again. The real UV->MS transit
        # is seconds, far inside the 0.30 min tolerance below, so it needs no correction.
        want = float(uv["main"]["rt"])
        near = min(all_peaks, key=lambda p: abs(float(run.rt[p.apex]) - want))
        gap = abs(float(run.rt[near.apex]) - want)
        if gap <= 0.30:
            if near is not peaks[0]:
                print(f"   main peak taken from UV ({uv['main']['rt']:.3f} min) "
                      f"-> MS peak at {run.rt[near.apex]:.3f} min")
            peaks = [near] if proc["process_peaks"] != "all" else all_peaks
        else:
            lo = int(np.searchsorted(run.rt, want - 0.05))
            hi = int(np.searchsorted(run.rt, want + 0.05))
            hi = max(hi, lo + 1)
            print(f"   main peak taken from UV ({uv['main']['rt']:.3f} min); no MS peak within "
                  f"{gap:.2f} min, summing {run.rt[lo]:.3f}-{run.rt[min(hi, len(run.rt) - 1)]:.3f} min")
            peaks = [TicPeak(lo + int(np.argmax(trace[lo:hi + 1])), lo,
                             min(hi, len(run.rt) - 1), 0.0, 1.0)]
        # Only the delay changes when the MS peak moves - the UV trace, its peaks and its
        # main peak are all unchanged. Re-attaching would re-run the solvent-front XIC
        # over every scan a second time for the same answer.
        uv["delay_min"] = float(run.rt[peaks[0].apex]) - float(uv["main"]["rt"])
    mode = proc["mode"]
    known = sample.get("mass_avg") or sample.get("mass_mono")
    # Average mass for the charge search. A low-resolution quad measures close to the
    # average mass; a typed exact mass of a 2 kDa peptide is 1.3 Da below it.
    avg_est = False
    if not calc_avg and sample.get("mass_mono"):
        calc_avg = float(sample["mass_mono"]) * 1.000632
        avg_est = True
    # Peptide or small molecule is decided by the spectrum, not by a mass threshold:
    # the old 2500 Da cut sent peptide A (2 kDa, seen only as 2+ and 3+) down the
    # small-molecule path, which looks for [M+H]+ and so read its 2+ ion as M.
    # With a mass given, 1+ and 2+ count too (the default floor of 3+ is for unknown
    # proteins, where low charges invite M/2 artefacts); the search stays near the mass.
    proc_known = dict(proc, z_min=1, search_window=max(20.0, 0.01 * calc_avg),
                      mass_window=min(float(proc["mass_window"]), max(100.0, 0.1 * calc_avg))) if calc_avg else proc

    results = []
    os.makedirs(cfg["output"]["dir"], exist_ok=True)
    if manual and len(manual) > 1:
        return process_multi(run, peaks, sample, scfg, proc, uv, name, path)
    for k, pk in enumerate(peaks):
        mz, it = summed_spectrum(run, pk.lo, pk.hi)
        if "mz_range" in sample:
            a, b = sample["mz_range"]; w = (mz >= a) & (mz <= b); mz, it = mz[w], it[w]
        x, y = to_dense(mz, it, run.profile)
        coarse = 0.1 if run.profile else 0.2
        charges = []
        pk_proc = proc_known if (calc_avg and k == 0) else proc
        if mode == "auto" and calc_avg and k == 0:
            probe = charge_table(x, y, calc_avg, proc_known)
            # a series that reaches 3+ is a peptide envelope; 1+/2+ alone stays small-molecule
            # (adduct labels, and the small deconvolution panel when both are there)
            mode_k = "peptide" if (len(probe) >= 2 and max(r["z"] for r in probe) >= 3) else "small"
            if mode_k == "peptide":
                main = find_main_mass(x, y, pk_proc, calc_avg, coarse)
                charges = charge_table(x, y, main, pk_proc)
        else:
            if mode != "small":
                main = find_main_mass(x, y, pk_proc, calc_avg if k == 0 else None, coarse)
                charges = charge_table(x, y, main, pk_proc)
            mode_k = mode if mode != "auto" else ("peptide" if len(charges) >= 4 else "small")
        tag = name if len(peaks) == 1 else f"{name}_peak{k + 1}_{run.rt[pk.apex]:.2f}min"
        base = os.path.join(cfg["output"]["dir"], tag)
        if mode_k == "small":
            results.append(process_small_peak(run, pk, k, mz, it, sample, scfg, trace, all_peaks,
                                              uv if k == 0 else None, tag, base))
            continue
        if not charges:
            print("   ! no charge series found"); continue
        zs = [r["z"] for r in charges]
        masses_z = np.array([r["mass"] for r in charges])
        center = calc_avg if (calc_avg and k == 0) else float(np.median(masses_z))
        m, s = deconvolute(x, y, zs, center, pk_proc["mass_window"], 0.05 if run.profile else 0.1, smooth,
                           cov_thr_rel=0.01 if run.profile else 0.03, cov_full=0.5 if run.profile else 0.8)
        apex, cen = peak_centroid(m, s, float(np.median(masses_z)))
        sats, sats_over_cap = find_satellites(m, s, cen, proc, deltas, tol, proc["mass_window"], zs)
        areas = deconv_areas(m, s, cen, sats)
        res = {
            "uv": uv if k == 0 else None, "meta": read_meta_txt(path), "areas": areas,
            "provenance": {"peak_basis": proc.get("peak_basis"),
                           "uv_threshold_on": proc.get("uv_threshold_on"),
                           "uv_min_area_pct": proc.get("uv_min_area_pct"),
                           "tic_min_prominence": proc.get("tic_min_prominence"),
                           "uv_channel": (uv or {}).get("wl"),
                           "rt_window": f"{run.rt[pk.lo]:.2f}-{run.rt[pk.hi]:.2f} min"},
            "polarity": run.polarity, "scan_lo": run.scan_window[0], "scan_hi": run.scan_window[1],
            "calc_mass": sample.get("mass_mono") if k == 0 else None,
            "name": name, "file": path, "vendor": run.vendor, "instrument": run.instrument,
            "profile": run.profile, "rt": run.rt, "trace": trace, "trace_name": proc["trace"],
            "apex": pk.apex, "window": (pk.lo, pk.hi), "foot": _foot(pk),
            "other_peaks": [p for p in all_peaks if p is not pk],
            "mz": mz, "int": it, "mz_range": sample.get("mz_range"), "charges": charges,
            "deconv_mass": m, "deconv_int": s, "center": center,
            "found_apex": apex, "found_mass": cen, "satellites": sats,
            "satellites_over_cap": sats_over_cap, "calc_avg": calc_avg if k == 0 else None,
            "calc_avg_est": avg_est, "x_range": sample.get("x_range"),
        }
        figs = make_figure(res, dict(scfg, processing=pk_proc), base)
        dd = (cen - calc_avg) if (calc_avg and k == 0) else None
        summary = {
            "name": tag, "file": os.path.basename(path), "vendor": run.vendor, "instrument": run.instrument,
            "data": "profile" if run.profile else "centroid",
            "rt_apex_min": round(float(run.rt[pk.apex]), 3),
            "rt_window_min": [round(float(run.rt[pk.lo]), 3), round(float(run.rt[pk.hi]), 3)],
            "ms_area_pct": round(100 * pk.rel_area, 1),   # MS response, NOT a purity
            "charges": f"{min(zs)}+ to {max(zs)}+ ({len(zs)} states)",
            "mass_found_deconv": round(cen, 2),
            "mass_found_charge_mean": round(float(masses_z.mean()), 2),
            "mass_found_charge_sd": round(float(masses_z.std(ddof=1)) if len(zs) > 1 else 0.0, 2),
            "mass_calc_avg": calc_avg if k == 0 else None,
            "mass_calc_mono": sample.get("mass_mono") if k == 0 else None,
            "delta_da": round(dd, 2) if dd is not None else None,
            "delta_ppm": round(1e6 * dd / calc_avg) if dd is not None else None,
            "satellites": [{"mass": round(s_["mass"], 2), "delta": round(s_["delta"], 2),
                            "rel_pct": round(100 * s_["rel"], 1), "match": s_["match"]} for s_ in sats],
            "per_charge": [{"z": r["z"], "mz": round(r["mz_centroid"], 4), "mass": round(r["mass"], 2)}
                           for r in charges],
            "figures": figs, "label_handles": res.get("label_handles"),
            "mode": "peptide",
        }
        summary["areas"] = [{"mass": round(a["mass"], 2),
                             "delta": None if a["delta"] is None else round(a["delta"], 2),
                             "match": strip_tex(a["match"]) if a.get("match") else None,
                             "ms_area_pct": round(a["area_pct"], 1)} for a in areas]
        summary.update(uv_summary(uv if k == 0 else None))
        print(f"   -> {summary['charges']}; mass {cen:.2f} Da (deconv), "
              f"{summary['mass_found_charge_mean']:.2f} ± {summary['mass_found_charge_sd']:.2f} Da (charge states)"
              + (f"; Δ {dd:+.2f} Da vs calc" if dd is not None else ""))
        for s_ in sats:
            print(f"      satellite {s_['mass']:.1f} (Δ {s_['delta']:+.1f}, {100 * s_['rel']:.0f}%) {s_['match'] or ''}")
        if cfg["output"]["export_data"]:
            write_csv(base + "_TIC.csv", ["rt_min", proc["trace"]], [run.rt, trace])
            if uv and k == 0:
                write_csv(base + f"_UV{uv['wl']}.csv", ["rt_min", "mV", "baseline_mV"], [uv["t"], uv["y"], uv["baseline"]])
            write_csv(base + "_MS_spectrum.csv", ["mz", "intensity"], [mz, it])
            sel = np.abs(m - center) <= proc["mass_window"]
            write_csv(base + "_deconvoluted.csv", ["mass_Da", "intensity"], [m[sel], s[sel]])
            with open(base + "_summary.json", "w") as f:
                json.dump(summary, f, indent=2)
        mono_ = sample.get("mass_mono") if k == 0 else None
        summary["panel"] = save_panel_data(
            cfg["output"]["dir"], tag, run, trace, proc["trace"], uv if k == 0 else None, pk, "mass", mz, it,
            found=cen, zs=zs, calc=(calc_avg if (calc_avg and k == 0) else mono_),
            calc_label="MW" if (calc_avg and k == 0) else ("exact" if mono_ else None))
        results.append(summary)
    return results



# --------------------------------------------------------------------------------------
# Several peaks chosen by hand: one figure, one row per peak (spectrum | mass)
# --------------------------------------------------------------------------------------
PEAK_COLOURS = ["#1D6FD0", "#C27A12", "#2E9E6B", "#7A5AA8", "#B0407A", "#5F5E5A"]


def ladder(mz, it, profile, expected=None, rel=0.04, zmax=None, tol=None):
    """Charge states of the main peaks in a spectrum, simplest reading first.

    1. The expected mass (if given) claims every peak that fits it at some charge.
    2. Then, tallest unassigned peak first: the LOWEST charge at which it has a partner
       one charge up or down - the reading that needs no dimer (M vs 2M at doubled z).
    3. That mass claims every remaining peak that fits; repeat. Leftovers stay unassigned.
    Returns (species, unassigned); species = {"M", "ions": [(mz, z, int)], "int"}."""
    tol = tol or (0.03 if profile else 0.45)
    s_mz, s_it = sticks(mz, it, profile)
    if not len(s_it):
        return [], []
    keep = s_it >= rel * s_it.max()
    pm, pi = s_mz[keep], s_it[keep]
    order = np.argsort(pi)[::-1]
    used = np.zeros(len(pm), bool)
    pk = []
    gap = 0.3 if profile else 0.7             # isotopes of one ion count once
    for i in order:
        if used[i]:
            continue
        used |= np.abs(pm - pm[i]) < gap
        pk.append((pm[i], pi[i]))
    pk = np.array(pk)
    hi_mz = float(pk[:, 0].max())
    left = set(range(len(pk)))
    out = []
    skipped = []

    def fits(j, M, z):
        t = tol if not profile else max(tol, 2.5 / z) if expected and M == expected else tol
        return abs(pk[j, 0] - (M / z + PROTON)) < t

    def claim(M, zlim):
        mem = {}
        for j in list(left):
            for z in range(1, zlim + 1):
                if fits(j, M, z):
                    mem[j] = z
                    break
        return mem

    def add(mem, expected_flag=False):
        Ms = [z * (pk[j, 0] - PROTON) for j, z in mem.items()]
        w = [pk[j, 1] for j in mem]
        out.append({"M": float(np.average(Ms, weights=w)), "expected": expected_flag,
                    "ions": sorted([(float(pk[j, 0]), z, float(pk[j, 1])) for j, z in mem.items()],
                                   key=lambda t: -t[1]),
                    "int": float(sum(w))})
        for j in mem:
            left.discard(j)

    if expected:
        zl = zmax or max(1, int(expected / 300) + 1)
        mem = claim(expected, zl)
        if mem:
            add(mem, True)
    def zcap(m):
        # Highest charge worth trying for a peak at m/z m: masses up to ~80 kDa. A fixed 12 made
        # the right reading of a 10.8 kDa protein's 16+ ion impossible, so 677.0 came back as the
        # 2+ of 1352 Da (paired with 1353.0, which is really its 8+).
        return zmax or int(min(80, max(12, 80000 / max(m, 1.0))))

    def run_of(mem, z0):
        """Keep only the contiguous charge series around z0 (one missing state allowed): a real
        ESI envelope is a run of neighbouring charges; scattered hits are chance matches, which a
        busy spectrum offers at high charge (a noisy tail once read as 54 kDa at 30+ to 60+)."""
        zs = sorted(set(mem.values()))
        if z0 not in zs:
            return {}
        k = zs.index(z0)
        a = b = k
        while a > 0 and zs[a] - zs[a - 1] <= 2:
            a -= 1
        while b < len(zs) - 1 and zs[b + 1] - zs[b] <= 2:
            b += 1
        keep = set(zs[a:b + 1])
        return {j: z for j, z in mem.items() if z in keep}

    def enough(mem):
        """A series worth believing. Above 3+ at least three ions (two agree by chance far too
        often on a quad: 1038.9 and 1246.4 "are" 6+ and 5+ of 6224). And a protein carrying
        many charges shows many charge states: at least a third of its highest charge (18+ needs
        6 states; random peaks reach 3 or 4 at 12+ to 22+)."""
        if not mem:
            return False
        zt = max(mem.values())
        if zt < 4 and len(mem) < 3:
            # Two ions at low charge also agree by chance: on a small molecule's spectrum, 170.1
            # and 255.1 "were" 3+ and 2+ of 507.8 while 214 and 514 stood tall beside them.
            # Such a pair must hold one of the spectrum's main ions (≥ 25 % of the base peak).
            return max(pk[j, 1] for j in mem) >= 0.25 * pk[:, 1].max()
        return zt < 4 or len(mem) >= max(3, -(-zt // 3))

    def zall(M):
        # every charge whose ion falls inside the measured m/z range
        return max(1, int(M / max(float(pk[:, 0].min()) - PROTON, 1.0)) + 1)

    while True:
        cand = None
        for i in sorted(left, key=lambda j: -pk[j, 1]):
            # Every charge at which this peak has a partner one charge up or down; of those, the
            # reading that explains the MOST peaks wins, and among equals the lowest charge (the
            # reading that needs no dimer). "Lowest charge with a partner" alone picks a chance
            # pairing for proteins, whose many charge states line up with low-z readings by accident.
            best = None
            for z in range(1, zcap(pk[i, 0]) + 1):
                M = z * (pk[i, 0] - PROTON)
                if not any(fits(j, M, z2) for j in left if j != i for z2 in (z - 1, z + 1) if z2 >= 1):
                    continue
                mem_ = run_of(claim(M, zall(M)), z)
                if not enough(mem_):
                    continue
                n = len(mem_)
                if best is None or n > best[2]:
                    best = (M, z, n)
            if best:
                cand = best[:2]
                break
        if cand is None:
            break
        mem = run_of(claim(cand[0], zall(cand[0])), cand[1])
        # A dimer reading: 2M at every even charge explains the same ions as M at half the charge,
        # plus a few chance odd ones, so it can out-count M (a protein tail read as 21634 Da from
        # 12+, 14+ ... 36+). When most of its charges are even and M/2 stands as a series, take M/2.
        while mem and cand[1] % 2 == 0:
            zs_ = list(mem.values())
            half = run_of(claim(cand[0] / 2, zall(cand[0] / 2)), cand[1] // 2)
            if sum(z % 2 == 0 for z in zs_) < 0.75 * len(zs_) or not enough(half):
                break
            cand, mem = (cand[0] / 2, cand[1] // 2), half
        if not enough(mem):
            for j in mem:
                left.discard(j)
                skipped.append(j)
            continue
        add(mem)
    for j in skipped:
        left.add(j)
    un = [(float(pk[j, 0]), float(pk[j, 1])) for j in left]
    return out, un


def analyse_window(run, pk, proc, expected=None, mono=None, avg=None):
    """Spectrum of one hand-picked window -> main species, its charge states, mass panel data."""
    mz, it = summed_spectrum(run, pk.lo, pk.hi)
    sp, un = ladder(mz, it, run.profile, expected)
    main = next((s for s in sp if s["expected"]), None) or (max(sp, key=lambda s: s["int"]) if sp else None)
    single = None
    # No charge series: say so rather than guess (reading the tallest peak as [M+H]+ is
    # a guess that looks like a result). A mass typed for this peak would anchor it.
    out = {"mz": mz, "int": it, "species": sp, "main": main, "unassigned": un,
           "rt_lo": float(run.rt[pk.lo]), "rt_hi": float(run.rt[pk.hi]), "rt_apex": float(run.rt[pk.apex])}
    if main is not None and (mono or avg) and not main.get("expected"):
        # A mass was typed and no series fits it: if the typed compound is there as a small
        # molecule ([M+H]+, [M+Na]+ …), that is the answer, not an unrelated series beside it
        # (KD019: a 340 Da NHS ester read as "728.5 Da from 2+, 3+").
        _M, _hits, _o = assign_small(mz, it, run.profile, mono, min_rel=float(proc.get("adduct_min_rel", 0.05)),
                                     avg=avg if not mono else None)
        if _hits:
            main = None
            out["main"] = None
    if main is not None and {z for _, z, _ in main["ions"]} == {1}:
        main = None                      # only 1+: that is a small molecule, not a series to deconvolute
        out["main"] = None
    if main is None:
        # No charge series: read it as a small molecule, the same way a single window is read
        # (assign_small: [M+H]+, [M+2H]2+ ... that agree on one M, or the mass typed for it).
        # Only when that finds nothing does the row say so.
        M, hits, other = assign_small(mz, it, run.profile, mono,
                                      min_rel=float(proc.get("adduct_min_rel", 0.05)), avg=avg if not mono else None)
        if (mono or avg) and not hits:
            out["missing_mass"] = float(mono or avg)       # the typed mass is not in this spectrum: say so
        if hits and M:
            out["main"] = {"M": float(M), "small": True, "expected": bool(expected), "hits": hits, "other": other,
                           "ions": [(h[1], ADDUCT_Z.get(h[0], 1), h[2]) for h in hits]}
            out.update(found=float(M), zs=sorted({i[1] for i in out["main"]["ions"]}), small=True,
                       ion_mz=float(hits[0][1]), ion_label=hits[0][0], calc_ion_mz=float(hits[0][3]) if mono else None)
        return out
    zs = sorted({z for _, z, _ in main["ions"]})
    if len(zs) >= 2:
        x, y = to_dense(mz, it, run.profile)
        win = max(60.0, 0.06 * main["M"])
        m, s = deconvolute(x, y, zs, main["M"], win, 0.05 if run.profile else 0.1,
                           0.6 if run.profile else 0.0, cov_thr_rel=0.01 if run.profile else 0.03,
                           cov_full=0.5 if run.profile else 0.8)
        apex, cen = peak_centroid(m, s, main["M"])
        out.update(mass_axis=m, mass_int=s, found=cen, zs=zs, deconvoluted=True)
    else:
        # One charge state: nothing to deconvolute - the same peak put on a mass axis
        z = zs[0]
        x, y = to_dense(mz, it, run.profile)
        sel = np.abs(x - (main["M"] / z + PROTON)) < 6.0 / z
        out.update(mass_axis=z * (x[sel] - PROTON), mass_int=y[sel], found=main["M"], zs=zs, deconvoluted=False)
    return out


def make_figure_multi(name, run, rows, uv, cfg, out_base, meta=None, calc=None, x_range=None, panels=None):
    """Several windows chosen by hand: one report per sample.

    A = the overview (UV and TIC with every window shaded and numbered); then one lettered row
    per window: its m/z spectrum and its mass panel (deconvolution, or with one charge state the
    same peak on a mass axis). `panels` (one {"spec": bool, "mass": bool} per window, from the ✕
    on the preview) can leave out either panel; the other then takes the whole row. A window
    without a charge series shows its spectrum across the row. On a page: the overview and three
    peaks on page 1, then four per page. Returns (paths, boxes): boxes say where each row's panels
    sit on its page, in figure fractions, so the page can put its ✕ / + on them."""
    st = cfg["style"]
    setup_style(st)
    show_uv = bool(uv) and st.get("show_uv", True)
    show_tic = st.get("show_tic", True) or not show_uv
    res_head = {"name": name, "meta": meta or {}, "instrument": run.instrument, "polarity": run.polarity,
                "scan_lo": run.scan_window[0], "scan_hi": run.scan_window[1], "uv": uv if show_uv else None,
                "rt": run.rt}
    head = method_lines(res_head, st) if st.get("show_method") else None
    head = (head or [name]) + [f"{len(rows)} peaks chosen by hand"]
    n = len(rows)
    col, lw = st["color"], st["line_width"]
    on_page = str(st.get("page", "none")).lower() in PAGE_MM
    x0, x1 = (x_range if x_range else (float(run.rt.min()), float(run.rt.max())))
    lo, hi = run.scan_window
    mz_lo = lo if lo else min(float(w["mz"].min()) for w in rows if len(w["mz"]))
    mz_hi = hi if hi else max(float(w["mz"].max()) for w in rows if len(w["mz"]))
    pad = 0.03 * (mz_hi - mz_lo)

    def has_mass(w):
        return w.get("main") is not None and "mass_axis" in w and len(w["mass_axis"])

    def want(i):
        p = (panels[i] if panels and i < len(panels) and isinstance(panels[i], dict) else {}) or {}
        spec, mass = p.get("spec", True) is not False, p.get("mass", True) is not False
        if not has_mass(rows[i]):
            mass = False
        if not spec and not mass:
            spec = True
        return spec, mass

    # pages: everything on one sheet unless it is a real page with more than three peaks
    chunks = [list(range(n))]
    if on_page and n > 3:
        chunks = [list(range(3))] + [list(range(k, min(n, k + 4))) for k in range(3, n, 4)]

    def overview(fig, gs, r):
        axes = []
        if show_uv:
            ax = fig.add_subplot(gs[r, :]); r += 1
            t, y, b = (np.asarray(uv[k], float) for k in ("t", "y", "baseline"))
            yc = y - b
            inwin = (t >= x0) & (t <= x1)
            top = float(yc[inwin].max()) if inwin.any() and yc[inwin].max() > 0 else 1.0
            ax.plot(t, 100 * yc / top, color=col, lw=lw)
            dly = float(uv.get("delay_min") or 0.0)
            dly = dly if abs(dly) < 0.5 else 0.0
            placed_uv = []
            for i, w in enumerate(rows):
                c = PEAK_COLOURS[i % len(PEAK_COLOURS)]
                k = (t >= w["rt_lo"] - dly) & (t <= w["rt_hi"] - dly)
                if k.any():
                    ax.fill_between(t[k], 0, 100 * yc[k] / top, color=c, alpha=0.25, lw=0)
                    j = int(np.argmax(np.where(k, yc, -np.inf)))
                    pct = f"\n{w['uv_share']:.0f} %" if (w.get("uv_share") is not None and n > 1) else ""
                    # neighbouring labels closer than ~8 % of the axis: the second one goes higher
                    near = any(abs(t[j] - q) < 0.08 * (x1 - x0) for q in placed_uv)
                    placed_uv.append(t[j])
                    ax.annotate(f"{i + 1}\n{t[j]:.2f} min{pct}", (t[j], 100 * yc[j] / top),
                                xytext=(0, 2 + (st["font_size"] * 3.6 if near else 0)),
                                textcoords="offset points", ha="center", va="bottom", color=c,
                                fontsize=st["font_size"] - 1, fontweight="bold")
            ax.set_xlim(x0, x1); ax.set_ylim(-3, 160 if len(placed_uv) > 1 else 135)
            ax.set_ylabel(f"A$_{{{uv['wl']}}}$ (%)"); ax.set_xlabel("Retention time (min)")
            ax.text(0.99, 0.94, f"UV {uv['wl']} nm", transform=ax.transAxes, ha="right", va="top",
                    fontsize=st["font_size"] - 1)
            if n > 1 and all(w.get("uv_share") is not None for w in rows):
                ax.text(0.99, 0.84, "picked peaks " + " : ".join(str(i + 1) for i in range(n)) + " = "
                        + " : ".join(f"{w['uv_share']:.0f}" for w in rows) + " (UV area)",
                        transform=ax.transAxes, ha="right", va="top", fontsize=st["font_size"] - 1.5)
            axes.append(ax)
        if show_tic:
            ax = fig.add_subplot(gs[r, :]); r += 1
            tr = np.asarray(run.tic, float)
            inwin = (run.rt >= x0) & (run.rt <= x1)
            top = float(tr[inwin].max()) or 1.0
            ax.plot(run.rt, 100 * tr / top, color=col, lw=lw)
            for i, w in enumerate(rows):
                c = PEAK_COLOURS[i % len(PEAK_COLOURS)]
                ax.axvspan(w["rt_lo"], w["rt_hi"], color=c, alpha=0.2, lw=0)
                ax.text((w["rt_lo"] + w["rt_hi"]) / 2, 104, str(i + 1), ha="center", color=c, fontweight="bold",
                        fontsize=st["font_size"] - 1)
            ax.set_xlim(x0, x1); ax.set_ylim(0, 114)
            ax.set_ylabel("Rel. intensity (%)"); ax.set_xlabel("Retention time (min)")
            ax.text(0.01, 0.92, "TIC", transform=ax.transAxes, va="top", fontsize=st["font_size"] - 1)
            axes.append(ax)
        return axes, r

    def spectrum(ax, i, w, title):
        c = PEAK_COLOURS[i % len(PEAK_COLOURS)]
        mz, it = w["mz"], w["int"]
        yy = 100 * it / it.max() if len(it) and it.max() > 0 else it
        if run.profile:
            ax.plot(mz, yy, color=col, lw=lw * 0.7)
        else:
            ax.vlines(mz, 0, yy, color=col, lw=lw * 0.7)
        labs, ionpairs = [], []
        m_ = w.get("main")
        if m_ and m_.get("small"):
            # small molecule: each ion with its name, M top right (as in the one-window report)
            for lab_, x_, _c, _t in m_["hits"]:
                k = np.abs(mz - x_) < (0.05 if run.profile else 0.5)
                h = float(yy[k].max()) if k.any() else 0.0
                t = ax.annotate(f"{x_:.{4 if run.profile else 1}f}\n{lab_}", (x_, h), xytext=(0, 2),
                                textcoords="offset points", ha="center", va="bottom",
                                fontsize=st["font_size"] - 2, linespacing=1.05, color=col)
                labs.append(t)
            # the other ions above the "Label other m/z peaks" threshold, grey, m/z only (as in the
            # one-window report): a co-eluting compound or an impurity stays visible
            # v1.52: compared with the height as plotted (% of the tallest peak), so the dragged
            # line on the preview and the labels agree: every peak above the line is labelled
            if w.get("label_min_pct") is not None or st.get("label_satellites", True):
                pct_ = thr_of(w, st)
                for x_, c_ in sorted(m_.get("other", []), key=lambda h: -h[1]):
                    k = np.abs(mz - x_) < (0.05 if run.profile else 0.5)
                    h = float(yy[k].max()) if k.any() else 0.0
                    if h < pct_:
                        continue
                    labs.append(ax.annotate(f"{x_:.{4 if run.profile else 1}f}", (x_, h), xytext=(0, 1.5),
                                            textcoords="offset points", ha="center", va="bottom",
                                            fontsize=st["font_size"] - 2.5, color=st["satellite_color"]))
            ax.text(0.99, 0.95, f"M = {m_['M']:.{3 if run.profile else 2}f} Da", transform=ax.transAxes, ha="right",
                    va="top", fontweight="bold", fontsize=st["font_size"] - 1)
        elif m_:
            for (x_, z, _i) in m_["ions"]:
                k = np.abs(mz - x_) < (0.05 if run.profile else 0.5)
                h = float(yy[k].max()) if k.any() else 0.0
                t, cc = ion_label(ax, x_, z, h, st, col, st["font_size"] - 2, linespacing=1.05)
                labs.append(t)
                ionpairs.append((t, cc))
        ax.set_xlim(mz_lo - pad, mz_hi + pad); ax.set_ylim(0, 132)
        ax.set_xlabel("m/z", style="italic"); ax.set_ylabel("Rel. intensity (%)")
        if title:
            ax.set_title(title, loc="left", color=c, fontsize=st["font_size"], fontweight="bold")
        if not m_:
            msg = (f"no ion of the entered mass ({w['missing_mass']:.2f} Da) in this window" if w.get("missing_mass")
                   else "no charge series found in this window")
            ax.text(0.99, 0.95, msg, transform=ax.transAxes, ha="right",
                    va="top", color=st["problem_color"], fontsize=st["font_size"] - 1.5)
        return labs, ionpairs

    def masspanel(ax, i, w, title):
        c = PEAK_COLOURS[i % len(PEAK_COLOURS)]
        m_ = w["main"]
        ma, mi = np.asarray(w["mass_axis"]), np.asarray(w["mass_int"])
        win = max(60.0, 0.06 * m_["M"])
        sel = np.abs(ma - w["found"]) <= win
        ym = 100 * mi / mi[sel].max() if sel.any() and mi[sel].max() > 0 else mi
        if w["deconvoluted"]:
            ax.plot(ma[sel], ym[sel], color=col, lw=lw)
        else:
            ax.vlines(ma[sel], 0, ym[sel], color=col, lw=lw)
        ax.text(w["found"], 104, f"{w['found']:.1f}", ha="center", color=c, fontweight="bold",
                fontsize=st["font_size"] - 0.5)
        ax.set_xlim(w["found"] - win, w["found"] + win); ax.set_ylim(0, 128)
        ax.set_xlabel("Deconvoluted mass (Da)" if w["deconvoluted"] else "Mass (Da)")
        ax.set_ylabel("Rel. intensity (%)")
        zs = w["zs"]
        note = (f"{min(zs)}+ to {max(zs)}+" if len(zs) > 2 else ", ".join(f"{z}+" for z in zs)) if w["deconvoluted"] \
            else f"from [M+{'' if zs[0] == 1 else zs[0]}H]$^{{{'' if zs[0] == 1 else zs[0]}+}}$ only (1 charge state)"
        if title:
            ax.set_title(title, loc="left", color=c, fontsize=st["font_size"], fontweight="bold")
        ax.text(0.01, 0.97, note, transform=ax.transAxes, ha="left", va="top",
                fontsize=st["font_size"] - 1.5, color=st["satellite_color"])
        lines = []
        cm = w.get("calc")
        if cm:
            lines.append(f"Calc. ({cm[1]}): {cm[0]:.2f} Da")
        lines.append(f"Found: {w['found']:.2f} Da")
        if st["show_result_box"]:
            ax.text(0.98, 0.97, "\n".join(lines), transform=ax.transAxes, ha="right", va="top",
                    fontsize=st["font_size"] - 1.5, linespacing=1.15)

    letters = iter(panel_letters(st, 1 + n) if st.get("panel_labels", True) else [None] * (1 + n))
    figs, boxes = [], []
    for pg, idx in enumerate(chunks):
        first = pg == 0
        ratios = (([1.0] if show_uv else []) + ([0.9] if show_tic else []) if first else []) + [1.15] * len(idx)
        sst = st
        if not on_page:
            sst = dict(st, height_mm=st["height_mm"] * (0.55 + 0.38 * n))
        fig, gs = new_figure(sst, ratios, head if first else [f"{name} — page {pg + 1}"], ncols=2)
        lettered = []
        r = 0
        if first:
            ov, r = overview(fig, gs, r)
            lettered.append((ov[0], next(letters)))
        rowaxes = []
        for i in idx:
            w = rows[i]
            spec_on, mass_on = want(i)
            title = f"Peak {i + 1} · {w['rt_lo']:.2f}–{w['rt_hi']:.2f} min"
            axs = axm = None
            if spec_on and mass_on:
                axs = fig.add_subplot(gs[r, 0]); axm = fig.add_subplot(gs[r, 1])
            elif spec_on:
                axs = fig.add_subplot(gs[r, :])
            else:
                axm = fig.add_subplot(gs[r, :])
            r += 1
            labs, pairs = spectrum(axs, i, w, title) if axs is not None else ([], [])
            if axm is not None:
                masspanel(axm, i, w, None if axs is not None else title)
            lettered.append((axs if axs is not None else axm, next(letters)))
            rowaxes.append((i, axs, axm, labs, pairs, spec_on, mass_on))
        if not on_page:
            fig.tight_layout(pad=0.4, h_pad=0.8, w_pad=0.8)
        for (i, axs, axm, labs, pairs, spec_on, mass_on) in rowaxes:
            if axs is not None:
                declutter(axs, labs, obstacles=[t.xy for t in labs])
                sync_ion_labels(pairs)
        fig.canvas.draw()
        for ax, lab in lettered:
            if lab:
                p_ = ax.get_position()
                fig.text(max(p_.x0 - 0.062, 0.006), min(p_.y1 + 0.006, 0.995), lab,
                         fontweight="bold", fontsize=st["font_size"] + 1, va="bottom", ha="left")
        for (i, axs, axm, labs, pairs, spec_on, mass_on) in rowaxes:
            bb = lambda a: None if a is None else [round(v, 4) for v in (a.get_position().x0, a.get_position().y0,
                                                                         a.get_position().x1, a.get_position().y1)]
            m_i = rows[i].get("main")
            boxes.append({"peak": i + 1, "page": pg + 1, "spec": bb(axs), "mass": bb(axm),
                          "mass_available": bool(has_mass(rows[i])),
                          **({"thr": {"full": 100.0 / 132.0, "pct": thr_of(rows[i], st),
                                      "on": rows[i].get("label_min_pct") is not None or bool(st.get("label_satellites", True)),
                                      "own": rows[i].get("label_min_pct") is not None}}
                             if (axs is not None and m_i and m_i.get("small")) else {})})
        figs.append(fig)

    paths = []
    for fmt in cfg["output"]["formats"]:
        if fmt == "pdf" and len(figs) > 1:
            from matplotlib.backends.backend_pdf import PdfPages
            p = f"{out_base}.pdf"
            with PdfPages(p) as pdf:
                for f_ in figs:
                    pdf.savefig(f_)
            paths.append(p)
            continue
        for pg, f_ in enumerate(figs):
            p = f"{out_base}.{fmt}" if pg == 0 else f"{out_base}_p{pg + 1}.{fmt}"
            f_.savefig(p, dpi=cfg["output"]["dpi"])
            paths.append(p)
    for f_ in figs:
        plt.close(f_)
    return paths, boxes


def process_multi(run, peaks, sample, cfg, proc, uv, name, path):
    """Several windows chosen by hand -> one figure with a row per window."""
    mono, avg = sample.get("mass_mono"), sample.get("mass_avg")
    # what the instrument shows: resolved isotopes (QTOF) -> exact mass; else the envelope -> MW
    if run.profile:
        calc = (mono, "exact") if mono else ((avg, "MW") if avg else None)
    else:
        calc = (avg, "MW") if avg else ((mono, "exact") if mono else None)
    rows = []
    for k, pk in enumerate(peaks):
        w = analyse_window(run, pk, proc, expected=(avg or (mono * 1.000632 if mono else None)) if k == 0 else None,
                           mono=mono if k == 0 else None, avg=avg if k == 0 else None)
        # a small molecule is compared with its exact mass, a protein with its MW
        w["calc"] = (((mono, "exact") if mono else calc) if w.get("small") else calc) if k == 0 else None
        # v1.52: the label threshold dragged on this window's spectrum in the preview (None: Options)
        lp = (sample.get("label_min_pcts") or [None] * len(peaks))
        w["label_min_pct"] = lp[k] if k < len(lp) else None
        rows.append(w)
        mm = w.get("main")
        print(f"   peak {k + 1} {w['rt_lo']:.2f}-{w['rt_hi']:.2f} min: " +
              (f"small molecule, M {w['found']:.3f} Da ({', '.join(h[0].replace('$', '') + f' {h[1]:.2f}' for h in mm['hits'])})" if (mm and mm.get("small")) else
               f"M {w['found']:.2f} Da from {', '.join(f'{z}+' for z in w.get('zs', []))}"
               + ("" if w.get("deconvoluted") else " (one charge state)") if mm else "no charge series"))
    # UV area of each window (the band shifted by the UV→MS delay), as % of all UV peaks (the
    # same total the purity uses) and as share of the picked windows together (they add to 100 %)
    if uv and uv.get("peaks"):
        t_, yc_ = np.asarray(uv["t"], float), np.clip(np.asarray(uv["y"], float) - np.asarray(uv["baseline"], float), 0, None)
        dly = float(uv.get("delay_min") or 0.0); dly = dly if abs(dly) < 0.5 else 0.0
        tot = sum(max(q.get("area", 0.0), 0.0) for q in uv["peaks"]) or None
        areas = []
        for w in rows:
            k = (t_ >= w["rt_lo"] - dly) & (t_ <= w["rt_hi"] - dly)
            areas.append(float(_trapz(yc_[k], t_[k])) if k.sum() > 1 else 0.0)
        s_ = sum(areas)
        for w, a in zip(rows, areas):
            w["uv_pct"] = 100 * a / tot if tot else None
            w["uv_share"] = 100 * a / s_ if s_ > 0 else None
        print("   UV " + str(uv["wl"]) + " nm, picked windows: " + "; ".join(
            f"{k + 1}: {w['uv_pct']:.1f} % of all UV, {w['uv_share']:.1f} % of the picked" for k, w in enumerate(rows)
            if w.get("uv_pct") is not None))
    base = os.path.join(cfg["output"]["dir"], name)
    figs, boxes = make_figure_multi(name, run, rows, uv, cfg, base, read_meta_txt(path),
                                    x_range=sample.get("x_range"), panels=sample.get("window_panels"))
    w0 = rows[0]
    small0 = bool(w0.get("small"))
    panel_ok = bool(w0.get("main")) and save_panel_data(
        cfg["output"]["dir"], name, run, run.bpc if proc["trace"].upper() == "BPC" else run.tic, proc["trace"],
        uv, peaks[0], "mz" if small0 else "mass", w0["mz"], w0["int"], found=w0.get("found"),
        zs=None if small0 else w0.get("zs"),
        calc=calc[0] if calc else None, calc_label=calc[1] if calc else None,
        ion_mz=w0.get("ion_mz"), calc_ion_mz=w0.get("calc_ion_mz"), ion_label=w0.get("ion_label"))
    out = []
    for k, w in enumerate(rows):
        cm = w.get("calc")
        found = w.get("found")
        d = (found - cm[0]) if (cm and found is not None) else None
        out.append({"name": f"{name}_peak{k + 1}" if k else name, "file": os.path.basename(path),
                    "vendor": run.vendor, "instrument": run.instrument,
                    "data": "profile" if run.profile else "centroid", "mode": "manual",
                    "rt_apex_min": round(w["rt_apex"], 3), "rt_window_min": [round(w["rt_lo"], 3), round(w["rt_hi"], 3)],
                    "charges": ", ".join(f"{z}+" for z in w.get("zs", [])),
                    "mass_found_deconv": None if found is None else round(found, 2),
                    "mass_calc_avg": sample.get("mass_avg") if k == 0 else None,
                    "mass_calc_mono": sample.get("mass_mono") if k == 0 else None,
                    "delta_da": None if d is None else round(d, 2), "peak": k + 1,
                    "uv_window_pct": None if w.get("uv_pct") is None else round(w["uv_pct"], 2),
                    "uv_share_pct": None if w.get("uv_share") is None else round(w["uv_share"], 1),
                    "figures": figs, **({"panel": panel_ok} if k == 0 else {}), **({"panel_boxes": boxes, "pages": max(b["page"] for b in boxes)}
                                        if (k == 0 and boxes) else {}),
                    **(uv_summary(uv) if (uv and k == 0) else {})})
        if k == 0 and w.get("uv_pct") is not None:
            # the purity of what you picked as peak 1, not of the peak the tool would have chosen
            out[-1]["uv_purity_auto_pct"] = out[-1].get("uv_purity_pct")
            out[-1]["uv_purity_pct"] = round(w["uv_pct"], 2)
    return out


# ----------------------------------------------------------------------------- main-figure panel
# One small figure for a paper from one finished sample: the chromatogram (TIC or UV) with the
# mass as an inset (or side by side), at a size set in mm. Its data are kept at render time in
# <output>/_panel_data/<name>.npz, so the panel never redoes the sample; only the mass axis of a
# protein is deconvoluted again, over a wider range (found ± 20 %) than the report shows.
PANEL_DIR = "_panel_data"
PANEL_DEFAULTS = {"trace": "TIC", "layout": "inset", "time": "full", "mass": "wide", "show_calc": True,
                  "width_mm": 89.0, "height_mm": 55.0, "font_pt": 7.0, "line_pt": 0.75}


def save_panel_data(out_dir, name, run, trace, trace_name, uv, pk, kind, mz, it,
                    found=None, zs=None, calc=None, calc_label=None, ion_mz=None, calc_ion_mz=None,
                    ion_label=None):
    """kind "mass": a protein or peptide (deconvoluted from zs around found);
    kind "mz": a small molecule (its m/z spectrum around ion_mz, the [M+H]+)."""
    try:
        d = os.path.join(out_dir, PANEL_DIR)
        os.makedirs(d, exist_ok=True)
        arr = dict(rt=np.asarray(run.rt, float), trace=np.asarray(trace, float), trace_name=str(trace_name),
                   rt_lo=float(run.rt[pk.lo]), rt_hi=float(run.rt[pk.hi]), rt_apex=float(run.rt[pk.apex]),
                   kind=kind, mz=np.asarray(mz, float), it=np.asarray(it, float), profile=bool(run.profile),
                   found=np.nan if found is None else float(found),
                   zs=np.asarray(zs or [], int), calc=np.nan if not calc else float(calc),
                   calc_label=str(calc_label or ""),
                   ion_mz=np.nan if ion_mz is None else float(ion_mz),
                   calc_ion_mz=np.nan if calc_ion_mz is None else float(calc_ion_mz),
                   ion_label=str(ion_label or ""))
        if uv:
            arr.update(uv_t=np.asarray(uv["t"], float), uv_y=np.asarray(uv["y"], float),
                       uv_base=np.asarray(uv["baseline"], float), uv_wl=str(uv["wl"]))
        np.savez_compressed(os.path.join(d, f"{name}.npz"), **arr)
        return True
    except Exception as e:                       # the report must never fail because of this
        print(f"   (main-figure panel data not saved: {e})")
        return False


def panel_path(out_dir, name):
    return os.path.join(out_dir, PANEL_DIR, f"{name}.npz")


def _plain_ion(t):
    """[M+H]$^+$ -> one mathtext run in the regular font, so the + sits right against the bracket
    (a mixed run leaves a gap; Unicode superscript + is missing from Arial)."""
    if "$" not in t:
        return t
    body = t.replace("$", "")
    i = body.rfind("]")
    inner, tail = (body[:i + 1], body[i + 1:]) if i >= 0 else (body, "")
    inner = inner.replace("+", "{+}").replace("-", "{-}")      # no operator spacing in [M+H]
    tail = tail.replace("^+", "^{+}").replace("^-", "^{-}")
    return r"$\mathregular{" + (inner + tail).replace(" ", r"\ ") + "}$"


def _range(a, b):
    """A typed from-to pair, or None."""
    try:
        a, b = float(a), float(b)
    except (TypeError, ValueError):
        return None
    if not (np.isfinite(a) and np.isfinite(b)) or a == b:
        return None
    return (min(a, b), max(a, b))


def mass_axis(peak, span, typed=None):
    """Limits and three round ticks for the mass axis, the middle tick next to the peak.

    The step is the largest 1-2-2.5-5 x 10^k that still leaves the outer ticks inside the range
    (10816 Da at +/-15 %: 10000, 11000, 12000). The middle tick is the round number nearest the
    peak, and the range is centred on that tick, widened where needed so the peak keeps at least
    `span` on both sides (nothing cut off). A typed range is kept as typed; its ticks follow the
    same rule inside it."""
    def nice_steps(limit):
        k = np.floor(np.log10(max(limit, 1e-9)))
        # whole numbers only: 2.5 x 10^k only from 25 up (25, 250, 2500), never 2.5 or 0.25
        cands = [m * 10 ** e for e in (k - 1, k) for m in (1, 2, 2.5, 5) if not (m == 2.5 and e < 1)]
        ok = [c for c in cands if c <= limit]
        return max(ok) if ok else 10 ** (k - 1)
    if typed:
        lo, hi = typed
        # the largest whole step for which three ticks fit inside, the middle one nearest the peak
        step = nice_steps((hi - lo) * 0.5)
        for _ in range(12):
            cs = [k * step for k in range(int(np.ceil((lo + step) / step)), int(np.floor((hi - step) / step)) + 1)]
            if cs:
                c = min(cs, key=lambda v: abs(v - peak))
                return lo, hi, [c - step, c, c + step]
            step = nice_steps(step * 0.99)
        return lo, hi, [round(0.5 * (lo + hi))]
    step = nice_steps(span)                           # outer ticks near the ends: labels never crowd
    c = round(peak / step) * step
    half = span + abs(peak - c)                       # centred on the tick, peak never cut off
    half = max(half, step * 1.08)
    return c - half, c + half, [c - step, c, c + step]


def make_panel(npz, opts, out_base, font=None):
    """Draw the main-figure panel. opts: see PANEL_DEFAULTS. Writes out_base.pdf/.svg/.png
    (600 dpi) at exactly width x height mm; returns (paths, info)."""
    o = dict(PANEL_DEFAULTS); o.update({k: v for k, v in (opts or {}).items() if v is not None})
    W = float(np.clip(float(o["width_mm"]), 30, 250)); H = float(np.clip(float(o["height_mm"]), 25, 250))
    fs = float(np.clip(float(o["font_pt"]), 5, 14)); lw = float(np.clip(float(o["line_pt"]), 0.25, 3))
    fs_small = min(fs, max(5.0, 0.8 * fs))       # calc. label; never under 5 pt (Nature's minimum)
    fs_tick = min(fs, max(5.0, 0.9 * fs))        # inset tick labels
    lw_ax = max(0.25, 0.8 * lw)                  # axes and ticks; never under 0.25 pt
    D = np.load(npz, allow_pickle=False)
    g = lambda k: D[k] if k in D.files else None
    sc = lambda k: (None if g(k) is None or not np.isfinite(float(g(k))) else float(g(k)))
    kind = str(g("kind")); found, calc = sc("found"), sc("calc")
    rt_lo, rt_hi, apex = float(g("rt_lo")), float(g("rt_hi")), float(g("rt_apex"))
    has_uv = g("uv_t") is not None
    use_uv = o["trace"].upper() == "UV" and has_uv

    # ---- chromatogram
    if use_uv:
        t, y = g("uv_t"), g("uv_y") - g("uv_base")
        ylab = f"A$_{{{g('uv_wl')}}}$ (%)" if str(g("uv_wl")).isdigit() else f"UV {g('uv_wl')} (%)"
    else:
        t, y = g("rt"), g("trace")
        ylab = f"{g('trace_name')} (%)" if str(g("trace_name")) in ("TIC", "BPC") else "Rel. intensity (%)"
    x0, x1 = float(t.min()), float(t.max())
    rng = _range(o.get("t_from"), o.get("t_to"))
    if o["time"] == "range" and rng:            # typed by the user: from-to in min
        x0, x1 = max(x0, rng[0]), min(x1, rng[1])
        if x1 <= x0:
            x0, x1 = float(t.min()), float(t.max())
    inr = (t >= x0) & (t <= x1)
    top = float(y[inr].max()) if inr.any() and y[inr].max() > 0 else 1.0
    y = 100 * y / top

    # ---- mass trace
    zs_all = [int(z) for z in g("zs")] if g("zs") is not None else []
    can_mz = kind == "mass" and bool(found) and len(zs_all) >= 1
    env = can_mz and o.get("mass_view") == "mz"
    charges = []                                 # (m/z, "+z") labels of the envelope view
    if env:
        # the m/z spectrum itself, for when the deconvolution is not what you want to show:
        # the whole charge envelope, each ion marked with its charge, the mass on top
        ions = [(found + z * PROTON) / z for z in zs_all]
        mx, my = g("mz"), g("it")
        lo, hi = min(ions), max(ions)
        pad = max(0.08 * (hi - lo), 0.04 * hi, 10.0)
        rng_ = _range(o.get("m_from"), o.get("m_to")) if o["mass"] == "range" else None
        if rng_:
            mlo, mhi, mticks = mass_axis(0.5 * sum(rng_), None, rng_)
        else:
            # three round ticks a wide step apart (500 · 1000 · 1500), the axis widened to hold them
            lo, hi = max(float(mx.min()), lo - pad), min(float(mx.max()), hi + pad)
            stp = [v for v in (2000, 1000, 500, 200, 100, 50, 20, 10, 5, 2, 1) if v <= 0.6 * (hi - lo)][0]
            c = round(0.5 * (lo + hi) / stp) * stp
            mticks = [c - stp, c, c + stp]
            edge = 0.06 * (hi - lo)
            mlo, mhi = min(lo, c - stp - edge), max(hi, c + stp + edge)
        charges = [(m, z) for m, z in zip(ions, zs_all) if mlo <= m <= mhi]
        mlab, peak_x = "$m/z$", None
        flab = f"{found:.1f}"
        clab = f"calc. {calc:.1f}" if calc else None
    elif kind == "mass" and found:
        zs = [int(z) for z in g("zs")]
        prof = bool(g("profile"))
        span = 0.15 * found if o["mass"] == "wide" else max(30.0, 0.02 * found)
        mrng = _range(o.get("m_from"), o.get("m_to")) if o["mass"] == "range" else None
        if mrng:
            span = max(abs(mrng[0] - found), abs(mrng[1] - found))
        if len(zs) >= 2:
            xx, yy = to_dense(g("mz"), g("it"), prof)
            mx, my = deconvolute(xx, yy, zs, found, span * 1.6, 0.05 if prof else 0.1, 0.6 if prof else 0.0,
                                 cov_thr_rel=0.01 if prof else 0.03, cov_full=0.5 if prof else 0.8)
        else:                                    # one charge state: the peak on a mass axis
            z = zs[0] if zs else 1
            xx, yy = to_dense(g("mz"), g("it"), prof)
            mx, my = z * (xx - PROTON), yy
        mlo, mhi, mticks = mass_axis(found, span, mrng)
        mlab, peak_x = "Mass (Da)", found
        flab = f"{found:.1f}"
        clab = f"calc. {calc:.1f}" if calc else None
    else:
        ion = sc("ion_mz") or (found + PROTON if found else None)
        mx, my = g("mz"), g("it")
        if ion is None:
            ion = float(mx[np.argmax(my)])
        span = 0.15 * ion if o["mass"] == "wide" else max(3.0, 0.01 * ion)
        mrng = _range(o.get("m_from"), o.get("m_to")) if o["mass"] == "range" else None
        mlo, mhi, mticks = mass_axis(ion, span, mrng)
        mlab, peak_x = "$m/z$", ion
        dec = 4 if bool(g("profile")) else 1
        flab = f"{ion:.{dec}f}"
        ci = sc("calc_ion_mz")
        # which ion this is ([M+H]+, [M+Na]+ ...) goes with the calc. line, small and grey
        ionl = _plain_ion(str(g("ion_label")) if g("ion_label") is not None else "")
        clab = ", ".join(x for x in (ionl, f"calc. {ci:.{dec}f}" if ci else "") if x) or None
    sel = (mx >= mlo) & (mx <= mhi)
    mx, my = mx[sel], my[sel]
    mtop = float(my.max()) if len(my) and my.max() > 0 else 1.0
    my = 100 * my / mtop

    # ---- draw
    rc = {"font.family": "sans-serif", "font.sans-serif": font or ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
          "font.size": fs, "axes.linewidth": lw_ax, "axes.spines.top": False, "axes.spines.right": False,
          "xtick.major.width": lw_ax, "ytick.major.width": lw_ax,
          "xtick.major.size": fs * 0.35, "ytick.major.size": fs * 0.35, "xtick.major.pad": fs * 0.25,
          "ytick.major.pad": fs * 0.25, "xtick.direction": "out", "ytick.direction": "out",
          "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none", "axes.labelpad": fs * 0.3}
    paths, info = [], {}
    with plt.rc_context(rc):
        fig = plt.figure(figsize=(W / 25.4, H / 25.4))
        # margins in points, from the font size, so a small panel keeps its labels on the page
        wpt, hpt = W / 25.4 * 72, H / 25.4 * 72
        L_, B_, T_, R_ = 3.6 * fs / wpt, 3.3 * fs / hpt, 0.9 * fs / hpt, 1.2 * fs / wpt
        aw, ah = 1 - L_ - R_, 1 - B_ - T_
        if o["layout"] == "side":
            gs = fig.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=0.22,
                                  left=L_, right=1 - R_, bottom=B_, top=1 - T_)
            ax = fig.add_subplot(gs[0]); axm = fig.add_subplot(gs[1])
        else:
            ax = fig.add_axes([L_, B_, aw, ah])
            axm = None
        ax.plot(t[inr], y[inr], color="black", lw=lw)
        ax.set_xlim(x0, x1); ax.set_ylim(-3, 108)
        ax.set_xlabel("Retention time (min)"); ax.set_ylabel(ylab)
        ax.set_yticks([0, 50, 100])
        if axm is None:
            # the inset sits on the side of the run away from the peak, in the upper part
            right = (apex - x0) < 0.5 * (x1 - x0)
            ax_w, ax_h = 0.40, 0.46
            bx = L_ + aw * (0.57 if right else 0.05)
            axm = fig.add_axes([bx, B_ + ah * 0.46, aw * ax_w, ah * ax_h])
            info["inset_side"] = "right" if right else "left"
            axm.patch.set_alpha(0)
        if (kind == "mz" or env) and not bool(g("profile")):
            # centroid m/z data are sticks: drawn as a line they zigzag from one ion to the next
            axm.vlines(mx, 0, my, color="black", lw=max(0.25, 0.9 * lw))
            axm.axhline(0, color="black", lw=max(0.25, 0.9 * lw))
        else:
            axm.plot(mx, my, color="black", lw=max(0.25, 0.9 * lw))
        axm.set_xlim(mlo, mhi); axm.set_ylim(0, 128)
        axm.spines["left"].set_visible(False); axm.set_yticks([])
        axm.set_xlabel(mlab, labelpad=fs * 0.15)
        axm.set_xticks(mticks)
        stp = mticks[1] - mticks[0] if len(mticks) > 1 else 1
        axm.set_xticklabels([f"{v:.0f}" if stp >= 1 else f"{v:.{max(1, -int(np.floor(np.log10(stp))))}f}"
                             for v in mticks])
        axm.tick_params(axis="x", labelsize=fs_tick)
        if env:
            # each ion of the series: red bold +z just above it (the report's paper style);
            # a label that would overlap the one before it is left out
            w_pt = axm.get_position().width * W / 25.4 * 72
            cand = []
            for m, z in charges:
                near = (mx > m - 1.5) & (mx < m + 1.5)
                h = float(my[near].max()) if near.any() else 0.0
                if h >= 3:
                    cand.append((h, m, z))
            placed = []                          # tallest ions first; skip a label that would touch one
            for h, m, z in sorted(cand, reverse=True):
                xpt = (m - mlo) / (mhi - mlo) * w_pt
                if any(abs(xpt - q) < fs_small * 2.0 for q in placed):
                    continue
                placed.append(xpt)
                axm.annotate(f"+{z}", (m, h), xytext=(0, 1), textcoords="offset points", ha="center",
                             va="bottom", fontsize=fs_small, fontweight="bold", color="#D62728")
            show_c = bool(clab) and bool(o.get("show_calc", True))
            # the mass found from this envelope, top right, with calc. under it
            axm.text(1.0, 1.0, flab + " Da", transform=axm.transAxes, ha="right", va="top",
                     fontweight="bold", fontsize=fs)
            if show_c:
                axm.annotate(clab, (1.0, 1.0), xycoords="axes fraction", xytext=(0, -fs * 1.25),
                             textcoords="offset points", ha="right", va="top", fontsize=fs_small, color="#6B7280")
            axm.set_ylim(0, 112 + (fs * 4 if show_c else fs * 2))
        # found mass bold on the peak; calc. small and grey right under it (between it and the peak)
        elif kind == "mz" and clab and not o.get("show_calc", True):
            clab = _plain_ion(str(g("ion_label")) if g("ion_label") is not None else "") or None
            show_c = bool(clab)
        else:
            show_c = bool(clab) and bool(o.get("show_calc", True))
        if show_c and not env:
            axm.annotate(clab, (peak_x, 101), xytext=(0, 1), textcoords="offset points", ha="center",
                         va="bottom", fontsize=fs_small, color="#6B7280")
        if not env:
            axm.annotate(flab, (peak_x, 101), xytext=(0, 1 + (fs_small * 1.2 if show_c else 0)),
                         textcoords="offset points", ha="center", va="bottom", fontweight="bold", fontsize=fs)
        if not env:
            axm.set_ylim(0, 112 + (fs * 4 if show_c else fs * 2))
        info.update(found=found, kind=kind, can_mz=can_mz, mass_view="mz" if env else "deconv", x_range=[x0, x1], mass_range=[mlo, mhi], uv=use_uv,
                    has_uv=has_uv)
        for ext in ("pdf", "svg", "png"):
            p = f"{out_base}.{ext}"
            fig.savefig(p, dpi=600 if ext == "png" else 72)
            paths.append(p)
        plt.close(fig)
    return paths, info


def load_config(path):
    if tomllib is None:
        raise SystemExit(
            f"Cannot read {os.path.basename(path)}: reading TOML config files needs "
            "Python 3.11 or newer, or the 'tomli' package on an older Python "
            "(pip install tomli).\nThe web tool and the figure options do not need "
            "this - only config files do.")
    with open(path, "rb") as f:
        user = tomllib.load(f)
    cfg = deep_update(DEFAULTS, {k: v for k, v in user.items() if k in DEFAULTS})
    base_dir = os.path.dirname(os.path.abspath(path))
    samples = []
    for s in user.get("sample", []):
        pattern = s["file"] if os.path.isabs(s["file"]) else os.path.join(base_dir, s["file"])
        files = sorted(glob.glob(pattern)) or [pattern]
        for f_ in files:
            samples.append(dict(s, file=f_, name=s.get("name") if len(files) == 1 else None))
    if not os.path.isabs(cfg["output"]["dir"]):
        cfg["output"]["dir"] = os.path.join(base_dir, cfg["output"]["dir"])
    deltas = list(DEFAULT_DELTAS) + [(d["name"], float(d["delta"])) for d in user.get("deltas", [])]
    glob_known = [(k["name"], float(k["mono"])) for k in user.get("known", [])]
    for s_ in samples:
        s_["_known"] = glob_known + [(k["name"], float(k["mono"])) for k in s_.get("known", [])]
    return cfg, samples, deltas


def write_summary(allres, cfg):
    """One row per figure: the SI table, and what the web UI shows."""
    os.makedirs(cfg["output"]["dir"], exist_ok=True)
    p = os.path.join(cfg["output"]["dir"], "summary.csv")
    keys = ["name", "file", "mode", "vendor", "instrument", "data", "rt_apex_min", "ms_area_pct",
            "uv_wavelength_nm", "uv_purity_pct", "uv_purity_is_lower_bound",
            "labsolutions_purity_pct", "uv_ms_delay_s", "peak", "uv_window_pct", "uv_share_pct",
            "uv_baseline_mode", "uv_between_peaks_pct", "uv_snr",
            "charges", "mass_calc_avg", "mass_found_deconv", "mass_found_charge_mean",
            "mass_found_charge_sd", "mass_calc_mono", "mass_found_mono", "main_ion",
            "delta_da", "delta_ppm"]
    with open(p, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(keys + ["satellites"])
        for r in allres:
            w.writerow([r.get(k) for k in keys] +
                       ["; ".join(f"{s['mass']} ({s['delta']:+.1f}{', ' + s['match'] if s['match'] else ''})"
                                  for s in r.get("satellites", []))])
    print(f"\nSummary table: {p}")
    return p


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="config .toml, or a .lcd / .wiff / .mzML / folder / glob for quick mode")
    ap.add_argument("--mass", type=float, help="calculated average mass (Da), quick mode")
    ap.add_argument("--mono", type=float, help="calculated monoisotopic mass (Da), quick mode")
    ap.add_argument("--name", help="sample name, quick mode")
    ap.add_argument("--out", default="figures", help="output folder, quick mode")
    ap.add_argument("--no-assignments", action="store_true", help="hide adduct/residue assignments (paper mode)")
    ap.add_argument("--no-satellites", action="store_true", help="label only the main mass in panel C")
    ap.add_argument("--uv", help="LabSolutions ASCII export (.txt) with the UV traces; default: same name as the mzML")
    ap.add_argument("--small", action="store_true", help="force small-molecule mode")
    ap.add_argument("--no-impurities", action="store_true", help="leave out the impurity MS row (paper mode)")
    a = ap.parse_args()
    if a.input.lower().endswith(".toml"):
        cfg, samples, deltas = load_config(a.input)
    else:
        cfg = deep_update(DEFAULTS, {"output": {"dir": a.out}})
        if os.path.isdir(a.input):
            paths = RR.list_inputs(a.input)
            if not paths:
                print(f"No .lcd, .wiff or .mzML files in {a.input}.")
                return
            if a.out == "figures":
                cfg["output"]["dir"] = os.path.join(a.input, "figures")
        else:
            paths = [q for p_ in (sorted(glob.glob(a.input)) or [a.input]) for q in RR.expand(p_)]
        one = len(paths) == 1
        samples = [{"file": p_, "name": a.name if one else None, "mass_avg": a.mass if one else None,
                    "mass_mono": a.mono if one else None, "uv_file": a.uv if one else None}
                   for p_ in paths]
        print(f"{len(samples)} file(s) to process")
        if a.small:
            cfg["processing"]["mode"] = "small"
        deltas = DEFAULT_DELTAS
    if a.no_assignments:
        cfg["style"]["label_assignments"] = False
    if a.no_satellites:
        cfg["style"]["label_satellites"] = False
    if a.no_impurities:
        cfg["style"]["show_impurities"] = False
    allres = []
    for s in samples:
        try:
            allres += process_sample(s, cfg, deltas)
        except Exception as e:                       # keep the batch going
            import traceback; traceback.print_exc()
            print(f"   ! failed: {e}")
    if allres:
        write_summary(allres, cfg)


if __name__ == "__main__":
    main()
