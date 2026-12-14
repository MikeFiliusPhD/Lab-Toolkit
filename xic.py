#!/usr/bin/env python3
"""
xic.py - extracted ion chromatograms for a list of compounds, in one run or a series.

Two questions, one engine:

  one run    "Here is one injection and a list of up to 10 compounds - which of them
              are in it, where do they elute, and how big is each one?"
  series     "Here are several injections (fractions, time points, conditions) - how
              does each of a few compounds change across them?"

Both come down to the same table: an area for every compound in every file. What
differs is how that is drawn and how the integration window is chosen:

  one run    each compound finds its own peak in its own trace.
  series     each compound's window is set ONCE, in the file where that compound is
             strongest, and the same window is integrated in every file. Otherwise a
             file in which the compound is nearly absent would go looking for, and
             integrate, the largest bump of noise it can find.

Ions. For every compound the protonated charge states inside the file's scan range are
extracted ([M+zH]z+); with "auto" only those that actually carry signal at the
compound's retention time are kept, so a 720 Da compound on a 200-1000 scan does not
add the noise at m/z 241 (3+) to its area. Na+, K+ and NH4+ adducts (1+) are optional.
Every ion that went into an area is listed with its own area, so nothing is hidden.

Isotopes. The whole isotope envelope is summed, not just the monoisotopic peak: a
5.9 kDa peptide has under 5 % of its signal there. Profile (QTOF) data sums a narrow
window on each isotope; unit-resolution (LCMS-2020) data one window over the envelope.

What an area can and cannot be compared with. The same compound across files: yes,
that is what the series mode is for. Two different compounds in one file: only with
care - the area reflects how well each ionises as much as how much of it there is.
The figure and the CSV say so.

Needs numpy, scipy, matplotlib; reads files through lcms_fig (raw or mzML).
"""
from __future__ import annotations

import csv
import math
import os
import re

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

import lcms_fig as L
import formula as FORMULA

PROTON = 1.007276
C13 = 1.003355
ADDUCTS = {"Na": ("[M+Na]+", 22.989218), "K": ("[M+K]+", 38.963158), "NH4": ("[M+NH4]+", 18.033823)}
# negative mode: ion masses include the extra electron
ADDUCTS_NEG = {"FA": ("[M+HCOO]-", 44.998201), "Cl": ("[M+Cl]-", 34.969402)}
QC_PPM = 5.0          # mass error allowed after the common offset (high-resolution data)
QC_DA = 0.15          # the same on unit-resolution data (LCMS-2020), in Da, [M+H]+ only (2+/3+ are pulled up
                      # by their M+1 isotope). = the LCD-XIC-Extractor's limit. On seriesX run 1/2.lcd the
                      # right peaks sit within +-0.05 Da of the run offset, wrong ones 0.16-0.34 Da off
QC_OTHER_PCT = 30.0   # another peak at the same mass this big (% of the chosen one) -> "check"
MAX_COMPOUNDS = 10
_trapz = getattr(np, "trapezoid", None) or np.trapz

# one hue per compound; files of a series are shades of it, light (first) to dark (last)
HUES = ["#1f3a5f", "#b03a2e", "#1e6b4f", "#9a6a14", "#5b3f8c", "#2f7f9e", "#8c3f6b", "#4d5b2a",
        "#7a4a2a", "#3d4f6e"]


# --------------------------------------------------------------------------------------
# Input
# --------------------------------------------------------------------------------------
def parse_compounds(rows):
    """[{name, mass}] where mass is an exact (monoisotopic) mass OR a molecular formula.

    Returns (compounds, problems). A row that cannot be read is reported, not guessed."""
    out, problems = [], []
    for i, r in enumerate(rows or [], 1):
        name = str(r.get("name") or "").strip()
        text = str(r.get("mass") or r.get("formula") or "").strip()
        if not name and not text:
            continue
        name = name or f"compound {i}"
        try:
            mono = float(text.replace(",", "."))
            out.append({"name": name, "mono": mono, "formula": None, "given": text})
            continue
        except ValueError:
            pass
        try:
            mono, avg = FORMULA.masses(text)
            out.append({"name": name, "mono": float(mono), "formula": text, "given": text,
                        "avg": float(avg)})
        except Exception as e:
            problems.append(f"{name}: '{text}' is neither a mass nor a formula ({e})")
    if len(out) > MAX_COMPOUNDS:
        problems.append(f"only the first {MAX_COMPOUNDS} compounds are used")
        out = out[:MAX_COMPOUNDS]
    seen = {}
    for c in out:                                  # names are keys: make them unique
        k = c["name"]
        if k in seen:
            seen[k] += 1
            c["name"] = f"{k} ({seen[k]})"
        else:
            seen[k] = 1
    return out, problems


def n_isotopes(mono):
    """How many isotope peaks hold essentially all of the signal."""
    return int(min(25, max(3, math.ceil(mono / 600.0) + 1)))


def ions_for(c, scan_range, adducts=(), polarity="+"):
    """Candidate ions of one compound inside the scan range: (label, z, mono m/z)."""
    lo, hi = scan_range
    neg = polarity == "-"
    out = []
    for z in range(1, 41):
        mz = (c["mono"] - z * PROTON) / z if neg else (c["mono"] + z * PROTON) / z
        if mz < lo - 1:
            break
        if mz <= hi + 1:
            if neg:
                out.append(("[M-H]-" if z == 1 else f"[M-{z}H]{z}-", z, mz))
            else:
                out.append(("[M+H]+" if z == 1 else f"[M+{z}H]{z}+", z, mz))
    table = ADDUCTS_NEG if neg else ADDUCTS
    for key in adducts:
        if key in table:
            lab, add = table[key]
            mz = c["mono"] + add
            if lo - 1 <= mz <= hi + 1:
                out.append((lab, 1, mz))
    return out


def windows_for(mono_mz, z, n_iso, profile, tol):
    """m/z windows (lo, hi) to sum for one ion."""
    if profile:
        return [((mono_mz + k * C13 / z) - max(tol, 20e-6 * mono_mz),
                 (mono_mz + k * C13 / z) + max(tol, 20e-6 * mono_mz)) for k in range(n_iso)]
    return [(mono_mz - tol, mono_mz + (n_iso - 1) * C13 / z + tol)]


def default_tol(hires, polarity="+"):
    """QTOF +-0.01 Da; in negative mode +-0.025 Da (what SCIEX OS uses: negative mode is often
    not freshly calibrated, seriesX run 2 ran at -34 ppm). LCMS-2020 +-0.35 Da in both."""
    if not hires:
        return 0.35
    return 0.025 if polarity == "-" else 0.01


def high_resolution(run):
    """Can this instrument separate isotopes? Not the same question as profile vs centroid:
    a QTOF run converted with peak picking is centroided and still accurate to a few ppm,
    and giving it the unit-resolution window would merge masses 0.04 Da apart."""
    if run.profile:
        return True
    return bool(re.search(r"TOF|orbitrap|exactive|FT-?ICR|X500|TripleTOF|ZenoTOF", str(run.instrument), re.I)) \
        or str(run.vendor).upper() == "SCIEX"


# --------------------------------------------------------------------------------------
# Extraction: one pass over a file for all compounds and all their ions
# --------------------------------------------------------------------------------------
def extract(path, compounds, adducts=(), tol=None, cache=None, polarity="+"):
    run = L.read_header(path)
    rt = np.asarray(run.rt, float)
    if not len(rt):
        raise ValueError("no MS1 scans in this file")
    profile = high_resolution(run)            # narrow windows per isotope, or one wide window
    width = float(tol) if tol else default_tol(profile, polarity)
    sw = run.scan_window if all(v is not None for v in run.scan_window) else (0.0, 1e9)
    plan = []                       # (compound index, ion label, z, mono m/z, [windows])
    for ci, c in enumerate(compounds):
        for lab, z, mz in ions_for(c, sw, adducts, polarity):
            plan.append((ci, lab, z, mz, windows_for(mz, z, n_isotopes(c["mono"]), profile, width)))
    key = None
    if cache is not None:
        try:
            st_ = os.stat(path.split("#")[0])
            key = (path, st_.st_mtime_ns, st_.st_size, width, polarity,
                   tuple((p[0], p[1], round(p[3], 6), len(p[4])) for p in plan),
                   tuple(c["name"] for c in compounds))
            if key in cache:
                return cache[key]
        except OSError:
            key = None
    los = np.array([w[0] for p in plan for w in p[4]])
    his = np.array([w[1] for p in plan for w in p[4]])
    owner = np.array([j for j, p in enumerate(plan) for _ in p[4]])
    traces = np.zeros((len(plan), len(rt)))
    tic = np.zeros(len(rt))
    # for the mass error: intensity and intensity*m/z around each ion's monoisotopic peak,
    # in a window wide enough to hold the peak even when the calibration is off
    mw = (lambda mz: max(0.03, 60e-6 * mz)) if profile else (lambda mz: width)
    mlo = np.array([p[3] - mw(p[3]) for p in plan])
    mhi = np.array([p[3] + mw(p[3]) for p in plan])
    msum = np.zeros((len(plan), len(rt)))
    mwsum = np.zeros((len(plan), len(rt)))
    # the monoisotopic peak alone: "other peaks at this mass" is judged here, so a neighbouring
    # species that only falls into the isotope windows does not count
    t_mono = np.array([max(width, 20e-6 * p[3]) if profile else width for p in plan])
    olo = np.array([p[3] for p in plan]) - t_mono
    ohi = np.array([p[3] for p in plan]) + t_mono
    mono = np.zeros((len(plan), len(rt)))
    if run.raw is not None:
        scans = ((i,) + tuple(run.raw.points(i)) for i in range(len(rt)))
    else:
        scans = L.iter_spectra(run, range(len(rt)))
    for i, mz, it in scans:
        mz = np.asarray(mz, float)
        it = np.asarray(it, float)
        tic[i] = it.sum()
        if not len(mz) or not len(plan):
            continue
        cs = np.concatenate(([0.0], np.cumsum(it)))
        a = np.searchsorted(mz, los, "left")
        b = np.searchsorted(mz, his, "right")
        np.add.at(traces[:, i], owner, cs[b] - cs[a])
        mono[:, i] = cs[np.searchsorted(mz, ohi, "right")] - cs[np.searchsorted(mz, olo, "left")]
        if True:
            cw = np.concatenate(([0.0], np.cumsum(it * mz)))
            a2 = np.searchsorted(mz, mlo, "left")
            b2 = np.searchsorted(mz, mhi, "right")
            msum[:, i] = cs[b2] - cs[a2]
            mwsum[:, i] = cw[b2] - cw[a2]
    traces = np.array([despike(t) for t in traces]) if len(plan) else traces
    mono = np.array([despike(t) for t in mono]) if len(plan) else mono
    res = {"path": path, "name": run.run_id, "rt": rt, "tic": tic, "profile": profile,
           "instrument": run.instrument, "vendor": run.vendor, "tol": width,
           "scan_range": sw, "plan": [(p[0], p[1], p[2], p[3], p[4]) for p in plan],
           "ion_traces": traces, "mono_traces": mono, "mass_sum": msum, "mass_wsum": mwsum, "polarity": polarity}
    if cache is not None and key is not None:
        cache[key] = res
    return res


# --------------------------------------------------------------------------------------
# Peaks and areas
# --------------------------------------------------------------------------------------
def despike(y, max_w=3, ratio=5.0):
    """Remove isolated spikes of 1-3 scans (electronic, not chromatographic): points whose
    neighbours on both sides are below 1/ratio of them. Real LC peaks are many scans wide."""
    y = np.asarray(y, float).copy()
    n = len(y)
    for w in range(1, max_w + 1):
        for i in range(1, n - w):
            seg = y[i:i + w]
            lo = seg.min()
            if lo <= 0:
                continue
            edge = max(y[i - 1], y[i + w])
            if lo > ratio * max(edge, 1.0):
                y[i:i + w] = edge
    return y


def _edges(ys, p, lo, hi):
    """Walk out from the apex to where the peak ends: 1 % of its height, or a valley."""
    top = ys[p]
    a = p
    while a > lo and ys[a] > 0.01 * top and not (ys[a - 1] > ys[a] and ys[a] < 0.3 * top):
        a -= 1
    b = p
    while b < hi - 1 and ys[b] > 0.01 * top and not (ys[b + 1] > ys[b] and ys[b] < 0.3 * top):
        b += 1
    return a, b


def _area(rt, y, a, b):
    """Area above a straight baseline drawn between the window edges."""
    if b <= a:
        return 0.0
    ys = gaussian_filter1d(y, 1.0)
    base = np.interp(rt[a:b + 1], [rt[a], rt[b]], [ys[a], ys[b]])
    return float(_trapz(np.clip(y[a:b + 1] - base, 0, None), rt[a:b + 1]))


def measure(rt, y, window=None, search=None, sn_min=10.0, noise_method="spread", apex_rt=None):
    """Apex, window, area, height and S/N of one trace.

    window  (t0, t1) in minutes: integrate exactly there (the apex is the maximum inside)
    search  (t0, t1): where to look for the peak when no window is given
    """
    ys = gaussian_filter1d(y, 1.0)
    n = len(rt)
    if window is not None:
        a, b = (int(v) for v in np.searchsorted(rt, window))
        b = min(max(b, a + 1), n - 1)
        p = a + int(np.argmax(ys[a:b + 1]))
    elif apex_rt is not None:
        # the peak was located elsewhere (on the monoisotopic ions): take the local maximum of
        # this trace there, and its edges from this trace
        k = int(np.argmin(np.abs(rt - apex_rt)))
        lo_, hi_ = max(k - 3, 0), min(k + 4, n)
        p = lo_ + int(np.argmax(ys[lo_:hi_]))
        a, b = _edges(ys, p, 0, n)
    else:
        lo, hi = (0, n) if search is None else (int(v) for v in np.searchsorted(rt, search))
        hi = max(hi, lo + 2)
        p = lo + int(np.argmax(ys[lo:hi]))
        a, b = _edges(ys, p, lo, hi)
    area = _area(rt, y, a, b)
    base = float(np.interp(rt[p], [rt[a], rt[b]], [ys[a], ys[b]]))
    height = float(ys[p] - base)
    out = np.r_[ys[:a], ys[b + 1:]]
    if noise_method == "hf" and len(out) > 10:
        # point-to-point jitter: the trace minus a smoothed copy, outside the peak. Other
        # species' peaks are smooth, so a crowded trace does not count as noisy (the
        # "spread" estimate does count them, which made real LCMS-2020 peaks look like noise)
        r = np.asarray(y, float) - gaussian_filter1d(np.asarray(y, float), 3.0)
        ro = np.r_[r[:a], r[b + 1:]]
        mad = float(np.median(np.abs(ro - np.median(ro))))
        noise = max(4 * 1.4826 * mad, 0.5 * float(np.std(ro)))
    elif len(out) > 10:
        noise = float(np.percentile(out, 95) - np.percentile(out, 5))
    else:
        noise = 0.0
    noise = max(noise, 1e-4 * max(float(ys.max()), 1.0), 1.0)
    sn = height / noise
    others = []
    pk, props = find_peaks(ys, prominence=max(0.1 * height, noise * 3), distance=5)
    for q in pk:
        if (q < a or q > b) and ys[q] >= 0.1 * ys[p]:
            others.append({"rt": float(rt[q]), "rel_pct": round(100 * float(ys[q]) / float(ys[p]), 1)})
    return {"apex_rt": float(rt[p]), "start": float(rt[a]), "end": float(rt[b]), "ia": int(a),
            "ib": int(b), "area": area, "height": height, "sn": float(sn),
            "detected": bool(sn >= sn_min and height > 0), "other_peaks": others}


def mass_error_ppm(ex, j, ia, ib, apex_rt):
    """Measured minus calculated m/z of ion j at its apex: ppm on high-resolution data, Da on
    unit-resolution data (LCMS-2020). Intensity-weighted centroid of the monoisotopic peak, over
    5 scans around the apex (QTOF) or 25 (LCMS-2020, as the LCD XIC Extractor); None when there
    is nothing to weigh."""
    rt = ex["rt"]
    k = int(np.argmin(np.abs(rt - apex_rt)))
    h = 2 if ex["profile"] else 12
    lo, hi = max(k - h, 0), min(k + h + 1, len(rt))
    w = float(ex["mass_sum"][j, lo:hi].sum())
    if w <= 0:
        return None
    mz = float(ex["mass_wsum"][j, lo:hi].sum()) / w
    theo = ex["plan"][j][3]
    return (mz - theo) / theo * 1e6 if ex["profile"] else mz - theo


def other_peaks(rt, y, ia, ib, min_pct=10.0):
    """Peaks outside [ia, ib] of trace y, as % of the highest point inside it."""
    ys = gaussian_filter1d(y, 1.0)
    ref = float(ys[ia:ib + 1].max()) if ib >= ia else 0.0
    if ref <= 0:
        return []
    out = []
    # one entry per peak: neighbouring maxima closer than the chosen peak's own width are
    # the same jagged peak (LCMS-2020 peaks are ~25 scans wide)
    pk, _ = find_peaks(ys, prominence=0.05 * ref, distance=max(5, int(ib - ia)))
    for q in pk:
        if (q < ia or q > ib) and ys[q] >= min_pct / 100 * ref:
            out.append({"rt": float(rt[q]), "rel_pct": round(100 * float(ys[q]) / ref, 1)})
    return sorted(out, key=lambda o: -o["rel_pct"])


def _charge_ion(label):
    """[M+H]+, [M+2H]2+, [M-H]-, ... : the ions that decide where a compound is. Adducts add to
    the area but never choose the peak or count as 'other peaks at this mass'."""
    return bool(re.match(r"\[M[+-]\d*H\]", label))


def _locator_ions(ex, rows, search=None):
    """Ions that decide where the compound's peak is. QTOF: every charge state in use (accurate
    mass keeps other species out). LCMS-2020 (+-0.35 Da): only the lowest charge state in use -
    the windows of higher charge states often catch a different species (compound 6 [M+2H]2+ in
    seriesX run 1). Which charge states are in use is the user's choice (XIC tab, default [M+H]+
    only); nothing here decides it."""
    ch = [j for j in rows if _charge_ion(ex["plan"][j][1])] or rows
    if ex["profile"] or not ch:
        return ch
    zmin = min(ex["plan"][j][2] for j in ch)
    return [j for j in ch if ex["plan"][j][2] == zmin]


def keep_ions(ex, ci, rt_apex, frac=0.01):
    """Indices (into ex['plan']) of compound ci's ions that carry signal at its apex."""
    rows = [j for j, p in enumerate(ex["plan"]) if p[0] == ci]
    if not rows:
        return []
    rt = ex["rt"]
    k = int(np.argmin(np.abs(rt - rt_apex)))
    lo, hi = max(k - 3, 0), k + 4
    h = {j: float(gaussian_filter1d(ex["ion_traces"][j], 1.0)[lo:hi].max()) for j in rows}
    best = max(h.values()) or 1.0
    return [j for j in rows if h[j] >= frac * best]


# --------------------------------------------------------------------------------------
# The analysis
# --------------------------------------------------------------------------------------
def overlaps(compounds, tol, profile, scan_range=(0.0, 1e9)):
    """Pairs of compounds whose summed m/z windows overlap at the same charge state.

    Then each XIC also contains part of the other compound, and neither area means much
    on its own. Retention time can still separate them, which the figure shows."""
    warn = []
    lo, hi = scan_range
    for i in range(len(compounds)):
        for j in range(i + 1, len(compounds)):
            a, b = compounds[i], compounds[j]
            na, nb = n_isotopes(a["mono"]), n_isotopes(b["mono"])
            for z in range(1, 41):
                ma, mb = (a["mono"] + z * PROTON) / z, (b["mono"] + z * PROTON) / z
                if not (lo <= ma <= hi and lo <= mb <= hi):
                    continue
                t = max(tol, 20e-6 * ma) if profile else tol
                ra = (ma - t, ma + (na - 1) * C13 / z + t)
                rb = (mb - t, mb + (nb - 1) * C13 / z + t)
                if ra[0] <= rb[1] and rb[0] <= ra[1]:
                    warn.append(f"{a['name']} and {b['name']} are {abs(a['mono'] - b['mono']):.3f} Da apart: "
                                f"at {z}+ their isotope envelopes overlap, so each XIC also contains part of "
                                f"the other. Retention time may still separate them.")
                    break
    return warn


def parse_related(rows):
    """Mass differences the user expects in a reaction mixture: [{name, delta}], e.g.
    ("Uncyclised", +18.0106). Each is extracted next to every compound and reported on its own."""
    out = []
    for r in rows or []:
        try:
            d = float(str(r.get("delta", "")).replace(",", ".").replace("+", "").strip())
        except ValueError:
            continue
        name = str(r.get("name") or "").strip() or f"{d:+.4f}"
        if abs(d) > 1e-6:
            out.append({"name": name, "delta": d})
    return out[:6]


def analyse(paths, compounds, mode="single", adducts=(), tol=None, charges="auto",
            rt_range=None, sn_min=10.0, cache=None, say=print, polarity="+", related=(), locate="envelope",
            rt_tol=0.3):
    """Areas for every compound in every file. mode: 'single' or 'series'.

    related: mass differences (parse_related). Each compound + difference is extracted like a
    compound, then reported under its parent; never added to the parent's area.
    locate: "envelope" (as before; Kinetics) or "mono" (XIC tab): where the peak is is decided
    on the monoisotopic peaks of the charge-state ions only, so a neighbouring species that
    reaches only the isotope windows, or an adduct's mass, cannot choose it. Its edges and area
    still come from the whole envelope. "mono" also uses the jitter-based noise estimate."""
    nm = "hf" if locate == "mono" else "spread"
    zset = set(int(z) for z in charges) if isinstance(charges, (list, tuple, set)) else None

    def allowed(p):
        return zset is None or not _charge_ion(p[1]) or p[2] in zset
    primary = list(compounds)
    rel = parse_related(related)
    extra = [{"name": f"{c['name']} {r['name']}", "mono": c["mono"] + r["delta"], "formula": None,
              "related_of": ci, "related": r["name"], "delta": r["delta"]}
             for ci, c in enumerate(primary) for r in rel]
    compounds = primary + extra
    exs = []
    for k, p in enumerate(paths, 1):
        say(f"   [{k}/{len(paths)}] {os.path.basename(p)}")
        exs.append(extract(p, compounds, adducts, tol, cache, polarity))
    search = tuple(rt_range) if rt_range else None
    warnings = []
    prof = exs[0]["profile"] if exs else True
    if exs:
        warnings += overlaps(primary, exs[0]["tol"], prof, exs[0]["scan_range"])
    if len({e["profile"] for e in exs}) > 1:
        warnings.append("These files come from different instruments (QTOF and LCMS-2020). Their "
                        "areas are on different scales and should not be compared with each other.")

    # 1. which ions, and where each compound's peak is: from the file where it is strongest
    ref = {}
    for ci, c in enumerate(compounds):
        best = None
        for fi, ex in enumerate(exs):
            rows = [j for j, p in enumerate(ex["plan"]) if p[0] == ci and allowed(p)]
            if not rows:
                continue
            prot = _locator_ions(ex, rows, search)
            # where the peak is: decided on the monoisotopic peaks alone (a neighbour that only
            # reaches the isotope windows cannot win); the area is still the whole envelope
            if locate == "mono":
                mm = measure(ex["rt"], ex["mono_traces"][prot].sum(0), search=search, sn_min=sn_min, noise_method=nm)
                m = measure(ex["rt"], ex["ion_traces"][rows].sum(0), apex_rt=mm["apex_rt"], sn_min=sn_min,
                            noise_method=nm)
            else:
                m = measure(ex["rt"], ex["ion_traces"][rows].sum(0), search=search, sn_min=sn_min)
            if best is None or m["height"] > best[1]["height"]:
                best = (fi, m)
        if best is None:
            ref[ci] = None
            if zset is not None and exs:
                lo_, hi_ = exs[0]["scan_range"]
                neg = polarity == "-"
                ion = lambda z: (("[M-H]-" if z == 1 else f"[M-{z}H]{z}-") if neg else
                                 ("[M+H]+" if z == 1 else f"[M+{z}H]{z}+"))
                what = ", ".join(f"{ion(z)} at m/z {(c['mono'] + (-z if neg else z) * PROTON) / z:.2f}"
                                 for z in sorted(zset))
                why = f"{what} outside the scan range ({lo_:g}-{hi_:g})"
            else:
                why = "outside the scan range"
            ref[ci] = {"missing_why": why}
            if ci < len(primary):
                warnings.append(f"{c['name']}: {why}")
            continue
        fi, m = best
        ex = exs[fi]
        if zset is not None:
            labels = [p[1] for p in ex["plan"] if p[0] == ci and allowed(p)]
        elif charges == "auto":
            ions = keep_ions(ex, ci, m["apex_rt"]) if m["detected"] else \
                [j for j, p in enumerate(ex["plan"]) if p[0] == ci and p[1] in
                 ("[M+H]+", "[M+2H]2+", "[M-H]-", "[M-2H]2-")] or \
                [j for j, p in enumerate(ex["plan"]) if p[0] == ci][:2]
            labels = [ex["plan"][j][1] for j in ions]
        else:
            labels = [p[1] for p in ex["plan"] if p[0] == ci]
        ref[ci] = {"file": fi, "labels": labels, "measure": m}

    # 2. measure every compound in every file with that ion set
    results = []
    for fi, ex in enumerate(exs):
        row = {"file": os.path.basename(ex["path"]), "path": ex["path"], "name": ex["name"],
               "instrument": ex["instrument"], "profile": ex["profile"], "tol": ex["tol"],
               "rt": ex["rt"], "tic": ex["tic"], "compounds": []}
        for ci, c in enumerate(compounds):
            r = ref[ci]
            if r is None or "missing_why" in r:
                row["compounds"].append({"name": c["name"], "missing": True,
                                         "missing_why": (r or {}).get("missing_why", "outside the scan range")})
                continue
            js = [j for j, p in enumerate(ex["plan"]) if p[0] == ci and p[1] in r["labels"]]
            y = ex["ion_traces"][js].sum(0) if js else np.zeros(len(ex["rt"]))
            if mode == "series" and locate == "mono":
                # XIC series (v1.30): every run finds its own peak within +-rt_tol min of the
                # strongest run's apex, with its own start and end. A fixed window lost the azide
                # in kinetics series K t60, which eluted 0.23 min later than at t0. (Kinetics keeps the
                # fixed window below.)
                rm = r["measure"]
                sw = (rm["apex_rt"] - rt_tol, rm["apex_rt"] + rt_tol)
                jp = _locator_ions(ex, js, sw)
                ym = ex["mono_traces"][jp].sum(0) if js else y
                mm = measure(ex["rt"], ym, search=sw, sn_min=sn_min, noise_method=nm)
                m = measure(ex["rt"], y, apex_rt=mm["apex_rt"], sn_min=sn_min, noise_method=nm)
                m["searched"] = (round(sw[0], 2), round(sw[1], 2))
            elif mode == "series":
                rm = r["measure"]
                win = (rm["start"], rm["end"])
                if fi == r["file"]:
                    m = rm
                    m = measure(ex["rt"], y, window=win, sn_min=sn_min, noise_method=nm)
                else:
                    m = measure(ex["rt"], y, window=win, sn_min=sn_min, noise_method=nm)
            else:
                if locate == "mono":
                    jp = _locator_ions(ex, js, search)
                    ym = ex["mono_traces"][jp].sum(0) if js else y
                    mm = measure(ex["rt"], ym, search=search, sn_min=sn_min, noise_method=nm)
                    m = measure(ex["rt"], y, apex_rt=mm["apex_rt"], sn_min=sn_min, noise_method=nm)
                else:
                    m = measure(ex["rt"], y, search=search, sn_min=sn_min)
            per_ion = []
            for j in js:
                p = ex["plan"][j]
                per_ion.append({"ion": p[1], "z": p[2], "mz": round(p[3], 4),
                                "windows": [(round(a_, 4), round(b_, 4)) for a_, b_ in p[4]],
                                "area": _area(ex["rt"], ex["ion_traces"][j], m["ia"], m["ib"]), "j": j})
            if js and locate == "mono":
                jp = _locator_ions(ex, js, search)
                m = dict(m, other_peaks=other_peaks(ex["rt"], ex["mono_traces"][jp].sum(0), m["ia"], m["ib"]))
            ppm = None
            if per_ion and m["detected"]:
                loc = set(_locator_ions(ex, js, search)) if locate == "mono" else set(js)
                cand = [i for i in per_ion if i["j"] in loc] or per_ion
                if not ex["profile"]:
                    # unit resolution: the measured m/z of a 2+/3+ ion is pulled up by its M+1
                    # isotope (0.5 / 0.33 m/z away, inside the broad peak), so only a singly
                    # charged ion with real signal at the apex gives a usable mass
                    tot = sum(i["area"] for i in per_ion) or 1.0
                    cand = [i for i in per_ion if i["z"] == 1 and _charge_ion(i["ion"])
                            and i["area"] >= 0.05 * tot]
                if cand:
                    main = max(cand, key=lambda i: i["area"])
                    ppm = mass_error_ppm(ex, main["j"], m["ia"], m["ib"], m["apex_rt"])
            for i in per_ion:
                i.pop("j", None)
            row["compounds"].append({"name": c["name"], "mono": c["mono"], "formula": c.get("formula"),
                                     "trace": y, "ions": per_ion, "mass_ppm": ppm, "profile_hr": ex["profile"], **m})
        _qc(row, primary, extra)
        results.append(row)

    for ci, c in enumerate(primary):
        if mode == "single":
            break                       # the QC column says it, per compound
        if ref[ci] is not None and "missing_why" not in ref[ci] and not any(r_["compounds"][ci].get("detected") for r_ in results):
            warnings.append(f"{c['name']}: not detected in any file (S/N below {sn_min:g}).")
    compounds = primary
    return {"mode": mode, "compounds": compounds, "files": results, "warnings": warnings,
            "polarity": polarity, "related": rel,
            "scan_ranges": {os.path.basename(e["path"]): [round(v) for v in e["scan_range"]] for e in exs},
            "sn_min": sn_min, "adducts": list(adducts), "charges": charges}


def _qc(row, primary, extra):
    """Move the related species under their parents and give every compound a QC verdict.

    pass       right mass (high-resolution: within QC_PPM of the run's common offset),
               S/N >= threshold, and no other peak at the same mass >= QC_OTHER_PCT of it
    check      as pass, but another peak at the same mass is at least QC_OTHER_PCT as big:
               look at the traces before trusting the area
    not found  nothing above the threshold, or the peak is at the wrong mass
    The related species get numbers only, no verdict."""
    n = len(primary)
    comps, rels = row["compounds"][:n], row["compounds"][n:]
    for c in comps:
        c["related"] = []
    for e, r in zip(extra, rels):
        if r.get("missing"):
            entry = {"name": e["related"], "delta": e["delta"], "missing": True}
        else:
            entry = {"name": e["related"], "delta": e["delta"], "mono": e["mono"], "rt": r["apex_rt"],
                     "area": r["area"] if r["detected"] else None, "sn": r["sn"],
                     "detected": r["detected"], "trace": r["trace"], "ia": r["ia"], "ib": r["ib"]}
        comps[e["related_of"]]["related"].append(entry)
    row["compounds"] = comps
    unit = "ppm" if row.get("profile") else "Da"
    lim = QC_PPM if unit == "ppm" else QC_DA
    ppms = [c["mass_ppm"] for c in comps if not c.get("missing") and c.get("detected")
            and c.get("mass_ppm") is not None]
    offset = float(np.median(ppms)) if len(ppms) >= 3 else 0.0
    row["mass_unit"] = unit
    # only reported when it could be worked out (>= 3 found compounds); otherwise no badge
    row["mass_offset_ppm"] = (round(offset, 1) if unit == "ppm" else round(offset, 3)) if len(ppms) >= 3 else None
    fmt = (lambda v: f"{v:+.0f} ppm") if unit == "ppm" else (lambda v: f"{v:+.2f} Da")
    for c in comps:
        if c.get("missing"):
            c["qc"], c["qc_reason"] = "not found", c.get("missing_why", "outside the scan range")
            continue
        big = [o for o in c["other_peaks"] if o["rel_pct"] >= QC_OTHER_PCT]
        if not c["detected"]:
            c["qc"], c["qc_reason"] = "not found", "no peak above the S/N threshold" + (
                f" between {c['searched'][0]:.2f} and {c['searched'][1]:.2f} min" if c.get("searched") else "")
        elif c.get("profile_hr") and c.get("mass_ppm") is None:
            c["qc"] = "not found"
            c["qc_reason"] = f"peak at {c['apex_rt']:.2f} min has no signal at the expected monoisotopic m/z"
        elif c.get("mass_ppm") is not None and abs(c["mass_ppm"] - offset) > lim:
            c["qc"] = "not found"
            c["qc_reason"] = (f"peak at {c['apex_rt']:.2f} min is {fmt(c['mass_ppm'])} from the expected mass "
                              f"(run offset {fmt(offset)})")
        elif big:
            c["qc"] = "check"
            c["qc_reason"] = "another peak at this mass: " + ", ".join(
                f"{o['rt']:.2f} min ({o['rel_pct']:.0f} %)" for o in big[:2]) + (
                f" and {len(big) - 2} more" if len(big) > 2 else "")
        else:
            c["qc"], c["qc_reason"] = "pass", ""


# --------------------------------------------------------------------------------------
# Output: tables
# --------------------------------------------------------------------------------------
def short_names(names):
    """Strip the prefix every name shares: libL_column1_F9, ..._F11 -> F9, F11."""
    if len(names) < 2:
        return list(names), ""
    p = os.path.commonprefix(list(names))
    cut = max(p.rfind("_"), p.rfind("-"), p.rfind(" "), p.rfind("."))
    p = p[:cut + 1] if cut >= 0 else ""
    out = [n[len(p):] or n for n in names]
    sfx = os.path.commonprefix([o[::-1] for o in out])[::-1]          # e.g. "_combined"
    cut = min([i for i in (sfx.find("_"), sfx.find("-"), sfx.find(" ")) if i >= 0], default=-1)
    if cut >= 0 and all(len(o) > len(sfx[cut:]) for o in out):
        out = [o[: len(o) - len(sfx[cut:])] for o in out]
    return out, p.rstrip("_- .")


def write_csv(res, out_dir, stem="xic"):
    os.makedirs(out_dir, exist_ok=True)
    paths = []
    p = os.path.join(out_dir, f"{stem}_areas.csv")
    with open(p, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "sample", "compound", "monoisotopic_mass", "formula", "ions", "rt_apex_min",
                    "window_start_min", "window_end_min", "area", "height", "s_n", "detected",
                    "other_peaks", "mass_error", "mass_error_unit", "qc", "qc_reason"]
                   + [f"{r['name']} ({r['delta']:+.4f}) {k}" for r in res.get("related", []) for k in ("rt_min", "area")])
        for fr in res["files"]:
            for c in fr["compounds"]:
                if c.get("missing"):
                    continue
                w.writerow([fr["file"], fr["name"], c["name"], f"{c['mono']:.4f}", c.get("formula") or "",
                            " + ".join(i["ion"] for i in c["ions"]), f"{c['apex_rt']:.3f}",
                            f"{c['start']:.3f}", f"{c['end']:.3f}", f"{c['area']:.6g}",
                            f"{c['height']:.6g}", f"{c['sn']:.0f}", "yes" if c["detected"] else "no",
                            "; ".join(f"{o['rt']:.2f} min ({o['rel_pct']:.0f} %)" for o in c["other_peaks"]),
                            "" if c.get("mass_ppm") is None else f"{c['mass_ppm']:.3g}", fr.get("mass_unit", ""),
                            c.get("qc", ""),
                            c.get("qc_reason", "")]
                           + [v for r in c.get("related", []) for v in (
                               "" if r.get("missing") else f"{r['rt']:.3f}",
                               "" if r.get("missing") or r.get("area") is None else f"{r['area']:.6g}")])
    paths.append(p)
    p = os.path.join(out_dir, f"{stem}_qc.csv")
    with open(p, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "compound", "qc", "reason", "rt_min", "mass_error", "run_mass_offset", "unit",
                    "s_n", "other_peaks_same_mass", "area"])
        for fr in res["files"]:
            for c in fr["compounds"]:
                miss = c.get("missing")
                w.writerow([fr["file"], c["name"], c.get("qc", ""), c.get("qc_reason", ""),
                            "" if miss else f"{c['apex_rt']:.3f}",
                            "" if miss or c.get("mass_ppm") is None else f"{c['mass_ppm']:.1f}",
                            "" if fr.get("mass_offset_ppm") is None else f"{fr['mass_offset_ppm']:.3g}",
                            fr.get("mass_unit", ""),
                            "" if miss else f"{c['sn']:.0f}",
                            "" if miss else "; ".join(f"{o['rt']:.2f} min ({o['rel_pct']:.0f} %)" for o in c["other_peaks"]),
                            "" if miss or not c["detected"] else f"{c['area']:.6g}"])
    paths.append(p)
    p = os.path.join(out_dir, f"{stem}_ions.csv")
    with open(p, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["file", "compound", "ion", "z", "mz_monoisotopic", "mz_windows", "area"])
        for fr in res["files"]:
            for c in fr["compounds"]:
                for i in c.get("ions", []):
                    w.writerow([fr["file"], c["name"], i["ion"], i["z"], i["mz"],
                                " ".join(f"{a}-{b}" for a, b in i["windows"]), f"{i['area']:.6g}"])
    paths.append(p)
    if len(res["files"]) > 1:
        p = os.path.join(out_dir, f"{stem}_matrix.csv")
        with open(p, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["compound"] + [fr["name"] for fr in res["files"]])
            for ci, c in enumerate(res["compounds"]):
                w.writerow([c["name"]] + [
                    (f"{fr['compounds'][ci]['area']:.6g}" if not fr["compounds"][ci].get("missing") else "")
                    for fr in res["files"]])
        paths.append(p)
    p = os.path.join(out_dir, f"{stem}_traces.csv")
    with open(p, "w", newline="") as f:
        w = csv.writer(f)
        names = [c["name"] for c in res["compounds"]]
        w.writerow(["file", "rt_min", "TIC"] + names)
        for fr in res["files"]:
            cols = [c.get("trace") if not c.get("missing") else np.zeros(len(fr["rt"])) for c in fr["compounds"]]
            for k in range(len(fr["rt"])):
                w.writerow([fr["file"], f"{fr['rt'][k]:.4f}", f"{fr['tic'][k]:.6g}"]
                           + [f"{col[k]:.6g}" for col in cols])
    paths.append(p)
    return paths


# --------------------------------------------------------------------------------------
# Output: figures
# --------------------------------------------------------------------------------------
def _fmt(v):
    if v == 0:
        return "0"
    if abs(v) < 1000:
        return f"{v:.3g}"
    m, e = f"{v:.1e}".split("e")
    return f"{m}e{int(e)}"


def _zoom_factor(peak, top):
    """A labelled zoom for a trace too small to see at the shared scale."""
    if peak <= 0 or peak >= 0.15 * top:
        return 1
    want = 0.3 * top / peak
    for n in (2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000):
        if n >= want:
            return n
    return 10000


def _shade(hex_, t):
    """Mix a hue with white: t=0 -> light, t=1 -> full colour."""
    h = hex_.lstrip("#")
    rgb = np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)]) / 255.0
    return tuple(1 - (0.22 + 0.78 * t) * (1 - rgb))


def _ions_text(c):
    """m/z of the ions summed - or, for a peptide's long charge ladder, the ladder itself."""
    ions = c.get("ions") or []
    if not ions:
        return "-"
    if len(ions) <= 3:
        return "m/z " + " + ".join(f"{i['mz']:.4f}" for i in ions)
    zs = sorted(i["z"] for i in ions if i["ion"].startswith("[M+") and "H]" in i["ion"])
    extra = [i["ion"] for i in ions if not ("H]" in i["ion"])]
    txt = f"{len(zs)} charge states, {zs[0]}+ to {zs[-1]}+" if zs else ""
    return ", ".join([t for t in [txt] + extra if t])


def _style():
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
                         "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "pdf.fonttype": 42, "svg.fonttype": "none"})
    return plt


def figure_single(res, out_base, formats=("png", "pdf"), dpi=200, bars=True):
    """One file, a list of compounds: one row per compound on a shared intensity scale,
    with the areas as bars on the right unless bars=False (the numbers stay in the panels)."""
    plt = _style()
    fr = res["files"][0]
    comps = [c for c in fr["compounds"] if not c.get("missing")]
    rt = fr["rt"]
    n = len(comps)
    if n == 0:                       # nothing to extract: the chromatogram and the reason
        fig, ax = plt.subplots(figsize=(7.1, 2.4))
        ax.plot(rt, fr["tic"], color="#9aa1ab", lw=0.8)
        ax.set_xlim(rt[0], rt[-1]); ax.set_xlabel("Retention time (min)"); ax.set_ylabel("TIC")
        ax.set_title(fr["name"], loc="left", fontsize=8)
        why = "; ".join(f"{c['name']}: {c.get('missing_why', 'outside the scan range')}" for c in fr["compounds"])
        ax.text(0.5, 0.92, why, transform=ax.transAxes, ha="center", va="top", fontsize=7, color="#b45309", wrap=True)
        fig.tight_layout()
        paths = []
        for fmt in formats:
            fig.savefig(f"{out_base}.{fmt}", dpi=dpi); paths.append(f"{out_base}.{fmt}")
        plt.close(fig)
        return paths
    top = max([float(np.max(c["trace"])) for c in comps] + [1.0]) * 1.32
    # Up to 4 compounds get the roomy two-line panels. Beyond that the rows shrink (to about
    # half at 10) and each panel's text goes on one line, so the figure for a long list stays
    # near-square and fits a laptop screen instead of becoming a tall strip.
    row = 0.95 if n <= 4 else max(0.5, 0.95 - 0.075 * (n - 4))
    compact = row < 0.8
    e10 = int(math.floor(math.log10(top)))
    from matplotlib.ticker import FuncFormatter
    y1 = 0.74 if compact else 0.84
    fig = plt.figure(figsize=(7.1, 1.25 + row * n + 0.9))
    gs = fig.add_gridspec(n + 1, 2 if bars else 1, width_ratios=[2.7, 1] if bars else [1],
                          height_ratios=[0.8 if not compact else 1.0] + [1] * n,
                          hspace=0.22, wspace=0.2, left=0.08, right=0.97,
                          top=1 - 0.55 / fig.get_figheight(), bottom=0.62 / fig.get_figheight())
    ax0 = fig.add_subplot(gs[0, 0])
    ax0.plot(rt, fr["tic"], color="#8a919c", lw=0.8)
    ax0.set_ylim(0, fr["tic"].max() * 1.25 or 1)
    ax0.text(0.01, y1, "TIC", transform=ax0.transAxes, color="#6b7280")
    ax0.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    plt.setp(ax0.get_xticklabels(), visible=False)
    fig.text(0.08, 1 - 0.22 / fig.get_figheight(),
             f"{fr['name']}  ·  {fr['instrument']}  ·  {'negative' if res.get('polarity') == '-' else 'positive'} mode"
             f"  ·  XIC of {n} compound{'s' if n != 1 else ''}",
             fontsize=9, fontweight="bold", va="top")
    axes = []
    for k, c in enumerate(comps):
        ax = fig.add_subplot(gs[k + 1, 0], sharex=ax0)
        axes.append(ax)
        col = HUES[k % len(HUES)]
        y = c["trace"]
        # no zoom on a trace that is not there: magnified noise only looks like a peak
        z = _zoom_factor(float(y.max()), top) if c["detected"] else 1
        if z > 1:
            ax.plot(rt, y * z, color=col, lw=0.8, ls=(0, (3, 2)), alpha=0.6)
            ax.text(rt[int(np.argmax(y))] + 0.02 * (rt[-1] - rt[0]), max(float(y.max()) * z, 0.12 * top),
                    f"×{z} zoom", color=col, fontsize=7, va="top", alpha=0.85)
        rel_txt = []
        for r in c.get("related", []):
            if r.get("missing"):
                continue
            yr = r["trace"]
            ax.plot(rt, np.minimum(yr, top * 0.97), color="#9aa1ab", lw=0.8, ls=(0, (4, 2)), zorder=1)
            off = float(yr.max()) > top * 0.97
            rel_txt.append(f"{r['name']}{' (off scale)' if off else ''}")
        ax.plot(rt, y, color=col if c["detected"] else "#b0b6bf", lw=1.0, zorder=2)
        if c["detected"]:
            sl = slice(c["ia"], c["ib"] + 1)
            ax.fill_between(rt[sl], y[sl], color=col, alpha=0.25, lw=0)
        if rel_txt:
            ax.text(0.99, 0.08, "grey dashed: " + ", ".join(rel_txt), transform=ax.transAxes, ha="right",
                    color="#6b7280", fontsize=6.5)
        ax.set_ylim(0, top)
        if compact:
            # the "1e6" matplotlib writes above the first panel lands on the TIC's axis when
            # the rows are this close, so the power of ten goes into one shared axis label
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _p: f"{v / 10 ** e10:g}"))
        else:
            ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        name = ax.text(0.01, y1, c["name"], transform=ax.transAxes, fontweight="bold")
        ions = f"M {c['mono']:.4f}   {_ions_text(c)}"
        grey = None
        if compact:                                # one line: the masses follow the name
            grey = ax.annotate(ions, xy=(1, 0), xycoords=name, xytext=(6, 0), textcoords="offset points",
                               color="#6b7280", fontsize=7, va="bottom")
        else:
            ax.text(0.01, 0.66, ions, transform=ax.transAxes, color="#6b7280", fontsize=7)
        also = ("also at " + ", ".join(f"{o['rt']:.2f}" for o in c["other_peaks"][:3]) + " min"
                if c["other_peaks"] and c["detected"] else "")
        if c["detected"]:
            stat = ax.text(0.99, y1, f"{c['apex_rt']:.2f} min   area {_fmt(c['area'])}   S/N {min(c['sn'], 9999):.0f}",
                           transform=ax.transAxes, ha="right", color=col, fontsize=7.5)
        else:
            stat = ax.text(0.99, y1, "not detected", transform=ax.transAxes, ha="right", color="#b03a2e",
                           fontsize=7.5)
        if grey is not None:
            # a long name plus its ion list can run into the numbers on the right: shorten the
            # grey part to the mass, then drop it - the name and the numbers always stay
            rend = fig.canvas.get_renderer()
            for shorter in (f"M {c['mono']:.4f}", ""):
                if grey.get_window_extent(rend).x1 < stat.get_window_extent(rend).x0 - 6:
                    break
                grey.set_text(shorter)
        if also:
            ax.text(0.99, y1 - (0.30 if compact else 0.18), also,
                    transform=ax.transAxes, ha="right", color="#6b7280", fontsize=7)
        if k < n - 1:
            plt.setp(ax.get_xticklabels(), visible=False)
        if k > 0:
            ax.yaxis.get_offset_text().set_visible(False)
    if compact:
        b0, b1 = axes[-1].get_position().y0, axes[0].get_position().y1
        fig.text(0.018, (b0 + b1) / 2, f"Intensity (×10$^{{{e10}}}$)", rotation=90, va="center",
                 ha="center", fontsize=7.5)
    axes[-1].set_xlabel("Retention time (min)")
    ax0.set_xlim(rt[0], rt[-1])
    if bars:
        _bars_single(fig, gs, comps, n)
    fig.text(0.08, 0.06 / fig.get_figheight(),
             "All traces on one intensity scale; dashed = labelled zoom. Areas compare well for one compound "
             "across runs;\nbetween different compounds they also reflect how well each one ionises.",
             fontsize=6.5, color="#6b7280")
    paths = []
    for fmt in formats:
        p = f"{out_base}.{fmt}"
        fig.savefig(p, dpi=dpi)
        paths.append(p)
    plt.close(fig)
    return paths


def _bars_single(fig, gs, comps, n):
    axb = fig.add_subplot(gs[1:, 1])
    vals = [c["area"] if c["detected"] else 0.0 for c in comps]
    ypos = np.arange(n)[::-1]
    axb.barh(ypos, vals, color=[HUES[k % len(HUES)] for k in range(n)], height=0.6)
    vmax = max(vals) if max(vals) > 0 else 1.0
    for yv, c, v in zip(ypos, comps, vals):
        axb.text(v + vmax * 0.03, yv, _fmt(v) if c["detected"] else "n.d.", va="center", fontsize=7,
                 color="#6b7280" if c["detected"] else "#b03a2e")
    axb.set_yticks(ypos)
    # a long name would run left into the trace panel; the bar sits level with its own row
    axb.set_yticklabels([c["name"] if len(c["name"]) <= 12 else c["name"][:11] + "…" for c in comps],
                        fontsize=7)
    axb.set_xlim(0, vmax * 1.35)
    axb.set_xlabel("XIC area")
    axb.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))


def figure_series(res, out_base, formats=("png", "pdf"), dpi=200, bars=True):
    """Several files, a few compounds: per compound all files overlaid + area per file
    (the bars can be left out with bars=False)."""
    plt = _style()
    files = res["files"]
    labels, prefix = short_names([fr["name"] for fr in files])
    comps = [(ci, c) for ci, c in enumerate(res["compounds"])
             if not files[0]["compounds"][ci].get("missing")]
    n = len(comps)
    nf = len(files)
    top = max([float(np.max(fr["compounds"][ci]["trace"])) for fr in files for ci, _ in comps] + [1.0]) * 1.3
    fig = plt.figure(figsize=(7.1, 0.75 + 1.75 * n + 0.35))
    rotate = nf > 6 or max(map(len, labels)) > 6
    gs = fig.add_gridspec(n, 2 if bars else 1, width_ratios=[1.35, 1] if bars else [1],
                          hspace=(0.75 if rotate else 0.55) if bars else 0.45, wspace=0.24,
                          left=0.08, right=0.98,
                          top=1 - 0.62 / fig.get_figheight(), bottom=0.78 / fig.get_figheight())
    fig.text(0.08, 1 - 0.2 / fig.get_figheight(),
             f"XIC across {nf} runs" + (f"  ·  {prefix}" if prefix else ""), fontsize=9, fontweight="bold",
             va="top")
    # x range: around every compound's window, padded
    seen_c = [(ci, c) for ci, c in comps if any(fr["compounds"][ci]["detected"] for fr in files)] or comps
    starts = [fr["compounds"][ci]["start"] for fr in files for ci, _ in seen_c]
    ends = [fr["compounds"][ci]["end"] for fr in files for ci, _ in seen_c]
    span = max(ends) - min(starts)
    x0 = max(files[0]["rt"][0], min(starts) - max(0.5 * span, 0.3))
    x1 = min(files[0]["rt"][-1], max(ends) + max(0.5 * span, 0.3))
    for row, (ci, c) in enumerate(comps):
        hue = HUES[ci % len(HUES)]
        cols = [_shade(hue, t) for t in (np.linspace(0.3, 1, nf) if nf > 1 else [1.0])]
        ax = fig.add_subplot(gs[row, 0])
        m0 = files[0]["compounds"][ci]
        seen = any(fr["compounds"][ci]["detected"] for fr in files)
        if seen:
            ax.axvspan(m0["start"], m0["end"], color=hue, alpha=0.07, lw=0)
        peak = max(float(fr["compounds"][ci]["trace"].max()) for fr in files)
        z = _zoom_factor(peak, top) if any(fr["compounds"][ci]["detected"] for fr in files) else 1
        for fr, colr in zip(files, cols):
            y = fr["compounds"][ci]["trace"]
            if z > 1:
                ax.plot(fr["rt"], y * z, color=colr, lw=0.9, ls=(0, (3, 2)))
            ax.plot(fr["rt"], y, color=colr, lw=1.0)
        ax.set_xlim(x0, x1)
        ax.set_ylim(0, top)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.set_ylabel("Ion current", fontsize=7)
        ax.text(0.02, 0.88, c["name"], transform=ax.transAxes, fontweight="bold")
        ax.text(0.02, 0.74, f"M {c['mono']:.4f}   {_ions_text(m0)}", transform=ax.transAxes,
                color="#6b7280", fontsize=7)
        if not bars:   # the numbers the bars would have carried, in the panel itself
            parts = [f"{lab} {_fmt(fr['compounds'][ci]['area']) if fr['compounds'][ci]['detected'] else 'n.d.'}"
                     for lab, fr in zip(labels, files)]
            lines, cur = [], ""
            for p_ in parts:                       # wrap at ~70 characters
                if cur and len(cur) + len(p_) + 3 > 70:
                    lines.append(cur); cur = p_
                else:
                    cur = f"{cur}  ·  {p_}" if cur else p_
            lines.append(cur)
            ax.text(0.98, 0.74, "area   " + "\n".join(lines), transform=ax.transAxes, ha="right", va="top",
                    color=hue, fontsize=7, linespacing=1.3)
        if z > 1:
            ax.text(0.98, 0.62 if bars else 0.74 - 0.09 * (len(lines) + 1), f"dashed = ×{z} zoom",
                    transform=ax.transAxes, ha="right", va="top" if not bars else "baseline", color=hue, fontsize=7)
        if nf > 1:   # colour key, top right: first and last run, shades in between
            x_a, x_b = 0.70, 0.90
            for k, colr in enumerate(cols):
                ax.plot([x_a + (x_b - x_a) * k / nf, x_a + (x_b - x_a) * (k + 0.8) / nf], [0.89, 0.89],
                        color=colr, lw=3.5, transform=ax.transAxes, solid_capstyle="butt")
            ax.text(x_a - 0.01, 0.89, labels[0], transform=ax.transAxes, ha="right", va="center", fontsize=6.5,
                    color="#6b7280")
            ax.text(x_b + 0.01, 0.89, labels[-1], transform=ax.transAxes, ha="left", va="center", fontsize=6.5,
                    color="#6b7280")
        if row == n - 1:
            ax.set_xlabel("Retention time (min)")
        if not bars:
            continue
        axb = fig.add_subplot(gs[row, 1])
        det = [fr["compounds"][ci]["detected"] for fr in files]
        vals = [fr["compounds"][ci]["area"] if d else 0.0 for fr, d in zip(files, det)]
        xs = np.arange(nf)
        axb.bar(xs, vals, color=cols, width=0.7, edgecolor=[hue if d else "#b03a2e" for d in det],
                linewidth=0.4)
        vmax = max(vals) if max(vals) > 0 else 1.0
        for x_, v, d in zip(xs, vals, det):
            axb.text(x_, v + vmax * 0.03, _fmt(v) if d else "n.d.", ha="center", va="bottom",
                     fontsize=6 if nf > 6 else 7, color="#6b7280" if d else "#b03a2e",
                     rotation=90 if nf > 8 else 0)
        axb.set_ylim(0, vmax * (1.45 if nf > 8 else 1.22))
        axb.set_xticks(xs)
        axb.set_xticklabels(labels, fontsize=6.5, rotation=45 if rotate else 0, ha="right" if rotate else "center")
        axb.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        axb.set_ylabel("XIC area", fontsize=7)
    fig.text(0.08, 0.06 / fig.get_figheight(),
             ("Left: one intensity scale for every compound; dashed = labelled zoom. Right: each compound's own "
              "scale.\n" if bars else "One intensity scale for every compound; dashed = labelled zoom.\n")
             + (f"Each run's peak is found within ±{res['rt_tol']:g} min of where it is in the strongest run and "
                f"integrated from its own start to its own end; shaded = the strongest run's peak."
                if res.get("rt_tol") is not None else
                "Each compound's window is set in the run where it is strongest, then integrated in every run."),
             fontsize=6.5, color="#6b7280")
    paths = []
    for fmt in formats:
        p = f"{out_base}.{fmt}"
        fig.savefig(p, dpi=dpi)
        paths.append(p)
    plt.close(fig)
    return paths


def summary(res):
    """JSON-ready rows for the page."""
    labels, prefix = short_names([fr["name"] for fr in res["files"]])
    out = []
    for fr, lab in zip(res["files"], labels):
        for ci, c in enumerate(fr["compounds"]):
            if c.get("missing"):
                cc = res["compounds"][ci]
                sw = res.get("scan_ranges", {}).get(fr["file"])
                out.append({"file": fr["file"], "sample": fr["name"], "label": lab, "compound": cc["name"],
                            "mono": round(cc["mono"], 4), "formula": cc.get("formula"), "outside": True,
                            "scan_range": sw, "ions": [], "detected": False, "area": None, "sn": 0,
                            "rt": None, "other_peaks": [], "qc": "not found", "qc_reason": c.get("qc_reason") or c.get("missing_why", "outside the scan range"),
                            "related": [], "mass_ppm": None, "mass_offset_ppm": fr.get("mass_offset_ppm"),
                            "polarity": res.get("polarity", "+")})
                continue
            out.append({"file": fr["file"], "sample": fr["name"], "label": lab, "compound": c["name"],
                        "mono": round(c["mono"], 4), "formula": c.get("formula"),
                        "ions": [{"ion": i["ion"], "mz": i["mz"], "area": i["area"]} for i in c["ions"]],
                        "rt": round(c["apex_rt"], 3), "start": round(c["start"], 3), "end": round(c["end"], 3),
                        "area": c["area"], "height": c["height"], "sn": round(min(c["sn"], 99999), 1),
                        "detected": c["detected"], "other_peaks": c["other_peaks"],
                        "tol": fr["tol"], "profile": fr["profile"],
                        "mass_ppm": None if c.get("mass_ppm") is None else
                        round(c["mass_ppm"], 1 if fr.get("mass_unit") == "ppm" else 3),
                        "mass_unit": fr.get("mass_unit", "ppm"),
                        "mass_offset_ppm": fr.get("mass_offset_ppm"), "qc": c.get("qc"),
                        "qc_reason": c.get("qc_reason", ""), "polarity": res.get("polarity", "+"),
                        "related": [{"name": r["name"], "delta": r["delta"], "missing": bool(r.get("missing")),
                                     "rt": None if r.get("missing") else round(r["rt"], 3),
                                     "area": None if r.get("missing") else r["area"],
                                     "sn": None if r.get("missing") else round(min(r["sn"], 99999), 1)}
                                    for r in c.get("related", [])]})
    return out


def run(paths, compound_rows, mode="single", out_dir="figures", adducts=(), tol=None, charges=(1,),
        rt_range=None, sn_min=10.0, cache=None, say=print, dpi=200, bars=True, polarity="+", related=(),
        rt_tol=0.3):
    compounds, problems = parse_compounds(compound_rows)
    if not compounds:
        raise ValueError("no compounds: give at least one name with an exact mass or a formula")
    if not paths:
        raise ValueError("no files selected")
    if mode == "single":
        paths = paths[:1]
    res = analyse(paths, compounds, mode, adducts, tol, charges, rt_range, sn_min, cache, say,
                  polarity=polarity, related=related, locate="mono", rt_tol=rt_tol)
    res["rt_tol"] = rt_tol
    res["warnings"] = problems + res["warnings"]
    if all(c.get("missing") for f in res["files"] for c in f["compounds"]) and mode == "series":
        raise ValueError("nothing to extract: " + "; ".join(
            f"{c['name']}: {c.get('missing_why', 'outside the scan range')}" for c in res["files"][0]["compounds"]))
    os.makedirs(out_dir, exist_ok=True)
    stem = "xic_" + re.sub(r"[^A-Za-z0-9_.-]+", "_",
                            res["files"][0]["name"] if mode == "single" else (short_names(
                                [f["name"] for f in res["files"]])[1] or "series"))
    figs = (figure_single if mode == "single" else figure_series)(res, os.path.join(out_dir, stem), dpi=dpi,
                                                                  bars=bars)
    csvs = write_csv(res, out_dir, stem)
    return {"mode": mode, "rows": summary(res), "warnings": res["warnings"],
            "compounds": [{"name": c["name"], "mono": c["mono"], "formula": c.get("formula")} for c in compounds],
            "files": [{"file": f["file"], "name": f["name"], "instrument": f["instrument"],
                       "profile": f["profile"], "tol": f["tol"], "mass_offset_ppm": f.get("mass_offset_ppm"),
                       "mass_unit": f.get("mass_unit", "ppm"),
                       "scan_range": res["scan_ranges"].get(f["file"])} for f in res["files"]],
            "polarity": polarity, "related": res.get("related", []),
            "sn_min": sn_min, "rt_tol": rt_tol, "charges": sorted(charges) if isinstance(charges, (list, tuple, set)) else charges,
            "figures": [os.path.basename(p) for p in figs], "csv": [os.path.basename(p) for p in csvs]}


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(description="XIC areas for a list of compounds in one or more runs")
    ap.add_argument("files", nargs="+", help=".lcd / .wiff / .wiff#2 / .mzML")
    ap.add_argument("--compound", action="append", default=[], metavar="NAME=MASS_OR_FORMULA")
    ap.add_argument("--series", action="store_true", help="track the compounds across the files")
    ap.add_argument("--adduct", action="append", default=[], choices=sorted(ADDUCTS) + sorted(ADDUCTS_NEG))
    ap.add_argument("--neg", action="store_true", help="negative mode")
    ap.add_argument("--related", action="append", default=[], metavar="NAME=DELTA",
                    help="mass difference to extract next to every compound, e.g. Uncyclised=18.0106")
    ap.add_argument("--charges", default="1", metavar="1,2,3",
                    help="charge states to extract (default 1 = [M+H]+ / [M-H]- only)")
    ap.add_argument("--tol", type=float)
    ap.add_argument("--out", default="figures")
    ap.add_argument("--no-bars", action="store_true", help="leave the area bars off the figure")
    a = ap.parse_args()
    import raw_reader as RR
    files = [q for p in a.files for q in RR.expand(p)]
    rows = [dict(zip(("name", "mass"), c.split("=", 1))) for c in a.compound]
    rel = [dict(zip(("name", "delta"), x.split("=", 1))) for x in a.related]
    r = run(files, rows, "series" if a.series else "single", a.out, a.adduct, a.tol, bars=not a.no_bars,
            polarity="-" if a.neg else "+", related=rel,
            charges=tuple(int(z) for z in a.charges.split(",") if z.strip()))
    for w in r["warnings"]:
        print("!", w)
    for row in r["rows"]:
        if row.get("outside"):
            print(f"{row['sample']:30s} {row['compound']:15s} outside the scan range")
            continue
        print(f"{row['sample']:30s} {row['compound']:15s} RT {row['rt']:5.2f}  area {row['area']:.4g}  "
              f"S/N {row['sn']:.0f}  {'' if row['mass_ppm'] is None else '%+.3g %s' % (row['mass_ppm'], row['mass_unit'])}  "
              f"QC {row['qc']}{(' - ' + row['qc_reason']) if row['qc_reason'] else ''}  ions: "
              + ", ".join(i['ion'] for i in row['ions'])
              + "".join(f"  | {x['name']}: {'-' if x['missing'] or x['area'] is None else '%.2f min %.3g' % (x['rt'], x['area'])}"
                        for x in row['related']))
    print("figures:", r["figures"], " tables:", r["csv"])
