#!/usr/bin/env python3
"""
PAMPA batch quantification.

Takes a folder of mzML files, works out which well each one is (control / donor /
acceptor / blank) from the filename, extracts the analyte by XIC, and reports each
acceptor as a percentage of the control.

The TIC area is reported alongside, because some labs integrate that instead. They
are not the same measurement and this prints both so you can see when they disagree:
the TIC includes everything that eluted, so when the analyte is a small part of the
chromatogram the TIC mostly tracks matrix and gradient, and it will look *more*
reproducible than the real measurement while being wrong.

Naming
------
A role token is a letter followed by a replicate number:

    C1 C2 ...   control / reference (the 100 % anchor)
    A1 A2 A3    acceptor
    D1 D2       donor
    B1          blank  (subtracted from everything if present)

    PAMPA3_S1_A2.mzML  ->  compound "PAMPA3_S1", acceptor, replicate 2

The digit is required on purpose: a bare "_D" is ambiguous (donor? duplicate?) and
is left unassigned rather than guessed at. Anything unparsed comes back with
role = None for the caller to fix by hand.
"""
from __future__ import annotations   # keeps list[...] hints working on Python 3.8
import os
import re
import json
import math
import hashlib
import numpy as np

# numpy renamed trapz to trapezoid in 2.0 and kept no alias going backwards, so a
# machine on numpy 1.x (any Anaconda from before 2024) has trapz and not trapezoid.
# Bind whichever exists once, here, rather than guessing the lab's numpy version.
_trapz = getattr(np, "trapezoid", None) or np.trapz


import lcms_fig as L

PROTON = 1.0072765
ADDUCTS = {
    "[M+H]+":    lambda m: m + PROTON,
    "[M+Na]+":   lambda m: m + 22.989218,
    "[M+K]+":    lambda m: m + 38.963158,
    "[M+NH4]+":  lambda m: m + 18.033823,
    "[M+2H]2+":  lambda m: (m + 2 * PROTON) / 2,
    "[M+3H]3+":  lambda m: (m + 3 * PROTON) / 3,
    "[M-H]-":    lambda m: m - PROTON,
}
DEFAULT_ADDUCTS = ["[M+H]+", "[M+Na]+"]

ROLE_NAMES = {"C": "control", "A": "acceptor", "D": "donor", "B": "blank"}
ROLE_TOKEN = re.compile(r"^([CADB])(\d+)$", re.I)


# ---------------------------------------------------------------------------------
# Naming
# ---------------------------------------------------------------------------------
def parse_name(filename):
    """-> {compound, role, replicate, parsed}. role is None when the name doesn't say."""
    stem = os.path.splitext(os.path.basename(filename))[0]
    parts = stem.split("_")
    for i in range(len(parts) - 1, -1, -1):
        m = ROLE_TOKEN.match(parts[i])
        if m:
            return {"compound": "_".join(parts[:i]) or stem,
                    "role": ROLE_NAMES[m.group(1).upper()],
                    "replicate": int(m.group(2)), "parsed": True}
    return {"compound": stem, "role": None, "replicate": None, "parsed": False}


def mz_targets(mass, adducts=None, kind="neutral"):
    """Neutral mass + chosen adducts -> list of (label, m/z).

    kind = "mz" means the number already IS an m/z; it is used as given.
    """
    if kind == "mz":
        return [("as entered", float(mass))]
    out = []
    for a in (adducts or DEFAULT_ADDUCTS):
        f = ADDUCTS.get(a)
        if f:
            out.append((a, float(f(float(mass)))))
    return out


# ---------------------------------------------------------------------------------
# Extraction (one pass per file, cached)
# ---------------------------------------------------------------------------------
def _cache_key(path, targets, tol):
    st = os.stat(path)
    h = hashlib.sha1(json.dumps([os.path.abspath(path), st.st_mtime_ns, st.st_size,
                                 [round(t, 5) for t in targets], tol]).encode()).hexdigest()
    return h[:16]


def extract(path, targets, tol=0.02, cache_dir=None, say=print):
    """One pass over the file: XIC for every target m/z, plus the TIC.

    Returns {"rt": [...], "tic": [...], "xic": [[...], ...]} with xic in target order.
    Cached on (file, mtime, size, targets, tol) so changing only the display options
    or the grouping does not re-read hundreds of megabytes.
    """
    cache_dir = cache_dir or os.path.join(os.path.dirname(os.path.abspath(path)), ".xic_cache")
    cf = None
    try:
        os.makedirs(cache_dir, exist_ok=True)
        cf = os.path.join(cache_dir, _cache_key(path, [t for _, t in targets], tol) + ".json")
        if os.path.exists(cf):
            with open(cf) as f:
                return json.load(f)
    except OSError:
        cf = None

    run = L.read_header(path)
    rt = np.asarray(run.rt, float)
    tic = np.asarray(run.tic, float)
    mzs = [t for _, t in targets]
    xic = np.zeros((len(mzs), len(rt)))
    for i, mz, it in L.iter_spectra(run, range(len(rt))):
        mz = np.asarray(mz, float)
        it = np.asarray(it, float)
        if not mz.size:
            continue
        for k, t in enumerate(mzs):
            w = np.abs(mz - t) <= tol
            if w.any():
                xic[k, i] = it[w].sum()
    out = {"rt": rt.tolist(), "tic": tic.tolist(), "xic": xic.tolist(),
           "instrument": run.instrument, "vendor": run.vendor}
    if cf:
        try:
            with open(cf, "w") as f:
                json.dump(out, f)
        except OSError:
            pass
    return out


# ---------------------------------------------------------------------------------
# Integration
# ---------------------------------------------------------------------------------
def _area(rt, y, lo, hi):
    w = (rt >= lo) & (rt <= hi)
    return float(_trapz(y[w], rt[w])) if w.sum() > 1 else 0.0


def find_window(traces, rt_range=None, half_width=0.25, proc=None):
    """Locate and size the analyte peak in the strongest trace; return (lo, hi) in minutes.

    This uses the same peak finder as the figures — fitted baseline, edges walked out to
    the neighbouring valleys — rather than a bare maximum, so the window follows the peak
    instead of being an arbitrary fixed width. The window found here is then integrated in
    *every* file, which is what makes the replicates comparable: a well with almost no
    compound must not be allowed to find its own noise maximum.

    half_width is kept as the fallback when no peak clears the bar.
    """
    best, best_h = None, -1.0
    for t in traces:
        rt = np.asarray(t["rt"], float)
        y = np.sum(np.asarray(t["xic"], float), axis=0)
        if rt_range:
            m = (rt >= rt_range[0]) & (rt <= rt_range[1])
            if not m.any():
                continue
            y = np.where(m, y, 0)
        if y.max() > best_h:
            best_h, best = y.max(), (rt, y)
    if best is None or best_h <= 0:
        return None
    rt, y = best

    p = dict(L.DEFAULTS["processing"])
    p.update(proc or {})
    p["ms_range"] = list(rt_range) if rt_range else "auto"
    p["peak_window"] = 0.02                 # integrate down to 2 % of the apex, not the FWHM
    try:
        peaks = L.find_tic_peaks(rt, y, p)
    except ValueError:
        peaks = []
    if peaks:
        top = peaks[0]
        lo, hi = float(rt[top.lo]), float(rt[top.hi])
        if hi - lo >= 0.01:                 # a sane peak, not a single spike
            return (lo, hi)
    i = int(np.argmax(y))
    return (max(rt[0], rt[i] - half_width), min(rt[-1], rt[i] + half_width))


def quantify(samples, window=None, blank_subtract=True):
    """samples: [{name, role, replicate, compound, trace}] -> per-sample + per-group results.

    trace is what extract() returned. Returns a dict per compound.
    """
    out = {}
    for comp in sorted({s["compound"] for s in samples}):
        grp = [s for s in samples if s["compound"] == comp]
        win = window or find_window([s["trace"] for s in grp if s["role"] == "control"]
                                    or [s["trace"] for s in grp])
        rows = []
        for s in grp:
            rt = np.asarray(s["trace"]["rt"], float)
            xic = np.asarray(s["trace"]["xic"], float)
            tot = np.sum(xic, axis=0)
            lo, hi = win if win else (rt[0], rt[-1])
            rows.append({
                "name": s["name"], "role": s["role"], "replicate": s["replicate"],
                "xic_area": _area(rt, tot, lo, hi),
                "xic_height": float(tot[(rt >= lo) & (rt <= hi)].max()) if win else float(tot.max()),
                "apex_rt": float(rt[int(np.argmax(np.where((rt >= lo) & (rt <= hi), tot, 0)))]),
                "tic_area": _area(rt, np.asarray(s["trace"]["tic"], float), rt[0], rt[-1]),
                "per_adduct": [_area(rt, xic[k], lo, hi) for k in range(xic.shape[0])],
            })

        notes = []
        blanks = [r for r in rows if r["role"] == "blank"]
        if blank_subtract and blanks:
            b_x = float(np.mean([r["xic_area"] for r in blanks]))
            b_t = float(np.mean([r["tic_area"] for r in blanks]))
            ctrl_raw = [r["xic_area"] for r in rows if r["role"] == "control"]
            mean_ctrl = float(np.mean(ctrl_raw)) if ctrl_raw else 0.0
            if mean_ctrl and b_x >= 0.9 * mean_ctrl:
                notes.append(
                    f"the blank carries {100 * b_x / mean_ctrl:.0f} % of the control signal, so "
                    f"subtracting it would wipe out the measurement — blank subtraction skipped. "
                    f"Check that the blank really is a blank, and that the m/z is right.")
            else:
                for r in rows:
                    if r["role"] != "blank":
                        r["xic_area"] = max(r["xic_area"] - b_x, 0.0)
                        r["tic_area"] = max(r["tic_area"] - b_t, 0.0)

        ctrl = [r for r in rows if r["role"] == "control"]
        ref_x = float(np.mean([r["xic_area"] for r in ctrl])) if ctrl else None
        ref_t = float(np.mean([r["tic_area"] for r in ctrl])) if ctrl else None
        if not ref_x:
            notes.append("the control has no analyte signal at this m/z — nothing to anchor "
                         "the percentages to. Check the mass, the adducts and the time window.")
        for r in rows:
            r["pct_xic"] = (100 * r["xic_area"] / ref_x) if ref_x else None
            r["pct_tic"] = (100 * r["tic_area"] / ref_t) if ref_t else None

        res = {"compound": comp, "window": list(win) if win else None, "rows": rows,
               "n_control": len(ctrl), "warnings": notes}
        if ctrl and len(ctrl) > 1 and ref_x:
            spread = 100 * (max(r["xic_area"] for r in ctrl) - min(r["xic_area"] for r in ctrl)) / ref_x
            res["control_spread_pct"] = spread
            if spread > 25:
                res["warnings"].append(
                    f"the {len(ctrl)} control injections differ by {spread:.0f} % "
                    f"— everything below is anchored to their mean, so treat it as approximate")
        if not ctrl:
            res["warnings"].append("no control in this group: percentages cannot be calculated")

        for role in ("acceptor", "donor"):
            rr = [r for r in rows if r["role"] == role and r["pct_xic"] is not None]
            if not rr:
                continue
            v = np.array([r["pct_xic"] for r in rr])
            t = np.array([r["pct_tic"] for r in rr])
            res[role] = {
                "n": len(rr),
                "mean_xic": float(v.mean()), "sd_xic": float(v.std(ddof=1)) if len(v) > 1 else 0.0,
                "mean_tic": float(t.mean()), "sd_tic": float(t.std(ddof=1)) if len(t) > 1 else 0.0,
            }
            m, sd = res[role]["mean_xic"], res[role]["sd_xic"]
            res[role]["rsd_xic"] = 100 * sd / m if m else None
            if res[role]["rsd_xic"] and res[role]["rsd_xic"] > 20:
                res["warnings"].append(
                    f"{role} replicates scatter by {res[role]['rsd_xic']:.0f} % RSD")
            if m and res[role]["mean_tic"]:
                ratio = res[role]["mean_tic"] / m
                if ratio > 2 or ratio < 0.5:
                    res["warnings"].append(
                        f"{role}: TIC says {res[role]['mean_tic']:.0f} % but the analyte XIC says "
                        f"{m:.0f} % — the TIC is mostly not your compound here")

        if "acceptor" in res and "donor" in res:
            res["mass_balance_pct"] = res["acceptor"]["mean_xic"] + res["donor"]["mean_xic"]
        out[comp] = res
    return out


def papp(acceptor_pct, v_donor_ul, v_acceptor_ul, area_cm2, hours):
    """Apparent permeability, cm/s. Standard PAMPA equation with equilibrium correction.

    Papp = -ln(1 - C_A/C_eq) * (V_D*V_A) / ((V_D+V_A) * A * t)
    """
    vd, va = float(v_donor_ul) * 1e-3, float(v_acceptor_ul) * 1e-3   # uL -> cm3
    t = float(hours) * 3600.0
    a = float(area_cm2)
    if min(vd, va, a, t) <= 0:
        return None
    # C_A as a fraction of the *initial donor* concentration; equilibrium fraction is vd/(vd+va)
    f = float(acceptor_pct) / 100.0
    f_eq = vd / (vd + va)
    if f >= f_eq:
        return None                       # at or past equilibrium: Papp is not defined
    return -math.log(1 - f / f_eq) * (vd * va) / ((vd + va) * a * t)


def to_csv(results, path):
    import csv
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["compound", "file", "role", "replicate", "apex_rt_min",
                    "xic_area", "pct_of_control_xic", "tic_area", "pct_of_control_tic"])
        for comp, r in results.items():
            for row in r["rows"]:
                w.writerow([comp, row["name"], row["role"] or "", row["replicate"] or "",
                            f'{row["apex_rt"]:.3f}', f'{row["xic_area"]:.6g}',
                            "" if row["pct_xic"] is None else f'{row["pct_xic"]:.2f}',
                            f'{row["tic_area"]:.6g}',
                            "" if row["pct_tic"] is None else f'{row["pct_tic"]:.2f}'])
    return path


# ---------------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------------
def make_figure(res, samples, out_png, st=None, targets=None):
    """What was measured, and what came of it.

    Top: the extracted ion chromatogram of every well on one axis, with the integrated
    window shaded. This is the panel that lets you see whether the window is on the peak,
    whether the acceptors have a real peak or only noise, and whether anything co-elutes.
    Bottom: each well as a percentage of the control, analyte XIC against TIC area.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    st = dict(L.DEFAULTS["style"], **(st or {}))
    L.setup_style(st)
    comp = sorted(res)[0]
    g = res[comp]
    by_name = {x["name"]: x for x in samples}

    ROLE_STYLE = {"control": ("#1a1a1a", 1.3, "-"), "donor": ("#1D6FD0", 1.0, "-"),
                  "acceptor": (st["accent"], 0.9, "-"), "blank": ("#9AA3B0", 0.7, ":")}
    fig = plt.figure(figsize=(6.4, 5.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.0], hspace=0.42,
                          left=0.11, right=0.97, top=0.92, bottom=0.10)
    ax = fig.add_subplot(gs[0])

    win = g.get("window")
    if win:
        ax.axvspan(win[0], win[1], color=st["window_color"], alpha=0.14, lw=0,
                   label="integrated")
    seen = set()
    for row in g["rows"]:
        smp = by_name.get(row["name"])
        if not smp:
            continue
        rt = np.asarray(smp["trace"]["rt"], float)
        y = np.sum(np.asarray(smp["trace"]["xic"], float), axis=0)
        col, lw, ls = ROLE_STYLE.get(row["role"], ("#777", 0.8, "-"))
        lab = row["role"] if row["role"] not in seen else None
        seen.add(row["role"])
        ax.plot(rt, y, color=col, lw=lw, ls=ls, label=lab)
    ax.set_xlabel("Retention time (min)")
    ax.set_ylabel("Extracted ion current")
    ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    if win:
        pad = max((win[1] - win[0]) * 6, 0.4)
        ax.set_xlim(max(0, win[0] - pad), win[1] + pad)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=st["font_size"] - 1.5, ncol=5,
              loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2)
    sub = ", ".join(f"{m:.4f}" for _, m in (targets or [])) if targets else ""
    ax.set_title(f"{comp}" + (f"   m/z {sub}" if sub else ""),
                 fontsize=st["font_size"], loc="left")

    axb = fig.add_subplot(gs[1])
    _bars(axb, g, st)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    return out_png


def _bars(ax, g, st):
    """Each well as a percentage of the control: analyte XIC against TIC area."""
    rows = [r for r in g["rows"] if r["pct_xic"] is not None and r["role"] != "control"]
    if not rows:
        rows = g["rows"]
    labels = [r["name"].split("_")[-1] or r["name"] for r in rows]
    x = np.arange(len(rows))
    ax.bar(x - 0.19, [r["pct_xic"] or 0 for r in rows], 0.36,
           color=st["accent"], label="analyte XIC")
    ax.bar(x + 0.19, [r["pct_tic"] or 0 for r in rows], 0.36,
           color="#B9C0CB", label="TIC area")
    for role in ("acceptor", "donor"):
        if role in g:
            ax.axhline(g[role]["mean_xic"], lw=0.7, ls="--", color=st["accent"], alpha=0.55)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, fontsize=st["font_size"] - 1)
    ax.set_ylabel("% of control")
    ax.legend(frameon=False, fontsize=st["font_size"] - 1.5, ncol=2,
              loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0.2)
    ax.spines[["top", "right"]].set_visible(False)
    ax.margins(x=0.06)


def make_chart(res, out_png, st=None):
    """Bar chart of each well as % of control, XIC against TIC."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    st = dict(L.DEFAULTS["style"], **(st or {}))
    L.setup_style(st)
    comp = sorted(res)[0]
    g = res[comp]
    n = max(1, len([r for r in g["rows"] if r["role"] != "control"]))
    fig, ax = plt.subplots(figsize=(max(3.4, 0.9 * n + 1.6), 2.6))
    _bars(ax, g, st)
    ax.set_title(comp, fontsize=st["font_size"], loc="left")
    fig.tight_layout(pad=0.4)
    fig.savefig(out_png, dpi=200)
    plt.close(fig)
    return out_png
