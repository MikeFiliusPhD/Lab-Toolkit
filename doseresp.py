#!/usr/bin/env python3
"""Dose-response: concentration curves and bar plots from any plate assay.

The data model is deliberately dumb - sample, concentration, replicate, value - so nothing
here cares whether the value is a TR-FRET ratio, fluorescence polarisation, absorbance,
% viability or counts.

Five or more concentrations get a four-parameter logistic (4PL) fit and an IC50; fewer get
bars, because an IC50 from three points is a guess dressed up as a number.

The 4PL lives here and `bli.py` imports it, so the competition mode in the BLI tab and this
tab cannot drift apart.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.stats import t as _tdist

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Same numbers as the Compound tab, so a dose-response panel sits beside an LC-MS panel
# in one figure without anything being resized.
STYLE = {"font.family": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
         "font.size": 7, "axes.linewidth": 0.6, "lines.linewidth": 0.8,
         "axes.spines.top": False, "axes.spines.right": False,
         "xtick.major.width": 0.6, "ytick.major.width": 0.6,
         "xtick.major.size": 2.5, "ytick.major.size": 2.5,
         "xtick.direction": "out", "ytick.direction": "out",
         "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
         "axes.labelpad": 2}

PALETTE = ["#000000", "#8C8C8C", "#1D6FD0", "#C8442B", "#2E8B57", "#7B4FA8"]
UNIT_TXT = {"nM": "nM", "uM": "\u00b5M", "pM": "pM", "mM": "mM", "M": "M"}

MIN_FOR_CURVE = 5          # concentrations needed before a curve is offered
MIN_TO_FIT = 4             # below this a fit is refused outright


# ----------------------------------------------------------------- reading what was pasted
def _num(txt, comma_dec):
    """A number out of a spreadsheet cell, decimal comma included.

    A dot is treated as a thousands separator ONLY when the same cell also has a comma
    ("1.234,5" -> 1234.5). Anything else keeps the dot as a decimal point. Guessing from the
    shape of the number instead cost real data: a dilution series step of 4.125 looks exactly
    like a thousands-separated 4125, and was silently read as such.
    """
    v = (txt or "").strip().strip('"').strip()
    if v == "":
        return None
    if comma_dec and "," in v:
        v = v.replace(".", "").replace(",", ".")
    try:
        f = float(v)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _read(text):
    """Split a paste into cells once: both the fitting and the on-screen grid use this."""
    raw = [l for l in (text or "").replace("\r", "").split("\n") if l.strip()]
    if not raw:
        return None
    sep = "\t" if "\t" in raw[0] else (";" if ";" in raw[0] else ",")
    comma_dec = sep != ","
    cell = lambda c: (c or "").strip().strip('"').strip()
    num = lambda c: _num(c, comma_dec)
    rows = [l.split(sep) for l in raw]
    head_row = (any(cell(c) != "" and num(c) is None for c in rows[0][1:])
                or num(rows[0][0]) is None)
    head = [cell(c) for c in rows[0]] if head_row else None
    body = [r for r in (rows[1:] if head_row else rows) if any(cell(c) != "" for c in r)]
    if not body:
        return None
    return {"head": head, "body": body, "ncol": max(len(r) for r in body),
            "cell": cell, "num": num}


def _col_names(r, columns):
    """Who each value column belongs to.

    With a heading row the headings decide, and repeating a heading marks replicates. With no
    headings at all, columns are far more often replicates of one sample than different
    samples - nobody measures two compounds and labels neither.
    """
    head, ncol = r["head"], r["ncol"]
    mode = columns if columns in ("replicates", "separate") else ("separate" if head else "replicates")
    names = []
    for c in range(1, ncol):
        nm = (head[c] if head and c < len(head) and head[c] else "")
        if mode == "replicates":
            nm = (head[1] if head and len(head) > 1 and head[1] else "") or "Signal"
        names.append(nm or ("Data %d" % c if ncol > 2 else "Signal"))
    return names, mode


def describe_table(text, columns="auto", limit=200):
    """The paste as the tool read it: one header per column saying what it is, then the numbers.

    Shown beside the paste box so a column being taken the wrong way is visible rather than
    something to deduce from a strange curve.
    """
    r = _read(text)
    if not r:
        return None
    names, mode = _col_names(r, columns)
    seen = {}
    head = r["head"]
    # With no heading row the paste has no names of its own, so the grid supplies plain ones:
    # Conc, then Data 1, Data 2... A single box of data is nearly always one sample measured
    # more than once, so those columns are replicates; an overlay is made from the datasets below.
    heads = [{"role": "conc", "label": (head[0] if head and head[0] else "Conc")}]
    for c, nm in enumerate(names, start=1):
        seen[nm] = seen.get(nm, 0) + 1
        label = (head[c] if head and c < len(head) and head[c] else "Data %d" % c)
        heads.append({"role": "value", "label": label, "rep": seen[nm], "reps_of": nm})
    nrep = {nm: n for nm, n in seen.items()}
    for h in heads[1:]:
        h["only_one"] = nrep[h["reps_of"]] == 1
    out = []
    for row in r["body"][:limit]:
        x = r["num"](row[0] if row else None)
        out.append([None if x is None else float(x)]
                   + [r["num"](row[c]) if c < len(row) else None for c in range(1, r["ncol"])])
    return {"headers": heads, "rows": out, "mode": mode,
            "truncated": len(r["body"]) > limit, "total": len(r["body"])}


def parse_table(text, columns="auto"):
    """A paste out of Excel: concentration in column 1, one column per replicate.

    Repeating a column heading marks replicates of the same sample, which is how one paste
    can carry two compounds measured side by side. Decimal commas are accepted, because that
    is what a Dutch Excel writes. A row at concentration 0 is kept as the no-compound
    control: it is used for "% of control" and never fitted, since it cannot sit on a log axis.
    """
    r = _read(text)
    if not r:
        return []
    names, _ = _col_names(r, columns)
    order = list(dict.fromkeys(names))

    buckets = {nm: {} for nm in order}
    for row in r["body"]:
        x = r["num"](row[0] if row else None)
        if x is None:
            continue
        for c in range(1, r["ncol"]):
            y = r["num"](row[c]) if c < len(row) else None
            if y is None:
                continue
            buckets[names[c - 1]].setdefault(x, []).append(y)

    out = []
    for nm in order:
        pts = []
        for x in sorted(buckets[nm]):
            vs = buckets[nm][x]
            mean = float(np.mean(vs))
            sd = float(np.std(vs, ddof=1)) if len(vs) > 1 else 0.0
            pts.append({"x": float(x), "mean": mean, "sd": sd, "n": len(vs), "values": vs})
        if not pts:
            continue
        # Only an exact 0 is the no-compound control. A negative concentration is a typo or a
        # stray cell, and treating it as a control fed it into "% of control".
        out.append({"name": nm,
                    "zero": [p for p in pts if p["x"] == 0],
                    "dropped": [p["x"] for p in pts if p["x"] < 0],
                    "points": [p for p in pts if p["x"] > 0]})
    return out


# ------------------------------------------------------------------------------- the 4PL
def hill(x, ic50, top, bottom, h):
    """Four-parameter logistic. Shared with bli.py so the two tabs cannot disagree."""
    return bottom + (top - bottom) / (1 + (np.asarray(x, dtype=float) / ic50) ** h)


def _model(log_ic, top, bottom, h):
    return lambda x: bottom + (top - bottom) / (1 + (np.asarray(x, float) / 10.0 ** log_ic) ** h)


def fit_4pl(xs, ys, fix_top=None, fix_bottom=None, fix_hill=None):
    """Fit on log10(IC50), which is where the parameter actually behaves linearly.

    The confidence interval is formed on log10(IC50) and then exponentiated, so it comes out
    asymmetric in nM - which is correct for a quantity read off a log axis, and is what makes
    "1.9 to 2.4" rather than a symmetric +/- that would run negative on a weak compound.
    """
    xs = np.asarray(xs, float)
    ys = np.asarray(ys, float)
    if len(xs) < MIN_TO_FIT:
        return None

    hi, lo = float(ys.max()), float(ys.min())
    mid = (hi + lo) / 2.0
    start_ic = float(xs[int(np.argmin(np.abs(ys - mid)))])

    free, p0 = [], []
    for key, val, guess in (("log_ic", None, math.log10(max(start_ic, 1e-12))),
                            ("top", fix_top, hi),
                            ("bottom", fix_bottom, lo),
                            ("hill", fix_hill, 1.0)):
        if val is None:
            free.append(key)
            p0.append(guess)

    fixed = {"top": fix_top, "bottom": fix_bottom, "hill": fix_hill}

    def unpack(p):
        q = dict(fixed)
        for k, v in zip(free, p):
            q[k] = v
        return q

    def f(x, *p):
        q = unpack(p)
        return _model(q["log_ic"], q["top"], q["bottom"], q["hill"])(x)

    try:
        popt, pcov = curve_fit(f, xs, ys, p0=p0, maxfev=40000)
    except Exception:
        return None

    q = unpack(popt)
    pred = f(xs, *popt)
    ss = float(np.sum((ys - pred) ** 2))
    tss = float(np.sum((ys - ys.mean()) ** 2))
    dof = len(xs) - len(free)
    out = {"ic50": float(10.0 ** q["log_ic"]), "log_ic": float(q["log_ic"]),
           "top": float(q["top"]), "bottom": float(q["bottom"]), "hill": float(q["hill"]),
           "n": int(len(xs)), "dof": int(dof),
           # R2 is meaningless when the signal never varies: 1 - 0/0 is not a perfect fit, it is
           # no fit at all. Reporting 1.0000 there made an inactive compound look like the best
           # data in the set.
           "r2": float(1 - ss / tss) if tss > 0 else None,
           "rmse": float(math.sqrt(ss / len(xs))) if len(xs) else 0.0,
           "lo": None, "hi": None}
    if dof > 0 and np.all(np.isfinite(pcov)):
        se = float(np.sqrt(abs(pcov[0][0])))
        if se > 0:
            tc = float(_tdist.ppf(0.975, dof))
            out["lo"] = float(10.0 ** (q["log_ic"] - tc * se))
            out["hi"] = float(10.0 ** (q["log_ic"] + tc * se))
    return out


def analyse(series, st):
    """Fit every series and say what is doubtful about each one."""
    fix_hill = 1.0 if st.get("fix_hill") else None
    fix_bottom = 0.0 if st.get("fix_bottom") else None
    on_means = st.get("on_means", True)
    norm = st.get("norm", "raw")

    for s in series:
        ctrl = (float(np.mean([p["mean"] for p in s["zero"]])) if s["zero"]
                else (max(p["mean"] for p in s["points"]) if s["points"] else None))
        s["control"] = ctrl
        s["control_from"] = "the 0 rows" if s["zero"] else "the highest-signal point"
        if norm == "pct" and ctrl:
            k = 100.0 / ctrl
            for p in s["points"]:
                p["mean"] *= k
                p["sd"] *= k
                p["values"] = [v * k for v in p["values"]]

        s["flags"] = []
        s["fit"] = None
        s["reps"] = []
        if s.get("dropped"):
            s["flags"].append("ignored %d row(s) with a negative concentration (%s)"
                              % (len(s["dropped"]), ", ".join("%g" % v for v in s["dropped"])))
        pts = s["points"]
        if len(pts) < MIN_TO_FIT:
            if pts:
                s["flags"].append("fewer than %d concentrations: no curve fitted" % MIN_TO_FIT)
            continue
        if on_means:
            xs = [p["x"] for p in pts]
            ys = [p["mean"] for p in pts]
        else:
            xs = [p["x"] for p in pts for _ in p["values"]]
            ys = [v for p in pts for v in p["values"]]
        s["fit"] = fit_4pl(xs, ys, fix_bottom=fix_bottom, fix_hill=fix_hill)
        if not s["fit"]:
            s["flags"].append("the fit did not converge")
            continue
        # A 4PL will fit anything. On a compound that does nothing it returns an IC50 at the
        # edge of the range with top == bottom, and used to report R2 = 1.0000 beside it - the
        # most confident-looking output the tab can produce, for a flat line. An inactive
        # compound is a normal result in a screen, so refuse the number rather than dress it up.
        f = s["fit"]
        means = [p["mean"] for p in pts]
        rng = max(means) - min(means)
        span = abs(f["top"] - f["bottom"])
        if rng <= 0:
            s["flags"].append("the signal is the same at every concentration, so there is "
                              "nothing to fit: no IC50")
            s["fit"] = None
        elif f["r2"] is None or f["r2"] < 0.5:
            s["flags"].append("a dose-response curve does not describe this data (R² = %s): "
                              "no IC50" % ("n/a" if f["r2"] is None else "%.2f" % f["r2"]))
            s["fit"] = None
        elif span < 2 * f["rmse"]:
            s["flags"].append("the change across the range is no bigger than the scatter in the "
                              "data: no IC50")
            s["fit"] = None
        if s["fit"]:
            # Which way the curve runs, measured rather than guessed from the Hill sign: a
            # rising curve can come out as top < bottom with a positive Hill, so the sign alone
            # misses it. A rising readout (agonist, binding) has an EC50, not an IC50, and the
            # figure used to label every number "IC50" whichever way it went.
            lo_x, hi_x = min(p["x"] for p in pts), max(p["x"] for p in pts)
            curve = _model(f["log_ic"], f["top"], f["bottom"], f["hill"])
            f["rises"] = bool(curve(hi_x) > curve(lo_x))
            if f["rises"]:
                s["flags"].append("the signal rises with concentration, so this is an EC50 "
                                  "(the midpoint of an increase), not an IC50")
            if not (min(p["x"] for p in pts) <= f["ic50"] <= max(p["x"] for p in pts)):
                s["flags"].append("IC50 is outside the measured range, so it is extrapolated")
            if f["lo"] is None:
                s["flags"].append("no confidence interval: the fit does not pin the IC50 down")

        # One curve per replicate as well. On real data the spread between replicate fits is
        # usually wider than the confidence interval of a single pooled curve, and it is the
        # honest error bar on an IC50 - so both are reported and the user can see the gap.
        if not s["fit"]:
            continue
        nrep = max(len(p["values"]) for p in pts)
        if nrep > 1:
            for i in range(nrep):
                rx = [p["x"] for p in pts if i < len(p["values"])]
                ry = [p["values"][i] for p in pts if i < len(p["values"])]
                if len(rx) >= MIN_TO_FIT:
                    f = fit_4pl(rx, ry, fix_bottom=fix_bottom, fix_hill=fix_hill)
                    if f:
                        s["reps"].append(f["ic50"])
        if len(s["reps"]) > 1:
            spread = max(s["reps"]) / max(min(s["reps"]), 1e-12)
            if spread > 2:
                s["flags"].append("the replicate fits are %.1f\u00d7 apart: treat the IC50 as approximate"
                                  % spread)
    return series


# ------------------------------------------------------------------------------- figures
def _fmt_conc(v):
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1000:
        return "%d" % round(v)
    if a >= 1:
        return ("%g" % round(v, 2))
    if a >= 0.001:
        return ("%g" % float("%.2g" % v))
    return "%g" % v


def fmt_ic(v):
    if v is None or not math.isfinite(v):
        return "n/a"
    if v >= 100:
        return "%.0f" % v
    if v >= 10:
        return "%.1f" % v
    if v >= 1:
        return "%.2f" % v
    return "%g" % float("%.2g" % v)


def _unit(u):
    return UNIT_TXT.get(u, u or "")


def _curve_axes(ax, series, st):
    """Log concentration axis, padded 0.3 of a decade past the data and no further.

    Snapping out to the next whole decade leaves an empty decade at each end, which invites
    the eye to read the fitted plateau as something that was measured there.
    """
    xs = [p["x"] for s in series for p in s["points"]]
    lmin, lmax = math.log10(min(xs)), math.log10(max(xs))
    x0, x1 = lmin - 0.3, lmax + 0.3
    ax.set_xscale("log")
    ax.set_xlim(10 ** x0, 10 ** x1)
    d0, d1 = math.ceil(x0), math.floor(x1)
    subs = [1, 2, 5] if (d1 - d0) < 2 else [1]           # a narrow range needs more than one label
    major = [10.0 ** d * m for d in range(d0 - 1, d1 + 1) for m in subs
             if x0 - 1e-9 <= math.log10(10.0 ** d * m) <= x1 + 1e-9]
    minor = [10.0 ** d * m for d in range(d0 - 1, d1 + 1) for m in range(2, 10)
             if x0 - 1e-9 <= math.log10(10.0 ** d * m) <= x1 + 1e-9 and (10.0 ** d * m) not in major]
    ax.set_xticks(major)
    ax.set_xticklabels([_fmt_conc(v) for v in major])
    ax.set_xticks(minor, minor=True)
    ax.tick_params(axis="x", which="minor", length=1.3, width=0.4)


def _draw_curve(ax, series, st):
    _curve_axes(ax, series, st)
    unit = _unit(st.get("unit"))
    for i, s in enumerate(series):
        col = PALETTE[i % len(PALETTE)]
        xs = [p["x"] for p in s["points"]]
        ys = [p["mean"] for p in s["points"]]
        es = [p["sd"] for p in s["points"]]
        if s.get("fit"):
            # only across the concentrations this series measured - never to the edge of the axis
            gx = np.logspace(math.log10(min(xs)), math.log10(max(xs)), 260)
            f = s["fit"]
            ax.plot(gx, _model(f["log_ic"], f["top"], f["bottom"], f["hill"])(gx),
                    color=col, lw=0.75, zorder=2, label=s["name"])
        ax.errorbar(xs, ys, yerr=es, fmt="o", ms=2.6, mfc=col, mec=col, ecolor=col,
                    elinewidth=0.6, capsize=1.3, capthick=0.6, lw=0, zorder=3,
                    label=None if s.get("fit") else s["name"])
    ax.set_ylim(bottom=0)
    fitted = [s for s in series if s.get("fit")]
    for i, s in enumerate(fitted):
        col = PALETTE[series.index(s) % len(PALETTE)] if len(series) > 1 else "#000000"
        ax.text(0.98, 0.95 - i * 0.085,
                "%s = %s %s" % ("EC50" if s["fit"].get("rises") else "IC50",
                                fmt_ic(s["fit"]["ic50"]), unit),
                transform=ax.transAxes, ha="right", va="top", style="italic", color=col)


def _draw_bars(ax, series, st):
    concs = sorted({p["x"] for s in series for p in s["points"]}, reverse=True)
    n = len(series)
    width = 0.8 / max(n, 1)
    idx = np.arange(len(concs))
    for i, s in enumerate(series):
        by = {p["x"]: p for p in s["points"]}
        vals = [by[c]["mean"] if c in by else 0.0 for c in concs]
        errs = [by[c]["sd"] if c in by else 0.0 for c in concs]
        ax.bar(idx - 0.4 + width * (i + 0.5), vals, width * 0.9, yerr=errs,
               color=PALETTE[i % len(PALETTE)], edgecolor="black", linewidth=0.4,
               error_kw={"elinewidth": 0.6, "capsize": 1.6, "capthick": 0.6}, label=s["name"])
    ax.set_xticks(idx)
    ax.set_xticklabels([_fmt_conc(c) for c in concs])
    ax.set_xlim(-0.6, len(concs) - 0.4)
    ax.set_ylim(bottom=0)


def is_bar(series, st):
    nconc = max([len(s["points"]) for s in series] or [0])
    mode = st.get("plot", "auto")
    return mode == "bar" or (mode == "auto" and nconc < MIN_FOR_CURVE)


def make_figure(series, st, out, name="dose_response", exts=("png",)):
    """One panel, exact size in mm. PNG alone for the preview; PDF/SVG/CSV for the real thing."""
    series = [s for s in series if s["points"]]
    if not series:
        return []
    font = float(st.get("font_pt") or 7)
    style = dict(STYLE)
    style.update({"font.size": font, "legend.fontsize": font - 0.5})
    legend = len(series) > 1
    w_mm, h_mm = st.get("size_mm") or [89.0, 53.0]
    if legend and not st.get("size_mm"):
        # the key goes beside the panel rather than inside it, so the figure gets wider instead
        # of the plot getting smaller. ~0.5 em per character at 7 pt, and capped: past that the
        # names are the problem, not the layout.
        chars = min(max(len(s["name"]) for s in series), 30)
        w_mm += 6 + chars * font * 0.5 / 72 * 25.4
    bar = is_bar(series, st)
    unit = _unit(st.get("unit"))

    with plt.rc_context(style):
        fig = plt.figure(figsize=(w_mm / 25.4, h_mm / 25.4))
        ax = fig.add_subplot(111)
        (_draw_bars if bar else _draw_curve)(ax, series, st)
        ax.set_xlabel("Conc. (%s)" % unit)
        ax.set_ylabel(st.get("ylab") or "Signal")
        if st.get("title"):
            ax.set_title(st["title"], loc="left", fontweight="bold", fontsize=font + 1, pad=3)
        if legend:
            ax.legend(frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1.0),
                      handlelength=1.4, borderaxespad=0)
        fig.tight_layout(pad=0.3)
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        files = []
        for ext in exts:
            fig.savefig(out / ("%s.%s" % (name, ext)), dpi=600 if ext == "png" else None)
            files.append("%s.%s" % (name, ext))
        plt.close(fig)
    st["_size_mm"] = [round(w_mm, 1), round(h_mm, 1)]     # what was actually drawn, key included
    return files


def write_summary(series, st, out, name="dose_response"):
    """The numbers behind the figure: one row per concentration, and the fits underneath."""
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    unit = _unit(st.get("unit"))
    with open(out / ("%s.csv" % name), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["series", "conc", "unit", "mean", "sd", "n", "values"])
        for s in series:
            u = _unit(s.get("unit") or st.get("unit") or "")
            for p in sorted(s["points"], key=lambda q: -q["x"]):
                w.writerow([s["name"], "%g" % p["x"], u, "%.6g" % p["mean"], "%.6g" % p["sd"],
                            p["n"], " ".join("%.6g" % v for v in p["values"])])
            for p in s["zero"]:
                w.writerow([s["name"], "0 (control)", u, "%.6g" % p["mean"], "%.6g" % p["sd"],
                            p["n"], " ".join("%.6g" % v for v in p["values"])])
        w.writerow([])
        w.writerow(["series", "which", "value", "unit", "CI_low", "CI_high",
                    "hill", "top", "bottom", "r2", "n", "replicate_values", "notes"])
        for s in series:
            f = s.get("fit")
            u = _unit(s.get("unit") or st.get("unit") or "")
            w.writerow([s["name"], ("EC50" if f and f.get("rises") else "IC50") if f else ""] + ([
                "%.6g" % f["ic50"], u,
                "%.6g" % f["lo"] if f["lo"] else "",
                "%.6g" % f["hi"] if f["hi"] else "",
                "%.4g" % f["hill"], "%.6g" % f["top"], "%.6g" % f["bottom"],
                ("%.5f" % f["r2"]) if f["r2"] is not None else "", f["n"],
                " ".join("%.4g" % v for v in s["reps"])] if f else [""] * 10)
                + ["; ".join(s["flags"])])
    return ["%s.csv" % name]


def make_grid(panels, st, out, name="dose_response_grid", exts=("png",), ncols=2):
    """Several datasets as separate panels of one figure, lettered a, b, c...

    The overlay answers "are these the same?"; a grid answers "here is each of them", which is
    what a figure panel in a paper usually needs. Each panel keeps its own unit and y label, so
    unlike the overlay a nM curve and a uM curve can sit in one figure honestly.
    """
    panels = [p for p in panels if any(s["points"] for s in p["series"])]
    if not panels:
        return []
    font = float(st.get("font_pt") or 7)
    style = dict(STYLE)
    style.update({"font.size": font, "legend.fontsize": font - 0.5})
    n = len(panels)
    ncols = max(1, min(int(ncols or 2), n))
    nrows = int(math.ceil(n / ncols))
    pw, ph = st.get("panel_mm") or [89.0, 53.0]
    with plt.rc_context(style):
        fig, axs = plt.subplots(nrows, ncols, figsize=(pw * ncols / 25.4, ph * nrows / 25.4),
                                squeeze=False)
        for k, ax in enumerate(axs.flat):
            if k >= n:
                ax.set_visible(False)
                continue
            p = panels[k]
            pst = dict(st)
            pst["unit"] = p.get("unit") or st.get("unit")
            (_draw_bars if is_bar(p["series"], st) else _draw_curve)(ax, p["series"], pst)
            ax.set_xlabel("Conc. (%s)" % _unit(pst["unit"]))
            ax.set_ylabel(p.get("ylab") or st.get("ylab") or "Signal")
            # the letter sits out in the margin, as a journal sets it, so it never runs into
            # the panel's own title
            ax.text(-0.17, 1.04, chr(ord("a") + k), transform=ax.transAxes,
                    fontweight="bold", fontsize=font + 1, va="bottom", ha="left")
            if p.get("title"):
                ax.set_title(p["title"], loc="left", fontsize=font, pad=3)
            if len(p["series"]) > 1:
                # make room first: a key dropped into a full panel lands on the tallest bar
                lo, hi = ax.get_ylim()
                ax.set_ylim(lo, hi * 1.3)
                ax.legend(frameon=False, fontsize=font - 0.5, handlelength=1.4,
                          loc="upper right", borderaxespad=0.2)
        fig.tight_layout(pad=0.4)
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        files = []
        for ext in exts:
            fig.savefig(out / ("%s.%s" % (name, ext)), dpi=600 if ext == "png" else None)
            files.append("%s.%s" % (name, ext))
        plt.close(fig)
    st["_size_mm"] = [round(pw * ncols, 1), round(ph * nrows, 1)]
    return files
