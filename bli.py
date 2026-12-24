#!/usr/bin/env python3
"""
bli.py - biolayer interferometry (Sartorius Octet) for the Lab Toolkit.

Reads Octet experiment folders directly (one .frd per sensor, written by Octet BLI
Discovery), no export from the Octet software needed. Three modes:

  kinetics     a concentration series of one analyte on one kind of loaded tip
               -> processing, global 1:1 fit and a stepwise fit side by side, diagnostics
  screen       one concentration, many different things on the tips
               -> per-sensor 1:1 fit, ranking by response and koff (KD only as an estimate)
  competition  protein binding to the tip with inhibitor in the well, no dissociation
               -> % binding per inhibitor concentration, bar plot, IC50 curve, optional Ki

Everything the processing does is a visible option and is written into the method note.
Nothing is smoothed unless asked. A sensor the user excludes is not fitted and, by
default, not plotted.

The .frd format: XML. Every <Step> has CommonData (well, sample ID, well type, molar
concentration) and the time (AssayXData, s) and response (AssayYData, nm) as base64
little-endian float32 arrays.

Needs numpy, scipy, matplotlib.
"""
import base64
import csv
import math
import os
import re
import xml.etree.ElementTree as ET

import numpy as np
from scipy.optimize import least_squares, curve_fit

VERSION = "1.0"

ROLES_KIN = ("sample", "reftip", "buffer", "nonbinder", "exclude")
ROLES_COMP = ("protein", "mix", "inhref", "zero", "exclude")
ROLE_LABEL = {"sample": "Sample", "reftip": "Reference tip", "buffer": "Buffer-only (loaded)",
              "nonbinder": "Known non-binder", "exclude": "Exclude", "protein": "Protein alone",
              "mix": "Protein + inhibitor", "inhref": "Inhibitor-only reference", "zero": "Buffer (0 %)"}
BLANK_WORDS = ("blanc", "blank", "buffer", "ref", "reference", "kb", "empty", "none")


# ============================================================================ reading
def _arr(el):
    if el is None or not (el.text or "").strip():
        return np.zeros(0)
    return np.frombuffer(base64.b64decode(el.text), "<f4").astype(float)


def read_frd(path):
    root = ET.parse(path).getroot()
    info = root.find("ExperimentInfo")
    s = {"file": os.path.basename(path), "path": path,
         "experiment": (info.get("Name") if info is not None else "") or "",
         "sensor": info.findtext("SensorName") if info is not None else "?",
         "sensor_type": info.findtext("SensorType") if info is not None else "",
         "start": info.findtext("StartDateTime") if info is not None else "",
         "software": info.findtext("WritingSW") if info is not None else "",
         "instrument": info.findtext("InstrumentType") if info is not None else "",
         "steps": []}
    for st in root.iter("Step"):
        c = st.find("CommonData")
        molar = float((c.findtext("MolarConcentration") if c is not None else None) or -1)
        unit = ((c.findtext("MolarConcUnits") if c is not None else "") or "nM").strip().lower().replace("μ", "µ")
        molar = molar * {"pm": 1e-3, "nm": 1.0, "µm": 1e3, "um": 1e3, "mm": 1e6, "m": 1e9}.get(unit, 1.0) if molar > 0 else molar
        t, y = _arr(st.find("AssayXData")), _arr(st.find("AssayYData"))
        n = min(len(t), len(y))
        s["steps"].append({
            "type": (st.findtext("StepType") or "").upper(),
            "name": st.findtext("StepName") or "",
            "well": f'{c.findtext("SampleRow") or ""}{c.findtext("SampleLocation") or ""}' if c is not None else "",
            "well_type": (c.findtext("WellType") or "").upper() if c is not None else "",
            "sample_id": (c.findtext("SampleID") or "").strip() if c is not None else "",
            "conc_nM": molar if molar > 0 else None,
            "start_ms": float((c.findtext("StartTime") if c is not None else None) or 0),
            "t": t[:n], "y": y[:n]})
    return s


def step(s, kind, which=-1):
    a = [x for x in s["steps"] if x["type"] == kind]
    return a[which] if a else None


def pre_assoc_baseline(s):
    a = step(s, "ASSOC")
    if a is None:
        return None
    b = [x for x in s["steps"] if x["type"] == "BASELINE" and len(x["t"]) and x["t"][-1] <= a["t"][0] + 1e-6]
    return b[-1] if b else None


def find_experiments(root):
    """Every folder under root that holds .frd files is one experiment."""
    out = {}
    for d, _sub, files in os.walk(root):
        if any(f.lower().endswith(".frd") for f in files):
            out[d] = sorted(f for f in files if f.lower().endswith(".frd"))
    return out


# ============================================================================ helpers
_CONC = re.compile(r"(\d+(?:[.,]\d+)?)\s*(pm|nm|um|µm|μm|mm)(?![a-z])", re.I)
_SCALE = {"pm": 1e-3, "nm": 1.0, "um": 1e3, "µm": 1e3, "μm": 1e3, "mm": 1e6}


def conc_from_text(txt):
    m = _CONC.search(txt or "")
    if not m:
        return None
    return float(m.group(1).replace(",", ".")) * _SCALE[m.group(2).lower()]


def is_blank(txt):
    t = (txt or "").strip().lower()
    return t == "" or t in BLANK_WORDS


def fmt_conc(nM):
    if nM is None:
        return "?"
    if nM >= 1e6:
        return f"{nM / 1e6:.3g} mM"
    if nM >= 1000:
        return f"{nM / 1000:.3g} µM"
    if nM < 1:
        return f"{nM * 1000:.3g} pM"
    return f"{nM:.3g} nM"


def sci(v, mathtext=True):
    """7.4e3 -> '7.4 × 10³' (mathtext for figures, plain for text)."""
    if v is None or not np.isfinite(v) or v == 0:
        return "–"
    e = int(math.floor(math.log10(abs(v))))
    m = v / 10 ** e
    if -2 <= e <= 2:
        return f"{v:.3g}"
    return f"{m:.2g} × 10$^{{{e}}}$" if mathtext else f"{m:.2g}e{e}"


def noise(y):
    y = np.asarray(y)
    return float(np.std(np.diff(y)) / math.sqrt(2)) if len(y) > 3 else 0.0


# ============================================================================ scan
def scan(root, say=print):
    """Read every experiment under root. Returns experiments with sensors and guessed roles."""
    exps = []
    for folder, files in sorted(find_experiments(root).items()):
        sensors = []
        for f in files:
            try:
                sensors.append(read_frd(os.path.join(folder, f)))
            except Exception as e:                      # one broken file must not sink the folder
                say(f"! {os.path.basename(folder)}/{f}: {e}")
        if not sensors:
            continue
        name = os.path.basename(folder.rstrip("/\\"))
        starts = sorted({s["steps"][0]["start_ms"] for s in sensors if s["steps"]})
        rows = []
        for s in sensors:
            ld, a, d = step(s, "LOADING"), step(s, "ASSOC"), step(s, "DISASSOC")
            b0 = s["steps"][0] if s["steps"] else None
            b2 = pre_assoc_baseline(s)
            loading = None
            if ld is not None and b0 is not None and b2 is not None and len(b0["y"]) and len(b2["y"]):
                loading = float(b2["y"][-25:].mean() - b0["y"][-25:].mean())
            load_step = (float(ld["y"][:3].mean() - b0["y"][-5:].mean())
                         if ld is not None and b0 is not None and len(ld["y"]) and len(b0["y"]) else None)
            analyte = a["sample_id"] if a else ""
            conc = (a["conc_nM"] if a and a["conc_nM"] else conc_from_text(analyte)) if a else None
            rows.append({
                "id": f"{name}/{s['file']}", "file": s["file"], "sensor": s["sensor"],
                "run": (starts.index(s["steps"][0]["start_ms"]) + 1) if s["steps"] else 1,
                "on_tip": (ld["sample_id"] if ld else "") or ("(nothing)" if ld is None else ""),
                "loading_type": ld["well_type"] if ld else "",
                "loading_nm": None if loading is None else round(loading, 3),
                "loading_step": None if load_step is None else round(load_step, 3),
                "analyte": analyte, "assoc_type": a["well_type"] if a else "", "assoc_well": a["well"] if a else "",
                "dissoc_well": d["well"] if d else "", "has_dissoc": d is not None and len(d["t"]) > 0,
                "conc_nM": conc, "use": True,
                "rise": float(a["y"][-10:].mean() - a["y"][:3].mean()) if a and len(a["y"]) > 12 else None,
                "steps": [{"type": x["type"], "t0": float(x["t"][0]) if len(x["t"]) else 0.0,
                           "t1": float(x["t"][-1]) if len(x["t"]) else 0.0} for x in s["steps"]]})
        mode = guess_mode(rows)
        guess_roles(rows, mode)
        an = {}
        for r in rows:
            if r["role"] == "sample":
                an.setdefault(r["analyte"], []).append(r["rise"] or 0)
        analytes = sorted(an, key=lambda k: -float(np.mean(an[k])))
        exps.append({"name": name, "folder": folder, "date": (sensors[0]["start"] or "")[:10],
                     "software": sensors[0]["software"], "instrument": sensors[0]["instrument"],
                     "runs": len(starts), "mode": mode, "sensors": rows, "include": True,
                     "analytes": analytes, "analyte": analytes[0] if analytes else None})
        say(f"{name}: {len(rows)} sensor(s) in {len(starts)} run(s), looks like {mode}")
    return exps


def guess_mode(rows):
    if rows and not any(r["has_dissoc"] for r in rows):
        return "competition"
    if any("+" in (r["analyte"] or "") for r in rows):
        return "competition"
    loaded = [r for r in rows if (r["loading_nm"] or 0) > 0.05 and not is_blank(r["analyte"])]
    tips = {r["on_tip"] for r in loaded}
    concs = {r["conc_nM"] for r in loaded}
    if len(tips) > 2 and len(concs) <= 1:
        return "screen"
    return "kinetics"


def _inhibitor(txt):
    """'WDR5+B1S_20uM' -> ('B1S', 20000.0); 'B1S_20uM' -> ('B1S', 20000.0)."""
    part = (txt or "").split("+")[-1]
    c = conc_from_text(part)
    nm = re.sub(_CONC, "", part).strip(" _-") or part.strip()
    return nm, c


def guess_roles(rows, mode):
    for r in rows:
        bare_tip = (r["loading_nm"] is not None and r["loading_nm"] < 0.05) or \
                   r["loading_type"] == "REFERENCE" or \
                   (r["on_tip"].strip() != "" and is_blank(r["on_tip"]) and (r["loading_nm"] or 0) < 0.1)
        if mode == "competition":
            r["inhibitor"], r["inh_nM"] = None, None
            if bare_tip:
                r["role"] = "exclude"
            elif "+" in (r["analyte"] or ""):
                r["role"] = "mix"
                r["inhibitor"], r["inh_nM"] = _inhibitor(r["analyte"])
            elif is_blank(r["analyte"]):
                r["role"] = "zero"
            elif conc_from_text(r["analyte"]) is not None:
                r["role"] = "inhref"
                r["inhibitor"], r["inh_nM"] = _inhibitor(r["analyte"])
            else:
                r["role"] = "protein"
        else:
            if bare_tip:
                r["role"] = "reftip"
            elif r["assoc_type"] == "BUFFER" or (r["analyte"].strip() and is_blank(r["analyte"])):
                r["role"] = "buffer"
            else:
                r["role"] = "sample"


# ============================================================================ processing
def _settle(b, t_assoc0):
    """Exponential settling fitted to the last 40 s of the baseline before association.
    Returns corr(t) for t relative to association start, or None if it can't be judged."""
    t, y = b["t"], b["y"]
    m = t >= t[-1] - 40
    if m.sum() < 20:
        return None, "baseline too short to judge drift"
    tb, yb = t[m] - t[-1], y[m]
    f = lambda tt, a, A, tau: a - A * np.exp(-tt / tau)
    try:
        p, _ = curve_fit(f, tb, yb, p0=[yb[-1], 0.01, 30], bounds=([-50, -50, 2], [50, 50, 2000]), maxfev=20000)
    except Exception:
        return None, "settling curve did not fit"
    off = t_assoc0 - t[-1]
    return (lambda tt: f(tt + off, *p) - f(off, *p)), None


def process(s, opts):
    """One sensor -> association / dissociation curves (t from association start) + QC."""
    a, d, b = step(s, "ASSOC"), step(s, "DISASSOC"), pre_assoc_baseline(s)
    if a is None or not len(a["t"]):
        return None
    t0 = a["t"][0]
    yb_end = float(b["y"][-25:].mean()) if b is not None and len(b["y"]) else float(a["y"][:3].mean())
    y0 = float(a["y"][:3].mean()) if opts.get("zero") == "assoc" else yb_end
    ta, ya = a["t"] - t0, a["y"] - y0
    td = yd = None
    if d is not None and len(d["t"]):
        td, yd = d["t"] - t0, d["y"] - y0
        if opts.get("align", True):
            yd = yd - (yd[:3].mean() - ya[-3:].mean())
    qc = {"bl_slope": None, "step_in": float(a["y"][:3].mean() - yb_end), "jump_out": None, "noise": noise(a["y"][-200:])}
    if b is not None and len(b["t"]) > 10:
        mm = b["t"] >= b["t"][-1] - 30
        qc["bl_slope"] = float(np.polyfit(b["t"][mm], b["y"][mm], 1)[0] * 60)
    if d is not None and len(d["t"]):
        tt = d["t"] - d["t"][0]
        first = d["y"][tt <= 60] if (tt <= 60).any() else d["y"][:10]
        dev = first - a["y"][-3:].mean()
        qc["jump_out"] = float(dev[np.argmax(np.abs(dev))])
    note = None
    if opts.get("drift") == "settle" and b is not None:
        corr, note = _settle(b, t0)
        if corr is not None:
            ya = ya - corr(ta)
            if td is not None:
                yd = yd - corr(td)
    return {"ta": ta, "ya": ya, "td": td, "yd": yd, "qc": qc, "note": note}


def _interp(t, ref_t, ref_y):
    return np.interp(t, ref_t, ref_y) if ref_t is not None and len(ref_t) else 0 * t


def _ref_curve(group, target_row, by_well=True):
    """Pick the reference curve for one sample: same association well, else same concentration,
    else the mean of all. group = list of (row, curve)."""
    if not group:
        return None
    if by_well:
        same = [c for r, c in group if r["assoc_well"] and r["assoc_well"] == target_row["assoc_well"]]
        if same:
            return same[0]
    same = [c for r, c in group if r["conc_nM"] and r["conc_nM"] == target_row["conc_nM"]]
    if same:
        return same[0]
    t = group[0][1]["ta"]
    ya = np.mean([np.interp(t, c["ta"], c["ya"]) for _, c in group], axis=0)
    out = {"ta": t, "ya": ya, "td": None, "yd": None}
    tds = [c for _, c in group if c["td"] is not None]
    if tds:
        out["td"] = tds[0]["td"]
        out["yd"] = np.mean([np.interp(out["td"], c["td"], c["yd"]) for c in tds], axis=0)
    return out


def subtract(c, ref):
    if ref is None:
        return c
    out = dict(c)
    out["ya"] = c["ya"] - _interp(c["ta"], ref["ta"], ref["ya"])
    if c["td"] is not None and ref.get("td") is not None:
        out["yd"] = c["yd"] - _interp(c["td"], ref["td"], ref["yd"])
    return out


def build_set(exp_data, rows, opts, reference=None, analyte=None):
    """Processed, reference-subtracted curves of the samples in one experiment.
    exp_data: {file: sensor dict}. rows: sensor rows of this experiment (with roles)."""
    reference = reference if reference is not None else opts.get("reference", "none")
    curves = {}
    for r in rows:
        c = process(exp_data[r["file"]], opts)
        if c is not None:
            curves[r["file"]] = c
    grp = lambda role: [(r, curves[r["file"]]) for r in rows if r["role"] == role and r["file"] in curves]
    reftips, buffers, nonb = grp("reftip"), grp("buffer"), grp("nonbinder")
    out = []
    for r in rows:
        if r["role"] != "sample" or r["file"] not in curves:
            continue
        if analyte and r["analyte"] != analyte:
            continue
        c = curves[r["file"]]
        if reference in ("reftip", "double"):
            c = subtract(c, _ref_curve(reftips, r))
        if reference in ("buffer", "double"):
            c = subtract(c, _ref_curve(buffers, r, by_well=False))
        if reference == "nonbinder":
            c = subtract(c, _ref_curve(nonb, r, by_well=False))
        out.append({"row": r, **c})
    return out, curves


# ============================================================================ models
def m11(kon, koff, rmax, C, ta, td):
    kobs = kon * C + koff
    req = rmax * kon * C / kobs if kobs > 0 else 0.0
    ra = req * (1 - np.exp(-kobs * ta))
    rd = None
    if td is not None:
        r_end = req * (1 - np.exp(-kobs * ta[-1]))
        rd = r_end * np.exp(-koff * (td - td[0]))
    return ra, rd


def _windows(d, win):
    a0, a1, d0, d1 = win
    ma = (d["ta"] >= a0) & (d["ta"] <= a1)
    md = None
    if d["td"] is not None:
        tt = d["td"] - d["td"][0]
        md = (tt >= d0) & (tt <= d1)
    return ma, md


# ---------------------------------------------------------------- model comparison
import blimodels as BM          # noqa: E402  (kept here: optional, heavier deps)
import figstyle as FS           # noqa: E402


def _decimate(data, per_phase=400):
    """Thin each curve before model comparison.

    Octet samples at 5 Hz, but neighbouring points are not independent - the
    signal is far smoother than the sampling rate.  AICc assumes independent
    residuals, so feeding it 5 Hz data inflates n and exaggerates every AICc
    gap.  Thinning to roughly the timescale the signal actually varies on keeps
    the ranking and stops the margins being fiction.  It also keeps the ODE
    models fast enough to run on every analysis.
    """
    out = []
    for d in data:
        nd = dict(d)
        for ph, yk in (("ta", "ya"), ("td", "yd")):
            t = d.get(ph)
            if t is None or len(t) <= per_phase:
                continue
            idx = np.linspace(0, len(t) - 1, per_phase).round().astype(int)
            nd[ph], nd[yk] = t[idx], d[yk][idx]
        out.append(nd)
    return out


def fig_model(f, out_base, title, width="single"):
    """Declared-model fit with its residual strip, in the house style."""
    plt = FS.plt()
    from matplotlib.gridspec import GridSpec
    fig = plt.figure(figsize=FS.size(width, 62))
    gs = GridSpec(2, 1, height_ratios=[2.5, 1], hspace=0.14,
                  left=0.145, right=0.965, top=0.90, bottom=0.135)
    ax, axr = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    concs = sorted({d["row"]["conc_nM"] for d in f["data"]})
    col = colours(concs)
    for d, (ra, rd) in zip(f["data"], f["fits"]):
        c = col[d["row"]["conc_nM"]]
        if rd is None:
            t, y, m = d["ta"], d["ya"], ra
        else:
            t = np.concatenate([d["ta"], d["td"]])
            y = np.concatenate([d["ya"], d["yd"]])
            m = np.concatenate([ra, rd])
        ax.plot(t, y, lw=0, marker=".", ms=0.7, color=c, alpha=.55, rasterized=True)
        ax.plot(t, m, lw=0.9, color=FS.INK)
        axr.plot(t, (y - m) * 1000, lw=0.35, color=c, rasterized=True)
    axr.axhline(0, lw=0.5, color=FS.INK, zorder=0)
    ax.tick_params(labelbottom=False)
    lim = max(abs(np.array(axr.get_ylim())))
    axr.set_ylim(-lim, lim)
    # hold both panels to the data range: the default pads it and the last tick
    # label then falls off the fixed-width canvas
    t_hi = max(float(d["td"][-1]) if d["td"] is not None else float(d["ta"][-1])
               for d in f["data"])
    t_lo = min(float(d["ta"][0]) for d in f["data"])
    for a in (ax, axr):
        a.set_xlim(t_lo, t_hi)
    ax.set_ylabel("Response (nm)")
    axr.set_ylabel("Resid. (pm)")
    axr.set_xlabel("Time (s)")
    # RMSE rides in the title: anywhere inside the axes it eventually sits on a curve
    ax.set_title(f"{title}  \u00b7  RMSE {f['rmse'] * 1000:.1f} pm", loc="left", pad=3)
    return FS.save(fig, out_base)


def run_models(data, opts, out_dir, title=""):
    """Fit the declared model and the alternatives; compare and interpret.

    The declared construct decides what is reported.  The alternatives are
    fitted only so the tab can say whether the declaration held - never to
    replace it.
    """
    declared = opts.get("construct") or "unknown"
    transport = bool(opts.get("transport"))
    rshared = opts.get("rmax", "shared") == "shared"
    win = _win(opts)
    thin = _decimate(data)

    base = BM.fit(thin, "m11", rmax_shared=rshared, win=win)
    if base is None:
        return {"ok": False, "error": "no model converged"}
    fits = {"m11": base}
    for m in ("mtl", "biv", "het", "biv_mtl"):
        fits[m] = BM.fit(thin, m, rmax_shared=rshared, win=win, seed=base)

    rows = BM.compare(list(fits.values()))
    loadings = [d["row"].get("loading_nm") for d in data]
    rep = BM.interpret(declared, rows, loadings=loadings)
    out = {"ok": True, "declared": declared, "transport": transport,
           "rows": rows, "report": rep, "n_points": base["n_points"],
           "expected": BM.expected_model(declared, transport)}

    show = out["expected"] or (rows[0]["model"] if rows else None)
    f = fits.get(show)
    if f:
        out["reported"] = {"model": show, "label": BM.LABEL[show],
                           "par": f["par"], "rmax": f["rmax"], "rmse": f["rmse"],
                           "KD_nM": f["KD_nM"], "kd_quotable": f["kd_quotable"]}
        out["figure"] = fig_model(f, os.path.join(out_dir, "model_fit"),
                                  f"{title} \u2014 {BM.LABEL[show]}" if title else BM.LABEL[show])
    best = rows[0]["model"] if rows else None
    if best and best != show and fits.get(best):
        out["figure_best"] = fig_model(fits[best], os.path.join(out_dir, "model_best"),
                                       f"{BM.LABEL[best]} (best fit)")
    return out


def fit_global(data, rmax_shared=True, drift="none", win=(0, 1e9, 0, 1e9)):
    """Global 1:1: kon, koff shared; Rmax shared or per sensor; optional linear drift shared."""
    data = [d for d in data if d["row"].get("conc_nM")]
    if not data:
        return None
    n = len(data)
    nr = 1 if rmax_shared else n
    masks = [_windows(d, win) for d in data]

    def unpack(p):
        kon, koff = math.exp(p[0]), math.exp(p[1])
        rm = np.exp(p[2:2 + nr])
        rm = np.repeat(rm, n) if nr == 1 else rm
        k = p[2 + nr] if drift == "linear" else 0.0
        return kon, koff, rm, k

    def model_all(p):
        kon, koff, rm, k = unpack(p)
        out = []
        for d, r in zip(data, rm):
            ra, rd = m11(kon, koff, r, d["row"]["conc_nM"] * 1e-9, d["ta"], d["td"])
            out.append((ra + k * d["ta"], None if rd is None else rd + k * d["td"]))
        return out

    def res(p):
        o = []
        for (ra, rd), d, (ma, md) in zip(model_all(p), data, masks):
            o.append((ra - d["ya"])[ma])
            if rd is not None:
                o.append((rd - d["yd"])[md])
        return np.concatenate(o)

    ymax = max(float(np.max(d["ya"])) for d in data)
    lb = [math.log(10), math.log(1e-6)] + [math.log(1e-4)] * nr + ([-1e-3] if drift == "linear" else [])
    ub = [math.log(1e8), math.log(1.0)] + [math.log(50)] * nr + ([1e-3] if drift == "linear" else [])
    best = None
    for kon0 in (1e3, 1e4, 1e5, 1e6):
        for koff0 in (1e-4, 1e-3, 1e-2):
            p0 = [math.log(kon0), math.log(koff0)] + [math.log(max(ymax, 1e-3) * 1.2)] * nr + ([0.0] if drift == "linear" else [])
            p0 = np.clip(p0, np.array(lb) + 1e-9, np.array(ub) - 1e-9)
            try:
                r = least_squares(res, p0, bounds=(lb, ub), max_nfev=2000)
            except Exception:
                continue
            if best is None or r.cost < best.cost:
                best = r
    if best is None:
        return None
    kon, koff, rm, k = unpack(best.x)
    resid = best.fun
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    try:
        cov = np.linalg.pinv(best.jac.T @ best.jac) * rmse ** 2
        rel = np.sqrt(np.abs(np.diag(cov)))
    except Exception:
        rel = np.full(len(best.x), np.nan)
    fits = model_all(best.x)
    return {"kon": kon, "koff": koff, "KD_nM": koff / kon * 1e9, "rmax": [float(x) for x in rm],
            "drift_nm_min": k * 60, "rmse": rmse, "kon_rel": float(rel[0]), "koff_rel": float(rel[1]),
            "fits": fits, "data": data, "masks": masks, "drift": drift, "rmax_shared": rmax_shared}


def _mw_ratio(opts):
    """Construct MW / ligand MW x sites per ligand, or None when the masses are not given."""
    try:
        a, l = float(opts.get("mw_analyte_kda") or 0), float(opts.get("mw_ligand_kda") or 0)
        n = float(opts.get("sites") or 1)
    except (TypeError, ValueError):
        return None
    return a / l * n if a > 0 and l > 0 and n > 0 else None


def rmax_check(rows_rmax, opts):
    """Fitted Rmax against the Rmax the loading allows: loading x MW_analyte / MW_ligand x sites.
    rows_rmax: list of (sensor, conc_nM, loading_nm, fitted_rmax_nm)."""
    ratio = _mw_ratio(opts)
    if ratio is None:
        return None
    out = []
    for sensor, conc, load, rm in rows_rmax:
        th = load * ratio if load and load > 0 else None
        out.append({"sensor": sensor, "conc_nM": conc, "loading_nm": load, "rmax_theor_nm": th,
                    "rmax_fit_nm": rm, "pct_usable": (100.0 * rm / th) if (th and rm is not None) else None})
    return {"ratio": ratio, "mw_analyte_kda": float(opts["mw_analyte_kda"]), "mw_ligand_kda": float(opts["mw_ligand_kda"]),
            "sites": float(opts.get("sites") or 1), "rows": out}


def _tau(k):
    """Lifetime of a single exponential: tau = 1/k (s)."""
    return 1.0 / k if k else None


def _thalf(k):
    """Half-life: ln2/k (s)."""
    return math.log(2) / k if k else None


def fit_stepwise(data, drift_k=0.0, win=(0, 1e9, 0, 1e9)):
    """koff from each dissociation alone, kobs from each association alone, kon per curve and
    from the slope of kobs vs concentration."""
    per = []
    for d in data:
        C = d["row"].get("conc_nM")
        ma, md = _windows(d, win)
        ta, ya = d["ta"][ma], (d["ya"] - drift_k * d["ta"])[ma]
        e = {"id": d["row"]["id"], "conc_nM": C, "koff": None, "kobs": None, "kon": None, "decay": None}
        if d["td"] is not None and md is not None and md.sum() > 10:
            tt = (d["td"] - d["td"][0])[md]
            yy = (d["yd"] - drift_k * d["td"])[md]
            try:
                p, _ = curve_fit(lambda t, R, k: R * np.exp(-k * t), tt - tt[0], yy, p0=[max(yy[0], 1e-3), 1e-3],
                                 bounds=([-10, 1e-7], [10, 1]), maxfev=20000)
                e["koff"] = float(p[1])
            except Exception:
                pass
            if abs(yy[:10].mean()) > 1e-6:
                e["decay"] = float(1 - yy[-10:].mean() / yy[:10].mean())
        if len(ta) > 10:
            try:
                p, _ = curve_fit(lambda t, R, k: R * (1 - np.exp(-k * t)), ta, ya, p0=[max(ya.max(), 1e-3), 0.01],
                                 bounds=([-10, 1e-6], [20, 10]), maxfev=20000)
                e["kobs"] = float(p[1])
            except Exception:
                pass
        rise = float(ya[-10:].mean()) if len(ya) > 10 else 0.0
        if e["kobs"] is not None and (rise < 5 * noise(ya) or (e["koff"] and e["kobs"] < 0.5 * e["koff"])):
            e["unreliable"] = True
        if e["kobs"] and e["koff"] and C and not e.get("unreliable"):
            e["kon"] = (e["kobs"] - e["koff"]) / (C * 1e-9)
        per.append(e)
    koffs = [e["koff"] for e in per if e["koff"]]
    pts = [(e["conc_nM"] * 1e-9, e["kobs"]) for e in per if e["kobs"] and e["conc_nM"] and not e.get("unreliable")]
    out = {"per": per, "koff": float(np.mean(koffs)) if koffs else None, "kon": None, "intercept": None, "KD_nM": None}
    if len({p[0] for p in pts}) >= 2:
        A = np.polyfit([p[0] for p in pts], [p[1] for p in pts], 1)
        out["kon"], out["intercept"] = float(A[0]), float(A[1])
        if out["koff"] and out["kon"] > 0:
            out["KD_nM"] = out["koff"] / out["kon"] * 1e9
    return out


def fit_local(d, win=(0, 1e9, 0, 1e9)):
    """One sensor, one concentration (screen mode)."""
    sub = fit_global([d], rmax_shared=True, drift="none", win=win)
    return sub


# ============================================================================ flags
def kinetic_flags(g, st, data, noise_lvl):
    fl = []
    if g is None:
        return ["no fit"]
    if st["koff"] and g["koff"] and abs(st["koff"] - g["koff"]) / g["koff"] > 0.3:
        fl.append(f"koff differs between stepwise ({st['koff']:.2g}) and global ({g['koff']:.2g})")
    kons = [e["kon"] for e in st["per"] if e["kon"] and e["kon"] > 0]
    if len(kons) >= 2 and max(kons) / min(kons) > 2:
        fl.append(f"kon depends on concentration ({min(kons):.1e} → {max(kons):.1e})")
    if st["intercept"] is not None and st["koff"] and (st["intercept"] < 0 or abs(st["intercept"] - st["koff"]) > 2 * st["koff"]):
        fl.append(f"kobs-vs-concentration intercept {st['intercept']:.2g} ≠ koff {st['koff']:.2g}")
    decays = [e["decay"] for e in st["per"] if e["decay"] is not None]
    if decays and max(decays) < 0.05:
        fl.append("less than 5 % dissociated: koff is an upper limit")
    if noise_lvl and g["rmse"] > 3 * noise_lvl:
        fl.append(f"systematic misfit (rmse {g['rmse'] * 1000:.0f} pm vs noise {noise_lvl * 1000:.0f} pm)")
    if not g["rmax_shared"] and len(g["rmax"]) > 1 and max(g["rmax"]) > 1.5 * min(g["rmax"]):
        fl.append("Rmax per sensor varies more than 1.5× — check whether loading really differed")
    ymax = max(float(np.max(d["ya"])) for d in data) if data else 0
    if g["rmax"] and max(g["rmax"]) > 1.5 * ymax and ymax > 0:
        fl.append("Rmax extrapolated well beyond the highest signal")
    return fl


def qc_rows(data_all, rows, curves):
    out = []
    for r in rows:
        c = curves.get(r["file"])
        if c is None:
            continue
        q = c["qc"]
        sig = float(c["ya"][-10:].mean())
        art = max(abs(q["step_in"] or 0), abs(q["jump_out"] or 0), 3 * (q["noise"] or 0))
        flags = []
        if r.get("loading_step") is not None and abs(r["loading_step"]) > 0.1:
            flags.append("large step into loading well (buffer mismatch hides loading)")
        if q["bl_slope"] is not None and abs(q["bl_slope"]) > 0.01:
            flags.append("baseline still drifting")
        if r["role"] == "sample" and art > 0 and sig / art < 2:
            flags.append("signal ≈ artefacts" if sig / art > 0.5 else "no usable signal")
        if c.get("note"):
            flags.append(c["note"])
        out.append({"id": r["id"], "sensor": r["sensor"], "role": r["role"], "conc_nM": r["conc_nM"],
                     "loading_nm": r["loading_nm"], "bl_slope": q["bl_slope"], "step_in": q["step_in"],
                     "jump_out": q["jump_out"], "signal": sig, "ratio": (sig / art if art > 0 else None),
                     "flags": flags})
    return out


# ============================================================================ figures
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3dd"
FLAG = "#a34a06"
PRESETS = {"Blues": None, "Okabe-Ito": ["#0072b2", "#d55e00", "#009e73", "#cc79a7", "#e69f00", "#56b4e9", "#000000"],
           "Viridis": "viridis", "Greys": ["#1f1f1e", "#55544f", "#8a8880", "#b5b3ab", "#d0cec7"]}


def _plt():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                         "font.size": 8, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": MUTED, "axes.linewidth": 0.8, "xtick.color": MUTED, "ytick.color": MUTED,
                         "axes.labelcolor": INK, "legend.frameon": False, "svg.fonttype": "none", "pdf.fonttype": 42})
    return plt


def colours(keys, preset="Blues", custom=None):
    """Concentration (or any ordered key) -> colour. Low = light, high = dark for sequential."""
    keys = list(keys)
    n = len(keys)
    custom = custom or {}
    if preset in ("Okabe-Ito", "Greys"):
        base = PRESETS[preset]
        cols = [base[i % len(base)] for i in range(n)]
    elif preset == "Viridis":
        import matplotlib
        cm = matplotlib.colormaps["viridis"]
        cols = [matplotlib.colors.to_hex(cm(0.85 - 0.8 * (i / max(n - 1, 1)))) for i in range(n)]
    else:
        lo, hi = np.array([0x86, 0xb6, 0xef]) / 255, np.array([0x0d, 0x36, 0x6b]) / 255
        cols = []
        for i in range(n):
            t = i / max(n - 1, 1)
            cols.append("#%02x%02x%02x" % tuple(int(255 * v) for v in lo + (hi - lo) * t))
    return {k: custom.get(f"{float(k):g}", custom.get(str(k), c)) for k, c in zip(keys, cols)}


def _save(fig, out_base, formats=("png", "pdf", "svg"), dpi=200):
    files = []
    for f in formats:
        p = f"{out_base}.{f}"
        fig.savefig(p, dpi=dpi, bbox_inches="tight")
        files.append(os.path.basename(p))
    import matplotlib.pyplot as plt
    plt.close(fig)
    return files


def fig_raw(exp, sensors, rows, out_base):
    """All steps as recorded, one panel per run, samples coloured by concentration."""
    plt = _plt()
    runs = sorted({r["run"] for r in rows})
    concs = sorted({r["conc_nM"] for r in rows if r["role"] in ("sample", "mix", "protein") and r["conc_nM"]})
    col = colours(concs)
    fig, axs = plt.subplots(1, len(runs), figsize=(max(3.2 * len(runs), 4.5), 2.6), sharey=True, squeeze=False)
    for ax, run in zip(axs[0], runs):
        rr = [r for r in rows if r["run"] == run]
        spans = sensors[rr[0]["file"]]["steps"]
        shade = {"LOADING": "#fbeee4", "ASSOC": "#e8f0fa"}
        for stp in spans:
            if stp["type"] in shade and len(stp["t"]):
                ax.axvspan(stp["t"][0], stp["t"][-1], color=shade[stp["type"]], lw=0, zorder=0)
        for r in rr:
            s = sensors[r["file"]]
            c = col.get(r["conc_nM"], "#6b6a64") if r["role"] in ("sample", "mix", "protein") else \
                {"reftip": "#9a988f", "buffer": FLAG, "nonbinder": "#7a5c2e", "zero": "#9a988f", "inhref": "#9a988f"}.get(r["role"], "#c9c7bf")
            ls = "--" if r["role"] in ("reftip", "inhref", "zero") else "-"
            alpha = 0.35 if r["role"] == "exclude" or not r.get("use", True) else 1
            for stp in s["steps"]:
                ax.plot(stp["t"], stp["y"], color=c, lw=0.9, ls=ls, alpha=alpha)
        ax.set_title(f"Run {run}", loc="left", fontsize=8)
        ax.set_xlabel("Time (s)")
        ax.grid(axis="y", color=GRID, lw=0.5)
    axs[0][0].set_ylabel("Shift (nm)")
    fig.suptitle(f"{exp['name']} — raw data, all steps (shaded: loading, association; dashed: references)",
                 x=0.01, ha="left", fontsize=8.5)
    fig.tight_layout()
    return _save(fig, out_base, ("png",), 170)


def fig_processed(data, out_base, title, win=None):
    plt = _plt()
    concs = sorted({d["row"]["conc_nM"] for d in data if d["row"]["conc_nM"]})
    col = colours(concs)
    fig, ax = plt.subplots(figsize=(6.2, 3.0))
    for d in data:
        c = col.get(d["row"]["conc_nM"], MUTED)
        ax.plot(d["ta"], d["ya"], color=c, lw=1.1, label=fmt_conc(d["row"]["conc_nM"]))
        if d["td"] is not None:
            ax.plot(d["td"], d["yd"], color=c, lw=1.1)
    ax.axhline(0, color=MUTED, lw=0.5)
    ax.set_xlabel("Time from association start (s)")
    ax.set_ylabel("Shift (nm)")
    ax.set_title(title, loc="left", fontsize=8.5)
    h, l = ax.get_legend_handles_labels()
    seen = {}
    for hh, ll in zip(h, l):
        seen.setdefault(ll, hh)
    ax.legend(seen.values(), seen.keys(), fontsize=7, loc="best")
    fig.tight_layout()
    return _save(fig, out_base, ("png",), 170)


def _mask_band(ax, d, win):
    if d["td"] is not None and win[2] > 0:
        ax.axvspan(d["td"][0], d["td"][0] + win[2], color="#ebe9e3", lw=0, zorder=0)


def fig_fit(g, st, win, out_base, title):
    """As measured (fit incl. drift) | drift removed, residuals below; diagnostics row."""
    plt = _plt()
    data, fits, masks = g["data"], g["fits"], g["masks"]
    k = g["drift_nm_min"] / 60
    concs = sorted({d["row"]["conc_nM"] for d in data})
    col = colours(concs)
    fig = plt.figure(figsize=(10, 8.0))
    gs = fig.add_gridspec(3, 2, height_ratios=[3, 1.1, 2.6], hspace=0.62, wspace=0.22)
    ax1, ax2 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1], sharey=None)
    axr = fig.add_subplot(gs[1, :])
    axl, axk = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1])
    for d, (ra, rd), (ma, md) in zip(data, fits, masks):
        c = col[d["row"]["conc_nM"]]
        lab = fmt_conc(d["row"]["conc_nM"])
        for ax, sub in ((ax1, 0.0), (ax2, k)):
            ax.plot(d["ta"], d["ya"] - sub * d["ta"], color=c, lw=1.0, label=lab if ax is ax1 else None)
            ax.plot(d["ta"][ma], (ra - sub * d["ta"])[ma], color=INK, lw=0.8)
            if d["td"] is not None:
                ax.plot(d["td"], d["yd"] - sub * d["td"], color=c, lw=1.0)
                ax.plot(d["td"][md], (rd - sub * d["td"])[md], color=INK, lw=0.8)
                _mask_band(ax, d, win)
        axr.plot(d["ta"][ma], (d["ya"] - ra)[ma], color=c, lw=0.6)
        if d["td"] is not None:
            axr.plot(d["td"][md], (d["yd"] - rd)[md], color=c, lw=0.6)
    if g["drift"] == "linear" and abs(k) > 0:
        tmax = max(float(d["td"][-1]) if d["td"] is not None else float(d["ta"][-1]) for d in data)
        ax1.plot([0, tmax], [0, k * tmax], color=FLAG, lw=1.2, ls="--", label="fitted drift")
    nz = np.median([noise(d["ya"][-200:]) for d in data]) * 3
    axr.axhspan(-nz, nz, color="#e4e3dd", lw=0)
    axr.axhline(0, color=MUTED, lw=0.5)
    ax1.set_title("As measured · fit includes drift", loc="left", fontsize=8.5)
    ax2.set_title("Drift removed", loc="left", fontsize=8.5)
    for ax in (ax1, ax2):
        ax.axhline(0, color=MUTED, lw=0.5)
        ax.set_xlabel("Time from association start (s)")
    ax1.set_ylabel("Shift (nm)")
    ax1.legend(fontsize=7, loc="best")
    axr.set_ylabel("Residual (nm)")
    axr.set_xlabel("Time from association start (s)  ·  grey band = 3× noise")
    # diagnostics: log dissociation, normalised; stepwise single exponentials; global koff dashed
    for d in data:
        if d["td"] is None:
            continue
        c = col[d["row"]["conc_nM"]]
        tt = d["td"] - d["td"][0]
        m = tt >= win[2]
        y = d["yd"][m] - k * d["td"][m]
        w = 25 if len(y) > 75 else 1
        ys = np.convolve(y, np.ones(w) / w, mode="valid")
        t2 = tt[m][w // 2: w // 2 + len(ys)] - win[2]
        r0 = ys[:w].mean() if len(ys) > w else (ys[0] if len(ys) else 0)
        if r0 <= 0 or len(ys) < 5:
            continue
        nn = noise(y) / max(math.sqrt(w), 1)
        ok = ys > 3 * nn
        if r0 < 10 * nn:
            continue
        axl.plot(t2[ok], (ys / r0)[ok], color=c, lw=1.2)
        e = next((e for e in st["per"] if e["id"] == d["row"]["id"]), None)
        if e and e["koff"]:
            axl.plot(t2, np.exp(-e["koff"] * t2), color=INK, lw=0.8)
    if data and data[0]["td"] is not None:
        T = float(max((d["td"][-1] - d["td"][0]) for d in data if d["td"] is not None)) - win[2]
        axl.plot([0, T], [1, math.exp(-g["koff"] * T)], color=FLAG, lw=1.2, ls="--")
    axl.set_yscale("log")
    import matplotlib.ticker as mt
    axl.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
    axl.yaxis.set_minor_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}" if abs(round(v * 10) - v * 10) < 1e-9 else ""))
    axl.set_xlabel("Dissociation time (s)")
    axl.set_ylabel("Fraction left (log)")
    axl.set_title("Dissociation: 1:1 is a straight line here\nblack = stepwise per curve · orange dashed = global",
                  loc="left", fontsize=8)
    pts = [(e["conc_nM"] / 1000, e["kobs"]) for e in st["per"] if e["kobs"] and e["conc_nM"] and not e.get("unreliable")]
    bad = [(e["conc_nM"] / 1000, e["kobs"]) for e in st["per"] if e["kobs"] and e["conc_nM"] and e.get("unreliable")]
    if bad:
        axk.plot([p[0] for p in bad], [p[1] for p in bad], "o", mfc="white", mec="#9a988f", ms=5)
        axk.text(0.02, 0.97, "open = too little signal, not used", transform=axk.transAxes, fontsize=6.5, va="top", color=MUTED)
    if pts:
        axk.plot([p[0] for p in pts], [p[1] for p in pts], "o", color="#1c5cab", ms=5)
        xs = np.linspace(0, max(p[0] for p in pts) * 1.05, 20)
        if st["kon"] is not None:
            axk.plot(xs, st["kon"] * xs * 1e-6 + st["intercept"], color=INK, lw=0.9)
        axk.plot(xs, g["kon"] * xs * 1e-6 + g["koff"], color=FLAG, lw=1.2, ls="--")
    axk.axhline(0, color=GRID, lw=0.8)
    axk.set_xlabel("Concentration (µM)")
    axk.set_ylabel("kobs (s⁻¹)")
    axk.set_title("kobs vs concentration: 1:1 is a straight line\nslope = kon, intercept = koff", loc="left", fontsize=8)
    fig.suptitle(title, x=0.01, ha="left", fontsize=9)
    return _save(fig, out_base, ("png",), 160)


def fig_publication(g, win, out_base, opts, excluded=()):
    """excluded: processed curves of sensors left out of the fit; drawn grey, no fit, only if asked."""
    plt = _plt()
    data, fits, masks = g["data"], g["fits"], g["masks"]
    k = g["drift_nm_min"] / 60
    concs = sorted({d["row"]["conc_nM"] for d in data})
    col = colours(concs, opts.get("preset", "Blues"), opts.get("custom"))
    fitc = {"black": INK, "grey": "#6b6a64", "red": "#b3261e"}.get(opts.get("fit_colour", "black"))
    dash = "--" if opts.get("fit_colour") == "data" else "-"
    width = {"single": 3.35, "onehalf": 4.5, "double": 7.0}.get(opts.get("width", "single"), 3.35)
    layout = opts.get("layout", "one")
    ncol = 1 if layout == "one" else 2
    fig, axs = plt.subplots(1, ncol, figsize=(width if ncol == 1 else max(width, 5.5), 2.6), squeeze=False)
    axs = axs[0]

    def draw(ax, phase, logn=False):
        for d, (ra, rd), (ma, md) in zip(data, fits, masks):
            c = col[d["row"]["conc_nM"]]
            fc = fitc or c
            if phase in ("both", "assoc"):
                ax.plot(d["ta"], d["ya"] - k * d["ta"], color=c, lw=1.2, label=fmt_conc(d["row"]["conc_nM"]))
                if opts.get("fits", True):
                    ax.plot(d["ta"][ma], (ra - k * d["ta"])[ma], color=fc, lw=0.8, ls=dash)
            if phase in ("both", "dissoc") and d["td"] is not None:
                off = d["td"][0] if phase == "dissoc" else 0
                tt = d["td"] - d["td"][0]
                m = tt >= win[2]
                y = d["yd"] - k * d["td"]
                f = rd - k * d["td"]
                if logn:
                    w = 25 if m.sum() > 75 else 1
                    ys = np.convolve(y[m], np.ones(w) / w, mode="valid")
                    t2 = (tt[m] - win[2])[w // 2: w // 2 + len(ys)]
                    r0 = ys[:w].mean() if len(ys) > w else 0
                    if r0 <= 10 * noise(y[m]) / math.sqrt(w):
                        continue                     # too little signal to normalise
                    ax.plot(t2, ys / r0, color=c, lw=1.2)
                else:
                    ax.plot(d["td"][m] - off, y[m], color=c, lw=1.2,
                            label=None if phase == "both" else fmt_conc(d["row"]["conc_nM"]))
                    if opts.get("fits", True):
                        ax.plot(d["td"][md] - off, f[md], color=fc, lw=0.8, ls=dash)
        if logn and opts.get("fits", True) and data and data[0]["td"] is not None:
            T = float(max(d["td"][-1] - d["td"][0] for d in data)) - win[2]
            ax.plot([0, T], [1, math.exp(-g["koff"] * T)], color=fitc or INK, lw=0.9, ls=dash)
            ax.set_yscale("log")
            import matplotlib.ticker as mt
            ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}"))
            ax.yaxis.set_minor_formatter(mt.FuncFormatter(lambda v, _: f"{v:g}" if round(v * 10) == v * 10 else ""))

    if opts.get("show_excluded") and excluded:
        for d in excluded:
            for ax, ph in ((axs[0], "assoc" if layout != "one" else "both"), (axs[-1], "dissoc" if layout != "one" else "both")):
                if layout == "splitlog" and ph == "dissoc":
                    continue
                if ph in ("both", "assoc"):
                    ax.plot(d["ta"], d["ya"] - k * d["ta"], color="#b5b3ab", lw=1.0,
                            label=f"{fmt_conc(d['row']['conc_nM'])} (excluded)" if ax is axs[0] else None)
                if ph in ("both", "dissoc") and d["td"] is not None:
                    off = d["td"][0] if ph == "dissoc" else 0
                    ax.plot(d["td"] - off, d["yd"] - k * d["td"], color="#b5b3ab", lw=1.0)
    if layout == "one":
        draw(axs[0], "both")
        axs[0].set_xlabel("Time (s)")
        axs[0].set_ylabel("Response (nm)")
    else:
        draw(axs[0], "assoc")
        axs[0].set_xlabel("Association (s)")
        axs[0].set_ylabel("Response (nm)")
        draw(axs[1], "dissoc", logn=(layout == "splitlog"))
        axs[1].set_xlabel("Dissociation (s)")
        axs[1].set_ylabel("R / R₀ (log)" if layout == "splitlog" else "Response (nm)")
    for ax in axs:
        if not ax.get_yscale() == "log":
            ax.axhline(0, color=GRID, lw=0.6)
    leg = axs[-1].legend(*axs[0].get_legend_handles_labels(), fontsize=6.5, loc="upper left",
                         bbox_to_anchor=(1.02, 1.0), handlelength=1.2, borderaxespad=0)
    if opts.get("text", True):
        axs[-1].text(1.04, 0.0, f"k$_{{on}}$ {sci(g['kon'])} M$^{{-1}}$s$^{{-1}}$\nk$_{{off}}$ {sci(g['koff'])} s$^{{-1}}$"
                     f"\nK$_D$ {fmt_conc(g['KD_nM'])}", transform=axs[-1].transAxes, fontsize=6.5, ha="left", va="bottom")
    fig.tight_layout()
    return _save(fig, out_base)


def fig_screen(results, data, win, out_base, title):
    plt = _plt()
    n = len(data)
    cols = min(5, max(n, 1))
    rows = math.ceil(n / cols) if n else 1
    fig = plt.figure(figsize=(2.2 * cols, 1.9 * rows + 2.4))
    gs = fig.add_gridspec(rows + 1, cols, height_ratios=[1] * rows + [1.4], hspace=0.6)
    ymax = max([float(np.max(d["ya"])) for d in data] + [0.05])
    for i, (d, res) in enumerate(zip(data, results)):
        ax = fig.add_subplot(gs[i // cols, i % cols])
        ax.plot(d["ta"], d["ya"], color="#1c5cab", lw=1)
        if d["td"] is not None:
            ax.plot(d["td"], d["yd"], color="#1c5cab", lw=1)
        if res.get("fit"):
            (ra, rd), (ma, md) = res["fit"]["fits"][0], res["fit"]["masks"][0]
            ax.plot(d["ta"][ma], ra[ma], color=INK, lw=0.7)
            if rd is not None:
                ax.plot(d["td"][md], rd[md], color=INK, lw=0.7)
        ax.set_ylim(-0.1 * ymax, 1.15 * ymax)
        ax.set_title(f"{res['on_tip']} ({res['sensor']})", loc="left", fontsize=7)
        if res.get("flags"):
            ax.text(0.98, 0.04, "\n".join(res["flags"][:2]), transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=FLAG)
        ax.tick_params(labelsize=6)
    ok = [r for r in results if r.get("koff")]
    if ok:
        ok.sort(key=lambda r: r["koff"])
        ax = fig.add_subplot(gs[rows, : max(cols // 2, 1)])
        ax.barh(range(len(ok)), [r["signal"] for r in ok], color="#1c5cab", height=0.6)
        ax.set_yticks(range(len(ok)))
        ax.set_yticklabels([r["on_tip"] for r in ok], fontsize=6.5)
        ax.invert_yaxis()
        ax.set_xlabel("Response at end of association (nm)")
        ax.set_title("Ranked by koff (slowest first)", loc="left", fontsize=8)
        ax2 = fig.add_subplot(gs[rows, max(cols // 2, 1):]) if cols > 1 else None
        if ax2 is not None:
            ax2.scatter([r["koff"] for r in ok], range(len(ok)), color="#1c5cab", s=18)
            ax2.set_xscale("log")
            ax2.set_yticks(range(len(ok)))
            ax2.set_yticklabels([])
            ax2.invert_yaxis()
            ax2.set_xlabel("koff (s⁻¹), slower = better")
    fig.suptitle(title, x=0.01, ha="left", fontsize=9)
    return _save(fig, out_base, ("png", "pdf", "svg"), 160)


def fig_competition(comp, out_base, opts):
    plt = _plt()
    display = opts.get("display", "both")
    inhs = comp["inhibitors"]
    ncols = 1 + (display in ("bar", "both")) + (display in ("curve", "both"))
    fig, axs = plt.subplots(1, ncols, figsize=(3.4 * ncols, 2.8), squeeze=False)
    axs = list(axs[0])
    ax = axs.pop(0)
    keys = sorted({c["inh_nM"] or 0 for c in comp["curves"]}, reverse=True)
    col = colours(keys, opts.get("preset", "Blues"), opts.get("custom"))
    for c in comp["curves"]:
        lab = "protein alone" if not c["inh_nM"] else f"+ {fmt_conc(c['inh_nM'])} {c['inhibitor'] or ''}".strip()
        ax.plot(c["t"], c["y"], color=col[c["inh_nM"] or 0], lw=1.1, label=lab)
    lo, hi = comp["window"]
    ax.axvspan(lo, hi, color="#e8f0fa", lw=0, zorder=0)
    ax.set_xlabel("Association (s)")
    ax.set_ylabel("Response (nm)")
    h, l = ax.get_legend_handles_labels()
    seen = {}
    for hh, ll in zip(h, l):
        seen.setdefault(ll, hh)
    ax.legend(seen.values(), seen.keys(), fontsize=6.5)
    ax.set_title(f"Reference subtracted · blue band = readout", loc="left", fontsize=8)
    cat = ["#1c5cab", "#d55e00", "#009e73", "#cc79a7", "#e69f00"]
    if display in ("bar", "both"):
        ax = axs.pop(0)
        allc = sorted({p["inh_nM"] for i in inhs for p in i["points"]})
        width = 0.8 / max(len(inhs), 1)
        ax.bar(-1, 100, width=0.5, color="#6b6a64")
        for j, inh in enumerate(inhs):
            for p in inh["points"]:
                x = allc.index(p["inh_nM"]) + (j - (len(inhs) - 1) / 2) * width
                ax.bar(x, p["mean"], width=width * 0.9, color=cat[j % len(cat)],
                       yerr=p["sd"] if p["n"] > 1 else None, capsize=2,
                       label=inh["name"] if p is inh["points"][0] else None)
                ax.scatter([x] * len(p["values"]), p["values"], s=8, color="white", edgecolor=INK, lw=0.6, zorder=3)
        ax.set_xticks([-1] + list(range(len(allc))))
        ax.set_xticklabels(["none"] + [fmt_conc(c) for c in allc], fontsize=7)
        ax.set_ylabel("Binding (% of no inhibitor)")
        ax.set_ylim(0, max(115, ax.get_ylim()[1]))
        if len(inhs) > 1:
            ax.legend(fontsize=6.5)
        ax.set_title("Bar plot", loc="left", fontsize=8)
    if display in ("curve", "both"):
        ax = axs.pop(0)
        for j, inh in enumerate(inhs):
            xs = np.array([p["inh_nM"] for p in inh["points"]]) / 1000
            ax.errorbar(xs, [p["mean"] for p in inh["points"]], yerr=[p["sd"] if p["n"] > 1 else 0 for p in inh["points"]],
                        fmt="o", color=cat[j % len(cat)], ms=5, capsize=2, label=inh["name"])
            if inh.get("ic50_nM"):
                xx = np.logspace(math.log10(max(xs.min() / 10, 1e-4)), math.log10(xs.max() * 10), 100)
                top, bot, h_ = inh["fit"]["top"], inh["fit"]["bottom"], inh["fit"]["hill"]
                ax.plot(xx, bot + (top - bot) / (1 + (xx * 1000 / inh["ic50_nM"]) ** h_), color=cat[j % len(cat)], lw=1)
                ax.axvline(inh["ic50_nM"] / 1000, color=cat[j % len(cat)], lw=0.8, ls=":")
        ax.set_xscale("log")
        ax.set_ylim(0, 115)
        ax.set_xlabel("Inhibitor (µM)")
        ax.set_ylabel("Binding (% of no inhibitor)")
        ax.set_title("Inhibition curve", loc="left", fontsize=8)
        ax.legend(fontsize=6.5)
    fig.tight_layout()
    return _save(fig, out_base)


def fig_sensitivity(rows, out_base, title):
    plt = _plt()
    fig, ax = plt.subplots(figsize=(5.6, 0.32 * len(rows) + 0.9))
    for i, r in enumerate(rows):
        if r["KD_nM"] is None:
            ax.text(0.02, i, "not measured in this experiment", transform=ax.get_yaxis_transform(),
                    va="center", fontsize=7.5, color=FLAG)
        else:
            ax.scatter([r["KD_nM"]], [i], s=36, color=FLAG if r.get("current") else "#6b6a64", zorder=3)
            ax.text(r["KD_nM"] * 1.08, i, f"{fmt_conc(r['KD_nM'])}", va="center", fontsize=7, color=MUTED)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["label"] for r in rows], fontsize=7.5)
    ax.invert_yaxis()
    vals = [r["KD_nM"] for r in rows if r["KD_nM"]]
    if vals:
        ax.set_xscale("log")
        ax.set_xlim(min(vals) / 2.5, max(vals) * 3)
    ax.grid(axis="x", color=GRID, lw=0.5, which="both")
    ax.set_xlabel("KD from a quick global 1:1 fit (orange = current settings)")
    ax.set_title(title, loc="left", fontsize=8.5)
    fig.tight_layout()
    return _save(fig, out_base, ("png",), 160)


# ============================================================================ runs
def _exp_data(exp):
    return {f: read_frd(os.path.join(exp["folder"], f)) for f in {r["file"] for r in exp["sensors"]}}


def _win(o):
    g = lambda k, d: float(o.get(k)) if o.get(k) not in (None, "") else d
    return (g("a0", 0.0), g("a1", 1e9), g("d0", 0.0), g("d1", 1e9))


def _used(exp):
    rows = [dict(r) for r in exp["sensors"]]
    for r in rows:
        if not r.get("use", True):
            r["role"] = "exclude"
    return rows


def method_note(mode, exps, opts, extra):
    lines = []
    src = ", ".join(f"{e['name']} ({e['date']}, {e['instrument']}, {e['software']})" for e in exps)
    lines.append(f"BLI ({mode}) read directly from the Octet .frd files: {src}.")
    if mode != "competition":
        z = "the start of association" if opts.get("zero") == "assoc" else "the last 5 s of the baseline before association"
        lines.append(f"Data were zeroed at {z}"
                     + ("; the dissociation was shifted to start where the association ended" if opts.get("align", True) else "")
                     + ".")
        ref = {"none": "No reference was subtracted.", "reftip": "Reference tips (no ligand) in the same wells were subtracted.",
               "buffer": "Loaded tips in buffer only were subtracted.", "nonbinder": "Loaded tips with a known non-binder were subtracted.",
               "double": "Double referencing: reference tips and buffer-only loaded tips were subtracted."}[opts.get("reference", "none")]
        lines.append(ref)
        if opts.get("drift") == "settle":
            lines.append("Drift: an exponential settling curve fitted to the last 40 s of the baseline was extrapolated and subtracted.")
    if extra:
        lines += extra
    return "\n".join(lines)


def run(exps, opts, out_dir, say=print):
    """exps: experiments as returned by scan(), with the user's edits (roles, conc, use, include).
    opts: mode, stage ('process' | 'fit' | 'export'), processing, fit and figure options."""
    os.makedirs(out_dir, exist_ok=True)
    exps = [e for e in exps if e.get("include", True)]
    if not exps:
        raise ValueError("no experiment selected")
    mode = opts.get("mode") or exps[0]["mode"]
    stage = opts.get("stage", "fit")
    res = {"mode": mode, "stage": stage, "warnings": [], "figures": {}, "files": []}
    for e in exps:
        res["figures"].setdefault("raw", []).extend(fig_raw(e, _exp_data(e), e["sensors"], os.path.join(out_dir, f"raw_{_safe(e['name'])}")))
    if mode == "competition":
        return _run_comp(exps, opts, out_dir, res, say)
    if mode == "screen":
        return _run_screen(exps, opts, out_dir, res, say)
    return _run_kin(exps, opts, out_dir, res, say)


def _safe(s):
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", s)[:60]


def _run_kin(exps, opts, out_dir, res, say):
    e = exps[0]
    if len(exps) > 1:
        res["warnings"].append("kinetics fits one experiment at a time; the first selected one is fitted "
                               "(comparing experiments comes with the Compare step in v2)")
    sensors = _exp_data(e)
    rows = _used(e)
    an = e.get("analyte")
    data, curves = build_set(sensors, rows, opts, analyte=an)
    res["analyte"] = an
    res["qc"] = qc_rows(data, [r for r in rows if r["role"] != "sample" or not an or r["analyte"] == an], curves)
    roles = {r["role"] for r in rows}
    res["controls"] = {"reftip": "reftip" in roles, "buffer": "buffer" in roles, "nonbinder": "nonbinder" in roles}
    win = _win(opts)
    res["figures"]["processed"] = fig_processed(data, os.path.join(out_dir, "processed"),
                                                f"{e['name']} — processed (no fit)")
    if not data:
        res["warnings"].append("no sample sensors: give at least one sensor the role Sample")
        return res
    if any(d["row"]["conc_nM"] is None for d in data):
        res["warnings"].append("a sample has no concentration; it is left out of the fit")
    data = [d for d in data if d["row"]["conc_nM"]]
    rshared = opts.get("rmax", "shared") == "shared"
    drift = "linear" if opts.get("fit_drift") == "linear" and not res["controls"]["buffer"] else "none"
    # sensitivity strip: quick global 1:1 per reference / drift choice
    sens = []
    cur_ref = opts.get("reference", "none")

    def quick(label, ref, dr, drop_lowest=False, current=False):
        dd, _ = build_set(sensors, rows, opts, reference=ref, analyte=an)
        dd = [d for d in dd if d["row"]["conc_nM"]]
        if drop_lowest and len({d["row"]["conc_nM"] for d in dd}) > 2:
            lo = min(d["row"]["conc_nM"] for d in dd)
            dd = [d for d in dd if d["row"]["conc_nM"] != lo]
        gq = fit_global(dd, rshared, dr, win) if dd else None
        sens.append({"label": label, "KD_nM": gq["KD_nM"] if gq else None, "current": current})

    quick("No reference", "none", "none", current=(cur_ref == "none" and drift == "none"))
    quick("Reference tip", "reftip", "none", current=(cur_ref == "reftip")) if res["controls"]["reftip"] else None
    if res["controls"]["nonbinder"]:
        quick("Known non-binder", "nonbinder", "none", current=(cur_ref == "nonbinder"))
    if res["controls"]["buffer"]:
        quick("Buffer-only loaded tip", "buffer", "none", current=(cur_ref == "buffer"))
    else:
        sens.append({"label": "Buffer-only loaded tip", "KD_nM": None})
        quick("Drift fitted (linear)", cur_ref, "linear", current=(drift == "linear"))
    quick("Without lowest signal", cur_ref, drift, drop_lowest=True)
    res["sensitivity"] = sens
    res["figures"]["sensitivity"] = fig_sensitivity(sens, os.path.join(out_dir, "sensitivity"),
                                                    "How much do the processing choices matter?")
    if res["stage"] == "process":
        return res
    g = fit_global(data, rshared, drift, win)
    if g is None:
        res["warnings"].append("the global fit did not converge")
        return res
    st = fit_stepwise(data, g["drift_nm_min"] / 60, win)
    nz = float(np.median([noise(d["ya"][-200:]) for d in data]))
    flags = kinetic_flags(g, st, data, nz)
    res["fit"] = {k: g[k] for k in ("kon", "koff", "KD_nM", "rmax", "drift_nm_min", "rmse", "kon_rel", "koff_rel", "rmax_shared")}
    res["fit"]["noise"] = nz
    res["stepwise"] = {k: st[k] for k in ("koff", "kon", "intercept", "KD_nM")}
    res["per_curve"] = st["per"]
    rc = rmax_check([(d["row"]["sensor"], d["row"]["conc_nM"], d["row"]["loading_nm"], float(r))
                     for d, r in zip(data, g["rmax"])], opts)
    if rc:
        res["rmax_check"] = rc
        hi = [x for x in rc["rows"] if x["pct_usable"] and x["pct_usable"] > 120]
        if hi:
            flags.append("fitted Rmax above what the loading allows on " + ", ".join(x["sensor"] for x in hi)
                         + " (Rmax extrapolated, wrong masses, or non-specific binding)")
    res["flags"] = flags
    res["figures"]["fit"] = fig_fit(g, st, win, os.path.join(out_dir, "fit"),
                                    f"{e['name']} · {an or 'analyte'} — global 1:1 fit (black) · KD {fmt_conc(g['KD_nM'])}")
    excl = [r for r in rows if r["role"] == "exclude" and r.get("conc_nM") and (not an or r["analyte"] == an)]
    ex_rows = [dict(r, role="sample") for r in excl]
    ex_data, _ = build_set(sensors, ex_rows + [r for r in rows if r["role"] in ("reftip", "buffer", "nonbinder")], opts, analyte=an)
    res["excluded"] = [{"sensor": r["sensor"], "conc_nM": r["conc_nM"]} for r in excl]
    res["concs"] = sorted({d["row"]["conc_nM"] for d in data})
    res["figures"]["publication"] = fig_publication(g, win, os.path.join(out_dir, "publication"), opts.get("figure", {}), ex_data)
    # model comparison against the declared construct (v1.60)
    if opts.get("construct"):
        try:
            res["models"] = run_models(data, opts, out_dir, f"{e['name']} \u00b7 {an or 'analyte'}")
        except Exception as exc:                      # never lose the 1:1 result to this
            res["models"] = {"ok": False, "error": str(exc)}
            res["warnings"].append(f"model comparison failed: {exc}")
    # table + method note
    with open(os.path.join(out_dir, "bli_results.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sensor", "conc_nM", "role", "loading_nm", "signal_end_assoc_nm", "koff_stepwise", "tau_off_s", "t_half_off_s",
                    "kobs", "tau_obs_s", "kon_per_curve",
                    "global_kon", "global_koff", "global_tau_off_s", "global_t_half_off_s", "global_KD_nM", "rmse_nm",
                    "rmax_fit_nm", "rmax_theor_nm", "pct_surface_usable", "flags"])
        rcr = {x["sensor"]: x for x in (rc or {"rows": []})["rows"]}
        for d, rfit in zip(data, g["rmax"]):
            e_ = next(x for x in st["per"] if x["id"] == d["row"]["id"])
            x_ = rcr.get(d["row"]["sensor"], {})
            w.writerow([d["row"]["sensor"], d["row"]["conc_nM"], d["row"]["role"], d["row"]["loading_nm"],
                        round(float(d["ya"][-10:].mean()), 4), e_["koff"], _tau(e_["koff"]), _thalf(e_["koff"]),
                        e_["kobs"], _tau(e_["kobs"]), e_["kon"],
                        g["kon"], g["koff"], _tau(g["koff"]), _thalf(g["koff"]), g["KD_nM"], g["rmse"],
                        float(rfit), x_.get("rmax_theor_nm"), x_.get("pct_usable"), "; ".join(flags)])
    extra = [f"A global 1:1 model (kon, koff shared; Rmax {'shared' if rshared else 'per sensor'}"
             + (f"; linear drift shared, fitted {g['drift_nm_min']:+.4f} nm/min" if drift == "linear" else "")
             + f") was fitted to association {win[0]:g}–{min(win[1], max(float(d['ta'][-1]) for d in data)):.0f} s and "
             f"dissociation {win[2]:g}–{min(win[3], max((float(d['td'][-1] - d['td'][0]) for d in data if d['td'] is not None), default=0)):.0f} s: "
             f"kon {g['kon']:.3g} M-1 s-1 (±{g['kon_rel'] * 100:.0f} %), koff {g['koff']:.3g} s-1 (±{g['koff_rel'] * 100:.0f} %), "
             f"KD {fmt_conc(g['KD_nM'])} (rmse {g['rmse'] * 1000:.1f} pm). "
             f"Equivalent dissociation lifetime tau = 1/koff = {_tau(g['koff']):.3g} s, half-life ln2/koff = {_thalf(g['koff']):.3g} s.",
             f"Stepwise check: koff from each dissociation alone {st['koff']:.3g} s-1" if st["koff"] else "Stepwise koff: not determined",
             ]
    if rc:
        pcts = [x["pct_usable"] for x in rc["rows"] if x["pct_usable"]]
        if pcts:
            extra.append(f"Theoretical Rmax = loading x {rc['mw_analyte_kda']:g} kDa / {rc['mw_ligand_kda']:g} kDa"
                         + (f" x {rc['sites']:g} sites" if rc["sites"] != 1 else "")
                         + f"; fitted Rmax is {min(pcts):.0f}–{max(pcts):.0f} % of it.")
    mdl = res.get("models")
    if mdl and mdl.get("ok"):
        rep, rows_m = mdl["report"], mdl["rows"]
        extra.append(
            f"Declared construct: {rep.get('construct', 'undeclared')}"
            + (f"; reported model {mdl['reported']['label']}" if mdl.get("reported") else "")
            + ". Model comparison by AICc on thinned data ("
            + ", ".join(f"{r['label']} {r['daicc']:+.0f}" for r in rows_m) + "). "
            + rep.get("headline", ""))
    if excl:
        extra.append("Excluded from fitting: " + ", ".join(f"{r['sensor']} ({fmt_conc(r['conc_nM'])})" for r in excl) + ".")
    missing = [n for k, n in (("buffer", "buffer-only loaded tip"), ("reftip", "reference tip")) if not res["controls"][k]]
    if missing:
        extra.append("Controls not measured: " + ", ".join(missing) + ".")
    if flags:
        extra.append("Flags: " + "; ".join(flags) + ".")
    note = method_note("kinetics", [e], opts, extra)
    open(os.path.join(out_dir, "method_note.txt"), "w").write(note)
    res["method_text"] = note
    res["files"] = ["bli_results.csv", "method_note.txt"]
    return res


def _run_screen(exps, opts, out_dir, res, say):
    win = _win(opts)
    allres, alldata = [], []
    for e in exps:
        sensors = _exp_data(e)
        rows = _used(e)
        data, curves = build_set(sensors, rows, opts)
        res.setdefault("qc", []).extend(qc_rows(data, rows, curves))
        alldata.extend(data)
    sigs = [float(d["ya"][-10:].mean()) for d in alldata]
    # "binding" is judged against the screen itself: 5 % of the best binder, at least 0.05 nm
    floor = max(0.05, 0.05 * max(sigs + [0]))
    for d, sig in zip(alldata, sigs):
        nz = noise(d["ya"][-200:])
        r = {"id": d["row"]["id"], "sensor": d["row"]["sensor"], "on_tip": d["row"]["on_tip"] or d["row"]["sensor"],
             "conc_nM": d["row"]["conc_nM"], "signal": sig, "flags": [], "loading_nm": d["row"].get("loading_nm")}
        if sig < max(floor, 5 * nz):
            r["flags"].append("no binding")
        elif d["row"]["conc_nM"]:
            f = fit_local(d, win)
            if f:
                r.update({"kon": f["kon"], "koff": f["koff"], "KD_nM": f["KD_nM"], "fit": f, "rmax_fit": float(f["rmax"][0])})
                ratio = _mw_ratio(opts)
                load = d["row"].get("loading_nm")
                if ratio and load and load > 0:
                    r["rmax_theor"] = load * ratio
                    r["pct_usable"] = 100.0 * r["rmax_fit"] / r["rmax_theor"]
                if f["rmse"] > 3 * nz:
                    r["flags"].append("1:1 does not describe the curve")
            st = fit_stepwise([d], 0, win)
            if st["per"][0]["decay"] is not None and st["per"][0]["decay"] < 0.05:
                r["flags"].append("koff upper limit")
        allres.append(r)
    res["figures"]["processed"] = fig_processed(alldata, os.path.join(out_dir, "processed"), "Screen — processed (no fit)")
    if res["stage"] == "process":
        return res
    res["figures"]["screen"] = fig_screen(allres, alldata, win, os.path.join(out_dir, "screen"),
                                          "Screen — one concentration per tip, 1:1 fit per sensor (KD only an estimate)")
    res["screen"] = [{k: v for k, v in r.items() if k != "fit"} for r in allres]
    with open(os.path.join(out_dir, "bli_screen.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sensor", "on_tip", "conc_nM", "signal_nm", "kon", "koff", "tau_off_s", "t_half_off_s", "KD_nM_estimate",
                    "loading_nm", "rmax_fit_nm", "rmax_theor_nm", "pct_surface_usable", "flags"])
        for r in allres:
            w.writerow([r["sensor"], r["on_tip"], r["conc_nM"], round(r["signal"], 4), r.get("kon"), r.get("koff"),
                        _tau(r.get("koff")), _thalf(r.get("koff")),
                        r.get("KD_nM"), r.get("loading_nm"),
                        r.get("rmax_fit"), r.get("rmax_theor"), r.get("pct_usable"), "; ".join(r["flags"])])
    note = method_note("screen", exps, opts, ["Each sensor was fitted on its own with a 1:1 model at its single "
                                              "concentration; with one concentration kon and KD are estimates, koff and the "
                                              "response are the robust ranking values."])
    open(os.path.join(out_dir, "method_note.txt"), "w").write(note)
    res["method_text"] = note
    res["files"] = ["bli_screen.csv", "method_note.txt"]
    return res


def _readout(t, y, how, window_s, at_s):
    if how == "rate":
        m = (t >= 2) & (t <= 20)
        return float(np.polyfit(t[m], y[m], 1)[0] * 60), (2.0, 20.0)
    if how == "time":
        m = np.abs(t - at_s) <= max(window_s / 2, 1)
        return float(y[m].mean()), (at_s - window_s / 2, at_s + window_s / 2)
    m = t >= t[-1] - window_s
    return float(y[m].mean()), (float(t[-1] - window_s), float(t[-1]))


# One 4PL for the whole tool: the competition mode here and the Dose-response tab must not
# drift apart, so the model lives in doseresp.py and is imported rather than written twice.
from doseresp import hill as _hill


def _ki(points, P_nM):
    """Exact competition (depletion) model: signal ∝ free protein. Fits Ki to fractions."""
    P = P_nM

    def free(I, K):
        b = P + I + K
        PI = (b - math.sqrt(max(b * b - 4 * P * I, 0))) / 2
        return (P - PI) / P

    xs = [(p["inh_nM"], p["mean"] / 100) for p in points]
    try:
        r = least_squares(lambda q: [free(I, math.exp(q[0])) - f for I, f in xs], [math.log(max(P, 1.0))])
        return math.exp(r.x[0])
    except Exception:
        return None


def _run_comp(exps, opts, out_dir, res, say):
    how = opts.get("readout", "end")
    window_s = float(opts.get("window_s") or 10)
    at_s = float(opts.get("at_s") or 60)
    curves_out, vals = [], {}
    win_used = None
    for e in exps:
        sensors = _exp_data(e)
        rows = _used(e)
        proc = {r["file"]: process(sensors[r["file"]], {"zero": "baseline", "align": False}) for r in rows
                if r["role"] != "exclude"}
        refs = {(r.get("inhibitor"), r.get("inh_nM")): proc[r["file"]] for r in rows if r["role"] == "inhref" and r["file"] in proc}
        ref_by_c = {k[1]: v for k, v in refs.items()}
        base, mixes = {}, []
        for r in rows:
            c = proc.get(r["file"])
            if c is None or r["role"] not in ("protein", "mix", "zero"):
                continue
            y = c["ya"]
            if r["role"] == "mix":
                ref = refs.get((r.get("inhibitor"), r.get("inh_nM"))) or ref_by_c.get(r.get("inh_nM"))
                if ref is not None:
                    y = y - np.interp(c["ta"], ref["ta"], ref["ya"])
                else:
                    res["warnings"].append(f"{e['name']} {r['sensor']}: no inhibitor-only reference at {fmt_conc(r.get('inh_nM'))}")
            v, win_used = _readout(c["ta"], y, how, window_s, at_s)
            base.setdefault(r["role"], []).append(v)
            if r["role"] == "mix":
                mixes.append(((r.get("inhibitor") or "inhibitor", r.get("inh_nM")), v))
            if r["role"] in ("protein", "mix"):
                curves_out.append({"t": c["ta"], "y": y, "inh_nM": r.get("inh_nM") if r["role"] == "mix" else None,
                                   "inhibitor": r.get("inhibitor"), "exp": e["name"]})
        if "protein" not in base:
            res["warnings"].append(f"{e['name']}: no 'protein alone' sensor — percentages can't be computed")
            continue
        top = float(np.mean(base["protein"]))
        zero = float(np.mean(base["zero"])) if "zero" in base else 0.0
        for key, v in mixes:
            vals.setdefault(key, []).append(100.0 * (v - zero) / (top - zero))
    inhs = {}
    for (name, c), v in vals.items():
        inhs.setdefault(name, []).append({"inh_nM": c, "values": v, "mean": float(np.mean(v)),
                                          "sd": float(np.std(v, ddof=1)) if len(v) > 1 else 0.0, "n": len(v)})
    out = []
    for name, pts in inhs.items():
        pts.sort(key=lambda p: p["inh_nM"] or 0)
        entry = {"name": name, "points": pts, "ic50_nM": None, "fit": None, "flags": []}
        xs = np.array([p["inh_nM"] for p in pts], float)
        ys = np.array([p["mean"] for p in pts], float)
        free = len(pts) >= 6 and opts.get("free_hill", False)
        if len(pts) >= 3:
            try:
                if free:
                    p_, _ = curve_fit(lambda x, ic, top, bot, h: _hill(x, ic, top, bot, h), xs, ys,
                                      p0=[np.median(xs), 100, 0, 1], maxfev=20000)
                    entry["fit"] = {"top": p_[1], "bottom": p_[2], "hill": p_[3]}
                else:
                    p_, _ = curve_fit(lambda x, ic: _hill(x, ic, 100, 0, 1), xs, ys, p0=[np.median(xs)], maxfev=20000)
                    entry["fit"] = {"top": 100.0, "bottom": 0.0, "hill": 1.0}
                entry["ic50_nM"] = float(p_[0])
                if entry["ic50_nM"] > xs.max() or entry["ic50_nM"] < xs.min():
                    entry["flags"].append("IC50 outside the measured range: extrapolated")
                if len(pts) < 5:
                    entry["flags"].append(f"{len(pts)} concentrations: top, bottom and Hill fixed (100 / 0 / 1)")
            except Exception:
                entry["flags"].append("curve did not fit")
        else:
            entry["flags"].append("fewer than 3 concentrations: bar plot only")
        P = opts.get("protein_nM")
        if P and entry["points"]:
            entry["ki_nM"] = _ki(entry["points"], float(P))
        out.append(entry)
    comp = {"inhibitors": out, "curves": curves_out, "window": win_used or (0, 0)}
    res["competition"] = {"inhibitors": [{k: v for k, v in i.items()} for i in out], "readout": how}
    res["figures"]["competition"] = fig_competition(comp, os.path.join(out_dir, "competition"), opts.get("figure", {}))
    with open(os.path.join(out_dir, "bli_competition.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["inhibitor", "conc_nM", "binding_pct_mean", "sd", "n", "values", "IC50_nM", "Ki_nM", "flags"])
        for i in out:
            for p in i["points"]:
                w.writerow([i["name"], p["inh_nM"], round(p["mean"], 2), round(p["sd"], 2), p["n"],
                            " ".join(f"{v:.1f}" for v in p["values"]), i["ic50_nM"], i.get("ki_nM"), "; ".join(i["flags"])])
    rd = {"end": f"the mean response over the last {window_s:g} s of association",
          "time": f"the response at {at_s:g} s", "rate": "the initial binding rate (2–20 s)"}[how]
    extra = [f"Readout: {rd}, after subtracting the inhibitor-only reference at the same concentration; "
             "100 % = protein alone, 0 % = buffer (or zero if no buffer well)."]
    for i in out:
        if i["ic50_nM"]:
            extra.append(f"{i['name']}: IC50 {fmt_conc(i['ic50_nM'])}" + (f", Ki {fmt_conc(i['ki_nM'])} (exact depletion model, "
                         f"[protein] {fmt_conc(float(opts['protein_nM']))})" if i.get("ki_nM") else "")
                         + (" — " + "; ".join(i["flags"]) if i["flags"] else "") + ".")
    note = method_note("competition", exps, opts, extra)
    open(os.path.join(out_dir, "method_note.txt"), "w").write(note)
    res["method_text"] = note
    res["files"] = ["bli_competition.csv", "method_note.txt"]
    return res
