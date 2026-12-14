#!/usr/bin/env python3
"""
kinetics.py - reaction progress from a series of LC-MS time points, for one or more
conditions. Built on the XIC engine (xic.py) and the raw reader.

The question: "how far did my reaction get, and how fast, under each condition?"

Input
  scheme      A + B -> P  or  A -> P, with exact mass (or formula) per species and the
              equivalents of each reactant. Optional side products, followed raw only.
  runs        files, each with a condition (e.g. low / mid / high THPTA) and a time.

What it does
  1. One XIC window per species for the whole set: set in the run where that species is
     strongest, then integrated in every run of every condition (as XIC series mode).
  2. Which species the MS sees: detected (S/N >= 10) in at least one run, and with ions
     inside the scan range.
  3. Conversion by the RATIO METHOD: within each injection,
           f = (P / r) / (P / r + X)
     where X is a reactant seen together with the product and r is how much brighter the
     product is than X in the MS. A ratio inside one injection does not care how much was
     injected, and - when X and P co-elute, as peptide conjugates usually do - not about
     ion suppression either: both see the same matrix at the same moment.
     f is the fraction of X converted; against the limiting reactant it is f * eq_X / eq_lim.
  4. r, unless given: from mass balance, X = X0_condition - P / r, one slope shared by all
     conditions and one intercept per condition (conditions may start from different X0).
     Valid only if nothing else is made; the checks figure shows how well it holds.
  5. Other reactants: area relative to the earliest time point.
  6. Shimadzu: UV (214 nm if present) integrated in one fixed window per species, the MS
     window moved by the UV->MS delay. Species whose UV windows overlap share a UV peak.

Fallbacks when the ratio method is not possible
  only a reactant seen   remaining = area / area at the first time point
  only the product seen  formed = area / the highest area in that condition
Both are exposed to injection-to-injection variation, and the figure says so.

Output: one raw figure per condition (XICs + area vs time, log axis by default), one
summary figure (conversion; other reactants), one checks figure (mass balance by MS and,
on the Shimadzu, by UV), and CSVs. Nothing is fitted beyond r: no rate constants yet.
"""
from __future__ import annotations

import csv
import math
import os
import re

import numpy as np

import xic as X

GREY = "#6b7280"
SAME_MASS_DA = 0.02


# --------------------------------------------------------------------------------------
# Names -> time point and condition
# --------------------------------------------------------------------------------------
_TIME_RES = [
    # t0, t60, t180, t8h, t2.5h, t30min - a 't' followed by a number
    re.compile(r"(?:^|[_\-\s.])t(\d+(?:[.,]\d+)?)\s*(h|hr|hrs|min|m|s|d)?(?=$|[_\-\s.#])", re.I),
    # 30min, 2h, 24hr, 90s - a number with a unit
    re.compile(r"(?:^|[_\-\s.])(\d+(?:[.,]\d+)?)\s*(h|hr|hrs|min|s|d)(?=$|[_\-\s.#])", re.I),
]
_UNIT_MIN = {None: 1.0, "": 1.0, "m": 1.0, "min": 1.0, "s": 1 / 60, "h": 60.0, "hr": 60.0, "hrs": 60.0,
             "d": 1440.0}


def parse_time(name):
    """(minutes, name with the time token taken out) - minutes None if no time is found.

    A bare 't' number counts as minutes: t0, t60, t180 (kinetics series K) - while t8h is 480."""
    stem = re.sub(r"\.(lcd|wiff2?|mzml|raw)(#\d+)?$", "", os.path.basename(name), flags=re.I)
    for rx in _TIME_RES:
        ms = list(rx.finditer(stem))
        if ms:
            m = ms[-1]
            v = float(m.group(1).replace(",", "."))
            minutes = v * _UNIT_MIN[(m.group(2) or "").lower()]
            rest = (stem[:m.start()] + stem[m.end():]).strip("_- .")
            return minutes, rest
    return None, stem


_ORDER_WORDS = ["none", "no", "zero", "very low", "verylow", "low", "lo", "mid", "medium", "med",
                "intermediate", "high", "hi", "very high", "veryhigh", "max"]


def _order_key(label, first_seen):
    lab = label.lower().strip()
    for i, w in enumerate(_ORDER_WORDS):
        if re.search(rf"(^|[^a-z]){re.escape(w)}($|[^a-z])", lab):
            return (0, i, 0.0, first_seen)
    m = re.search(r"(\d+(?:\.\d+)?)", lab)
    if m:
        return (1, 0, float(m.group(1)), first_seen)
    return (2, 0, 0.0, first_seen)


def guess(names):
    """For each run name: {'minutes', 'condition'}; conditions get short labels and an order.

    Conditions are the names with the time taken out, compared without case
    ('seriesK_low_t120' and '..._low_t0' are one condition), then shortened to the
    part that differs ('low', 'mid', 'high')."""
    parsed = [parse_time(n) for n in names]
    keys, first = [], {}
    for i, (_m, rest) in enumerate(parsed):
        k = rest.lower()
        keys.append(k)
        first.setdefault(k, (i, rest))
    uniq = list(first)
    shorts, _prefix = X.short_names([first[k][1] for k in uniq])
    label = dict(zip(uniq, [s or "series" for s in shorts]))
    if len(uniq) == 1:                     # one condition: call it by its own name
        label[uniq[0]] = first[uniq[0]][1] or "series"
    order = sorted(uniq, key=lambda k: _order_key(label[k], first[k][0]))
    rank = {k: i for i, k in enumerate(order)}
    return [{"minutes": m, "condition": label[k], "cond_order": rank[k]} for (m, _r), k in zip(parsed, keys)]


# --------------------------------------------------------------------------------------
# Scheme
# --------------------------------------------------------------------------------------
def parse_scheme(scheme):
    """-> (species list, problems). Species: name, mass text, role, eq.

    roles: 'A', 'B' (reactants), 'P' (product), 'S' (side products)."""
    sp, problems = [], []
    kind = scheme.get("kind", "AB")
    for role in (("A", "B") if kind == "AB" else ("A",)):
        r = scheme.get(role) or {}
        if str(r.get("mass") or "").strip():
            eq = _num(r.get("eq"))
            if kind == "AB" and (eq is None or eq <= 0):
                problems.append(f"{r.get('name') or role}: no equivalents given - taken as 1")
                eq = 1.0
            sp.append({"role": role, "name": (r.get("name") or role).strip(), "mass": str(r["mass"]).strip(),
                       "eq": eq if kind == "AB" else 1.0})
    p = scheme.get("P") or {}
    if str(p.get("mass") or "").strip():
        sp.append({"role": "P", "name": (p.get("name") or "product").strip(), "mass": str(p["mass"]).strip(),
                   "eq": None})
    for k, s in enumerate(scheme.get("S") or []):
        if str((s or {}).get("mass") or "").strip():
            sp.append({"role": "S", "name": (s.get("name") or f"side product {k + 1}").strip(),
                       "mass": str(s["mass"]).strip(), "eq": None})
    if not any(s["role"] == "P" for s in sp):
        raise ValueError("give the product's exact mass or formula")
    if not any(s["role"] in "AB" for s in sp):
        raise ValueError("give at least one starting material's exact mass or formula")
    return sp, problems


def _num(v):
    try:
        v = float(str(v).replace(",", ".").strip())
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


# --------------------------------------------------------------------------------------
# UV
# --------------------------------------------------------------------------------------
def _uv_channel(run):
    uv = run.uv() if hasattr(run, "uv") else {}
    if not uv:
        return None, None
    for k in uv:
        if str(k).startswith("214"):
            return k, uv[k]
    k = sorted(uv, key=lambda s: abs((_num(re.sub(r"[^0-9.]", "", str(s))) or 0) - 214))[0]
    return k, uv[k]


def _uv_area(t, y, t0, t1):
    """Area above a straight baseline between the window edges (5-point means)."""
    a, b = int(np.searchsorted(t, t0)), int(np.searchsorted(t, t1))
    if b - a < 3:
        return 0.0
    ya, yb = float(np.mean(y[max(a - 2, 0):a + 3])), float(np.mean(y[max(b - 2, 0):b + 3]))
    base = np.interp(t[a:b + 1], [t[a], t[b]], [ya, yb])
    return float(X._trapz(np.clip(y[a:b + 1] - base, 0, None), t[a:b + 1]))


# --------------------------------------------------------------------------------------
# The analysis
# --------------------------------------------------------------------------------------
def analyse(runs, scheme, r_fixed=None, adducts=(), tol=None, sn_min=10.0, cache=None, say=print):
    """runs: [{'path', 'condition', 'minutes', 'include', 'cond_order'}]."""
    species, warnings = parse_scheme(scheme)
    comps, probs = X.parse_compounds([{"name": s["name"], "mass": s["mass"]} for s in species])
    warnings += probs
    if len(comps) != len(species):
        raise ValueError("; ".join(probs) or "could not read every mass in the scheme")
    for s, c in zip(species, comps):
        s["mono"], s["formula"] = c["mono"], c.get("formula")
    runs = [r for r in runs if r.get("minutes") is not None]
    if not runs:
        raise ValueError("give every run a time point")
    # same mass: the MS cannot tell them apart at all
    for i in range(len(species)):
        for j in range(i + 1, len(species)):
            if abs(species[i]["mono"] - species[j]["mono"]) < SAME_MASS_DA:
                warnings.append(f"{species[i]['name']} and {species[j]['name']} have the same mass: the MS cannot "
                                f"tell them apart, so their XICs are the same trace. Only retention time or UV "
                                f"can separate them.")

    res = X.analyse([r["path"] for r in runs], comps, "series", adducts, tol, "auto", None, sn_min, cache, say)
    warnings += res["warnings"]
    files = res["files"]
    ns = len(species)

    # areas[run][species]
    A = np.full((len(runs), ns), np.nan)
    det = np.zeros((len(runs), ns), bool)
    for i, fr in enumerate(files):
        for k in range(ns):
            c = fr["compounds"][k]
            if c.get("missing"):
                continue
            A[i, k] = c["area"]
            det[i, k] = c["detected"]
    seen = [bool(det[:, k].any()) for k in range(ns)]
    for k, s in enumerate(species):
        s["seen"] = seen[k]
        s["missing"] = bool(files[0]["compounds"][k].get("missing"))

    # a peak just outside its window in one run (it eluted late or early): say so
    for i, fr in enumerate(files):
        for k, s in enumerate(species):
            c = fr["compounds"][k]
            if c.get("missing") or not seen[k]:
                continue
            m = X.measure(fr["rt"], c["trace"], search=(c["start"] - 1.0, c["end"] + 1.0), sn_min=sn_min)
            if m["detected"] and not (c["start"] <= m["apex_rt"] <= c["end"]) and m["height"] > 2 * max(c["height"], 0):
                warnings.append(f"{runs[i].get('condition', '')} {runs[i]['minutes']:g} min: {s['name']} peaks at {m['apex_rt']:.2f} min, outside its window "
                                f"({c['start']:.2f}-{c['end']:.2f} min), so its area here is too low. Consider "
                                f"leaving this run out of the fit.")
                runs[i].setdefault("flags", []).append(f"{s['name']} outside its window")

    # --- which reactant goes into the ratio, and which is limiting
    reac = [k for k, s in enumerate(species) if s["role"] in "AB"]
    pk = next(k for k, s in enumerate(species) if s["role"] == "P")
    lim = min(reac, key=lambda k: (species[k]["eq"], reac.index(k)))
    seen_reac = [k for k in reac if seen[k]]
    # The ratio needs a reactant measured together with the product: one that co-elutes
    # with it shares its injection AND its matrix, so suppression cancels too. Prefer
    # that one, then the limiting one; the equivalents convert it back to the limiting.
    w = {k: (files[0]["compounds"][k]["start"], files[0]["compounds"][k]["end"]) for k in seen_reac + [pk]
         if not files[0]["compounds"][k].get("missing")}
    coel = [k for k in seen_reac if k in w and pk in w and w[k][0] < w[pk][1] and w[pk][0] < w[k][1]]
    choice = scheme.get("ratio_with")
    pick = {"A": 0, "B": 1}.get(choice)
    forced = [k for k in seen_reac if pick is not None and species[k]["role"] == "AB"[pick]]
    ratio_k = (forced[0] if forced else coel[0] if coel else lim if seen[lim] else
               (seen_reac[0] if seen_reac else None))
    coeluting = ratio_k in coel
    if ratio_k is None:
        coeluting = False
    method = ("ratio" if (ratio_k is not None and seen[pk]) else
              "reactant" if seen_reac else "product" if seen[pk] else None)
    if method is None:
        raise ValueError("neither a starting material nor the product was detected in any run")

    inc = np.array([bool(r.get("include", True)) for r in runs])
    conds = sorted({r["condition"] for r in runs}, key=lambda c: min(r.get("cond_order", 0) for r in runs
                                                                    if r["condition"] == c))
    ci = np.array([conds.index(r["condition"]) for r in runs])
    t = np.array([float(r["minutes"]) for r in runs])

    # --- r from mass balance: X = X0_c - P / r  (shared slope, intercept per condition)
    fit = None
    r = None
    r_src = None
    if method == "ratio":
        Xa = np.where(det[:, ratio_k], A[:, ratio_k], 0.0)
        Pa = np.where(det[:, pk], A[:, pk], 0.0)
        if r_fixed:
            r, r_src = float(r_fixed), "given"
        use = inc & np.isfinite(Xa) & np.isfinite(Pa)
        spread = [c for c in range(len(conds)) if (use & (ci == c)).sum() >= 2 and np.ptp(Pa[use & (ci == c)]) > 0]
        if spread:
            rows = np.where(use)[0]
            M = np.zeros((len(rows), len(conds) + 1))
            for j, i in enumerate(rows):
                M[j, ci[i]] = 1.0
                M[j, -1] = -Pa[i]
            sol, *_ = np.linalg.lstsq(M, Xa[rows], rcond=None)
            slope = sol[-1]
            x0 = sol[:-1]
            per = {}
            for c in spread:
                q = use & (ci == c)
                if q.sum() >= 3 and np.ptp(Pa[q]) > 0.1 * max(Pa[q].max(), 1):
                    b_, a_ = np.polyfit(Pa[q], Xa[q], 1)
                    if b_ < 0:
                        per[conds[c]] = -1.0 / b_
            resid = {}
            for i in rows:
                if x0[ci[i]] > 0:
                    resid[i] = 100.0 * (Xa[i] - (x0[ci[i]] - slope * Pa[i])) / x0[ci[i]]
            fit = {"slope": float(slope), "x0": {conds[c]: float(x0[c]) for c in range(len(conds))},
                   "per_condition": per, "resid_pct": resid,
                   "rms_pct": float(np.sqrt(np.mean([v * v for v in resid.values()]))) if resid else None}
            if r is None:
                if slope > 0:
                    r, r_src = 1.0 / slope, "mass balance"
                else:
                    warnings.append("The mass-balance fit gave no usable response ratio (the starting material "
                                    "does not fall as the product rises); r = 1 is used.")
        if r is None:
            r, r_src = 1.0, "assumed (no spread to fit)"
            warnings.append("Too little conversion to fit the response ratio r; r = 1 is used, so the conversion "
                            "assumes both ionise equally well.")

    # --- conversion per run
    eq = {k: species[k]["eq"] or 1.0 for k in reac}
    conv = np.full(len(runs), np.nan)          # of the limiting reactant, %
    raw_f = np.full(len(runs), np.nan)         # of the ratio reactant, %
    if method == "ratio":
        Xa = np.where(det[:, ratio_k], A[:, ratio_k], 0.0)
        Pa = np.where(det[:, pk], A[:, pk], 0.0)
        with np.errstate(invalid="ignore", divide="ignore"):
            f = (Pa / r) / (Pa / r + Xa)
        raw_f = 100 * f
        conv = 100 * f * eq[ratio_k] / eq[lim]
        if ratio_k != lim:
            why = ("was not detected" if not seen[lim] else
                   "does not co-elute with the product" if coeluting else "was set aside")
            warnings.append(f"{species[lim]['name']} (limiting) {why}; its conversion is worked out from "
                            f"{species[ratio_k]['name']} and the product, scaled by the equivalents "
                            f"({eq[ratio_k]:g} / {eq[lim]:g}).")
        if not coeluting:
            warnings.append(f"{species[ratio_k]['name']} and the product elute apart, so the ratio corrects for the "
                            f"injected volume but not for ion suppression that differs between their retention "
                            f"times or between conditions.")
        if np.nanmax(conv[inc]) > 105 if inc.any() else False:
            warnings.append("Conversion of the limiting reactant comes out above 100 % - check the equivalents and r.")
    else:
        k = ratio_k if method == "reactant" else pk
        for c in range(len(conds)):
            q = np.where(ci == c)[0]
            if not len(q):
                continue
            if method == "reactant":
                first = q[np.argmin(t[q])]
                conv[q] = 100 * (1 - A[q, k] / A[first, k]) * eq[k] / eq[lim]
            else:
                conv[q] = 100 * A[q, k] / np.nanmax(A[q[inc[q]] if inc[q].any() else q, k])
        warnings.append("Only one species is followed, so the conversion rests on single areas: it carries the "
                        "injection-to-injection variation (often 5-10 %) and cannot be compared between conditions "
                        "with different additives.")

    # --- other reactants: relative to the earliest time point
    others = [k for k in seen_reac if k != ratio_k]
    rel = {}
    t_first = t.min()
    for k in others:
        ref_runs = np.where((t == t_first) & inc & det[:, k])[0]
        ref = float(np.mean(A[ref_runs, k])) if len(ref_runs) else None
        out = np.full(len(runs), np.nan)
        notes = []
        for c in range(len(conds)):
            q = np.where(ci == c)[0]
            own = [i for i in q if t[i] == t_first and det[i, k]]
            base = float(A[own[0], k]) if own else ref
            if not own and ref is not None:
                notes.append(conds[c])
            if base:
                out[q] = 100 * np.where(det[q, k], A[q, k], 0.0) / base
        rel[k] = {"values": out, "borrowed": notes}

    # --- UV
    uv = _uv_block(runs, files, species, seen, say)
    return {"species": species, "runs": runs, "files": files, "areas": A, "detected": det,
            "conds": conds, "cond_index": ci, "t": t, "include": inc, "method": method,
            "ratio_k": ratio_k, "coeluting": coeluting if method == "ratio" else None, "lim": lim, "pk": pk, "r": r, "r_src": r_src, "fit": fit,
            "conv": conv, "raw_f": raw_f, "others": rel, "uv": uv, "warnings": warnings,
            "kind": scheme.get("kind", "AB")}


def _uv_block(runs, files, species, seen, say):
    """UV areas in fixed windows: MS window moved by the UV->MS delay; overlapping windows merged."""
    chans = []
    for r in runs:
        try:
            import raw_reader as RR
            rr = RR.open_raw(r["path"])
            chans.append(_uv_channel(rr))
        except Exception:
            chans.append((None, None))
    if not any(c[1] is not None for c in chans):
        return None
    wl = next(c[0] for c in chans if c[0] is not None)
    # delay: MS apex - UV apex, for every detected species, median
    ds = []
    for i, fr in enumerate(files):
        tt, yy = chans[i][1] if chans[i][1] is not None else (None, None)
        if tt is None:
            continue
        tt, yy = np.asarray(tt, float), np.asarray(yy, float)
        for k, s in enumerate(species):
            c = fr["compounds"][k]
            if c.get("missing") or not c["detected"]:
                continue
            m = (tt >= c["start"] - 0.6) & (tt <= c["end"] + 0.05)
            if m.sum() < 5:
                continue
            d = c["apex_rt"] - float(tt[m][np.argmax(yy[m])])
            if 0.0 <= d <= 0.6:
                ds.append(d)
    delay = float(np.median(ds)) if ds else 0.0
    # windows per species (the MS window of the reference run), merged where they overlap
    wins = []
    for k, s in enumerate(species):
        c = files[0]["compounds"][k]
        if c.get("missing") or not seen[k]:
            continue
        wins.append([c["start"] - delay, c["end"] - delay, [k]])
    wins.sort()
    merged = []
    for w in wins:
        if merged and w[0] <= merged[-1][1]:
            merged[-1][1] = max(merged[-1][1], w[1])
            merged[-1][2] += w[2]
        else:
            merged.append(w)
    # The MS window marks where the species is; the UV peak around it can be wider (it
    # tails, or the UV cell broadens it). Set the UV edges ONCE from the UV itself, in the
    # run where that window is strongest, and use those edges in every run.
    from scipy.ndimage import gaussian_filter1d
    for w in merged:
        best = None
        for i in range(len(runs)):
            if chans[i][1] is None:
                continue
            tt, yy = (np.asarray(v, float) for v in chans[i][1])
            m = (tt >= w[0]) & (tt <= w[1])
            if m.sum() < 3:
                continue
            h = float(np.max(yy[m]) - np.median(yy))
            if best is None or h > best[0]:
                best = (h, tt, yy)
        if best is None:
            continue
        _h, tt, yy = best
        ys = gaussian_filter1d(yy, 2.0)
        lo, hi = int(np.searchsorted(tt, w[0] - 0.5)), int(np.searchsorted(tt, w[1] + 0.5))
        a0, b0 = int(np.searchsorted(tt, w[0])), int(np.searchsorted(tt, w[1]))
        p = a0 + int(np.argmax(ys[a0:b0 + 1]))
        floor = float(np.percentile(ys[lo:hi], 5))
        top = ys[p] - floor
        a = p
        while a > lo and ys[a] - floor > 0.02 * top and not (ys[a - 1] > ys[a] and ys[a] - floor < 0.3 * top):
            a -= 1
        b = p
        while b < hi - 1 and ys[b] - floor > 0.02 * top and not (ys[b + 1] > ys[b] and ys[b] - floor < 0.3 * top):
            b += 1
        w[0], w[1] = float(tt[a]), float(tt[b])
    peaks = []
    for w in merged:
        areas = []
        for i in range(len(runs)):
            if chans[i][1] is None:
                areas.append(np.nan)
                continue
            tt, yy = (np.asarray(v, float) for v in chans[i][1])
            areas.append(_uv_area(tt, yy, w[0], w[1]))
        peaks.append({"window": (round(w[0], 3), round(w[1], 3)), "species": w[2], "areas": np.array(areas)})
    say(f"   UV {wl} nm: UV->MS delay {delay:.2f} min; {len(peaks)} UV window(s)")
    return {"wavelength": wl, "delay": delay, "peaks": peaks}


# --------------------------------------------------------------------------------------
# Figures
# --------------------------------------------------------------------------------------
def cond_colours(n):
    """Ordinal: one hue, light -> dark, so low / mid / high read as an order."""
    a, b = np.array([0.62, 0.71, 0.83]), np.array([0.12, 0.23, 0.37])
    if n == 1:
        return [tuple(b)]
    return [tuple(a + (b - a) * (i / (n - 1))) for i in range(n)]


def scheme_text(res):
    sp = res["species"]
    reac = [s for s in sp if s["role"] in "AB"]
    p = next(s for s in sp if s["role"] == "P")
    if res["kind"] == "AB":
        left = "  +  ".join(f"{s['name']} ({s['eq']:g} eq)" for s in reac)
    else:
        left = reac[0]["name"]
    return f"{left}  →  {p['name']}"


def _mark_excluded(ax, x, y, col):
    ax.plot(x, y, "o", mfc="white", mec=col, ms=5, mew=1.1, zorder=4)


def figure_raw(res, c, out_base, log_axis=True, formats=("png", "pdf"), dpi=200):
    """One condition: per species the XICs of all time points (light -> dark) and the area vs time."""
    plt = X._style()
    sp = res["species"]
    q = [i for i in np.argsort(res["t"]) if res["cond_index"][i] == c]
    files = [res["files"][i] for i in q]
    times = res["t"][q]
    nf = len(q)
    rows = [k for k, s in enumerate(sp) if not s["missing"]]
    n = len(rows)
    fig = plt.figure(figsize=(7.1, 0.85 + 1.6 * n + 0.45))
    H = fig.get_figheight()
    gs = fig.add_gridspec(n, 2, width_ratios=[1.45, 1], hspace=0.62, wspace=0.28, left=0.085, right=0.975,
                          top=1 - 0.72 / H, bottom=0.85 / H)
    fig.text(0.085, 1 - 0.18 / H, f"{res['conds'][c]}  ·  {scheme_text(res)}", fontsize=9, fontweight="bold",
             va="top")
    fig.text(0.085, 1 - 0.40 / H, f"{nf} time points, {times.min():g}–{times.max():g} min. XIC of each species "
             f"(all charge states); the same window in every run.", fontsize=7, color=GREY, va="top")
    top = max([float(np.max(fr["compounds"][k]["trace"])) for fr in files for k in rows] + [1.0]) * 1.3
    starts = [fr["compounds"][k]["start"] for fr in files for k in rows if sp[k]["seen"]] or [0]
    ends = [fr["compounds"][k]["end"] for fr in files for k in rows if sp[k]["seen"]] or [1]
    span = max(ends) - min(starts)
    x0 = max(files[0]["rt"][0], min(starts) - max(0.5 * span, 0.3))
    x1 = min(files[0]["rt"][-1], max(ends) + max(0.5 * span, 0.3))
    for row, k in enumerate(rows):
        s = sp[k]
        hue = X.HUES[k % len(X.HUES)]
        cols = [X._shade(hue, tt) for tt in (np.linspace(0.3, 1, nf) if nf > 1 else [1.0])]
        ax = fig.add_subplot(gs[row, 0])
        m0 = files[0]["compounds"][k]
        if s["seen"]:
            ax.axvspan(m0["start"], m0["end"], color=hue, alpha=0.07, lw=0)
        peak = max(float(fr["compounds"][k]["trace"].max()) for fr in files)
        z = X._zoom_factor(peak, top) if s["seen"] else 1
        for fr, colr in zip(files, cols):
            y = fr["compounds"][k]["trace"]
            if z > 1:
                ax.plot(fr["rt"], y * z, color=colr, lw=0.9, ls=(0, (3, 2)))
            ax.plot(fr["rt"], y, color=colr, lw=1.0)
        ax.set_xlim(x0, x1)
        ax.set_ylim(0, top)
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
        ax.set_ylabel("Ion current", fontsize=7)
        role = {"A": "starting material", "B": "starting material", "P": "product", "S": "side product"}[s["role"]]
        ax.text(0.02, 0.88, s["name"], transform=ax.transAxes, fontweight="bold")
        ax.text(0.02, 0.74, f"{role}   M {s['mono']:.4f}   {X._ions_text(m0)}", transform=ax.transAxes,
                color=GREY, fontsize=7)
        if not s["seen"]:
            ax.text(0.5, 0.45, "not detected in any run", transform=ax.transAxes, ha="center", color="#b03a2e",
                    fontsize=7.5)
        if z > 1:
            ax.text(0.98, 0.62, f"dashed = ×{z} zoom", transform=ax.transAxes, ha="right", color=hue, fontsize=7)
        if nf > 1:
            x_a, x_b = 0.70, 0.90
            for j, colr in enumerate(cols):
                ax.plot([x_a + (x_b - x_a) * j / nf, x_a + (x_b - x_a) * (j + 0.8) / nf], [0.89, 0.89],
                        color=colr, lw=3.5, transform=ax.transAxes, solid_capstyle="butt")
            ax.text(x_a - 0.01, 0.89, f"{times[0]:g}", transform=ax.transAxes, ha="right", va="center",
                    fontsize=6.5, color=GREY)
            ax.text(x_b + 0.01, 0.89, f"{times[-1]:g} min", transform=ax.transAxes, ha="left", va="center",
                    fontsize=6.5, color=GREY)
        if row == n - 1:
            ax.set_xlabel("Retention time (min)")
        # area vs time
        axb = fig.add_subplot(gs[row, 1])
        a = res["areas"][q, k]
        d = res["detected"][q, k]
        inc = res["include"][q]
        ok = d & inc & np.isfinite(a) & (a > 0)
        axb.plot(times[ok], a[ok], "-", color=hue, lw=1.4, zorder=2)
        for tt, v, dd, ii, colr in zip(times, a, d, inc, cols):
            if not dd or not np.isfinite(v) or v <= 0:
                continue
            if ii:
                axb.plot(tt, v, "o", color=colr, mec=hue, mew=0.6, ms=5, zorder=3)
            else:
                _mark_excluded(axb, tt, v, hue)
        vals = a[d & np.isfinite(a) & (a > 0)]
        if log_axis and len(vals):
            axb.set_yscale("log")
            lo, hi = float(vals.min()), float(vals.max())
            axb.set_ylim(lo / 3, hi * 2.5)
            ybot = lo / 3
        else:
            hi = float(vals.max()) if len(vals) else 1.0
            axb.set_ylim(0, hi * 1.2)
            axb.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
            ybot = 0
        for tt, dd in zip(times, d):
            if not dd:
                axb.plot(tt, ybot, marker="x", color="#b03a2e", ms=4, mew=1, clip_on=False, zorder=3)
        axb.set_xlim(-0.04 * times.max() if times.max() > 0 else -1, times.max() * 1.06 if times.max() > 0 else 1)
        axb.set_ylabel("XIC area" + (" (log)" if log_axis else ""), fontsize=7)
        if row == n - 1:
            axb.set_xlabel("Time (min)")
        if not d.any():
            axb.text(0.5, 0.5, "n.d.", transform=axb.transAxes, ha="center", color="#b03a2e")
    foot = ("Left: one intensity scale for every species; dashed = labelled zoom. Right: area per time point"
            + (", log axis" if log_axis else "") + "; × at the bottom = not detected (S/N < 10)")
    if not res["include"][q].all():
        foot += "; open circle = left out"
    import textwrap
    fig.text(0.085, 0.1 / H, "\n".join(textwrap.wrap(foot + ".", 150)), fontsize=6.5, color=GREY)
    return _save(fig, plt, out_base, formats, dpi)


def _save(fig, plt, out_base, formats, dpi):
    paths = []
    for fmt in formats:
        p = f"{out_base}.{fmt}"
        fig.savefig(p, dpi=dpi)
        paths.append(p)
    plt.close(fig)
    return paths


def _lines(ax, res, y, label_end=True, dy=None):
    cols = cond_colours(len(res["conds"]))
    t, ci, inc = res["t"], res["cond_index"], res["include"]
    ends = []
    for c, name in enumerate(res["conds"]):
        q = np.array([i for i in np.argsort(t) if ci[i] == c])
        if not len(q):
            continue
        ok = q[inc[q] & np.isfinite(y[q])]
        ax.plot(t[ok], y[ok], "-o", color=cols[c], lw=1.7, ms=5, mec="white", mew=0.8, zorder=3)
        bad = q[~inc[q] & np.isfinite(y[q])]
        for i in bad:
            _mark_excluded(ax, t[i], y[i], cols[c])
        if len(ok) and label_end:
            ends.append([t[ok][-1], y[ok][-1], name])
    # direct labels at the line ends, nudged apart when they collide
    if ends:
        lo, hi = ax.get_ylim()
        gap = 0.055 * (hi - lo)
        ends.sort(key=lambda e: e[1])
        for j in range(1, len(ends)):
            if ends[j][1] - ends[j - 1][1] < gap:
                ends[j][1] = ends[j - 1][1] + gap
        for x_, y_, name in ends:
            ax.text(x_ + 0.02 * t.max(), y_, name, va="center", fontsize=7.5, color="#374151")
    ax.set_xlim(-0.03 * t.max(), t.max() * 1.16)
    ax.set_xlabel("Time (min)")


def figure_summary(res, out_base, formats=("png", "pdf"), dpi=200):
    plt = X._style()
    sp = res["species"]
    others = list(res["others"])
    npan = 1 + (1 if others else 0)
    fig, axs = plt.subplots(1, npan, figsize=(7.1 if npan == 2 else 4.2, 3.35), squeeze=False)
    axs = axs[0]
    H = fig.get_figheight()
    fig.subplots_adjust(left=0.1 if npan == 2 else 0.16, right=0.94 if npan == 2 else 0.86, top=1 - 0.86 / H,
                        bottom=0.95 / H, wspace=0.42)
    fig.text(0.02, 1 - 0.12 / H, scheme_text(res), fontsize=9, fontweight="bold", va="top")
    lim = sp[res["lim"]]
    if res["method"] == "ratio":
        sub = (f"Conversion from the {sp[res['ratio_k']]['name']} / {sp[res['pk']]['name']} ratio in each injection; "
               f"r = {res['r']:.2f} ({res['r_src']})")
    elif res["method"] == "reactant":
        sub = f"Conversion from {sp[res['ratio_k']]['name']} alone (vs its first time point)"
    else:
        sub = f"Product formed relative to its highest point in each condition"
    fig.text(0.02, 1 - 0.36 / H, sub, fontsize=7, color=GREY, va="top")
    ax = axs[0]
    _lines(ax, res, res["conv"])
    ax.set_ylim(0, max(100, np.nanmax(res["conv"]) * 1.05 if np.isfinite(res["conv"]).any() else 100))
    _lines_relabel(ax, res, res["conv"])
    if res["method"] == "product":
        ax.set_ylabel(f"{sp[res['pk']]['name']} (% of highest)")
        ax.set_title(f"a  {sp[res['pk']]['name']} formed", loc="left", fontsize=8.5, fontweight="bold")
    else:
        ax.set_ylabel(f"Conversion of {lim['name']} (%)")
        ax.set_title(f"a  Conversion of {lim['name']}" + (" (limiting)" if res["kind"] == "AB" else ""),
                     loc="left", fontsize=8.5, fontweight="bold")
    if others:
        ax = axs[1]
        k = others[0]
        y = res["others"][k]["values"]
        top = np.nanmax(y) if np.isfinite(y).any() else 100
        ax.set_ylim(0, max(120, top * 1.1))
        _lines(ax, res, y)
        _lines_relabel(ax, res, y)
        ax.axhline(100, color="#d1d5db", lw=0.6, zorder=0)
        ax.set_ylabel(f"{sp[k]['name']} left (% of first point)")
        ax.set_title(f"b  {sp[k]['name']}" + (f" ({sp[k]['eq']:g} eq)" if res["kind"] == "AB" else ""),
                     loc="left", fontsize=8.5, fontweight="bold")
    notes = []
    if not res["include"].all():
        notes.append("open circle = run left out")
    for k in others:
        if res["others"][k]["borrowed"]:
            notes.append(f"{', '.join(res['others'][k]['borrowed'])} has no point at t = {res['t'].min():g}; "
                         f"its {sp[k]['name']} is relative to the mean of the other conditions there")
    notes.append("single-species readouts (b) carry injection-to-injection scatter" if others else "")
    import textwrap
    fig.text(0.02, 0.1 / H, "\n".join(textwrap.wrap("  ·  ".join(n_ for n_ in notes if n_),
                                                      150 if npan == 2 else 90)), fontsize=6.3, color=GREY)
    return _save(fig, plt, out_base, formats, dpi)


def _lines_relabel(ax, res, y):
    """_lines placed labels before the y-limits were final; redraw them against the final axis."""
    for txt in list(ax.texts):
        txt.remove()
    cols = cond_colours(len(res["conds"]))
    t, ci, inc = res["t"], res["cond_index"], res["include"]
    lo, hi = ax.get_ylim()
    gap = 0.06 * (hi - lo)
    ends = []
    for c, name in enumerate(res["conds"]):
        q = np.array([i for i in np.argsort(t) if ci[i] == c])
        if not len(q):
            continue
        ok = q[inc[q] & np.isfinite(y[q])]
        if len(ok):
            ends.append([t[ok][-1], float(y[ok][-1]), name])
    ends.sort(key=lambda e: e[1])
    if ends:
        ends[0][1] = max(ends[0][1], lo + 0.6 * gap)      # clear of the x axis
    for j in range(1, len(ends)):
        if ends[j][1] - ends[j - 1][1] < gap:
            ends[j][1] = ends[j - 1][1] + gap
    for x_, y_, name in ends:
        ax.text(x_ + 0.02 * t.max(), y_, name, va="center", fontsize=7.5, color="#374151")


def figure_checks(res, out_base, formats=("png", "pdf"), dpi=200):
    """Mass balance by MS (and by UV on the Shimadzu) - the checks behind the conversion."""
    if res["method"] != "ratio" and not res["uv"]:
        return []
    plt = X._style()
    sp = res["species"]
    uvp = _uv_shared(res)
    npan = (1 if res["method"] == "ratio" else 0) + (1 if uvp is not None else 0)
    if not npan:
        return []
    fig, axs = plt.subplots(1, npan, figsize=(7.1 if npan == 2 else 4.2, 3.35), squeeze=False)
    axs = list(axs[0])
    H = fig.get_figheight()
    fig.subplots_adjust(left=0.1 if npan == 2 else 0.16, right=0.94 if npan == 2 else 0.86, top=1 - 0.86 / H,
                        bottom=0.95 / H, wspace=0.42)
    fig.text(0.02, 1 - 0.12 / H, "Checks  ·  " + scheme_text(res), fontsize=9, fontweight="bold", va="top")
    cols = cond_colours(len(res["conds"]))
    t, ci, inc = res["t"], res["cond_index"], res["include"]
    sub = []
    if res["method"] == "ratio":
        ax = axs.pop(0)
        k, pk = res["ratio_k"], res["pk"]
        Xa = np.where(res["detected"][:, k], res["areas"][:, k], 0.0)
        Pa = np.where(res["detected"][:, pk], res["areas"][:, pk], 0.0)
        sc = 10 ** int(math.floor(math.log10(max(np.nanmax(Xa), np.nanmax(Pa), 1))))
        for c, name in enumerate(res["conds"]):
            q = ci == c
            ax.plot(Pa[q & inc] / sc, Xa[q & inc] / sc, "o", color=cols[c], ms=5.5, mec="white", mew=0.8,
                    label=name, zorder=3)
            for i in np.where(q & ~inc)[0]:
                _mark_excluded(ax, Pa[i] / sc, Xa[i] / sc, cols[c])
            if res["fit"] and res["fit"]["slope"] > 0:
                x0 = res["fit"]["x0"][name]
                xx = np.linspace(0, Pa.max() * 1.05, 20)
                ax.plot(xx / sc, (x0 - res["fit"]["slope"] * xx) / sc, color=cols[c], lw=0.8, ls=(0, (3, 2)),
                        zorder=1)
        e = int(round(math.log10(sc)))
        ax.set_xlabel(f"{sp[pk]['name']} XIC area (×10$^{{{e}}}$)")
        ax.set_ylabel(f"{sp[k]['name']} XIC area (×10$^{{{e}}}$)")
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
        ax.legend(frameon=False, fontsize=7, loc="lower left")
        ax.set_title("c  Mass balance (MS)", loc="left", fontsize=8.5, fontweight="bold")
        if res["fit"] and res["fit"]["rms_pct"] is not None:
            ax.text(0.97, 0.97, f"dashed: one slope (r = {res['r']:.2f}),\nown start per condition\n"
                    f"scatter ±{res['fit']['rms_pct']:.0f} %", transform=ax.transAxes, ha="right", va="top",
                    fontsize=6.5, color=GREY)
        sub.append("c: points on their dashed line = no loss beyond the product; a condition off its line, or "
                   "bending away, = material going elsewhere or a different MS response")
    if uvp is not None:
        ax = axs.pop(0)
        y = uvp["areas"]
        top = np.nanmax(y) if np.isfinite(y).any() else 1
        ax.set_ylim(0, top * 1.25)
        _lines(ax, res, y)
        _lines_relabel(ax, res, y)
        names = " + ".join(sp[k]["name"] for k in uvp["species"])
        ax.set_ylabel(f"UV {res['uv']['wavelength']} nm area")
        ax.set_title(f"d  UV, {names}", loc="left", fontsize=8.5, fontweight="bold")
        w = uvp["window"]
        ax.text(0.97, 0.06, f"window {w[0]:.2f}–{w[1]:.2f} min\n(UV→MS delay {res['uv']['delay']:.2f} min)",
                transform=ax.transAxes, ha="right", fontsize=6.5, color=GREY)
        sub.append("d: flat or changing smoothly with conversion = the material stays in this peak")
    fig.text(0.02, 1 - 0.36 / H, "Only interpretable with points spread across the reaction.", fontsize=7,
             color=GREY, va="top")
    fig.text(0.02, 0.1 / H, "\n".join(sub), fontsize=6.3, color=GREY)
    return _save(fig, plt, out_base, formats, dpi)


def _uv_shared(res):
    """The UV window holding the ratio reactant and the product (or else the product's)."""
    if not res["uv"]:
        return None
    want = [res["ratio_k"], res["pk"]] if res["ratio_k"] is not None else [res["pk"]]
    for p in res["uv"]["peaks"]:
        if all(k in p["species"] for k in want if k is not None):
            return p
    for p in res["uv"]["peaks"]:
        if res["pk"] in p["species"]:
            return p
    return None


# --------------------------------------------------------------------------------------
# Tables
# --------------------------------------------------------------------------------------
def write_csv(res, out_dir, stem):
    sp = res["species"]
    path = os.path.join(out_dir, f"{stem}_data.csv")
    order = sorted(range(len(res["runs"])), key=lambda i: (res["cond_index"][i], res["t"][i]))
    uvp = res["uv"]["peaks"] if res["uv"] else []
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        head = ["condition", "time_min", "run", "used"]
        for s in sp:
            head += [f"{s['name']}_area", f"{s['name']}_detected", f"{s['name']}_sn", f"{s['name']}_rt"]
        head += [f"conversion_of_{sp[res['lim']]['name']}_pct"]
        if res["method"] == "ratio":
            head += [f"converted_{sp[res['ratio_k']]['name']}_pct"]
        for k in res["others"]:
            head += [f"{sp[k]['name']}_left_pct"]
        for p in uvp:
            head += ["UV_" + "+".join(sp[k]["name"] for k in p["species"]) + "_area"]
        w.writerow(head)
        for i in order:
            fr = res["files"][i]
            row = [res["runs"][i]["condition"], f"{res['t'][i]:g}", fr["name"], "yes" if res["include"][i] else "no"]
            for k in range(len(sp)):
                c = fr["compounds"][k]
                if c.get("missing"):
                    row += ["", "outside scan range", "", ""]
                else:
                    row += [f"{c['area']:.6g}", "yes" if c["detected"] else "no", f"{min(c['sn'], 99999):.1f}",
                            f"{c['apex_rt']:.3f}"]
            row += [_c(res["conv"][i])]
            if res["method"] == "ratio":
                row += [_c(res["raw_f"][i])]
            for k in res["others"]:
                row += [_c(res["others"][k]["values"][i])]
            for p in uvp:
                row += [_c(p["areas"][i], "{:.4g}")]
            w.writerow(row)
    path2 = os.path.join(out_dir, f"{stem}_method.txt")
    with open(path2, "w") as f:
        f.write(method_text(res))
    return [path, path2]


def _c(v, fmt="{:.1f}"):
    return "" if v is None or not np.isfinite(v) else fmt.format(v)


def method_text(res):
    sp = res["species"]
    L_ = [scheme_text(res), ""]
    for s in sp:
        L_.append(f"  {s['role']}  {s['name']:30s} M {s['mono']:.4f}" + (f"   {s['eq']:g} eq" if s["role"] in "AB" and
                                                                         res["kind"] == "AB" else "")
                  + ("" if s["seen"] else "   NOT DETECTED"))
    L_.append("")
    if res["method"] == "ratio":
        L_.append(f"Conversion: ratio method on {sp[res['ratio_k']]['name']} and {sp[res['pk']]['name']}, "
                  f"f = (P/r)/(P/r + X) in each injection.")
        L_.append(f"Response ratio r = {res['r']:.3f} ({res['r_src']}).")
        if res["fit"]:
            per = ", ".join(f"{k} {v:.2f}" for k, v in res["fit"]["per_condition"].items())
            L_.append(f"Mass-balance fit: one slope, own start per condition; scatter ±{res['fit']['rms_pct']:.1f} %"
                      + (f"; per condition alone: {per}" if per else ""))
        if res["ratio_k"] != res["lim"] or (res["kind"] == "AB" and sp[res["ratio_k"]]["eq"] != sp[res["lim"]]["eq"]):
            L_.append(f"Limiting reactant {sp[res['lim']]['name']}: conversion = f × "
                      f"{sp[res['ratio_k']]['eq']:g} / {sp[res['lim']]['eq']:g}.")
    elif res["method"] == "reactant":
        L_.append(f"Conversion from {sp[res['ratio_k']]['name']} alone, against its first time point.")
    else:
        L_.append(f"Product only: area relative to the highest point of each condition.")
    if res["uv"]:
        L_.append(f"UV {res['uv']['wavelength']} nm, UV->MS delay {res['uv']['delay']:.3f} min; windows: " +
                  "; ".join(f"{'+'.join(sp[k]['name'] for k in p['species'])} {p['window'][0]:.2f}-{p['window'][1]:.2f}"
                            for p in res["uv"]["peaks"]))
    excl = [f"{res['runs'][i]['condition']} {res['t'][i]:g} min" for i in range(len(res["runs"])) if not res["include"][i]]
    if excl:
        L_.append("Left out: " + ", ".join(excl))
    if res["warnings"]:
        L_ += ["", "Notes:"] + [f"  - {w_}" for w_ in res["warnings"]]
    return "\n".join(L_) + "\n"


# --------------------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------------------
def run(runs, scheme, out_dir, r_fixed=None, log_axis=True, adducts=(), tol=None, sn_min=10.0, cache=None,
        say=print, dpi=200, formats=("png", "pdf")):
    res = analyse(runs, scheme, r_fixed, adducts, tol, sn_min, cache, say)
    os.makedirs(out_dir, exist_ok=True)
    stem = "kinetics"
    figs = {"summary": [os.path.basename(p) for p in figure_summary(res, os.path.join(out_dir, stem + "_summary"),
                                                                     formats, dpi)],
            "checks": [os.path.basename(p) for p in figure_checks(res, os.path.join(out_dir, stem + "_checks"),
                                                                   formats, dpi)],
            "raw": []}
    for c, name in enumerate(res["conds"]):
        safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)
        ps = figure_raw(res, c, os.path.join(out_dir, f"{stem}_raw_{c + 1}_{safe}"), log_axis, formats, dpi)
        figs["raw"].append({"condition": name, "files": [os.path.basename(p) for p in ps]})
    csvs = [os.path.basename(p) for p in write_csv(res, out_dir, stem)]
    sp = res["species"]
    table = []
    for i in sorted(range(len(res["runs"])), key=lambda i: (res["cond_index"][i], res["t"][i])):
        fr = res["files"][i]
        table.append({"condition": res["runs"][i]["condition"], "minutes": float(res["t"][i]),
                      "file": res["runs"][i]["file"], "used": bool(res["include"][i]),
                      "flags": res["runs"][i].get("flags", []),
                      "areas": [None if fr["compounds"][k].get("missing") else
                                {"area": fr["compounds"][k]["area"], "detected": fr["compounds"][k]["detected"],
                                 "sn": round(min(fr["compounds"][k]["sn"], 99999), 1)} for k in range(len(sp))],
                      "conversion": None if not np.isfinite(res["conv"][i]) else round(float(res["conv"][i]), 1),
                      "others": {sp[k]["name"]: (None if not np.isfinite(v["values"][i]) else
                                                 round(float(v["values"][i]), 1)) for k, v in res["others"].items()}})
    return {"species": [{"role": s["role"], "name": s["name"], "mono": round(s["mono"], 4), "eq": s["eq"],
                         "seen": s["seen"], "missing": s["missing"]} for s in sp],
            "conditions": res["conds"], "method": res["method"],
            "limiting": sp[res["lim"]]["name"],
            "ratio_with": sp[res["ratio_k"]]["name"] if res["ratio_k"] is not None else None,
            "r": res["r"], "r_src": res["r_src"],
            "fit_scatter": res["fit"]["rms_pct"] if res["fit"] else None,
            "r_per_condition": res["fit"]["per_condition"] if res["fit"] else {},
            "uv": None if not res["uv"] else {"wavelength": res["uv"]["wavelength"], "delay": res["uv"]["delay"]},
            "table": table, "figures": figs, "csv": csvs, "warnings": res["warnings"],
            "method_text": method_text(res)}


if __name__ == "__main__":
    import argparse
    import glob
    ap = argparse.ArgumentParser(description="Reaction progress from LC-MS time points")
    ap.add_argument("files", nargs="+")
    ap.add_argument("--A", required=True, help="name=mass[@eq]")
    ap.add_argument("--B", help="name=mass[@eq]")
    ap.add_argument("--P", required=True, help="name=mass")
    ap.add_argument("--out", default="kinetics_out")
    ap.add_argument("--linear", action="store_true", help="linear area axis in the raw figures")
    ap.add_argument("--r", type=float)
    a = ap.parse_args()

    def sp_(txt):
        name, rest = txt.split("=", 1)
        mass, _, eq = rest.partition("@")
        return {"name": name, "mass": mass, "eq": eq or 1}

    sch = {"kind": "AB" if a.B else "A", "A": sp_(a.A), "P": sp_(a.P)}
    if a.B:
        sch["B"] = sp_(a.B)
    import raw_reader as RR
    paths = [q for p in a.files for g in sorted(glob.glob(p)) for q in RR.expand(g)]
    gs_ = guess([os.path.basename(p) for p in paths])
    runs_ = [{"path": p, "file": os.path.basename(p), "label": os.path.basename(p), **g} for p, g in zip(paths, gs_)]
    out = run(runs_, sch, a.out, a.r, not a.linear)
    print(out["method_text"])
    for row in out["table"]:
        print(f"{row['condition']:10s} {row['minutes']:7g}  conv {row['conversion']}  {row['others']}")
