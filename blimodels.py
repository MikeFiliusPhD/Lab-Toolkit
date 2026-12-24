"""Extra BLI kinetic models: mass transport, bivalent analyte, heterogeneous ligand.

Conventions follow the Biacore/Octet formulations so numbers are comparable with
the instrument software.  Association uses the analyte concentration C (M);
dissociation is the same system with C = 0.

Model notes, deliberately explicit because these are easy to over-read:
  m11   1:1 Langmuir.  kon (1/Ms), koff (1/s), KD = koff/kon.  Quotable.
  mtl   1:1 with mass transport.  Fitted as a DIMENSIONLESS transport number
        tn = kappa / (kon.Rmax), where kappa is the transport coefficient in
        nm/(M.s).  tn >> 1 means transport is not limiting and the model
        collapses onto m11; tn ~ 1 is partial; tn < 1 is severe.  Reporting the
        ratio rather than kappa keeps it interpretable and keeps the 1:1 limit
        inside the fitted range.
  biv   Bivalent analyte.  ka2 has units 1/(nm.s) - it is a surface-density rate,
        not a solution rate, so it is instrument- and loading-dependent and the
        "KD" from it is NOT a thermodynamic constant.
  het   Two independent ligand populations.  Eight parameters; a better fit is
        not evidence that two populations exist.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares


def _ode(rhs, y0, t):
    """Integrate rhs over the sample times t (which need not start at 0)."""
    t = np.asarray(t, float)
    if len(t) == 0:
        return np.zeros((len(y0), 0))
    t0 = t[0]
    s = solve_ivp(rhs, (t0, t[-1] + 1e-9), y0, t_eval=t, method="LSODA",
                  rtol=1e-6, atol=1e-9)
    if not s.success or s.y.shape[1] != len(t):
        return None
    return s.y


# ---------------------------------------------------------------- 1:1 + transport
def m_mtl(kon, koff, rmax, tn, C, ta, td):
    """Two-compartment mass transport, analyte near the surface at quasi-steady state.

    dR/dt = kappa.(kon.C.(Rmax-R) - koff.R) / (kappa + kon.(Rmax-R))
    with kappa = tn * kon * Rmax, so tn is the dimensionless transport number.
    tn -> inf recovers 1:1 exactly.
    """
    kappa = tn * kon * rmax
    def rhs(c):
        def f(t, y):
            r = min(max(y[0], 0.0), rmax)
            free = rmax - r
            num = kappa * (kon * c * free - koff * r)
            den = kappa + kon * free
            return [num / den if den > 0 else 0.0]
        return f

    ya = _ode(rhs(C), [0.0], ta)
    if ya is None:
        return None, None
    ra = ya[0]
    rd = None
    if td is not None:
        yd = _ode(rhs(0.0), [float(ra[-1])], td)
        if yd is None:
            return None, None
        rd = yd[0]
    return ra, rd


# ---------------------------------------------------------------- bivalent analyte
def m_biv(ka1, kd1, ka2, kd2, rmax, C, ta, td):
    """Biacore bivalent analyte.

    A + B  <-> AB   (ka1, kd1)
    AB + B <-> AB2  (ka2, kd2)
    R1 = singly bound, R2 = doubly bound, response = R1 + R2.
    """
    def rhs(c):
        def f(t, y):
            r1, r2 = y
            free = max(rmax - r1 - r2, 0.0)
            d1 = ka1 * c * free - kd1 * r1 - ka2 * r1 * free + kd2 * r2
            d2 = ka2 * r1 * free - kd2 * r2
            return [d1, d2]
        return f

    ya = _ode(rhs(C), [0.0, 0.0], ta)
    if ya is None:
        return None, None
    ra = ya[0] + ya[1]
    rd = None
    if td is not None:
        yd = _ode(rhs(0.0), [float(ya[0][-1]), float(ya[1][-1])], td)
        if yd is None:
            return None, None
        rd = yd[0] + yd[1]
    return ra, rd


def m_biv_mtl(ka1, kd1, ka2, kd2, rmax, tn, C, ta, td):
    """Bivalent analyte with mass transport on the first step.

    Only the first binding event draws analyte out of solution; the second is a
    surface-to-surface reaction, so transport limits step 1 alone.  Released
    analyte (kd1.R1) returns to the surface layer before it escapes.
    """
    kappa = tn * ka1 * rmax

    def rhs(c):
        def f(t, y):
            r1, r2 = y
            free = max(rmax - r1 - r2, 0.0)
            den = kappa + ka1 * free
            cs = (kappa * c + kd1 * r1) / den if den > 0 else 0.0
            d1 = ka1 * cs * free - kd1 * r1 - ka2 * r1 * free + kd2 * r2
            d2 = ka2 * r1 * free - kd2 * r2
            return [d1, d2]
        return f

    ya = _ode(rhs(C), [0.0, 0.0], ta)
    if ya is None:
        return None, None
    ra = ya[0] + ya[1]
    rd = None
    if td is not None:
        yd = _ode(rhs(0.0), [float(ya[0][-1]), float(ya[1][-1])], td)
        if yd is None:
            return None, None
        rd = yd[0] + yd[1]
    return ra, rd


# ---------------------------------------------------------------- heterogeneous ligand
def _one(kon, koff, rmax, C, ta, td):
    kobs = kon * C + koff
    req = rmax * kon * C / kobs if kobs > 0 else 0.0
    ra = req * (1 - np.exp(-kobs * (ta - ta[0])))
    rd = None
    if td is not None:
        rd = ra[-1] * np.exp(-koff * (td - td[0]))
    return ra, rd


def m_het(kon1, koff1, rmax1, kon2, koff2, rmax2, C, ta, td):
    """Two independent 1:1 sites, closed form - the sum of two Langmuir curves."""
    a1, d1 = _one(kon1, koff1, rmax1, C, ta, td)
    a2, d2 = _one(kon2, koff2, rmax2, C, ta, td)
    return a1 + a2, (None if d1 is None else d1 + d2)


# ---------------------------------------------------------------- generic global fit
# name: (parameter labels before Rmax, bounds lo, bounds hi) - all fitted in log space
SPEC = {
    "m11": (["kon", "koff"], [1e1, 1e-6], [1e8, 1e0]),
    "mtl": (["kon", "koff", "tn"], [1e1, 1e-6, 1e-2], [1e8, 1e0, 1e4]),
    "biv": (["ka1", "kd1", "ka2", "kd2"], [1e1, 1e-6, 1e-6, 1e-6], [1e8, 1e0, 1e3, 1e0]),
    "het": (["kon1", "koff1", "kon2", "koff2", "frac"], [1e1, 1e-6, 1e1, 1e-6, 1e-2],
            [1e8, 1e0, 1e8, 1e0, 0.99]),
    "biv_mtl": (["ka1", "kd1", "ka2", "kd2", "tn"], [1e1, 1e-6, 1e-6, 1e-6, 1e-2],
                [1e8, 1e0, 1e3, 1e0, 1e4]),
}

LABEL = {"m11": "1:1 Langmuir", "mtl": "1:1 + mass transport",
         "biv": "Bivalent analyte", "biv_mtl": "Bivalent + mass transport",
         "het": "Heterogeneous ligand"}


def _curve(model, p, rmax, C, ta, td):
    if model == "m11":
        return _one(p[0], p[1], rmax, C, ta, td)
    if model == "mtl":
        return m_mtl(p[0], p[1], rmax, p[2], C, ta, td)
    if model == "biv":
        return m_biv(p[0], p[1], p[2], p[3], rmax, C, ta, td)
    if model == "biv_mtl":
        return m_biv_mtl(p[0], p[1], p[2], p[3], rmax, p[4], C, ta, td)
    if model == "het":
        f = p[4]
        return m_het(p[0], p[1], rmax * f, p[2], p[3], rmax * (1 - f), C, ta, td)
    raise ValueError(model)


def _masks(d, win):
    a0, a1, d0, d1 = win
    ta = d["ta"] - d["ta"][0]
    ma = (ta >= a0) & (ta <= a1)
    md = None
    if d["td"] is not None:
        tt = d["td"] - d["td"][0]
        md = (tt >= d0) & (tt <= d1)
    return ma, md


def fit(data, model="m11", rmax_shared=True, win=(0, 1e9, 0, 1e9), seed=None):
    """Global fit of one model: kinetic parameters shared, Rmax shared or per sensor.

    seed: a previous fit dict (normally the 1:1 one) used to start the search.
    Returns None if nothing converged.
    """
    data = [d for d in data if d["row"].get("conc_nM")]
    if not data:
        return None
    names, lo, hi = SPEC[model]
    nk, n = len(names), len(data)
    nr = 1 if rmax_shared else n
    masks = [_masks(d, win) for d in data]
    ymax = max(float(np.max(d["ya"])) for d in data)

    def unpack(p):
        ks = np.exp(p[:nk])
        if model == "het":                       # frac is a fraction, not a rate
            ks[4] = 1 / (1 + math.exp(-p[4]))
        rm = np.exp(p[nk:nk + nr])
        return ks, (np.repeat(rm, n) if nr == 1 else rm)

    def model_all(p):
        ks, rm = unpack(p)
        out = []
        for d, r in zip(data, rm):
            ra, rd = _curve(model, ks, r, d["row"]["conc_nM"] * 1e-9, d["ta"], d["td"])
            if ra is None:
                return None
            out.append((ra, rd))
        return out

    def res(p):
        allc = model_all(p)
        if allc is None:
            return np.full(sum(int(m[0].sum()) + (0 if m[1] is None else int(m[1].sum()))
                               for m in masks), 1e3)
        o = []
        for (ra, rd), d, (ma, md) in zip(allc, data, masks):
            o.append((ra - d["ya"])[ma])
            if rd is not None:
                o.append((rd - d["yd"])[md])
        return np.concatenate(o)

    lb = [math.log(v) for v in lo] + [math.log(1e-4)] * nr
    ub = [math.log(v) for v in hi] + [math.log(50)] * nr
    if model == "het":                            # frac fitted as a logit
        lb[4], ub[4] = -4.0, 4.0

    starts = []
    if seed:
        k0 = seed["kon"], seed["koff"]
        r0 = seed["rmax"][0] if seed.get("rmax") else ymax * 1.2
        if model == "mtl":
            for tn in (0.3, 3.0, 100.0):
                starts.append(list(np.log([k0[0], k0[1], tn])) + [math.log(r0)] * nr)
        elif model == "biv":
            for a2 in (1e-3, 1e-2, 1e-1):
                starts.append(list(np.log([k0[0], k0[1], a2, k0[1] / 10])) + [math.log(r0)] * nr)
        elif model == "biv_mtl":
            for a2 in (1e-2, 1e-1):
                for tn in (0.3, 10.0):
                    starts.append(list(np.log([k0[0], k0[1], a2, k0[1] / 10, tn])) + [math.log(r0)] * nr)
        elif model == "het":
            starts.append(list(np.log([k0[0], k0[1], k0[0] / 10, k0[1] * 10])) + [0.0] + [math.log(r0)] * nr)
            starts[-1] = starts[-1][:4] + [0.0] + [math.log(r0)] * nr
        else:
            starts.append(list(np.log([k0[0], k0[1]])) + [math.log(r0)] * nr)
    if not starts:
        for kon0 in (1e4, 1e5, 1e6):
            base = {"m11": [kon0, 1e-3], "mtl": [kon0, 1e-3, 3.0],
                    "biv": [kon0, 1e-3, 1e-2, 1e-4],
                    "biv_mtl": [kon0, 1e-3, 1e-2, 1e-4, 3.0],
                    "het": [kon0, 1e-3, kon0 / 10, 1e-2]}[model]
            p = list(np.log(base))
            if model == "het":
                p = p + [0.0]
            starts.append(p + [math.log(max(ymax, 1e-3) * 1.2)] * nr)

    best = None
    for p0 in starts:
        p0 = np.clip(p0, np.array(lb) + 1e-9, np.array(ub) - 1e-9)
        try:
            r = least_squares(res, p0, bounds=(lb, ub), max_nfev=600)
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return None

    ks, rm = unpack(best.x)
    resid = best.fun
    npts, npar = len(resid), len(best.x)
    rss = float(np.sum(resid ** 2))
    rmse = float(np.sqrt(rss / npts)) if npts else float("nan")
    out = {"model": model, "label": LABEL[model], "rmse": rmse, "rss": rss,
           "n_points": npts, "n_par": npar, "aicc": aicc(rss, npts, npar),
           "par": {n_: float(v) for n_, v in zip(names, ks)},
           "rmax": [float(x) for x in rm], "fits": model_all(best.x),
           "data": data, "masks": masks, "rmax_shared": rmax_shared}
    out["kon"], out["koff"] = float(ks[0]), float(ks[1])
    out["KD_nM"] = out["koff"] / out["kon"] * 1e9 if out["kon"] > 0 else float("nan")
    out["kd_quotable"] = model in ("m11", "mtl")   # avidity models give no thermodynamic KD
    return out


def aicc(rss, n, k):
    """Small-sample corrected AIC for least squares.  Lower is better."""
    if n <= 0 or rss <= 0 or n - k - 1 <= 0:
        return float("nan")
    return n * math.log(rss / n) + 2 * k + 2 * k * (k + 1) / (n - k - 1)


def compare(fits):
    """Rank fitted models by AICc.  Returns rows with dAICc and a verdict."""
    ok = [f for f in fits if f and not math.isnan(f.get("aicc", float("nan")))]
    if not ok:
        return []
    best = min(f["aicc"] for f in ok)
    rows = []
    for f in sorted(ok, key=lambda x: x["aicc"]):
        d = f["aicc"] - best
        rows.append({"model": f["model"], "label": f["label"], "aicc": f["aicc"], "daicc": d,
                     "rmse": f["rmse"], "n_par": f["n_par"],
                     "verdict": "best" if d == 0 else
                                ("no better than the best" if d < 2 else
                                 ("weaker" if d < 10 else "rejected"))})
    return rows


# ---------------------------------------------------------------- interpretation
# What the user built, not which equation they want.
CONSTRUCT = {
    "mono": ("monovalent", "m11"),
    "biv":  ("bivalent", "biv"),
    "multi": ("multivalent", "biv"),   # no standard model above 2; bivalent is the usual
    "unknown": ("undeclared", None),   # approximation, and its parameters mean even less
}

# (declared construct, winning model) -> ranked candidate explanations.
# Each is (cause, the check that would actually settle it).  Deliberately no
# single confident story: these are alternatives, ordered by prior likelihood.
_WHY = {
 ("biv", "m11"): [
   ("Only one site is engaging: the targets on the tip are too far apart to be "
    "bridged at this loading. This is geometry, not a bad construct.",
    "Run a loading density series. Real avidity grows with density: slower "
    "dissociation and tighter apparent KD on heavier tips."),
   ("A second site is present but non-functional - incomplete assembly, misfolding "
    "or steric blocking.",
    "Mass spec for stoichiometry; compare against a monovalent version of the same binder."),
 ],
 ("biv", "het"): [
   ("A mixture of analyte valencies - incompletely assembled species alongside "
    "fully formed ones. A mixed analyte and a mixed ligand give nearly the same curves.",
    "SEC for the species distribution and mass spec for stoichiometry. "
    "The fit cannot separate these two causes."),
   ("Aggregation. Aggregates dissociate very slowly and mimic a second population.",
    "SEC on the same sample, ideally the same day."),
   ("Genuine ligand heterogeneity - denatured or misoriented target on the tip.",
    "Repeat with a fresh ligand prep, or a different immobilisation chemistry, "
    "using the same analyte batch. If the second phase follows the tip, it is the ligand."),
 ],
 ("biv", "mtl"): [
   ("Transport limited: loading too heavy or the binder too fast for analyte to "
    "reach the surface. kon from any model here is an underestimate.",
    "Lower the loading density and repeat. The model is a patch; lighter tips are the fix."),
 ],
 ("mono", "biv"): [
   ("The analyte is not behaving monovalently - most often dimerisation or aggregation, "
    "which engages two targets like a bivalent construct would.",
    "SEC on the same sample. A monomeric peak rules this out."),
   ("The binder itself dimerised during preparation or storage.",
    "SEC plus mass spec on the construct."),
 ],
 ("mono", "het"): [
   ("Ligand heterogeneity on the tip - denatured or misoriented target.",
    "Fresh ligand prep or different immobilisation, same analyte batch."),
   ("A mixed analyte preparation.",
    "SEC and LC-MS on the analyte."),
 ],
 ("mono", "mtl"): [
   ("Transport limited: loading too heavy or the binder too fast.",
    "Lower the loading density and repeat."),
 ],
}

_AS_EXPECTED = {
 "biv": ("The bivalent model fits, as the construct predicts. "
         "Report ka1 and kd1 as the first-site event. ka2 and kd2 are surface-density "
         "rates, not solution constants, so the KD from them is not quotable.",
         "Cross-check: ka1 and kd1 should match kon and koff of a monovalent version "
         "of the same binder. They describe the same event."),
 "mono": ("The 1:1 model fits, as the construct predicts. KD is quotable.", None),
}


def expected_model(declared, transport=False):
    """The model a declaration implies.  Transport is a property of the experiment
    (loading, analyte size, shaking), not of the construct, so it modifies whichever
    stoichiometry was declared rather than competing with it."""
    base = CONSTRUCT.get(declared, CONSTRUCT["unknown"])[1]
    if base is None:
        return None
    if transport:
        return "mtl" if base == "m11" else "biv_mtl"
    return base


def density_spread(loadings):
    """Is this a loading density series?  Returns (is_series, lo, hi, fold).

    The .frd already carries loading_nm per sensor, so this needs nothing extra
    from the user.  A spread of 2-fold or more is treated as a usable series:
    below that, avidity differences are inside the noise of tip-to-tip variation.
    """
    v = sorted(x for x in (loadings or []) if x and x > 0.05)
    if len(v) < 2:
        return (False, v[0] if v else None, v[0] if v else None, 1.0)
    lo, hi = v[0], v[-1]
    fold = hi / lo if lo > 0 else 1.0
    return (fold >= 2.0, lo, hi, fold)


def interpret(declared, rows, loading_nm=None, density_series=False, loadings=None):
    """Read the model comparison in the light of what the user says they built.

    rows: output of compare().  loadings: loading_nm per included sensor, which
    the reader already extracts - a density series is detected, not asked for.
    Returns a dict the UI renders; never picks a model silently.
    """
    if loadings:
        density_series, lo, hi, fold = density_spread(loadings)
        loading_nm = hi if loading_nm is None else loading_nm
    name, expect = CONSTRUCT.get(declared, CONSTRUCT["unknown"])
    if not rows:
        return {"ok": False, "headline": "No model converged.", "why": [], "limits": []}
    win = rows[0]
    # anything within 2 AICc of the best is not distinguishable from it
    tied = [r for r in rows if r["daicc"] < 2]
    out = {"construct": name, "expected": expect, "winner": win["model"],
           "tied": [r["model"] for r in tied], "rows": rows, "ok": True,
           "why": [], "limits": [], "check": None}

    if expect is None:
        out["headline"] = (f"No construct declared, so this is a description, not a conclusion. "
                           f"{win['label']} fits best.")
        out["limits"].append("Declare what you built to get the fit interpreted. "
                             "Choosing a model by fit quality alone is how extra parameters win.")
        return out

    expected_row = next((r for r in rows if r["model"] == expect), None)
    agrees = expect in [r["model"] for r in tied]
    out["agrees"] = agrees

    if agrees:
        txt, chk = _AS_EXPECTED.get(declared, ("", None))
        out["headline"] = f"Fits as expected for a {name.lower()} construct."
        out["why"] = [(txt, "")] if txt else []
        out["check"] = chk
        if len(tied) > 1:
            others = ", ".join(LABEL[m] for m in out["tied"] if m != expect)
            out["limits"].append(
                f"{others} fit this data equally well (within 2 AICc). The data does not "
                f"single out the declared model - it is consistent with it, which is weaker.")
        return out

    # disagreement, graded by how much worse the declared model is
    margin = (expected_row["daicc"] - win["daicc"]) if expected_row else float("inf")
    out["margin"] = margin
    if margin < 10:
        out["strength"] = "weak"
        out["headline"] = (
            f"{LABEL[expect]} is no better than {win['label']} here "
            f"({margin:.0f} AICc apart). The extra parameters of the declared model "
            f"earn nothing on this data - which is itself the finding.")
    else:
        out["strength"] = "strong"
        out["headline"] = (
            f"Does not fit as a {name.lower()} construct. Expected {LABEL[expect]}; "
            f"{win['label']} is better by {margin:.0f} AICc.")
    out["why"] = _WHY.get((declared, win["model"]), [])
    if not out["why"]:
        out["limits"].append(
            "No specific explanation covers this combination. Treat the fit as "
            "unexplained rather than reading the winning model as the mechanism.")

    if declared in ("biv", "multi") and win["model"] in ("m11", "mtl"):
        if loading_nm is None:
            out["limits"].append(
                "Loading density is not recorded for these sensors, so this cannot "
                "distinguish 'too few targets in reach' from 'the second site does not work'. "
                "A density series settles it; a single density never can.")
        elif not density_series:
            out["limits"].append(
                f"Only one loading level (~{loading_nm:.2f} nm) is present. One density "
                f"cannot separate geometry from a construct fault, however good the fit. "
                f"Repeat with tips loaded 3-5 fold apart.")
        else:
            out["limits"].append(
                f"A density series is present ({density_spread(loadings)[1]:.2f}-"
                f"{density_spread(loadings)[2]:.2f} nm, {density_spread(loadings)[3]:.1f}-fold). "
                f"Fit each loading level separately: if avidity is real, the heavier tips "
                f"should favour the bivalent model and the lighter ones should not.")
    out["limits"].append(
        "A better-fitting model is not a mechanism. These are alternatives to test, "
        "not a diagnosis.")
    return out
