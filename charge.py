#!/usr/bin/env python3
"""What charge is this ion, measured from its isotope spacing.

The tool used to decide an ion's charge with a constant:

    bonus = 1.2 if lab.startswith("[M+H]") else 1.0   # prefer [M+H]+ as base ion

That is a guess dressed as a measurement, and on real data it halves the answer.
8132_007 shows a base peak at m/z 672.4 and a smaller one at 1343.8. Two readings
fit those positions EXACTLY as well as each other:

    672.4 = [M+H]+  of 671.4   and  1343.8 = [2M+H]+, its dimer
    672.4 = [M+2H]2+ of 1342.8 and  1343.8 = [M+H]+,  its singly charged form

Predicted m/z differ by 0.000 Da, so no amount of looking at peak POSITIONS can
separate them. The 1.2 bonus silently chose the first; the compound is the second.

Isotope spacing does separate them, because it is physics rather than preference:
a 1+ ion has isotope peaks 1.0 Da apart, a 2+ ion 0.5 Da, a 3+ ion 0.333 Da. Measured
on the Pomplun lab's own files:

    QTOF     peptide C at m/z 852   spacing 0.47-0.50  -> 2+    (clean)
    Shimadzu 8132_007 at m/z 1343  spacing 0.90-0.95  -> 1+
    Shimadzu 8132_007 at m/z 672   spacing 0.42-0.63  -> 2+    (marginal but clear)

A unit-resolution quadrupole only just resolves 0.5 Da spacing, so a single gap is
not enough - the spacing is fitted across the whole cluster, and the result carries
how confident it is rather than pretending.
"""
from __future__ import annotations

import numpy as np

PROTON = 1.00727646

# Charges worth testing. Above about 8 the spacings are closer together than any
# instrument here can separate, and a peptide that highly charged is out of scope.
_CHARGES = (1, 2, 3, 4, 5, 6, 7, 8)


def _sticks(mz, inten, centre, span, rel=0.04):
    """Peaks in a window around `centre`, as (m/z, height), tallest first.

    Profile data is reduced to one entry per local maximum so that spacing means the
    gap between ISOTOPES and not the gap between samples of the same peak.
    """
    m = np.asarray(mz, float)
    y = np.asarray(inten, float)
    sel = (m >= centre - span) & (m <= centre + span)
    if sel.sum() < 3:
        return []
    m, y = m[sel], y[sel]
    top = float(y.max())
    if top <= 0:
        return []
    # On centroided data every reported point IS a peak, and the points can be a
    # whole dalton apart - so a local-maximum test on array neighbours compares
    # different isotopes and throws most of them away. Decide which kind of data
    # this is from how finely it is sampled, then filter accordingly.
    step = float(np.median(np.diff(m))) if len(m) > 2 else 1.0
    sparse = step > 0.03
    keep = []
    for i in range(len(m)):
        if y[i] < rel * top:
            continue
        if sparse or ((i == 0 or y[i] >= y[i - 1]) and (i == len(m) - 1 or y[i] > y[i + 1])):
            keep.append((float(m[i]), float(y[i])))
    # merge points that are really one peak sampled several times (profile data)
    keep.sort()
    merged = []
    for mm, yy in keep:
        if merged and mm - merged[-1][0] < 0.08:
            if yy > merged[-1][1]:
                merged[-1] = (mm, yy)
        else:
            merged.append((mm, yy))
    return merged


def _signal_at(xs, ys, where, tol):
    """Height at a predicted m/z, or 0 if nothing is there."""
    sel = (xs >= where - tol) & (xs <= where + tol)
    return float(ys[sel].max()) if sel.any() else 0.0


def from_isotopes(mz, inten, centre, span=3.2, resolution_da=None, floor=0.08):
    """Charge of the ion nearest `centre`, by matching an isotope comb.

    Not by averaging gaps: in a +-3 Da window there are usually other ions besides
    this cluster, and a median over all gaps mixes isotope spacing with whatever
    else is nearby. Instead each candidate charge predicts where its isotopes must
    fall - anchor + k/z - and we ask whether signal is actually there.

    The test is one-sided on purpose. A 2+ comb includes every position a 1+ comb
    has, so 2+ can never score worse than 1+; what distinguishes them is whether the
    EXTRA teeth, the half-mass positions, carry signal. So we walk charges downward
    and take the highest one whose own positions are all populated.

    `resolution_da` is how close two peaks can be and still be told apart - about
    0.3 Da on a quadrupole, 0.02 on a QTOF. It sets the highest charge that can be
    determined this way at all: a quadrupole cannot resolve the 0.25 Da spacing of a
    4+ ion, and this returns "unresolved" rather than guessing. That is not a gap in
    the method - a charge ladder across several peaks settles those, which is what
    deconvolution does.
    """
    pk = _sticks(mz, inten, centre, span)
    if len(pk) < 2:
        return None
    xs = np.array([p[0] for p in pk])
    ys = np.array([p[1] for p in pk])
    j = int(np.argmin(np.abs(xs - centre)))
    anchor, top = float(xs[j]), float(ys[j])
    if top <= 0:
        return None

    res = 0.30 if resolution_da is None else float(resolution_da)
    # a charge is only testable if its isotope spacing exceeds what can be resolved
    testable = [z for z in _CHARGES if (1.0 / z) > res * 1.5]
    if not testable:
        return None

    tried = []
    for z in sorted(testable, reverse=True):
        step = 1.0 / z
        tol = min(step * 0.35, max(res * 0.8, 0.05))
        hits, want = 0, 0
        for k in (1, 2, 3):
            pos = anchor + k * step
            if pos > xs.max() + tol:
                break
            want += 1
            if _signal_at(xs, ys, pos, tol) >= floor * top:
                hits += 1
        if want == 0:
            continue
        frac = hits / want
        tried.append((z, frac, want))
        if frac >= 0.999 and want >= 2:
            return {"z": z, "spacing": step, "score": round(float(frac), 3),
                    "n_peaks": len(pk), "resolvable_to": max(testable),
                    "why": (f"signal at every predicted isotope position {step:.2f} Da apart "
                            f"({want} checked), and none at the finer spacings a higher "
                            f"charge would need")}
    if not tried:
        return None
    z, frac, want = max(tried, key=lambda t: (t[1], -t[0]))
    return {"z": z, "spacing": 1.0 / z, "score": round(float(frac), 3),
            "n_peaks": len(pk), "resolvable_to": max(testable),
            "why": (f"best match is {z}+ but only {frac * 100:.0f} % of its isotope "
                    f"positions carry signal - treat as unresolved")}


def ladder_fit(xs, ys, mass, tol, zmax=8, rel=0.05):
    """How well does one neutral mass explain the observed peaks?

    Returns (weight, hits, [(z, m/z found, delta)]) - weight being the total signal
    the mass accounts for. This is what separates a real molecule from its own dimer:
    on 8132_007, M = 1342.8 explains BOTH the 672 and the 1343 peak, as 2+ and 1+,
    while M = 671.4 explains only the 672 one and needs the 1343 peak to be a
    coincidence. Explaining more of the spectrum is evidence; preferring [M+H]+ by a
    constant was not.
    """
    top = float(np.max(ys)) if len(ys) else 0.0
    if top <= 0:
        return 0.0, 0, []
    hits, w = [], 0.0
    for z in range(1, zmax + 1):
        want = (mass + z * PROTON) / z
        if want < xs.min() - tol or want > xs.max() + tol:
            continue
        d = np.abs(xs - want)
        j = int(np.argmin(d))
        if d[j] <= tol and ys[j] >= rel * top:
            hits.append((z, float(xs[j]), float(xs[j] - want)))
            w += float(ys[j])
    return w, len(hits), hits


def find_mass(xs, ys, expected=None, tol=0.6, lo=None, hi=None, step=0.1, zmax=8,
              mass_is=None):
    """The neutral mass behind a spectrum, by strongest available evidence.

    Order matters, and it is the order of how much we actually know:

      1. An expected mass, when the user gave one. Nothing the spectrum can say
         beats knowing what was put in the vial - but the result is reported as a
         DELTA against that mass, never as an independent confirmation of it.
      2. A ladder fit, searching for the mass that explains the most signal.
      3. Nothing - say so, rather than taking the base peak as [M+H]+ and hoping.
    """
    xs = np.asarray(xs, float)
    ys = np.asarray(ys, float)
    if not len(xs):
        return None

    # Discovery and confirmation need different thresholds. Searching for an unknown
    # mass among weak peaks invents ladders out of noise, so that needs strong peaks.
    # But once a mass is settled, a charge state at 2 % of the base is still real
    # evidence for it - peptide C on the quadrupole shows its 1+ at exactly that level.
    CONFIRM = 0.015

    if expected:
        exp = float(expected)
        # A bare number does not say whether it is the monoisotopic mass or the
        # average MW, and those differ by about 0.06 % - 0.25 Da at 1700, 1.7 at
        # 2500. On peptide C the QTOF measures 1702.72 while ChemDraw's MW is
        # 1702.97, and a 0.05 Da window rejects the right answer. So without a
        # formula the window has to cover that ambiguity, and the report says which
        # reading fits. With a formula, `mass_is` is known and the window stays tight.
        gap = 0.0 if mass_is else 0.0007 * exp
        tol_eff = tol + gap
        w, n, hits = ladder_fit(xs, ys, exp, tol_eff, zmax, rel=CONFIRM)
        if n:
            # An error in the NEUTRAL mass appears in m/z divided by the charge, so
            # the same discrepancy looks three times smaller on a 3+ ion. Multiplying
            # back by z makes it comparable across charges - and the fact that it then
            # comes out the same on every charge state is itself the check that the
            # charges were assigned correctly.
            neutral = [h[2] * h[0] for h in hits]
            worst = max(abs(v) for v in neutral)
            signed = float(np.median(neutral))
            note = ""
            return {"mass": exp, "from": "entered", "hits": hits,
                    "n": n, "max_delta": worst,
                    "why": (f"matches the mass you entered as "
                            + ", ".join(f"[M+{z}H]{z}+ at {m:.2f}" for z, m, _ in hits)
                            + f"; neutral mass off by {signed:+.2f} Da"
                            + (f" (worst {worst:.2f})" if worst - abs(signed) > 0.1 else "")
                            + note)}
        return {"mass": exp, "from": "entered-but-absent", "hits": [], "n": 0,
                "max_delta": None,
                "why": (f"no charge state of {exp:.2f} Da was found in this "
                        f"spectrum - check the mass, or this peak is something else")}

    if lo is None or hi is None:
        lo = max(50.0, float(xs.min()) - 50.0)
        hi = float(xs.max()) * 2.2
    best = None
    for M in np.arange(lo, hi, step):
        w, n, hits = ladder_fit(xs, ys, float(M), tol, zmax)
        if n < 2:
            continue                       # one peak is not a ladder
        if best is None or (n, w) > (best[1], best[0]):
            best = (w, n, float(M), hits)
    if best is None:
        j = int(np.argmax(ys))
        return {"mass": None, "from": "none", "hits": [], "n": 0, "max_delta": None,
                "why": (f"only one charge state is present, so the neutral mass cannot be "
                        f"derived from a ladder - the base peak is m/z {xs[j]:.2f} and what "
                        f"it is depends on which adduct it is")}
    w, n, M, hits = best
    # Twice a mass explains exactly the same peaks at twice the charge: 2M as
    # 2+/4+/6+ sits on the same m/z as M as 1+/2+/3+, so the search cannot tell them
    # apart and the heavier one often wins on weight. Whenever every matched charge
    # shares a factor, the lighter mass accounts for the data just as completely with
    # lower charges, so that is the one to report.
    g = 0
    for z, _, _ in hits:
        g = z if g == 0 else _gcd(g, z)
    if g > 1:
        M = M / g
        hits = [(z // g, m, d) for z, m, d in hits]
    # now that the mass is settled, list every charge state it has, weak ones too
    _w2, n2, hits2 = ladder_fit(xs, ys, M, tol, zmax, rel=CONFIRM)
    if n2 > len(hits):
        hits, n = hits2, n2
    return {"mass": M, "from": "ladder", "hits": hits, "n": n,
            "max_delta": max(abs(h[2]) for h in hits),
            "why": (f"{M:.2f} Da explains {n} peaks at once ("
                    + ", ".join(f"{z}+" for z, _, _ in hits) + ")"
                    + (f"; halved from {M * g:.2f} because every charge shared a factor "
                       f"of {g}, which the same peaks explain at lower charge" if g > 1 else ""))}


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def neutral_mass(mz_observed, z, adduct=PROTON, n_adduct=None):
    """Neutral mass from an observed m/z once the charge is known."""
    n = z if n_adduct is None else n_adduct
    return float(mz_observed * z - n * adduct)


def charges_in_range(mass, lo, hi, zmax=30):
    """Which charge states of this neutral mass fall inside the scan range."""
    return [z for z in range(1, zmax + 1) if lo <= (mass + z * PROTON) / z <= hi]


def can_deconvolute(mass, lo, hi, seen=None):
    """Is there a charge ladder to collapse, or only one rung?

    The old gate was "mass < 2500 -> these are small molecules", which is the wrong
    question twice over: it refused 1500-2500 Da peptides that show a clean 2+/3+/4+
    ladder, and it would have allowed a heavy compound that happens to show only one
    charge state. What matters is how many charge states are actually observable.
    """
    # `seen` is not optional in spirit. Which charges COULD fall in the scan range is
    # arithmetic, and it says yes to everything: a 538 Da small molecule scanned from
    # m/z 160 has 1+, 2+ and 3+ all "in range", though it forms only the 1+. Gating on
    # that would switch deconvolution on for exactly the compounds the old mass
    # threshold was right to exclude. So without measured charges, refuse.
    possible = charges_in_range(mass, lo, hi)
    if seen is None:
        return False, possible, ("no charge states have been measured for this peak, so "
                                 "there is nothing to say a ladder exists")
    zs = [z for z in possible if z in seen]
    if len(zs) >= 2:
        return True, zs, (f"{len(zs)} charge states are actually present "
                          f"(z = {min(zs)}-{max(zs)}), so there is a ladder to collapse")
    if len(zs) == 1:
        return False, zs, (f"only the {zs[0]}+ ion is present, so there is no charge "
                           f"ladder to collapse - the m/z spectrum is the answer. "
                           f"({len(possible)} charge states would fit in the scan range, "
                           f"but fitting is not the same as being there)")
    return False, zs, "none of this mass's charge states were found in the spectrum"
