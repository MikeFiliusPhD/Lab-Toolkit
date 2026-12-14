#!/usr/bin/env python3
"""What kind of mass spectrometer produced this file, measured rather than declared.

The tool used to read one flag out of the mzML - "profile spectrum" or not - and
decide everything from it: how wide an XIC window to sum, how many decimals to print,
whether to quote ppm. That flag records how the data was EXPORTED, not how well the
instrument resolves, and the two come apart in both directions:

  - A QTOF exported centroided is labelled "centroid", so a tool that trusts the
    label sums +-0.35 Da windows and prints one decimal on data accurate to 0.001.
    Everything the instrument bought you is thrown away. This is the normal msconvert
    export, so it is not a corner case.
  - A quadrupole exported in profile mode is labelled "profile", so the same tool
    sums +-0.02 Da windows on unit-resolution data and finds nothing - which looks
    exactly like "the compound is not there", the worst failure this tool can have.

So: measure it. Two regimes, because centroided data has no peak shape left to
measure:

  profile data     - fit the width of a strong peak. Resolving power is m/z over
                     the width at half height, which is the textbook definition and
                     needs no assumptions.
  centroided data  - the peaks are single sticks, so width is gone. What survives is
                     the GRANULARITY of the reported m/z values: a quadrupole reports
                     on a coarse grid (0.05 Da steps, two decimals), while a
                     centroided QTOF reports wherever the centroid actually fell.
                     The spacing between distinct reported values gives it away.

Measured on real files from the Pomplun lab:
  SCIEX QTOF, profile    52 points across a peak, FWHM 0.015 Da  -> R ~ 57000
  Shimadzu LCMS2020      1 point per peak, values on a 0.05 grid -> unit resolution
"""
from __future__ import annotations

import numpy as np

# Below this resolving power, treat it as a unit-resolution instrument: wide XIC
# windows, one decimal, no ppm. The gap between a quadrupole (R ~ 1000) and any
# TOF or Orbitrap (R > 10000) is an order of magnitude, so the threshold is not
# delicate - anything in 3000-8000 would do.
UNIT_MAX_R = 5000.0

# A reported-m/z grid coarser than this means the instrument is not telling us
# anything below it, so neither should we. A quad on a 0.05 Da grid lands here;
# a centroided QTOF reports essentially continuous values and does not.
COARSE_GRID_DA = 0.02


def _peak_width(mz, inten, frac=0.5):
    """Width of the base peak at a fraction of its height, in Da.

    Returns None when the peak is a single stick - which is the signal that this is
    centroided data, not a failure.
    """
    if mz is None or len(mz) < 3:
        return None
    j = int(np.argmax(inten))
    top = float(inten[j])
    if top <= 0:
        return None
    half = top * frac
    # walk out from the apex while the signal stays above half height
    lo = j
    while lo > 0 and inten[lo - 1] >= half:
        lo -= 1
    hi = j
    while hi < len(inten) - 1 and inten[hi + 1] >= half:
        hi += 1
    if hi == lo:
        return None                      # one point: a stick, no width to measure
    return float(mz[hi] - mz[lo]), float(mz[j])


#   Candidate grids, coarsest first. A quadrupole reports every m/z as an exact
#   multiple of its grid; nothing else does.
_GRIDS = (0.1, 0.05, 0.02, 0.01, 0.005, 0.001)


def _quantisation(mz, hit=0.95):
    """The grid the reported m/z values are quantised to, in Da, or None if none.

    NOT the gap between peaks - that is about 1 Da on any instrument, because that
    is where isotopes are, so it says nothing about resolution. What separates a
    quadrupole from a centroided TOF is that the quadrupole reports on a fixed grid:
    on the Pomplun LCMS2020 every single value is an exact multiple of 0.05 Da,
    while on the QTOF 0.2 % are, which is chance.

    This survives centroiding, which is the whole point: a centroid computed from
    profile data lands wherever the peak's centre of mass is, never on a round grid.
    """
    if mz is None or len(mz) < 8:
        return None
    v = np.asarray(mz, float)
    for step in _GRIDS:
        r = np.abs(v / step - np.round(v / step))
        if np.mean(r < 1e-3) >= hit:
            return float(step)
    return None


def measure(run, iter_spectra, scans=None, nscan=12):
    """Look at a handful of the strongest scans and decide what this instrument is.

    Returns a dict:
        resolving   estimated resolving power, or None when it cannot be measured
        unit        True if this should be treated as a unit-resolution instrument
        centroided  True if the peaks arrive as single sticks
        tol         the m/z half-window to use for an XIC, in Da
        decimals    how many decimal places are honest to print
        ppm         whether quoting a ppm error is meaningful
        why         one line saying how it was decided, for the report
    """
    rt = np.asarray(run.rt, float)
    if scans is None:
        n = len(rt)
        mid = n // 2
        scans = sorted({max(0, min(n - 1, mid + k)) for k in range(-nscan // 2, nscan // 2)})

    widths, centres, grids, sticky = [], [], [], 0
    seen = 0
    for _, mz, inten in iter_spectra(run, scans):
        if mz is None or not len(mz):
            continue
        seen += 1
        got = _peak_width(mz, inten)
        if got is None:
            sticky += 1
        else:
            w, c = got
            if w > 0:
                widths.append(w)
                centres.append(c)
        g = _quantisation(mz)
        grids.append(g)

    if not seen:
        return _verdict(None, True, False, "no spectra could be read; assuming unit resolution")

    centroided = sticky >= max(1, seen // 2)
    # a file is on a grid only if essentially every scan says so
    on_grid = [g for g in grids if g is not None]
    grid = (max(on_grid) if len(on_grid) >= max(1, len(grids) * 3 // 4) else None)

    if not centroided and widths:
        w = float(np.median(widths))
        c = float(np.median(centres))
        R = c / w if w > 0 else None
        return _verdict(R, (R or 0) < UNIT_MAX_R, False,
                        f"peak width {w:.4f} Da at m/z {c:.1f} measured from the profile "
                        f"data, so resolving power is about {R:,.0f}")

    # centroided: no width survives, so judge by how finely m/z is reported
    if grid is not None and grid >= COARSE_GRID_DA:
        return _verdict(None, True, True,
                        f"every reported m/z is an exact multiple of {grid:g} Da, which is a "
                        f"quadrupole reporting on its grid")
    return _verdict(20000.0, False, True,
                    "peaks arrive as single sticks but the m/z values are not on any grid, so "
                    "they are centroids computed from high-resolution data")


def _verdict(R, unit, centroided, why):
    return {
        "resolving": R,
        "unit": bool(unit),
        "centroided": bool(centroided),
        # A quadrupole needs a window wide enough to catch a peak it has placed
        # imprecisely; a TOF would only collect neighbours with the same window.
        "tol": 0.35 if unit else 0.02,
        "decimals": 1 if unit else 4,
        "ppm": not unit,
        "why": why,
    }
