#!/usr/bin/env python3
"""
Check raw_reader against the old route on YOUR files.

    python3 tests/check_reader.py run.lcd run.mzML [run_UV.csv]
    python3 tests/check_reader.py Combined.wiff#2 Combined-sample2.mzML

The mzML must come from msconvert (no peak picking) of the same raw file; the CSV from
convert_uv.R. Prints PASS/FAIL per check and exits non-zero on any FAIL.

What "identical" means here: same number of scans, same retention times, same number of
points per scan, intensities exactly equal, m/z equal to 1e-6 (they are bit-identical for
every real data point; a few of the zero points msconvert inserts beside each peak on the
QTOF differ by ~5e-9 m/z, which changes nothing downstream).
"""
import base64
import csv
import os
import sys
import zlib
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import raw_reader as RR  # noqa: E402

NS = "{http://psi.hupo.org/ms/mzml}"


def mzml_spectra(path):
    for _, el in ET.iterparse(path):
        if el.tag != NS + "spectrum":
            continue
        cv = {c.get("accession"): c for c in el.iter(NS + "cvParam")}
        arrs = {}
        for b in el.iter(NS + "binaryDataArray"):
            acc = {c.get("accession") for c in b.iter(NS + "cvParam")}
            raw = base64.b64decode(b.find(NS + "binary").text or "")
            if "MS:1000574" in acc:
                raw = zlib.decompress(raw)
            arr = np.frombuffer(raw, "<f8" if "MS:1000523" in acc else "<f4").astype(float)
            arrs["mz" if "MS:1000514" in acc else "int" if "MS:1000515" in acc else "x"] = arr
        st = cv["MS:1000016"]
        t = float(st.get("value")) / (60.0 if st.get("unitName") == "second" else 1.0)
        el.clear()
        yield t, arrs.get("mz", np.empty(0)), arrs.get("int", np.empty(0))


def main(raw, mzml, uvcsv=None):
    ok = True
    r = RR.open_raw(raw)                                   # raises if the self-check fails
    print(f"PASS  {raw} opened; per-scan TIC self-check passed ({len(r.rt)} scans)")
    n = pts = bad_len = 0
    dmz = dint = drt = 0.0
    for k, (t, mm, im) in enumerate(mzml_spectra(mzml)):
        if k >= len(r.rt):
            n += 1
            continue
        mz, it = r.spectrum(k)
        n += 1
        drt = max(drt, abs(t - r.rt[k]))
        if len(mz) != len(mm):
            bad_len += 1
            continue
        pts += len(mm)
        if len(mm):
            dmz = max(dmz, float(np.abs(mz - mm).max()))
            dint = max(dint, float(np.abs(it - im).max()))
    good = n == len(r.rt) and bad_len == 0 and dmz < 1e-6 and dint == 0 and drt < 1e-6
    ok &= good
    print(f"{'PASS' if good else 'FAIL'}  spectra: {n} in mzML vs {len(r.rt)} read, {bad_len} with a different "
          f"length, {pts:,} points; max |dm/z| {dmz:.1e}, max |dI| {dint:g}, max |dRT| {drt:.1e} min")
    if uvcsv:
        rows = list(csv.reader(open(uvcsv, newline="")))
        A = np.array([[float(v) for v in row] for row in rows[1:] if row], float)
        uv = r.uv()
        for j, h in enumerate(rows[0][1:], 1):
            wl = h.lower().replace("nm", "").strip()
            if wl not in uv:
                print(f"FAIL  UV {h}: not in the raw file (it has {', '.join(uv) or 'none'})")
                ok = False
                continue
            t, y = uv[wl]
            if len(y) != len(A):
                print(f"FAIL  UV {h}: {len(y)} points vs {len(A)} in the CSV")
                ok = False
                continue
            d, dt = float(np.abs(y - A[:, j]).max()), float(np.abs(t - A[:, 0]).max())
            good = d < 1e-6 * max(1.0, float(np.abs(A[:, j]).max())) and dt < 1e-5
            ok &= good
            print(f"{'PASS' if good else 'FAIL'}  UV {h} nm: {len(y)} points, max diff {d:.1e}, time diff {dt:.1e} min")
    return ok


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(2)
    sys.exit(0 if main(*sys.argv[1:4]) else 1)
