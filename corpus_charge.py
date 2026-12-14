"""Regression check: the charge/adduct assignment on the real corpus."""
import sys, glob, numpy as np, yaml
sys.path.insert(0, "/home/claude/work/lcmsfig")
import lcms_fig as L

C = "/home/claude/work/corpus"
man = yaml.safe_load(open(f"{C}/manifest.yaml"))
plain = lambda s: s.replace("$", "").replace("^", "").replace("{", "").replace("}", "")
bad = 0
for f in man["files"]:
    e = f.get("expect") or {}
    want = e.get("base_ion")
    if not want:
        continue
    mz = glob.glob(f"{C}/files/{f['name']}.mzML")
    if not mz:
        print(f"SKIP {f['name']} (no mzML)"); continue
    run = L.read_header(mz[0])
    if run.rt is None or not len(run.rt):
        print(f"SKIP {f['name']} (no scans)"); continue
    # average the spectrum over the tallest TIC region
    j = int(np.argmax(run.tic))
    lo, hi = max(0, j - 6), min(len(run.rt) - 1, j + 6)
    m, i = L.summed_spectrum(run, lo, hi)
    if m is None:
        print(f"SKIP {f['name']} (no averager)"); continue
    M, hits, _ = L.assign_small(m, i, run.profile, mono=f.get("mass"))
    labs = [plain(h[0]) for h in hits]
    base = plain(max(hits, key=lambda h: h[2])[0]) if hits else "-"
    ok = base == want
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {f['name']:40s} M={M:9.2f}  base={base:12s} want={want:12s} all={labs}")
print(f"\n{bad} failure(s)")
sys.exit(1 if bad else 0)
