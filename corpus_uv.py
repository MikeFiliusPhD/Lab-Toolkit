"""Regression check: UV purity and saturation on the real corpus.

Guards the default (ALS) path. The Background control added a second path through
uv_integrate, and a change meant for the blank must not move the numbers for
everyone who never touches it.
"""
import sys, os, glob, yaml
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lcms_fig as L

C = os.environ.get("CORPUS", "/home/claude/work/corpus")
man = yaml.safe_load(open(f"{C}/manifest.yaml"))
bad = 0
for f in man["files"]:
    e = f.get("expect") or {}
    if not any(k in e for k in ("product_rt", "product_uv_pct", "uv_pct", "uv_saturated")):
        continue
    mz = glob.glob(f"{C}/files/{f['name']}.mzML")
    if not mz:
        print(f"SKIP {f['name']}"); continue
    sample = {"file": mz[0], "_known": []}
    # Honour the per-sample window the manifest records. SMMcK-217 elutes at 0.97 min
    # and needs the whole run; driving it with the 2 min default integrates past its
    # own compound and then "fails" for a reason that has nothing to do with the code.
    over = {}
    if "integrate_from" in e:
        over = {"uv_void_min": float(e["integrate_from"]), "uv_range": "auto"}
    cfg = L.deep_update(L.DEFAULTS, {"processing": over})
    run = L.read_header(mz[0])
    # the MS apex, so the UV peak belonging to it can be identified
    import numpy as np
    ms_rt = float(run.rt[int(np.argmax(run.tic))]) if len(run.rt) else 0.0
    uv = L.attach_uv(sample, cfg["processing"], ms_rt, run, f.get("mass"))
    if not uv or not uv["main"]:
        print(f"FAIL {f['name']}: no main UV peak"); bad += 1; continue
    got = {"product_rt": round(uv["main"]["rt"], 2),
           "uv_pct": round(uv["main"]["area_pct"], 1),
           "uv_saturated": bool(uv.get("saturated"))}
    msgs, note = [], []
    for k, tol in (("product_rt", 0.08),):
        if k in e and abs(got["product_rt"] - float(e[k])) > tol:
            msgs.append(f"{k}: got {got['product_rt']} want {e[k]}")
    # A purity on a provisional entry is my reading of the data, not Mike's - it is
    # reported but not asserted, or the corpus would be grading guesses as truth.
    prov = str(f.get("status", "")).lower() == "provisional"
    for k in ("product_uv_pct", "uv_pct"):
        if k in e and abs(got["uv_pct"] - float(e[k])) > 1.5:
            (note if prov else msgs).append(f"{k}: got {got['uv_pct']} want {e[k]}")
    if "uv_saturated" in e and got["uv_saturated"] != bool(e["uv_saturated"]):
        msgs.append(f"saturated: got {got['uv_saturated']} want {e['uv_saturated']}")
    bad += bool(msgs)
    print(f"{'ok  ' if not msgs else 'FAIL'} {f['name']:40s} rt={got['product_rt']:6.2f} "
          f"purity={got['uv_pct']:5.1f}% sat={got['uv_saturated']}"
          + ("   " + "; ".join(msgs) if msgs else "")
          + ("   [provisional] " + "; ".join(note) if note else ""))
print(f"\n{bad} failure(s)")
sys.exit(1 if bad else 0)
