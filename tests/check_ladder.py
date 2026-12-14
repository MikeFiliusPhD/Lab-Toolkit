"""Charge-state reading in the multi-peak path (ladder), on synthetic centroid spectra.
Run: python3 tests/check_ladder.py   (from the tool folder)"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import numpy as np
import lcms_fig as L

P = L.PROTON
def spec(ions, noise=()):
    mz = [M / z + P for M, z, _ in ions] + [m for m, _ in noise]
    it = [h for _, _, h in ions] + [h for _, h in noise]
    o = np.argsort(mz)
    return np.array(mz)[o], np.array(it, float)[o]

def main_reading(mz, it):
    sp, _ = L.ladder(mz, it, profile=False)
    return (round(sp[0]["M"], 1), sorted(z for _, z, _ in sp[0]["ions"])) if sp else (None, [])

cases = [
    # name, spectrum, expected M (±1.5 Da) or None for "no series"
    ("2 kDa peptide, 2+ and 3+",       spec([(2072.0, 2, 100), (2072.0, 3, 60)]), 2072.0),
    ("1.5 kDa peptide, 1+ and 2+ (not a 3 kDa dimer)", spec([(1500.0, 1, 100), (1500.0, 2, 80)]), 1500.0),
    ("4.5 kDa conjugate, 3+ to 8+",    spec([(4509.0, z, h) for z, h in zip(range(3, 9), (30, 70, 100, 80, 40, 15))]), 4509.0),
    ("10.8 kDa protein, 6+ to 18+",    spec([(10816.3, z, h) for z, h in zip(range(6, 19), (5, 4, 4, 3, 5, 6, 8, 12, 30, 45, 100, 55, 7))]), 10816.3),
    ("25 kDa protein, 15+ to 30+",     spec([(25000.0, z, 20 + 5 * (z % 7)) for z in range(15, 31)]), 25000.0),
    ("one peak only: no series",       spec([(500.0, 1, 100)]), None),
    ("two chance peaks: no 6+/5+ reading", spec([], [(1038.9, 100), (1246.4, 60)]), "not-6224"),
]
# Busy noise: 60 random peaks between m/z 400 and 2000 (seeded). No series should be read from it
# above 10 kDa: the old search stopped at 12+, the wider one must not invent a heavy protein.
rng = np.random.default_rng(7)
noise = [(float(m), float(h)) for m, h in zip(rng.uniform(400, 2000, 60), rng.uniform(5, 100, 60))]
for seed in range(3):
    rng = np.random.default_rng(seed)
    nz = [(float(m), float(h)) for m, h in zip(rng.uniform(400, 2000, 60), rng.uniform(5, 100, 60))]
    cases.append((f"random noise #{seed}: no heavy mass", spec([], nz), "noheavy"))
# A long window on a quad: noise sticks every ~0.1 m/z across the whole range (summed over many
# scans). Chaining them used to merge tens of m/z into one giant "peak" and hide the protein.
rng = np.random.default_rng(3)
dense = [(float(m), float(h)) for m, h in zip(np.arange(400, 2000, 0.1) + rng.uniform(-0.02, 0.02, 16000),
                                              rng.uniform(0.2, 1.5, 16000))]
prot = [(10816.3, z, h) for z, h in zip(range(6, 19), (30, 25, 25, 20, 30, 40, 60, 80, 150, 250, 400, 300, 50))]
cases.append(("10.8 kDa protein in dense quad noise", spec(prot, dense), 10816.3))
bad = 0
for name, (mz, it), want in cases:
    M, zs = main_reading(mz, it)
    if want is None:
        ok = M is None
    elif want == "noheavy":
        ok = M is None or M < 10000
    elif want == "not-6224":
        ok = M is None or abs(M - 6224) > 5
    else:
        ok = M is not None and abs(M - want) < 1.5
    bad += not ok
    print(f"{'ok  ' if ok else 'FAIL'} {name:45s} -> {M} from {zs}")
sys.exit(1 if bad else 0)
