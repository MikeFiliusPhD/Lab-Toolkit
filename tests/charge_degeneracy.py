import sys, numpy as np
import os
# this file lives in tests/, so the tool itself is one folder up
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import lcms_fig as L
P=L.PROTON
def env(mz0, z, amp, n=3):
    return [(mz0+k*1.00336/z, amp*[1,.55,.18][k]) for k in range(n)]
_TOTAL = 0
_WRONG = []


def run(tag, sticks, true_M, merged=False):
    global _TOTAL
    if merged:   # unit-res quad that cannot resolve half-dalton steps
        sticks=[(round(m*2)/2 if False else m, c) for m,c in sticks]
    sticks=sorted(sticks)
    mz=np.array([m for m,_ in sticks]); it=np.array([c for _,c in sticks])
    M,hits,_=L.assign_small(mz,it,profile=False,mono=None)
    labs=[h[0].replace("$","").replace("^","").replace("{","").replace("}","") for h in hits]
    good = abs(M-true_M) < 0.2
    _TOTAL += 1
    if not good:
        _WRONG.append(tag)
    print(f"{'ok  ' if good else 'WRONG'} {tag:38s} M={M:8.2f} (true {true_M:7.1f})  {labs}")

print("=== charge series: 1+ and 2+ of M ===")
for M in (1200., 980., 760.):
    for i1,i2,t in [(100,40,"1+ tall"),(40,100,"2+ tall"),(100,100,"equal")]:
        run(f"M={M:.0f} {t}", env(M+P,1,i1)+env((M+2*P)/2,2,i2), M)

print("\n=== genuine dimer: [M+H]+ and [2M+H]+, both 1+ ===")
print("    (known limit: with no mass typed, [2M+H]+ is not searched - see the\n     no-guessing rule in lcms_fig.ADDUCTS - so a dimer-dominant spectrum is read\n     as a higher charge state. Expected to fail until a mass is given.)")
for M in (320., 480., 900.):
    for i1,i2,t in [(100,40,"monomer tall"),(40,100,"dimer tall")]:
        run(f"M={M:.0f} {t}", env(M+P,1,i1)+env(2*M+P,1,i2), M)

print("\n=== isotopes unresolved (2+ envelope merged to one stick) ===")
for M in (1200., 420.):
    sticks=env(M+P,1,60)+[((M+2*P)/2, 100)]
    run(f"M={M:.0f} 2+ merged", sticks, M)


# The suite used to call this script "ok" while it printed WRONG, because nothing here ever
# changed the exit status. Anything unexpected now fails the run; the dimer cases above are a
# known limit of the no-guessing rule and are counted separately.
import sys as _sys
_bad = [n for n in _WRONG if "dimer tall" not in n]
print("\n%d checks, %d wrong (%d of them the known dimer limit)"
      % (_TOTAL, len(_WRONG), len(_WRONG) - len(_bad)))
if _bad:
    print("unexpected failures: " + ", ".join(_bad))
    _sys.exit(1)
