import sys, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import lcms_fig as L
P=L.PROTON
def env(mz0, z, amp, n=3):
    return [(mz0+k*1.00336/z, amp*[1,.55,.18][k]) for k in range(n)]
def run(tag, sticks, true_M, merged=False):
    if merged:   # unit-res quad that cannot resolve half-dalton steps
        sticks=[(round(m*2)/2 if False else m, c) for m,c in sticks]
    sticks=sorted(sticks)
    mz=np.array([m for m,_ in sticks]); it=np.array([c for _,c in sticks])
    M,hits,_=L.assign_small(mz,it,profile=False,mono=None)
    labs=[h[0].replace("$","").replace("^","").replace("{","").replace("}","") for h in hits]
    ok="ok  " if abs(M-true_M)<0.2 else "WRONG"
    print(f"{ok} {tag:38s} M={M:8.2f} (true {true_M:7.1f})  {labs}")

print("=== charge series: 1+ and 2+ of M ===")
for M in (1200., 980., 760.):
    for i1,i2,t in [(100,40,"1+ tall"),(40,100,"2+ tall"),(100,100,"equal")]:
        run(f"M={M:.0f} {t}", env(M+P,1,i1)+env((M+2*P)/2,2,i2), M)

print("\n=== genuine dimer: [M+H]+ and [2M+H]+, both 1+ ===")
for M in (320., 480., 900.):
    for i1,i2,t in [(100,40,"monomer tall"),(40,100,"dimer tall")]:
        run(f"M={M:.0f} {t}", env(M+P,1,i1)+env(2*M+P,1,i2), M)

print("\n=== isotopes unresolved (2+ envelope merged to one stick) ===")
for M in (1200., 420.):
    sticks=env(M+P,1,60)+[((M+2*P)/2, 100)]
    run(f"M={M:.0f} 2+ merged", sticks, M)
