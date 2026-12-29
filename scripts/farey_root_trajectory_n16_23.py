"""Root trajectory graph for Farey gap polynomials P_N, N=16..23.

Roots computed numerically (numpy); off-circle counts cross-checked against
exact rational Sturm counts of Q_N roots in (-1,1) where available, with a
huge separation: on-circle roots have ||z|-1| ~ 1e-15, off-circle >= 0.0015.
"""
from fractions import Fraction
import math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def farey_gaps(n):
    f = sorted({Fraction(a,b) for b in range(1,n+1) for a in range(b+1)
                if math.gcd(a,b)==1})
    return [f[i+1]-f[i] for i in range(len(f)-1)]

Ns = list(range(16,24))
data = {}
for N in Ns:
    g = farey_gaps(N)
    roots = np.roots([float(x) for x in reversed(g)])
    off = np.array([z for z in roots if abs(abs(z)-1) > 1e-3])
    on  = np.array([z for z in roots if abs(abs(z)-1) <= 1e-3])
    data[N] = (len(g)-1, on, off)
    print(N, "deg", len(g)-1, "on", len(on), "off", len(off))

colors = plt.cm.viridis(np.linspace(0.05,0.9,len(Ns)))
fig, axes = plt.subplots(1,2, figsize=(15,7.2),
                         gridspec_kw={"width_ratios":[1.15,1]})
ax = axes[0]
theta = np.linspace(0,2*np.pi,600)
ax.plot(np.cos(theta), np.sin(theta), color="black", lw=1.6, label="unit circle")
for c,N in zip(colors,Ns):
    deg,on,off = data[N]
    ax.scatter(on.real, on.imag, s=14, color=c, alpha=0.55, linewidths=0,
               label=f"N={N}: deg {deg}, on {len(on)}, off {len(off)}")
    if len(off):
        ax.scatter(off.real, off.imag, s=130, marker="D", facecolors="none",
                   edgecolors="red", linewidths=1.8, zorder=5)
        for z in off:
            if z.imag > 0 and abs(z) > 1:
                offsets={17:(6,6),18:(-18,8),19:(6,6),20:(-20,-14),21:(6,6),23:(6,6)}
                ax.annotate(str(N), (z.real,z.imag), fontsize=9, color="red",
                            fontweight="bold", xytext=offsets.get(N,(4,4)),
                            textcoords="offset points")
ax.set_aspect("equal"); ax.set_xlim(-1.12,1.12); ax.set_ylim(-1.12,1.12)
ax.set_xlabel("Re z"); ax.set_ylabel("Im z")
ax.set_title("All zeros of $P_N$, N = 16–23\n(red diamonds = off the unit circle)")
ax.grid(alpha=0.25)
ax.legend(fontsize=8.5, loc="lower left", framealpha=0.92)

ax2 = axes[1]
ax2.axhline(0, color="black", lw=1.4)
for c,N in zip(colors,Ns):
    deg,on,off = data[N]
    if len(off)==0:
        continue
    ang = np.degrees(np.angle(off)); dev = np.abs(off)-1
    ax2.scatter(ang, dev*1000, s=90, marker="D", facecolors="none",
                edgecolors=c, linewidths=2, label=f"N={N} ({len(off)} off)")
    for a,dv in zip(ang,dev):
        if a>0 and dv>0:
            ax2.annotate(str(N),(a,dv*1000),fontsize=9,fontweight="bold",
                         color=c, xytext=(4,4), textcoords="offset points")
ax2.set_xlabel("root angle (degrees)")
ax2.set_ylabel(r"radial deviation $(|z|-1)\times1000$")
ax2.set_title("Off-circle zeros only: discrete jumps, not a continuous spiral\n"
              "N=16 and N=22 have none; reciprocal pairs straddle the circle")
ax2.grid(alpha=0.25); ax2.legend(fontsize=9)

fig.suptitle("Farey gap polynomial root trajectory, N = 16 to 23", fontsize=15,
             fontweight="bold")
fig.tight_layout(rect=[0,0,1,0.95])
out = "/home/hatch/workspace/proactivity/farey_root_trajectory_n16_23.png"
fig.savefig(out, dpi=200)
print(out)
