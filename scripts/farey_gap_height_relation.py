"""Relation between the real-root gap and the height Im(w) of complex
Q_N roots, N = 17..30.

Definitions (Section 18-19 of "When x Disappears"):
  P_N = Farey gap polynomial, R_N(theta) = cos(theta/2) Q_N(cos theta).
  A complex conjugate pair of Q_N roots w = u +/- i v (v > 0) corresponds
  to 4 off-unit-circle roots of P_N.  Here w is recovered from an upper
  off-circle root z of P_N by w = (z + 1/z)/2 (direct roots of Q_N are
  ill-conditioned: its coefficients reach ~1e22 by N=20).
  Real roots of Q_N are cos(theta) for upper-half on-circle roots of P_N.
  "Gap" G = width of the interval between the two real Q_N roots
  bracketing u -- the hole left in the real-root line by the missing pair.
  Also recorded: angular gap (degrees), and G normalized by the mean
  real-root spacing 2/deg(Q_N).

Separation check: on-circle roots have ||z|-1| <= ~1.5e-14, off-circle
roots have ||z|-1| >= 0.0014 throughout, so the classification is clean.
"""
import csv
import math
import sys
from fractions import Fraction

import numpy as np
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/home/hatch/workspace/proactivity")
from farey_q17_first_failure_check import farey_gaps  # noqa: E402

rows = []
summary = []
for N in range(17, 31):
    gaps = farey_gaps(N)
    d = len(gaps) - 1
    m = (d - 1) // 2  # deg Q_N
    roots = np.roots([float(x) for x in reversed(gaps)])
    off = [z for z in roots if abs(abs(z) - 1) > 1e-4]
    on = [z for z in roots if abs(abs(z) - 1) <= 1e-4]
    assert max(abs(abs(z) - 1) for z in on) < 1e-12
    if off:
        assert min(abs(abs(z) - 1) for z in off) > 1e-3
    real_q = sorted(z.real for z in on if z.imag > 1e-6)
    assert len(real_q) == m - len(off) // 2
    pairs = []
    for z in off:
        if z.imag > 0 and abs(z) > 1:
            w = (z + 1 / z) / 2
            assert w.imag > 0
            left = max(x for x in real_q if x < w.real)
            right = min(x for x in real_q if x > w.real)
            gap = right - left
            agap = math.degrees(math.acos(left) - math.acos(right))
            row = dict(N=N, degP=d, degQ=m, u=w.real, v=w.imag, gap=gap,
                       agap_deg=agap, gap_norm=gap / (2 / m),
                       pos=(w.real - left) / gap)
            pairs.append(row)
            rows.append(row)
    summary.append((N, d, m, len(pairs)))
    print(f"N={N} degP={d} degQ={m} complex Q pairs={len(pairs)}")

rows.sort(key=lambda r: (r["N"], r["u"]))
with open("/home/hatch/workspace/proactivity/farey_gap_height_n17_30.csv",
          "w", newline="") as f:
    wr = csv.writer(f)
    wr.writerow(["N", "degP", "degQ", "Re_w", "Im_w_height", "gap",
                 "angular_gap_deg", "gap_over_mean_spacing", "pos_in_gap"])
    for r in rows:
        wr.writerow([r["N"], r["degP"], r["degQ"], f"{r['u']:.9f}",
                     f"{r['v']:.9f}", f"{r['gap']:.9f}",
                     f"{r['agap_deg']:.6f}", f"{r['gap_norm']:.6f}",
                     f"{r['pos']:.6f}"])

v = np.array([r["v"] for r in rows])
gap = np.array([r["gap"] for r in rows])
agap = np.radians([r["agap_deg"] for r in rows])
gnorm = np.array([r["gap_norm"] for r in rows])
Ns = np.array([r["N"] for r in rows], dtype=float)

def corr(name, x, y):
    print(f"{name}: Pearson r={np.corrcoef(x, y)[0,1]:.4f} "
          f"Spearman rho={stats.spearmanr(x, y).statistic:.4f}")

print(f"\n{len(rows)} complex pairs, N=17..30 "
      f"(none at N=22,25,26)")
corr("gap G vs height v", gap, v)
corr("angular gap vs v", agap, v)
corr("log G vs log v", np.log(gap), np.log(v))
corr("normalized gap G/(2/degQ) vs v", gnorm, v)
corr("N vs v", Ns, v)

# within-N demeaned correlation
xs, ys = [], []
for N in range(17, 31):
    rs = [r for r in rows if r["N"] == N]
    if len(rs) >= 2:
        gm = np.mean([r["gap"] for r in rs])
        vm = np.mean([r["v"] for r in rs])
        xs += [r["gap"] - gm for r in rs]
        ys += [r["v"] - vm for r in rs]
print(f"within-N demeaned Pearson G-v: r={np.corrcoef(xs, ys)[0,1]:.4f} "
      f"(n={len(xs)})")

def resid(y, x):
    b = np.polyfit(x, y, 1)
    return y - np.polyval(b, x)

print("partial corr log G, log v given log N: "
      f"r={np.corrcoef(resid(np.log(gap), np.log(Ns)), resid(np.log(v), np.log(Ns)))[0,1]:.4f}")

for name, x in [("G", gap), ("angular gap (rad)", agap)]:
    a = np.polyfit(np.log(x), np.log(v), 1)
    pred = np.exp(a[1]) * x ** a[0]
    r2 = 1 - ((v - pred) ** 2).sum() / ((v - v.mean()) ** 2).sum()
    print(f"power fit v = {math.exp(a[1]):.4f} * {name}^{a[0]:.4f}  R2={r2:.4f}")
    b = np.polyfit(x, v, 1)
    pred2 = np.polyval(b, x)
    r2 = 1 - ((v - pred2) ** 2).sum() / ((v - v.mean()) ** 2).sum()
    print(f"linear fit v = {b[0]:.4f}*{name} + {b[1]:.6f}  R2={r2:.4f}")

for name, y in [("v", v), ("G", gap), ("angular gap", agap)]:
    a = np.polyfit(np.log(Ns), np.log(y), 1)
    print(f"{name} ~ {math.exp(a[1]):.4g} * N^{a[0]:.3f}")

print(f"normalized gap G/(2/degQ): min {gnorm.min():.3f} "
      f"median {np.median(gnorm):.3f} max {gnorm.max():.3f}")
print(f"v/G: min {(v/gap).min():.4f} median {np.median(v/gap):.4f} "
      f"max {(v/gap).max():.4f}")
print(f"height v: min {v.min():.6f} median {np.median(v):.6f} max {v.max():.6f}")

# Graph: gap vs height, and normalized gap vs height
fig, axes = plt.subplots(1, 2, figsize=(14, 6.2))
for ax, x, xlabel, title in [
    (axes[0], gap, "gap G between bracketing real $Q_N$ roots",
     "Gap vs height: weak relation\n(both shrink as N grows)"),
    (axes[1], gnorm, "normalized gap  G / (2/deg $Q_N$)",
     "Normalized gap is ~constant (hole of missing pair)\nheight varies 10x at the same normalized gap"),
]:
    sc = ax.scatter(x, v * 1000, c=Ns, cmap="viridis", s=80,
                    edgecolors="black", linewidths=0.6)
    for r, xx in zip(rows, x):
        ax.annotate(str(r["N"]), (xx, r["v"] * 1000), fontsize=8,
                    xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel(xlabel)
    ax.set_ylabel(r"height  Im($w$) $\times 1000$")
    ax.set_title(title)
    ax.grid(alpha=0.25)
# linear fit on left panel
b = np.polyfit(gap, v, 1)
xx = np.linspace(gap.min(), gap.max(), 50)
axes[0].plot(xx, np.polyval(b, xx) * 1000, "r--",
             label=f"v = {b[0]:.3f} G + {b[1]:.4f} (R2=0.21)")
axes[0].legend()
fig.colorbar(sc, ax=axes[1], label="N", shrink=0.85, pad=0.02)
fig.suptitle("Farey $Q_N$ complex roots, N=17-30: real-root gap vs height Im(w)",
             fontsize=14, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.93])
out = "/home/hatch/workspace/proactivity/farey_gap_height_n17_30.png"
fig.savefig(out, dpi=200)
print(out)
