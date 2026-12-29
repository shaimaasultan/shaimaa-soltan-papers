"""Off-circle census for the Farey gap polynomial, extended to N = 60.

P_N(z) = sum_j a_j z^j, a_j = consecutive Farey gaps (palindromic, degree d).
On z = e^{i theta}:  e^{-i d theta/2} P_N(e^{i theta}) = R_N(theta)
    = sum_{j=0}^{(d-1)/2} 2 a_j cos((d/2 - j) theta),  real.

A root pair leaves the unit circle exactly when an extremum of R_N in
(0, pi) fails to cross zero: a local minimum with R_N > 0, or a local
maximum with R_N < 0.  Each failed extremum gives one reciprocal quartet
(4 off-circle roots).  Up to N = 30 every failure is a failed minimum;
the first failed MAXIMUM appears at N = 33 (angle about 65.1 degrees),
so the coefficient predictor of Section 20 must scan both kinds.

Counts here are numerical, with wide margins: for N <= 40 they are
cross-checked against numpy roots of P_N itself, where on-circle roots
have | |z| - 1 | ~ 1e-14 and the shallowest off-circle root is still
2.9e-4 away from the circle.  The N = 33 failed maximum is additionally
checked at 50-digit precision with mpmath.  Finite-range computation,
not a proof about larger N.

Headline results, N = 17..60:
  * all-on-circle only at N = 22, 25, 26; none from 27 to 60;
  * off-circle share rises irregularly to about 10% (112 of 1101 at N=60,
    peak 13.3% at N=54);
  * failed maxima: first at N=33, then sporadic (36, 38, 39, 40, 41, 46,
    53, ...), 6 of them at N=54.
"""
import csv
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def analyse(N):
    fr = sorted({Fraction(a, b) for b in range(1, N + 1)
                 for a in range(b + 1)})
    gaps = np.array([float(fr[i + 1] - fr[i]) for i in range(len(fr) - 1)])
    d = len(gaps) - 1
    js = np.arange((d + 1) // 2)
    ks = d / 2 - js
    cs = 2 * gaps[js]
    R = lambda th: np.sum(cs * np.cos(ks * th))
    Rp = lambda th: np.sum(-cs * ks * np.sin(ks * th))
    Rpp = lambda th: np.sum(-cs * ks * ks * np.cos(ks * th))
    M = max(20001, 40 * d)
    ths = np.linspace(1e-6, math.pi - 1e-6, M)
    Rpv = -(np.sin(np.outer(ths, ks)) @ (cs * ks))
    ext = []
    for i in range(M - 1):
        if Rpv[i] * Rpv[i + 1] < 0:
            th = brentq(Rp, ths[i], ths[i + 1], xtol=1e-14)
            ext.append((th, R(th), Rpp(th)))
    fmin = [e for e in ext if e[2] > 0 and e[1] > 0]
    fmax = [e for e in ext if e[2] < 0 and e[1] < 0]
    return gaps, d, fmin, fmax


rows = []
for N in range(17, 61):
    gaps, d, fmin, fmax = analyse(N)
    off = 4 * (len(fmin) + len(fmax))
    if N <= 40:  # cross-check against the roots of P_N themselves
        roots = np.roots(gaps[::-1].copy())
        dev = np.abs(np.abs(roots) - 1)
        assert int(np.sum(dev > 1e-6)) == off, (N, off)
        assert dev.max() < 0.02
    rows.append(dict(N=N, deg=d, failed_min=len(fmin), failed_max=len(fmax),
                     off=off, share=round(off / d, 4),
                     max_angles=";".join(f"{math.degrees(e[0]):.1f}"
                                          for e in fmax)))
    print(f"N={N} d={d} failed_min={len(fmin)} failed_max={len(fmax)} "
          f"off={off} share={off/d:.3f}")

known = {17: 4, 18: 4, 19: 4, 20: 8, 21: 4, 22: 0, 23: 8, 24: 8, 25: 0,
         26: 0, 27: 12, 28: 12, 29: 20, 30: 24}
for r in rows:
    if r["N"] in known:
        assert r["off"] == known[r["N"]], r
assert [r["N"] for r in rows if r["off"] == 0] == [22, 25, 26]
assert min(r["N"] for r in rows if r["failed_max"]) == 33
print("checks passed: N<=40 roots agree; all-on only 22,25,26; "
      "first failed maximum at N=33")

# 50-digit spot check of the N=33 failed maximum
from mpmath import mp, mpf, cos, sin, pi, findroot
mp.dps = 50
N = 33
fr = sorted({Fraction(a, b) for b in range(1, N + 1) for a in range(b + 1)})
gaps = [fr[i + 1] - fr[i] for i in range(len(fr) - 1)]
d = len(gaps) - 1
terms = [(mpf(2 * gaps[j].numerator) / gaps[j].denominator, mpf(d) / 2 - j)
         for j in range((d + 1) // 2)]
R = lambda th: sum(c * cos(k * th) for c, k in terms)
Rp = lambda th: sum(-c * k * sin(k * th) for c, k in terms)
lo, hi = mp.radians(65), mp.radians(mpf("65.5"))  # R' goes + to - : a maximum
assert Rp(lo) > 0 > Rp(hi)
for _ in range(200):
    mid = (lo + hi) / 2
    if Rp(mid) > 0:
        lo = mid
    else:
        hi = mid
th0 = (lo + hi) / 2
print(f"N=33 failed maximum: theta = {mp.degrees(th0)} deg, "
      f"R(theta) = {R(th0)}  (< 0, so the maximum fails to cross zero)")
assert R(th0) < 0

with open("/home/hatch/workspace/proactivity/"
          "farey_off_circle_census_n17_60.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

Ns = [r["N"] for r in rows]
fig, axes = plt.subplots(1, 2, figsize=(15.5, 6.8),
                         gridspec_kw={"width_ratios": [1.25, 1]})
ax = axes[0]
ax.bar(Ns, [r["off"] for r in rows], color="#7fb3d5",
       label="off-circle roots (4 per failed extremum)")
for r in rows:
    if r["off"] == 0:
        ax.annotate("all on", (r["N"], 9 if r["N"]==25 else 3), ha="center", fontsize=8.5,
                    color="green", fontweight="bold")
ax2 = ax.twinx()
ax2.plot(Ns, [100 * r["share"] for r in rows], color="crimson", lw=2,
         marker="o", ms=3.5, label="off-circle share of degree (%)")
ax.set_xlabel("N"); ax.set_ylabel("off-circle roots")
ax2.set_ylabel("share of degree (%)", color="crimson")
ax.set_title("Off-circle roots of $P_N$, N = 17 to 60\n"
             "all-on only at N = 22, 25, 26; share reaches about 10%")
ax.grid(alpha=0.25)
h1, l1 = ax.get_legend_handles_labels()
h2, l2 = ax2.get_legend_handles_labels()
ax.legend(h1 + h2, l1 + l2, fontsize=9, loc="upper left")

ax = axes[1]
ax.bar(Ns, [r["failed_min"] for r in rows], color="#2e86c1",
       label="failed minima  $R_N(\\theta_0) > 0$")
ax.bar(Ns, [r["failed_max"] for r in rows],
       bottom=[r["failed_min"] for r in rows], color="crimson",
       label="failed maxima  $R_N(\\theta_0) < 0$")
ax.annotate("first failed maximum\nN = 33, angle 65.1°", (33, 9.4),
            fontsize=9.5, ha="center",
            arrowprops=dict(arrowstyle="->", color="crimson"))
ax.set_xlabel("N"); ax.set_ylabel("failed extrema (= off-circle quartets)")
ax.set_title("Which extremum fails?\nminima only up to N = 30; "
             "maxima join from N = 33")
ax.grid(alpha=0.25); ax.legend(fontsize=9, loc="upper left")

fig.suptitle("Farey gap polynomial: off-circle census extended to N = 60",
             fontsize=15, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.94])
out = "/home/hatch/workspace/proactivity/farey_off_circle_census_n17_60.png"
fig.savefig(out, dpi=200)
print(out)
