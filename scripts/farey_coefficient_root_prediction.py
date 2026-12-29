"""Which Farey-gap coefficient pattern predicts an off-circle root? N=17..30.

P_N(z) = sum_j a_j z^j, a_j = Farey gaps (palindromic, degree d).
On z = e^{i theta}:  e^{-i d theta/2} P_N(e^{i theta}) = R_N(theta)
    = sum_{j=0}^{(d-1)/2} 2 a_j cos((d/2 - j) theta),  real.

A pair of roots leaves the unit circle exactly when a local extremum of
R_N fails to cross zero.  For N=17..30 every failure is a local MINIMUM
lifted above zero (no local maximum dips below zero in this range;
that first happens at N=33).  So the exact coefficient-only predictor is:

    scan the local minima theta0 of R_N in (0, pi);
    R_N(theta0) > 0  <=>  one off-circle pair near angle theta0,
    height Im(w) ~ sin(theta0) * sqrt(2 R_N(theta0) / R_N''(theta0)),
    radial excess |z|-1 ~ exp(sqrt(2 R_N(theta0)/R_N''(theta0))) - 1.

Contribution decomposition at a failed minimum: the largest single term
is always the END coefficient a_0 = a_d = 1/N (gap 0 -> 1/N), with
cos(d theta0/2) ~ -1, contributing about -2/N.  The largest positive
terms are always the CENTRE pair (gap into 1/2, coefficient 1/(2m))
and a gap touching 1/3 (occasionally 1/4).  The root leaves the circle
when the positive phase-aligned sum of the simple-fraction gaps beats
the end term plus all negative terms -- a global phase alignment of the
big coefficients, not a property of the one gap nearest the angle.

Local features at t = theta0/(2 pi) (nearest Farey fraction denominator,
neighbouring gap sizes, asymmetry, 11-gap window) are only weakly
separating (AUC <= 0.68 over all 627 local minima, 27 failed), while
the global positive-contribution sum has AUC 0.994 and R_N(theta0)
itself is exact (AUC 1 by construction of the criterion).
"""
import csv
import math
from fractions import Fraction

import numpy as np
from scipy import stats
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def farey(N):
    fr = sorted({Fraction(a, b) for b in range(1, N + 1)
                 for a in range(b + 1)})
    gaps_fr = [fr[i + 1] - fr[i] for i in range(len(fr) - 1)]
    return fr, np.array([float(g) for g in gaps_fr]), gaps_fr


def extrema(N):
    fr, gaps, gaps_fr = farey(N)
    d = len(gaps) - 1
    js = np.arange((d + 1) // 2)
    ks = d / 2 - js
    cs = 2 * gaps[js]
    R = lambda th: np.sum(cs * np.cos(ks * th))
    Rp = lambda th: np.sum(-cs * ks * np.sin(ks * th))
    Rpp = lambda th: np.sum(-cs * ks * ks * np.cos(ks * th))
    ths = np.linspace(0.001, math.pi - 0.001, 6001)
    Rpv = -(np.sin(np.outer(ths, ks)) @ (cs * ks))
    out = []
    for i in range(len(ths) - 1):
        if Rpv[i] * Rpv[i + 1] < 0:
            th = brentq(Rp, ths[i], ths[i + 1])
            out.append((th, R(th), Rpp(th)))
    return fr, gaps, gaps_fr, d, js, ks, cs, out


rows = []          # failed minima, matched to actual off-circle roots
minima = []        # all local minima, for feature AUCs
for N in range(17, 31):
    fr, gaps, gaps_fr, d, js, ks, cs, ext = extrema(N)
    roots = np.roots(gaps[::-1].copy())
    off = sorted([z for z in roots
                  if abs(abs(z) - 1) > 1e-4 and z.imag > 0 and abs(z) > 1],
                 key=lambda z: math.atan2(z.imag, z.real))
    failed = [(th, r, rpp) for th, r, rpp in ext if rpp > 0 and r > 0]
    bad_max = [(th, r, rpp) for th, r, rpp in ext if rpp < 0 and r < 0]
    assert len(failed) == len(off), (N, len(failed), len(off))
    assert not bad_max, (N, bad_max)
    print(f"N={N} d={d} local minima={sum(1 for e in ext if e[2] > 0)} "
          f"failed={len(failed)} off-circle pairs={len(off)}")
    for th, r, rpp in ext:
        if rpp <= 0:
            continue
        t = th / (2 * math.pi)
        j = min(range(len(fr)), key=lambda i: abs(float(fr[i]) - t))
        lg = gaps[j - 1] if j > 0 else gaps[0]
        rg = gaps[j] if j < len(gaps) else gaps[-1]
        win = gaps[max(0, j - 5):min(len(gaps), j + 6)]
        contrib = cs * np.cos(ks * th)
        minima.append(dict(
            N=N, failed=r > 0, th=math.degrees(th), R=r,
            den=fr[j].denominator, dist=abs(float(fr[j]) - t),
            gapmean=(lg + rg) / 2 * d, asym=max(lg, rg) / min(lg, rg),
            winmean=win.mean() * d, winmax=win.max() * d,
            cosend=math.cos(d * th / 2),
            sumpos=contrib[contrib > 0].sum()))
    for (th, r, rpp), z in zip(failed, off):
        dth = math.sqrt(2 * r / rpp)
        w = (z + 1 / z) / 2
        contrib = cs * np.cos(ks * th)
        order = np.argsort(-np.abs(contrib))[:3]
        top = []
        for idx in order:
            j = int(js[idx])
            top.append(f"{fr[j]}->{fr[j+1]} a={gaps_fr[j]} "
                       f"contrib={contrib[idx]:+.5f}")
        t = th / (2 * math.pi)
        jnear = min(range(len(fr)), key=lambda i: abs(float(fr[i]) - t))
        rows.append(dict(
            N=N, deg=d, theta_extremum_deg=math.degrees(th),
            theta_root_deg=math.degrees(math.atan2(z.imag, z.real)),
            R_min=r, Rpp=rpp,
            pred_radial=math.exp(dth) - 1, actual_radial=abs(z) - 1,
            pred_height=math.sin(th) * dth, actual_height=w.imag,
            nearest_fraction=str(fr[jnear]), nearest_den=fr[jnear].denominator,
            end_contrib=contrib[0], centre_contrib=contrib[-1],
            sum_pos=contrib[contrib > 0].sum(),
            sum_neg=contrib[contrib < 0].sum(),
            top3="; ".join(top)))

ang_err = max(abs(r["theta_extremum_deg"] - r["theta_root_deg"]) for r in rows)
h_rel = [abs(r["pred_height"] / r["actual_height"] - 1) for r in rows]
print(f"\n{len(rows)} failed minima = off-circle pairs, N=17..30")
print(f"max angle error {ang_err:.4f} deg; height prediction rel. error "
      f"median {np.median(h_rel)*100:.2f}% max {max(h_rel)*100:.2f}%")
print("top contributor is always end gap 0->1/N:",
      all(r["top3"].startswith("0->") for r in rows))
print("centre gap into 1/2 always in top 3:",
      all("->1/2" in r["top3"] for r in rows))

def auc(key):
    pos = [r[key] for r in minima if r["failed"]]
    neg = [r[key] for r in minima if not r["failed"]]
    u = stats.mannwhitneyu(pos, neg).statistic
    a = u / (len(pos) * len(neg))
    return max(a, 1 - a)

print(f"\nfeature AUCs over {len(minima)} local minima "
      f"({sum(r['failed'] for r in minima)} failed):")
aucs = {}
for key in ["den", "dist", "gapmean", "asym", "winmean", "winmax",
            "cosend", "sumpos", "R"]:
    aucs[key] = auc(key)
    print(f"  {key:9s} AUC={aucs[key]:.3f}")

with open("/home/hatch/workspace/proactivity/"
          "farey_coefficient_root_prediction.csv", "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    wr.writeheader()
    wr.writerows(rows)

# ---- graph ----
fig, axes = plt.subplots(2, 2, figsize=(15, 11))
ax = axes[0, 0]
for N, style in [(17, "-"), (22, "--"), (30, "-")]:
    fr, gaps, gaps_fr, d, js, ks, cs, ext = extrema(N)
    ths = np.linspace(0.01, math.pi - 0.01, 4000)
    Rv = np.cos(np.outer(ths, ks)) @ cs
    ax.plot(np.degrees(ths), Rv, style, lw=1.1, label=f"$R_{{{N}}}$")
    for th, r, rpp in ext:
        if rpp > 0:
            ax.plot(math.degrees(th), r, "o", ms=7 if r > 0 else 3,
                    color="red" if r > 0 else "grey",
                    mec="black", mew=0.5, zorder=5)
ax.axhline(0, color="black", lw=0.8)
ax.set_ylim(-0.09, 0.09)
ax.set_xlabel(r"$\theta$ (degrees)")
ax.set_ylabel(r"$R_N(\theta)$")
ax.set_title("Failed minima (red) stay above zero = off-circle pair\n"
             "grey minima cross zero; $N=22$ has no red dot")
ax.legend(); ax.grid(alpha=0.25)

ax = axes[0, 1]
ax.scatter([r["actual_height"] * 1000 for r in rows],
           [r["pred_height"] * 1000 for r in rows],
           c=[r["N"] for r in rows], cmap="viridis", s=70,
           edgecolors="black", linewidths=0.6)
lim = [0, max(r["actual_height"] for r in rows) * 1100]
ax.plot(lim, lim, "r--", label="exact")
ax.set_xlabel(r"actual height Im($w$) $\times 1000$")
ax.set_ylabel(r"predicted $\sin\theta_0\sqrt{2R/R''}$ $\times 1000$")
ax.set_title("Height predicted from coefficients at the failed minimum")
ax.legend(); ax.grid(alpha=0.25)

ax = axes[1, 0]
labels = ["nearest\ndenominator", "distance to\nfraction",
          "local gap\nsize", "gap\nasymmetry", "11-gap\nwindow mean",
          "11-gap\nwindow max", "cos(d$\\theta$/2)\nend phase",
          "global positive\ncontribution sum", "$R_N(\\theta_0)$\n(exact)"]
vals = [aucs[k] for k in ["den", "dist", "gapmean", "asym", "winmean",
                          "winmax", "cosend", "sumpos", "R"]]
colors = ["#7fb3d5"] * 7 + ["#f39c12", "#c0392b"]
ax.bar(labels, vals, color=colors, edgecolor="black", linewidth=0.6)
ax.axhline(0.5, color="black", ls="--", lw=0.8)
ax.set_ylim(0.4, 1.05)
ax.set_ylabel("AUC (failed vs ok local minima)")
ax.set_title("Local gap pattern alone is weak; global phase sum decides")
ax.tick_params(axis="x", labelsize=8, rotation=30)
ax.grid(axis="y", alpha=0.25)

ax = axes[1, 1]
r17 = [r for r in rows if r["N"] == 17][0]
fr, gaps, gaps_fr, d, js, ks, cs, ext = extrema(17)
th = math.radians(r17["theta_extremum_deg"])
contrib = cs * np.cos(ks * th)
order = np.argsort(-np.abs(contrib))[:6]
names, vals2 = [], []
for idx in order:
    j = int(js[idx])
    names.append(f"{fr[j]}->{fr[j+1]}\na={gaps_fr[j]}")
    vals2.append(contrib[idx])
rest = r17["R_min"] - sum(vals2)
names.append("all other\ncoefficients"); vals2.append(rest)
ax.bar(names, vals2, color=["#c0392b" if v < 0 else "#27ae60" for v in vals2],
       edgecolor="black", linewidth=0.6)
ax.axhline(0, color="black", lw=0.8)
ax.set_ylabel("contribution to $R_{17}(\\theta_0)$")
ax.set_title(f"N=17 failed minimum $\\theta_0$={r17['theta_extremum_deg']:.1f}°: "
             f"sum = {r17['R_min']:+.4f} > 0\nend gap negative, "
             "centre + 1/3 gaps positive")
ax.tick_params(axis="x", labelsize=8, rotation=30)
ax.grid(axis="y", alpha=0.25)

fig.suptitle("Farey coefficients and off-circle roots, N=17-30: "
             "which root leaves, and why",
             fontsize=15, fontweight="bold")
fig.tight_layout(rect=[0, 0, 1, 0.96])
out = "/home/hatch/workspace/proactivity/farey_coefficient_root_prediction.png"
fig.savefig(out, dpi=200)
print(out)
