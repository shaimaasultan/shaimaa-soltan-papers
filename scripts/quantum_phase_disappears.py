import cmath, math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

# verify the exact claims shown
a = b = 1/math.sqrt(2)
for deg in range(0, 361, 15):
    th = math.radians(deg)
    ga, gb = cmath.exp(1j*th)*a, cmath.exp(1j*th)*b
    assert abs(abs(ga)**2 - 0.5) < 1e-12 and abs(abs(gb)**2 - 0.5) < 1e-12
    p_plus = abs((a + cmath.exp(1j*th)*b)/math.sqrt(2))**2
    assert abs(p_plus - (1+math.cos(th))/2) < 1e-12
assert abs(abs((a-b)/math.sqrt(2))**2) < 1e-12  # phi=pi: exact cancellation
print("verified: global phase leaves 1/2,1/2; relative phase p+ = (1+cos phi)/2, zero at phi=pi")

fig, axes = plt.subplots(1, 3, figsize=(13, 4.6))
fig.patch.set_facecolor("#fffaf2")
titles = ["1 · Global phase disappears", "2 · Relative phase interferes", "3 · Measurement picks one"]
for ax, t in zip(axes, titles):
    ax.set_facecolor("#fffaf2"); ax.set_xlim(-1.25, 1.25); ax.set_ylim(-1.35, 1.45)
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(t, fontsize=13, weight="bold", pad=12)

def circle(ax):
    th = [i*math.pi/180 for i in range(361)]
    ax.plot([math.cos(t) for t in th], [math.sin(t) for t in th], color="#333", lw=1.2)
    ax.axhline(0, color="#bbb", lw=0.8); ax.axvline(0, color="#bbb", lw=0.8)

def arrow(ax, z, color, label=None, ls="-"):
    ax.add_patch(FancyArrowPatch((0,0),(z.real,z.imag), arrowstyle="-|>", mutation_scale=16,
                                 color=color, lw=2.4, linestyle=ls))
    if label:
        ax.text(z.real*1.14, z.imag*1.14, label, fontsize=12, color=color, ha="center", va="center", weight="bold")

# Panel 1: both amplitudes rotate together
ax = axes[0]; circle(ax)
arrow(ax, a*0.7071+1j*a*0.7071, "#2563eb", "a")
arrow(ax, cmath.exp(1j*math.radians(50))*(a*0.7071+1j*a*0.7071), "#2563eb", r"$e^{i\theta}a$", "--")
ax.text(0, -1.32, r"$\psi \to e^{i\theta}\psi$"+"\n"+r"$|e^{i\theta}a|^2=|a|^2,\ |e^{i\theta}b|^2=|b|^2$"+"\nθ disappears exactly — like x", ha="center", fontsize=11)

# Panel 2: relative phase, recombination
ax = axes[1]; circle(ax)
arrow(ax, a+0j, "#dc2626", "a")
arrow(ax, a*cmath.exp(1j*math.radians(180)), "#7c3aed")
ax.text(-0.82, 0.14, r"$e^{i\varphi}b$", fontsize=12, color="#7c3aed", ha="center", weight="bold")
ax.text(0, -1.32, r"recombine: $(a+e^{i\varphi}b)/\sqrt{2}$"+"\n"+r"$p=(1+\cos\varphi)/2$"+"\nφ = π  ⇒  p = 0, exact cancellation", ha="center", fontsize=11)

# Panel 3: measurement bars
ax = axes[2]
ax.set_xlim(0, 2); ax.set_ylim(0, 1.45)
for x, h, c, lab in [(0.35, 0.5, "#2563eb", "outcome A\n|a|² = 1/2"), (1.25, 0.5, "#f59e0b", "outcome B\n|b|² = 1/2")]:
    ax.add_patch(FancyBboxPatch((x, 0.35), 0.45, h, boxstyle="round,pad=0.02", facecolor=c, edgecolor="#333"))
    ax.text(x+0.22, 0.16, lab, ha="center", fontsize=11)
ax.text(1.0, 1.18, "one outcome happens\nthe other disappears from the result\n— but which one is not algebra", ha="center", fontsize=11)

fig.suptitle("When the phase disappears — and when it doesn't", fontsize=16, weight="bold", y=1.02)
plt.tight_layout()
out = "/home/hatch/workspace/proactivity/quantum-phase-disappears.png"
plt.savefig(out, dpi=200, bbox_inches="tight", facecolor=fig.get_facecolor())
print(out)
