"""Stdlib checker: the beta <-> 1-beta mirror in opposite-design (x, y) coordinates.

s(x, y) = exp(-3*pi*x/4) * (cos(3*pi*y/4) + i*sin(3*pi*y/4)) = beta + i*gamma.
Mirror across the critical line keeps gamma and sends beta -> 1 - beta.
This checks the (x', y') image formula and the turning mirror arrow
from beta = 0.6 to beta = 0.4 at fixed gamma.
"""
import math

C = 4.0 / (3.0 * math.pi)

def s_of(x, y):
    r = math.exp(-3.0 * math.pi * x / 4.0)
    t = 3.0 * math.pi * y / 4.0
    return r * math.cos(t), r * math.sin(t)

def xy_of(beta, gamma):
    r = math.hypot(beta, gamma)
    return -C * math.log(r), C * math.atan2(gamma, beta)

def mirror_xy(x, y):
    beta, gamma = s_of(x, y)
    return xy_of(1.0 - beta, gamma)

# 1) Mirror formula is exact on a grid, and fixes the lock beta = 1/2.
worst = 0.0
for i in range(-40, 41):
    for j in range(0, 61):
        x, y = i / 20.0, j / 100.0
        beta, gamma = s_of(x, y)
        if math.hypot(1.0 - beta, gamma) < 1e-9:
            continue  # mirror of s=1 is 0, no finite (x, y) address
        b2, g2 = s_of(*mirror_xy(x, y))
        worst = max(worst, abs(b2 - (1.0 - beta)), abs(g2 - gamma))
assert worst < 1e-12, worst
for j in range(0, 66):
    y = j / 100.0
    x = C * math.log(2.0 * math.cos(3.0 * math.pi * y / 4.0))  # on the lock
    xm, ym = mirror_xy(x, y)
    assert abs(xm - x) < 1e-12 and abs(ym - y) < 1e-12
print("mirror exact on grid, lock fixed; worst error", worst)

# 2) The arrow from beta=0.6 to beta=0.4 at fixed gamma turns:
#    purely horizontal at gamma=0, mostly vertical by gamma1.
print("gamma        dx          dy        dy/dx")
for gamma in (0.0, 0.5, 1.0, 3.0, 14.134725141734693):
    x1, y1 = xy_of(0.6, gamma)
    x2, y2 = xy_of(0.4, gamma)
    dx, dy = x2 - x1, y2 - y1
    ratio = dy / dx if dx else float("inf")
    print(f"{gamma:9.4f}  {dx:.6f}    {dy:.6f}    {ratio:.3f}")
assert abs((xy_of(0.4, 0.0)[0] - xy_of(0.6, 0.0)[0]) - C * math.log(1.5)) < 1e-15

# 3) Crossover where dy = dx, by bisection.
def gap(g):
    x1, y1 = xy_of(0.6, g); x2, y2 = xy_of(0.4, g)
    return (y2 - y1) - (x2 - x1)
lo, hi = 0.01, 5.0
for _ in range(100):
    mid = (lo + hi) / 2.0
    lo, hi = (mid, hi) if gap(mid) < 0 else (lo, mid)
print("crossover gamma* =", (lo + hi) / 2.0)
print("all checks passed")
