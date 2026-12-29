"""Stdlib checker: mirror beta<->1-beta at fixed gamma, opposite design.

beta+i*gamma = exp(-3*pi*x/4) * exp(i*3*pi*y/4), so with
R=hypot(beta,gamma), theta=atan2(gamma,beta):
    x = -(4/(3*pi))*ln R,  y = (4/(3*pi))*theta.
Mirror arrow from beta=0.6 to beta=0.4 at fixed gamma:
    dx = (2/(3*pi))*ln((0.36+gamma^2)/(0.16+gamma^2))
    dy = (4/(3*pi))*(atan2(gamma,0.4)-atan2(gamma,0.6))
Claims: dy=0 at gamma=0 (pure horizontal); dx=dy at gamma*~0.493;
dy/dx -> 2*gamma for large gamma (arrow turns vertical);
at gamma1 the arrow is (0.000212, 0.005998), crossing the lock.
"""
import math

def xy(beta, gamma):
    return (-(4/(3*math.pi))*math.log(math.hypot(beta, gamma)),
            (4/(3*math.pi))*math.atan2(gamma, beta))

def arrow(gamma):
    x1, y1 = xy(0.6, gamma)
    x2, y2 = xy(0.4, gamma)
    return x2-x1, y2-y1

for g in [0.0, 0.5, 1.0, 3.0, 14.134725141734693]:
    dx, dy = arrow(g)
    # exact closed forms agree with coordinate difference
    dx_f = (2/(3*math.pi))*math.log((0.36+g*g)/(0.16+g*g))
    dy_f = (4/(3*math.pi))*(math.atan2(g, 0.4)-math.atan2(g, 0.6))
    assert abs(dx-dx_f) < 1e-12 and abs(dy-dy_f) < 1e-12
    print(f"gamma={g:.6f}  dx={dx:.6f}  dy={dy:.6f}  dy/dx={dy/dx if dx else 0:.4f}  2gamma={2*g:.4f}")

dx0, dy0 = arrow(0.0)
assert dy0 == 0.0 and abs(dx0-0.172085) < 1e-6  # purely horizontal at gamma=0

lo, hi = 0.01, 5.0  # crossover dx=dy by bisection
for _ in range(80):
    mid = (lo+hi)/2
    dx, dy = arrow(mid)
    if dx > dy: lo = mid
    else: hi = mid
gstar = (lo+hi)/2
print(f"crossover gamma* = {gstar:.6f}")
assert abs(gstar-0.493288) < 1e-6

for g in [10.0, 20.0, 50.0]:  # dy/dx -> 2*gamma
    dx, dy = arrow(g)
    assert abs(dy/dx/(2*g)-1) < 1e-3
print("dy/dx -> 2*gamma confirmed at gamma=10,20,50")

g1 = 14.134725141734693
dx, dy = arrow(g1)
x06, y06 = xy(0.6, g1); xl, yl = xy(0.5, g1); x04, y04 = xy(0.4, g1)
print(f"gamma1: beta=0.6 at ({x06:.6f},{y06:.6f}), lock at ({xl:.6f},{yl:.6f}), "
      f"beta=0.4 at ({x04:.6f},{y04:.6f}), arrow=({dx:.6f},{dy:.6f})")
assert abs(dx-0.000212) < 1e-6 and abs(dy-0.005998) < 1e-6
assert x06 < xl < x04 and y06 < yl < y04  # arrow crosses the lock, not symmetric in (x,y)
print("OK: arrow horizontal at gamma=0, crossover gamma*~0.493, vertical (dy/dx~2gamma) at height. "
      "Coordinate identity only; does not force a zero onto beta=1/2.")
