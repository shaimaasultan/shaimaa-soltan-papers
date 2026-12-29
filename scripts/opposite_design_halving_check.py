"""Stdlib checker: in opposite design, x-shift Delta halves beta and gamma."""
import math
Delta = 4*math.log(2)/(3*math.pi)
def beta(x,y): return math.exp(-3*math.pi*x/4)*math.cos(3*math.pi*y/4)
def gamma(x,y): return math.exp(-3*math.pi*x/4)*math.sin(3*math.pi*y/4)
def x_of(beta_target,y): return (4/(3*math.pi))*math.log(math.cos(3*math.pi*y/4)/beta_target)

print(f"Delta = 4 ln2/(3 pi) = {Delta:.6f}")
max_err=0.0
for i in range(-40,41):
    x=i/10
    for j in range(0,67):
        y=j/100
        max_err=max(max_err, abs(beta(x+Delta,y)-beta(x,y)/2), abs(gamma(x+Delta,y)-gamma(x,y)/2))
print(f"max |shifted - half| on grid: {max_err:.3e}")
assert max_err < 1e-9  # absolute, values up to ~111 on this grid
for y in [0.0,0.3,0.651660]:
    xs=[x_of(b,y) for b in (1.0,0.5,0.25)]
    print(f"y={y:.6f}  x(beta=1)={xs[0]:.6f}  x(beta=1/2)={xs[1]:.6f}  x(beta=1/4)={xs[2]:.6f}  gaps={xs[1]-xs[0]:.6f},{xs[2]-xs[1]:.6f}")
    assert abs((xs[1]-xs[0])-Delta)<1e-12 and abs((xs[2]-xs[1])-Delta)<1e-12
# first zero on lock (computed gamma1 input, coordinates from paper S27)
x1,y1=-1.124381,0.651660
print(f"first zero approx: beta={beta(x1,y1):.6f} gamma={gamma(x1,y1):.6f}")
print(f"shifted right by Delta: beta={beta(x1+Delta,y1):.6f} gamma={gamma(x1+Delta,y1):.6f}")
print("OK: equal x-steps, beta halves each step. Coordinate identity only; does not force a zero onto beta=1/2.")
