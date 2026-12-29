"""Stdlib checker: principal-branch complex exponential identities.
Python's ** on complex numbers uses the principal branch.
"""
import cmath, math, random

def F(x, theta, c, k=1.0, sign=-1):
    return ((-1) ** (-1j * x - 0.5)) * (
        cmath.exp(sign * math.pi * x + 1j * theta) - (1j) ** (2j * x - c)
    ) * k

xs = [-2.0, -0.3, 0.0, 0.7, 3.0]
cases = [
    ("Ex1 zero", lambda x: F(x, -math.pi/180, 1/90), lambda x: 0j),
    ("Ex2 zero", lambda x: F(x, -math.pi/3, 2/3), lambda x: 0j),
    ("Ex3 cosh", lambda x: F(x, math.pi/2, 1, sign=+1),
     lambda x: 2 * ((-1) ** (-1j * x)) * math.cosh(math.pi * x)),
    ("Ex4 2sin(1/2)", lambda x: F(x, 0.5, 1/math.pi),
     lambda x: 2 * math.sin(0.5)),
    ("Ex4 halved", lambda x: F(x, 0.5, 1/math.pi, k=0.5),
     lambda x: math.sin(0.5)),
]
for name, got, want in cases:
    err = max(abs(got(x) - want(x)) for x in xs)
    print(f"{name:16s} max error on sample x: {err:.3e}")
    assert err < 1e-9 * max(1.0, max(abs(want(x)) for x in xs))

random.seed(20261224)
worst = 0.0
for _ in range(1000):
    x, theta, c = (random.uniform(-3, 3) for _ in range(3))
    phi = c * math.pi / 2
    formula = 2 * math.sin((theta + phi) / 2) * cmath.exp(1j * (theta - phi) / 2)
    worst = max(worst, abs(F(x, theta, c) - formula))
print(f"general identity, 1000 random triples: max error {worst:.3e}")
assert worst < 1e-12
print("sin(1/2) =", math.sin(0.5))
print("All checks passed.")
