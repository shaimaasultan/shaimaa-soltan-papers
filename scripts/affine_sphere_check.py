"""Centre and radius of an affine prime pair (p, a*p + b), stdlib only.

Every pair is antipodal on the sphere centred at its midpoint:
    centre C = ((a+1)*p + b) / 2
    radius R = ((a-1)*p + b) / 2      (signed; |R| is the radius)
So R/C -> (a-1)/(a+1) as p grows, for a != -1.
Twin a=1: R fixed. Goldbach a=-1: C fixed. Sophie a=2: R/C -> 1/3.
"""
import math
from fractions import Fraction

def centre_radius(a, b, p):
    return Fraction((a + 1) * p + b, 2), Fraction((a - 1) * p + b, 2)

cases = [
    ("twin      a= 1,b=2", 1, 2, [5, 11, 3329]),
    ("sexy      a= 1,b=6", 1, 6, [5, 11, 97]),
    ("Sophie    a= 2,b=1", 2, 1, [5, 11, 83]),
    ("type (3,2)      ", 3, 2, [5, 17, 29]),
    ("Goldbach  a=-1,b=2688", -1, 2688, [1327, 97]),
]
for name, a, b, ps in cases:
    limit = "C fixed" if a == -1 else f"R/C -> {Fraction(a-1, a+1)}"
    print(f"{name}   {limit}")
    for p in ps:
        q = a * p + b
        c, r = centre_radius(a, b, p)
        assert c - r == p and c + r == q          # antipodal about C
        assert c == Fraction(p + q, 2)
        print(f"  p={p:>5} q={q:>5}  C={str(c):>7}  R={str(r):>7}  R/C={float(r/c):.4f}")

# Direction of the pair vector (p, a*p+b) tends to atan(a) for a > 0.
for a in (1, 2, 3):
    print(f"a={a}: direction -> {math.degrees(math.atan(a)):.2f} degrees")
print("all antipodal identities verified")
