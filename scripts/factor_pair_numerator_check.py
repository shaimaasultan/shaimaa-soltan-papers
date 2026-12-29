"""Factor-pair numerator: n = u*v, 1 < u < v  =>  (u+v)/n = 1/u + 1/v.
In general-numerator language k = p*u - n = u^2, l = p*v - n = v^2.
Stdlib only, exact fractions."""
from fractions import Fraction as F
from math import gcd

# Examples named in the message
assert F(1,3) + F(1,5) == F(8,15)    # k=9,  l=25
assert F(1,5) + F(1,7) == F(12,35)   # k=25, l=49
assert F(1,7) + F(1,13) == F(20,91)  # k=49, l=169
assert F(1,5) + F(1,25) == F(6,25)   # square boundary q=5: (q+1)/q^2

for u in range(2, 200):
    for v in range(u+1, 200):
        n, p = u*v, u+v
        assert p < n
        assert F(1,u) + F(1,v) == F(p,n)
        k, l = p*u - n, p*v - n
        assert (k, l) == (u*u, v*v) and k*l == n*n
        if gcd(u, v) == 1:
            assert gcd(p, n) == 1  # reduced numerator, e.g. distinct semiprime

for q in range(2, 200):  # u = v = q would repeat 1/q + 1/q; nearest distinct form
    assert F(1,q) + F(1,q*q) == F(q+1, q*q)

print("8/15 = 1/3 + 1/5   k=9,  l=25")
print("12/35 = 1/5 + 1/7  k=25, l=49")
print("20/91 = 1/7 + 1/13 k=49, l=169")
print("OK: factor-pair numerator, u<v<200; square boundary q<200")
