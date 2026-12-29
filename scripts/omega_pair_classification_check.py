"""(omega, Omega) pair classification for 1/x chain denominators. Stdlib only.
omega = distinct prime factors, Omega = with multiplicity (A+B for q^A r^B).
"""
from fractions import Fraction
from math import gcd

def factorise(n):
    f, d = {}, 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1; n //= d
        d += 1 if d == 2 else 2
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def omega(n): return len(factorise(n))
def Omega(n): return sum(factorise(n).values())

def chain(x):  # odd x >= 5: closing x*m, rungs d(d+1), m <= d < x
    m = (x + 1) // 2
    return [x * m] + [d * (d + 1) for d in range(m, x)]

for x in range(5, 2000, 2):
    m = (x + 1) // 2
    dens = chain(x)
    assert sum(Fraction(1, D) for D in dens) == Fraction(1, x)
    assert gcd(x, m) == 1
    # closing: both counts add
    assert (omega(x*m), Omega(x*m)) == (omega(x)+omega(m), Omega(x)+Omega(m))
    # rungs: d, d+1 coprime, both counts add
    for d in range(m, x):
        assert gcd(d, d+1) == 1
        assert (omega(d*(d+1)), Omega(d*(d+1))) == \
               (omega(d)+omega(d+1), Omega(d)+Omega(d+1))
    for D in dens:
        w, W = omega(D), Omega(D)
        assert 2 <= w <= W
        assert (w, W) == (2, 2) or not (w == 2 and W == 2)
        # prime x prime  <=> (2,2);  prime^A x prime^B <=> omega=2, Omega=A+B
        f = factorise(D)
        assert (len(f) == 2 and all(e == 1 for e in f.values())) == ((w, W) == (2, 2))

for x in (13, 17):
    print(x, [(D, omega(D), Omega(D)) for D in chain(x)])
print("all checks passed: odd x < 2000")
