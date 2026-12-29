"""Fifth Minus Half role row, exact part: the Gaussian norm.

For alpha = u + iv in Z[i] (the d=1 example), N(alpha) = alpha * conj(alpha)
= u^2 + v^2 is a nonnegative integer, N(alpha*beta) = N(alpha)*N(beta), and
N(alpha) = 0 iff alpha = 0; the units are exactly N(alpha) = 1.
Divisibility passes through the norm exactly: pi | alpha in Z[i] implies
N(pi) | N(alpha) in Z, so alpha != 0 gives N(alpha) >= N(pi). For an inert
prime p = 3 mod 4, N(p) = p^2, so p | alpha and alpha != 0 force
N(alpha) >= p^2 -- the bridge from the divisibility row.
Minus Half reading, exact identity: |w^(a+ib)|^2 = e^(-3*pi*b/2); in the
opposite design x=b, y=a this is e^(-3*pi*x/2), so the rotation y drops out
of the squared radius exactly. Role lane: squared radius / x-lane.
External: that the CM values' Gaussian norm is comparable with their
divisibility at leading order (with the Chowla-Selberg period, next row).
"""
from math import exp, pi, isqrt
from cmath import exp as cexp


def N(u, v):
    return u * u + v * v


# multiplicativity over a wide lattice box
for u in range(-12, 13):
    for v in range(-12, 13):
        for s in range(-6, 7):
            for t in range(-6, 7):
                # (u+iv)(s+it) = (us-vt) + i(ut+vs)
                assert N(u * s - v * t, u * t + v * s) == N(u, v) * N(s, t)
# zero and units
assert [(u, v) for u in range(-3, 4) for v in range(-3, 4) if N(u, v) == 0] == [(0, 0)]
assert sorted((u, v) for u in range(-3, 4) for v in range(-3, 4) if N(u, v) == 1) == \
    [(-1, 0), (0, -1), (0, 1), (1, 0)]


def is_prime(n):
    return n > 1 and all(n % k for k in range(2, isqrt(n) + 1))


# inert p = 3 mod 4: no alpha with N(alpha) = p; split p = 1 mod 4: some alpha
inert = [p for p in range(3, 500) if is_prime(p) and p % 4 == 3]
split = [p for p in range(5, 500) if is_prime(p) and p % 4 == 1]
for p in inert:
    assert not any(N(u, v) == p for u in range(-isqrt(p), isqrt(p) + 1)
                   for v in range(-isqrt(p), isqrt(p) + 1)), p
    assert N(p, 0) == p * p
for p in split:
    assert any(N(u, v) == p for u in range(-isqrt(p), isqrt(p) + 1)
               for v in range(-isqrt(p), isqrt(p) + 1)), p
# examples: 5 = (2+i)(2-i), N = 5 each; 3 stays, N(3) = 9
assert N(2, 1) == 5 and N(2, -1) == 5 and N(3, 0) == 9
# norm divisibility bridge: alpha = 3*beta, beta != 0  =>  9 | N(alpha), N(alpha) >= 9
for s in range(-20, 21):
    for t in range(-20, 21):
        if (s, t) != (0, 0):
            assert N(3 * s, 3 * t) % 9 == 0 and N(3 * s, 3 * t) >= 9
# Minus Half squared radius: y drops out, x alone; halves every (2/(3pi)) ln 2
for x in (-1.124380785, -0.5, 0.0, 0.294181, 1.0):
    for y in (0.0, 0.3, 0.651659785):
        z = cexp(complex(-3 * pi * x / 4, 3 * pi * y / 4))  # w^(y+ix)
        assert abs(abs(z) ** 2 - exp(-3 * pi * x / 2)) < 1e-12
from math import log
half_step = 2 * log(2) / (3 * pi)
assert abs(exp(-3 * pi * half_step / 2) - 0.5) < 1e-15

print(f"inert p<500: {len(inert)} with no N(alpha)=p, N(p)=p^2; "
      f"split p<500: {len(split)} all with N(alpha)=p")
print("N multiplicative; units exactly N=1; 3|alpha, alpha!=0 => 9|N(alpha), N(alpha)>=9")
print("|w^(a+ib)|^2 = e^(-3 pi b/2): rotation drops out, squared radius is x-lane only")
