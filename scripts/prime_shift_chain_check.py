"""One-piece shifted 1/x chains: primality forces k=1.

Shifted chain (odd x, x/2 < a < x, k = 2a - x):
    1/x = k/(a*x) + sum_{d=a}^{x-1} 1/(d*(d+1))
Closing piece is one unit fraction iff k divides a*x.
Claims checked:
  * x prime     -> only k = 1 works.
  * x composite -> every proper divisor d of x gives a working shift k = d
                   (so at least k = 1 and k = smallest prime factor).
"""
from fractions import Fraction

def one_piece_shifts(x):
    out = []
    for a in range(x // 2 + 1, x):
        k = 2 * a - x
        if (a * x) % k == 0:
            total = Fraction(k, a * x) + sum(
                Fraction(1, d * (d + 1)) for d in range(a, x))
            assert total == Fraction(1, x)
            out.append((a, k))
    return out

def is_prime(n):
    return n > 1 and all(n % d for d in range(2, int(n ** 0.5) + 1))

for x in range(3, 1000, 2):
    shifts = one_piece_shifts(x)
    ks = [k for _, k in shifts]
    if is_prime(x):
        assert ks == [1], (x, shifts)
    else:
        proper_divisors = [d for d in range(1, x) if x % d == 0]
        assert all(d in ks for d in proper_divisors), (x, shifts)
        assert len(ks) >= 2

for x in (9, 11, 15, 21, 25):
    print(x, "prime" if is_prime(x) else "composite", one_piece_shifts(x))
print("OK: odd x < 1000")
