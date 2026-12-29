"""Second role row made exact: CM forms (example d=1, Q(i)).

Theta series  Theta = sum_{a,b in Z} q^(a^2+b^2).
Coefficient of q^p is r2(p) = #{(a,b): a^2+b^2=p}.
Checks, for primes p < 500:
  p = 2            -> r2(p) = 4   (ramified, sits apart)
  p = 3 mod 4      -> r2(p) = 0   (inert: CM forces a_p = 0)
  p = 1 mod 4      -> r2(p) = 8   (split)
Finite check of the example only; the general CM implication
a_p = chi(p) a_p with chi(p) = -1  =>  a_p = 0 is algebra.
Stdlib only.
"""
from math import isqrt

def primes(n):
    sieve = [True]*n
    sieve[0:2] = [False, False]
    for i in range(2, isqrt(n)+1):
        if sieve[i]:
            sieve[i*i::i] = [False]*len(sieve[i*i::i])
    return [i for i, ok in enumerate(sieve) if ok]

def r2(p):
    return sum(1 for a in range(-isqrt(p), isqrt(p)+1)
                 for b in range(-isqrt(p), isqrt(p)+1)
                 if a*a + b*b == p)

inert, split = [], []
for p in primes(500):
    c = r2(p)
    if p == 2:
        assert c == 4, (p, c)
    elif p % 4 == 3:
        assert c == 0, (p, c)
        inert.append(p)
    else:
        assert p % 4 == 1 and c == 8, (p, c)
        split.append(p)

print("inert p=3 mod 4, coeff 0:", inert[:10], "...")
print("split p=1 mod 4, coeff 8:", split[:10], "...")
print("ramified p=2, coeff 4")
print(f"OK: all {len(inert)+len(split)+1} primes < 500 checked")
