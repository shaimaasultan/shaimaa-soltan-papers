from fractions import Fraction
from math import isqrt

def tau(m):
    return sum(1 for d in range(1, m+1) if m % d == 0)

def two_fraction_forms(n):
    # 2/n = 1/a + 1/b, a < b, via (2a-n)(2b-n) = n^2
    forms = []
    for u in range(1, n):  # u = 2a-n < n for a < b; u | n^2
        if (n*n) % u == 0 and (n+u) % 2 == 0:
            a = (n+u)//2
            v = n*n//u
            b = (n+v)//2
            assert Fraction(1,a)+Fraction(1,b) == Fraction(2,n)
            forms.append((a,b))
    return forms

for n in range(3, 1000, 2):
    forms = two_fraction_forms(n)
    assert len(forms) == (tau(n*n)-1)//2, (n, forms)
    # uniqueness exactly for primes
    prime = all(n % d for d in range(2, isqrt(n)+1))
    assert (len(forms) == 1) == prime, n

for n in [9, 15, 21, 25, 27, 35, 45]:
    print(n, len(two_fraction_forms(n)), two_fraction_forms(n))
print("OK: odd n<1000, count=(tau(n^2)-1)/2, unique iff n prime")
