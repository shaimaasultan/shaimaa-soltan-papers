"""Coefficients of P_N rebuild F_N: prefix sums give the fractions,
and b_{i+1} = 1/(gap_i * b_i) gives the denominator sequence.
Stdlib only, exact Fraction arithmetic."""
from fractions import Fraction
from math import gcd

def farey(n):
    return sorted({Fraction(a, b) for b in range(1, n + 1)
                   for a in range(b + 1) if gcd(a, b) == 1})

def rebuild(gaps):
    # fractions by prefix sums
    fracs, s = [Fraction(0)], Fraction(0)
    for g in gaps:
        s += g
        fracs.append(s)
    # denominators from gaps alone, starting b0 = 1
    dens, b = [1], 1
    for g in gaps:
        nxt = Fraction(1, 1) / (g * b)
        assert nxt.denominator == 1, (g, b, nxt)
        b = nxt.numerator
        dens.append(b)
    return fracs, dens

for n in range(2, 61):
    f = farey(n)
    gaps = [f[i + 1] - f[i] for i in range(len(f) - 1)]
    fracs, dens = rebuild(gaps)
    assert fracs == f, n
    assert dens == [x.denominator for x in f], n
    assert dens[0] == dens[-1] == 1 and dens[1] == n
    # numerators also from determinant a_{i+1} b_i - a_i b_{i+1} = 1
    nums = [0]
    for i in range(len(gaps)):
        a_next = Fraction(1 + nums[i] * dens[i + 1], dens[i])
        assert a_next.denominator == 1
        nums.append(a_next.numerator)
    assert nums == [x.numerator for x in f], n

f5 = farey(5)
gaps5 = [f5[i + 1] - f5[i] for i in range(len(f5) - 1)]
print("F5 gaps (coefficients):", [str(g) for g in gaps5])
print("denominators rebuilt:  ", rebuild(gaps5)[1])
print("fractions rebuilt:     ", [str(x) for x in rebuild(gaps5)[0]])
print("all checks passed: N=2..60, prefix sums, denominators, numerators")
