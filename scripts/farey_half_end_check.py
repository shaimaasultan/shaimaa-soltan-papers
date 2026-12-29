"""Coefficients exactly half the end coefficient in the Farey gap polynomial.

For F_N the end coefficient is 1/N.  A coefficient (gap) 1/(b*d) equals
half of it exactly when b*d = 2*N, where b, d are the denominators of the
two neighbouring fractions.

Claim checked here: for N >= 2, such a coefficient occurs only for
  * odd N >= 3: exactly the two centre coefficients around 1/2, or
  * N = 6: exactly two coefficients, 1/4 -> 1/3 and 2/3 -> 3/4.
No other N has a coefficient equal to 1/(2*N).
"""
from fractions import Fraction


def farey(n):
    """Fractions of F_n in order, by the standard mediant recurrence."""
    a, b, c, d = 0, 1, 1, n
    out = [Fraction(a, b)]
    while c <= n:
        k = (n + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
        out.append(Fraction(a, b))
    return out


def half_end_positions(n):
    f = farey(n)
    target = Fraction(1, 2 * n)
    return [(f[i], f[i + 1]) for i in range(len(f) - 1)
            if f[i + 1] - f[i] == target]


for n in range(2, 201):
    pos = half_end_positions(n)
    if n == 6:
        assert pos == [(Fraction(1, 4), Fraction(1, 3)),
                       (Fraction(2, 3), Fraction(3, 4))], (n, pos)
    elif n % 2 == 1 and n >= 3:
        assert pos == [(Fraction((n - 1) // 2, n), Fraction(1, 2)),
                       (Fraction(1, 2), Fraction((n + 1) // 2, n))], (n, pos)
    else:
        assert pos == [], (n, pos)

# Her F_5 example, and the one even exception F_6.
assert half_end_positions(5) == [(Fraction(2, 5), Fraction(1, 2)),
                                 (Fraction(1, 2), Fraction(3, 5))]
assert Fraction(1, 3) - Fraction(1, 4) == Fraction(1, 12) == Fraction(1, 2) * Fraction(1, 6)

print("N=2..200: half-end coefficients occur only at odd N>=3 (centre pair)")
print("and at N=6 (1/4->1/3 and 2/3->3/4, gap 1/12 = half of end 1/6).")
print("all checks passed")
