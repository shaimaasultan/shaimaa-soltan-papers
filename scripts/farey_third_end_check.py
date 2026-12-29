"""Third-end coefficients of the Farey gap polynomial P_N.

A coefficient is one third of the end coefficient 1/N exactly when
its gap is 1/(3N), i.e. neighbouring denominators b, d satisfy
b*d = 3*N (with b + d > N and gcd(b, d) = 1, as always for Farey
neighbours).

Classification checked here for N = 2..200:
  * main pair: denominators {3, N}, present exactly when N > 3 and
    3 does not divide N -- left of 1/3 (and right of 2/3) when
    N = 1 mod 3, right of 1/3 (and left of 2/3) when N = 2 mod 3;
  * extra pair at N = 10: 1/6 -> 1/5 and 4/5 -> 5/6, gap 1/30;
  * extra pair at N = 12: 2/9 -> 1/4 and 3/4 -> 7/9, gap 1/36;
  * no other third-end coefficient at any order.

Proof sketch: with b <= d, b*d = 3*N and d <= N give b >= 3.
b = 3 is the main pair. Otherwise 1/b + 1/d > 1/3 (from b + d > N)
and d >= b force b < 6, so b = 4 or 5. b = 4 gives d = 3*N/4 and
N < 16, leaving only N = 12 with gcd(b, d) = 1 and b <= d.
b = 5 gives d = 3*N/5 and N <= 12, leaving only N = 10
(N = 5 is the main pair swapped).
"""
from fractions import Fraction
from math import gcd


def farey(n):
    """Farey sequence F_n as (numerator, denominator) pairs."""
    a, b, c, d = 0, 1, 1, n
    out = [(a, b)]
    while c <= n:
        k = (n + b) // d
        a, b, c, d = c, d, k * c - a, k * d - b
        out.append((a, b))
    return out


def third_end_gaps(n):
    f = farey(n)
    return [((a, b), (c, d)) for (a, b), (c, d) in zip(f, f[1:])
            if b * d == 3 * n]


for n in range(2, 201):
    hits = third_end_gaps(n)
    # every hit really is a gap of 1/(3n), neighbours coprime, b + d > n
    for (a, b), (c, d) in hits:
        assert Fraction(c, d) - Fraction(a, b) == Fraction(1, 3 * n)
        assert gcd(b, d) == 1 and b + d > n

    main = [h for h in hits if {h[0][1], h[1][1]} == {3, n}]
    extra = [h for h in hits if h not in main]

    if n > 3 and n % 3 != 0:
        assert len(main) == 2, (n, main)
        # side of 1/3 flips with n mod 3
        left_of_third = [h for h in main if h[1] == (1, 3)]
        right_of_third = [h for h in main if h[0] == (1, 3)]
        if n % 3 == 1:
            assert len(left_of_third) == 1 and not right_of_third, (n, main)
        else:
            assert len(right_of_third) == 1 and not left_of_third, (n, main)
    else:
        assert main == [], (n, main)

    if n == 10:
        assert extra == [((1, 6), (1, 5)), ((4, 5), (5, 6))], extra
    elif n == 12:
        assert extra == [((2, 9), (1, 4)), ((3, 4), (7, 9))], extra
    else:
        assert extra == [], (n, extra)

print("third-end classification verified exactly for N = 2..200")
print("main pair {3, N} iff N > 3 and 3 does not divide N;")
print("extras only at N = 10 (gap 1/30) and N = 12 (gap 1/36)")
print("all checks passed")
