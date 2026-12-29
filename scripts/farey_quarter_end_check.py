"""Quarter-end coefficients of the Farey gap polynomial P_N.

A coefficient is one quarter of the end coefficient 1/N exactly when
its gap is 1/(4N), i.e. neighbouring denominators b, d satisfy
b*d = 4*N (with b + d > N and gcd(b, d) = 1, as always for Farey
neighbours).

Classification checked here for N = 2..300:
  * main pair: denominators {4, N}, present exactly when N is odd
    and N >= 5 -- left of 1/4 (and right of 3/4) when N = 1 mod 4,
    right of 1/4 (and left of 3/4) when N = 3 mod 4;
  * extra pairs only at N = 10 ({5, 8}, gap 1/40),
    N = 14 ({7, 8}, gap 1/56), N = 15 ({5, 12}, gap 1/60,
    alongside the main pair), and N = 20 ({5, 16}, gap 1/80);
  * no other quarter-end coefficient at any order.

Proof sketch: with b <= d, b*d = 4*N and d <= N give b >= 4.
b = 4 is the main pair, and gcd(4, N) = 1 forces N odd.
Otherwise 1/b + 1/d > 1/4 (from b + d > N) and d >= b force
b < 8, so b = 5, 6 or 7. b = 6 makes d even, so gcd(b, d) >= 2,
impossible. b = 5 gives N = 5k, d = 4k with 2 <= k <= 4, i.e.
N = 10, 15, 20. b = 7 gives N = 7k, d = 4k with k = 2 only,
i.e. N = 14.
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


def quarter_end_gaps(n):
    f = farey(n)
    return [((a, b), (c, d)) for (a, b), (c, d) in zip(f, f[1:])
            if b * d == 4 * n]


EXTRAS = {
    10: [((3, 8), (2, 5)), ((3, 5), (5, 8))],
    14: [((1, 8), (1, 7)), ((6, 7), (7, 8))],
    15: [((2, 5), (5, 12)), ((7, 12), (3, 5))],
    20: [((3, 16), (1, 5)), ((4, 5), (13, 16))],
}

for n in range(2, 301):
    hits = quarter_end_gaps(n)
    for (a, b), (c, d) in hits:
        assert Fraction(c, d) - Fraction(a, b) == Fraction(1, 4 * n)
        assert gcd(b, d) == 1 and b + d > n

    main = [h for h in hits if {h[0][1], h[1][1]} == {4, n}]
    extra = [h for h in hits if h not in main]

    if n >= 5 and n % 2 == 1:
        assert len(main) == 2, (n, main)
        left_of_quarter = [h for h in main if h[1] == (1, 4)]
        right_of_quarter = [h for h in main if h[0] == (1, 4)]
        if n % 4 == 1:
            assert len(left_of_quarter) == 1 and not right_of_quarter, (n, main)
        else:
            assert len(right_of_quarter) == 1 and not left_of_quarter, (n, main)
    else:
        assert main == [], (n, main)

    assert extra == EXTRAS.get(n, []), (n, extra)

print("quarter-end classification verified exactly for N = 2..300")
print("main pair {4, N} iff N odd and N >= 5; side flips with N mod 4;")
print("extras only at N = 10, 14, 15, 20")
print("all checks passed")
