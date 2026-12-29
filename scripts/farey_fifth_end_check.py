"""Fifth-end coefficients of the Farey gap polynomial P_N.

A coefficient is one fifth of the end coefficient 1/N exactly when
its gap is 1/(5N), i.e. neighbouring denominators b, d satisfy
b*d = 5*N (with b + d > N and gcd(b, d) = 1, as always for Farey
neighbours).

Classification checked here for N = 2..300:
  * main pair: denominators {5, N}, present exactly when N > 5 and
    5 does not divide N.  Which fifths they sit beside depends on
    N mod 5:
      N = 1 mod 5: outside 1/5 and 4/5  ((N-1)/5)/N < 1/5,
                   4/5 < ((4N+1)/5)/N)
      N = 4 mod 5: inside 1/5 and 4/5   (1/5 < ((N+1)/5)/N,
                   ((4N-1)/5)/N < 4/5)
      N = 2 mod 5: inside 2/5 and 3/5   (2/5 < ((2N+1)/5)/N,
                   ((3N-1)/5)/N < 3/5)
      N = 3 mod 5: outside 2/5 and 3/5  (((2N-1)/5)/N < 2/5,
                   3/5 < ((3N+1)/5)/N)
  * extra pairs only at N = 14 ({7, 10}, gap 1/70),
    N = 18 ({9, 10}, gap 1/90), N = 21 ({7, 15}, gap 1/105),
    and N = 30 ({6, 25}, gap 1/150, with no main pair since
    5 divides 30);
  * no other fifth-end coefficient at any order.

Proof sketch: with b <= d, b*d = 5*N and d <= N give b >= 5.
b = 5 is the main pair, and gcd(5, N) = 1 forces 5 not dividing N
(and N > 5, since denominator 5 must occur in F_N).
Otherwise b + d > N gives 1/b + 1/d > 1/5, and d >= b then forces
b < 10, so b = 6, 7, 8 or 9.  Writing N = b*k, d = 5*k, the
conditions d >= b and b + d > N bound k, and gcd(b, d) = 1
finishes each case: b = 6 gives k = 5 (N = 30); b = 7 gives
k = 2, 3 (N = 14, 21); b = 8 gives k = 2, killed by gcd(8, 10) = 2;
b = 9 gives k = 2 (N = 18).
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


def fifth_end_gaps(n):
    f = farey(n)
    return [((a, b), (c, d)) for (a, b), (c, d) in zip(f, f[1:])
            if b * d == 5 * n]


def expected_main(n):
    """The two main gaps, in increasing order, or [] if there are none."""
    if n <= 5 or n % 5 == 0:
        return []
    r = n % 5
    if r == 1:
        return [(((n - 1) // 5, n), (1, 5)),
                ((4, 5), ((4 * n + 1) // 5, n))]
    if r == 4:
        return [((1, 5), ((n + 1) // 5, n)),
                (((4 * n - 1) // 5, n), (4, 5))]
    if r == 2:
        return [((2, 5), ((2 * n + 1) // 5, n)),
                (((3 * n - 1) // 5, n), (3, 5))]
    # r == 3
    return [(((2 * n - 1) // 5, n), (2, 5)),
            ((3, 5), ((3 * n + 1) // 5, n))]


EXTRAS = {
    14: [((2, 7), (3, 10)), ((7, 10), (5, 7))],
    18: [((1, 10), (1, 9)), ((8, 9), (9, 10))],
    21: [((2, 15), (1, 7)), ((6, 7), (13, 15))],
    30: [((4, 25), (1, 6)), ((5, 6), (21, 25))],
}

for n in range(2, 301):
    hits = fifth_end_gaps(n)
    for (a, b), (c, d) in hits:
        assert Fraction(c, d) - Fraction(a, b) == Fraction(1, 5 * n)
        assert gcd(b, d) == 1 and b + d > n

    main = expected_main(n)
    for gap in main:
        assert gap in hits, (n, gap, hits)
    extra = [h for h in hits if h not in main]
    assert extra == EXTRAS.get(n, []), (n, extra)
    assert len(hits) == len(main) + len(extra), (n, hits)

print("fifth-end classification verified exactly for N = 2..300")
print("main pair {5, N} iff N > 5 and 5 does not divide N;")
print("beside 1/5, 4/5 when N = 1, 4 mod 5, beside 2/5, 3/5 when N = 2, 3 mod 5;")
print("extras only at N = 14, 18, 21, 30")
print("all checks passed")
