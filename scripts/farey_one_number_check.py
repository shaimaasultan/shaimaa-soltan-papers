# Section 17: one number N determines the coefficients (Theorem 16)
# Standard library only. Exact rational arithmetic throughout.
from fractions import Fraction
from math import gcd


def phi(n):
    return sum(1 for a in range(1, n + 1) if gcd(a, n) == 1)


def farey(N):
    # F_N from the single seed N: reduced fractions a/b, b <= N.
    return sorted({Fraction(a, b) for b in range(1, N + 1)
                   for a in range(b + 1) if gcd(a, b) == 1})


def gaps(N):
    fr = farey(N)
    return [y - x for x, y in zip(fr, fr[1:])]  # coefficients of P_N


# (i) The seed determines every coefficient; ends recover the seed.
for N in range(2, 61):
    g = gaps(N)
    assert g == g[::-1] and sum(g) == 1          # palindrome, unit sum
    assert g[0] == g[-1] == Fraction(1, N)       # end coefficient 1/N
    assert max(g) == Fraction(1, N)              # ends are largest

# (ii) Degree formula d(N) = sum_{b<=N} phi(b) - 1, always odd.
degrees = {}
for N in range(2, 61):
    g = gaps(N)
    d = sum(phi(b) for b in range(1, N + 1)) - 1
    assert len(g) - 1 == d and d % 2 == 1
    degrees[N] = d
assert [degrees[N] for N in range(2, 16)] == [
    1, 3, 5, 9, 11, 17, 21, 27, 31, 41, 45, 57, 63, 71]

# Degree rises by phi(N) at each step (Theorem 15), so it is
# strictly increasing: degree determines N, but not every degree
# occurs. Even degrees never occur; some odd degrees are jumped.
for N in range(3, 61):
    assert degrees[N] - degrees[N - 1] == phi(N)
assert 12 not in degrees.values()                # ax^12+...+z: no N
assert degrees[6] == 11 and degrees[7] == 17     # nearest either side
jumped = [d for d in range(1, 72, 2)
          if d not in {degrees[N] for N in range(2, 16)}]
assert jumped[:6] == [7, 13, 15, 19, 23, 25]

# (iii) The author's cases: N = 5, 6, 7 coefficients from the seed.
assert [int(60 * g) for g in gaps(5)] == [12, 3, 5, 4, 6, 6, 4, 5, 3, 12]
assert gaps(6)[0] == Fraction(1, 6) and len(gaps(6)) == 12
assert gaps(7)[0] == Fraction(1, 7) and len(gaps(7)) == 18
for N in range(2, 16):
    print(f"N={N:2d} phi(N)={phi(N):2d} gaps={len(gaps(N)):2d} "
          f"degree={degrees[N]:2d} end=1/{N}")
print("degree 12 never occurs: degrees are odd; N=6 gives 11, "
      "N=7 jumps to 17")
print("odd degrees jumped by N=15:", jumped)
print("all checks passed: one number N determines every "
      "coefficient of P_N")
