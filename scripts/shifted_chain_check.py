"""Shifted 1/x chain: start the rung sum at any a with x/2 < a < x.

    1/x = k/(a*x) + sum_{d=a}^{x-1} 1/(d*(d+1)),   k = 2a - x.

k is the same shift numerator as in the Rhind 2/n route (there a = m+s
gives remainder k/(a*n) with k = 2s+1). Here a = m is k = 1 (odd x),
each extra shift raises k by 2 and drops one rung. The closing piece
k/(a*x) is a single unit fraction exactly when k divides a*x,
equivalently k/g divides x for g = gcd(a, x). Stdlib only.
"""
from fractions import Fraction
from math import gcd


def shifted(x, a):
    k = 2 * a - x
    rungs = Fraction(1, a) - Fraction(1, x)  # telescoping rung sum
    return k, Fraction(k, a * x) + rungs


# Direct rung sums for small x (exact fractions).
for x in range(3, 200):
    for a in range(x // 2 + 1, x):
        direct = Fraction(2 * a - x, a * x) + sum(
            Fraction(1, d * (d + 1)) for d in range(a, x))
        assert direct == Fraction(1, x), (x, a)
print("direct rung sums verified: all starts, x < 200")

# All starts x < 5000: identity in integer form k + x - a = a
# (closing k/(ax) + 1/a - 1/x = (k + x - a)/(ax) = 1/x), plus
# range/parity, the one-piece condition, and distinctness bound.
for x in range(3, 5000):
    for a in range(x // 2 + 1, x):
        k = 2 * a - x
        g = gcd(a, x)
        assert 1 <= k < x and k % 2 == x % 2
        assert k + x - a == a
        assert gcd(k, a) == g and k % g == 0
        assert (a * x % k == 0) == (x % (k // g) == 0)
        # k > 1 one-piece: closing denominator below every rung
        if k > 1 and a * x % k == 0:
            assert a * x // k < a * (a + 1)
print("identity + one-piece condition k/g | x verified: all starts x < 5000")

# Examples (exact).
def show(x, a):
    k, total = shifted(x, a)
    rungs = [d * (d + 1) for d in range(a, x)]
    print(f"x={x} a={a} k={k}: closing {k}/{a*x} = {Fraction(k, a*x)}, "
          f"rungs {rungs}, sum={total}")

show(9, 5)    # k=1, her original chain
show(9, 6)    # k=3 divides a: 1/18 + 1/42 + 1/56 + 1/72
show(9, 7)    # k=5: closing 5/63, no two-part factor-multiple split
show(15, 10)  # k=5 divides x: 1/30 + rungs 110..210 (6 terms, not 8)
show(10, 6)   # even x, k=2: 1/30 + 1/42 + 1/56 + 1/72 + 1/90
show(12, 10)  # k=8 divides a*x only: closing 1/15
assert Fraction(1, 18) + Fraction(1, 42) + Fraction(1, 56) + Fraction(1, 72) == Fraction(1, 9)
assert Fraction(1, 30) + sum(Fraction(1, d * (d + 1)) for d in range(10, 15)) == Fraction(1, 15)
# Rhind link: closing piece = Rhind remainder, split the same way.
assert Fraction(1, 52) + Fraction(1, 104) + sum(
    Fraction(1, d * (d + 1)) for d in range(8, 13)) == Fraction(1, 13)
assert Fraction(1, 51) + Fraction(1, 68) + sum(
    Fraction(1, d * (d + 1)) for d in range(12, 17)) == Fraction(1, 17)

# One-piece starts beyond k=1: k|a or k|x is not necessary.
both = neither = 0
first_neither = None
repeats = []
for x in range(3, 500):
    for a in range(x // 2 + 1, x):
        k = 2 * a - x
        if a * x % k == 0:
            dens = [a * x // k] + [d * (d + 1) for d in range(a, x)]
            if len(dens) != len(set(dens)):
                repeats.append((x, a))
            if k > 1:
                if a % k == 0 or x % k == 0:
                    both += 1
                else:
                    neither += 1
                    first_neither = first_neither or (x, a, k)
print(f"one-piece shifted starts x<500, k>1: {both} with k|a or k|x, "
      f"{neither} with k|a*x only, first {first_neither}")
assert (both, neither, first_neither) == (1636, 945, (12, 10, 8))
# One-piece repeats only at k=1 (the Pell family), as proved in text.
assert repeats == [(3, 2), (119, 60)], repeats
print("one-piece repeats x<500 only (3,2), (119,60): k=1 Pell cases")
print("all checks pass")
