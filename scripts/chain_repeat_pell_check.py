"""Repeat denominators in Shaimaa's odd 1/x chain.

Chain (odd x>1, m=(x+1)//2):
    1/x = 1/(x*m) + sum_{d=m}^{x-1} 1/(d*(d+1))

The d(d+1) are strictly increasing, so a repeat can only be the
closing denominator x*m equalling some d(d+1).  That condition is
    d(d+1) = x(x+1)/2.
With X=2x+1, D=2d+1 this is the Pell-type equation X^2 - 2D^2 = -1.
"""
from fractions import Fraction
from math import isqrt

def repeat_d(x):
    """Return d with d(d+1)=x*m, or None (x odd)."""
    m = (x + 1) // 2
    target = x * m
    d = isqrt(target)
    for cand in (d - 1, d, d + 1):
        if cand >= 0 and cand * (cand + 1) == target:
            return cand
    return None

def chain_denominators(x):
    m = (x + 1) // 2
    return [x * m] + [d * (d + 1) for d in range(m, x)]

# 1) Brute force over odd x: repeats are exactly the closing-vs-d(d+1) hits.
found = []
for x in range(3, 200_000, 2):
    d = repeat_d(x)
    if d is not None:
        found.append((x, d))
print("repeats, odd x < 200000:", found)
assert found == [(3, 2), (119, 84), (4059, 2870), (137903, 97512)]

# 2) Each repeat really is a repeated denominator, and the chain sums to 1/x.
for x, d in found[:3]:
    denoms = chain_denominators(x)
    assert len(denoms) != len(set(denoms))
    assert denoms.count(x * ((x + 1) // 2)) == 2
    assert sum(Fraction(1, q) for q in denoms) == Fraction(1, x)
    print(f"x={x}: closing {x}*{(x+1)//2} = {d}*{d+1} = {x*((x+1)//2)}")

# Non-repeat example stays distinct.
for x in (9, 11, 13, 101):
    denoms = chain_denominators(x)
    assert len(denoms) == len(set(denoms))
    assert sum(Fraction(1, q) for q in denoms) == Fraction(1, x)

# 3) Pell form and generation of the next repeat.
# X=2x+1, D=2d+1:  X^2 - 2D^2 = -1.  Multiplying X + D*sqrt(2) by
# 17 + 12*sqrt(2) = (1+sqrt(2))^4 (norm 1) gives the next odd-x solution.
def next_repeat(x, d):
    X, D = 2 * x + 1, 2 * d + 1
    assert X * X - 2 * D * D == -1
    X2 = 17 * X + 24 * D
    D2 = 12 * X + 17 * D
    assert X2 * X2 - 2 * D2 * D2 == -1
    return (X2 - 1) // 2, (D2 - 1) // 2

seq = [(3, 2)]
for _ in range(4):
    seq.append(next_repeat(*seq[-1]))
print("Pell-generated repeats (x, d):", seq)
assert seq[:4] == found
for x, d in seq:
    assert x % 2 == 1 and (x + 1) // 2 <= d < x and d * (d + 1) == x * (x + 1) // 2

print("All checks pass: repeats are infinite, next after 4059 is x=137903 (d=97512).")
