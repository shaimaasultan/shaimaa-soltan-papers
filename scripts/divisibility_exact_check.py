"""Fourth Minus Half role row, exact part: divisibility plus size.
If D = prod p_i^e_i divides a nonzero integer m, then |m| >= D exactly,
equivalently log|m| >= sum e_i log p_i. So a size bound |m| < D forces m = 0.
This is Chebyshev's principle in miniature. External: that the CM
derivatives really carry the prescribed inert-prime powers, and the
conversion of this into the prime-sum bound. Role lane: forced smallness
at prime addresses / lock forces beta to one value.
Example only: inert primes 3 and 7 (d=1 example), D = 3^2 * 7^2 = 441.
"""
from math import log

D = 3**2 * 7**2
assert D == 441
# multiples of D: the open interval (-D, D) contains only 0
inside = [m for m in range(-D + 1, D) if m % D == 0]
assert inside == [0], inside
# every nonzero multiple has |m| >= D, checked over a wide range
for m in range(-200000, 200001):
    if m != 0 and m % D == 0:
        assert abs(m) >= D
# log form: log D = 2 log 3 + 2 log 7 exactly (to float precision)
assert abs(log(D) - (2 * log(3) + 2 * log(7))) < 1e-12
# general form over many exponent patterns on inert primes 3,7,11,19 (p = 3 mod 4)
for e3 in range(0, 5):
    for e7 in range(0, 5):
        for e11 in range(0, 4):
            d = 3**e3 * 7**e7 * 11**e11
            assert [m for m in range(-d + 1, d) if m % d == 0] == [0]
            assert abs(log(d) - (e3*log(3) + e7*log(7) + e11*log(11))) < 1e-9
# size bound below D forces zero; bound at D allows exactly +-D, 0
assert [m for m in range(-440, 441) if m % D == 0] == [0]
assert [m for m in range(-441, 442) if m % D == 0] == [-441, 0, 441]
print("D=3^2*7^2=441; (-441,441) divisible only 0; |m|<441 and 441|m => m=0")
print("log D = 2 log3 + 2 log7; general exponent patterns verified")
