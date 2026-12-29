"""Log-ruler check: every affine map is a translation after the right ruler.
For x -> a x + b, a != 1: centre x* = b/(1-a), u = x - x*, u -> a u.
If a > 0: log|u| shifts by log a. Twin a=1: x shifts by b.
Goldbach a=-1: |u| unchanged, sign flips (half-turn).
Collatz word (A peels, B insertions): slope 3^B/2^A, log2 slope = -D, D=A-B log2 3.
"""
import math
from fractions import Fraction

def centre(a,b): return Fraction(b,1-a)

# Sophie 83->167 centre -1, u 84->168, log2 shift exactly 1
assert centre(2,1)==-1 and 167+1==2*(83+1)
# Type (3,2) 29->89 centre -1, u 30->90
assert centre(3,2)==-1 and 89+1==3*(29+1)
# Goldbach 2688: centre 1344, distances -17/+17, |u| preserved
assert centre(-1,2688)==1344 and 1327-1344==-17 and 1361-1344==17
# Decimal pad ones: centre -1/9, R_n+1/9 = 10^n/9
for n in range(1,12):
    Rn=(10**n-1)//9
    assert Fraction(Rn)+Fraction(1,9)==Fraction(10**n,9)
# Binary pad[1] = Sophie map, Mersenne
x=0
for k in range(1,8):
    x=2*x+1; assert x+1==2**k
# Collatz words: slope log2 = B*log2(3)-A = -D ; examples
for A,B in [(2,1),(3,1),(2,2),(11,5)]:
    D=A-B*math.log2(3)
    assert abs(math.log2(3**B/2**A)+D)<1e-12
print("Sophie log2 shift:", math.log2(168)-math.log2(84))
print("type(3,2) log3 shift:", math.log(90,3)-math.log(30,3))
print("Goldbach |u|:", abs(-17), abs(17), "sign flips")
print("Collatz OEE slope 3/4, log2 slope:", math.log2(3/4), "= -D, D=", 2-math.log2(3))
print("All checks pass.")
