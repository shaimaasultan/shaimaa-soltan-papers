from fractions import Fraction
from itertools import product

def word_map(word):
    # standard notation: E(x)=x/2, O(x)=3x+1 ; word applied left to right
    a, b = Fraction(1), Fraction(0)   # x -> a x + b
    for s in word:
        if s == 'E': a, b = a/2, b/2
        else:        a, b = 3*a, 3*b+1
    return a, b

# centres of the single steps
assert 3*Fraction(-1,2)+1 == Fraction(-1,2)          # O fixes -1/2
assert Fraction(0)/2 == 0                            # E fixes 0
assert (3*(-1)+1)//2 == -1                           # accelerated O'=(3x+1)/2 fixes -1
for x in range(-50, 200):
    assert 3*x+1 + Fraction(1,2) == 3*(x + Fraction(1,2))   # O triples distance from -1/2

checked = 0
for length in range(1, 13):
    for word in product('EO', repeat=length):
        A, B = word.count('E'), word.count('O')
        a, b = word_map(word)
        assert a == Fraction(3**B, 2**A)
        R = b * 2**A
        assert R.denominator == 1 and R >= 0
        R = int(R)
        if 2**A == 3**B:
            continue  # never happens for (A,B) != (0,0): unique factorisation
        xstar = Fraction(R, 2**A - 3**B)             # fixed point of the composite
        assert a*xstar + b == xstar
        for n in range(1, 300):
            Delta = (2**A - 3**B)*n - R              # paper's margin, Sec. 10.6
            assert Delta == (2**A - 3**B)*(n - xstar)
            assert (a*n + b) - n == Fraction(-Delta, 2**A)   # descent iff Delta > 0
            checked += 1

# the known cycle is a fixed point: O then E,E sends x -> (3x+1)/4, x* = 1/(4-3) = 1
a, b = word_map('OEE'); assert (a, b) == (Fraction(3,4), Fraction(1,4))
assert Fraction(1, 4-3) == 1 and a*1+b == 1
# a growing word: OE, x -> (3x+1)/2, slope > 1, x* = -1 (repelling, negative)
a, b = word_map('OE'); assert Fraction(1, 2-3) == -1 and a*(-1)+b == -1
# a descending word: OEEE, x* = 1/(8-3) = 1/5; every n >= 1 is above x*, so it descends
a, b = word_map('OEEE'); assert Fraction(1, 8-3) == Fraction(1,5)
assert all(a*n+b < n for n in range(1, 1000))
print(f"all checks pass ({checked} word/start pairs, words to length 12)")
print("O fixes -1/2, E fixes 0, accelerated O' fixes -1")
print("composite x* = R/(2^A-3^B); Delta = (2^A-3^B)(n-x*); known cycle OEE: x*=1")
