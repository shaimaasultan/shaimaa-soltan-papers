"""Greedy vs factor-pair form: (u+v)/(u*v) = 1/u + 1/v, 1<u<v.
Claim: greedy's first denominator is u (so greedy finds the factor pair)
iff v > u*(u-1). If v < u*(u-1) it starts below u and misses.
Boundary v = u*(u-1): fraction is exactly 1/(u-1), one greedy term.
Stdlib only."""
from fractions import Fraction
import math

def greedy(f):
    out=[]
    while f:
        a=-(-f.denominator//f.numerator)  # ceil(q/p)
        out.append(a); f-=Fraction(1,a)
    return out

for u in range(2,500):
    for v in range(u+1,500):
        f=Fraction(u+v,u*v)
        assert f==Fraction(1,u)+Fraction(1,v)
        g=greedy(f)
        if v>u*(u-1):
            assert g==[u,v],(u,v,g)
        elif v==u*(u-1):
            assert f==Fraction(1,u-1) and g==[u-1],(u,v,g)
        else:
            assert g[0]<u and g!=[u,v],(u,v,g)
# u=2 always found (v>2=u(u-1))
assert all(greedy(Fraction(2+v,2*v))==[2,v] for v in range(3,200))
for u,v in [(3,5),(3,7),(7,13),(5,7),(3,6)]:
    print(u,v,f"{u+v}/{u*v}","greedy",greedy(Fraction(u+v,u*v)),"threshold",u*(u-1))
print("OK: threshold v>u(u-1) exact for 1<u<v<500")
