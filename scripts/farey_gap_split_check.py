from fractions import Fraction
from math import gcd

def farey(n):
    return sorted({Fraction(a,b) for b in range(1,n+1) for a in range(b+1) if gcd(a,b)==1})
def gaps(n):
    f=farey(n); return [f[i+1]-f[i] for i in range(len(f)-1)], f

for q in range(3,31):
    old,fo=gaps(q-1); new,fn=gaps(q)
    inserted=[x for x in fn if x not in fo]
    assert len(inserted)==sum(1 for a in range(1,q) if gcd(a,q)==1), (q,inserted)
    assert len(new)-len(old)==len(inserted)
    # each inserted is mediant of its old neighbours, denominators sum q, gap splits
    splits=[]
    for x in inserted:
        i=fo.index(max(y for y in fo if y<x))
        a,b=fo[i],fo[i+1]
        assert a.denominator+b.denominator==q, (q,x,a,b)
        assert x==Fraction(a.numerator+b.numerator,q)
        g=b-a; g1=x-a; g2=b-x
        assert g==Fraction(1,a.denominator*b.denominator)
        assert g1==Fraction(1,a.denominator*q) and g2==Fraction(1,b.denominator*q)
        assert g1+g2==g
        splits.append((str(a),str(x),str(b),str(g),str(g1),str(g2)))
    if q in (6,7):
        print(q, "old gaps", [str(g) for g in old])
        print(q, "new gaps", [str(g) for g in new])
        print(q, "splits", splits)
print("verified q=3..30: phi(q) insertions, each mediant b+d=q, 1/(bd)=1/(bq)+1/(dq)")
