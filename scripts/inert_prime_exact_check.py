"""Exact criterion check: inert primes in Q(sqrt(-d)), d squarefree > 0.
For odd prime p not dividing d: p inert  <=>  Legendre(-d/p) = -1,
p split <=> +1. (p | d or p=2 can ramify; excluded here.)
Example d=1, Q(i): inert odd p <=> p = 3 mod 4; split <=> p = 1 mod 4.
Stdlib only."""
import math

def primes(n):
    s=[True]*(n+1); s[0]=s[1]=False
    for i in range(2,int(n**.5)+1):
        if s[i]:
            for j in range(i*i,n+1,i): s[j]=False
    return [i for i,v in enumerate(s) if v]

def legendre(a,p):
    a%=p
    if a==0: return 0
    return 1 if pow(a,(p-1)//2,p)==1 else -1

# d=1 classification to 100
inert=[p for p in primes(100) if p>2 and legendre(-1,p)==-1]
split=[p for p in primes(100) if p>2 and legendre(-1,p)==1]
assert inert==[p for p in primes(100) if p%4==3], inert
assert split==[p for p in primes(100) if p%4==1], split
print("Q(i) inert p<100:",inert)
print("Q(i) split p<100:",split)
print("odd powers of first inert primes:",[(p,p,p**3) for p in inert[:4]])

# general squarefree d: Legendre criterion is a partition (no third value) for p not | d
for d in [1,2,3,5,6,7,10,11,14,15]:
    vals={legendre(-d,p) for p in primes(200) if p>2 and d%p!=0}
    assert vals<={-1,1}, (d,vals)
print("criterion partitions odd p not dividing d, for tested squarefree d: OK")
