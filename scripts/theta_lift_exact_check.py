"""Third Minus Half role row, exact part: theta lifts.
Theta_Q(z) = sum_{v in Z^2} q^{Q(v)} = sum_N r_Q(N) q^N,
so r_Q(N) counts lattice points on the shell Q(v)=N. Empty shell => coeff 0.
Example d=1, Q(x,y)=x^2+y^2 (example only, not the proof's d).
Iteration: IF each lift adds >= e to v_p (external gain), m lifts give >= m*e
exactly, by addition. The per-lift gain and quadratic cost stay external;
the q_n^k repeated-step reading stays role.
"""
from math import isqrt

def r(N):
    s=isqrt(N)
    return sum(1 for x in range(-s,s+1) for y in range(-s,s+1) if x*x+y*y==N)

def primes(n):
    sieve=[True]*n; sieve[:2]=[False,False]
    for i in range(2,isqrt(n)+1):
        if sieve[i]:
            sieve[i*i:n:i]=[False]*len(range(i*i,n,i))
    return [i for i,v in enumerate(sieve) if v]

ps=primes(500)
inert=[p for p in ps if p%4==3]; split=[p for p in ps if p%4==1]
assert all(r(p)==0 for p in inert)
assert all(r(p)==8 for p in split)
assert r(2)==4                      # ramified, apart
assert all(r(p*p)==4 for p in inert)  # shell p^2: (+-p,0),(0,+-p)
# exact divisor formula r(N)=4*(d1(N)-d3(N)) for all N<500
for N in range(1,500):
    d=sum((1 if d%4==1 else -1 if d%4==3 else 0) for d in range(1,N+1) if N%d==0)
    assert r(N)==4*d, N
# exact accumulation arithmetic (gain per lift itself is external)
for e in range(1,6):
    for m in range(1,21):
        assert sum([e]*m)==m*e
print("inert p<500:",len(inert),"all r(p)=0; split:",len(split),"all r(p)=8; r(2)=4")
print("r(p^2)=4 for inert p; r(N)=4(d1-d3) verified N<500; m lifts x e = m*e")
