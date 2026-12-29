# Affine prime pairs (p, a*p+b): forbidden phases mod q are p=0 and a*p+b=0.
# They coincide iff q | b (for q not dividing a). Boost prod_{q|b,q>2} (q-1)/(q-2),
# with parity handled separately (a*p+b must be odd for odd p).
def sieve(n):
    is_p=bytearray(b'\x01')*(n+1); is_p[0:2]=b'\x00\x00'
    for i in range(2,int(n**.5)+1):
        if is_p[i]: is_p[i*i::i]=b'\x00'*len(is_p[i*i::i])
    return is_p
N=200000
# need primality up to max a*p+b for p<N, a<=3
is_p=sieve(3*N+10)
primes=[p for p in range(3,N) if is_p[p]]
def count(a,b):
    return sum(1 for p in primes if is_p[a*p+b])
cases=[(1,2,'twin'),(1,6,'sexy'),(-1,None,'goldbach (skip)'),(2,1,'Sophie Germain'),(2,3,'2p+3'),(2,5,'2p+5'),(2,15,'2p+15'),(3,2,'3p+2'),(3,4,'3p+4'),(3,8,'3p+8')]
for a,b,name in cases:
    if b is None: continue
    print(name, f"a={a} b={b}", count(a,b))
# ratios vs Sophie
s=count(2,1)
for b in (3,5,15):
    print(f"ratio (2p+{b})/Sophie = {count(2,b)/s:.3f}")
# forbidden-phase coincidence check
for a,b in [(1,2),(1,6),(2,1),(2,3),(2,15),(3,2)]:
    coinc=[]
    for q in range(3,50):
        if not is_p[q] or a%q==0: continue
        forb={0, (-b*pow(a,-1,q))%q}
        if len(forb)==1: coinc.append(q)
    print(f"a={a} b={b} coinciding carriers q<50: {coinc}")
