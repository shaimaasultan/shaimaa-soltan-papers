# Two lattices for a sum (Goldbach) vs a difference (prime gap g)
# Difference: p, p+g forbidden phases p=0, p=-g (mod q); coincide iff q|g
# Sum:        p, N-p forbidden phases p=0, p= N (mod q); coincide iff q|N
# Boost over odd prime divisors: prod (q-1)/(q-2) in both cases.

def sieve(n):
    is_p = bytearray(b"\x01")*(n+1); is_p[0:2]=b"\x00\x00"
    for i in range(2,int(n**0.5)+1):
        if is_p[i]: is_p[i*i::i]=b"\x00"*len(is_p[i*i::i])
    return is_p

def odd_prime_divisors(n, is_p):
    return [q for q in range(3,n+1,2) if is_p[q] and n%q==0]

def boost(n,is_p):
    b=1.0
    for q in odd_prime_divisors(n,is_p): b*=(q-1)/(q-2)
    return b

N=3000
is_p=sieve(N)
def goldbach_reps(n):  # unordered, p<=n-p
    return [(p,n-p) for p in range(2,n//2+1) if is_p[p] and is_p[n-p]]

for n in (2686,2688,2690, 2100, 2310, 2000, 2048):
    reps=goldbach_reps(n)
    print(n, "odd prime divisors", odd_prime_divisors(n,is_p),
          "boost %.3f"%boost(n,is_p), "reps", len(reps))
print("2688 contains (1327,1361):", (1327,1361) in goldbach_reps(2688),
      "ratio %.4f"%(1361/1327))
# phase coincidence check, exhaustive small
for q in (3,5,7,11,13,31):
    for n in range(4,500,2):
        phases={0 % q, n % q}
        assert (len(phases)==1) == (n % q == 0)
print("phase coincidence iff q|N: OK")
# average reps by boost class, even N in [2000,3000]
from collections import defaultdict
agg=defaultdict(list)
for n in range(2000,3001,2):
    agg[round(boost(n,is_p),3)].append(len(goldbach_reps(n)))
for b in sorted(agg):
    v=agg[b]; print("boost %.3f  count %3d  mean reps %.1f"%(b,len(v),sum(v)/len(v)))
