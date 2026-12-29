from itertools import product

# 1) Legal words = no OO; count = Fib(n+2), F1=F2=1
def fib(k):  # F1=F2=1
    a,b=0,1
    for _ in range(k): a,b=b,a+b
    return a
for n in range(1,13):
    words=[''.join(w) for w in product('EO',repeat=n) if 'OO' not in ''.join(w)]
    assert len(words)==fib(n+2), (n,len(words),fib(n+2))
    # circular (cycle) words: also no OO across wrap; count = Lucas L_n
    circ=[w for w in words if not (w[0]=='O' and w[-1]=='O')]
    lucas=fib(n-1)+fib(n+1) if n>=2 else 1
    assert len(circ)==lucas, (n,len(circ),lucas)
print('word counts Fib(n+2), circular Lucas: OK to n=12')

# 2) Block transitions EE,EO,OE: only EO->OE forbidden
blocks=['EE','EO','OE']
forbidden=[(a,b) for a in blocks for b in blocks if 'OO' in a+b]
assert forbidden==[('EO','OE')], forbidden
print('only forbidden block transition EO->OE: OK')

# 3) Standard gaps g_i>=1  <-> accelerated gaps h_i=g_i-1>=0
#    R_std = sum_{i=0}^{o-1} 3^(o-1-i) 2^(s_i), s_0=0, s_i=g_1+..+g_i
#    denominator 2^e-3^o, e=sum g_i ; accelerated total steps also e
def R_std(gaps):
    o=len(gaps); s=0; total=0
    for i in range(o):
        total += 3**(o-1-i) * 2**s
        s += gaps[i]
    return total
# known cycle o=1,g=2 -> x=1
assert R_std([2])==1 and 2**2-3==1
# compose affine map directly and compare for all small gap tuples
def compose(gaps):
    # x -> (3^o x + R)/2^e  via iterating x:=(3x+1)/2^g symbolically as (A x+B)/C
    A,B,C=1,0,1
    for g in gaps:
        A,B,C = 3*A, 3*B+C, C*2**g
    return A,B,C
for o in range(1,6):
    for gaps in product(range(1,6), repeat=o):
        A,B,C=compose(gaps)
        assert A==3**o and C==2**sum(gaps) and B==R_std(gaps), gaps
print('R_std formula vs affine composition: OK, o<=5, gaps<=5')

# 4) gap decided by x mod 4: g=v2(3x+1); g=1 iff x=3 mod4, g>=2 iff x=1 mod4
def v2(m):
    c=0
    while m%2==0: m//=2; c+=1
    return c
for x in range(1,100000,2):
    g=v2(3*x+1)
    assert (g==1)==(x%4==3)
print('g=1 iff x=3 mod 4: OK odd x<100000')

# examples: trajectories in standard notation
def pattern(x, steps):
    out=[]
    for _ in range(steps):
        if x%2: out.append('O'); x=3*x+1
        else: out.append('E'); x//=2
    return ''.join(out)
print('7 :', pattern(7,8))    # OEOEOE...
print('27:', pattern(27,12))
print('1 :', pattern(1,6))    # OEE repeated
