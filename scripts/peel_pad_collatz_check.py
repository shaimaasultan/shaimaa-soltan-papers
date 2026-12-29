def peel(x): return x//2
def pad1(x): return 2*x+1
def v2(n):
    g=0
    while n%2==0:
        n//=2; g+=1
    return g
def first_repeat(x):
    # b0=1 for odd x; find least i>=1 with b_i == b_{i-1}, leading zeros included
    i=1
    while ((x>>i)&1) != ((x>>(i-1))&1):
        i+=1
    return i

# representation + gap rule, exhaustive odd x
for x in range(1,200000,2):
    assert pad1(x)+x == 3*x+1
    assert peel(pad1(x)+x) == (3*x+1)//2
    assert v2(3*x+1) == first_repeat(x), x
    # g>=m iff low m bits alternate 1,0,1,0,...
    g=v2(3*x+1)
    for m in range(1,18):
        alt=all(((x>>i)&1)==(1 if i%2==0 else 0) for i in range(m))
        assert (g>=m)==alt, (x,m)

# pure peel/pad words: form floor((A x+C)/D), A,D powers of two; test all words to length 8 on samples
from itertools import product
def apply(word,x):
    for op in word:
        x = x//2 if op=='E' else (2*x if op=='0' else 2*x+1)
    return x
for L in range(0,9):
    for word in product('E01',repeat=L):
        # slope from large x differences is a power of two (or zero-ish bounded if many peels? check ratio bounds)
        vals=[apply(word,x) for x in (10**6+1,10**6+3,10**7+1)]
        # exact form check via A=2^p, D=2^e reconstructed from counts is in proof; here just confirm no word equals 3x+1 on odd samples
        assert not all(apply(word,x)==3*x+1 for x in range(1,200,2))

# examples table
for x in [1,5,7,9,13,21,27,85]:
    g=v2(3*x+1)
    print(x, bin(x)[2:], 'pad1+x=',pad1(x)+x, bin(pad1(x)+x)[2:], 'g=',g, 'next odd=',(3*x+1)//2**g)

# closing: 3x+1 a power of two, odd x<100000
closing=[x for x in range(1,100000,2) if (3*x+1)&(3*x)==0]
print('closing x<100000:',closing,[bin(x)[2:] for x in closing])
print('all checks passed')
