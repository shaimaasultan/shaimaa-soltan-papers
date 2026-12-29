from fractions import Fraction

def check(a,b,p):
    q=a*p+b
    if a==1:
        print(f"a=1 b={b} p={p} q={q}: translation, no finite fixed point, q-p={q-p}")
        return
    x=Fraction(b,1-a)
    print(f"a={a} b={b} p={p} q={q}: fixed x*={x}, p-x*={p-x}, q-x*={q-x}, ratio={(q-x)/(p-x)}")
    assert q-x == a*(p-x)
    assert a*x+b == x

check(1,2,3329)      # twin, translation
check(-1,2688,1327)  # Goldbach, flip about 1344
check(2,1,83)        # Sophie, x*=-1, p+1 doubles
check(3,2,29)        # type (3,2), x*=-1, p+1 triples
check(2,3,5)         # 2p+3: x*=-3
check(2,15,5)        # 2p+15: x*=-15
# iteration: u -> a*u, so k steps: p_k - x* = a^k (p - x*)
a,b,p=2,1,2
chain=[p]
for _ in range(4):
    p=a*p+b; chain.append(p)
print("Cunningham chain from 2:", chain, "p+1:", [x+1 for x in chain])
assert [x+1 for x in chain]==[3,6,12,24,48]
print("all checks pass")
