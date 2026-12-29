from fractions import Fraction

def iterate(B,d,x,n):
    for _ in range(n): x=B*x+d
    return x

# pad in base B appending digit d: f(x)=Bx+d, fixed x*=-d/(B-1)
for B in range(2,37):
    for d in range(B):
        xs=Fraction(-d,B-1)
        assert B*xs+d==xs
        for x0 in (0,1,5,2688):
            for n in range(1,8):
                xn=iterate(B,d,x0,n)
                assert Fraction(xn)-xs == B**n*(Fraction(x0)-xs)
        # starting at 0: repdigit d...d = d*(B^n-1)/(B-1)
        for n in range(1,10):
            assert iterate(B,d,0,n)==d*(B**n-1)//(B-1) if d else iterate(B,d,0,n)==0

# decimal ones: fixed -1/9, R_n + 1/9 = 10^n/9
for n in range(1,15):
    R=(10**n-1)//9
    assert Fraction(R)+Fraction(1,9)==Fraction(10**n,9)
# decimal nines: fixed -1
for n in range(1,10):
    assert iterate(10,9,0,n)+1==10**n
# binary pad[1] = Sophie map 2p+1: fixed -1, Mersenne numbers from 0
assert [iterate(2,1,0,n) for n in range(1,7)]==[1,3,7,15,31,63]
# block pad appending k ones (decimal): x -> 10^k x + R_k, same fixed -1/9
for k in range(1,8):
    Rk=(10**k-1)//9
    assert Fraction(Rk,1-10**k)==Fraction(-1,9)
# block 2688 width 4
print("2688 block fixed point:", Fraction(2688,1-10**4))
print("all checks passed")
