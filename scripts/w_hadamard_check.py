import cmath, math
w = 1j/math.sqrt(2) - 1/math.sqrt(2)
assert abs(abs(w)-1) < 1e-15
assert abs(w - cmath.exp(3j*math.pi/4)) < 1e-15
assert abs(w**2 + 1j) < 1e-15 and abs(w**4 + 1) < 1e-15 and abs(w**8 - 1) < 1e-14
print("w", w, "w^2", w**2, "w^4", w**4, "w^8", w**8)
GAMMAS = [14.134725141734693, 21.022039638771555, 25.010857580145688]
qs = []
for n, g in enumerate(GAMMAS, 1):
    rho = 0.5 + 1j*g
    R, th = abs(rho), cmath.phase(rho)
    a = 4*th/(3*math.pi); b = -4*math.log(R)/(3*math.pi)
    assert abs(w**(a+1j*b) - rho) < 1e-12
    assert abs(1/rho - w**(-(a+1j*b))) < 1e-14
    c = math.exp(3*math.pi*b/2)
    assert abs(c - 4*math.cos(3*math.pi*a/4)**2) < 1e-15
    assert abs(c - 1/(0.25+g*g)) < 1e-15
    for s in (0.3, 0.5, 2.0):
        canon = ((1-s/rho)*cmath.exp(s/rho)
                 * (1-s/(1-rho))*cmath.exp(s/(1-rho)))
        paired = (1-c*s*(1-s))*cmath.exp(c*s)
        assert abs(canon-paired) < 1e-12
    qs.append(1-1/rho)
    print(n, "a", round(a,6), "b", round(b,6), "c", c)
K = 50
def gram(N):
    return [[sum((qs[m].conjugate()*qs[n])**k for k in range(1, K+1))
             for n in range(N)] for m in range(N)]
def det(M):
    if len(M) == 1: return M[0][0]
    return sum(((-1)**j)*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]])
               for j in range(len(M)))
for N in (1, 2, 3):
    d = det(gram(N)).real; cap = K**N
    assert 0 <= d <= cap
    print("N", N, "det Gram", d, "Hadamard cap", cap, "ratio", d/cap)
print("all checks passed")
