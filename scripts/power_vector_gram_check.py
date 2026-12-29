import math, cmath
GAMMAS=[14.134725141734693,21.022039638771555,25.010857580145688]
qs=[]
for n,g in enumerate(GAMMAS,1):
    rho=0.5+1j*g; q=1-1/rho; qs.append(q)
    a=4*math.atan2(g,0.5)/(3*math.pi)
    theta=math.pi-3*math.pi*a/2
    assert abs(abs(q)-1)<1e-14
    assert abs(cmath.phase(q)-theta)<1e-14
    print(n, round(g,6), round(a,6), round(theta,6), q)
K=50
G=[[sum((qs[m].conjugate()*qs[n])**k for k in range(1,K+1))
    for n in range(3)] for m in range(3)]
det=(G[0][0]*(G[1][1]*G[2][2]-G[1][2]*G[2][1])
     -G[0][1]*(G[1][0]*G[2][2]-G[1][2]*G[2][0])
     +G[0][2]*(G[1][0]*G[2][1]-G[1][1]*G[2][0]))
print("Gram diag",[G[i][i] for i in range(3)])
print("G12",G[0][1]); print("G13",G[0][2]); print("G23",G[1][2])
print("det Gram",det)
assert abs(det.imag)<1e-9 and det.real>0
g=GAMMAS[0]
for beta in (0.4,0.5,0.6):
    rho=beta+1j*g; q=1-1/rho
    assert abs(abs(q)**2-(1-2*(beta-0.5)/abs(rho)**2))<1e-14
    print(beta, abs(q), abs(q)**1000)
print("all checks passed")
