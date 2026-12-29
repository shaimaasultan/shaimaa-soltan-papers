# Verify the seven residue certificates from collatz_descent_argument.tex
# in E^A O^B insertion language. S-step: odd -> (3x+1)//2 (accelerated O),
# even -> x//2 (E). A class n = rho + 2^H t has one forced H-step pattern,
# a accelerated O's, endpoint (3^a n + B)/2^H, margin Delta=(2^H-3^a)n-B.
classes=[(1,2,1,1),(3,4,2,5),(11,5,3,23),(23,5,3,19),(7,7,4,73),(15,7,4,65),(59,7,4,85)]
covered=set()
for rho,H,a,B in classes:
    pats=set()
    for t in range(200):
        n=rho+(1<<H)*t
        if n==1: continue
        x,pat=n,''
        for _ in range(H):
            if x%2: pat+='O'; x=(3*x+1)//2
            else: pat+='E'; x//=2
        pats.add(pat)
        assert pat.count('O')==a
        assert x==(3**a*n+B)//(1<<H)
        assert (1<<H)-3**a>0 and ((1<<H)-3**a)*n-B>0  # Delta>0: descent
        assert x<n
    assert len(pats)==1, pats
    print(f"rho={rho:2d} H={H} a={a} B={B:2d} pattern={pats.pop()} alpha={(1<<H)-3**a}")
    covered.update(range(rho,128,1<<H))
odd=[r for r in range(1,128,2)]
print("covered odd residues mod 128:",sum(r in covered for r in odd),"/64")
print("uncovered:",[r for r in odd if r not in covered])
