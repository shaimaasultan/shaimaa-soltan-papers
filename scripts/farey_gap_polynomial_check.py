from fractions import Fraction as F
from math import lcm

def farey(N):
    return sorted({F(a, b) for b in range(1, N + 1)
                   for a in range(b + 1)})

def gaps(N):
    fr = farey(N)
    return fr, [y - x for x, y in zip(fr, fr[1:])]

# F5: the author's example, gaps and scaled coefficients
fr5, g5 = gaps(5)
assert fr5 == [F(0), F(1,5), F(1,4), F(1,3), F(2,5), F(1,2),
               F(3,5), F(2,3), F(3,4), F(4,5), F(1)]
assert g5 == [F(1,5), F(1,20), F(1,12), F(1,15), F(1,10),
              F(1,10), F(1,15), F(1,12), F(1,20), F(1,5)]
assert [int(60 * g) for g in g5] == [12, 3, 5, 4, 6, 6, 4, 5, 3, 12]
print('F5 gaps:', [str(g) for g in g5])
print('F5 scaled x60:', [int(60 * g) for g in g5], 'sum', 60)

# Theorem 14 to cutoff 60: palindrome, sum 1, even count (N >= 2),
# degree = gaps - 1, P(1) = 1, P(-1) = 0, P'(1) = degree/2,
# first and largest gap 1/N at the two ends only,
# neighbours: determinant 1, gap 1/(bd), mediant denominator > N
for N in range(2, 61):
    fr, g = gaps(N)
    d = len(g) - 1
    assert g == g[::-1] and sum(g) == 1 and len(g) % 2 == 0
    assert g[0] == g[-1] == F(1, N) == max(g)
    assert all(v < F(1, N) for v in g[1:-1])
    assert sum(((-1) ** i) * v for i, v in enumerate(g)) == 0
    assert sum(i * v for i, v in enumerate(g)) == F(d, 2)
    for x, y in zip(fr, fr[1:]):
        assert y.numerator * x.denominator \
            - x.numerator * y.denominator == 1
        assert y - x == F(1, x.denominator * y.denominator)
        assert x.denominator + y.denominator > N
print('palindrome, P(1)=1, P(-1)=0, ends 1/N: OK to N=60')

# Scaled integer polynomials Q_N = L_N P_N (Table 15)
for N in range(2, 9):
    _, g = gaps(N)
    L = 1
    for v in g:
        L = lcm(L, v.denominator)
    q = [int(L * v) for v in g]
    assert q == q[::-1] and sum(q) == L
    print(f'N={N}: gaps={len(g)} degree={len(g)-1} L={L} Q={q}')

# Converse fails: palindromic, positive, sum 1, not Farey
bad1 = [F(1,4), F(1,2), F(1,4)]          # odd count, max inside
bad2 = [F(1,5), F(3,10), F(3,10), F(1,5)]  # ends 1/5, max inside
for bad in (bad1, bad2):
    assert bad == bad[::-1] and sum(bad) == 1
    assert max(bad) > bad[0] or len(bad) % 2 == 1
print('counterexamples 1/4,1/2,1/4 and 1/5,3/10,3/10,1/5:',
      'palindromic, sum 1, not Farey')
print('All checks passed. Theorem 14 is proved in Section 14;')
print('palindromic alone does not make a polynomial Farey.')
