"""Census: which Rhind 2/n entries are scaled factor-pair forms?

Scaled form: n = u*v, u < v, t = (u+v)/2, 2/n = 1/(t*u) + 1/(t*v).
u = 1 gives the greedy basic form. Stdlib only.
"""
from fractions import Fraction
from math import isqrt

R = {3:[2,6],5:[3,15],7:[4,28],9:[6,18],11:[6,66],
13:[8,52,104],15:[10,30],17:[12,51,68],19:[12,76,114],
21:[14,42],23:[12,276],25:[15,75],27:[18,54],
29:[24,58,174,232],31:[20,124,155],33:[22,66],35:[30,42],
37:[24,111,296],39:[26,78],41:[24,246,328],
43:[42,86,129,301],45:[30,90],47:[30,141,470],49:[28,196],
51:[34,102],53:[30,318,795],55:[30,330],57:[38,114],
59:[36,236,531],61:[40,244,488,610],63:[42,126],65:[39,195],
67:[40,335,536],69:[46,138],71:[40,568,710],
73:[60,219,292,365],75:[50,150],77:[44,308],
79:[60,237,316,790],81:[54,162],83:[60,332,415,498],
85:[51,255],87:[58,174],89:[60,356,534,890],91:[70,130],
93:[62,186],95:[60,380,570],97:[56,679,776],99:[66,198],
101:[101,202,303,606]}

def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))

def scaled_forms(n):
    out = []
    for u in range(1, isqrt(n) + 1):
        if n % u == 0:
            v = n // u
            if u < v:
                t = (u + v) // 2
                assert Fraction(1, t*u) + Fraction(1, t*v) == Fraction(2, n)
                out.append((u, v, t, [t*u, t*v]))
    return out

assert sorted(R) == list(range(3, 102, 2)) and len(R) == 50
for n, ds in R.items():
    assert sum(Fraction(1, d) for d in ds) == Fraction(2, n)

basic_matches = []      # u = 1, the greedy basic form
nontrivial_matches = [] # u > 1
for n, ds in R.items():
    for u, v, t, form in scaled_forms(n):
        if form == ds:
            (basic_matches if u == 1 else nontrivial_matches).append((n, u, v, t, ds))

composites = [n for n in R if not is_prime(n)]
print("basic (u=1) matches:", basic_matches)
print("nontrivial scaled matches:", nontrivial_matches)
print(f"composite entries: {len(composites)}, nontrivial scaled matches: {len(nontrivial_matches)}")
assert [x[0] for x in basic_matches] == [3, 5, 7, 11, 23]
assert [x[0] for x in nontrivial_matches] == [27, 35, 75, 91]
assert len(composites) == 25
print("OK: 4 of 25 composite Rhind entries are nontrivial scaled factor pairs: 27, 35, 75, 91")
