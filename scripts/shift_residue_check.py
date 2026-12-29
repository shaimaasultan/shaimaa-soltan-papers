"""Shift-residue rule for Rhind 2/n: gcd(a, n) > 1 iff the shift
s = a - m, m = (n+1)//2, satisfies s = (q-1)/2 (mod q) for some
prime factor q of n.  Stdlib only; exact integer arithmetic."""
from collections import Counter
from fractions import Fraction
from math import gcd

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


def prime_factors(n):
    out, d = [], 2
    while d * d <= n:
        if n % d == 0:
            out.append(d)
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.append(n)
    return out


def hits(n, s):
    """Prime factors q of n whose shift residue class s hits."""
    return [q for q in prime_factors(n) if s % q == (q - 1) // 2]


# The rule itself, for every odd n and shift in a wide range:
# q | a = m + s  <=>  s = (q-1)/2 (mod q), since 2m = n+1 = 1 (mod q).
for n in range(3, 500, 2):
    m = (n + 1) // 2
    for s in range(200):
        a = m + s
        assert (gcd(a, n) > 1) == bool(hits(n, s))
        for q in prime_factors(n):
            assert (a % q == 0) == (s % q == (q - 1) // 2)

# All 50 Rhind entries: hit / no-hit against segment count t.
counts = Counter()
for n, ds in R.items():
    assert sum(Fraction(1, d) for d in ds) == Fraction(2, n)
    a, m = ds[0], (n + 1) // 2
    s, t = a - m, len(ds)
    counts[(bool(hits(n, s)), t)] += 1
assert counts == Counter({(True, 2): 24, (True, 3): 1, (True, 4): 1,
                          (False, 2): 5, (False, 3): 12, (False, 4): 7}), counts

# Worked examples: (n, s, hit factors, t)
examples = {91: (24, [7], 2), 57: (9, [19], 2), 95: (12, [5], 3),
            13: (1, [], 3), 17: (3, [], 3), 35: (12, [5], 2)}
for n, (s, h, t) in examples.items():
    a, m = R[n][0], (n + 1) // 2
    assert (a - m, hits(n, s), len(R[n])) == (s, h, t), n

# Last digit 5 means 5 | n (except n = 5 itself), so the hit class
# s = 2 (mod 5) is available; 7 of the 9 composite digit-5 entries
# hit through q = 5, the other two (65, 85) through 13 and 17.
digit5 = [n for n in R if n % 10 == 5 and n > 5]
assert [n for n in digit5 if 5 in hits(n, R[n][0] - (n + 1) // 2)] == \
    [15, 25, 35, 45, 55, 75, 95]
assert hits(65, R[65][0] - 33) == [13]
assert hits(85, R[85][0] - 43) == [17]

print("shift-residue rule verified: odd n < 500, shifts s < 200")
print("Rhind 50: hit -> t=2 x24, t=3 x1 (95), t=4 x1 (101 special);")
print("          no hit -> t=2 x5 (basic s=0), t=3 x12, t=4 x7")
print("examples:", {n: examples[n] for n in sorted(examples)})
