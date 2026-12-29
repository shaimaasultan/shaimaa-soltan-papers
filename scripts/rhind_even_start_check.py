"""Even-start pattern in the 50 Rhind 2/n entries (odd n = 3..101).

Her observation for 2/13: start with the even fraction 1/8 instead of 1/7.
Counted over the whole table: how many entries start with an even
denominator a, and what are the exceptions?
"""
from fractions import Fraction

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

assert sorted(R) == list(range(3, 102, 2)) and len(R) == 50
for n, ds in R.items():
    assert sum(Fraction(1, d) for d in ds) == Fraction(2, n)
    assert len(set(ds)) == len(ds)

even = [n for n, ds in R.items() if ds[0] % 2 == 0]
odd  = [n for n, ds in R.items() if ds[0] % 2 == 1]
print(f"even start: {len(even)} of 50")
print("odd-start exceptions (n, denominators):")
for n in odd:
    print(f"  2/{n} = " + " + ".join(f"1/{d}" for d in R[n]))

# The exceptions in shift terms: a = m + s, k = 2a - n
for n in odd:
    a, m = R[n][0], (n + 1) // 2
    print(f"  n={n}: a={a}, m={m}, s={a-m}, k={2*a-n}")

# Even start <=> s parity flips with m: a even means s and m same parity
for n, ds in R.items():
    a, m = ds[0], (n + 1) // 2
    assert (a % 2 == 0) == ((a - m) % 2 == m % 2)
print("verified: all 50 entries re-sum exactly; even-start count and exceptions as above")

# Structure of the exceptions: 25, 65, 85 are scalings of the 2/5 entry
for q in (5, 13, 17):
    assert R[5 * q] == [3 * q, 15 * q]
    assert Fraction(1, 3 * q) + Fraction(1, 15 * q) == Fraction(2, 5 * q)
print("exceptions: 2/5 itself (basic gap, m=3 odd), its scalings by 5, 13, 17")
print("            (2/25, 2/65, 2/85), and the special 2/101 (a = n)")
