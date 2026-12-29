"""Odd vs prime segmentation: lengths, and the combined (union) sheet.
Cuts are at odd multiples: O, 3O, 5O, ... and p, 3p, 5p, ...
Segments run from 0 to window X.
"""

def cuts(step, X):
    pts = [0]
    k = step
    while k < X:
        pts.append(k)
        k += 2 * step
    pts.append(X)
    return pts

def lengths(pts):
    return [b - a for a, b in zip(pts, pts[1:])]

def union_cuts(O, p, X):
    return sorted(set(cuts(O, X)) | set(cuts(p, X)))

# Excel sheets: first segment is half the typical length
for O, p, X in [(15, 3, 105), (15, 7, 105), (21, 7, 147), (25, 5, 125)]:
    assert lengths(cuts(O, X))[0] == O
    assert all(L == 2 * O for L in lengths(cuts(O, X))[1:-1])
    assert lengths(cuts(p, X))[0] == p
    assert all(L == 2 * p for L in lengths(cuts(p, X))[1:-1])

# Nested case p | O: every odd cut is already a prime cut, union = prime sheet
for O, p, X in [(15, 3, 105), (21, 7, 147), (25, 5, 125), (45, 5, 315)]:
    assert O % p == 0
    assert union_cuts(O, p, X) == cuts(p, X), (O, p)
    print(f"nested  O={O} p={p} X={X}: union = prime sheet, "
          f"lengths {lengths(union_cuts(O, p, X))[:6]}...")

# Crossing case p does not divide O: an odd cut splits a prime segment
O, p, X = 15, 7, 105
u = union_cuts(O, p, X)
print(f"crossing O={O} p={p} X={X}: union cuts {u}")
print(f"         union lengths {lengths(u)}, sum {sum(lengths(u))}")
assert u == [0, 7, 15, 21, 35, 45, 49, 63, 75, 77, 91, 105]
assert lengths(u) == [7, 8, 6, 14, 10, 4, 14, 12, 2, 14, 14]
# odd cut 15 splits prime segment [7,21) length 14 into 8 + 6
assert 15 - 7 == 8 and 21 - 15 == 6 and 8 + 6 == 2 * p
# shortest piece: 75 to 77, length 2
assert min(lengths(u)) == 2

# General check: odd cut inside a prime segment splits 2p into a + (2p-a)
for O in range(3, 100, 2):
    for p in [3, 5, 7, 11, 13]:
        if O % p == 0:
            continue
        X = 10 * O * p
        pc = cuts(p, X)
        for c in cuts(O, X)[1:-1]:
            if c in pc:
                continue
            lo = max(x for x in pc if x < c)
            hi = min(x for x in pc if x > c)
            assert (c - lo) + (hi - c) == hi - lo
            assert hi - lo in (p, 2 * p)

print("all checks passed")
