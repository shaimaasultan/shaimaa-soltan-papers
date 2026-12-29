"""Checker for the E^A O^B count/position draft (stdlib only).

Verifies:
1. For fixed counts A (E steps) and B (O steps), R is minimised by putting
   all extra padding in the last gap and maximised by putting it in the
   first gap, for all A <= 12.
2. R_min = 3^B - 2^B.
3. The A=8, B=5 extreme examples and their smallest realised starts.
4. Exhaustively for A <= 14: every realised odd-to-odd segment whose
   counts satisfy drift (2^A > 3^B) ends below its start, except the
   all-gap-2 pattern at x = 1 (the known cycle).
"""

from itertools import combinations


def r_of(gaps):
    b = len(gaps)
    total = 0
    prefix = 0
    for i, g in enumerate(gaps):
        total += 3 ** (b - 1 - i) * 2 ** prefix
        prefix += g
    return total


def compositions(a, b):
    """Gap tuples: b parts, each >= 1, summing to a."""
    if b == 1:
        yield (a,)
        return
    for first in range(1, a - b + 2):
        for rest in compositions(a - first, b - 1):
            yield (first,) + rest


def segment(x, b):
    """Apply b odd steps (with their full peel gaps) starting from odd x."""
    gaps = []
    y = x
    for _ in range(b):
        assert y % 2 == 1
        y = 3 * y + 1
        g = (y & -y).bit_length() - 1
        y >>= g
        gaps.append(g)
    return tuple(gaps), y


# 1-2. R bounds
for a in range(2, 13):
    for b in range(1, a):
        vals = [(r_of(g), g) for g in compositions(a, b)]
        r_min, g_min = min(vals)
        r_max, g_max = max(vals)
        assert g_min == (1,) * (b - 1) + (a - b + 1,), (a, b, g_min)
        assert g_max == (a - b + 1,) + (1,) * (b - 1), (a, b, g_max)
        assert r_min == 3 ** b - 2 ** b, (a, b, r_min)
print("R bounds verified for A <= 12; R_min = 3^B - 2^B")

# 3. A=8, B=5 extremes
a, b = 8, 5
den = 2 ** a - 3 ** b
assert den == 13
for gaps, r_expected, x_expected, end_expected in [
    ((1, 1, 1, 1, 4), 211, 95, 91),    # padding late: R_min
    ((4, 1, 1, 1, 1), 1121, 165, 161),  # padding early: R_max
]:
    assert r_of(gaps) == r_expected
    # smallest odd start realising this gap pattern
    found = None
    for x in range(1, 2 ** (a + 1), 2):
        g, end = segment(x, b)
        if g == gaps:
            found = (x, end)
            break
    assert found == (x_expected, end_expected), (gaps, found)
    print(f"gaps {gaps}: R={r_expected}, threshold={r_expected}/{den} "
          f"= {r_expected / den:.2f}, smallest start {x_expected} -> {end_expected}")

# 4. Realised drift segments, A <= 14
patterns = 0
exceptions = []
for a in range(2, 15):
    for b in range(1, a):
        if 2 ** a <= 3 ** b:
            continue
        seen = set()
        for x in range(1, 2 ** (a + 1), 2):
            gaps, end = segment(x, b)
            if sum(gaps) != a or gaps in seen:
                continue
            seen.add(gaps)
            patterns += 1
            if end >= x:
                exceptions.append((a, b, x, end, gaps))
assert all(x == 1 and end == 1 and set(gaps) == {2}
           for _, _, x, end, gaps in exceptions), exceptions
print(f"realised drift patterns A <= 14: {patterns}; "
      f"non-descending: {len(exceptions)}, all the x=1 cycle")
print("all checks passed")
