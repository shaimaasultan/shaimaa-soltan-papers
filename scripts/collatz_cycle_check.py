"""Exhaustive check of Collatz cycle candidates (stdlib only).

For every accelerated step sequence (E: x//2, O: (3x+1)//2) of length
2..22 containing an O, compose it to A(x) = (3^o x + R) / 2^(e+o).
A cycle needs denominator 2^(e+o) - 3^o > 0 and candidate
x = R / (2^(e+o) - 3^o) a positive integer whose parity matches
the sequence at every step.
"""
from itertools import product

def compose(seq):
    p = q = 1
    R = 0
    for s in seq:
        if s == "E":
            q *= 2
        else:
            p *= 3
            R = 3 * R + q
            q *= 2
    return p, q, R

def parity_matches(seq, x):
    for s in seq:
        if (x % 2 == 0) != (s == "E"):
            return False
        x = x // 2 if s == "E" else (3 * x + 1) // 2
    return True

for n in range(2, 23):
    checked = integer_candidates = cycles = 0
    found = []
    for seq in product("EO", repeat=n):
        if "O" not in seq:
            continue
        p, q, R = compose(seq)
        d = q - p
        if d <= 0:
            continue
        checked += 1
        if R % d:
            continue
        integer_candidates += 1
        x = R // d
        if parity_matches(seq, x):
            cycles += 1
            found.append(("".join(seq), x))
    print(n, "denominator>0:", checked,
          "integer candidates:", integer_candidates,
          "parity-matching:", cycles, found)
