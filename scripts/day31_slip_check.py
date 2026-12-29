"""Day 31 bug-check vectors only -- no count / largest / longest-run answers.

Phase rule: prime q >= 5 slips k when k == +/- 6^{-1} (mod q),
but only count q <= sqrt(6k+1), so a branch equal to q itself
(the self-hit) is not marked as slipped.
"""
import math


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, math.isqrt(n) + 1))


def slip_hits(k):
    hits = []
    for q in range(5, math.isqrt(6 * k + 1) + 1):
        if not is_prime(q):
            continue
        inv = pow(6, -1, q)
        if k % q in (inv, (-inv) % q):
            hits.append(q)
    return hits


# k, expected slipped-by list
vectors = [
    (1, []),      # (5, 7): self-hits of q=5,7 must not slip it
    (4, [5]),     # (23, 25)
    (553, [31]),  # (3317, 3319): 3317 = 31 * 107, 553 == 26 == 6^{-1} (mod 31)
    (555, []),    # (3329, 3331): first both-happy twin pair stays slip-free
]

for k, expected in vectors:
    got = slip_hits(k)
    status = "ok" if got == expected else "MISMATCH"
    print(f"k={k}: ({6*k-1}, {6*k+1}) slipped by {got}  [{status}]")
    assert got == expected
print("all vectors pass")
