"""Day 31 check: the per-k bound q <= sqrt(6k+1) can be dropped.

Mark k slipped by every prime q >= 5 up to sqrt(600001), using the
phases k = +/- 6^-1 (mod q), skipping only the self-hit 6k +/- 1 = q.
A phase hit means q divides a branch; if that branch is composite the
mark is correct however large q is, and the only false mark would be
the branch equalling q itself. Conversely a composite branch has a
prime factor >= 5 and <= sqrt(branch), so it is always caught.
This checker tests named cases only; it prints no Day 31 answers.
"""
import math

def primes_upto(n):
    sieve = [True] * (n + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i:n + 1:i] = [False] * len(range(i * i, n + 1, i))
    return [i for i, ok in enumerate(sieve) if ok]

def slipped_without_bound(k, primes):
    for q in primes:
        if q < 5:
            continue
        inv = pow(6, -1, q)
        if k % q in (inv, (-inv) % q):
            if 6 * k - 1 == q or 6 * k + 1 == q:
                continue  # self-hit: the branch is q itself, prime
            return True
    return False

def is_prime(n):
    return n > 1 and all(n % p for p in range(2, int(n ** 0.5) + 1))

primes = primes_upto(int(math.sqrt(600001)))  # q <= 774 for k <= 100000
for k, expected_slipped in [(1, False), (15, True), (553, True), (555, False)]:
    got = slipped_without_bound(k, primes)
    twin = is_prime(6 * k - 1) and is_prime(6 * k + 1)
    assert got == expected_slipped == (not twin), (k, got, twin)
    print(k, (6 * k - 1, 6 * k + 1), "slipped" if got else "slip-free")
print("all checks pass")
