"""Three positive parts a+b+c=N: counts, centre, parity, prime triples.
Stdlib only, exact enumeration."""
from fractions import Fraction

def counts(N):
    ordered = sum(1 for a in range(1, N) for b in range(1, N - a)
                  if N - a - b >= 1)
    unordered = sum(1 for a in range(1, N // 3 + 1)
                    for b in range(a, (N - a) // 2 + 1)
                    if N - a - b >= b)
    return ordered, unordered

for N in range(3, 201):
    ordered, unordered = counts(N)
    assert ordered == (N - 1) * (N - 2) // 2
    assert unordered == round(N * N / 12)
    # centre exists exactly when 3 | N
    assert (N % 3 == 0) == any(a == b == N - a - b
                               for a in range(1, N) for b in range(1, N - a)
                               if N - a - b >= 1)
    # parity: number of odd parts has the same parity as N
    for a in range(1, N):
        for b in range(1, N - a):
            c = N - a - b
            if c >= 1:
                assert (a % 2 + b % 2 + c % 2) % 2 == N % 2

# unit shares
assert Fraction(896, 2688) * 3 == 1          # centre of 2688: 896+896+896
assert Fraction(1, 3) + Fraction(1, 3) + Fraction(1, 3) == 1

def primes_upto(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i*i::i] = b"\x00" * len(sieve[i*i::i])
    return {i for i in range(n + 1) if sieve[i]}

P = primes_upto(3000)
def prime_triples(N):
    return [(a, b, N - a - b) for a in sorted(P) if a < N
            for b in sorted(P) if a <= b and N - a - b >= b
            and N - a - b in P]

for N, expected in [(7, 1), (9, 2), (15, 3), (21, 5), (2688, 41), (2689, 4966)]:
    got = prime_triples(N)
    assert len(got) == expected, (N, len(got))
    print(N, len(got), got[:2])

print("ordered (N-1)(N-2)/2, unordered round(N^2/12): OK to N=200")
print("centre exactly when 3|N; odd-part count parity = N parity: OK")
print("2688 centre 896+896+896, unit shares 1/3+1/3+1/3=1")
