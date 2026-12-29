"""Second both-happy twin pair: exhaustive stdlib check.

A centre 6k is both-happy when 6k-1 and 6k+1 are both happy.
It is a twin pair exactly when k is slip-free (both branches prime).
Prints only the first two both-happy twin pairs and their chains,
plus how many both-happy centres up to the second one slipped.
No Day 31 answers (count / largest / longest slipped run) are printed.
"""

def happy_chain(n):
    chain, seen = [n], set()
    while n != 1 and n not in seen:
        seen.add(n)
        n = sum(int(d) ** 2 for d in str(n))
        chain.append(n)
    return chain if n == 1 else None

def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1 if i == 2 else 2
    return True

both_happy_centres = []   # (k, is_twin)
k = 1
while sum(1 for _, twin in both_happy_centres if twin) < 2:
    a, b = 6 * k - 1, 6 * k + 1
    if happy_chain(a) and happy_chain(b):
        both_happy_centres.append((k, is_prime(a) and is_prime(b)))
    k += 1

twins = [(k, 6 * k - 1, 6 * k + 1) for k, twin in both_happy_centres if twin]
slipped = [k for k, twin in both_happy_centres if not twin]

assert twins == [(555, 3329, 3331), (1117, 6701, 6703)], twins
assert 553 in slipped  # Shaimaa's (3317, 3319), slipped by carrier 31
print("both-happy twin pairs:", twins)
for k, a, b in twins:
    print(k, a, "->", " -> ".join(map(str, happy_chain(a)[1:])),
          "|", b, "->", " -> ".join(map(str, happy_chain(b)[1:])))
print(f"both-happy centres up to k=1117: {len(both_happy_centres)}, "
      f"of which slipped (not twin): {len(slipped)}")
