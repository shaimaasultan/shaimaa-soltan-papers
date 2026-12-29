"""First twin-prime pair whose two members are both happy (stdlib only)."""


def chain(n):
    """Happy-number chain from n, stopping at 1 or at the first repeat."""
    seen = []
    while n != 1 and n not in seen:
        seen.append(n)
        n = sum(int(d) ** 2 for d in str(n))
    return seen + [n]


def is_happy(n):
    return chain(n)[-1] == 1


def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1 if d == 2 else 2
    return True


p = 3
while not (is_prime(p) and is_prime(p + 2) and is_happy(p) and is_happy(p + 2)):
    p += 2

print("first both-happy twin pair:", (p, p + 2))
print(p, "->", " -> ".join(map(str, chain(p)[1:])))
print(p + 2, "->", " -> ".join(map(str, chain(p + 2)[1:])))
print("shape mod 30:", (p % 30, (p + 2) % 30), " k =", (p + 1) // 6)
