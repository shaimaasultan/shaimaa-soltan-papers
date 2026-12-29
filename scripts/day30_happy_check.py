def f(n):
    total = 0
    while n:
        n, d = divmod(n, 10)   # peel one digit
        total += d * d
    return total

# Collapse: one step from any n < 100000, then one more.
first = max(f(n) for n in range(100000))
second = max(f(m) for m in range(first + 1))
print(first, second)
assert (first, second) == (405, 171)

# Padding with zeros / permuting digits cannot change the next step.
for n in range(10000):
    assert f(10 * n) == f(n)
    assert f(int(str(n)[::-1])) == f(n)
print("zero-pad and reversal invariance: ok")
