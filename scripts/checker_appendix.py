# Exhaustive cycle check to length 22 (Section 7.5)
def compose_fast(seq):          # (3^o, 2^(e+o), R), built in order
    p = q = 1
    R = 0
    for step in seq:
        if step == 'E':         # E: R unchanged, q doubles
            q *= 2
        else:                   # O: R -> 3R + q, then q doubles
            p *= 3
            R = 3 * R + q
            q *= 2
    return p, q, R

total_checked = total_integer = 0
found = []
for n in range(2, 23):          # every length 2..22
    checked = integer = 0
    for seq in product('EO', repeat=n):
        if 'O' not in seq:      # all-E: R = 0, candidate 0
            continue
        p, q, R = compose_fast(seq)
        d = q - p               # denominator 2^n - 3^o
        if d <= 0:              # drift fails: candidate <= 0
            continue
        checked += 1
        if R % d == 0:          # candidate x = R/d is an integer
            integer += 1
            x = R // d
            found.append((''.join(seq), x,
                          parity_matches(''.join(seq), x)))
    print(n, checked, integer)
    total_checked += checked
    total_integer += integer
print('total', total_checked, total_integer)   # total 7286490 22
print(found)
print(all(ok for seq, x, ok in found))        # True
print(all(seq in ('OE' * (len(seq) // 2), 'EO' * (len(seq) // 2))
          for seq, x, ok in found))           # True
