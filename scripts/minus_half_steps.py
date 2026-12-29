# Minus Half, Section 28.11: code for each step.
# Copy the blocks in order into one file and run: python3 minus_half_steps.py
# Standard library only. Labels: exact = identity/arithmetic checked here;
# role = Minus Half lane illustration only; external = construction in the
# announced Lean proof, not re-derived here.

# === STEP 0 ===
import cmath, math

w = cmath.exp(3j * math.pi / 4)          # master key, |w| = 1
def address(beta, gamma):
    """(a, b) with w**(a + i b) = beta + i gamma."""
    R, th = math.hypot(beta, gamma), math.atan2(gamma, beta)
    return 4 * th / (3 * math.pi), -4 * math.log(R) / (3 * math.pi)
def point(a, b):
    """w**(a + i b), split as radius times rotation."""
    return math.exp(-3 * math.pi * b / 4) * cmath.exp(3j * math.pi * a / 4)
def beta_gamma(x, y):
    """Opposite design (Sec. 27): x = b radius lane, y = a rotation lane."""
    r = math.exp(-3 * math.pi * x / 4)
    return r * math.cos(3 * math.pi * y / 4), r * math.sin(3 * math.pi * y / 4)
# Hardy sign: sign(G) = sign(-Z), Z real (Sec. 20.1 finder, compact form).
LANC = [0.99999999999980993, 676.5203681218851, -1259.1392167224028,
        771.32342877765313, -176.61502916214059, 12.507343278686905,
        -0.13857109526572012, 9.9843695780195716e-06, 1.5056327351493116e-07]
def gamma_c(z):
    z -= 1
    x = LANC[0] + sum(LANC[i] / (z + i) for i in range(1, len(LANC)))
    t = z + 7.5
    return cmath.sqrt(2 * math.pi) * t ** (z + 0.5) * cmath.exp(-t) * x
NB = 60
DB = [sum(math.factorial(NB + i - 1) * 4 ** i /
          (math.factorial(NB - i) * math.factorial(2 * i))
          for i in range(k + 1)) for k in range(NB + 1)]
def sign_of_G(t):
    s = 0.5 + 1j * t
    eta = -sum(((-1) ** k) * (DB[k] - DB[NB]) / (k + 1) ** s
               for k in range(NB)) / DB[NB]
    zeta = eta / (1 - 2 ** (1 - s))
    theta = cmath.log(gamma_c(0.25 + 0.5j * t)).imag - t / 2 * math.log(math.pi)
    return -(cmath.exp(1j * theta) * zeta).real

print("0  w =", round(w.real, 6), round(w.imag, 6), " |w| =", abs(w))
# === END STEP ===

# === STEP P1 ===
# Encode: a known height gamma_1 (computed input) gets an (a, b) address.
gamma1 = 14.134725141734693
a1_in, b1_in = address(0.5, gamma1)
assert abs(point(a1_in, b1_in) - (0.5 + 1j * gamma1)) < 1e-12
print("P1 a1,b1 =", round(a1_in, 9), round(b1_in, 9))
# === END STEP ===

# === STEP P2 ===
# Lock: beta = 1/2 is one equation tying b to a (Secs. 16, 27).
lock = math.exp(-3 * math.pi * b1_in / 4) * math.cos(3 * math.pi * a1_in / 4)
b_from_a = 4 / (3 * math.pi) * math.log(2 * math.cos(3 * math.pi * a1_in / 4))
assert abs(lock - 0.5) < 1e-12 and abs(b_from_a - b1_in) < 1e-12
print("P2 lock =", lock, " b from a =", round(b_from_a, 9))
# === END STEP ===

# === STEP P3 ===
# Theta disappears: global phase leaves |z| fixed; Hardy phase makes G real,
# so only a sign remains to read (Secs. 19.2, 25).
z = 0.5 + 1j * gamma1
assert abs(abs(cmath.exp(0.7j) * z) - abs(z)) < 1e-12
s_lo, s_hi = sign_of_G(gamma1 - 0.1), sign_of_G(gamma1 + 0.1)
assert s_lo * s_hi < 0                      # sign flip across the zero
print("P3 sign(G) below/above gamma1:", round(s_lo, 4), round(s_hi, 4))
# === END STEP ===

# === STEP P4 ===
# Select: bisect the sign change in a (t = gamma(a) = tan(3 pi a/4)/2).
def a_of_t(t):
    return 4 * math.atan2(t, 0.5) / (3 * math.pi)
lo, hi = a_of_t(14.0), a_of_t(14.3)
flo = sign_of_G(0.5 * math.tan(3 * math.pi * lo / 4))
for _ in range(60):
    mid = (lo + hi) / 2
    fm = sign_of_G(0.5 * math.tan(3 * math.pi * mid / 4))
    if flo * fm <= 0:
        hi = mid
    else:
        lo, flo = mid, fm
a1 = (lo + hi) / 2
print("P4 selected a1 =", round(a1, 9))
# === END STEP ===

# === STEP P5 ===
# Convert: a_n alone returns b_n (lock) and gamma_n (reverse height).
b1 = 4 / (3 * math.pi) * math.log(2 * math.cos(3 * math.pi * a1 / 4))
g1 = 0.5 * math.tan(3 * math.pi * a1 / 4)
assert abs(point(a1, b1) - (0.5 + 1j * g1)) < 1e-9
print("P5 b1,gamma1 =", round(b1, 9), round(g1, 9))
# === END STEP ===

# === STEP P6 ===
# Hadamard pair + explicit-formula wave: one coefficient c_n, three forms.
c1 = math.exp(3 * math.pi * b1 / 2)
assert abs(c1 - 4 * math.cos(3 * math.pi * a1 / 4) ** 2) < 1e-12
assert abs(c1 - 1 / (0.25 + g1 ** 2)) < 1e-12
pair_at_half = 1 - c1 * 0.5 * 0.5           # 1 - c_n s(1-s) at s = 1/2
amp100 = 2 * math.sqrt(100) * math.exp(3 * math.pi * b1 / 4)
print("P6 c1 =", round(c1, 9), " pair(1/2) =", round(pair_at_half, 9),
      " wave amp at x=100:", round(amp100, 6))
# === END STEP ===

# === STEP P7 ===
# Bypass test: beta = 0.6 encodes just as well; its defect is exactly 0.1.
# The chain narrows to the lock but alone does not exclude this address.
a_off, b_off = address(0.6, gamma1)
beta_off, _ = beta_gamma(b_off, a_off)
assert abs(beta_off - 0.6) < 1e-12
print("P7 beta=0.6 address a,b =", round(a_off, 6), round(b_off, 6),
      " defect =", round(beta_off - 0.5, 6))
# === END STEP ===

# === STEP P8 ===
# N(T) audit: count sign changes to T = 52; compare the smooth count.
roots, t0, f0 = [], 0.5, sign_of_G(0.5)
while t0 < 52.0:
    t1, f1 = t0 + 0.25, sign_of_G(t0 + 0.25)
    if f0 * f1 < 0:
        lo, hi, flo = t0, t1, f0
        for _ in range(50):
            mid, fm = (lo + hi) / 2, sign_of_G((lo + hi) / 2)
            if flo * fm <= 0:
                hi = mid
            else:
                lo, flo = mid, fm
        roots.append((lo + hi) / 2)
    t0, f0 = t1, f1
T = 52.0
smooth = T / (2 * math.pi) * math.log(T / (2 * math.pi * math.e)) + 7 / 8
print("P8 zeros found to T=52:", len(roots), " smooth N(T) ~", round(smooth, 2))
# === END STEP ===

# === STEP T1 ===
# Landau gate (exact interface; the one-sided bound itself is external):
# beta <= 1/2 for a zero and its mirror 1-beta <= 1/2 force beta = 1/2.
for beta in (0.4, 0.5, 0.6):
    gate = beta <= 0.5 and (1 - beta) <= 0.5
    print("T1 beta =", beta, " passes both gates:", gate)
    assert gate == (beta == 0.5)
# === END STEP ===

# === STEP T2 ===
# Inert primes (exact selection; x = b lane stays role): Legendre test.
def legendre(a, p):
    v = pow(a % p, (p - 1) // 2, p)
    return -1 if v == p - 1 else v
def primes_below(n):
    sieve = [True] * n
    for i in range(2, int(n ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = [False] * len(sieve[i * i::i])
    return [i for i in range(2, n) if sieve[i]]
inert1 = [p for p in primes_below(100) if p % 2 and legendre(-1, p) == -1]
split1 = [p for p in primes_below(100) if p % 2 and legendre(-1, p) == 1]
assert all(p % 4 == 3 for p in inert1) and all(p % 4 == 1 for p in split1)
print("T2 d=1 inert:", inert1)
print("T2 d=1 split:", split1)
# === END STEP ===

# === STEP T3 ===
# CM vanishing (exact vanishing; source-vector lane stays role):
# d = 1 theta coefficient counts p = a^2 + b^2 representations.
def theta_coeff(p):
    return sum(1 for a in range(-int(p ** 0.5) - 1, int(p ** 0.5) + 2)
               for b in range(-int(p ** 0.5) - 1, int(p ** 0.5) + 2)
               if a * a + b * b == p)
assert all(theta_coeff(p) == 0 for p in inert1)
assert all(theta_coeff(p) == 8 for p in split1)
assert theta_coeff(2) == 4                  # ramified, apart
print("T3 coeff inert p=3,7,11:", [theta_coeff(p) for p in (3, 7, 11)],
      " split p=5,13,17:", [theta_coeff(p) for p in (5, 13, 17)])
# === END STEP ===

# === STEP T4 ===
# Theta lifts (exact shell count; q^k lane role, gain external):
# coeff of q^N counts shell points Q(v) = N; empty shell => 0.
# d = 1: theta_coeff(N) from T3 is that shell count r(N).
assert theta_coeff(3) == 0 and theta_coeff(5) == 8 and theta_coeff(2) == 4
assert all(theta_coeff(p * p) == 4 for p in inert1)  # (+-p,0),(0,+-p)
# IF each lift adds >= e (external), m lifts add >= m*e exactly.
assert all(sum([e] * m) == m * e for e in range(1, 6) for m in range(1, 21))
q1 = 1 - 1 / (0.5 + 1j * g1)  # role lane: q^k steps, |q| = 1 on lock
assert abs(abs(q1) - 1) < 1e-12
print("T4 shell r(3),r(5),r(2) =",
      [theta_coeff(N) for N in (3, 5, 2)],
      "r(p^2)=4 inert; m*e accumulation; |q| =", round(abs(q1), 12))
# === END STEP ===

# === STEP T5 ===
# Divisibility (exact size law; lane role, CM gain external):
# D | m, m != 0 => |m| >= D, so |m| < D => m = 0. Example D = 441.
from math import log as _log
D5 = 3 ** 2 * 7 ** 2; assert D5 == 441
assert [m for m in range(-440, 441) if m % D5 == 0] == [0]
assert abs(_log(D5) - (2 * _log(3) + 2 * _log(7))) < 1e-12
def vp(m, p):
    e = 0
    while m and m % p == 0: m //= p; e += 1
    return e
assert vp(3 ** 5 * 7, 3) == 5
print("T5 D=441; (-441,441) divisible only 0; logD=2log3+2log7;",
      "v3(3^5*7) =", vp(3 ** 5 * 7, 3))
# === END STEP ===

# === STEP T6 ===
# Gaussian norm (exact norm; x-lane role, leading scale external):
def N(u, v): return u*u + v*v
assert (N(2,1),N(2,-1),N(5,0),N(3,0),N(6,3))==(5,5,25,9,45) and all(
    N(u*s-v*t,u*t+v*s)==N(u,v)*N(s,t) for u,v,s,t in [(2,1,2,-1),(3,0,2,1),(-4,3,5,-2)])
assert all(N(3*s,3*t)>=9 and N(3*s,3*t)%9==0 for s in range(-9,10)
           for t in range(-9,10) if s or t)  # inert 3: N >= 3^2
assert all(abs(abs(point(a,b1))**2-math.exp(-3*math.pi*b1/2))<1e-9 for a in (0,.3,a1))
print("T6 N 5,5,25,9,45; inert 3 => N>=9; radius^2",round(math.exp(-3*math.pi*b1/2),6))
# === END STEP ===

# === STEP T7 ===
# Chowla-Selberg period (role): a fixed centre scale carried through a
# comparison cancels in ratios; the period value itself is external.
C, A, B = 2.718281828, 6.0, 4.0
assert abs((C * A) / (C * B) - A / B) < 1e-12
print("T7 (C*A)/(C*B) =", (C * A) / (C * B), " = A/B, scale carried, not spent")
# === END STEP ===

# === STEP T8 ===
# Seesaw (role): the flip beta <-> 1-beta exchanges the lock's two sides.
for beta in (0.4, 0.5, 0.6):
    print("T8 beta =", beta, " flip =", round(1 - beta, 6),
          " defect flips sign:", round((1 - beta) - 0.5, 6))
# === END STEP ===

# === STEP T9 ===
# Theorem A, short vectors (role): radius control by halving steps,
# beta(x + Delta, y) = beta(x, y)/2 with Delta = 4 ln 2/(3 pi) (Sec. 27.2).
Delta = 4 * math.log(2) / (3 * math.pi)
for y in (0.0, 0.3, a1):
    assert abs(beta_gamma(b1 + Delta, y)[0]
               - beta_gamma(b1, y)[0] / 2) < 1e-12
print("T9 Delta =", round(Delta, 6), " beta halves each Delta step in x")
# === END STEP ===

# === STEP T10 ===
# Theorem B, Gram volume (role representation; det >= 0 exact for the
# vectors built here): power vectors of Sec. 28.5, N = 3, K = 50.
qs = [1 - 1 / (0.5 + 1j * g) for g in roots[:3]]
K = 50
Gram = [[sum((qs[i].conjugate() * qs[j]) ** k for k in range(1, K + 1))
         for j in range(3)] for i in range(3)]
det = (Gram[0][0] * (Gram[1][1] * Gram[2][2] - Gram[1][2] * Gram[2][1])
       - Gram[0][1] * (Gram[1][0] * Gram[2][2] - Gram[1][2] * Gram[2][0])
       + Gram[0][2] * (Gram[1][0] * Gram[2][1] - Gram[1][1] * Gram[2][0]))
assert det.real >= 0 and det.real <= K ** 3     # Hadamard cap (Sec. 28.6)
print("T10 det Gram =", round(det.real, 3), " cap K^3 =", K ** 3)
# === END STEP ===

# === STEP T11 ===
# Theorem C, product formula (role; external bound): shape only --
# a nonzero integer determinant is at least 1 in size, never collapses.
def det2(m):
    return m[0][0] * m[1][1] - m[0][1] * m[1][0]
for m in ([[2, 1], [1, 1]], [[2, 0], [0, 3]], [[1, 2], [3, 4]]):
    d = det2(m)
    assert d == 0 or abs(d) >= 1
    print("T11 det", m, "=", d)
# === END STEP ===

# === STEP T12 ===
# Zero-density / twists (role; choice of d external): the finite-height
# analogue is a clean box -- no found zero inside the chosen interval.
box = [g for g in roots if 22.0 < g < 24.0]
assert box == []
print("T12 zeros in clean box (22, 24):", box,
      " neighbours:", round(roots[1], 3), round(roots[2], 3))
# === END STEP ===

# === STEP T13 ===
# Euler systems / Hecke values (role; prime-side input external):
# in pipeline words the prime wave's loudness is set by b_n (Sec. 21).
for n, g in enumerate(roots[:3], 1):
    a_n, b_n = address(0.5, g)
    amp = 2 * math.sqrt(100) * math.exp(3 * math.pi * b_n / 4)
    print("T13 wave", n, "b_n =", round(b_n, 6),
          " amplitude at x=100:", round(amp, 6))
# === END STEP ===

# === STEP T14 ===
# Main term h cancels (exact shape, role lane): a common enormous
# factor disappears from the ratio, as x and theta do (Sec. 25).
h = 1e200
assert abs((h * 6.0) / (h * 4.0) - 1.5) < 1e-12
print("T14 (h*6)/(h*4) =", (h * 6.0) / (h * 4.0), " for h = 1e200")
# === END STEP ===

# === STEP T15 ===
# Gap/ratio squeeze (exact shape, external jaws): exp(-D*dsq) >= 1
# with D > 0 forces dsq <= 0; any dsq > 0 makes the ratio < 1.
D = 3.0
for dsq in (-0.01, 0.0, 0.01):
    print("T15 dsq =", dsq, " exp(-D*dsq) =", round(math.exp(-D * dsq), 6))
assert math.exp(-D * 0.01) < 1 <= math.exp(-D * -0.01)
# === END STEP ===

# === STEP T16 ===
# Mirror flip (exact): on the lock the defect delta = beta - 1/2 is 0,
# so the mirror arrow (Sec. 27.3) has zero length there.
beta_lock, gamma_lock = beta_gamma(b1, a1)
assert abs(beta_lock - 0.5) < 1e-12
print("T16 delta on lock =", beta_lock - 0.5,
      " gamma =", round(gamma_lock, 9))
# === END STEP ===

# === STEP T17 ===
# Lock and selection (exact, this paper's pipeline): the whole chain
# delta = 0 -> lock -> a_n -> gamma_n, checked on the first three zeros.
for n, g in enumerate(roots[:3], 1):
    a_n, b_n = address(0.5, g)
    beta_n, gamma_n = beta_gamma(b_n, a_n)
    assert abs(beta_n - 0.5) < 1e-12
    assert abs(0.5 * math.tan(3 * math.pi * a_n / 4) - g) < 1e-9
    print("T17 zero", n, "a_n =", round(a_n, 9), " b_n =", round(b_n, 9),
          " gamma_n =", round(gamma_n, 9))
print("All steps checked.")
# === END STEP ===
