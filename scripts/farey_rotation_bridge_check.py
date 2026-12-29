"""Bridge check: Farey gap polynomial P_N and rotation to a real form.

For z = exp(i*theta) and d = deg P_N (odd), the palindromic coefficients give

    exp(-i*d*theta/2) * P_N(exp(i*theta))
        = sum_{j=0}^{(d-1)/2} 2*a_j*cos((d/2 - j)*theta),

which is real.  The multiplier has modulus 1, so |P_N(z)| is preserved and
P_N(z) = 0 exactly when the real cosine sum is 0.  This is the same
unit-modulus rotation idea as multiplying by -i in "When x Disappears",
except here the rotation angle d*theta/2 depends on theta.

Stdlib only.  Verified numerically for N = 2..30 at many angles; the
identity itself is proved by pairing palindromic terms a_j = a_{d-j}.
"""

import cmath
import math
from fractions import Fraction


def farey_gaps(n):
    fractions = sorted(
        {
            Fraction(a, b)
            for b in range(1, n + 1)
            for a in range(b + 1)
            if math.gcd(a, b) == 1
        }
    )
    return [fractions[i + 1] - fractions[i] for i in range(len(fractions) - 1)]


def main():
    worst = 0.0
    for n in range(2, 31):
        gaps = farey_gaps(n)
        d = len(gaps) - 1
        assert d % 2 == 1, (n, d)
        assert gaps == gaps[::-1], n  # palindromic
        assert sum(gaps) == 1, n
        for k in range(73):
            theta = 2 * math.pi * k / 73 + 0.123
            z = cmath.exp(1j * theta)
            p = sum(float(gaps[j]) * z**j for j in range(len(gaps)))
            rotated = cmath.exp(-1j * d * theta / 2) * p
            cosine_sum = sum(
                2 * float(gaps[j]) * math.cos((d / 2 - j) * theta)
                for j in range((d + 1) // 2)
            )
            worst = max(
                worst,
                abs(rotated.imag),
                abs(rotated.real - cosine_sum),
                abs(abs(p) - abs(cosine_sum)),
            )
    # P_5 explicit real form:
    # (2/5)cos(9t/2) + (1/10)cos(7t/2) + (1/6)cos(5t/2)
    #     + (2/15)cos(3t/2) + (1/5)cos(t/2)
    gaps5 = farey_gaps(5)
    assert gaps5 == [
        Fraction(1, 5), Fraction(1, 20), Fraction(1, 12), Fraction(1, 15),
        Fraction(1, 10), Fraction(1, 10), Fraction(1, 15), Fraction(1, 12),
        Fraction(1, 20), Fraction(1, 5),
    ]
    print("N=2..30: palindromic, odd degree, rotated form real, |P| preserved")
    print(f"worst numerical error: {worst:.2e}")
    print("P5 gaps:", [str(g) for g in gaps5])
    assert worst < 1e-12
    print("all checks passed")


if __name__ == "__main__":
    main()
