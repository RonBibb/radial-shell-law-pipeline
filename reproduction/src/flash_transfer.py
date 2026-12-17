"""Normalized direct Schwarzschild flash delay and its convergent power series."""

from fractions import Fraction
from math import comb
from flint import arb, arb_series


def delay_direct(y, compactness, panels=24):
    """T/R by angular-null quadrature. y=(1-cos(theta))/(1-2M/R)."""
    s = 2 * y - (1 - compactness) * y * y

    def integrand(x):
        cosine = (1 - s * x * x * (1 - compactness * x)).sqrt()
        return s / (cosine * (1 + cosine))

    width = arb(1) / panels
    shift = (arb(3) / 20).sqrt() * width
    result = arb(0)
    for j in range(panels):
        x = (j + arb(1) / 2) * width
        val = (
            width
            * (5 * integrand(x - shift) + 8 * integrand(x) + 5 * integrand(x + shift))
            / 18
        )
        jet = arb_series([x + arb(0, (width / 2).upper()), 1], prec=7)
        remainder = (width**7 * abs(integrand(jet)[6]) / 2800).upper()
        result += val + arb(0, remainder)
    return result


def coefficients(order):
    """Exact power coefficients of W(y;u)=T/R, each a rational polynomial in u."""
    data = [[Fraction(0)] * (n + 1) for n in range(order + 1)]
    for k in range(1, order + 1):
        ck = Fraction(comb(2 * k, k), 4**k)
        # Integral of x^(2k-2)*(1-u*x)^(k-1) on [0,1].
        integ = [Fraction(comb(k - 1, j) * (-1) ** j, 2 * k - 1 + j) for j in range(k)]
        for a in range(min(k, order - k) + 1):
            n = k + a
            pref = ck * comb(k, a) * 2 ** (k - a)
            for t in range(a + 1):
                v = pref * comb(a, t) * (-1) ** (a + t)
                for j, ratio in enumerate(integ):
                    data[n][t + j] += v * ratio
    return [[arb(a.numerator) / a.denominator for a in row] for row in data]


def evaluate(poly, x):
    val = arb(0)
    for a in reversed(poly):
        val = val * x + a
    return val


def derivative(poly):
    return [i * v for i, v in enumerate(poly)][1:]
