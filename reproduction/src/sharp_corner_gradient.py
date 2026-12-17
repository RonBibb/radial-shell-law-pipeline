"""Certify the minimizing raw corner of a three-pair shell clock guard.

Usage: python sharp_corner_gradient.py RAW.json soft|stiff ERROR MASS_LO MASS_HI

MASS_LO and MASS_HI must contain the corresponding physically attained root.
The twelve raw signs printed here must match the endpoint existence certificate.
The two calculations are independent. Requires python-flint; no local imports.
"""
import argparse
import json
from dataclasses import dataclass
from pathlib import Path

from flint import arb as Ball, arb_series as Series, ctx


def symmetric(radius):
    return Ball(0, abs(radius).upper())


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def optical_kernel(h, p, q):
    return h * (q - p) / ((h - q) * (h - p)) + (q * (h - p) / (p * (h - q))).log()


def observations(raw):
    result = []
    for j in range(3):
        ti, fi, to, fo = raw[4*j:4*j + 4]
        result.append((-(ti + to)/2, (to - ti)/2, fi*fo, (fi + fo)/2))
    return result


def carrier_and_mass(raw, carrier_bracket):
    marked = observations(raw)
    x = [row[0] for row in marked]
    p = [row[2] for row in marked]
    require(0 < p[0] < p[1] < p[2] and x[0] < x[1] < x[2], "unordered optical record")
    ratio = (x[2] - x[1])/(x[1] - x[0])

    # K(h,q,s)/K(h,p,q) strictly decreases with h. It increases in
    # p,s and decreases in q. Each endpoint below is directed outward.
    def shape_bound(carrier, lower):
        h = carrier**2
        a, b, c = ((p[0].lower(), p[1].upper(), p[2].lower()) if lower
                   else (p[0].upper(), p[1].lower(), p[2].upper()))
        return optical_kernel(h, b, c)/optical_kernel(h, a, b)

    left, right = carrier_bracket
    require(left > 0 and right > left and left**2 > p[2] and
            shape_bound(left, True) > ratio and shape_bound(right, False) < ratio,
            "carrier bracket fails to enclose every optical solution")
    ends = []
    for lower in (True, False):
        a, b = left, right
        for _ in range(92):
            c = (a + b)/2
            estimate = shape_bound(c, lower)
            move_lower_endpoint = (estimate > ratio) if lower else not (estimate < ratio)
            if move_lower_endpoint:
                a = c
            else:
                b = c
        ends.append(a if lower else b)
    carrier = ends[0].union(ends[1])
    mass = (x[2] - x[0])/(2*optical_kernel(carrier**2, p[0], p[2]))
    return carrier, mass


def optical_constraint(carrier, raw):
    a, b, c = observations(raw)
    h = carrier**2
    return optical_kernel(h, b[2], c[2])*(b[0] - a[0]) - optical_kernel(h, a[2], b[2])*(c[0] - b[0])


def clock_parameters(carrier, raw, flank):
    marked = observations(raw)
    outer, inner = marked[flank], marked[flank - 1]
    return ([carrier, marked[2][0] - marked[0][0],
             *[row[2] for row in marked], outer[3], inner[3]],
            outer[1] - inner[1])


@dataclass
class Dual:
    value: object
    slope: object = 0

    def __add__(self, other):
        other = dual(other)
        return Dual(self.value + other.value, self.slope + other.slope)

    __radd__ = __add__

    def __neg__(self):
        return Dual(-self.value, -self.slope)

    def __sub__(self, other):
        return self + (-dual(other))

    def __rsub__(self, other):
        return dual(other) + (-self)

    def __mul__(self, other):
        other = dual(other)
        return Dual(self.value*other.value, self.slope*other.value + self.value*other.slope)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = dual(other)
        value = self.value/other.value
        return Dual(value, (self.slope - value*other.slope)/other.value)

    def __rtruediv__(self, other):
        return dual(other)/self

    def __pow__(self, n):
        if n == 0:
            return Dual(1)
        return Dual(self.value**n, n*self.value**(n - 1)*self.slope)

    def sqrt(self):
        value = self.value.sqrt()
        return Dual(value, self.slope/(2*value))

    def log(self):
        return Dual(self.value.log(), self.slope/self.value)


def dual(x):
    return x if isinstance(x, Dual) else Dual(x)


def flight_fields(t, flank, trial_mass, carrier, xspan, p0, p1, p2, sum_outer, sum_inner):
    mass = xspan/(2*optical_kernel(carrier**2, p0, p2))
    gap_ratio = 1 - trial_mass/mass
    p_outer, p_inner = (p1, p0) if flank == 1 else (p2, p1)
    a, b = 1 - p_outer/carrier**2, 1 - p_inner/carrier**2
    dx = (p_outer - p_inner)/carrier**2
    x = a + t*dx
    f = 1 - x

    # x=2M/R increases inwards. The positive normalized shell density
    # y=x^2/(B+sqrt(B^2+q*x)), q=(M-m)/M, obeys the same chord law as sigma.
    bo, bi = sum_outer/carrier, sum_inner/carrier
    ya = a**2/(bo + (bo**2 + gap_ratio*a).sqrt())
    yb = b**2/(bi + (bi**2 + gap_ratio*b).sqrt())
    power = 2*flank
    numerator = sum(x**j * a**(power-1-j) for j in range(power))
    denominator = sum(b**j * a**(power-1-j) for j in range(power))
    y = ya + t*numerator/denominator*(yb - ya)
    boost = x**2/(2*y) - gap_ratio*y/(2*x)
    kinetic = boost**2 - f
    return mass, dx, x, f, y, boost, kinetic, yb - ya


def check_traversal(raw, flank, m, carrier_bracket, panels):
    carrier, mass = carrier_and_mass(raw, carrier_bracket)
    require(0 < m < mass, "test mass outside ordinary mass range")
    pars, _ = clock_parameters(carrier, raw, flank)
    # In particular these tests cover every raw v, not just the optimizing corner.
    minima = [None]*6
    for j in range(panels):
        t = (Ball(j)/panels).union(Ball(j+1)/panels)
        _, dx, x, f, y, boost, kinetic, gain = flight_fields(t, flank, m, *pars)
        require(dx > 0 and x > 0, "invalid radius ordering")
        for i, val in enumerate((f, y, boost, kinetic, gain, x)):
            require(val > 0, f"unverified physical test-chord margin (field {i}, panel {j})")
            bound = val.lower()
            minima[i] = bound if minima[i] is None or bound < minima[i] else minima[i]
    print("whole-box traversal lower bounds f,y,B,Q,delta_y,x:",
          *[v.str(9) for v in minima], flush=True)


def gauss_integral(fn, panels):
    """Three-node Gauss-Legendre; the sixth Taylor coefficient is f^(6)/6!."""
    width = Ball(1)/panels
    shift = (Ball(3)/20).sqrt()*width
    total = Ball(0)
    for j in range(panels):
        mid = (j + Ball(1)/2)*width
        val = width*(5*fn(mid-shift) + 8*fn(mid) + 5*fn(mid+shift))/18
        coordinate = Series([mid + symmetric(width/2), 1], prec=7)
        err = width**7 * abs(fn(coordinate)[6])/2800
        require(val.is_finite() and err.is_finite(), "unresolved quadrature")
        total += val + symmetric(err)
    return total


def coefficient1(x):
    return x[1] if isinstance(x, Series) else Ball(0)


def raw_gradient(raw, flank, m, carrier_bracket, panels):
    carrier, _ = carrier_and_mass(raw, carrier_bracket)
    denominator = optical_constraint(Series([carrier, 1], prec=2), raw)[1]
    require(abs(denominator) > 0, "optical implicit derivative contains zero")
    pars, _ = clock_parameters(carrier, raw, flank)
    partial = []
    for j in range(len(pars)):
        seeded = [Dual(v, int(i == j)) for i, v in enumerate(pars)]

        def partial_integrand(t):
            mass, dx, x, f, _, boost, kinetic, _ = flight_fields(Dual(t), flank, m, *seeded)
            derivative = (2*mass*dx*boost/(x**2*f*kinetic.sqrt())).slope
            if isinstance(t, Series) and not isinstance(derivative, Series):
                return Series([derivative], prec=t.prec)
            return derivative

        partial.append(gauss_integral(partial_integrand, panels))
    gradients = []
    for i in range(12):
        seeded = list(raw)
        seeded[i] = Series([raw[i], 1], prec=2)
        carrier_derivative = -coefficient1(optical_constraint(carrier, seeded))/denominator
        parts, observed = clock_parameters(Series([carrier, carrier_derivative], prec=2), seeded, flank)
        derivative = coefficient1(observed) - sum(d*coefficient1(p) for d, p in zip(partial, parts))
        gradients.append(derivative if flank == 1 else -derivative)
    return gradients


def certify(file, flank, error, lo, hi, carrier_bracket, panels):
    raw = json.loads(file.read_text())
    unit = raw["unit"]
    require(isinstance(unit, int) and unit > 0 and len(raw["tags"]) == 3, "invalid raw data unit or size")
    centers = []
    for tag in raw["tags"]:
        require(len(tag["pair"]) == 2, "each tag must contain two readings")
        for pair in tag["pair"]:
            require(len(pair) == 2 and all(isinstance(n, int) for n in pair), "invalid scaled reading")
            centers.extend(Ball(n)/unit for n in pair)
    require(error > 0 and (lo < hi or lo == hi) and panels > 0, "invalid certification arguments")
    m = lo.union(hi)
    box = [x + symmetric(error) for x in centers]
    for i in range(3):
        ti, fi, to, fo = box[4*i:4*i + 4]
        require(ti < to and 0 < fi < fo, "pair ordering or frequency positivity fails")
    check_traversal(box, flank, m, carrier_bracket, 2*panels)
    chosen = [None]*12
    while None in chosen:
        gradients = raw_gradient(box, flank, m, carrier_bracket, panels)
        fixed = []
        for j, g in enumerate(gradients):
            if chosen[j] is not None or not (g > 0 or g < 0):
                continue
            sign = -1 if g > 0 else 1
            fixed.append((j, sign, abs(g).lower()))
        require(bool(fixed), "unresolved signs; use more panels or subdivide")
        print("fixed raw coordinates (index, sign, lower absolute partial):",
              [(j, sign, v.str(8)) for j, sign, v in fixed], flush=True)
        for j, sign, _ in fixed:
            box[j] = centers[j] + sign*error
            chosen[j] = sign
    return chosen


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("flank", choices=["soft", "stiff"])
    parser.add_argument("error")
    parser.add_argument("mass_lower")
    parser.add_argument("mass_upper")
    parser.add_argument("--panels", type=int, default=160)
    parser.add_argument("--carrier-bracket", nargs=2, default=["1.2", "1.55"])
    args = parser.parse_args()
    ctx.prec = 256
    ctx.cap = 8
    corner = certify(args.raw, 1 if args.flank == "soft" else 2,
                     Ball(args.error), Ball(args.mass_lower), Ball(args.mass_upper),
                     [Ball(x) for x in args.carrier_bracket], args.panels)
    print("unique minimizing raw corner:", json.dumps(corner))


if __name__ == "__main__":
    main()
