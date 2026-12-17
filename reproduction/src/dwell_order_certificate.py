"""Check the two sharp rates of fixed-endpoint slowdown in the ordinary radial shell.

Run locally: python src/dwell_order_certificate.py
The number eta is the minimum normalized density shortfall divided by the
common positive endpoint shortfall in BOTH constructions. All values use Arb.
"""

import argparse
import json
from pathlib import Path
from flint import arb as A, arb_series as S, ctx
from sharp_corner_shells import adaptive

ctx.prec = 300
ctx.cap = 10
u = A(".2")
M = u / 2
d = A(".0001")
a = A(1)
b = A(2)


def C(n):
    return u * n / (1 + (1 - u * n.sqrt()).sqrt())


def limits():
    ua = C(S([a, 1], prec=2))[1]
    vb = C(S([b, 1], prec=2))[1]
    inc = C(b) - C(a)
    k = ((2 * inc - b * vb + a * ua) / (b / vb - a / ua)).sqrt()
    L = a * k / ua
    U = b * k / vb
    yl = C(a) - d + ua * (L * L - a * a) / (2 * a)
    yu = yl + k * (U - L)

    def upper(n, i):
        return [
            lambda: C(a) - d + ua * (n * n - a * a) / (2 * a),
            lambda: yl + k * (n - L),
            lambda: yu + vb * (n * n - U * U) / (2 * b),
        ][i]()

    assert a < L < U < b and C(S([L, 1], prec=2))[1] < k < C(S([U, 1], prec=2))[1]
    lower, upper_n = L, U
    for _ in range(16):
        midpoint = (lower + upper_n) / 2
        residual = C(S([midpoint, 1], prec=2))[1] - k
        if residual > 0:
            upper_n = midpoint
        elif residual < 0:
            lower = midpoint
        else:
            break
    rt = lower.union(upper_n)
    for j in range(10):
        mid = rt.mid()
        der = 2 * C(S([rt, 1], prec=3))[2]
        assert der > 0
        rt = rt.intersection(mid - (C(S([mid, 1], prec=2))[1] - k) / der)
    for i in range(512):
        x = (a + A(i) / 512).union(a + A(i + 1) / 512)
        A0 = C(S([x, 1], prec=3))
        assert A0[1] > 0 and 0 < x * 2 * A0[2] < A0[1]
    G = upper(rt, 1) - C(rt) + d
    th = d / G
    assert 0 < th < 1 and L < rt < U and G > 0
    return upper, L, U, k, rt, G, th


upper, L, U, k, rt, G, th = limits()
s0 = rt.sqrt()
v0 = (1 - u * s0).sqrt()


def curvature(n):
    s = n.sqrt()
    v = (1 - u * s).sqrt()
    ss = v + v0
    return (u / ss + s0 * u**2 / (2 * v0 * ss**2) - k) / (s + s0) ** 2


cu = curvature(rt)
CQ = (2 * v0) * (M * rt / C(rt) ** 2 + 1 / (2 * s0))
Ctau = 1 / (2 * rt ** A("1.5") * (CQ * th * cu).sqrt())
Cobs = Ctau / v0


def isolated_crossing(eta, proper, tol):
    e = th * eta
    theta = th - e
    assert theta > 0

    def part(n, deficit):
        s = n.sqrt()
        f = 1 - u * s
        v = f.sqrt()
        rho = C(n) - deficit
        B = M * n / rho - rho / (2 * s)
        fac = (M * n / (rho * C(n)) + 1 / (2 * s)) * (B + v)
        num = A(1) if proper else B / f
        return num / (2 * s**3 * fac.sqrt())

    def side(n, i):
        deficit = d - theta * (upper(n, i) - C(n) + d)
        return part(n, deficit) / deficit.sqrt()

    vals = []
    count = 0
    for lo, hi, i in [(a, L, 0), (U, b, 2)]:
        v, nodes = adaptive(lambda n: side(n, i), lo, hi, tol)
        assert v is not None
        vals.append(v)
        count += nodes
    for edge, sgn in [(L, -1), (U, 1)]:
        maximum = (abs(edge - rt) / e.sqrt()).asinh()

        def transformed(t):
            pos = t.exp()
            neg = (-t).exp()
            sh = (pos - neg) / 2
            ch = (pos + neg) / 2
            n = rt + sgn * e.sqrt() * sh
            scaled = G + theta * curvature(n) * sh**2
            return part(n, e * scaled) * ch / scaled.sqrt()

        v, nodes = adaptive(transformed, A(0), maximum, tol)
        assert v is not None
        vals.append(v)
        count += nodes
    return sum(vals), count


plateau_left = A("1.4")
plateau_right = A("1.6")


def causal_domain():
    eta = A(0).union(A(1))
    least = [None] * 4
    for lo, hi, i in [
        (a, plateau_left, 0),
        (plateau_left, plateau_right, 1),
        (plateau_right, b, 2),
    ]:
        for j in range(256):
            xa = lo + (hi - lo) * j / 256
            xb = lo + (hi - lo) * (j + 1) / 256
            x = xa.union(xb)
            n = S([x, 1], prec=3)
            if i == 1:
                w = S([1], prec=3)
            else:
                v = (
                    (plateau_left - n) / (plateau_left - a)
                    if i == 0
                    else (n - plateau_right) / (b - plateau_right)
                )
                w = 1 - v**2 * (3 - 2 * v)
            rho = C(n) - d + d * (1 - eta) * w
            checks = [rho[0], rho[1], 2 * x * rho[2], rho[1] - 2 * x * rho[2]]
            assert all(q > 0 for q in checks)
            assert x * rho[1] - rho[0] > 0
            for k, q in enumerate(checks):
                least[k] = q.lower() if least[k] is None else min(least[k], q.lower())
    return least


def clock_factor(n, shortfall, proper):
    s = n.sqrt()
    f = 1 - u * s
    v = f.sqrt()
    rho = C(n) - shortfall
    boost = M * n / rho - rho / (2 * s)
    fac = (M * n / (rho * C(n)) + 1 / (2 * s)) * (boost + v)
    return (1 if proper else boost / f) / (2 * s**3 * fac.sqrt())


def coeff(proper):
    val, _ = adaptive(
        lambda n: clock_factor(n, A(0), proper) / d.sqrt(),
        plateau_left,
        plateau_right,
        A("1e-13"),
    )
    assert val is not None
    return val


def scaled(eta, proper):
    val, panels = adaptive(
        lambda n: clock_factor(n, d * eta, proper) / d.sqrt(),
        plateau_left,
        plateau_right,
        A("1e-10"),
    )
    assert val is not None
    top = (1 / eta.sqrt()).asinh()
    for bound, sgn, width in [
        (plateau_left, -1, plateau_left - a),
        (plateau_right, 1, b - plateau_right),
    ]:

        def rate(t):
            pos = t.exp()
            neg = (-t).exp()
            sh = (pos - neg) / 2
            ch = (pos + neg) / 2
            v = eta.sqrt() * sh
            n = bound + sgn * width * v
            sc = d * (1 + (1 - eta) * (3 - 2 * v) * sh**2)
            return (
                eta.sqrt() * width * clock_factor(n, eta * sc, proper) * ch / sc.sqrt()
            )

        z, N = adaptive(rate, A(0), top, A("5e-10"))
        assert z is not None
        val += z
        panels += N
    return val, panels


def hidden_slowdown(file):
    """Check a direct, dimensionless clock/Doppler inequality on two matched pairs."""
    data = json.loads(file.read_text())
    tolerance = A("1.0002e-8")
    uncertainty = A(0, tolerance.upper())
    rows = []
    for pair in data["tags"][:2]:
        ti, fi, to, fo = [
            A(v) / data["unit"] + uncertainty for leg in pair["pair"] for v in leg
        ]
        assert to > ti and fo > fi > 0
        rows.append(((ti + to) / 2, (to - ti) / 2, (fo - fi) / (fo + fi)))
    assert len(rows) == 2
    inner, outer = rows
    span = inner[0] - outer[0]
    flight = outer[1] - inner[1]
    observed = span / flight
    assert span > 0 and flight > 0 and 0 < observed < 1
    margin = min(inner[2].lower(), outer[2].lower()) - observed.upper()
    assert margin > A(".000709")
    print("first two pairs at per-coordinate error 1.0002e-8")
    print(
        "timing speed, inner and outer Doppler speeds",
        observed.str(10),
        inner[2].str(10),
        outer[2].str(10),
    )
    print("interior speed below both endpoints by more than 0.000709")
    # Separate test: the supplied times/frequencies are reported finite-angle
    # centroids of isolated events. Each radial time is in [report-e-delay,
    # report+e]. The spectral bias acts inward on both Doppler contrasts.
    rmin, impact = A(".70"), A(".018")
    cosine = (1 - (impact / rmin) ** 2).sqrt()
    delay = impact**2 / (rmin * cosine * (1 + cosine))
    instrument = A("1e-5")
    i, o = [
        [A(v) / data["unit"] for leg in t["pair"] for v in leg]
        for t in data["tags"][:2]
    ]
    inward_max = i[0] - o[0] + delay + 2 * instrument
    outward_min = o[2] - i[2] - delay - 2 * instrument
    assert inward_max > 0 and outward_min > 0
    mean_upper = (inward_max - outward_min) / (inward_max + outward_min)
    lower = []
    for _, fminus, _, fplus in (i, o):
        assert fplus - instrument > 0 and fminus + instrument > 0
        lower.append((fplus - fminus - 2 * instrument) / (fplus + fminus))
    assert all(x - mean_upper > A(".0001022") for x in lower)
    print("finite-angle reported-packet test, delay ceiling", delay.str(12))
    print(
        "mean upper, endpoint lower bounds",
        mean_upper.str(12),
        *[v.str(12) for v in lower],
    )
    print("interior deficit exceeds 0.0001022 at the specified impact cap and errors")


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--powers", nargs="+", type=int, default=[12, 13, 24, 25, 48, 49]
    )
    parser.add_argument(
        "--raw",
        type=Path,
        default=Path(__file__).resolve().parents[1]
        / "data"
        / "three-pair-optical.json",
    )
    args = parser.parse_args()
    hidden_slowdown(args.raw)
    assert all(1 <= j <= 128 for j in args.powers)
    assert 0 < cu and A("4.65458") < Cobs < A("4.65460")
    for q in causal_domain():
        assert q > 0
    plateau_o, plateau_p = coeff(False), coeff(True)
    assert A("1.90622") < plateau_o < A("1.90623")
    print("n at isolated contact", rt.str(13), "critical interpolation", th.str(13))
    print("isolated coefficient, distant and proper", Cobs.str(13), Ctau.str(13))
    print("limiting added distant time per halving", (Cobs * A(2).log()).str(13))
    print(
        "plateau coefficient, distant and proper", plateau_o.str(13), plateau_p.str(13)
    )
    prev = None
    for j in args.powers:
        eta = A(2) ** (-j)
        ti, _ = isolated_crossing(eta, False, A("5e-9"))
        sp, _ = scaled(eta, False)
        print(
            "eta=2^(-%d)" % j,
            "isolated T",
            ti.str(13),
            "plateau sqrt(eta)*T",
            sp.str(13),
            flush=True,
        )
        if prev and j == prev[0] + 1:
            addition = ti - prev[1]
            multiplier = A(2).sqrt() * sp / prev[2]
            print(
                "  added isolated time",
                addition.str(11),
                "plateau time ratio",
                multiplier.str(11),
            )
            if j >= 40:
                assert abs(addition - Cobs * A(2).log()) < A("0.00002")
                assert abs(multiplier - A(2).sqrt()) < A("0.00003")
        prev = (j, ti, sp)
    print(
        "PASS both families preserve endpoint states and causal bounds with the stated common shortfall."
    )


if __name__ == "__main__":
    main()
