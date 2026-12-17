"""Verify physical shells at the extreme raw readings of the three-pair record.

Usage: python sharp_corner_shells.py THREE_PAIR_DATA.json sharp_centers.json
The root centers are proposals. Only the directed root and flight checks below
establish existence. Dependencies: Python 3.10+ and python-flint.
"""

import argparse
import json
from fractions import Fraction
from pathlib import Path
from flint import arb as A, arb_mat, arb_series as S, ctx


def adaptive(f, l, r, tol):
    queue = [(l, r, 0)]
    integral = A(0)
    count = 0
    span = r - l
    while queue:
        lo, hi, depth = queue.pop()
        w = hi - lo
        mid = (lo + hi) / 2
        try:
            c = f(S([mid, 1], prec=7))
            error = f(S([lo.union(hi), 1], prec=9))[8] * (w / 2) ** 8 / 9
            extension = w * (
                c[0] + sum(c[j] * (w / 2) ** j / (j + 1) for j in (2, 4, 6)) + error
            )
            if extension.is_finite() and extension.rad() < tol * w / span:
                integral += extension
                count += 1
                continue
        except (ZeroDivisionError, ValueError):
            pass
        if depth >= 32 or count > 300000:
            return None, count
        queue.extend([(lo, mid, depth + 1), (mid, hi, depth + 1)])
    return integral, count


def gl(fn, left, right, panels):
    if left == right:
        return A(0)
    w = (right - left) / panels
    total = A(0)
    radius = (A(3) / 20).sqrt()
    for i in range(panels):
        mid = left + (i + A(1) / 2) * w
        val = (
            w * (5 * fn(mid - w * radius) + 8 * fn(mid) + 5 * fn(mid + w * radius)) / 18
        )
        deriv = fn(S([mid + A(0, (w / 2).upper()), 1], prec=7))[6]
        err = (w**7 * abs(deriv) / 2800).upper()
        assert val.is_finite() and err.is_finite()
        total += val + A(0, err)
    return total


def fields_for(params):
    m, M, H, r1, r2, r3, z, w, d, h, off, si, so = params
    gap = M - m
    soft_mid = A(".86")
    hard_mid = A(".93")
    bounds = [
        w,
        soft_mid - si / 2,
        soft_mid + si / 2,
        z,
        hard_mid - so / 2,
        hard_mid + so / 2,
    ]
    cps = [1, 0, 1, 0, 1, 0, 1]

    def coeff(r, rho, enth, c):
        return rho - enth / (1 + c), enth * r ** (2 * (1 + c)) / (1 + c), 2 * c

    def state(r, parts):
        a, b, j = parts
        sh = b / r ** (j + 2)
        return a + sh, (1 + j // 2) * sh

    co = [None] * 7
    co[3] = coeff(z, d, h, 0)
    co[4] = coeff(z, d, h, 1)
    for k in (2, 1, 0):
        co[k] = coeff(bounds[k], *state(bounds[k], co[k + 1]), cps[k])
    for k in (5, 6):
        co[k] = coeff(bounds[k - 1], *state(bounds[k - 1], co[k - 1]), cps[k])

    def fields(r, k):
        a, b, j = co[k]
        E = a * r * r + b / r**j
        f = 1 - 2 * M / r
        B = gap / E - E / (2 * r)
        return E, f, B

    def q(r):
        E, f, B = fields(r, 0)
        return B * B - f

    return bounds, co, fields, q


def root(p, jet=False):
    vals = [s[0] for s in p] if jet else p
    q = fields_for(vals)[3]
    lo, hi = A(".712"), A(".715")
    assert q(lo) < 0 < q(hi)
    rt = lo.union(hi)
    for _ in range(12):
        qr = q(S([rt, 1], prec=2))[1]
        assert qr > 0
        mid = rt.mid()
        rt = rt.intersection(mid - q(mid) / qr)
    if not jet:
        return rt
    qs = fields_for(p)[3]
    qr = q(S([rt, 1], prec=2))[1]
    dr = -qs(rt)[1] / qr
    d2 = -qs(S([rt, dr], prec=3))[2] / qr
    return S([rt, dr, d2], prec=3)


def roles(p0, p1):
    old, new = ([Fraction(x) for x in p] for p in (p0, p1))

    def edges(p):
        return [
            p[7],
            Fraction(".86") - p[11] / 2,
            Fraction(".86") + p[11] / 2,
            p[6],
            Fraction(".93") - p[12] / 2,
            Fraction(".93") + p[12] / 2,
        ]

    eo, en = edges(old), edges(new)
    assert all(a <= b for e in (eo, en) for a, b in zip(e, e[1:]))
    assert all(min(p[11:]) >= 0 for p in (old, new))
    modes = []
    for j in (3, 4, 5):
        k = 0
        for a, b in zip(eo, en):
            d0, d1 = old[j] - a, new[j] - b
            assert d0 * d1 >= 0
            k += int(d0 + d1 >= 0)
        modes.append(k)
    return modes


def base(x):
    return x[0] if isinstance(x, S) else x


def observables(p, modes, jet):
    m, M, H, ri, rj, rk, z, w, d, h, off, si, so = p
    gap = M - m
    bounds, co, fields, q = fields_for(p)
    rt = root(p, jet)
    assert base(M) > base(m) > 0 and base(H) > 0 and base(h) > 0 and base(d) > 0
    assert (
        base(ri) < base(rj) < base(rk)
        and base(ri) > base(rt) > 2 * base(M)
        and base(w) > base(rt)
    )
    et, ft, bt = fields(rt, 0)

    def first(t):
        r = rt + t * t
        E, f, B = fields(r, 0)
        a, b, _ = co[0]
        ep = (r + rt) * (a - b / (r * rt) ** 2)
        bp = -gap * ep / (et * E) - (rt * ep - et) / (2 * r * rt)
        P = (B + bt) * bp - 2 * M / (rt * r)
        if jet:
            assert base(P) > 0 and base(B) > 0 and base(E) > 0 and base(f) > 0
        return 2 * B / (f * P.sqrt())

    def dt(r, k):
        E, f, B = fields(r, k)
        q = B * B - f
        if jet:
            assert base(q) > 0 and base(B) > 0 and base(f) > 0 and base(E) > 0
        return B / (f * q.sqrt())

    answer = []
    for R, mode in zip((ri, rj, rk), modes):
        length = ((R if mode == 0 else w) - rt).sqrt()
        funs = [lambda u, L=length: L * first(L * u)]
        for k in range(1, mode + 1):
            l = bounds[k - 1]
            r = R if k == mode else bounds[k]
            funs.append(lambda u, k=k, l=l, span=r - l: span * dt(l + span * u, k))
        t2 = A(0)
        t0 = A(0)
        for f in funs:
            if jet:
                for j in range(256):
                    u = (A(j) / 256).union(A(j + 1) / 256)
                    t2 += f(u)[2] / 256
            else:
                value, _ = adaptive(f, A(0), A(1), A("3e-17"))
                assert value is not None
                t0 += value
        E, f, B = fields(R, mode)
        v = (B * B - f).sqrt()
        tort = R + 2 * M * (R / (2 * M) - 1).log()
        for sig in (-1, 1):
            freq = H * (B + sig * v)
            if jet:
                answer.extend(
                    [abs((off - tort)[2] + sig * t2).upper(), abs(freq[2]).upper()]
                )
            else:
                answer.extend([off - tort + sig * t0, freq])
    return answer


SIGNS = [
    [1, -1, 1, -1, -1, 1, -1, 1, -1, -1, -1, -1],
    [-1, -1, -1, -1, 1, 1, 1, 1, -1, -1, 1, -1],
]


class D:
    """One parameter derivative, with ball or univariate-series coefficients."""

    def __init__(self, v, d=0):
        self.v = v
        self.d = d

    def __add__(self, b):
        if isinstance(b, D):
            return D(self.v + b.v, self.d + b.d)
        return D(self.v + b, self.d)

    __radd__ = __add__

    def __neg__(self):
        return D(-self.v, -self.d)

    def __sub__(self, b):
        return self + -b

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, D):
            return D(self.v * b.v, self.v * b.d + self.d * b.v)
        return D(self.v * b, self.d * b)

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, D):
            v = self.v / b.v
            return D(v, (self.d - v * b.d) / b.v)
        return D(self.v / b, self.d / b)

    def __rtruediv__(self, b):
        v = b / self.v
        return D(v, -v * self.d / self.v)

    def __pow__(self, k):
        if k == 0:
            return D(1, 0)
        return D(self.v**k, k * self.v ** (k - 1) * self.d)

    def sqrt(self):
        v = self.v.sqrt()
        return D(v, self.d / (2 * v))

    def log(self):
        return D(self.v.log(), self.d / self.v)


def qroot(p):
    v = [t.v for t in p]
    rt = root(v)
    q = fields_for(v)[-1]
    qr = q(S([rt, 1], prec=2))[1]
    assert qr > 0
    rprime = -fields_for(p)[-1](D(rt, 0)).d / qr
    return D(rt, rprime)


def derivative_column(v, modes, col, N):
    p = [D(x, 1 if i == col else 0) for i, x in enumerate(v)]
    m, M, H, ri, rj, rk, z, w, d, h, off, si, so = p
    gap = M - m
    edges, co, fields, q = fields_for(p)
    rt = qroot(p)
    et, ft, bt = fields(rt, 0)

    def first(t):
        r = rt + t * t
        E, f, B = fields(r, 0)
        a, b, _ = co[0]
        ep = (r + rt) * (a - b / (r * rt) ** 2)
        bp = -gap * ep / (et * E) - (rt * ep - et) / (2 * r * rt)
        qq = (B + bt) * bp - 2 * M / (rt * r)
        return 2 * B / (f * qq.sqrt())

    def dt(r, k):
        E, f, B = fields(r, k)
        return B / (f * (B * B - f).sqrt())

    def integ(fn):
        # The outer derivative is with respect to a shell parameter, the
        # inner series differentiated by Gauss–Legendre is the flight coordinate.
        def slope(u):
            vv = fn(D(u, 0)).d
            if isinstance(u, S) and not isinstance(vv, S):
                return S([vv], prec=u.prec)
            return vv

        return gl(slope, A(0), A(1), N)

    res = []
    for R, k in zip((ri, rj, rk), modes):
        Z = ((R if k == 0 else w) - rt).sqrt()
        T = integ(lambda u: Z * first(u * Z))
        for j in range(1, k + 1):
            l = edges[j - 1]
            r = R if k == j else edges[j]
            span = r - l
            if span.v == 0 and span.d == 0:
                continue
            T += integ(lambda u: span * dt(l + span * u, j))
        E, f, B = fields(R, k)
        V = (B * B - f).sqrt()
        tort = R + 2 * M * (R / (2 * M) - 1).log()
        for sign in (-1, 1):
            res.extend([(off - tort).d + sign * T, (H * (B + sign * V)).d])
    return res


def permitted(side):
    return list(range(11)) + [12 if side == 0 else 11]


def centered_residual(point, values, e, side):
    modes = roles(point, point)
    waves = observables(list(map(A, point)), modes, False)
    return [wv - v - s * A(e) for wv, v, s in zip(waves, values, SIGNS[side])]


def vector_dot(x, y):
    return sum(ii * jj for ii, jj in zip(x, y))


def jacobian(point, box, side, N):
    modes = roles(point, point)
    ids = permitted(side)
    # Check that exact point-defined phase geometry applies throughout the box.
    edges = fields_for(box)[0]
    for r, k in zip(box[3:6], modes):
        for j, x in enumerate(edges):
            assert r > x if j < k else r < x, (k, j, r, x)
    assert box[12 if side == 0 else 11] > 0
    assert box[11 if side == 0 else 12] == 0
    if side == 0:
        assert box[7] < box[3] and box[6] > box[4]
    else:
        assert box[6] < box[4]
    cols = [derivative_column(box, modes, i, N) for i in ids]
    return [[cols[j][i] for j in range(12)] for i in range(12)]


def certify(raw, record):
    side = record["side"]
    point = record["point"]
    assert side in (0, 1) and len(point) == 13
    assert len(raw["tags"]) == 3 and raw["unit"] > 0
    readings = [
        A(value) / raw["unit"]
        for tag in raw["tags"]
        for pair in tag["pair"]
        for value in pair
    ]
    assert len(readings) == 12
    ids = permitted(side)
    center = list(map(A, point))
    radius = A(record["radius"])
    assert radius > 0
    box = center.copy()
    for i in ids:
        box[i] += A(0, radius.upper())

    # Coordinates at zero inclusion width coincide by construction. Every
    # other material cell must have positive width throughout the box.
    edges, co, _, _ = fields_for(box)
    for j, (lo, hi) in enumerate(zip(edges, edges[1:])):
        if (side, j) not in ((0, 1), (1, 4)):
            assert lo < hi
    assert all(b > 0 for _, b, _ in co)  # positive enthalpy on every arc
    # Check E, f, B, Q (the desingularized Q near the simple turn)
    # on whole flight-coordinate panels for the full shell parameter box.
    observables([S([v, 0], prec=3) for v in box], roles(point, point), True)
    F = centered_residual(point, readings, record["error"], side)
    J = jacobian(point, box, side, record["panels"])
    # An approximate inverse is sufficient. Each preconditioner entry below
    # is the dyadic midpoint, treated as a fixed real in the Krawczyk map.
    inv = arb_mat([[x.mid() for x in row] for row in J]).inv()
    C = [[inv[i, j].mid() for j in range(12)] for i in range(12)]
    shifts, contraction = [], A(0)
    for i, row in enumerate(C):
        shift = -vector_dot(row, F)
        row_sum = A(0)
        for j in range(12):
            remainder = A(int(i == j)) - sum(row[k] * J[k][j] for k in range(12))
            shift += remainder * A(0, radius.upper())
            row_sum += abs(remainder)
        assert abs(shift) < radius and row_sum < 1
        shifts.append(shift)
        contraction = max(contraction, row_sum.upper())
    mass = center[0] + shifts[0]
    lower, upper = map(A, record["enclosure"])
    assert lower < mass < upper
    print(
        "attained",
        record["error"],
        ["lower", "upper"][side],
        "mass in",
        record["enclosure"],
        "contraction <=",
        contraction.str(5),
    )
    return lower.union(upper)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("raw", type=Path)
    cli.add_argument("centers", type=Path)
    args = cli.parse_args()
    ctx.prec = 224
    ctx.cap = 10
    raw = json.loads(args.raw.read_text())
    config = json.loads(args.centers.read_text())
    for group in config:
        assert len(group) == 2 and [r["side"] for r in group] == [0, 1]
        assert group[0]["error"] == group[1]["error"]
        lo, hi = [certify(raw, r) for r in group]
        print("attained endpoint separation", (hi - lo).str(16))
    print(
        "PASS. Use the accompanying clock-gradient check and tail lemma for global extremes."
    )


if __name__ == "__main__":
    main()
