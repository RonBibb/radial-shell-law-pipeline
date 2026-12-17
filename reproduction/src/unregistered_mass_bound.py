"""Bound the interior mass from the six fine flash tracks without pairing the radii."""

import argparse
import json
from pathlib import Path
from flint import arb as A, arb_series as S, ctx
from sharp_corner_shells import gl
from unregistered_tracks import common_calibration, event_intervals


def scalar(x):
    return x[0] if isinstance(x, S) else x


def radius_from_slope(M, H, J, slope):
    # h=H^-2=(1-2M/R)J^2+2RJS. The increasing root of this quadratic
    # is verified for each observed mark before forming the flight bound.
    a = J**2 - 1 / H**2
    return 4 * M * J**2 / (a + (a**2 + 16 * M * J**3 * slope).sqrt())


def clock(t, parameters, power):
    M, H, S_outer, S_inner, J_outer, J_inner, m = parameters
    ro = radius_from_slope(M, H, J_outer, S_outer)
    ri = radius_from_slope(M, H, J_inner, S_inner)
    q = 1 - m / M
    a = 2 * M / ro
    b = 2 * M / ri
    dx = 2 * M * (ro - ri) / (ro * ri)
    x = a + t * dx
    lapse = 1 - x

    def endpoint(x, J):
        boost = (1 / (H * J) + H * J * (1 - x)) / 2
        return x**2 / (boost + (boost**2 + q * x).sqrt())

    ya, yb = endpoint(a, J_outer), endpoint(b, J_inner)

    # The density chord in n=x² bounds it from above and its chord in
    # n² bounds it from below. Factoring out b-a avoids subtracting
    # nearly coincident powers at an integration endpoint.
    def power_sum(z):
        return z + a if power == 2 else (z + a) * (z * z + a * a)

    y = ya + t * power_sum(x) / power_sum(b) * (yb - ya)
    beta = (x**2 / y - q * y / x) / 2
    kinetic = beta**2 - lapse
    if not all(scalar(v) > 0 for v in (dx, x, lapse, y, beta, kinetic)):
        raise ValueError("unresolved chord or regularity on this box")
    # Both arcs are on the outward leg. The receiver time is Δt−Δr*.
    return 2 * M * dx * (beta / kinetic.sqrt() - 1) / (x**2 * lapse)


def guard(fixed, reading, m, power, panels):
    params = [*fixed, m]
    center = [x.mid() for x in params]
    try:
        center_time = gl(lambda t: clock(t, center, power), A(0), A(1), 96)
        error = A(0)
        for i, p in enumerate(params):
            trial = params.copy()
            trial[i] = S([p, 1], prec=2)
            derivative = A(0)
            for j in range(panels):
                panel = (A(j) / panels).union(A(j + 1) / panels)
                val = clock(panel, trial, power)
                if not val[0].is_finite() or not val[1].is_finite():
                    return None
                derivative += val[1]
            error += abs(p - p.mid()).upper() * abs(derivative / panels).upper()
        allowed = center_time + A(0, error.upper())
        # A strict bound excludes all causal material curves on this arc.
        return reading - allowed if power == 2 else allowed - reading
    except (ValueError, ZeroDivisionError):
        return None


def exclude_tail(params, reading, lo, hi, power):
    stack = [(lo, hi, 0)]
    count = 0
    minimum = None
    while stack:
        a, b, depth = stack.pop()
        z = guard(params, reading, a.union(b), power, 192)
        if z is not None and z > 0:
            count += 1
            minimum = z.lower() if minimum is None else min(minimum, z.lower())
            continue
        if depth >= 21:
            raise ArithmeticError("undecided mass slab")
        mid = (a + b) / 2
        stack.extend(((a, mid, depth + 1), (mid, b, depth + 1)))
    print(
        "all masses excluded from",
        lo.str(11),
        "through",
        hi.str(11),
        "accepted slabs",
        count,
        "least strict clock margin",
        minimum.str(12),
    )


def main(path):
    ctx.prec = 192
    ctx.cap = 10
    events = event_intervals(json.loads(path.read_text()))
    mu, h, _ = common_calibration(events)
    M, H = mu**2, 1 / h.sqrt()
    # Order marks on one leg directly from disjoint flash radius enclosures.
    outward = sorted((e for e in events if e[2] > 0), key=lambda e: float(e[3].mid()))
    assert len(outward) == 3
    assert all(a[3] < b[3] for a, b in zip(outward, outward[1:]))
    for _, J, _, r, _, _, slope in outward:
        assert 4 * J * slope * r + J**2 - 1 / H**2 > 0
    lo, hi = A(".174"), A(".178")
    for inner, outer, power in zip(outward, outward[1:], (2, 4)):
        t1, J1, _, _, _, _, S1 = inner
        t2, J2, _, _, _, _, S2 = outer
        params = [M, H, S2, S1, J2, J1]
        if power == 2:
            exclude_tail(params, t2 - t1, A(0), lo, power)
        else:
            exclude_tail(params, t2 - t1, hi, M.upper(), power)
    print(
        "PASS every compatible interior mass lies strictly between .174 and .178 launch radii under the fine flash priors."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("packets", type=Path)
    main(cli.parse_args().packets)
