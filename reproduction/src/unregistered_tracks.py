"""Check speed on each leg and real interior ambiguity without equal-radius registration."""

import argparse
import json
from decimal import Decimal
from itertools import combinations
from pathlib import Path

from flint import arb as A, ctx
from flash_packet import solve
from flash_transfer import delay_direct
from registration_error import check_witness, leg_parameters, reference
from sharp_corner_shells import fields_for, observables, roles


def uncertainty(x, e):
    return x + A(0, e.upper())


def part(x, i, n):
    lo, hi = x.lower(), x.upper()
    return (lo + (hi - lo) * i / n).union(lo + (hi - lo) * (i + 1) / n)


def event_intervals(data):
    et, ej = A("1e-10"), A("1e-12")
    events = []
    for series in data["packets"]:
        raw = [(A(t) / data["unit"], A(j) / data["unit"]) for t, j in series]
        sign, _, _, (r, m, _, g, slope) = solve(
            raw, A(data["step_J"]), et, ej, 10, include_slope=True
        )
        events.append(
            (
                uncertainty(raw[0][0], et),
                uncertainty(raw[0][1], ej),
                sign,
                r,
                m,
                g.sqrt(),
                slope,
            )
        )
    return events


def common_calibration(events):
    # Each flash gives h=J²+2μJ(S/t−Jt), where h=H⁻², μ=√M and t=√g.
    mu = events[0][4].sqrt()
    lines = []
    for _, j, _, _, mass, t, slope in events:
        mu = mu.intersection(mass.sqrt())
        lines.append((j**2, 2 * j * (slope / t - j * t)))
    for (c, k), (cc, kk) in combinations(lines, 2):
        if not (k - kk).contains(0):
            mu = mu.intersection((cc - c) / (k - kk))
    h = lines[0][0] + lines[0][1] * mu
    for c, k in lines[1:]:
        h = h.intersection(c + k * mu)
    assert mu > 0 and h > 0
    return mu, h, lines


def cell_speeds(mu, h, lines, events, legs):
    for c, k in lines:
        predicted = c + k * mu
        if not h.overlaps(predicted):
            return
        h = h.intersection(predicted)
    gradients, radii, speeds = [], [], []
    for _, j, _, r, _, t, slope in events:
        for _ in range(4):
            mid = t.mid()
            residual = j**2 + 2 * mu * j * (slope / mid - j * mid) - h
            derivative = -2 * mu * j * (slope / t**2 + j)
            if derivative.contains(0):
                break
            candidate = mid - residual / derivative
            if not t.overlaps(candidate):
                return
            t = t.intersection(candidate)
        if not r.overlaps(mu / t):
            return
        r = r.intersection(mu / t)
        f = 1 - 2 * mu**2 / r
        assert f > 0
        gradients.append(t)
        radii.append(r)
        speeds.append(abs((h - f * j**2) / (h + f * j**2)))
    results = []
    for inner, outer, sign in legs:
        a, b = gradients[inner], gradients[outer]
        dr = (mu * (a - b) / (a * b)).intersection(radii[outer] - radii[inner])
        dx = dr + 2 * mu**2 * (1 + dr / (radii[inner] - 2 * mu**2)).log()
        dt = sign * (events[outer][0] - events[inner][0] + dx)
        assert dx > 0 and dt > 0
        mean = dx / dt
        results.extend((mean, speeds[inner] - mean, speeds[outer] - mean))
    return results


def speed_test(data):
    events = event_intervals(data)
    mu, h, lines = common_calibration(events)
    legs = []
    for sign in (-1, 1):
        indices = sorted(
            [i for i, v in enumerate(events) if v[2] == sign],
            key=lambda i: float(events[i][3].mid()),
        )
        assert len(indices) == 3
        assert all(events[i][3] < events[j][3] for i, j in zip(indices, indices[1:]))
        # Both marks are selected within THIS leg by disjoint radius intervals.
        legs.append((indices[0], indices[1], sign))
    hull = None
    count = 0
    for i in range(128):
        for j in range(128):
            vals = cell_speeds(part(mu, i, 128), part(h, j, 128), lines, events, legs)
            if vals is None:
                continue
            count += 1
            hull = vals if hull is None else [x.union(y) for x, y in zip(hull, vals)]
    assert hull is not None
    print("common M and carrier; retained cells", count, "of 16384")
    for leg, (mean, inner, outer) in zip(("inward", "outward"), (hull[:3], hull[3:])):
        print(
            leg,
            "mean speed",
            mean.lower().str(12),
            mean.upper().str(12),
            "endpoint speeds exceed mean by at least",
            inner.lower().str(12),
            outer.lower().str(12),
        )
        assert inner > A(".000695") and outer > A(".00355")
    print("PASS an interior speed falls below both actual endpoint speeds on each leg.")


def check_tracks(data, target, root, et, ej):
    max_dt, max_dj = A(0), A(0)
    seen = set()
    span = A(0)
    cos = (1 - A(".45") ** 2).sqrt()
    for leg in (0, 1):
        p = leg_parameters(root, leg)
        proposal = [v.mid().str(60, radius=False) for v in p]
        modes = roles(proposal, proposal)
        _, _, fields, _ = fields_for(p)
        for tag, k in enumerate(modes):
            r = p[3 + tag]
            _, f, beta = fields(r, k)
            v = (2 * leg - 1) * (beta**2 - f).sqrt()
            j0 = 1 / (p[2] * (beta + v))
            onset = target[4 * tag + 2 * leg]
            found = [
                i
                for i, s in enumerate(data["packets"])
                if abs(A(s[0][0]) / data["unit"] - onset) < A("1e-8")
            ]
            assert len(found) == 1 and found[0] not in seen
            seen.add(found[0])
            for n, (tm, j) in enumerate(data["packets"][found[0]]):
                level = n * A(data["step_J"])
                y = level * p[2] / abs(v)
                assert 2 * y - f * y**2 < A(".45") ** 2
                dt = r * delay_direct(y, 2 * p[1] / r, 256) if n else A(0)
                max_dt = max(max_dt, abs(onset + dt - A(tm) / data["unit"]).upper())
                max_dj = max(
                    max_dj,
                    abs(j0 + (2 * leg - 1) * level - A(j) / data["unit"]).upper(),
                )
            span = max(span, (r * A(".45") ** 2 / (cos * (1 + cos))).upper())
    times = sorted(target[::2], key=float)
    assert len(seen) == 6 and all(span < hi - lo for lo, hi in zip(times, times[1:]))
    assert max_dt < et and max_dj < ej
    return max_dt, max_dj


def rival_test(data, trials):
    ref = reference()
    target = observables(ref, [0, 3, 6], False)
    assert len(trials) == 6
    for trial in trials:
        et, ej = A(trial["time_error"]), A(trial["reciprocal_error"])
        root = check_witness(ref, target, trial)
        assert all(not (root[i + 1] - root[i]).contains(0) for i in (3, 5, 7))
        dt, dj = check_tracks(data, target, root, et, ej)
        print(
            "within time and reciprocal-frequency errors",
            et.str(5),
            ej.str(5),
            "maximum coordinate deviations",
            dt.str(12),
            dj.str(12),
        )
    limits = [
        ("1e-10", "1e-12", "1.25e-8"),
        ("1e-8", "1e-10", "1.25e-6"),
        ("1e-7", "1e-9", "1.25e-5"),
    ]
    for et, ej, m in limits:
        matches = [
            A(v["delta_m"])
            for v in trials
            if v["time_error"] == et and v["reciprocal_error"] == ej
        ]
        assert len(matches) == 2 and min(matches) < 0 < max(matches)
        # delta_m designates exact source decimals; the root uses m0+delta_m.
        assert {
            Decimal(v["delta_m"])
            for v in trials
            if v["time_error"] == et and v["reciprocal_error"] == ej
        } == {-Decimal(m), Decimal(m)}
    print(
        "PASS the exact radial readings and finite flash packets admit both stated interiors at each budget."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("packets", type=Path)
    p.add_argument("rivals", type=Path)
    args = p.parse_args()
    data = json.loads(args.packets.read_text())
    ctx.prec = 192
    ctx.cap = 10
    speed_test(data)
    ctx.prec = 224
    rival_test(data, json.loads(args.rivals.read_text()))
