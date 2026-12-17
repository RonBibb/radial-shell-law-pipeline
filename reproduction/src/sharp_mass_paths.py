"""Certify paths from the two physical extreme shells to one common admissible shell."""

import argparse
import json
from pathlib import Path
from fractions import Fraction
from flint import arb as A, arb_series as S, ctx
from sharp_corner_shells import fields_for, observables, roles, permitted


def verify_arm(raw, record, knots):
    center = record["point"]
    error = A(record["error"])
    reported = [
        A(x) / raw["unit"] for t in raw["tags"] for pair in t["pair"] for x in pair
    ]
    # At the first endpoint the Krawczyk theorem fixes the exact readings
    # even though the root coordinates themselves are only known in this box.
    begin = list(map(A, center))
    for j in permitted(record["side"]):
        begin[j] += A(0, A(record["radius"]).upper())
    start_bounds = [error] * 12
    worst = A(0)
    for number, knot in enumerate(knots):
        end = list(map(A, knot))
        modes = roles(center, knot)
        whole = [a.union(b) for a, b in zip(begin, end)]
        # For exact decimal vertices, roles() checks every ordering in rational
        # arithmetic. At the initial box, additionally certify the same roles
        # for the unknown attained endpoint. All edges and marks are affine.
        if number == 0:
            edges = fields_for(begin)[0]
            for idx in (3, 4, 5):
                for j, edge in enumerate(edges):
                    if j < modes[idx - 3]:
                        assert begin[idx] > edge
                    else:
                        assert begin[idx] < edge
        for j in (11, 12):
            assert begin[j] >= 0 and end[j] >= 0
        assert all(b > 0 for _, b, _ in fields_for(whole)[1])
        waves = observables(end, modes, False)
        end_bounds = [abs(w - v).upper() for w, v in zip(waves, reported)]
        assert all(d < error for d in end_bounds)
        path = [S([value, b - a], prec=3) for value, a, b in zip(whole, begin, end)]
        second = observables(path, modes, True)
        # If |F''|/2 <= c, the error of linear interpolation is bounded
        # by c*t*(1-t). On a segment issuing from an extreme observation,
        # available slack grows at least linearly as t increases.
        if number == 0:
            factors = [c / (error - d) for c, d in zip(second, end_bounds)]
        else:
            factors = [
                c / (4 * (error - max(a, b)))
                for c, a, b in zip(second, start_bounds, end_bounds)
            ]
        largest = max(abs(v).upper() for v in factors)
        print(
            "segment",
            number,
            "relative interpolation error",
            largest.str(8),
            flush=True,
        )
        assert largest < 1
        worst = max(worst, largest)
        start_bounds = end_bounds
        begin = end
        center = knot
    return worst


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ("raw", "centers", "paths"):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    ctx.prec = 224
    ctx.cap = 10
    raw = json.loads(args.raw.read_text())
    records = json.loads(args.centers.read_text())
    paths = json.loads(args.paths.read_text())
    assert len(records) == len(paths) == 3
    for group, arms in zip(records, paths):
        assert len(arms) == len(group) == 2 and arms[0][-1] == arms[1][-1]
        for rec, knots in zip(group, arms):
            print("arm", rec["error"], rec["side"], flush=True)
            verify_arm(raw, rec, knots)
    print(
        "PASS: each physical endpoint is connected to the same mass through feasible shells."
    )


if __name__ == "__main__":
    main()
