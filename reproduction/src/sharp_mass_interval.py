"""Certify the full mass interval for each of three errors on one receiver file.

Usage: python sharp_mass_interval.py RAW.json sharp_centers.json sharp_paths.json
"""
import argparse
import json
from decimal import Decimal
from pathlib import Path

from flint import arb, ctx
from sharp_corner_gradient import certify as minimizing_corner
from sharp_corner_shells import certify as physical_endpoint, SIGNS
from sharp_mass_paths import verify_arm


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("centers", type=Path)
    parser.add_argument("paths", type=Path)
    args = parser.parse_args()
    raw = json.loads(args.raw.read_text())
    records = json.loads(args.centers.read_text())
    paths = json.loads(args.paths.read_text())
    assert len(records) == len(paths) == 3
    for group, arms in zip(records, paths):
        assert len(arms) == len(group) == 2
        assert arms[0][-1] == arms[1][-1]
        assert [r["side"] for r in group] == [0, 1]
        assert group[0]["error"] == group[1]["error"]
        for rec, knots in zip(group, arms):
            ctx.prec = 224
            ctx.cap = 10
            side = rec["side"]
            physical_endpoint(raw, rec)
            verify_arm(raw, rec, knots)
            ctx.prec = 256
            ctx.cap = 8
            mass_lo, mass_hi = (arb(v) for v in rec["enclosure"])
            corner = minimizing_corner(
                args.raw, side + 1, arb(rec["error"]), mass_lo, mass_hi,
                [arb("1.2"), arb("1.55")], 160,
            )
            assert corner == SIGNS[side], "minimizing corner differs from the physically attained corner"
        low_lo, low_hi = map(Decimal, group[0]["enclosure"])
        high_lo, high_hi = map(Decimal, group[1]["enclosure"])
        diameter = (high_lo - low_hi, high_hi - low_lo)
        radius = tuple(x / 2 for x in diameter)
        midpoint = ((high_lo + low_lo) / 2, (high_hi + low_hi) / 2)
        assert diameter[0] > 0
        print("per-reading absolute error", group[0]["error"])
        for name, values in (("diameter", diameter), ("minimax radius", radius),
                             ("minimax midpoint", midpoint)):
            print(name, *(str(x) for x in values))
    print("PASS all three identified intervals and minimax radii.")


if __name__ == "__main__":
    main()
