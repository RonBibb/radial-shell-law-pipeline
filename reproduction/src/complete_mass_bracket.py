"""Enclose the full-band causal mass bracket for the near-saturation example.

Run beside causal_tags_forward.py and kinetic_certificate.py with python-flint.
All inequalities in the certificate use Arb. The two decimal offsets below
are neighboring trial points, not assumed locations of the extremum.
"""
from flint import arb, arb_series, ctx
import causal_tags_forward as model


def trial(r, piece, offset):
    """Return B, A−D, squared sound speed and its radial derivative enclosure."""
    radius = arb_series([r, 1], prec=3)
    b = model.B(radius, piece)
    a = b + 2 * radius * b.derivative()
    gap = model.M - model.m
    d0 = (b**2 + 2 * gap / radius).sqrt()
    d = (b**2 + 2 * (gap + offset) / radius).sqrt()
    base_slope = (model.hard, model.soft, 1)[piece]
    # Subtract G_k(d0)=0 from G_k(d) with k fixed at the reference
    # slope. Rationalizing d−d0 avoids cancellation at small offsets.
    diff = 2 * offset / (radius * (d + d0))
    factor = a**2 * b * (d + d0) / (d**2 * d0**2)
    factor += a**2 / (d * d0) + 3 + 12 * base_slope
    slope = base_slope - diff * factor / (4 * (a + 3 * d))
    return b[0], (a - d)[0], slope[0], slope[1]


def certify_piece(left, right, piece, offset_slab):
    """Cover the closed piece, taking the one-sided smooth law at each end."""
    left, right = arb(left), arb(right)
    total = 0
    cuts = [left + (right - left) * j / 64 for j in range(65)]
    todo = [(lo, hi, 0) for lo, hi in zip(cuts, cuts[1:])]
    while todo:
        lo, hi, depth = todo.pop()
        b, a_minus_d, slope, derivative = trial(lo.union(hi), piece, offset_slab)
        lower_ok = derivative > 0 if piece == 1 else slope > 0
        if b > 0 and a_minus_d > 0 and lower_ok and slope < 1:
            total += 1
            continue
        if depth == 30:
            raise ArithmeticError(f"Inconclusive interval on radial piece {piece}")
        mid = (lo + hi) / 2
        todo.extend(((lo, mid, depth + 1), (mid, hi, depth + 1)))
    return total


def main():
    ctx.prec = 192
    model.soft = arb('.001')
    model.hard = 1 - model.soft
    inside = arb('.000736632370')
    outside = arb('.000736632373')
    # The reflected component containing the launch radius cannot reach .71,
    # where its squared velocity is negative. Enclose a superset of that arc.
    assert model.Q(arb('.71'), 2) < 0 < model.Q(arb('.72'), 2)
    assert 0 < model.m - outside < model.m - inside < model.M
    pieces = [('.71', '.84', 2), ('.84', '.88', 1), ('.88', '1', 0)]
    # Across the whole endpoint slab only the lower causal inequality on
    # the soft piece can be active. A positive radial derivative places
    # its minimum at that piece's left-hand radius (right-hand limit).
    assert trial(model.last, 1, inside)[2] > 0
    for lo, hi, k in pieces:
        count = certify_piece(lo, hi, k, inside.union(outside))
        print(f'Certified endpoint slab on {count} panels of [{lo}, {hi}], piece {k}')
    bad_slope = trial(model.last, 1, outside)[2]
    # Negative right-hand limit entails failure on an open interval.
    assert bad_slope < 0
    # At the reference mass the inner piece has slope exactly one. The
    # strict monotonicity of G_1 excludes all larger masses. Convexity of
    # the feasible gap set (article, mass-interval section) fills in between
    # reference and inside and extends the lower exclusion beyond outside.
    print('Reference and exact upper interior mass:', model.m.str(22))
    print('Lower interior mass enclosed:', (model.m - outside).union(model.m - inside).str(20))
    print('Whole-band width strictly between 0.000736632370 and 0.000736632373')
    print('Soft-side excluded squared sound speed at R=.84:', bad_slope.str(12))
    print('PASS complete-motion causal bracket, in units of launch radius')


if __name__ == '__main__':
    main()
