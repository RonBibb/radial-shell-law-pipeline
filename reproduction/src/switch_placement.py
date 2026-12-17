"""Test the location and orientation of one sharp transition using four measured pairs."""
from pathlib import Path
import sys
from flint import arb, arb_series, ctx
from causal_tags_inverse import K, rad
from conditional_switch_radius import calibrate
from four_pair_switch import bounds
import json


def margins(parameters):
    mass, h, span, *data = parameters
    products, means = data[:4], data[4:]
    exterior = span / (2 * K(h, products[0], products[3]))
    q = 1 - mass / exterior
    x = [1 - p / h for p in products]
    boosts = [mean / h.sqrt() for mean in means]
    n = [xx**2 for xx in x]
    y = [xx**2 / (b + (b**2 + q * xx).sqrt()) for xx, b in zip(x, boosts)]
    result = []
    for i in (0, 1):
        for power in (1, 2):
            z = [a**power for a in n]
            chord = y[i] + (y[i+2] - y[i]) * (z[i+1] - z[i]) / (z[i+2] - z[i])
            result.append(chord - y[i+1] if power == 1 else y[i+1] - chord)
    # For a reversed ordering, the inner quadratic and outer line must be tangent.
    c = (y[1] - y[0]) / (n[1]**2 - n[0]**2)
    v = (y[3] - y[2]) / (n[3] - n[2])
    quadratic_intercept = y[0] - c * n[0]**2
    linear_intercept = y[3] - v * n[3]
    result.append(linear_intercept - quadratic_intercept + v**2 / (4*c))
    return result


def enclose(parameters):
    values = margins([box.mid() for box in parameters])
    for j, box in enumerate(parameters):
        args = parameters.copy()
        args[j] = arb_series([box, 1], prec=2)
        for i, evaluated in enumerate(margins(args)):
            if isinstance(evaluated, arb_series):
                values[i] += evaluated[1] * rad(box.rad())
    return values


def verify(path, extra):
    low, high = bounds(path, extra)
    raw = json.loads(path.read_text())
    geometry = calibrate(raw, arb(extra))
    total = None
    for j in range(64):
        cell = (low + (high-low)*j/64).union(low + (high-low)*(j+1)/64)
        values = enclose([cell] + geometry)
        total = values if total is None else [x.union(y) for x, y in zip(values, total)]
    assert all(x > 0 for x in total[:4])
    assert total[4] < 0
    print('Added error', extra)
    print('Least lower chord margin:', min(x.lower() for x in total[:4]).str(12))
    print('Reversed-order compatibility residual upper bound:', total[4].upper().str(12))
    print('PASS: one sharp switch must lie between the middle two radii, with a stiff outer flank.')


if __name__ == '__main__':
    ctx.prec = 192
    for error in ('0', '1e-8'):
        verify(Path(sys.argv[1]), error)
