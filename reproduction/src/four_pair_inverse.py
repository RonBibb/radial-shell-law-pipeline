"""Test a wrong interior mass using only the four-pair receiver file.
Run alongside causal_correlated.py and causal_tags_inverse.py with python-flint.
The synthetic times and frequencies are in normalized launch-radius units.
"""
import json
from decimal import Decimal
import sys
from itertools import combinations
from pathlib import Path

from flint import arb, arb_series, ctx
from causal_correlated import normalized
from causal_tags_inverse import K, rad


def read_observations(path, total_error):
    data = json.loads(Path(path).read_text())
    assert set(data) == {'tags', 'unit', 'timing_error', 'frequency_error'}
    assert Decimal(total_error) >= max(Decimal(data[k]) for k in ('timing_error','frequency_error'))
    total_error = arb(total_error)
    observations = []
    for tag in data['tags']:
        assert set(tag) == {'pair'}
        ((tin, fin), (tout, fout)) = tag['pair']
        unit = arb(data['unit'])
        first = fin/unit + rad(total_error)
        last = fout/unit + rad(total_error)
        mean_time = -(tin+tout)/(2*unit) + rad(total_error)
        observations.append((mean_time, first*last, (first+last)/2))
    return observations


def calibration(rows):
    # Use the first, second and last pair in order of increasing product.
    # At fixed h, the ratio increases with both outer products, decreases
    # with the shared middle product, and decreases strictly with h.
    x, products, _ = zip(*rows)
    assert all(p < q for p,q in zip(products,products[1:]))
    i, j, k = 0, 1, 3
    ratio = (x[k]-x[j])/(x[j]-x[i])
    def ratio_bound(h, upper):
        first, last = [products[t].upper() if upper else products[t].lower() for t in (i,k)]
        middle = products[j].lower() if upper else products[j].upper()
        return K(h, middle, last)/K(h, first, middle)
    left, right = products[k].upper()*arb('1.001'), products[k].upper()*4
    assert ratio_bound(left,False) > ratio and ratio_bound(right,True) < ratio
    def root_side(upper):
        lo, hi = left, right
        for _ in range(100):
            mid = (lo+hi)/2
            val = ratio_bound(mid, upper)
            move_left = (not val < ratio) if upper else (val > ratio)
            if move_left:
                lo = mid
            else:
                hi = mid
        return hi if upper else lo
    h = root_side(False).union(root_side(True))
    bottom = K(h.upper(),products[i].upper(),products[k].lower())
    top = K(h.lower(),products[i].lower(),products[k].upper())
    mass = (x[k]-x[i])/(2*bottom.union(top))
    return mass, h


def margins(h, fraction, *params):
    # N,Y are positive multiples of n,4*pi*sigma, independent of node.
    n, y = normalized(h, fraction, params[:4], params[4:])
    a,b = n[1:3]
    mid = (a+b)/2
    left = (y[1]-y[0])/(a-n[0])
    right = (y[3]-y[2])/(n[3]**2-b*b)
    # Lower bound on the middle increment from the monotone derivative on
    # its left half and from the derivative divided by n on its right half.
    required = left*(mid-a) + right*(b*b-mid*mid)
    out = [required-(y[2]-y[1])]
    for i,j,k in combinations(range(4),3):
        z = (y[j]-y[i])/(y[k]-y[i])
        out.extend([z-(n[j]**2-n[i]**2)/(n[k]**2-n[i]**2), (n[j]-n[i])/(n[k]-n[i])-z])
    return out


def centered_range(params):
    # Mean-value inclusion over the whole independent input box. Exact
    # optical calibrations form a subset of this box, allowing dependencies
    # between inferred h,M and the measured products and means.
    center = [p.mid() for p in params]
    values = margins(*center)
    for i, p in enumerate(params):
        coords = params.copy()
        coords[i] = arb_series([p,1],prec=2)
        derivatives = margins(*coords)
        for k, item in enumerate(derivatives):
            if isinstance(item,arb_series):
                values[k] += item[1]*rad(p.rad())
    return values


def test(path, error, trial, verbose=True):
    rows = read_observations(path, error)
    mass, h = calibration(rows)
    q = 1-trial/mass
    assert 0 < q < 1 and h>0
    params = [h,q]+[row[1] for row in reversed(rows)]+[row[2] for row in reversed(rows)]
    div = centered_range(params)
    if verbose:
        print('Total absolute per-reading error',error)
        print('Exterior M, H:',mass.str(12),h.sqrt().str(12))
        for x,p,s in rows:
            print('Recovered radius and boost:',(2*mass*h/(h-p)).str(12),(s/h.sqrt()).str(12))
        print('Normalized shared-slope excess:',div[0].str(10))
        print('Least lower bound of 8 chord margins:',min(d.lower() for d in div[1:]).str(8))
    return div


def main(path):
    ctx.prec=192
    for err in ('2e-12','1e-6'):
        trial = arb('.1999').union(arb('.2001'))
        print('Tested interior masses: [0.1999, 0.2001]')
        values = test(path,err,trial)
        assert all(margin>0 for margin in values)
    print('PASS: every chord passes, but the shared-slope condition excludes every tested mass.')


if __name__=='__main__':
    main(sys.argv[1])
