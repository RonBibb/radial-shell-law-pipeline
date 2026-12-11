"""Conservative two-tag decline bounds with shared source, tag-radius, and line calibration errors."""
import itertools
import json
import sys
from flint import arb as F
from kinetic_certificate import one

from two_tag_decline import K, switch_at


def interval(center, radius):
    return F(center) + F(0, F(radius))


def rate_bound(S, L):
    lo, hi = F(0), one
    for _ in range(100):
        mid = (lo + hi) / 2
        proposed = K(1 + mid, L)
        if proposed < S:
            lo = mid
        elif proposed > S:
            hi = mid
        else:
            break
    return lo.union(hi)


def certify(d, L, D, S1, S2):
    # If the universal lower envelope is above S2 for all upper levels k,
    # some past-to-later decline must have exceeded d. Every rounded quantity
    # here is directed, including the lower fitted switch time.
    wlo = rate_bound(S1.lower(), L.upper()).lower()
    whi = rate_bound(S1.upper(), L.lower()).upper()
    todo = [(wlo, min(one, whi + d))]
    visited = 0
    while todo:
        a, b = todo.pop()
        visited += 1
        beta = max(F(0), a - d)
        t = switch_at(b, d, L.upper(), S1.lower()).lower()
        tail = ((1 + beta) * L.lower() + min(a, d) * t).exp()
        if S1.lower() + tail * K(1 + beta, D.lower()) > S2.upper():
            continue
        if b - a < F('1e-12') or visited > 40000:
            return False, visited
        mid = (a + b) / 2
        todo.extend([(a, mid), (mid, b)])
    return True, visited


def partition(center, halfwidth, n):
    a = F(center) - F(halfwidth)
    step = 2 * F(halfwidth) / n
    return [(a + i * step).union(a + (i + 1) * step) for i in range(n)]


def run(file, frac, line_error, radius_error, mass_error, impact_error, eta_error, meshes):
    raw = json.load(open(file))
    L1, L2 = [interval(v, radius_error) for v in raw['r']]
    g1, g2 = [interval(v, line_error) for v in raw['g']]
    L, D = 2 * (one / L1).log(), 2 * (L1 / L2).log()
    lows, highs, counts = [], [], []
    # Subdivision keeps both measurements tied to the same initial masses and impact.
    m0, M0 = raw['pre_masses']
    for mi, Mo, delta in itertools.product(partition(m0, mass_error, meshes),
                                          partition(M0, mass_error, meshes),
                                          partition('.168', impact_error, meshes)):
        a, b = (1 - 2 * mi).sqrt(), (1 - 2 * Mo).sqrt()
        e0 = a - b
        u = (1 / (a * b) - 1) / 2
        eta = interval('1', eta_error)
        M = Mo + delta
        # Cancellation-free factor (M-m)/E0 from the transparent jump.
        gap_over_e = (a + b) / 2 - delta / b * (1 + delta * eta / 2)
        def normalized(r, g):
            f = 1 - 2*M/r
            assert g > 0 and g*g < f
            bp = (g + f/g)/2
            bm = (bp**2 + 2*e0*gap_over_e/r).sqrt()
            return (2*gap_over_e/((bm + bp)*r**2) - 1)/(1 + u/2)
        # The observed ratio is strictly increasing in density on the inward leg.
        s1 = normalized(L1, g1.lower()).union(normalized(L1, g1.upper()))
        s2 = normalized(L2, g2.lower()).union(normalized(L2, g2.upper()))
        ok, count = certify(F(frac), L, D, s1, s2)
        if not ok:
            print('UNRESOLVED interval enclosure at', mi, Mo, delta, count, s1, s2, flush=True)
            raise AssertionError('predeclared strictly positive lower edge not certified')
        lows.append(s1.lower()); highs.append(s2.upper()); counts.append(count)
    print('strict lower bound, pieces, largest k-box count, smallest first normalized density, largest second',
          frac,len(lows),max(counts),min(lows).str(12),max(highs).str(12))
    print('PASS joint bounded line, radius, preparation, impact and energy-factor uncertainty')


if __name__ == '__main__':
    run(*sys.argv[1:-1], int(sys.argv[-1]))
