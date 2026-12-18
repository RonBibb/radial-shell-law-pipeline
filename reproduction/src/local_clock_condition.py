"""Independent high-precision diagnostic of the two saturated chord root maps.

No archived inverse, timing quadrature, or calibration routine is imported.
Input is the twelve published integers and their unit, ordered in the original
JSON order. Results are numerical sensitivities, not rigorous error bounds.
"""
import json, sys
from pathlib import Path
import mpmath as mp

mp.mp.dps = 62
if len(sys.argv) != 2:
    raise SystemExit('supply data/three-pair-optical.json')
packet = json.loads(Path(sys.argv[1]).read_text())
raw = [mp.mpf(v)/packet['unit'] for mark in packet['tags']
       for ray in mark['pair'] for v in ray]
direction_step = mp.mpf('1e-24')
reference_mass = mp.mpf('.1772210454457529')


def calibration(y):
    prod, fav, mean, half = [], [], [], []
    for k in range(0, len(y), 4):
        u1, f1, u2, f2 = y[k:k + 4]
        prod.append(f1*f2)
        fav.append((f1+f2)/2)
        mean.append(-(u1+u2)/2)
        half.append((u2-u1)/2)

    def xp(h, val):
        scaled_r = h/(h-val)
        return scaled_r + mp.log(scaled_r-1)
    ratio = (mean[2]-mean[1])/(mean[1]-mean[0])
    def eq(h):
        x, y1, z = [xp(h, p) for p in prod]
        return (z-y1)/(y1-x)-ratio
    h = mp.findroot(eq, (mp.mpf('1.7'),mp.mpf('2.0')))
    M = (mean[2]-mean[0])/(2*(xp(h,prod[2])-xp(h,prod[0])))
    rs = [2*M*h/(h-p) for p in prod]
    bs = [f/mp.sqrt(h) for f in fav]
    return M, rs, bs, half


def clock(m, geom, side, nodes):
    M, rs, bs, half = geom
    gap = M-m
    p = 2*(side+1)  # x = n for the inner pair, n squared for the outer
    r0,r1 = rs[side:side+2]
    b0,b1 = bs[side:side+2]
    def density(r, b):
        return 2*gap/(r*r*(mp.sqrt(b*b+2*gap/r)+b))
    rho0,rho1 = density(r0,b0),density(r1,b1)
    def value(t):
        r = r0+(r1-r0)*t
        weight = (r**(-p)-r0**(-p))/(r1**(-p)-r0**(-p))
        energy = r*r*(rho0+weight*(rho1-rho0))
        boost = gap/energy-energy/(2*r)
        lapse = 1-2*M/r
        return boost/(lapse*mp.sqrt(boost*boost-lapse))
    return (r1-r0)*mp.fsum(w*value(t) for t,w in nodes)-(half[side+1]-half[side])


def evaluate(order):
    x,w = mp.gauss_quadrature(order,'legendre')
    nodes = [((t+1)/2, v/2) for t,v in zip(x,w)]
    geom = calibration(raw)
    eps = direction_step
    grads = []
    for side in (0,1):
        m = mp.findroot(lambda trial:clock(trial,geom,side,nodes),
                        (reference_mass,reference_mass+mp.mpf('1e-6')))
        derivative = mp.im(clock(m+mp.j*eps,geom,side,nodes))/eps
        gradient = []
        for k in range(len(raw)):
            y = list(raw)
            y[k] += mp.j*eps
            gradient.append(-mp.im(clock(m,calibration(y),side,nodes))/(eps*derivative))
        norm = sum(abs(v) for v in gradient)
        print('order, cell, central chord root, dF/dgap, raw mass bound gradient 1-norm:',
              order,side,*(mp.nstr(v,19) for v in (m,-derivative,norm)),flush=True)
        assert derivative>0
        # The original receiver's common time shift changes neither root.
        assert abs(sum(gradient[k] for k in (0,2,4,6,8,10)))<mp.mpf('1e-36')
        grads.append((m,gradient))
    return grads


if __name__=='__main__':
    coarse = evaluate(32)
    fine = evaluate(48)
    assert all(abs(m1-m2)<mp.mpf('1e-19') and
               max(abs(g-h) for g,h in zip(g1,g2))<mp.mpf('1e-12')
               for (m1,g1),(m2,g2) in zip(coarse,fine))
    norm_sum = sum(abs(v) for _,g in fine for v in g)
    print('sum of two box sensitivity coefficients:',mp.nstr(norm_sum,20))
    for eps in map(mp.mpf,['2e-12','1.02e-10','1.0002e-8']):
        pred = fine[1][0]-fine[0][0]+eps*norm_sum
        print('epsilon and linearized outer width about rounded record:',mp.nstr(eps,9),mp.nstr(pred,18))
