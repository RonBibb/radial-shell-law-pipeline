"""Conservative two-sided mass bound using only three registered optical pairs.
Run alongside causal_tags_inverse.py, causal_correlated.py and kinetic_certificate.py.
Reported half-durations and all inferred quantities are in launch-radius units.
"""
import json
import sys
from pathlib import Path
from flint import arb, arb_series, ctx
from causal_tags_inverse import optical_geometry, records, rad, K
from causal_correlated import normalized
from kinetic_certificate import panel_integral


def kernel(trial, params, indices, power):
    h, p0, p1, p2, s0, s1, s2, span = params
    mass = span/(2*K(h,p0,p2))
    q = 1-trial/mass
    i,j = indices
    pp = [p0,p1,p2]
    av = [s0,s1,s2]
    a, b = pp[i], pp[j]
    N,Y = normalized(h,q,[a,b],[av[i],av[j]])
    def evaluate(t):
        p = a+(b-a)*t
        x = h-p
        n = x*x
        weight=t*(2*h-p-a)/(2*h-b-a)
        if power==2:
            weight*= (n+N[0])/(N[1]+N[0])
        y = Y[0]+weight*(Y[1]-Y[0])
        boost = (n/y-q*y/x)/(2*h.sqrt())
        lapse=p/h
        return 2*mass*h*(b-a)*boost/(n*lapse*(boost**2-lapse).sqrt())
    return evaluate


def clock_bound(trial, params, indices, power, panels):
    center = [v.mid() for v in params]
    time = panel_integral(kernel(trial,center,indices,power),arb(0),arb(1),panels)
    for k, v in enumerate(params):
        coords = params.copy()
        coords[k] = arb_series([v,1],prec=2)
        value = kernel(trial,coords,indices,power)
        derivative = arb(0)
        for j in range(panels):
            cell = (arb(j)/panels).union(arb(j+1)/panels)
            d = value(cell)
            # Failure of branch regularity or a zero energy would invalidate
            # evaluation. The optical calibration gives positive endpoint boosts.
            constant = d[0] if isinstance(d,arb_series) else d
            assert constant.is_finite() and constant>0
            derivative += d[1] if isinstance(d,arb_series) else 0
        time += (derivative/panels)*rad(v.rad())
    return time


def prepare(path, extra):
    raw=json.loads(Path(path).read_text())
    assert len(raw['tags'])==3 and all(set(tag)=={'pair'} for tag in raw['tags'])
    extra,unit=arb(extra),arb(raw['unit'])
    data=records(raw,extra)
    mass,radii,carrier=optical_geometry(None,data,0)
    eps_f=arb(raw['frequency_error'])+extra
    eps_t=arb(raw['timing_error'])+extra
    means=[(arb(tag['pair'][0][1])+tag['pair'][1][1])/(2*unit)+rad(eps_f) for tag in raw['tags']]
    halves=[(arb(tag['pair'][1][0])-tag['pair'][0][0])/(2*unit)+rad(eps_t) for tag in raw['tags']]
    params=[carrier**2]+[z[2] for z in data]+means+[data[-1][0]-data[0][0]]
    return mass, params, [halves[i+1]-halves[i] for i in (0,1)]


def certified_cut(params, measured, mass, side, panels):
    """Only a successful, strictly separated duration can set a cut."""
    if side==0:
        chord=clock_bound(mass,params,(0,1),1,panels)
        return measured[0]-chord
    chord=clock_bound(mass,params,(1,2),2,panels)
    return chord-measured[1]


def search(path,extra,panels=512,steps=29):
    mass,params,measured=prepare(path,extra)
    # Find witnesses to both exclusions from the optical exterior mass alone.
    # Undecided comparisons improve neither cut. Bisection is a search
    # strategy; the two successful clock inequalities certify the full tails.
    seed_lo=arb(0)
    seed_hi=mass.lower()*63/64
    result=[]
    for side in (0,1):
        known,other=(seed_lo,seed_hi) if side==0 else (seed_hi,seed_lo)
        assert certified_cut(params,measured,known,side,panels)>0
        for _ in range(steps):
            proposal=(known+other)/2
            if certified_cut(params,measured,proposal,side,panels)>0:
                known=proposal
            else:
                other=proposal
        result.append(known)
    assert result[0]<result[1]
    return result


if __name__=='__main__':
    ctx.prec=192
    for eps in ['0','1e-10','1e-8']:
        lo,hi=search(sys.argv[1],eps)
        print('Added per-reading error:',eps)
        print('Certified lower, upper and full width:',lo.str(16),hi.str(16),(hi-lo).str(10))
    print('PASS: measured durations exclude both complete mass tails.')
