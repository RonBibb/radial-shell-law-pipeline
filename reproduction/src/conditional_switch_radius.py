"""Conditional switch-radius enclosure from the *unmarked* four-pair file.

Applies only to an exact two-phase law, stiff on the outer flank and soft on
the inner, with one intervening switch. The mass inputs come from the
unconditional clock tests in four_pair_switch.py, in the full causal class.
"""
import json, sys
from pathlib import Path
from flint import arb, arb_series, ctx
from causal_tags_inverse import optical_geometry, records, K, rad
from causal_correlated import normalized
from four_pair_switch import bounds

def calibrate(raw,extra):
    data=records(raw,arb(extra))
    p=[x[2] for x in data]
    mean=[(arb(row['pair'][0][1])+row['pair'][1][1])/(2*raw['unit'])+rad(arb(raw['frequency_error'])+extra) for row in raw['tags']]
    cs=[optical_geometry(None,[data[i] for i in (0,j,3)],0)[2]**2 for j in (1,2)]
    assert cs[0].overlaps(cs[1])
    return [cs[0].intersection(cs[1]),data[-1][0]-data[0][0]]+p+mean

def radius(params):
    m,h,span,*data=params
    p=data[:4];mean=data[4:]
    M=span/(2*K(h,p[0],p[3]))
    n,y=normalized(h,1-m/M,p,mean)
    v=(y[0]-y[1])/(n[0]-n[1])
    stiff=(y[2]-y[3])/(n[2]**2-n[3]**2)
    return 2*M*h*(2*stiff/v).sqrt()

def locate(file,extra):
    lo,hi=bounds(file,str(extra))
    params=[lo.union(hi)]+calibrate(json.loads(file.read_text()),arb(extra))
    # Center around the full measurement box, retaining common calibration.
    enc=radius([v.mid() for v in params])
    for idx,x in enumerate(params):
        vals=params.copy()
        vals[idx]=arb_series([x,1],prec=2)
        enc+=radius(vals)[1]*rad(x.rad())
    return lo,hi,enc

if __name__=='__main__':
    ctx.prec=192
    for e in ('0','1e-8'):
        l,h,r=locate(Path(sys.argv[1]),e)
        print('Extra',e,'mass width',(h-l).str(10),'conditional switch radius limits',r.lower().str(15),r.upper().str(15),flush=True)
