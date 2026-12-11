"""Bind the exact xi=1 transparent preparation to an interval before headline flight checks."""
import sys,json
from pathlib import Path
from flint import arb as F
from barrier_forward import W,peak,certify_patch
from kinetic_certificate import a0,b0,m0,M0,one,stiff
from critical_survival import Survival

def residual(s):
    r=peak(s,one);x=W(r,s,one);delta=(s+x.sqrt())/2-M0
    m=(s-x.sqrt())/2
    k=a0/b0
    res=m-m0-k*delta-(k-1)*delta*delta/2
    t=stiff(r)**2/(2*r*x.sqrt())
    slope=((1+t)-(k+(k-1)*delta)*(1-t))/2
    return res,slope,r,delta

def run(table,out):
    raw=json.loads(Path(table).read_text());base=raw['s_base']
    center=F(base);radius=F('1e-42');lo=center-radius;hi=center+radius
    l,*_=residual(lo);h,*_=residual(hi)
    ss=lo.union(hi)
    _,slope,r,d=residual(ss)
    assert l<0<h and slope>0 and r.rad()<F('1e-39')
    certify_patch(ss,one)
    sr='['+base+' +/- 1e-42]'
    data={'s_base':sr,'x_denominator':1,'rows':[], 'preparation':'Exact xi=1 stiff-critical sum lies in s_base. No empirical observations.'}
    path=Path(out)
    with path.open('x') as f:json.dump(data,f,indent=2)
    ref=Survival(out)
    assert ref.s.contains(center) and ref.s.contains(lo) and ref.s.contains(hi)
    ref.guards()
    print('s interval center and half-width',base,'1e-42')
    print('source residual endpoints and derivative bound',l.str(12),h.str(12),slope.str(13))
    print('exact xi=1 saddle and impact enclosures',r.str(40),d.str(40))
    print('PASS unique exact physical source in interval and global ordinary stiff peak')
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
