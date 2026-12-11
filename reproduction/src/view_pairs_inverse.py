"""Invert finite paired line values from two known fixed directions. No source masses, radius or rest scale."""
from flint import arb as F,ctx
import json,sys,math
from pathlib import Path
ctx.prec=220
one=F(1)
def band(x):return F(0,abs(x).upper())
def ends(x):return [x.lower().str(23),x.upper().str(23)]
# Positive Bernstein expansion of the exact bending integral, independent of the forward quadrature.
def coeffs(n):
    b=F(math.factorial(n))*math.factorial(2*n)/math.factorial(3*n+1)
    v=[b]
    for j in range(1,n+1):v.append(v[-1]*(2*n+j)/j)
    return v
weights=[coeffs(n) for n in range(37)]
def angle(mu,chi):
    s2=1-chi**2;f=1-mu
    max_y=one if mu<F(2)/3 else 2/(3*mu)
    peak=s2/f*max_y**2*(1-mu*max_y)
    assert peak<1,(mu,chi,peak)
    total=F(0);power=one
    for n,weights_n in enumerate(weights):
        moment=F(0)
        for w in reversed(weights_n):moment=moment*f+w
        total+=power*moment
        power*=s2/f*(2*n+1)/(2*n+2)
    return (s2/f).sqrt()*(total+F(0).union((peak**len(weights)/(1-peak)).upper()))
def compact(psi,chi):
    def sol(p,c):
        lo,hi=F(0),F('.85')
        assert angle(lo,c)<p<angle(hi,c)
        for _ in range(77):
            mid=(lo+hi)/2;ang=angle(mid,c)
            if ang<p:lo=mid
            elif ang>p:hi=mid
            else:break
        return lo.union(hi)
    return sol(psi.lower(),chi.lower()).union(sol(psi.upper(),chi.upper()))
def infer(d,da,extra):
    num=d['unit'];err=F(d['frequency_error'])+F(extra)
    stamp=F(d['timing_error'])+F(extra)
    psi=F(d['angle'])+band(F(da))
    mu=[];contrast=[];arrival=[];adjust=[]
    for tag in d['tags']:
        v=[]
        for ch in tag:
            t0=F(ch[0][0])/num+band(stamp);t1=F(ch[1][0])/num+band(stamp)
            f0=F(ch[0][1])/num+band(err);f1=F(ch[1][1])/num+band(err)
            v.append((f1-f0)/(f1+f0))
            adjust.append((t1-t0)/2)
        assert adjust[-1].overlaps(adjust[-2]),'two directions tag different emission time'
        c=v[1]/v[0];assert 0<c<1
        mu.append(compact(psi,c));contrast.append(v[0])
        arrival.append((F(tag[0][0][0])+F(tag[0][1][0]))/(2*num)+band(stamp))
    a,b=mu;dx=arrival[0]-arrival[1]
    assert a>b and dx>0
    coef=1/b-1/a+(a*(1-b)/(b*(1-a))).log()
    M=dx/(2*coef);r=[2*M/k for k in mu]
    assert r[0]<r[1]
    den=F(d['surface_density_at_first_tag_times_4pi'])/num+band(F(d['density_error']))
    E0=den*r[0]**2;bp=[((1-k)/(1-w*w)).sqrt() for k,w in zip(mu,contrast)]
    gap=E0*(bp[0]+E0/(2*r[0]));m=M-gap
    bm=(bp[1]**2+2*gap/r[1]).sqrt()
    E1=2*gap/(bp[1]+bm)
    pr=(E0-E1)/(r[1]**2-r[0]**2)
    print('angle and line errors, exterior mass, radii, interior mass and area mean of 4pi pressure:',da,extra,
          [z.str(9) for z in [M,*r,m,pr]],'relative M width',float(2*M.rad()/M.mid()))
    return dict(M=ends(M),m=ends(m),R=[ends(z) for z in r],area_pressure=ends(pr))
def run(file,dest):
    d=json.loads(Path(file).read_text());reports={}
    for label,da,e in [('nominal','0','0'),('direction_error','.0001','0'),('larger_noise','0','1e-6')]:
        reports[label]=infer(d,da,e)
    with (Path(dest)/'inferred.json').open('x') as f:json.dump(reports,f)
    print('PASS inversion of two tag pairs from two directions, with separate density anchor downstream')
if __name__=='__main__':run(*sys.argv[1:])
