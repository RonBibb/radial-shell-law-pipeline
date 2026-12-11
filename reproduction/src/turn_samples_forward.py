"""Independently propagate a strictly causal magnetic shell outward from its simple inner turn in proper time."""
from flint import arb as F,arb_series as S,ctx
from kinetic_certificate import e0,u,m,M,one
from flux_cover import energy
from pathlib import Path
import json,sys
ctx.prec=220
ctx.cap=14
cinit=F('.99')

def acceleration(R):
    # Written in terms of the state and material pressure, without a numerical spectral derivative.
    s=1/R**2;den=(cinit+(1-cinit)*s*s).sqrt();h=e0*(1+u/2)*s*s/den
    E=energy(R,cinit);p=h-E/(R*R);Er=-2*R*p;gap=M-m
    bp=gap/E-E/(2*R)
    return bp*(-gap*Er/E**2-Er/(2*R)+E/(2*R**2))-M/R**2

def Q(R):
    E=energy(R,cinit);return ((M-m)/E-E/(2*R))**2-1+2*M/R

def turn():
    lo,hi=F('.66'),F('.75')
    assert Q(lo)<0<Q(hi)
    for i in range(178):
        z=(lo+hi)/2;v=Q(z)
        if v<0:lo=z
        elif v>0:hi=z
        else:break
    R=lo.union(hi)
    assert R.rad()<F('1e-39') and acceleration(R)>0
    return R

def coefficients(r,v,order):
    a,b=[r],[v]
    for i in range(order):
        R=S(a,prec=order+1)
        a.append(b[i]/(i+1));b.append(acceleration(R)[i]/(i+1))
    return a,b

def step(r,v,dt):
    # A priori Taylor tube; selected trajectory remains inside the bounds by continuity.
    R=r.union(r+dt*(v+dt)); V=v.union(v+dt)
    assert acceleration(R)>0 and acceleration(R)<1
    rr,vv=coefficients(R,V,8);at,bt=coefficients(r,v,7)
    def evaluate(cs,bound):
        out=bound
        for val in reversed(cs):out=out*dt+val
        return out
    return evaluate(at,rr[8]),evaluate(bt,vv[8])

def run(folder):
    folder=Path(folder);rt=turn();g0=(1-2*M/rt).sqrt()
    cturn=cinit/(cinit+(1-cinit)/rt**4)
    cases=[]
    for eps,h in [('1e-7','.04'),('1e-9','.02'),('1e-11','.008'),('1e-13','.0032'),('1e-15','.00125')]:
        dt=F(h)/16;R=rt;V=F(0);lines=[g0]
        for i in range(32):
            R,V=step(R,V,dt)
            if i in (15,31):
                B=(1-2*M/R+V*V).sqrt();lines.extend([B-V,B+V])
        ticks=[];scale=10**20
        for i,g in enumerate(lines):
            move=F(eps)*F([11,-37,29,41,-17][i])/64
            k=int(round(float((g+move)*scale))) if F(eps)>F('1e-14') else int((g+move).mid().fmpq()*scale)
            observed=F(k)/scale
            assert abs(observed-g)<F(eps),(eps,i,g,observed)
            ticks.append(k)
        cases.append({'eps':eps,'h':h,'scale':scale,'ticks':ticks})
    with (folder/'observed.json').open('x') as f:
        json.dump({'pre':['.01','.1'],'m':m.str(42),'M':M.str(42),'b':'1','Kc':'8','cases':cases},f)
    with (folder/'truth.json').open('x') as f:json.dump({'r':rt.str(35),'c':cturn.str(34),'a':acceleration(rt).str(33)},f)
    print('turn radius and true c, acceleration, labelled frequencies per noise level',rt.str(15),cturn.str(15),acceleration(rt).str(15),len(lines))
    print('PASS interval Taylor propagation of signed line pairs from a strict transparent preparation')
if __name__=='__main__':run(sys.argv[1])
