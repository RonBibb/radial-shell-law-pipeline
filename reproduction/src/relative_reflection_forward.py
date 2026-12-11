"""Generate a uniformly enclosed, relatively calibrated line on unequal observer-time grids around a physical turn."""
from pathlib import Path
import json,sys
from flint import arb as F,arb_series as S
from turn_samples_forward import acceleration,turn,coefficients,m,M,one,cinit
from kinetic_certificate import e0,u
scale=10**17
k=F('1.37')

def g(r,v,sgn):
    return (1-2*M/r+v*v).sqrt()+sgn*v

def grid(T,n,sgn):
    dt=F(T)/n;rt=turn();r=rt;v=F(0);U=F(0)
    rows=[];err=F(0);bnd=F(0)
    for i in range(n+1):
        G=g(r,v,sgn)/k
        tick=int(round(float(sgn*U)*scale));freq=int(round(float(G)*scale))
        # Quantized U may move the sample slightly. Its effect is controlled below.
        tu=abs(F(tick)/scale-sgn*U).upper();fg=abs(F(freq)/scale-G).upper()
        rows.append((tick,freq,tu,fg))
        if i==n:break
        # Positive proper-time integration advances R and signed-speed magnitude
        # along both phases; U is the absolute receiver distance from its turn.
        R=r.union(r+dt*(v+dt));V=v.union(v+dt)
        assert 0<acceleration(R)<1 and R<one
        rc,vc=coefficients(r,v,6);rb,vb=coefficients(R,V,7)
        def integ_U(rr,vv):
            return 1/g(S(rr,prec=len(rr)),S(vv,prec=len(vv)),sgn)
        ui=integ_U(rc,vc);ub=integ_U(rb,vb)
        def advance(base,cs,last):
            z=last
            for a in reversed(cs):z=z*dt+a
            return base+z*dt
        r=advance(r,rc[1:],rb[7]);v=advance(v,vc[1:],vb[7])
        U=advance(U,[ui[j]/(j+1) for j in range(6)],ub[6]/7)
        # j(T)=g(T)/k, dF/dU=sgn*g*dF/dT and d²F/dU²=g*d_T(g*d_T F).
        gj=g(S(rb,prec=3),S(vb,prec=3),sgn)
        Fu=abs(gj[0]*gj[1]/k).upper()
        Fuu=abs(gj[0]*(gj[1]**2+2*gj[0]*gj[2])/k).upper()
        dU=(dt/gj[0]).upper()
        bnd=max(bnd,Fu)
        err=max(err,(Fuu*dU*dU/8).upper())
    pt=max(fg+bnd*tu for t,f,tu,fg in rows)
    e=(err+pt*2).upper()
    print('phase, steps, retarded length, radius at edge, interpolation & timestamp/rounding error',
          sgn,n,U.str(10),r.str(10),err.str(8),pt.str(6))
    assert e<F('.000001') and r>rt+F('.04')
    return [(t,f) for t,f,tu,fg in rows],e

def run(out,n):
    dest=Path(out);neg,e=grid('2.03',n+293,-1);pos,f=grid('2.15',n,1)
    rows=list(reversed(neg))+pos[1:];eps=max(e,f)
    assert all(a[0]<b[0] for a,b in zip(rows,rows[1:]))
    with (dest/'observed.json').open('x') as h:
        json.dump({'scale':scale,'samples':rows,'turn_tick':0,'uniform_error':eps.upper().str(13)},h)
    with (dest/'truth.json').open('x') as h:
        json.dump({'rest_scale':k.str(20),'M':M.str(30),'m':m.str(30),'r':turn().str(30)},h)
    print('maximum absolute error in continuous relative line',eps.str(11))
    print('PASS independent phase grids, canonical reflected ordinary material, truth withheld')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
