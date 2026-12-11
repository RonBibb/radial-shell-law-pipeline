"""State-dependent rest-line fluorescence in a transparent, time-reversible bona fide reflected benchmark."""
import json,sys
from pathlib import Path
from flint import arb as F,arb_series as S,ctx
from kinetic_certificate import one,e0,u,m,M
from turn_samples_forward import coefficients,turn,acceleration,cinit
from flux_cover import energy
ctx.prec=240;ctx.cap=12
unit=10**18

def H(R):
    return F('1.1')+F('.18')*((R-F('.71'))*14).sin()+F('.3')*(1-R)
def G(r,v,sign):
    return (1-2*M/r+v*v).sqrt()+sign*v

def branch(n,sgn):
    dt=F('2')/n;rt=turn();r=rt;v=F(0);T=F(0);rows=[];maxerr=F(0);maxslope=F(0)
    last=False
    while True:
        g=G(r,v,sgn);f=H(r)*g
        t=int(round(float(sgn*T)*unit));k=int(round(float(f)*unit))
        rows.append((t,k,abs(T-sgn*F(t)/unit).upper(),abs(f-F(k)/unit).upper()))
        if last:break
        R=r+F(0).union(dt)*(v+F(0,dt));V=v+F(0,dt)
        assert abs(acceleration(R))<1 and R>F('.65') and R<F('1.001')
        mu=F('.168');dust=(m-F('.01'))/mu-mu/(2*R)
        assert dust>(1-2*m/R+V*V).sqrt() and G(R,V,sgn)>0
        rc,vc=coefficients(r,v,6);rb,vb=coefficients(R,V,7)
        def eval_var(cs,end,step):
            z=end
            for val in reversed(cs[1:]):z=z*step+val
            return cs[0]+z*step
        rn=eval_var(rc,rb[7],dt)
        h=dt
        if rn>1:
            assert v>0
            lo,hi=F(0),dt
            for i in range(90):
                z=(lo+hi)/2
                rr=eval_var(rc,rb[7],z)
                if rr>1:hi=z
                elif rr<1:lo=z
                else:break
            h=lo.union(hi);last=True
        R0=S(rc,prec=7);v0=S(vc,prec=7);gu=1/G(R0,v0,sgn)
        Rb=S(rb,prec=7);Vb=S(vb,prec=7);gb=G(Rb,Vb,sgn);ub=1/gb
        cu=[T]+[gu[i]/(i+1) for i in range(6)]
        T=eval_var(cu,ub[6]/7,h)
        r=one if last else rn;v=eval_var(vc,vb[7],h)
        sgnline=H(Rb)*gb
        fu=abs(gb[0]*sgnline[1]).upper()
        fuu=abs(gb[0]*(gb[1]*sgnline[1]+2*gb[0]*sgnline[2])).upper()
        maxslope=max(maxslope,fu)
        maxerr=max(maxerr,(fuu*(h/gb[0])**2/8).upper())
        assert len(rows)<n*4
    point=max(fg+maxslope*tu for t,f,tu,fg in rows)
    stamp=max(tu for t,f,tu,fg in rows)
    print('phase, nodes, receiver span, largest continuous interpolation error and time rounding',sgn,len(rows),T.str(12),maxerr.str(8),stamp.str(8))
    return [(a,b) for a,b,_,_ in rows],(maxerr+2*point).upper(),stamp

def run(out,n):
    dest=Path(out);ng,e,tn=branch(n+73,-1);pg,f,tp=branch(n,1)
    rows=list(reversed(ng))+pg[1:];rt=turn();truth=[]
    for r in (F('.70'),F('.75'),F('.80'),F('.88'),F('.95'),one):
        E=energy(r,cinit);den=(cinit+(1-cinit)/r**4).sqrt()
        p=e0*(1+u/2)/r**4/den-E/r**2
        truth.append([r.str(24),H(r).str(24),p.str(24)])
    with (dest/'observed.json').open('x') as t:
        json.dump({'scale':unit,'samples':rows,'turn_tick':0,'uniform_error':max(e,f).upper().str(16),
                   'stamp_error':max(tn,tp).upper().str(14),'pre':['.01','.1'],'launch_radius':'1',
                   'delta_range':['.15','.19'],'eta_range':['.8','1.2']},t)
    with (dest/'truth.json').open('x') as t:
        json.dump({'m':m.str(30),'M':M.str(30),'rt':rt.str(30),'rows':truth},t)
    print('true relative rest scale from turning point to launch and peak near .82',H(rt).str(12),H(one).str(12),H(F('.82')).str(12))
    print('PASS full incoming launch and outgoing return records with reversible state-dependent emission calibration')
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]))
