"""Localized strictly causal density perturbations with order-h pressure and order-h^2 line changes."""
import sys,math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator
from flint import arb as F,arb_series as S
from line_scale_alias import M,m,reference,gamma,h0,e0,one,u
from flux_cover import cells

def run(widths):
    mo,mi=float(M),float(m)
    center=.91;coefficient=.016
    def rho(R):
        return float(e0)+float(h0)*((1/(R*R))**(1+float(gamma))-1)/(1+float(gamma))
    def baseline(R):
        E=R*R*rho(R);bp=(mo-mi)/E-E/(2*R)
        return bp-math.sqrt(bp*bp-1+2*mo/R)
    def solve(gs,h):
        def rhs(t,y):
            r=y[0];g=gs(r)
            return [(g*g-1+2*mo/r)/2]
        def stop(t,y):return y[0]-.85
        stop.terminal=True;stop.direction=-1
        sol=solve_ivp(rhs,(0,5),[1.],events=stop,rtol=1e-12,atol=1e-14,
                      method='DOP853',max_step=h*.5,dense_output=True)
        assert sol.success and len(sol.t_events[0])==1
        return sol
    norms=[]
    for txt in widths:
        w=F(txt);h=float(w)
        lb=one;ub=F(0)
        # Take derivatives in the scaled variable t, where the support has fixed width.
        for y in cells('-1','1',1024):
            t=S([y,one],prec=3);r=F('.91')+w*t
            base=e0+h0*((1/(r*r))**(1+gamma)-1)/(1+gamma)
            sig=base+F('.016')*w*w*(1-t*t)**4
            cs=-(3*sig[1]+2*r[0]*sig[2]/w)/(2*sig[1])
            assert 0<cs<1,(txt,y,cs)
            lb=min(lb,cs.lower());ub=max(ub,cs.upper())
        def pert(R):
            y=(R-center)/h
            d=coefficient*h*h*(1-y*y)**4 if abs(y)<1 else 0.
            E=R*R*(rho(R)+d)
            bp=(mo-mi)/E-E/(2*R)
            return bp-math.sqrt(bp*bp-1+2*mo/R)
        ref=solve(baseline,h);alt=solve(pert,h)
        end=min(ref.t[-1],alt.t[-1]);tt=np.linspace(0,end,10001)
        x=ref.sol(tt)[0];y=alt.sol(tt)[0]
        diff=max(abs(baseline(float(a))-pert(float(b))) for a,b in zip(x,y))
        z=np.linspace(-1,1,1001);R=center+h*z
        delta=coefficient*h*h*(1-z*z)**4
        d=coefficient*h*(-8*z)*(1-z*z)**3
        dp=max(abs(-delta-R*d/2))
        nr=diff/h**2;pr=dp/h
        norms.append((nr,pr))
        print('width, causal derivative enclosure, peak line discrepancy/h^2, peak 4pi pressure discrepancy/h',txt,lb.str(9),ub.str(9),nr,pr)
    assert max(x for x,y in norms)/min(x for x,y in norms)<1.15
    assert max(y for x,y in norms)/min(y for x,y in norms)<1.1
    print('PASS localized strictly causal material perturbations and same-receiver-time sharpness example')
if __name__=='__main__':run(sys.argv[1:])
