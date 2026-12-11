"""Time-domain comparison for smooth constitutive alternatives independent of the extremal flight formulas."""
import csv,math,sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from flint import arb as F
from critical_survival import Survival
from early_arrival import Earliest
from survival_replay import prepare
import mpmath as mp

def bump(x):
    if not 0<x<1:return 0.
    return 16*x*x*(1-x)*(1-x)

def evolve(parts,inner,r,mi,mo,S0,P0,step):
    L=2*math.log(1/r)
    def eos(R):
        ell=-2*math.log(R)
        if ell<=L:
            return 1-sum(amp*bump((ell-start)/w) for start,w,amp in parts)
        z=(ell-L)/.04
        blend=0. if z<=0 else 1. if z>=1 else z*z*(3-2*z)
        return 1-(1-inner)*blend
    gap=mo-mi
    v=-math.sqrt((gap/S0+S0/2)**2-1+2*mi)
    def rhs(t,z):
        R,V,s,p,J=z
        E=s*R*R
        bm=gap/E+E/(2*R)
        be=gap/E-E/(2*R)
        # Differentiate bm^2 = 1-2m/R+Rdot^2, using E'=-2Rp (4pi absorbed).
        ep=-2*R*p
        dv=bm*(-gap*ep/(E*E)+ep/(2*R)-E/(2*R*R))-mi/(R*R)
        cs=eos(R)
        ds=-2*V*(s+p)/R
        return (V,dv,ds,cs*ds,-2*V*(1-cs)/R if R>=r else 0.)
    def arrive(t,z):return z[0]-.62
    arrive.direction=-1;arrive.terminal=True
    sol=solve_ivp(rhs,(0,45),(1,v,S0,P0,0.),rtol=1e-11,atol=2e-13,
                  max_step=step,method='DOP853',events=arrive)
    assert sol.success and len(sol.t_events[0])==1 and max(sol.y[1])<0
    R,V,s,p,j=sol.y;E=s*R*R
    bm=np.sqrt(1-2*mi/R+V*V)
    bp=np.sqrt(1-2*mo/R+V*V)
    residual=max(abs(bm-bp-E/R))
    assert min(bp)>0 and residual<5e-11 and min(s+p)>0
    return sol.t_events[0][0],j[-1],residual

def families(j,L):
    # The unit bump has integral 8/15. A whole layer or two disjoint layers have the requested area.
    for a in (0.,.15,.5,.85,1.):
        for mult in (2.0,4.0,8.0):
            w=mult*j
            yield 'single',a,mult,[(a*(L-w),w,15/(8*mult))]
    for a in (.05,.45,.85):
        w=2*j
        yield 'split',a,2.,[(a*(L/2-w),w,15/32),(L/2+(1-a)*(L/2-w),w,15/32)]

def main(fn,out,values):
    mp.mp.dps=55
    A,B,mi,mo,r=map(float,prepare());L=2*math.log(1/r)
    early,late=Earliest(fn),Survival(fn)
    with open(out,'x',newline='') as f:
        rows=csv.writer(f)
        rows.writerow(['j','shape','placement','width_factor','inner_cs2','time_coarse','time_fine','j_measured','signed_residual'])
        for txt in values:
            j=float(txt)
            lower,upper=early.flight(F(txt),128),late.flight(F(txt),128)
            times=[];diffs=[];res=[];jerr=[]
            for mode,pos,wf,parts in families(j,L):
                assert all(0<=a<=1 and 0<=z and z+w<=L+1e-14 for z,w,a in parts)
                for inner in (0.,.5,1.):
                    results=[evolve(parts,inner,r,mi,mo,A+B,B-A,dt) for dt in (.016,.008)]
                    (tc,jc,rc),(tf,jf,rf)=results
                    dt=abs(tc-tf);dj=abs(jf-j)
                    assert dt<2e-5 and dj<2e-9,(txt,mode,pos,wf,inner,results)
                    assert lower < F(tf)-F('.00002') and upper>F(tf)+F('.00002'),(j,tf,lower,upper)
                    times.append(tf);diffs.append(dt);res.append(max(rc,rf));jerr.append(dj)
                    rows.writerow([txt,mode,pos,wf,inner,tc,tf,jf,max(rc,rf)])
                    f.flush()
            print('J, law count, directed outer bounds, sampled event range, worst resolution change, signed residual, J residual',
                  txt,len(times),lower.str(8),upper.str(8),min(times),max(times),max(diffs),max(res),max(jerr))
    print('PASS smooth causal alternatives in independently integrated radial equations; sampled time-domain validation')
if __name__=='__main__':main(sys.argv[1],sys.argv[2],sys.argv[3:])
