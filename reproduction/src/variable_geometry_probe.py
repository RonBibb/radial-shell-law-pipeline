"""Probe the tangent cone of the *same full* optical data at a causal-saturated reference without radius or carrier anchors."""
import numpy as np
from scipy.optimize import linprog
from flint import arb as F,arb_series as S,ctx
from causal_tags_forward import M,m,one,B,state
ctx.prec=240
def geometry(r,M1,b1):
    # Direct interval bisection of areal radius for the measured tortoise difference.
    x=1-r+2*M*((1-2*M)/(r-2*M)).log()
    lo=2*M1+F('.000001');hi=b1+F('.00001')
    for _ in range(110):
        mid=(lo+hi)/2
        v=b1-mid+2*M1*((b1-2*M1)/(mid-2*M1)).log()-x
        if v>0:lo=mid
        elif v<0:hi=mid
        else:break
    return lo.union(hi)
def candidate(r,s,k,M1,m1):
    # J = dRref/dRalt along a common measured X; J' differentiates w.r.t. the new radius.
    f=1-2*M/r;g=1-2*M1/s;J=f/g
    Jprime=J*(2*M/r**2-2*M1/s**2)/g
    rj=S([r,J,Jprime/2],prec=3);sj=S([s,one],prec=3)
    ref=B(rj,k)
    bj=ref*((1-2*M1/sj)/(1-2*M/rj)).sqrt()
    dj=(bj*bj+2*(M1-m1)/sj).sqrt()
    ej=2*(M1-m1)/(dj+bj)
    den=ej/sj**2;p=-ej[1]/(2*s);c=(ej[1]-2*s*ej[2])*s/(2*(s*ej[1]-2*ej[0]))
    return c,p/den[0],bj[0],dj[0]
def run():
    arr=[];base=(M,one,m);step=F('1e-6')
    for low,high,k in [('.714','.84',2),('.84','.88',1),('.88','1',0)]:
        for rr in np.linspace(float(low),float(high),25):
            r=F(str(rr));v=candidate(r,r,k,M,m)[0];row=[]
            for j in range(3):
                p=list(base);p[j]+=step
                a=candidate(r,geometry(r,p[0],p[1]),k,p[0],p[2])[0]
                p=list(base);p[j]-=step
                b=candidate(r,geometry(r,p[0],p[1]),k,p[0],p[2])[0]
                row.append(float((a-b)/(2*step)))
            arr.append(row if k==1 else [-w for w in row])
    # Maximize the minimum inward causal derivative. This exploratory floating program
    # only chooses a prospective direction for a subsequent whole-interval proof.
    A=np.asarray(arr)
    sol=linprog([0,0,0,-1],A_ub=np.column_stack((-A,np.ones(len(A)))),b_ub=np.zeros(len(A)),
               bounds=[(-1,1)]*3+[(None,None)],method='highs')
    assert sol.success
    for fixed in (0,1,2):
        bounds=[(-1,1)]*3+[(None,None)]
        bounds[fixed]=(0,0)
        v=linprog([0,0,0,-1],A_ub=np.column_stack((-A,np.ones(len(A)))),b_ub=np.zeros(len(A)),bounds=bounds,method='highs')
        print('keep one M/radius/m anchor fixed',fixed,v.x)
    print('change in M, launch radius, m and smallest inward stiffness derivative:',sol.x)
    for shift in ('1e-5','.0001','.001'):
        h=F(shift);p=[b+h*F(str(x)) for b,x in zip(base,sol.x[:3])]
        out=[]
        for r,k in [(F('.72'),2),(F('.86'),1),(F('.94'),0)]:
            s=geometry(r,p[0],p[1]);out.append(candidate(r,s,k,p[0],p[2])[0].str(11))
        print('shift and three candidate sound speeds',shift,out)
    print('PASS tangent probe; no continuum-admissibility or uniqueness follows from sampling alone')
if __name__=='__main__':run()
