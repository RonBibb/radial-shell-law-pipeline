"""Joint optical source monotonicity along all latest profiles up to a requested deficit."""
from flint import arb as F
from kinetic_certificate import a0,b0,m0,M0,A,C,stiff,one
from flux_cover import cells,energy
from critical_survival import Survival
from survival_uncertain import corner
import sys


def last_energy(R,c,J):
    r=c.r;b=r*(J/2).exp();q=(-J).exp();vals=[]
    if not R.upper()<b.lower():vals.append(stiff(R))
    if not (R.upper()<r.lower() or R.lower()>b.upper()):
        vals.append((A-C/b**4)*R*R+2*C/b**2)
    if not R.lower()>r.upper():vals.append((A+C*q*(1-q)/r**4)*R**2+C*q/R**2)
    out=vals[0]
    for v in vals[1:]:out=out.union(v)
    return out


def derivative(c,R,lo,d,eta):
    m=m0+a0/b0*d+(a0/b0-1)*d**2*eta/2;M=M0+d;gap=M-m
    D=a0/b0+(a0/b0-1)*d*eta;f=1-2*M/R
    q=((gap/lo+lo/(2*R))**2-1+2*m/R).upper()
    q=q if q>0 else F(0)
    dd=(1+D)/R-2*gap*(D-1)/lo**2
    reciprocal=(q+(q*q+f*q).sqrt())/f
    return dd-2*reciprocal**2/R

def verify(c,J,dd,de,steps):
    dlo,elo,_,_=corner(c,dd,de,-1);dhi,ehi,_,_=corner(c,dd,de,1)
    d=dlo.union(dhi);e=elo.union(ehi)
    bound=F(1000);where=None
    for R in cells('.62','1',steps):
        E=last_energy(R,c,J)
        safe=derivative(c,R,E,d,e)
        if safe.lower()<bound:bound=safe.lower();where=R
    print('j upper, optical monotonicity margin over guarded latest source profiles, cell of smallest enclosure',J.str(8),bound.str(9),where.str(8))
    assert bound>0,(J,bound,where)
    # A different, strictly causal material can have the opposite local sign.
    R=c.a;E=energy(R,F('.65'));delta=(dlo+dhi)/2;eta=(elo+ehi)/2
    m=m0+a0/b0*delta+(a0/b0-1)*delta**2*eta/2;M=M0+delta;gap=M-m
    f=1-2*M/R;Q=(gap/E+E/(2*R))**2-1+2*m/R
    mp=a0/b0+(a0/b0-1)*delta*eta
    val=(1+mp)/R-2*gap*(mp-1)/E**2-2*(Q+(Q*Q+f*Q).sqrt())**2/(R*f*f)
    print('comparison: c0=.65 action, local source derivative combination at inner face',val.str(11))
    return bound
def main(file,J,de,ee,steps):
    verify(Survival(file),F(J),F(de),F(ee),int(steps))
    print('PASS simultaneous speed/lapse monotonicity at fixed material on the latest-curve family')
if __name__=='__main__':main(*sys.argv[1:])
