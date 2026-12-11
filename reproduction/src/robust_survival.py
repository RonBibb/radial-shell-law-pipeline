"""Directed finite waiting caps at the worst physical source corner, including the displaced saddle."""
import sys
from math import comb
from flint import arb as F
from survival_uncertain import worst_support,find_floor,midroot,gap_mid
from critical_survival import Survival
from kinetic_certificate import one,A,C,stiff,panel_integral

def integral(fn,end,density):
    return panel_integral(fn,F(0),end,max(32,int(float(end)*density)+1))
def robust_clock(c,J,s,x,density):
    r=c.r;b=r*(J/2).exp();h=b-r;rho=(b+r)/b**2
    peak=midroot(c,J,s,x)
    gap=gap_mid(peak,c,J,s,x)
    assert gap>0,(J,gap)
    ds=s-c.s;dx=x-c.X
    def kernel(R,E,EU):
        return one-c.s/R-(EU*EU+E*E)/(4*R*R)
    def outer(t):
        L=h*t.exp();R=r+L;E=stiff(R)
        return E/(c.K(R)+(dx+ds*E*E/R)/(L*L)).sqrt()
    def inner(t):
        ep=t.exp();em=(-t).exp();L=h*ep;R=r-h*(ep-1)
        u=1-em;v=rho*em
        dE=C*(v*u*(r+R)*(r*r+R*R)+v*v*R**4)/(R*R*r**4)
        EU=stiff(R);E=EU-L*L*dE
        B=u*u*c.K(R)+dE*(EU+E)*kernel(R,E,EU)+(dx+ds*E*E/R)/(L*L)
        return E/B.sqrt()
    t0=A-C/b**4;t1=2*C/b**2
    pol=[F(0) for _ in range(9)]
    pol[2]=x-gap
    for i in range(3):
        k=2*i
        cv=comb(2,i)*t0**i*t1**(2-i)
        pol[k+2]-=cv;pol[k+1]+=s*cv
    for i in range(5):pol[2*i]+=comb(4,i)*t0**i*t1**(4-i)/4
    co=[sum(pol[k]*comb(k,i)*peak**(k-i) for k in range(i,9)) for i in range(2,9)]
    def G(R):
        z=R-peak;v=co[-1]
        for a in reversed(co[:-1]):v=v*z+a
        return v/(R*R)
    G0=G(peak);base=(gap/G0).sqrt()
    def middle(width,sign):
        def fn(t):
            ep=t.exp();em=(-t).exp();sh=(ep-em)/2;ch=(ep+em)/2
            R=peak+sign*base*sh
            return (t0*R*R+t1)/(G0/(ch*ch)+G(R)*(sh/ch)*(sh/ch)).sqrt()
        return integral(fn,(width/base).asinh(),density)
    return (integral(outer,((one-r)/h).log(),density)+integral(inner,(one+(r-c.a)/h).log(),density)
        +middle(peak-r,-1)+middle(b-peak,1))
def run(fn,dd,de,targets):
    case=Survival(fn)
    _,_,s,x,_=worst_support(case,F(dd),F(de))
    floor=find_floor(case,s,x)
    for tstr in targets:
        target=F(tstr);lo=floor.lower();hi=F('.015')
        assert robust_clock(case,hi,s,x,96)<target
        examples=[]
        for _ in range(40):
            j=(lo+hi)/2
            clock=robust_clock(case,j,s,x,96)
            if not clock.is_finite() or clock.contains(target):
                clock=robust_clock(case,j,s,x,256)
            assert clock.is_finite(),(j,clock)
            if clock>target:lo=j
            elif clock<target:hi=j
            else:break
            if hi/lo-1<F('.00002'):break
        assert hi/lo-1<F('.0001')
        print('delta error, eta error, finite wait, sharp J bracket, infinite-wait floor',dd,de,tstr,lo.str(14),hi.str(14),floor.str(14))
    print('PASS finite physical-error survival bounds with relocated regularized saddle')
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4:])
