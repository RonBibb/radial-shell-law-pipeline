"""Remote first-arrival at the jointly certified worst physical source. Regularization follows robust_survival."""
from math import comb
import sys
import mpmath as mp
from flint import arb as F
from robust_survival import integral
from survival_uncertain import worst_support,find_floor,midroot,gap_mid
from remote_source_guard import verify
from critical_survival import Survival
from kinetic_certificate import A,C,stiff,one
from survival_replay import prepare

def remote_clock(c,J,s,x,density):
    r=c.r;b=r*(J/2).exp();h=b-r;rho=(b+r)/b**2
    peak=midroot(c,J,s,x)
    gap=gap_mid(peak,c,J,s,x)
    assert gap>0,(J,gap)
    ds=s-c.s;dx=x-c.X
    M=(s+x.sqrt())/2
    def reception(R,dR,dT):
        f=1-2*M/R
        return (dR+(dR*dR+f*dT*dT).sqrt())/f
    def kernel(R,E,EU):
        return one-c.s/R-(EU*EU+E*E)/(4*R*R)
    def outer(t):
        L=h*t.exp();R=r+L;E=stiff(R)
        return reception(R,L,E/(c.K(R)+(dx+ds*E*E/R)/(L*L)).sqrt())
    def inner(t):
        ep=t.exp();em=(-t).exp();L=h*ep;R=r-h*(ep-1)
        u=1-em;v=rho*em
        dE=C*(v*u*(r+R)*(r*r+R*R)+v*v*R**4)/(R*R*r**4)
        EU=stiff(R);E=EU-L*L*dE
        B=u*u*c.K(R)+dE*(EU+E)*kernel(R,E,EU)+(dx+ds*E*E/R)/(L*L)
        return reception(R,L,E/B.sqrt())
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
            return reception(R,base*ch,(t0*R*R+t1)/(G0/(ch*ch)+G(R)*(sh/ch)*(sh/ch)).sqrt())
        return integral(fn,(width/base).asinh(),density)
    return (integral(outer,((one-r)/h).log(),density)+integral(inner,(one+(r-c.a)/h).log(),density)
        +middle(peak-r,-1)+middle(b-peak,1))
def independent(j,dd,de):
    # Physical retarded proper increments integrated directly with unsigned
    # positive Q and an independently signed g, with no derivative factorization.
    A,B,mi,Mo,r=prepare()
    a0,b0=mp.sqrt(mp.mpf('.98')),mp.sqrt(mp.mpf('.8'))
    d=Mo-mp.mpf('.1')-dd;eta=1+de
    M=mp.mpf('.1')+d
    m=mp.mpf('.01')+a0/b0*d+(a0/b0-1)*d*d*eta/2
    t=r*mp.exp(j/2);k=mp.exp(-j)
    laws=[lambda R:(A+B*k*(1-k)/r**4)*R**2+B*k/R**2,
          lambda R:(A-B/t**4)*R**2+2*B/t**2,
          lambda R:A*R**2+B/R**2]
    ans=mp.mpf(0)
    for lo,hi,law in zip([mp.mpf('.62'),r,t],[r,t,mp.mpf(1)],laws):
        def fn(R):
            E=law(R); f=1-2*M/R
            root=(M-m)/E-E/(2*R); v=-mp.sqrt(root**2-f)
            return -1/((root+v)*v)
        ans+=mp.quad(fn,[lo,(3*lo+hi)/4,(lo+hi)/2,(lo+3*hi)/4,hi])
    return ans


def run(file,ddtxt,detxt,targets):
    mp.mp.dps=60
    c=Survival(file);dd,de=F(ddtxt),F(detxt);Jhi=F('.06')
    verify(c,Jhi,dd,de,4096)
    _,_,s,x,_=worst_support(c,dd,de);floor=find_floor(c,s,x)
    print('joint corner infinite-wait softness floor',floor.str(14))
    for txt in ('.05','.005','.004'):
        J=F(txt)
        if not J>floor:continue
        U=remote_clock(c,J,s,x,192)
        alt=independent(mp.mpf(txt),mp.mpf(ddtxt),mp.mpf(detxt))
        assert U.contains(F(mp.nstr(alt,45))) and U.rad()<F('.0001')
        print('j, regularized retarded time, direct signed independent quadrature',txt,U.str(12),mp.nstr(alt,17))
    for tag in targets:
        L=F(tag);lo=floor.lower();hi=Jhi
        assert remote_clock(c,hi,s,x,128)<L
        for _ in range(45):
            mid=(lo+hi)/2;U=remote_clock(c,mid,s,x,128)
            if U.contains(L) or not U.is_finite():U=remote_clock(c,mid,s,x,240)
            assert U.is_finite()
            if U>L:lo=mid
            elif U<L:hi=mid
            else:break
            if hi/lo-1<F('0.00003'):break
        assert hi/lo-1<F('0.0001')
        print('delta and eta errors, remote wait, certified sharp worst j bracket',ddtxt,detxt,tag,lo.str(13),hi.str(13))
    print('PASS retarded source-error caps, signed quadrature replay and actual jointly guarded attaining corner')
if __name__=='__main__':run(sys.argv[1],sys.argv[2],sys.argv[3],sys.argv[4:])
