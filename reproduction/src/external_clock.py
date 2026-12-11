"""One remote retarded-time measurement of approach stiffness for a calibrated beacon."""
from flint import arb as F
import mpmath as mp
import sys
from kinetic_certificate import one,stiff,panel_integral
from critical_survival import Survival
from marker_design import Marker
from survival_replay import prepare
from barrier_forward import j as jets
from kinetic_certificate import C

class External(Survival):
    def __init__(self,fn):
        super().__init__(fn)
        self.M=(self.s+self.X.sqrt())/2
    def element(self,R,radial,proper):
        f=1-2*self.M/R
        return (radial+(radial*radial+f*proper*proper).sqrt())/f

def direct(j,order):
    A,B,m,M,r=prepare();z=mp.exp(-j);w=r*(mp.exp(j/2)-1);cut=r+w
    energies=[lambda R:(A+B*z*(1-z)/r**4)*R**2+B*z/R**2,
              lambda R:(A-B/cut**4)*R**2+2*B/cut**2,
              lambda R:A*R**2+B/R**2]
    points=[mp.mpf('.62'),r,cut,mp.mpf(1)];total=mp.mpf(0)
    nodes,weights=mp.gauss_quadrature(order,'legendre')
    def emit(R,E):
        e=E(R);bp=(M-m)/e-e/(2*R)
        v=-mp.sqrt(bp**2-(1-2*M/R))
        assert bp+v>0 and v<0
        return -1/((bp+v)*v)
    for lo,hi,energy in zip(points,points[1:],energies):
        grid={lo,hi};delta=w/4
        while delta<1:
            for pt in (r-delta,r+delta):
                if lo<pt<hi:grid.add(pt)
            delta*=2
        grid=sorted(grid)
        for u,v in zip(grid,grid[1:]):
            total+=(v-u)*mp.fsum(wt*emit((v+u+(v-u)*n)/2,energy) for n,wt in zip(nodes,weights))/2
    return total

def constants(c,fn):
    m=Marker(fn);r=c.r;E=stiff(r);D=r-c.s-E**2/(2*r)
    G=-jets(r,c.s,one)[2];H=8*E*D*C/r**5
    mid=E/(G+H).sqrt()*((G/H).sqrt().asinh()+(H/G).sqrt().asinh())
    inner=(2*G/(H+(G*H).sqrt())).log()/c.lam
    far=m.outerreg-panel_integral(m.regular,m.a,r,512)+((one-r)*(r-m.a)).log()/c.lam
    proper=(2/r)*(c.lam*(far+mid+inner)/2).exp()
    fs=(1-2*c.M/r).sqrt()
    def correction(R,sgn):
        E=stiff(R);K=c.K(R).sqrt();f=1-2*c.M/R;ff=f.sqrt()
        speed=sgn*(R-r)*K/E
        return (1/f-sgn*2*c.M*E/(R*r*K*ff*fs*(ff+fs))
                +speed/(f*((speed*speed+f).sqrt()+ff)))
    corr=(panel_integral(lambda R:correction(R,-1),c.a,r,512)
          +panel_integral(lambda R:correction(R,1),r,one,2048))
    rate=c.lam*fs
    pref=proper*(rate*corr/2).exp()
    return rate,corr,pref

def main(fn,targets):
    mp.mp.dps=65
    c=External(fn);p=Survival(fn);rate,corr,pref=constants(c,fn)
    red=rate/c.lam
    print('static redshift at saddle, retarded hyperbolic rate, finite delay shift, remote J prefactor',red.str(12),rate.str(12),corr.str(12),pref.str(12))
    for txt in ('.1','.01','1e-4','1e-8'):
        j=F(txt);U=c.flight(j,160);T=p.flight(j,160)
        replay=direct(mp.mpf(txt),24)
        assert U.contains(F(mp.nstr(replay,48))) and U.rad()<F('.00003') and U>T
        fit=U-T/red
        print('j, material time, two-pulse receiver interval, finite excess over scaled material time',txt,T.str(11),U.str(11),fit.str(10))
    assert abs(fit-corr)<F('.001')
    for ts in targets:
        target=F(ts);lo,hi=F('1e-18'),F('.60')
        assert c.flight(lo,128)>target>c.flight(hi,128)
        for i in range(32):
            j=(lo*hi).sqrt();U=c.flight(j,128)
            if U.contains(target):U=c.flight(j,224)
            assert U.is_finite()
            if U>target:lo=j
            elif U<target:hi=j
            else:break
            if hi/lo-1<F('.000035'):break
        assert hi/lo-1<F('.00015') and c.flight(lo,224)>target>c.flight(hi,224)
        print('receiver wait, sharp j bracket',ts,lo.str(13),hi.str(13))
    print('PASS remote two-pulse arrival: independent null-frequency replay and redshifted coefficient')
if __name__=='__main__':main(sys.argv[1],sys.argv[2:])
