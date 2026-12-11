"""Directed fastest arrival at fixed mechanical softness at the stiff reference saddle."""
from flint import arb as F
from kinetic_certificate import C,stiff,one,panel_integral
from critical_survival import Survival
import sys
class Earliest(Survival):
    soft_inside=True
    def flight(self,J,N):
        r=self.r;s=self.s
        q=(-J).exp();rs=(-J/2).exp()
        width=J.sqrt()
        assert r<rs<one
        def launch(R):
            EU=stiff(R);g=C*(1-R*R)*(1-R*R)/(R*R)
            E=EU-g
            W=(R-r)*(R-r)*self.K(R)+g*(EU+E)*(1-s/R-(EU*EU+E*E)/(4*R*R))
            return E/W.sqrt()
        zz=(1-q)/J
        def integrate_near(end,outward):
            def scaled(t):
                ep=t.exp();em=(-t).exp();sh=(ep-em)/2;ch=(ep+em)/2
                x=width*sh
                R=r+x if outward else r-x
                tt=sh/ch;EU=stiff(R)
                diff=C*zz*(1/(R*R)-R*R/q)/(ch*ch)
                if not outward and self.soft_inside:diff+=C*q*tt*tt*(r+R)*(r+R)/(r**4*R*R)
                E=EU-J*ch*ch*diff
                B=tt*tt*self.K(R)+diff*(EU+E)*(1-s/R-(EU*EU+E*E)/(4*R*R))
                return E/B.sqrt()
            dur=(end/width).asinh()
            return panel_integral(scaled,F(0),dur,max(32,int(float(dur)*N)+1))
        return panel_integral(launch,rs,one,max(64,N))+integrate_near(rs-r,True)+integrate_near(r-self.a,False)
def main(fn,vals):
    e=Earliest(fn);r=e.r;E=stiff(r);D=r-e.s-E*E/(2*r)
    lam0=(e.K(r)+8*E*D*C/r**5).sqrt()/E
    coef=(1/e.lam+1/lam0)/2
    print('stiff and terminal soft one-sided rates, fastest-flight log coefficient',e.lam.str(13),lam0.str(13),coef.str(13))
    for item in vals:
        j=F(item);t=e.flight(j,112)
        assert t.is_finite() and t.rad()<F('.0001'),(j,t)
        print('j, earliest flight, normalized prefactor',j.str(5),t.str(13),(j*(t/coef).exp()).str(12))
    print('PASS directed earliest flight')
if __name__=='__main__':main(sys.argv[1],sys.argv[2:])
