"""Directed one-shot dwell for the extremal latest soft layer. Units are G=R0=1."""
from math import comb
from flint import arb as F,arb_series as S,ctx
from kinetic_certificate import A,C,stiff,one,panel_integral
from barrier_invert import read
from barrier_forward import peak,W
from flux_cover import cells,energy
from blind_witness import masses

class Survival:
    def __init__(self,source):
        self.s,tab=read(source)
        self.r=peak(self.s,one)
        self.X=W(self.r,self.s,one)
        self.a=F('.62')
        s=self.s
        # P=R^10*(X−H_U). Remove the exact double zero at the enclosed root
        # by constructing the Taylor coefficients of P about that root.
        po={10:self.X-2*A*C,14:-A*A,6:-C*C,13:s*A*A,9:2*s*A*C,5:s*C*C,
            16:A**4/4,12:A**3*C,8:3*A*A*C*C/2,4:A*C**3,0:C**4/4}
        self.co=[sum(val*comb(k,i)*self.r**(k-i) for k,val in po.items() if k>=i) for i in range(2,17)]
        self.lam=self.K(self.r).sqrt()/stiff(self.r)
    def K(self,R):
        z=R-self.r
        total=self.co[-1]
        for a in reversed(self.co[:-1]):total=total*z+a
        return total/R**10
    def guards(self):
        m,M=(self.s-self.X.sqrt())/2,(self.s+self.X.sqrt())/2
        d=M-F('.1')
        eta=2*(m-F('.01')-((F('.98')/F('.8')).sqrt())*d)/(((F('.98')/F('.8')).sqrt()-1)*d*d)
        mu=d*eta.sqrt()
        low=[one]*5
        for R in cells('.62','1',2048):
            emax=stiff(R);emin=energy(R,F(0))
            gap=M-m
            zm=gap/emin+emin/(2*R)
            vals=(1-2*M/R,gap/emax-emax/(2*R),(m-F('.01'))/mu-mu/(2*R)-zm,R-self.s-emax*emax/(2*R),self.K(R))
            assert all(z>0 for z in vals),(R,vals)
            low=[min(a,z.lower()) for a,z in zip(low,vals)]
        print('all causal curves with launch stress only: lapse, exterior root, dust ordering, height slope margin, factored stiff double-root lower bound',[v.str(9) for v in low])
    def element(self,R,radial,proper):
        return proper
    def flight(self,soft,N,marker=None):
        r,s=self.r,self.s
        ej=(soft/2).exp()
        b=r*ej;h=r*(ej-1)
        assert b<one and soft>0
        rho=(b+r)/b**2
        def density(R,E,EU):
            return one-s/R-(EU*EU+E*E)/(4*R*R)
        def outer(t):
            R=r+h*t.exp()
            return self.element(R,h*t.exp(),stiff(R)/self.K(R).sqrt())
        def middle(t):
            R=r+h*t
            g=C*(1-t)*(1-t)*(b+R)*(b+R)/(b**4*R*R)
            EU=stiff(R);E=EU-h*h*g
            q=t*t*self.K(R)+g*(EU+E)*density(R,E,EU)
            return self.element(R,h,E/q.sqrt())
        def inner(t):
            ep=t.exp();em=(-t).exp();x=h*(ep-1);R=r-x
            u=1-em;v=rho*em
            g=C*(v*u*(r+R)*(r*r+R*R)+v*v*R**4)/(R*R*r**4)
            EU=stiff(R);E=EU-(h*ep)**2*g
            q=u*u*self.K(R)+g*(EU+E)*density(R,E,EU)
            return self.element(R,h*ep,E/q.sqrt())
        Lout=((one-r)/h).log()
        def integral(fn,start,end):
            return panel_integral(fn,start,end,max(32,int(float(end-start)*N)+1))
        if marker is None:marker=self.a
        if isinstance(marker,str):
            assert marker=='saddle'
            return integral(outer,F(0),Lout)+integral(middle,F(0),one)
        if marker>r:
            if marker>=b:
                return integral(outer,((marker-r)/h).log(),Lout)
            assert marker<b, "Unresolved placement relative to layer switch"
            return integral(outer,F(0),Lout)+integral(middle,(marker-r)/h,one)
        assert marker<r, "Unresolved placement relative to saddle"
        Lin=(one+(r-marker)/h).log()
        return integral(outer,F(0),Lout)+integral(middle,F(0),one)+integral(inner,F(0),Lin)
def main(fn,args):
    s=Survival(fn);s.guards()
    for token in args:
        j=F(token)
        t=s.flight(j,128)
        assert t.is_finite() and t.rad()<F('.001'),(j,t)
        print('approach J, rigorous latest first arrival, exp prefactor j exp(lambda T/2)',j.str(7),t.str(14),(j*(s.lam*t/2).exp()).str(13))
    print('PASS directed optimal survival times')
if __name__=='__main__':
    import sys
    main(sys.argv[1],sys.argv[2:])
