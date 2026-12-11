"""Location and placement accuracy for one critical, calibrated first-arrival record."""
from math import comb
from flint import arb as F
from critical_survival import Survival
from kinetic_certificate import A,C,one,panel_integral,stiff
from survival_constant import horner
from barrier_forward import j as jets

class Marker(Survival):
    def __init__(self,file):
        super().__init__(file)
        r=self.r;k=self.co;self.z=k[0];self.n=A*r**7+C*r**3
        self.n1=[(A*comb(7,i)*r**(7-i) if i<=7 else 0)+(C*comb(3,i)*r**(3-i) if i<=3 else 0) for i in range(1,8)]
        self.outerreg=panel_integral(self.regular,r,one,2400)
    def regular(self,R):
        z=R-self.r
        P=horner(self.co,z).sqrt()
        return horner(self.n1,z)/P-self.n*horner(self.co[1:],z)/(self.z.sqrt()*P*(self.z.sqrt()+P))
    def stiff_time(self,gap):
        return (((one-self.r)/gap).log()/self.lam+self.outerreg
            -panel_integral(self.regular,self.r,self.r+gap,80))
    def tracked(self,T):
        lo,hi=F('1e-24'),F('.05')
        assert self.stiff_time(lo)>T>self.stiff_time(hi)
        for _ in range(46):
            gap=(lo*hi).sqrt()
            dt=self.stiff_time(gap)
            if dt>T:lo=gap
            elif dt<T:hi=gap
            else:break
        return lo.union(hi)
    def capped(self,T,marker):
        lo,hi=F('1e-25'),F('.3')
        assert self.flight(lo,112,marker)>T>self.flight(hi,112,marker)
        for _ in range(38):
            j=(lo*hi).sqrt()
            t=self.flight(j,112,marker)
            if t>T:lo=j
            elif t<T:hi=j
            else:break
            if hi/lo-1<F('.00003'):break
        return lo.union(hi)
def main(fn,deadlines):
    case=Marker(fn);r=case.r;E=stiff(r)
    D=r-case.s-E*E/(2*r)
    g=-jets(r,case.s,one)[2];h=8*E*D*C/r**5
    ts=E/(g+h).sqrt()*((g/h).sqrt().asinh()+(h/g).sqrt().asinh())
    tr=(2*(1-r)/r)*(case.lam*case.outerreg).exp()
    sa=tr*(case.lam*ts).exp()
    print('moving marker, fixed saddle limiting prefactors, fixed/moving ratio',tr.str(12),sa.str(12),(sa/tr).str(12))
    for x in deadlines:
        T=F(x)
        shift=case.tracked(T)
        jideal=2*(one+shift/r).log()
        jsad=case.capped(T,'saddle')
        junc=case.capped(T,r+shift-F('.0001'))
        print('time, ideal marker offset, hidden J, fixed saddle cap, optimal nominal marker cap with +/-1e-4 position error',x,shift.str(12),jideal.str(11),jsad.str(11),junc.str(11))
        assert jideal<jsad
    print('PASS directed single-marker placement comparisons')
if __name__=='__main__':
    import sys
    main(sys.argv[1],sys.argv[2:])
