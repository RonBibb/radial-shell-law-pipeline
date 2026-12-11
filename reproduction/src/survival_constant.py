"""Directed analytic exponential prefactor for the sharp single-shot survival cap."""
import sys
from math import comb
from flint import arb as F
from kinetic_certificate import A,C,stiff,one,panel_integral
from critical_survival import Survival
from barrier_forward import j as jets
def horner(co,t):
    v=co[-1]
    for c in reversed(co[:-1]):v=v*t+c
    return v
def main(fn):
    case=Survival(fn);r=case.r;k=case.co;P0=k[0];n0=A*r**7+C*r**3
    n1=[(A*comb(7,i)*r**(7-i) if i<=7 else 0)+(C*comb(3,i)*r**(3-i) if i<=3 else 0) for i in range(1,8)]
    def regular(R):
        t=R-r
        P=horner(k,t);p=P.sqrt()
        return horner(n1,t)/p-n0*horner(k[1:],t)/(P0.sqrt()*p*(P0.sqrt()+p))
    I=panel_integral(regular,r,one,2048)-panel_integral(regular,case.a,r,512)
    E=stiff(r);D=r-case.s-E*E/(2*r)
    G=-jets(r,case.s,one)[2];H=8*E*D*C/r**5
    Tmid=E/(G+H).sqrt()*((G/H).sqrt().asinh()+(H/G).sqrt().asinh())
    Icon=((2*G)/(H+(G*H).sqrt())).log()/case.lam
    ctime=(((one-r)*(r-case.a)).log()+2*(2/r).log())/case.lam+I+Tmid+Icon
    K=(case.lam*ctime/2).exp()
    print('regularized far terms, soft strip, inner asymptotic correction',I.str(14),Tmid.str(14),Icon.str(14))
    print('time constant (j normalization), exact leading prefactor j exp(lambda*T/2)',ctime.str(14),K.str(14))
    assert K>F('.85') and K<F('.86') and K.rad()<F('1e-7')
    print('PASS computed without using any softened-flight times')
if __name__=='__main__':main(sys.argv[1])
