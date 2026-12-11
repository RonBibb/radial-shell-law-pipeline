"""A pressure ambiguity with exactly the same entire line, two source masses, and all three event timestamps."""
from pathlib import Path
import sys
from flint import arb as F, arb_series as S
from kinetic_certificate import m,M,one,panel_integral
from turn_samples_forward import cinit,turn,acceleration
from flux_cover import energy,cells
zero=F(0);center1=F('.78');center2=F('.89');amplitude=F('.001')
def base(R):
    E=energy(R,cinit);return ((M-m)/E-E/(2*R))**2-1+2*M/R
def phase(C,w,a,n):
    def kernel(z):
        R=C+w*z
        f=1-2*M/R;Q=base(R);da=a*(1-z*z)**4
        q=Q+da*w*w
        return -da/(Q*q*((1+f/q).sqrt()+(1+f/Q).sqrt()))
    # Common O(w³) factor has been removed on both signs.
    return panel_integral(kernel,-one,one,n)
def material(z,C,w,a):
    R=C+w*z;Q=base(R)+a*w*w*(1-z*z)**4
    bm=(1-2*m/R+Q).sqrt();bp=(1-2*M/R+Q).sqrt()
    E=2*(M-m)/(bm+bp)
    er=E.derivative()/w;err=er.derivative()/w
    cs=R*(er-R*err)/(2*(R*er-2*E))
    return -er[0]/(2*R[0]),cs[0],bp[0],bm[0],Q[0]
def run(widths):
    route=turn();G=F(0)
    for R in cells('.67','1',512):
        z=S([R,one],prec=2);E=energy(z,cinit)
        B=(M-m)/E-E/(2*z)
        G=max(G,(2*B[0]*abs(B[1])+M/R**2).upper())
    for txt in widths:
        w=F(txt);I=phase(center1,w,amplitude,256)
        lo=zero;hi=amplitude*4
        while not I+phase(center2,w,-hi,192)>0:hi*=2
        assert I<0
        for i in range(52):
            mid=(lo+hi)/2;res=I+phase(center2,w,-mid,256)
            if res>0:hi=mid
            elif res<0:lo=mid
            else:break
        assert hi/lo-1<F('1e-5')
        assert I+phase(center2,w,-lo,384)<0<I+phase(center2,w,-hi,384)
        b=lo.union(hi);max_fixed=zero;minc=one;maxc=zero
        for C,a in ((center1,amplitude),(center2,-b)):
            for v in cells('-1','1',8192):
                z=S([v,one],prec=3);R=C+w*v
                p,c,bp,bm,q=material(z,C,w,a)
                E=2*(M-m)/(bp+bm);rho=E/R**2
                assert 0<c<1 and rho>abs(p) and q>0 and bp>0,(C,w,a,v,c,rho,p,q,bp)
                dust=(m-F('.01'))/F('.168')-F('.168')/(2*R)
                assert dust>bm
                minc=min(minc,c.lower());maxc=max(maxc,c.upper())
                lowq=min(base(R).lower(),q.lower())
                f=1-2*M/R
                max_fixed=max(max_fixed,(abs(a)/(2*(lowq*(lowq+f)).sqrt())).upper())
        z=S([F('.4'),one],prec=3)
        p,cs,*_=material(z,center1,w,amplitude);pref,cr,*_=material(z,center1,w,zero)
        dp=abs(p-pref)/w
        # Both branch log carrier corrections are bounded by fixed-R Doppler
        # change plus a globally Lipschitz line evaluated at the phase shift.
        shift=abs(I).upper()*w**3
        loggap=2*(max_fixed*w*w+G*shift)
        assert dp>F('.00001') and loggap<F('.01')
        print('width, exact compensation bracket, causal range, scaled 4pi pressure difference /w, log-hysteresis cap /w², one-phase maximum timing shift',
              txt,b.str(10),minc.str(9),maxc.str(9),dp.str(10),(loggap/w**2).str(9),shift.str(10))
    print('PASS matching total optical times and distinct strict causal stresses; branch-dependent carriers reproduce the full measured line exactly by construction')
if __name__=='__main__':run(sys.argv[1:])
